#!/bin/bash

# This script creates custom job options files for each fluxnet site in the inputFiles/FLUXNETsites_12PFT directory
# # (you can change this directory by changing the value of the `inputs` variable below)

# Turn on Ncycle from command line.
# usage:
#  prep_jobopts.sh runfolder
#  prep_jobopts.sh runfolder -ncycle on

# Note: This script assumes you are using the CLASSIC container if you are not running on ECCC HPC.
# Note: It is presently set to use the default shrub parameters file.

# Report usage of this script in case of improper execution
if [[ ($# -ne 1) && ($# -ne 3)]]; then
  echo ' usage for prep_jobopts.sh:'
  echo '    prep_jobopts.sh runfolder'
  echo '  or if you want to run with the N cycle on:'  
  echo '    prep_jobopts.sh runfolder -ncycle on'
  exit 2
fi 

# Set up Ncycle variable
Ncycle_toggle="off"
# Collect runfolder location from the command line
runfolder=$1

# Check if we are on the HPC. Use the uname, which will start with ppp or hpc if on the
# ECCC HPC. Otherwise, set false.
systest=`uname -n`
short=${systest:0:3}

if [[ "$short" == "ppp" ]] || [[ "$short" == "hpc" ]]; then
  on_HPC=true
else
  on_HPC=false
  echo "Not on HPC so expecting the Apptainer container is available."
fi

# Check if provided runfolder exists
if [[ ! -d $runfolder ]]; then
  echo 'stop: runfolder does not exist:'$runfolder
  exit 2
fi 

# Collect Ncycle flag value and set variable appropriately
while :; do
  case $2 in
    -ncycle) 
             if [ "$3" ] ; then
               Ncycle_toggle=$3
               shift
             else
               Ncycle_toggle="off"
             fi
             ;;
    --)
        shift
        break
        ;;
    *)
        break
  esac
  shift
done

# Prepare Ncycle job options parameter variables
if [ "$Ncycle_toggle" = "on" ] ; then
  Ncycle=".true."
  deposition=".true."
else
  Ncycle=".false."
  deposition=".false."
fi
fertilizer=".false."
echo "Ncycle is set to: $Ncycle"

# First, we get a map of the CLASSIC repository by establishing where this script is located, then
# deducing where the root of the repository is.
script_location="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
rootdir=${script_location%%/tools*}

# Set up variables for directory locations for use at run time, this is mostly to fascilitate the bind mounting within the CLASSIC container when applicable 
runtime_rootdir=$rootdir # CLASSIC repository location
runtime_outdir=$runfolder # location to be used for CLASSIC model run

# Set up variable for the FLUXNET input data locations
inputs=$rootdir/inputFiles/FLUXNETsites_12PFT # this is the variable you would change to use a different directory of sites
# inputs=$rootdir/inputFiles/reduced_site_list_for_testing # for example, you could make a directory holding a small number of sites for testing purposes

# We'll need the yaml reader to access the site_info.yaml for each site within the FLUXNET input location
yaml_reader=$script_location/yaml_reader.py

# Make the model parameters nml file
# Use conda to run namelistGenerator.py script to do this when on ECCC HPC (can also do this manually on a personal computer using the same conda 
# # environment provided in CLASSIC/classicCondaEnv.yml)
# Otherwise use the container to run this file
if [ "$on_HPC" = true ] ; then
  # Internal HPC command to access conda
  . ssmuse-sh --verbose -x /fs/ssm/eccc/cmd/cmds/apps/mamba/master/mamba_2024.11.12_all
  # load the CLASSIC conda environment
  conda activate classic_env
  # then make the nml file
  python $rootdir/configurationFiles/namelistGenerator.py $rootdir/configurationFiles/model_parameters.json $runfolder/model_params.nml 12PFT
else # If not on the HPC, then
  # Reassign the run time locations to be the locations used for bind mounting within the container, when not on the HPC
  runtime_rootdir=/work_zone/classic_tmp # CLASSIC repository location
  runtime_outdir=/work_zone/run_tmp # location to be used for CLASSIC model run
  # No conda when using the container, so just call the container to use its python installation 
  # (mount CLASSIC repo and CLASSIC model run location to the run time locations within the model)
  apptainer exec --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
    python3 $runtime_rootdir/configurationFiles/namelistGenerator.py $runtime_rootdir/configurationFiles/model_parameters.json /work_zone/run_tmp/model_params.nml 12PFT

fi


# Iterate through the site directories available within the FLUXNET inputs location
for f in $inputs/*; do
  if [ -d $f ]; then
    # Get the name of the current site (using its directory)
    current=${f##*/}
    echo "Setting up $current..."

    # Make the run folder for that site in the provided run folder location if not there already
    if [ ! -d $runfolder/$current ] ; then
      mkdir $runfolder/$current
    fi

    # Create the model initialization file from the cdl file in the FLUXNET inputs for current site
    # (check and report if the cdl file is missing first)
    if [[ ! -f $inputs/$current/$current\_init.cdl ]] ; then 
      echo 'Cannot find: '$inputs/$current/$current\_init.cdl 
    else 
      # Generate the initialization netcdf file from the cdl file
      ncgen -o $runfolder/$current/$current\_init.nc  $inputs/$current/$current\_init.cdl 
      # Copy the initialization netcdf to create the restart netcdf
      yes | cp $runfolder/$current/$current\_init.nc $runfolder/$current/rsfile.nc 
    fi 

    # Get metadata about the current site from the site yaml file in the FLUXNET inputs
    start_year=$(python3 $yaml_reader $f/siteinfo.yaml start)
    end_year=$(python3 $yaml_reader $f/siteinfo.yaml end)
    leap_flag=$(python3 $yaml_reader $f/siteinfo.yaml leap)
    ZRFH=$(python3 $yaml_reader $f/siteinfo.yaml ZRFH)
    ZRFM=$(python3 $yaml_reader $f/siteinfo.yaml ZRFM)
    peatland=$(python3 $yaml_reader $f/siteinfo.yaml peatland)

    # Prepare the location of the job options file for the current site
    jof=$runfolder/$current/job_options_file.txt
    # Copy the template job options file to create the job options file for the current site
    echo "Copying template jobopts to $jof"
    yes | cp $rootdir/configurationFiles/template_job_options_file.txt $jof
    
    # Now we use sed (stream editor) to tailor the job options file with the info we gained from site_info.yaml and to have default site level behaviour
    echo "Preparing $jof"
    
    # Replace start year and end year
    sed -i "/readMetStartYear/s| = [0-9]* | = $start_year | ; /readMetEndYear/s| = [0-9]* | = $end_year | ; /metLoop/s| = [0-9]* | = 1 |" $jof
    
    # Replace leap
    sed -i "/leap/s| = \..*\, | = $leap_flag |" $jof

    # Use the proper model parameters nml file that we previously created
    sed -i "/runparams_file/s|'.*'|'$runtime_outdir/model_params.nml'|" $jof

    # Use the proper output variable descriptor file stored in the CLASSIC repo
    sed -i "/xmlFile/s|'.*'|'$runtime_rootdir/configurationFiles/outputVariableDescriptors.xml'|" $jof

    # Get location of meteorological files based on whether or not the user is on HPC
    if [ "$on_HPC" = true ] ; then
      # HPC location
      met_loc="/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/benchmark_classic/CBC/sites/meteorology/${current}"
    else
      # The container location
      # (this assumes the user has placed the meteorology files in their CLASSIC repo inputFile directory in a directory named 'meteorology')
      met_loc=$runtime_rootdir/inputFiles/meteorology/$current
    fi
    
    # Replace all the meteorological files using the locations established above
    sed -i "/metFileFss/s|'.*'|'$met_loc/metVar_sw.nc'| ; /metFileFdl/s|'.*'|'$met_loc/metVar_lw.nc'| ; /metFilePre/s|'.*'|'$met_loc/metVar_pr.nc'| ; /metFileTa/s|'.*'|'$met_loc/metVar_ta.nc'| ; /\
    metFileQa/s|'.*'|'$met_loc/metVar_qa.nc'| ; /metFileUv/s|'.*'|'$met_loc/metVar_wi.nc'| ; /metFilePres/s|'.*'|'$met_loc/metVar_ap.nc'|" $jof

    # Use the proper CO2 file
    # The location is based on whether or not the user is on the HPC
    if [ "$on_HPC" = true ] ; then
      # HPC location
      sed -i "/CO2File/s|'.*'|'/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/classic_inputs/CO2/TRENDY_v13_CO2_1700-2023_GCP2024.nc'|" $jof
    else
      # The container location
      # (this assumes the user has placed the CO2 file in their CLASSIC repo inputFile directory in a directory named 'CO2')
      sed -i "/CO2File/s|'.*'|'$runtime_rootdir/inputFiles/CO2/TRENDY_v13_CO2_1700-2023_GCP2024.nc'|" $jof
    fi

    # Set other CO2 variables as well
    sed -i "/transientCO2/s|=\s*\..*\.\s*,|= \.false\. ,| ; /fixedYearCO2/s|=\s*[0-9]*\s*,|= $start_year ,|" $jof

    # Set the locations of the init and restart files
    sed -i "/init_file/s|'.*'|'$runtime_outdir/$current/${current}_init.nc'| ; /rs_file_to_overwrite/s|'.*'|'$runtime_outdir/$current/rsfile.nc'|" $jof

    # Turn off fires, land use, and competition
    sed -i "/lnduseon/s|=\s*\..*\.\s*,|= \.false\. ,| ; /fixedYearLUC/s|=\s*[-0-9]*\s*,|= -9999 ,| ; /dofire/s|=\s*\..*\.\s*,|= \.false\. ,| ; /PFTCompetition/s|=\s*\..*\.|= \.false\.|" $jof

    # Ensure co2timeAdjust is set to default value
    sed -i "/co2timeAdjust/s|= [-0-9]* ,|= 0 ,|" $jof

    # Ensure dynamicTilingOn is set to default value
    sed -i "/dynamicTilingOn/s|=\s*\..*\.|= \.false\.|" $jof

    # Ensure allLocalTime is set to default value
    sed -i "/allLocalTime/s|=\s*\..*\.|= \.true\.|" $jof

    # Ensure fracSnowParam is set to default value
    sed -i "/fracSnowParam/s|=\s'.*',|= 'Default',|" $jof

    # Set doPeatOutputs in accordance with peat presence recorded in site yaml file
    sed -i "/doPeatOutputs/s|=\s*\..*\. ,|= \.$peatland\. ,|" $jof

    # Turn Ksat scalar off
    sed -i "/KsatScalaron/s|=\s*\..*\.\s*,|= \.false\. ,|" $jof

    # Replace the IDISP, IZREF, ZRFH, and ZRFM
    sed -i "/IDISP/s|= [0-9\.]*\s*,|= 1 ,| ; /IZREF/s|= [0-9\.]*\s*,|= 1 ,| ; /ZRFH/s|= [0-9\.]*,|= $ZRFH ,| ; /ZRFM/s|= [0-9\.]*,|= $ZRFM ,|" $jof
    
    # Replace Ncycle_on, fertilizeron, and depositionon in accordance with user's Ncycle setting
    sed -i "/^[^#]*Ncycle_on[^=]*=/s|=\s*\..*\.\s*,|= $Ncycle ,| ; /fertilizeron/s| = \..*\. | = $fertilizer | ; /depositionon/s| = \..*\. | = $deposition |" $jof

    # Set other Ncycle variables as well just in case
    sed -i "/transientDEP/s|=\s*\..*\.\s*,|= \.false\. ,| ; /fixedYearDEP/s|=\s*[0-9]*\s*,|= $start_year ,|" $jof

    # Use the proper Ncycle files
    # The location is based on whether or not the user is on the HPC
    if [ "$on_HPC" = true ] ; then
      sed -i "/FERFile/s|'.*'|'/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/classic_inputs/nitrogen/global/T63/nfer_TRENDYv13_t63.nc'|" $jof
      sed -i "/DEPFile/s|'.*'|'/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/benchmark_classic/CBC/sites/Ndep/$current/${current}_Deposition.nc'|" $jof
    else
      # The container location
      # (this assumes the user has placed the Ncycle files in their CLASSIC repo inputFile directory in a directory named 'Ncycle')
      sed -i "/FERFile/s|'.*'|'$runtime_rootdir/inputFiles/Ncycle/nfer_TRENDYv13_t63.nc'|" $jof
      sed -i "/DEPFile/s|'.*'|'$runtime_rootdir/inputFiles/Ncycle/Ndep/$current/${current}_Deposition.nc'|" $jof
    fi

    # Set the location of the xmlFile
    sed -i "/xmlFile/s|'.*'|'$runtime_rootdir/configurationFiles/outputVariableDescriptors.xml'|" $jof
    
    # Set the location of the output_directory
    sed -i "/output_director/s|'.*'|'$runtime_outdir/outputFiles/$current/netCDF'|" $jof

    # Adjust Output Options to produce daily output only
    sed -i "/JDSTD/s|= [0-9\.]*\s*,|= 1 ,| ; /JDENDD/s|= [0-9\.]*\s*,|= 366 ,|" $jof
    sed -i "/JDSTY/s| = [0-9]* ,| = $start_year ,| ; /JDENDY/s| = [0-9]* ,| = $end_year ,|" $jof
    sed -i "/dodayoutput/s| = \..*\. | = .true. | ; /domonthoutput/s| = \..*\. | = .false. | ; /doAnnualOutput/s| = \..*\. | = .false. |" $jof

    # Set comments to be more informative
    date_time=$(date)
    sed -i "/Comment/s|=\s'.*'|= ' ${date_time} run - with Ncycle ${Ncycle} - on_HPC being ${on_HPC}'|" $jof

    # Create the directory for the CLASSIC model run netcdf output files for current site
    echo "Making output directory"
    mkdir -p $runfolder/outputFiles/${current}/netCDF
  fi

done
