#!/bin/bash

# Pass the same run folder(s) given to prep_jobopts.sh and run_sites.sh.
# Usage:
#   process_outputs.sh runfolder(s)
# Ex. process_outputs.sh runfolder_1 runfolder_2 runfolder_3
# Note: the plots are placed into the first specified runfolder

# Find the run folders by making an array of the arguments
runfolder=( "$@" )

# List all CLASSIC output variables to plot here. Should also be in the variables dictionary of the plot_site notebook.
vars_to_plot=('Latent_Heat' 'Sensible_Heat' 'Gross_Primary_Productivity' 'Ecosystem_Respiration' 'Net_Ecosystem_Productivity' 'Leaf_Area_Index' 'Precipitation' 'Air_Temperature')

# Check if we are on the HPC. Use the uname, which will start with ppp or hpc if on the
# ECCC HPC. Otherwise, set false.
systest=`uname -n`
short=${systest:0:3}

if [[ "$short" == "ppp" ]] || [[ "$short" == "hpc" ]]; then
  on_HPC=true
else
  on_HPC=false
fi

# Report usage of this script in case of improper execution
if [[ ($# -eq 0) ]]; then
  echo ' Usage: process_outputs.sh runfolder(s)'
  echo ' Note: when running in the container (not on the HPC), only one runfolder can be handled at a time!!!'
  echo ' Note: the plots are placed into the first specified runfolder.'
  exit 2
fi 

# Check if runfolder(s) exist(s)
for i in "${runfolder[@]}" ; do
  if [[ ! -d $i ]]; then
    echo 'stop: runfolder does not exist:'$runfolder
    exit 2
  fi
done

# First, we get a map of the CLASSIC repository by establishing where this script is located, then
# deducing where the root of the repository is.
script_location="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
rootdir=${script_location%%/tools*}

# Set up variables for directory locations for use at run time, this is mostly to fascilitate the bind mounting within the CLASSIC container when applicable
if [[ "$on_HPC" == true ]]; then
  runtime_rootdir=$rootdir # CLASSIC repository location
  runtime_outdir=$runfolder # location being used for CLASSIC model run

  # Specify where the observational files are located. It tries the directories in order and stops at the first place it finds an appropriate site file.
  # So change the order of this list if you want a different set of observations to take presidence.
  obs_path="'/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/benchmark_classic/CBC/sites/daily_observations/FLUXNET2015_daily_obs_all_sites', \
  '/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/benchmark_classic/CBC/sites/daily_observations/AmeriFlux_beta_May2022_daily_obs', \
  '/space/hall5/sitestore/eccc/crd/ccrp/users/scrd530/benchmark_classic/CBC/sites/daily_observations/Collaborator_sites_daily_obs'"

  # When on the HPC conda is used to handle the upcoming data processing and plotting steps.
  # Internal HPC command to access conda
  ssmuse=". ssmuse-sh -x /fs/ssm/eccc/cmd/cmds/apps/mamba/master/mamba_2024.11.12_all"
  # Conda environment to use
  condaenv="edifice_core"
  # Enter the conda environment of your choice:
  $ssmuse
  conda activate $condaenv

else
  runtime_rootdir="/work_zone/classic_tmp" # CLASSIC repository location
  runtime_outdir="/work_zone/run_tmp" # location being used for CLASSIC model run

  # Specify where the observational files are located. It tries the directories in order and stops at the first place it finds the needed site file.
  # When running in the container, this assumes the user has placed the observational file directories in their CLASSIC repo inputFile directory in a directory named 'FLUXNETsites_obs'
  obs_path="'${runtime_rootdir}/inputFiles/FLUXNETsites_obs/FLUXNET2015_daily_obs_all_sites', '${runtime_rootdir}/inputFiles/FLUXNETsites_obs/AmeriFlux_beta_May2022_daily_obs', \
  '${runtime_rootdir}/inputFiles/FLUXNETsites_obs/Collaborator_sites_daily_obs'"
fi


# Iterate through the provided output directories. Any non-empty directories will have their outputs converted to csv files, then moved into an appropriate csv sub-directory.
# Start by looping through provided runfolders..
for i in "${runfolder[@]}" ; do
  # Then the sites within the output directory of the current runfolder..
  for f in $i/outputFiles/*; do
    # Get the name of the current site (using its output directory)
    current=${f##*/}
    # If not on the HPC, use the container to...
    if [[ "$on_HPC" == false ]]; then
      current_site_location=$runtime_outdir/outputFiles/$current
      # clean out any existing csv files (will report an error if non exist - this is okay)
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $i:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif rm -r \
      $current_site_location/csv
      # and skip to the next site if none of the files are netCDFs (the order of operations in this loop has some redundancy and could be improved in the future).
      [ -z "$(apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $i:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif ls \
      $current_site_location/netCDF | grep .nc)" ] && continue
    else
      # If on the HPC, perform the same steps but without the container `exec` functionality.
      current_site_location=$f
      rm -r $current_site_location/csv
      [ -z "$(ls $current_site_location/netCDF | grep .nc)" ] && continue
    fi
    # Now move on with the actual file conversions.
    echo "Converting netCDF for $current_site_location"
    # If there are files to convert and we are not on the HPC, use the container to...
    if [[ "$on_HPC" == false ]]; then
      # run the netCDF to csv file conversion python script on the netCDF output file directory of our current site,
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $i:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif python3 \
      $runtime_rootdir/tools/convertOutputToCSV/convertNetCDFOutputToCSV_batch.py $current_site_location/netCDF
      # make a directory for the csv files we just made,
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $i:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif mkdir -p \
      $current_site_location/csv
      # and move the csv files from the netCDF directory to the csv directory we just made.
      yes | apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $i:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
      /bin/bash -c "mv $current_site_location/netCDF/*.csv $current_site_location/csv"
    else
      # If on the HPC, perform the same steps but without the container `exec` functionality.
      python3 $rootdir/tools/convertOutputToCSV/convertNetCDFOutputToCSV_batch.py $current_site_location/netCDF
      mkdir -p $current_site_location/csv
      yes | mv $current_site_location/netCDF/*.csv $current_site_location/csv
      fi
  done
done


# Next, the various plotting scripts will be run for all of the sites. These can take a long time to complete!
# If not all sites have output, some of these scripts will throw an error for that site before moving on. This is to be expected and is not a problem.

echo "Creating folder for plots..." # Note: We place the plots_dir in the folder of the first specified run by default.
plots_dir=${runtime_outdir[0]}/outputFiles/plots

# If not on the HPC, use the container to...
if [[ "$on_HPC" == false ]]; then
  # remove the plotting directory if it exists as a cleaning step,
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif rm -r $plots_dir
  # then recreate it.
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif mkdir $plots_dir
else
  # If on the HPC, perform the same steps but without the container `exec` functionality.
  rm -r $plots_dir
  mkdir $plots_dir
fi

echo "Creating world maps of site locations..." # Create global plots that show the location of all available sites (not just those used in the provided model run(s)).
if [[ "$on_HPC" == false ]]; then
  # If not on the HPC, use python in the container to run the plotting script, which takes the CLASSIC repo's fluxnet site directory and the model run directory as input.
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif python3 \
  $runtime_rootdir/tools/siteLevelFLUXNET/worldmap.py $runtime_rootdir/inputFiles/FLUXNETsites_12PFT $runtime_outdir/outputFiles/plots
else
  # Otherwise use python on the HPC.
  python3 $rootdir/tools/siteLevelFLUXNET/worldmap.py $rootdir/inputFiles/FLUXNETsites_12PFT $runfolder/outputFiles/plots
fi

echo "Creating Canada maps of site locations..." # Create plots of Canada that show the location of all available sites (not just those used in the provided model run(s)).
if [[ "$on_HPC" == false ]]; then
  # If not on the HPC, use python in the container to run the plotting script, which takes the CLASSIC repo's fluxnet site directory and the model run directory as input.
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif python3 \
  $runtime_rootdir/tools/siteLevelFLUXNET/canadamap.py $runtime_rootdir/inputFiles/FLUXNETsites_12PFT $runtime_outdir/outputFiles/plots
else
  # Otherwise use python on the HPC.
  python3 $rootdir/tools/siteLevelFLUXNET/canadamap.py $rootdir/inputFiles/FLUXNETsites_12PFT $runfolder/outputFiles/plots
fi 


echo "Creating Timeseries, Crossplots, and Seasonal Coverage graphs..." # The timeseries, crossplots, and seasonal graphs are all created using the same notebook.
# There are several editing steps to prepare the notebook to be copied and rerun for each model output variable for each site. 
# The notebooks also take a while to run, this makes up the majority of the run time of this script!

# Establish the location of the template python Jupyter Notebook file in the CLASSIC repository.
ntb=$runtime_rootdir/tools/siteLevelFLUXNET/plot_site.ipynb

# If not on the HPC, use the container to...
if [[ "$on_HPC" == false ]]; then
  # edit the template notebook file to contain the list of observational file locations,
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
  sed -i "/obs_data_path =/s|'.*'|$obs_path|" $ntb
  # edit the template notebook file to contain the path to the CLASSIC repo's fluxnet site directory in preparation for access the yaml files for a site,
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
  sed -i "/yaml_data_path =/s|'.*'|'$runtime_rootdir/inputFiles/FLUXNETsites_12PFT'|" $ntb
  # and edit the template notebook file to set a flag about whether or not we are on the HPC
  # (due to different python package versions across the two environments, this notebook uses different capabilities depending on where it is being run).
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
  sed -i "/on_HPC =/s|True|False|" $ntb
else
  # If on the HPC, perform the same steps but without the container `exec` functionality.
  sed -i "/obs_data_path =/s|'.*'|$obs_path|" $ntb
  sed -i "/yaml_data_path =/s|'.*'|'$runtime_rootdir/inputFiles/FLUXNETsites_12PFT'|" $ntb
  sed -i "/on_HPC =/s|False|True|" $ntb
fi 

# Now iterate through all of the sites in the first runfolder that was provided (this folder dictates which sites are going to be plotted) to make the next plots...
for f in ${runfolder[0]}/outputFiles/*; do
  # First, get the name of the current site (using its output directory).
  current=${f##*/}
  # If the current site is called 'plots', skip to the next site. 'plots' is actually the directory made to store the plots!
  if [ ${current} == 'plots' ]; then
    continue
  fi

  # Set up the path the template notebook will be copied to for the current site.
  ntb_current=$plots_dir/$current/plot_site_$current.ipynb

  # If not on the HPC, use the container to...
  if [[ "$on_HPC" == false ]]; then
    # remove the plotting directory of the current site if it exists as a cleaning step,
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
    rm -r $plots_dir/$current
    # recreate it,
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
    mkdir $plots_dir/$current
    # then make a copy of the template notebook in the newly created site directory.
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
    cp $ntb $ntb_current
  else
    # If on the HPC, perform the same steps.
    rm -r $plots_dir/$current
    mkdir $plots_dir/$current
    cp $ntb $ntb_current
  fi

  # Now prepare the lists of information needed for the notebook of this current site...
  filez=""
  namz=""
  bindz=""
  bind_filez=""
  # Each item in the lists corresponds to one of the model runfolders provided to this script (could just be one).
  for i in "${runfolder[@]}" ; do
    run=$(basename $i)
    namz="$namz, '$run'" # Build list of model runfolder names.
    filez="$filez, '$i/outputFiles/$current/csv'" # Build list of csv file locations for the current site.
    # These next two lists are made for use in the container when not on the HPC...
    bindz="$bindz --bind $i:/work_zone/$run" # Build a list of the bind mounts for each of the runfolders provided to this script.
    # # ex. --bind local_path1:container_path1 --bind local_path2:container_path2 --bind local_path3:container_path3
    bind_filez="$bind_filez, '/work_zone/$run/outputFiles/$current/csv'" # Build a list of the csv file locations for the current site within the bind mount locations.
  done 
  # Remove the first comma of some of the lists to follow python syntax.
  namz="${namz:1}"
  filez="${filez:1}"
  bind_filez="${bind_filez:1}"

  # If not on the HPC, use the container to...
  if [[ "$on_HPC" == false ]]; then
    ntb_current_bind=/work_zone/$(basename $runfolder)/outputFiles/plots/$current/plot_site_$current.ipynb # (need to set up the path to the copied notebook for this site within the bind mount location of the first runfolder)
    # edit the copied notebook file to contain the list of csv file locations for each model run,
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif sed -i \
    "/model_data_path =/s|'.*'|$bind_filez|" $ntb_current_bind
    # edit the copied notebook file to contain the list of runfolder names of each model run,
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif sed -i \
    "/runnames =/s|'.*'|$namz|" $ntb_current_bind
    # and edit the copied notebook file to contain the name of the current site.
    apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif sed -i \
    "/site_name =/s|'.*'|'$current'|" $ntb_current_bind
  else
    # If on the HPC, perform the same steps.
    sed -i "/model_data_path =/s|'.*'|$filez|" $ntb_current
    sed -i "/runnames =/s|'.*'|$namz|" $ntb_current
    sed -i "/site_name =/s|'.*'|'$current'|" $ntb_current
  fi

  # Now iterate through all of the variables listed for plotting way back at the top of this script.
  for v in "${vars_to_plot[@]}"; do
    # If not on the HPC, use the container to...
    if [[ "$on_HPC" == false ]]; then
      # edit the copied notebook file to contain the name of the current variable we want to plot for the current site,
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif sed \
      -i "/var_to_plot =/s|'.*'|'$v'|" $ntb_current_bind
      # run the copied notebook for the current variable and site (the output is saved as an html to support the dynamic plots made by the notebook),
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif jupyter \
      nbconvert --execute --no-input --to html --output=${current}_$v.html $ntb_current_bind
      # and clear the output within the copied notebook file to prepare it to be run for the next variable of the current site.
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir $bindz $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif jupyter \
      nbconvert --clear-output $ntb_current_bind
    else 
      # If on the HPC, perform the same steps.
      sed -i "/var_to_plot =/s|'.*'|'$v'|" $ntb_current
      jupyter nbconvert --execute --no-input --to html --output=${current}_$v.html $ntb_current
      jupyter nbconvert --clear-output $ntb_current
    fi
  done
done

# Once all of the plots have been made for all sites, an html index page can be made to make the plots easier to view.
if [[ "$on_HPC" == false ]]; then
  # When not on the HPC, use the container to do this by running a cd command to get into the plot directory and a tree command to build an html file with the directory and sub-file layout.
  apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif \
  /bin/bash -c "cd $plots_dir && tree -H "." -L 1 --noreport --charset utf-8 -o index.html"
else 
  # When on the HPC, the cd and tree commands a can be run separately.
  cd $plots_dir
  tree -H "." -L 1 --noreport --charset utf-8 -o $plots_dir/index.html
fi
