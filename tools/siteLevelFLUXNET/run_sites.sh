#!/bin/bash

# This runs over all the sites in the given directory using CLASSIC. It can either use the container to run them, or just use the 
# CLASSIC executable alone when on the HPC. 
# Pass the same run folder given to prep_jobopts.sh 
# Usage:
#   run_sites.sh runfolder 
# Note: This script assumes you are using the CLASSIC container if you are not running on ECCC HPC.

# Collect runfolder location from the command line
runfolder=$1

# Set the name of the CLASSIC executable
# (this needs to have already been created prior to running this script)
# If running on the ECCC HPC, there are mulitple options (ex. intel or gnu)
# Otherwise when running in the container, gnu is the only option and will likely be called CLASSIC_serial_gnu or CLASSIC_serial
exec=CLASSIC_serial
# exec=CLASSIC_serial_gnu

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
if [[ ($# -ne 1) ]]; then
  echo ' Usage: run_sites.sh runfolder' 
  exit 2
fi 


# Check if provided runfolder exists
if [[ ! -d $runfolder ]]; then
  echo 'stop: runfolder does not exist:'$runfolder
  exit 2
fi

# First, we get a map of the CLASSIC repository by establishing where this script is located, then
# deducing where the root of the repository is.
script_location="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
rootdir=${script_location%%/tools*}

# Set up variables for directory locations for use at run time, this is mostly to fascilitate the bind mounting within the CLASSIC container when applicable 
if [[ "$on_HPC" == true ]]; then
  runtime_rootdir=$rootdir # CLASSIC repository location
  runtime_outdir=$runfolder # location being used for CLASSIC model run
else
  # Reassign the run time locations to be the locations used for bind mounting within the container, when not on the HPC
  runtime_rootdir="/work_zone/classic_tmp" # CLASSIC repository location
  runtime_outdir="/work_zone/run_tmp" # location being used for CLASSIC model run
fi

# Iterate through the site directories available within the location being used for the CLASSIC model runs
for f in $runfolder/*; do
 # Get the name of the current site (using its directory)
  current=${f##*/}
  if [[ -d $f && ${current} != "outputFiles" ]]; then
    echo
    echo
    echo "Running $current..."
    echo
    if [[ "$on_HPC" == false ]]; then
      # If not on the ECCC HPC, use the container to run the CLASSIC model for the current site
      apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif $runtime_rootdir/bin/$exec \
      $runtime_outdir/$current/job_options_file.txt 0/0
      
    else
      # If on the HPC, run the CLASSIC model for the current site as normal
      $rootdir/bin/$exec $f/job_options_file.txt 0/0
    fi
  fi
done
