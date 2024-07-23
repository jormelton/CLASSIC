#!/bin/sh
# Script to launch CLASSIC model runs on either the supercomputers or the front-end clusters.

# Usage: Modify the "User specified parameter" section as necessary and then just execute this script 
#        on the platform chosen to do the run.

# The final output netCDF files will be stored in the directory "netcdf_files" under the user specified
# output directory.

# If a configure.R file exists in the user specified output directory, a job to run AMBER will be
# automatically launched on one of the ppps at the end of the model run.

# If an edifice.yaml file exists in the user specified output directory, a job to run Edifice will be
# automatically launched on one of the ppps at the end of the model run.

# Background:

# CLASSIC currently runs well in parallel on a single node, but not across multiple nodes.

# The work-around is to run the model on a subset of the domain on each node. The number of nodes
# required is automatically computed based on the number of land grid cells in the domain, the
# estimated time required to run the simulation and the maximum wallclock allowed per node.

# At the end of the run, the files from each node will be stored in separate directories of the form 
# "netcdf_files_XX", below the user specified output directory. Each directory will correspond to a subset 
# of the full domain where XX is numbered sequentially from 01, 02, etc. These are stitched together 
# to produce the full domain and will be stored in the "netcdf_files" directory.
#
# -------------------------
# User specified parameters, inputs and modules 
# -------------------------
#---------------------------------------------------------------------------------
module load openmpi/4.0.3
module load cdo/1.9.8
module load nco/5.0.6
module load netcdf-fortran-mpi/4.5.2
module load hdf5-mpi/1.10.6

## declaring the input parameters 
# If the job is to be submitted to a different cluster than the one running this script, 
# then the next two parameters need to be specified. Otherwise, they can be commented out.
# HDNODE/RUNPATH are normally set by the CCCma enviroment by default.

HDNODE=ppp

RUNPATH=/home/cseiler/scratch/cseiler/classic_production

# Location of output files. 
output_directory=$RUNPATH/transient_CRUJRAv2 # cseiler

# Location of job options file. 
# *** NB: This script checks all input files (as specified in the job options file).
#         Files that are not needed for the run must either be commented out or specified as an empty string.

job_options_file=$output_directory/job_options.txt
# Location of compiled CLASSIC executable.
# *** NB: This script runs the model by first ensuring that the proper environment is set up.
#         The executable MUST be compiled using the same environment by running the script 
#         ~rec001/public/classic/make_classic.sh in the same directory as the Makefile.

executable=/home/cseiler/scratch/cseiler/classic_code/CLASSIC/bin/CLASSIC_ppp

# Specify the row/column limits OR the lat/lon limits of the domain/sub-domain.
# If not specified, defaults are set for the full domain.
# In the case of regular grids, the "full domain" is assumed to be global and
# ranges from latitudes -58 to 90 in order to avoid processing over Antarctica.

# Projected grids.
# This option is used only if the job options file contains the namelist parameter: projectedGrid=.true.
# Rows range from 1 to nlat and columns 1 to nlon.
# row1=45 ; row2=85 ; col1=157 ; col2=214

# Regular grids.
# Lons typically range from 0 to 360, but will depend on what is used in the input files. 
# Lats are typically ordered South to North, but will also depend the order used in the input files.
# lat1=-58 ; lat2=90 ; lon1=0 ; lon2=360 

# Email to send job start/end/abort notifications.

email="your.name@ec.gc.ca"

# ===============================================================================================

### ---------------------------------------------
### Lines below may require editing as necessary.
### ---------------------------------------------

# A metric "phi" is used below as an estimate of the model's performance on a given platform for a typical model configuration. 
# *** If jobs time out, it may need to be adjusted (downwards), especially if options such as saving daily output are turned on.
#
# The metric is defined as the number of grid cells that can be run over the length of the simulation 
# (in years) per hour (i.e. gridcells*years/hour) and can be estimated by timing a (short) model run. 
# It is used to estimate the number of nodes required to run the entire simulation under the constraint 
# of the max wallclock time permitted on each node.
#
# For the Canada domain, 18300 grid cells can run for 2 years in ~0.5 hours.
# If A = 18300, B = 2, and C = 0.5, then A*B/C = 73200 gridcell-years/hour.
# Choose a somewhat lower number to be safe.

# For T63 we have 2444 grid cells when using fractional area coverage
# 
# Using 12 nodes and 40G memory it takes 15 minuts to complete 10 years when printing monthly outputs without the stitching 
# 2444 * 10 / 0.25 = 97760 or, if taken per node:
# 2444 * 10 / (0.25 * 12) = 8147


phi=8000 #60000  # CS: gridcells * yrs / hour (adjust) 
platform=ppp
max_wallclock=8

# ---------------------------------------
# Check and/or prepare directories/files.
# ---------------------------------------

# clear the screen
# /usr/bin/clear
# CS: I added this:
run_tmp=$output_directory

new_out=$output_directory
eval "$(cat $job_options_file | sed -n -e 's/[&!]/#/g; s/,/;/g; s/ *= */=/gp')"
output_directory=$new_out

flag=false

for file_var in $(compgen -v | grep -G '[Ff]ile')
do
  infile=$(eval echo \$$file_var)
  [ -n "$infile" -a ! -f "$infile" ] && echo $infile is not accessible. && flag=true
done

$flag && echo 'Error: Job options file contains paths to inaccessible file(s)' && exit -2

# Ensure model executable is accessible. 

[ -n "$executable" -a ! -f "$executable" ] && echo $executable is not accessible. && exit -3

# Set the location of various files such as standard/error output from execution of the job, 
# copies of scripts used for the run, etc. Contents may be useful for debugging purposes.

run_files_directory=$output_directory/run_files
rm -rf $run_files_directory
mkdir $run_files_directory
cd $run_files_directory

# Set the job name to the name of the directory containing the run.

runname=${output_directory##*/}

# -----------------------------------------------------------------------------------------------

# --------------------------------------------------
# Obtain grid lat/lon and/or row/column information.
# --------------------------------------------------

# Extract the ground cover mask from "init_file" to get grid-related information.
cdo -s -selvar,FLND $init_file GC.nc 2>/dev/null

# If the namelist parameter "projectedGrid" is set to ".true." in the job options file, 
# then following computations are based on rows/columns of a projected grid. Otherwise, 
# they are done based on lats/lons of a regular grid.

[ -n "$projectedGrid" ] && projectedGrid=$(echo $projectedGrid | tr '[:upper:]' '[:lower:]')

if [ "$projectedGrid" = '.true.' ] ; then

  [ -n "$lat1$lat2$lon1$lon2" ] && echo 'Subgrid limits lat1/lat2/lon1/lon2 not valid with projectedGrid = .true.' && exit -4

  # Get the number of rows/columns of the grid.

  nlat=$(ncdump -h GC.nc | fgrep "lat =" | cut -d' ' -f3)
  nlon=$(ncdump -h GC.nc | fgrep "lon =" | cut -d' ' -f3)

  # Set the row/column limits and/or defaults.
  
  [ -z "$row1" ] && row1=1 ; [ -z "$row2" ] && row2=$nlat ; [ $row2 -gt $nlat ] && row2=$nlat
  [ -z "$col1" ] && col1=1 ; [ -z "$col2" ] && col2=$nlon ; [ $col2 -gt $nlon ] && col2=$nlon

  # Calculate the number of land grid cells in the domain/sub-domain.
  
  total_land_cells=$(cdo -s -output -fldsum -setrtoc2,1.E-20,1.5,1,0 -setmisstoc,0 -selindexbox,$col1,$col2,$row1,$row2 GC.nc)

else

  [ -n "$row1$row2$col1$col2" ] && echo 'Subgrid limits row1/row2/col1/col2 not valid with projectedGrid = .false.' && exit -5

  # Set the lat/lon limits and/or defaults.
   
  lats=( $(ncks --cdl -C -v lat GC.nc | fgrep 'lat =' | tail -1 | sed -e 's/[;,]//g; s/^ *lat = //') )
  [ -z "$lat1" ] && lat1=${lats[0]} ; [ -z "$lat2" ] && lat2=${lats[-1]}
  [ $(echo "$lat1 < -58" | bc) == 1 ] && lat1=-58 && lat2=90
  [ $(echo "$lat2 < -58" | bc) == 1 ] && lat1=90 && lat2=-58

   lons=( $(ncks --cdl -C -v lon GC.nc | fgrep 'lon =' | tail -1 | sed -e 's/[;,]//g; s/^ *lon = //') )
   [ -z "$lon1" ] && lon1=${lons[0]}   ; [ -z "$lon2" ] && lon2=${lons[-1]}

  # Calculate the number of land grid cells in the domain/sub-domain.

  cdo -s -sellonlatbox,$lon1,$lon2,$lat1,$lat2 GC.nc GC_subdomain.nc
  total_land_cells=$(cdo -s -output -fldsum -setrtoc2,1.E-20,1.5,1,0 -setmisstoc,0 GC_subdomain.nc)

  # Get the row number (of the full domain) that corresponds to the first latitude of the sub-domain.

  lat1_subdomain=$(ncdump -v lat GC_subdomain.nc | fgrep 'lat =' | tail -1 | sed -e 's/,.*//; s/^ *lat = //')

  for i in ${!lats[@]}
  do
    [ $lat1_subdomain = ${lats[$i]} ] && row1=$((i+1))
  done

fi

# -----------------------------------------------------------------------------------------------

# -------------------------------------------------------------------------
# Determine the number of nodes, wallclock time, etc. required for the job.
# Also determine the number of grid rows to run on each node.
# -------------------------------------------------------------------------

# Compute the length of the run (years) based on information from the job options file.

run_length=$(echo "($readMetEndYear-$readMetStartYear+1)*$metLoop" | bc)

# Calculate the time required to do runs using the gridcell-years/hour metric.

total_time=$(echo "scale=2; $run_length*$total_land_cells/$phi" | bc)

# Estimate the number of nodes required. 

nodes=$(echo "$total_time/$max_wallclock" + 1 | bc)         # rounded up

# Loop to compute job parameters, giving the user an option to choose a different number of nodes.

flag=false

while :
do

#  /usr/bin/clear

  # Compute initial values of parameters used to estimate the amount of run time required on each node.

  grid_cells_per_node=$(echo "$total_land_cells/$nodes" | bc)
  run_time=$(echo "scale=2; $run_length*$grid_cells_per_node/$phi" | bc)
  
  # If the estimated run time is within 1/2 hour of the "max_wallclock", then it is safer to 
  # add an extra node and run fewer grid cells per node. 
  
  if (( $(echo "$max_wallclock-$run_time < 0.5" | bc -l) )) ; then
    grid_cells_per_node=$(echo "$total_land_cells/$((nodes+1))" | bc)
  fi
  
  # Get number of land grid cells in each row/lat of the grid. Note: cdo will only compute a zonal sum
  # for regular grids, so impose one on the data for projected grids, just for this computation.

  if [ "$projectedGrid" = '.true.' ] ; then
    land_cells_per_row=( $(cdo -s -output -zonsum -setrtoc2,1.E-20,1.5,1,0 -setmisstoc,0 -selindexbox,$col1,$col2,$row1,$row2 -setgrid,r${nlon}x$nlat GC.nc) )
  else
    land_cells_per_row=( $(cdo -s -output -zonsum -setrtoc2,1.E-20,1.5,1,0 -setmisstoc,0 -sellonlatbox,$lon1,$lon2,$lat1,$lat2 GC_subdomain.nc) )
  fi

  # Get the row indices where the cumulative number of land grid cells between the indices do not exceed the
  # number of grid cells to be run per node. So, e.g. if the number of land grid cells in rows 1-50 are less 
  # than $grid_cells_per_node, then the 1st row index is 50. And if the same is true for rows 51-100, then
  # the next row index is 100. And if there are only the 2 indices, then rows 101-<last row> contains the 
  # last set of land grid cells (i.e. the job is split across 3 nodes).
  
  sum=0; row_boundaries=( $((row1-1)) ) ; land_cells_per_node=()
  
  for i in ${!land_cells_per_row[@]}
  do
    sum0=$sum ; sum=$(( sum + land_cells_per_row[$i] ))
    if [ $sum -gt $grid_cells_per_node ] ; then
      row_boundaries+=( $((i+row1-1)) )
      land_cells_per_node+=( $sum0 )
      sum=${land_cells_per_row[$i]}
    fi
  done
  
  row_boundaries+=($row2)
  land_cells_per_node+=($sum)
  nodes=${#land_cells_per_node[@]}
  
  # Now that the number of nodes is determined, compute the wallclock time per node for the job.
  # If the estimated run time is within 1/2 hour of the wallclock time, then it is safer to 
  # add an extra half-hour as long as the total doesn't exceed the "max_wallclock".
  
  grid_cells_per_node=$(echo "$total_land_cells/$nodes" | bc)
  half_hour_intervals=$(echo "$run_length*$grid_cells_per_node*2/$phi + 1" | bc) # rounded up
  
  if (( $(echo "$half_hour_intervals/2-$run_time < 0.5" | bc -l) && $half_hour_intervals < $max_wallclock*2 )) ; then
    half_hour_intervals=$((half_hour_intervals+1))
  fi
  
  run_time=$(echo "scale=2; $run_length*$grid_cells_per_node/$phi" | bc)
  wallclock=$( printf '%d:%02d:00\n' $(( half_hour_intervals/2 )) $(( (half_hour_intervals*30)%60 )) )

  # Output job parameters to the screen and obtain user feedback.
  
  echo "Total number of land grid cells: $total_land_cells"
  echo "Length of run (years): $run_length"
  echo
  echo "Total time required (hours): $total_time"
  echo "Number of nodes required: $nodes"
  echo "Estimated amount of time required per node (hours) = $run_time"
  echo "Amount of time requested per node (H:MM:SS) = $wallclock"
  echo "Maximum wallclock (hours): $max_wallclock"
  echo 
  read -p 'Choose one of the following options:

  - Enter/Return to continue with the above job configuration
  - Redo configuration by entering a different number of nodes to use (approximate) 
  - Ctrl-C to cancel

  Input: '

  [ -z "$REPLY" ] && break

  while [[ ! $REPLY =~ ^[0-9]+$ || $REPLY = 0 ]]
  do 
    read -p "Only positive integers are allowed. Try again: "
  done

  nodes=$REPLY ; flag=true

done

# Allow user to also set the wallclock time requested per node to the max allowed, 
# if requesting a different number of nodes.

if $flag ; then
  echo
  read -p "Override wallclock time requested per node to the max of $max_wallclock hours (y or any other key to skip)?"
  if [[ $REPLY == y* ]] ; then
    wallclock="$max_wallclock:00:00"
    echo
    echo "Amount of time requested per node (H:MM:SS) = $wallclock"
  fi
fi

# -----------------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------------
# Construct the command lines used to run the model. Also save a table identifying the row/lat 
# boundaries associated with each node. These can be used to reconstruct the full domain.
# --------------------------------------------------------------------------------------------

# Since parameters passed to the model are different depending on the type of grid, the appropriate command line is constructed
# first and saved to a variable. Note that the -host option must be specified otherwise all commands will target
# the same node. The hosts can be obtained from $PBS_NODEFILE at runtime.

if [ "$projectedGrid" = '.true.' ] ; then

  printf "%-20s %-20s %-20s %-20s\n" 'Node Number' 'First Row' 'Last Row' 'Number of Grid Cells' > domain_partitions.txt

  for i in ${!land_cells_per_node[@]}
  do
    printf "%-20d %-20d %-20d %-20d\n" $((i+1)) $((row_boundaries[$i]+1)) ${row_boundaries[$((i+1))]} ${land_cells_per_node[$i]} >> domain_partitions.txt
    command_lines+="time mpirun -n=40 -host \$host$i run_model_script $((i+1)) $col1 $col2 $((row_boundaries[$i]+1)) ${row_boundaries[$((i+1))]} &\n"
  done

else

  # Compute 1/2 the difference between each latitude (only valid for 2nd to last latitude).

  lats=( $lat1 ${lats[@]} )

  for i in ${!lats[@]}
  do
    delta_lat+=( $(echo "(${lats[$((i+1))]} - ${lats[$i]})/2" | bc -l) )
  done

  printf "%-20s %-20s %-20s %-20s\n" 'Node Number' 'First Lat' 'Last Lat' 'Number of Grid Cells' > domain_partitions.txt

  # Compute the boundaries for each latitude band and use these on the command lines. Using boundaries half-way between 
  # latitudes prevents the possibility of round-off errors causing problems.

  boundaries=( $(printf "%.4f" $lat1) )

  for i in ${!land_cells_per_node[@]}
  do

    if [ $i -eq $(( ${#land_cells_per_node[@]} - 1)) ] ; then
      boundaries+=( $(printf "%.4f" $lat2) )
    else
      boundaries+=( $(printf "%.4f" $(echo "${lats[${row_boundaries[$((i+1))]}]} + ${delta_lat[${row_boundaries[$((i+1))]}]}" | bc -l)) )
    fi

    printf "%-20d %-20.4f %-20.4f %-20d\n" $((i+1)) ${boundaries[$i]} ${boundaries[$((i+1))]} ${land_cells_per_node[$i]} >> domain_partitions.txt
    command_lines+="time srun --nodes=1 --ntasks=40 run_model_script $((i+1)) $lon1 $lon2 ${boundaries[$i]} ${boundaries[$((i+1))]} &\n"

  done

fi

command_lines=$(printf "$command_lines")
echo $command_lines

echo
cat domain_partitions.txt
echo

# -----------------------------------------------------------------------------------------------

# ----------------------------------------
# Construct the script and submit the job.
# ----------------------------------------

# Use of mcp appears to give the best performance, but could use other utilities (e.g. sscp). 
# copy=mcp # CS: mcp not found!
copy=cp

cat <<endjob > CLASSIC_${runname}.sh
#!/bin/sh
#SBATCH --account=def-cseiler-ab 
#SBATCH --nodes=$(( $nodes + 1))
#SBATCH --ntasks-per-node=40
#SBATCH --exclusive
#SBATCH --mem=90G
#SBATCH --time=$wallclock
#SBATCH --job-name=$runname
#SBATCH --output=$run_files_directory/${runname}_$(date +%F_%H-%M-%S)_${HDNODE#*-}.out
#SBATCH --error=errors_CLASSIC
#SBATCH --mail-user=$email
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

module load openmpi/4.0.3
module load cdo/1.9.8
module load nco/5.0.6
module load netcdf-fortran-mpi/4.5.2
module load hdf5-mpi/1.10.6

cd $run_files_directory

cat <<'endcat' > run_model_script
#!/bin/bash

cd \$TMPDIR

echo "My SLURM_LOCALID is:" \$SLURM_LOCALID

if [ "\$SLURM_LOCALID" = 0 ] ; then

  # Only done for 1 MPI task per node.

  # Create run directory on tmp and get local copy of restart file.
  # Also modify and save a copy of the job options file to use tmp for the output_directory on each compute node.
  # NB: For each PBS job, tmp is named the same on all compute nodes, but safer to evaluate tmp during execution on each node.

  mkdir \$TMPDIR/$runname

  $copy $rs_file_to_overwrite $runname/rsFile_modified.nc
  sed "/output_directory/s|'.*'|'\$TMPDIR/$runname'| ; /rs_file_to_overwrite/s|'.*'|'\$TMPDIR/$runname/rsFile_modified.nc'|" $job_options_file > $runname/job_options.txt

  # NB: Work-around to mitigate slow I/O reads of met files: 
  #     1) Use ncks (with large chunk cache size) to extract only the lat/time slice required on each node into tmp.
  #        Since tmpfs space is limited, using a Lempel-Ziv deflation/compression level of 1 greatly reduces the file sizes.
  #        Note that performance of CLASSIC on the compressed files can be impacted unless the chunk sizes (in lat/lon) are recduced to 1.
  #     2) Note that the -F option is used to enable Fortran indexing, which is required when the lats are rows (integers). 
  #        When the lats are reals (i.e. latitudes in degrees, the -F is ignored).
  #     3) Use of the --no_abc option is necessary, otherwise the order of the variables is changed and this causes problems with
  #        the canada domain!?
  #     4) Modify the job options file accordingly.

# ifiles='$metFileFss $metFilefracFsf $metFileFdl $metFilePre $metFileTa $metFileQa $metFileUv $metFilePres' 
#  for ifile in \$ifiles ; do
#    ofile=\${ifile##*/}
#    ncks -h -F --no_abc -L1 --cnk_csh=1000000000 --cnk_map=dmn --cnk_plc=g3d --cnk_dmn=lat,1 --cnk_dmn=lon,1 \
#         -d lat,\$4,\$5 -d time,${readMetStartYear}0000.0,${readMetEndYear}1232.0 \$ifile \$ofile
#    sed "s|\$ifile|\$TMPDIR/\$ofile|" $runname/job_options.txt > $runname/opts.txt
#    mv $runname/opts.txt $runname/job_options.txt
#  done

# Get listing of met files.
#  ls -alh

fi

# Run the model (all MPI tasks per node).

echo "Execution begins"
$executable $runname/job_options.txt \$2/\$3/\$4/\$5
echo "Execution ends"

# Copy files to the temporary run directory (1 MPI task per node).
# No need to delete files on tmpfs (should be done by the system).

if [ "\$SLURM_LOCALID" = 0 ] ; then
  run_directory=netcdf_files_\$(echo 0\$1 | tail -c3)
  mv $runname \$run_directory
  $copy -r \$run_directory $run_tmp # this copies model output from virtual to physical 

fi
endcat

chmod u+x run_model_script

# Distribute the execution of the model across all nodes.
# On a DRA cluster, $SLURM_NODELIST lists the number of nodes like this:
# bc[11317,11320,11335]
# The loop below efines the name of each node, such that
# host0=bc11317
# host1=bc11320 etc.
# Note that loop below assumes that each node name starts with the string "bc".

IN=\$SLURM_NODELIST

nodeList=\$(echo \$IN | tr "]" " ")
nodeList=\$(echo \$nodeList | tr "[" " ")
nodeList=\$(echo \$nodeList | tr "bc" " ")
nodeList=\$(echo \$nodeList | tr "," "\n")

i=-1
for nodeID in \$nodeList
do
    i=\$(( i + 1 ))
    eval host\$i=bc\$nodeID
done

echo 'Executing CLASSIC'
$command_lines
wait

# Save a copy of the modified job_options file.

cp $run_tmp/netcdf_files_01/job_options.txt $run_files_directory

# Ensure that the temporary directory has correct permissions to allow scrubbing by a group account. 
# Also create links in temporary/run_files directories to each other. 

if [[ $run_tmp != $output_directory ]] ; then 
  cd $run_tmp
  find . -type d -exec chmod 755 {} +
  chmod -R g+rw .
  ln -s $run_files_directory .
  ln -s $run_tmp $run_files_directory
fi
# If necessary, stitch row/lat bands split across multiple output directories onto the full domain.

cd $output_directory
echo 'Executing classic_stitch_netcdf.sh'
chmod +x /home/cseiler/classic/classic_production/templates/classic_stitch_netcdf_dra.sh
time /home/cseiler/classic/classic_production/templates/classic_stitch_netcdf_dra.sh $output_directory 40

# # If a configure.R file is present in the output directory, then submit job to run AMBER.

# front_end=\$HDNODE
# [ \$HDNODE == banting ] && front_end=ppp3
# [ \$HDNODE == daley ] && front_end=ppp4

# if [ -f $output_directory/configure.R ] ; then
  # ~rec001/public/classic/amber.sh -c \$front_end $output_directory
# fi

# # If an edifice.yaml file is present in the output directory, then submit job to run Edifice.
# if [ -f $output_directory/edifice.yaml ] ; then
  # /home/rjm001/code/generalTools/classic_run_scripts/edifice.sh -c \$front_end $output_directory
# fi

endjob

#--------------------------------------------------
# clean up and submit the job
#---------------------------------------------------

# Clean up.

rm -f GC.nc GC_subdomain.nc

# Submit the job.

sbatch CLASSIC_${runname}.sh
   
echo
echo 'Job submission is complete.'
echo 
echo 'Check job status with:' 
echo 'sq -u cseiler'
echo
echo 'Check job output files for model text and error messages in:'
echo $run_files_directory
echo

exit