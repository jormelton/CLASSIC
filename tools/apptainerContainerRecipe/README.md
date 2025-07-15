[[_TOC_]]

# Building CLASSIC container (Steps based on apptainer-icetracker project)

Step 1: 
Log into gpsc using SSH. If you do not have a SSH key for gpsc, you will need to make one. If you do not know how to create a SSH key, use the link here to help you. Do not forget to add the ssh key details to gitlab and your config file.

https://docs.github.com/en/authentication/connecting-to-github-with-ssh/generating-a-new-ssh-key-and-adding-it-to-the-ssh-agent#generating-a-new-ssh-key-for-a-hardware-security-key

```bash
ssh gpsc 
```

Step 2:
 Once you are in gpsc you need to go to your CLASSIC container folder using its specifc path 

```bash
 cd /space/hall5/sitestore/eccc/crd/ccrp/users/your_specific_user_name/rest_of_path_the_parent_directory_of_your_CLASSIC_repo/CLASSIC/tools/apptainerContainerRecipe
```

Step 3:
 Make sure you store your files correctly. Particularly, your def, sbatch and Makefile. If you are pulling the files from git, then the files can remain untouched. 


Step 4: 
To submit a job, use the following prompt in terminal. Once you put in this prompt in, you will get a output with the slurm-job_id_number. This slurm-job_id_number will be useful to monitor progress of your image that is being built.

```bash
sbatch --cluster=gpsc7 --account=eccc_crd make.sbatch
```

Step 5: 
To make sure your image is built, wait until you get the last line "filename.sif is complete". Use the following line to monitor progress

```bash
tail -f slurm-job_id_number.out
```

Step 6:
Once your image is built, you can connect to an interactive job. To do so, use the following line in terminal

```bash
srun --ntasks=1 --cpus-per-task=40 --time=01:00:00 --comment="tmpfs_size=90%" --cluster=gpsc7 --account=eccc_crd --comment="image=registry.maze.science.gc.ca/ssc-hpcs/generic-job:ubuntu24.04" --pty bash -i
```
Step 7: 
You might get a warning/error message regarding TMPDIR, you can ignore it. Now you can create your mounts and run the images, passing in the images and output. 

```bash
unset SINGULARITY_BINDPATH
unset APPTAINER_BINDPATH
apptainer shell --no-mount bind-paths --bind /space/hall5/sitestore/eccc/crd/ccrp/users/rjs001/classic_ops/CLASSIC:/work_zone/classic_tmp --bind /space/hall5/sitestore/eccc/crd/ccrp/users/rjs001/classic_ops/quick_start_test_runs/test_2_AU-Tum_only:/work_zone/runs_tmp CLASSIC_container.sif
```
Note: Use the correct paths for your case - the one above is an example 

# Running the Quick Start Scripts

This document will walk through the basic setup, compilation, and running of CLASSIC at FLUXNET sites.

## Requirements

This guide assumes the reader is using a Linux machine (or environment that emmulates Linux such as Windows Subsystem for Linux (WSL)) and that they have Apptainer (previously named Singularity) and tar installed. Linux installation information for Apptainer can be found [here](https://apptainer.org/docs/admin/1.3/installation.html#install-unprivileged-from-pre-built-binaries) and tar can be installed from [here](https://www.gnu.org/software/tar/). If you are uisng a Windows or Mac machine, there is information on installing Apptainer for those environments [here](https://apptainer.org/docs/admin/1.3/installation.html#installation-on-windows-or-mac).

## Obtaining the Source Code

The first step is setting up a directory structure to work in. For this guide, we will work in a directory located at `/home/classic_ops`. Which can be navigated to using the following command:
```
cd /home/classic_ops
```

The CLASSIC repository, which contains the source code, is hosted on GitLab and can be cloned with:
```
git clone https://gitlab.com/cccma/CLASSIC.git
```

If you are familiar with git’s workflow and wish to contribute to the codebase in the future, then it is a good idea to first fork a copy to your own GitLab account. Once you have a fork, you can clone the repository with:
```
git clone https://gitlab.com/_your_gitlab_username_/CLASSIC.git
```

Once the cloning process is complete, there should be a directory titled CLASSIC, located in your directory like:
```
/home/classic_ops/CLASSIC
```

## Obtaining other necessary files

All other necessary files are found on Zenodo in the form of compressed packages. We will use the tar command to unpack them beside the CLASSIC repository.

Navigate to the [CLASSIC community Zenodo](https://zenodo.org/communities/classic/records?q=&l=list&p=1&s=10&sort=newest) page and download the FLUXNET, and CLASSIC_container tar files.

Your directory should now contain the following:
```
/home/classic_ops/CLASSIC
/home/classic_ops/CLASSIC_container.tar.gz
/home/classic_ops/FLUXNET.tar.gz
```

From the `/home/classic_ops` directory, we will decompress the tarballs and move the decompressed files to the locations used within the quick start scripts. We will have to make some of these locations first as well. The following list of commands will accomplish this:
```
tar xzvf CLASSIC_container.tar.gz
tar xzvf FLUXNET.tar.gz

mv CLASSIC_container.sif CLASSIC/tools/apptainerContainerRecipe/

mkdir CLASSIC/inputFiles/CO2
mv FLUXNET/TRENDY_v13_CO2_1700-2023_GCP2024.nc CLASSIC/inputFiles/CO2/

mv FLUXNET/Ncycle CLASSIC/inputFiles/
mv FLUXNET/meteorology CLASSIC/inputFiles/
mv FLUXNET/FLUXNETsites_obs CLASSIC/inputFiles/
rm -r FLUXNET/
```

## Using the container

Navigate to the CLASSIC root directory. The rest of this guide will assume that you are located in this directory:
```
cd /home/classic_ops/CLASSIC
```

While the quick start scripts discussed later in this guide are set up to execute container commands on behalf of the user, understanding how the basic container commands work can be handy to help solve any issues that come up. This may be necessary as the version of Apptainer being used and the Operating System you are working in can impact how to form the Apptainer commands. As we cannot anticipate and cover all possible cases within this guide, we recommend referring to the Apptainer documentation for assistance in figuring out what may work best for your setup: [Apptainer](https://apptainer.org/docs/user/main/quick_start.html). 

You may need to update the container commands in the scripts used throughout this guide in accordance with what works for your environment. However, the commands are all formulated the same way throughout the scripts and will therefore be easier to spot.

We will go through the basics of how these commands are set up here. In general, the `apptainer exec` commands will be used the most often, these generally follow this format: `apptainer exec <path to CLASSIC container>`. However, some flags can be added to this command to help limit the possibility of impacting directories outside of those strictly needed for running CLASSIC in the container. For example, we can mount the CLASSIC directory to a chosen directory path within the container and check its contents with the following command:

```
apptainer exec --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif ls /work_zone/classic_tmp
```

Here the `--no-mount` flag followed by the `bind-paths` option tells the container not to mount any paths that may have been set as defaults for apptainer in your environment (this might not be necessary to do for your set up but can usually be left in just in case). The `--bind` flag followed by `<path outside container>:<chosen path inside container>` tells the container to mount the contents of `<path outside container>` to the location `<chosen path inside container>` within the container (you can make up any location you want). This means you will have to navigate to the `<chosen path inside container>` to access relevant material within container commands that have such a bind mount active (hence providing `/work_zone/classic_tmp` to the `ls` command above).

The scripts used in this guide will be creating one or two bind mounts within the container: `/work_zone/classic_tmp` for the directory of the CLASSIC repository and `/work_zone/run_tmp` for the directory of the user's CLASSIC model run. Within the following scripts, these commands will frequently appear like this:

```
apptainer exec  --no-mount bind-paths --bind $rootdir:$runtime_rootdir --bind $runfolder:$runtime_outdir $rootdir/tools/apptainerContainerRecipe/CLASSIC_container.sif $runtime_rootdir/bin/$exec $runtime_outdir/$current/job_options_file.txt 0/0
```

You can see the same `apptainer exec` command and related flags, however, these are now accompanied by text starting with `$`. These are the `bash` syntax methods for accessing variables which we have assigned to be the `<path outside container>` for the CLASSIC repository and user's CLASSIC model run directory, as well as the `<chosen path inside container>` for the `/work_zone/classic_tmp` and `/work_zone/run_tmp`. We will show how to run the same command as above outside of the script in a later section of this guide. 

If you are comfortable with Apptainer and operating on a command line, you may also choose to shell into the container to run some commands. You can shell into the container using the following command, which also includes bind mounts:

```
apptainer shell --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp --bind /home/classic_ops/quick_start_test_runs/all_sites_container_test_1:/work_zone/run_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif
```


## Compiling the CLASSIC model

We will compile the CLASSIC model using the container. A good first step is to make sure the work space is clean. This can be done with the following command (recall that we are still assuming the user is located in the `/home/classic_ops/CLASSIC` directory):

```
apptainer exec --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif make -C /work_zone/classic_tmp mode=serial clean
```

You can see that the bind mounts are being used within the container and we therefore have to tell the `make` command to use the right directory within the container (`-C /work_zone/classic_tmp`). Now we can compile the CLASSIC model with the following command:

```
apptainer exec --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif make -C /work_zone/classic_tmp mode=serial
```

Note that you may see the following warning appear on the command line as this command runs:

```
src/driver/prepareOutputs.f90:2032:26:

 2032 |   subroutine ctem_daily_aw (lonLocalIndex, latLocalIndex, nltest, nmtest, iday, ncount, nday, &
      |                          ^
note: variable tracking size limit exceeded with ‘-fvar-tracking-assignments’, retrying without...
```

this is a known response by the compilation process and is not a cause for concern. 


## Setting up FLUXNET site-level runs

The container is primarily designed to support site-level CLASSIC runs and the steps and scripts described in this guide are dedicated to that purpose. To prepare for a site-level run, we will first need to create a directory for the model to operate on using this command (you could name it whatever you wish):

```
mkdir ../quick_start_test_runs/all_sites_container_test_1
```

Now we can begin preparing this directory for the CLASSIC model by running a script. The first script we will use is `prep_jobopts.sh` which is located in the `tools/siteLevelFLUXNET` directory of the CLASSIC repository. This script has one required input and one optional input. The required input is the path to the directory we want to run the model in, which we created above, and the optional input is a flag indicating the model should run with the Nitrogen Cycle active. We will run without the Nitrogen cycle for this guide, but if you wish to use it then you would add `-ncycle on` to the end of the next command. The command to prepare our directory with this first script is as follows:

```
tools/siteLevelFLUXNET/prep_jobopts.sh /home/classic_ops/quick_start_test_runs/all_sites_container_test_1
```

This script will generate the necessary subdirectories and files that the subsequent scripts and the CLASSIC model expect. One particular file of note is the `job_options_file.txt` files that are created for each site that is being run. The `job_options_file.txt` holds the different settings read in by the CLASSIC model.

There are container commands present within `prep_jobopts.sh` so the script does not need to be run within the container.


## Running CLASSIC over FLUXNET sites

### Running all sites with the batch script (recommended)

To run the model on all the sites we have prepared, we will use our second script. The `run_sites.sh` script located in the `tools/siteLevelFLUXNET` directory of the CLASSIC repository iterates through all sites prepared in the given input directory and runs the model for those sites. This script has one required input which is the path to the directory we created to run the model in (and on which we just ran `prep_jobopts.sh`).The command to perform the site-level model runs with this second script is as follows:

```
tools/siteLevelFLUXNET/run_sites.sh /home/classic_ops/quick_start_test_runs/all_sites_container_test_1
```

This script is effectively running the last command listed in the [Using the container](#using-the-container) section for every site set up in `/home/classic_ops/quick_start_test_runs/all_sites_container_test_1`.

All model restart files (these are part of the files needed to initialize a model run) are provided in a ‘pre-spunup’ state. Still, running all sites can be a lengthy process on older machines, and sometimes you may not want or need all of them. To reduce the number of sites being run, remove the undesired site directories from `inputFiles/FLUXNETsites_12PFT` in the CLASSIC repository. For example, if you don’t need to run site `DK-Sor`, you could move it up one directory level for the time being:

```
mv inputFiles/FLUXNETsites_12PFT/DK-Sor inputFiles
```

This would simply move the site out of the way, and it could be placed back into the `inputFiles/FLUXNETsites_12PFT` directory when needed.


### Running individual sites (advanced)

You also have the option of running a site individually and independently of the `run_sites.sh` script. To do this, you first need a site directory set up as is done by the `prep_jobopts.sh` script described in the [Setting up FLUXNET site-level runs](#setting-up-fluxnet-site-level-runs) section earlier. The CLASSIC model can then be run for a single site by directly referencing the job options file for that particular site. The commands to do so take the general form of: `<path to the CLASSIC binary> <path to job options file for that site> <Longitude/Latitude of the site>`. Since this is a site-level simulation the shorthand 0/0 or 0/0/0/0 can be used in place of the actual longitude and latitude of the site. We run this command in the container, which is the same command mentioned at the end of the [Using the container](#using-the-container) section, however we will clear the bash syntax and write out our paths to use the command from our command line like so:

```
apptainer exec --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp --bind /home/classic_ops/quick_start_test_runs/all_sites_container_test_1:/work_zone/run_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif /work_zone/classic_tmp/bin/CLASSIC_serial /work_zone/run_tmp/AU-Tum/job_options_file.txt 0/0
```

If you are shelled into the container with the appropriate bind mounts (as described at the end of the [Using the container](#using-the-container) section) you can drop the exec command components and run:

```
/work_zone/classic_tmp/bin/CLASSIC_serial /work_zone/run_tmp/AU-Tum/job_options_file.txt 0/0
```

More information on running CLASSIC can be found in the [CLASSIC manual](https://cccma.gitlab.io/classic/index.html).


## Processing output

Whether you ran multiple sites with the `run_sites.sh` script, or a single site individually, the output can be found in `outputFiles/{sitename}` which is a subdirectory that was created within the directory created for the site-level runs (so `/home/classic_ops/quick_start_test_runs/all_sites_container_test_1/outputFiles/{sitename}` in this case). These outputs are in the form of netCDF files. More information on netCDF can be found [here](https://www.unidata.ucar.edu/software/netcdf/), but briefly, it is a machine-agnostic array-oriented form of data storage.

A script is provided to convert this data to csv format, which may be easier to work with if unfamiliar with netCDFs, as well as generate plots of several output variables against observational values of those variables. This is the `process_outputs.sh` script located in the `tools/siteLevelFLUXNET` directory of the CLASSIC repository. It iterates over sites that were prepared in the given model run directory, creates a csv format version of the site output, and plots that output (the plotting will be described in more detail shortly). The script is run with:

```
tools/siteLevelFLUXNET/process_outputs.sh /home/classic_ops/quick_start_test_runs/all_sites_container_test_1
```

Note that as with the `run_sites.sh` script, the `process_outputs.sh` script can take a long time to run (longer even!). Additionally, there are some errors and warnings produced by the `process_outputs.sh` script, which are expected and do not mean that the processing has failed. For example, when running the script when there are no output csv or plot directories already present, errors will occur from removal commands that clean up such directories in the instance that they were there. Additionally, if not all sites were run with the `run_sites.sh` script (such as if you just ran one site individually), then the files used for plotting will produce errors when iterating through the sites that were not run. Lastly, the plotting files will also produce warnings regarding missing text which is also expected.

The `process_outputs.sh` script performs plotting by running some other python scripts and a python [Jupyter Notebook](https://docs.jupyter.org/en/latest/#what-is-a-notebook) and saving the output in the `outputFiles/plots` subdirectory it creates. The python scripts produce some png images that provide details on locations and categorization of the sites included in the chosen model run directory. The Juptyer Notebook is used to plot timeseries and other details of various model output variables (ex. air temperature, gross primary productivity, precipitation) for each site. If observational data is available for the site, the Notebook will include that in the timeseries plots for comparisons as well as produce cross plots of the model output versus the observations. Because the Notebook is reused for each variable at each site, the output of the Notebook is saved in html files for each variable before the Notebook is cleared and used for the next variable. Thus the result is a series of html files with plots of each variable for each site. The `process_outputs.sh` script also produces an `index.html` file that is included in the `outputFiles/plots` directory to assist in navigating through all of the plots (both png and html files), although all files are viewable without the `index.html` file. 

To view all of the plotting files produced by the `process_outputs.sh` script, first navigate to the file folder that contains the relevant files (so `/home/classic_ops/quick_start_test_runs/all_sites_container_test_1/outputFiles/plots` in this case) on your desktop. If you select the `index.html` file, this should open a browser which shows the directory tree of the `outputFiles/plots` directory and allows you to navigate into subdirectories of each site and view the html files containing plots of the associated model output variables. Alternatively, you may navigate to the specific png or site level variable output html files and open those individually from your file folder.


## Building CLASSIC doxygen documentation

CLASSIC uses Doxygen as it's documentation tool. This guide will not explain Doxygen in detail, however it's general documentation can be found [here](https://www.doxygen.nl/manual/index.html). You can generate the CLASSIC Doxygen documentation for yourself via the container using the following command:

```
apptainer exec --no-mount bind-paths --bind /home/classic_ops/CLASSIC:/work_zone/classic_tmp tools/apptainerContainerRecipe/CLASSIC_container.sif /bin/bash -c "cd /work_zone/classic_tmp && doxygen Doxyfile"
```

