# Utility Scripts to setup and test tiling and dynamic tiling

1. simple_tiling.sh: This script sets up a simple case of tiling for testing purposes by splitting a grid cell into three tiles of equal size. This script does not set dynamic tiling. It requires a pre-existing CLASSIC initialization file and a python environment with xarray and numpy.

2. step1_make_extra_tiles.job: This is an example of a job script that expands an entire init file to allow for dynamic tiling. The job scripts header is likely system specific, but as a general rule the files involved in this process will be too large to work with interactively. This is the first step to setup dynamic tiling.
    - Important: The script is set up to create 32 tiles to change the number of tiles created the integer values at lines 34, 36, and 44 need to be edited.

3. step2_setup.job: This is an example of a job script that sets up some extra filed in the init file needed for dynamic tiling. Again the job scripting is likely system specific.
    - Important: For an init with more or less than 32 tiles the integers at lines 43, and 61 need to be edited. To get the small testing file lines 76-82 need to be commented in and edited.

