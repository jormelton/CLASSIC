The scripts contained in this folder enable the user to compile and run CLASSIC on a Digital Research Alliance Cluster. The scripts were tested on the Beluga cluster, for a global run at a T63 resolution. A full historical run including the spinup takes about 8 hours using about 14 nodes.

Ensure that the _FillValue attribute of the input netcdf files matches the actual missing value. At the time of writing, this was not the case for the initialization file and the population density file. To fix the problem, do: 

ncatted -a _FillValue,FLND,o,f,NaN rsFile.nc rsFileTest.nc
ncatted -a -999.f,FLND,o,f,0.0 rsFileTest.nc rsFileTest02.nc
ncatted -a _FillValue,FLND,o,f,0.0 rsFileTest02.nc rsFileTest03.nc

Apply the same commands to the population density file.

More information on Digital Research Alliance can be found here:
https://docs.alliancecan.ca/wiki/Technical_documentation

