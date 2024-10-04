#create a simple tiling test initialization file

#user input
scratch=/space/hall5/sitestore/eccc/crd/ccrp/users/rsc001/classic_canesm_test/test #directory to work in
init=if.nc #input initialization file to modify
len=3 #number of tiles to create
python_path=/fs/homeu2/eccc/crd/ords/ccrp/rsc001/miniconda3/envs/py3-base-clone/bin/python #path to a python environment with xarray and numpy
#end user input

#make extra tiles
cd $scratch
ncks --mk_rec_dmn tile $init -o temp1.nc
ncks -F -d tile,1 temp1.nc temp2.nc
convert_tiles() {
     j=$1
     ncap2 -s "tile(:)=tile(:)+${j}-1" temp2.nc temp_toadd_${j}.nc
}
for i in $(seq 1 $len)
do
     convert_tiles $i
done

#join the temp files together, fix the record dimension to finalize the merge and reset the tile dimension
ncrcat temp_toadd_*.nc temp4.nc
ncks --fix_rec_dmn tile temp4.nc init_with_tiles.nc
rm -rf temp*.nc

#setup the files variables to reflect the new tiles in python
cat << EOF > pyscript.py
#!${python_path}

import xarray as xr
import numpy as np
init = xr.open_dataset("${scratch}/init_with_tiles.nc")
init["nmtest"].values = np.where(init['FLND'].values > 0,((init['nmtest'].values*0)+${len}),((init['nmtest'].values*0))) 
init["FARE"].values[:,:,:] = (init["FARE"].values[:,:,:]*0+(1/${len}))
init.to_netcdf("${scratch}/tiled_${init}")

EOF

chmod 755 pyscript.py
./pyscript.py
rm -rf pyscript.py
rm -rf init_with_tiles.nc