# Dynamic tiling {#dyntiling}

1. @ref dyntilingoverview
2. @ref dyntilingsetup
3. @ref scriptstohelp

----

# An overview of dynamic tiling {#dyntilingoverview}

Dynamic tiling is a toolkit within CLASSIC that allows tiles to be created or removed from the simulation over the course of the run while preserving mass and energy balance. These subroutines at present can be used to simulate fire, harvest, and sub-grid scale heterogeneity (bare ground, and stands of different ages) in CLASSIC. Dynamic tiling is intended as a toolkit, for implementing complex sub-grid scale processes within the model, rather than a feature in itself (see: the documentation provided in dynamicTiling.f90 and tiledDisturbance.f90 for an overview of specific functions and their use). Potential users should put serious consideration into determining if a given process requires the use of dynamic tiling. 

In the case of disturbance CLASSIC can utilize either a composite (one tile) or mosaic (> 1 tile) representation of the land surface (Fig. 1). Note that dynamic tiling is one use case of the "mosaic" representation and should not be confused with other uses cases (i.e. using the mosaic representation to represent PFTs at the sub-grid level). The composite representation simulates average individual PFTs for each grid cell. A disturbance event takes an amount of C from the average individual PFT pools that is proportional to the areal fraction disturbed. For example, a complete harvest of 50 % of the grid cell thereby removes 50 % of the vegetation biomass. The mosaic representation using dynamic tiling splits the grid cell mid-simulation into multiple tiles representing fractional areas of the grid cell. Each tile receives the same meteorological forcing but contains its own average individual PFT. In this case, a complete harvest of an area corresponding to 50 % of the grid cell results in a 100 % reduction of the vegetation biomass in a new subgrid tile that covers 50 % of the grid cell (Fig. 1).

\image html "dyntiling_Curasi2024_1.png" "The composite (1 -tile) and mosaic (>1 tile) representations of disturbance implemented herein assuming a hypothetical scenario where 50% of a grid cell undergoes timber harvest. The fraction of a grid cell that is occupied by a tile is denoted above each tile. Tiles that are not active have a gray background (e.g. Tile 3 across all time steps). (From Curasi et al., 2024)"
\image latex "dyntiling_Curasi2024_1.png" "The composite (1 -tile) and mosaic (>1 tile) representations of disturbance implemented herein assuming a hypothetical scenario where 50% of a grid cell undergoes timber harvest. The fraction of a grid cell that is occupied by a tile is denoted above each tile. Tiles that are not active have a gray background (e.g. Tile 3 across all time steps). (From Curasi et al., 2024)"

In practice, a complex flow of logical statements manages the simulation. This constrains the number of tiles, complexity, and computational demand of the simulation (Fig 2).

\image html "dyntiling_Curasi2024_2.png" "Logical flow chart of tile management during a run with  dynamically tiled fire and harvest. (From Curasi et al., 2024)"
\image latex "dyntiling_Curasi2024_2.png" "Logical flow chart of tile management during a run with  dynamically tiled fire and harvest. (From Curasi et al., 2024)"

See Curasi et al., 2024 \cite Curasi2024-pd for more information.

# Setup and settings for fire and harvest with dynamic tiling {#dyntilingsetup}

## Dynamic tiling uses several job options switches.

1. dynamicTilingOn: set this to true for any simulation using dynamic tiling (i.e. spin up, or transient run)
2. trackTileAge: set this to true to track tile age (i.e. spin up, or transient run)
3. tileAgeReset: set this to true to set tile age to zero at the start of a spin up (i.e. only for the first spin up)
4. timberHarvest: set this to true to simulate timber harvest (i.e. only for the transient run)
5. timberHarvestFile: path to the timber harvest file
6. prescribedFire: set this to true to simulate wildfire (i.e. only for the transient run)
7. prescribedFireFile: path to the burned area file

## Dynamic tiling requires several parameters. 

1. The maximum number of tiles available (this is determined by the initialization file used to startup the model)
2. nTilepres: the number of small tiles to preserve for dynamic tiling (default value of 4 based on Canada domain testing, may require further testing for other domains and processes)
3. percentthreshold: the height cutoff for tiling as a percentage for dynamic tiling (default value of 0.16 based on Canada domain testing, may require further testing for other domains and processes)

## Dynamic tiling requires a special init file format which includes

1. 1 tile setup to run standard classic, with a tile fractional area of one
2. n tiles (i.e. the maximum number you plan to have available), with a tile fractional area of zero, all other attributes should match the first tile (point 1 above) except biomass carbon, etc. should be zeroed.
3. an integer field called tile_age containing zeroes
4. an integer field called control_vector with values of -1 for the standard tile (point 1 above), 1 for all other tiles (point 2 above), and 0 for any protected tiles (i.e. peatland or cropland tiles)  

## Dynamic tiling required driver files for

1. Timber harvest: An annual spatially explicit .nc file detailing the fractional area of the grid cell (0 - 1) harvested in a field called timber_harvest
2. Wildfire: An annual spatially explicit .nc file detailing the fractional area of the grid cell (0 - 1) burned in a field called prescribed_burned

# Scripts to help with setup {#scriptstohelp}

Two scripts are available for testing and setting up dynamic tiling. These scripts would need to be modified for novel use cases of this toolkit.

1. simple_tiling.sh: This script sets up a simple case of tiling for testing purposes by splitting a grid cell into three tiles of equal size. This script does not set dynamic tiling 
2. step(1-2)_setup.job: These scripts set up a full case of dynamic tiling. Step 1 creates extra tiles (i.e. sets the maximum number of tiles available for the simulation). Step 2 follows up by setting the fractional area "fare" of the newly created tiles to zero, and setting up the "control_vector" and "tile_age" fields.
