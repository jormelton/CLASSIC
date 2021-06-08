# Makefile for CLASSIC.

# Usage:

# make mode=<mode> debug=<debug> r4=<r4>

#   or, for the default mode, just:

# make

# where <mode> is:
#
# serial           - compiles code for serial runs using the GNU compiler on the local platform (default)
# parallel         - compiles code for parallel runs using the GNU compiler on the local platform
#
# supercomputer    - compiles code for parallel runs using the Intel compiler on the ECCC supercomputers
# ppp              - compiles code for parallel runs using the Intel compiler on the ECCC front-ends
#                    *** NB: Before running make, support for the parallel netCDF library must first be enabled 
#                            using this command:
#                            . ssmuse-sh -x hpco/exp/hdf5-netcdf4/parallel/openmpi-3.1.2/static/intel-19.0.3.199/01
# ppp_serial       - compiles code for serial runs using the GNU compiler on the ECCC front-ends
#                    *** NB: Before running make, support for the parallel netCDF library must first be enabled 
#                            using these commands:
#                            unset CPATH
#                            . ssmuse-sh -x hpco/exp/hdf5-netcdf4/serial/static/gnu-4.8.5/01
# ppp_serial_intel - compiles code for serial runs using the Intel compiler on the ECCC front-ends

# where <debug> is:
# on               - enables compiler switches for debugging, otherwise "off" if not defined (default)
#                    *** NB: Intel compiler may catch more uninitialized variables than gfortran since it 
#                            supports the initialization of allocatable arrays to NaNs.

# where <r4> is:
# on               - compiles the code with default real type set to 4-bytes long, 
#                    otherwise "off" if not defined (i.e. 8-bytes is the default)

# The "cray" mode uses the native Cray compiler on the supercomputers. 
# It still requires testing and debug/r4 switches are not yet supported.

# ==================================================================================================================

# Modifications: 
#   Ed Chan, Feb 2021.
#     - Added option to compile reals in 32-bit precision instead of 64-bit.
#     - Stopped initializing variables to zero by the compiler.
#   Ed Chan, Nov 2020.
#     - Added debugging options.
#     - Added serial mode for ppp Intel compiler. 
#   Ed Chan, Mar 2020.
#     - Added separate serial modes for ppp and singularity container.
#     - Updated supercomputer mode to use skylake specific compiler option.
#   Ed Chan, Feb 2020.
#     - Updated serial mode to use netCDF4/HDF5 libraries as for the other modes.
#   Ed Chan, Dec 2019.
#     - Revised supercomputer/ppp compiler/linker options, which are now the same on both platforms.
#     - On ppp, support for the parallel netCDF library must now be enabled PRIOR to running make.
#   Ed Chan, Sep 2018.
#     - Updated various compiler options.
#     - Added "cray" and "ppp" modes.
#     - All objects go into directories specific to the mode used.
#     - All executable names are labelled with the mode appended.

# Object files
OBJ = classicParams.o ctemStateVars.o classStateVars.o generalUtils.o peatlandsMod.o \
	fileIOModule.o ctemUtilities.o calcLandSurfParams.o groundAlbedo.o mvidx.o fourBandAlbedo.o \
	SNOW_ALBVAL.o SNOW_TRANVAL.o snowAlbedoTransmiss.o soilHeatFluxPrep.o waterInfiltrateUnsat.o \
	canopyInterception.o waterFlowNonInfiltrate.o snowAging.o  energyBudgetPrep.o waterInfiltrateSat.o canopyAlbedoTransmiss.o \
	classGatherScatter.o waterFlowInfiltrate.o snowSublimation.o energBalVegSolve.o waterCalcPrep.o methaneProcesses.o \
	ctemGatherScatter.o applyAllometry.o photosynCanopyConduct.o canopyWaterUpdate.o \
	atmosphericVarsCalc.o canopyPhaseChange.o iceSheetBalance.o waterUnderCanopy.o energBalNoVegSolve.o errorHandler.o classGrowthIndex.o \
	DIASURFZ.o screenRelativeHumidity.o pondedWaterFreeze.o snowTempUpdate.o checkWaterBudget.o energyBudgetDriver.o DRCOEF.o SLDIAG.o waterUpdates.o snowHeatCond.o \
	radiationDriver.o waterBudgetDriver.o FLXSURFZ.o snowInfiltrateRipen.o snowMelt.o soilWaterPhaseChg.o soilProperties.o energyWaterBalanceCheck.o snowAddNew.o \
	soilHeatFluxCleanup.o waterBaseflow.o  balanceCarbon.o autotrophicRespiration.o phenolgy.o  \
	turnover.o mortality.o disturb.o competitionMod.o landuseChangeMod.o \
	allocateCarbon.o heterotrophicRespirationMod.o soilCProcesses.o tracer.o ctemDriver.o outputManager.o \
	prepareOutputs.o  modelStateDrivers.o readFromJobOptions.o metModule.o mainCore.o main.o xmlParser.o \
	xmlManager.o n_processes.o bnf.o nvolatil.o nitrification.o denitrification.o nleach.o \
  nuptake.o nallocate.o nlitter.o nhumific.o nMineralImm.o balnitro.o CLASSIC.o

# Object files (.o and .mod) are placed into directories named according to the mode. In the serial
# compiler case, these are placed into the "objectFiles" directory.
ODIR = objectFiles_$(mode)

# Compile with 32 bit precision, if switch is enabled.
ifeq ($(r4), on)
	label=_32bit
	ODIR=objectFiles_$(mode)_32bit
else
	ifeq ($(mode), parallel)
                R8 = -fdefault-real-8
        else ifeq ($(mode), serial)
                R8 = -fdefault-real-8
        else ifeq ($(mode), ppp_serial)
		R8 = -fdefault-real-8
	else
		R8 = -r8
	endif
endif

# Set variables based on the "mode" specified.

# *** NB: These settings are particular to the ECCC platforms. Other users will need to find their own recipes.
#         The use most general option is "serial".

ifeq ($(mode), supercomputer)
	# Wrapper to the default Fortran compiler loaded via a module. The following is specific to the Intel compiler.
	# Include/library flags should NOT be specified as the appropriate ones should be available via the loaded module.
	COMPILER = ftn
	# Fortran Flags.
	#FFLAGS = -DPARALLEL $(R8) -g -O2 -mp1 -axSKYLAKE-AVX512 -align array64byte -init=arrays -init=zero -traceback -module $(ODIR)
	FFLAGS = -DPARALLEL $(R8) -g -O2 -mp1 -axSKYLAKE-AVX512 -align array64byte -traceback -module $(ODIR)
	ifeq ($(debug), on)
		FFLAGS = -DPARALLEL $(R8) -g -O0 -mp1 -axSKYLAKE-AVX512 -align array64byte -init=snan,arrays -traceback -module $(ODIR)
	endif
else ifeq ($(mode), cray)
	# Wrapper to the default Fortran compiler loaded via a module. The following is specific to the Cray compiler.
	# Include/library flags should NOT be specified as the appropriate ones should be available via the loaded module.
	COMPILER = ftn
	# Fortran Flags. Note: -g prevents most optimizations, -rm gives listings.
	#FFLAGS = -DPARALLEL -s real64 -e0 -ez -O2 -g
	FFLAGS = -DPARALLEL -s real64 -O2 -g
else ifeq ($(mode), ppp)
        # NB: Support for parallel netCDF library must first be enabled prior to running make via:
        #     . ssmuse-sh -x hpco/exp/hdf5-netcdf4/parallel/openmpi-3.1.2/static/intel-19.0.3.199/01
        # Open MPI wrapper to the default Fortran compiler. The following is specific to the Intel compiler.
        # Include/library flags for Open MPI should NOT be specified as the appropriate ones should be available via the wrapper.
	COMPILER = mpif90
        # Fortran Flags.
	#FFLAGS = -DPARALLEL $(R8) -g -O2 -mp1 -xCORE-AVX2 -align array64byte -init=arrays -init=zero -traceback -module $(ODIR)
	FFLAGS = -DPARALLEL $(R8) -g -O2 -mp1 -xCORE-AVX2 -align array64byte -traceback -module $(ODIR)
	ifeq ($(debug), on)
		FFLAGS = -DPARALLEL $(R8) -g -O0 -init=snan,arrays -traceback -fpe0 -module $(ODIR)
	endif
        # Library Flags for netCDF.
	LFLAGS = -lnetcdff -lnetcdf -lhdf5_hl -lhdf5 -lz -lcurl
else ifeq ($(mode), parallel)
        # Parallel compiler.
	COMPILER = mpif90
        # Fortran Flags. The following is specific to the gfortran compiler.
	FFLAGS = -DPARALLEL -O3 -g $(R8) -ffree-line-length-none -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR)
	ifeq ($(debug), on)
		FFLAGS = -DPARALLEL -O0 -g $(R8) -ffree-line-length-none -finit-real=snan -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR)
	endif
        # Include Flags.
	IFLAGS = -I/para_netcdf_hdf-4.6.3/MPI/include
        # Library Flags.
	LFLAGS = -L/para_netcdf_hdf-4.6.3/MPI/lib -lnetcdff -lnetcdf -lhdf5_hl -lhdf5
else ifeq ($(mode), ppp_serial)
	# Serial gfortran compiler for ppp. 
	COMPILER = gfortran
	ODIR = objectFiles$(label)
	# Fortran Flags.
	FFLAGS = -O3 -g $(R8) -ffree-line-length-none -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR)
	ifeq ($(debug), on)
		FFLAGS = -O0 -g $(R8) -ffree-line-length-none -finit-real=snan -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR) #-Wall -Wextra
	endif
	# Include Flags.
	IFLAGS = -I$(CPATH)
	# Library Flags
	LFLAGS = -lnetcdff -lnetcdf -lhdf5_hl -lhdf5 -ldl -lz -lcurl
else ifeq ($(mode), ppp_serial_intel)
	# Serial compiler for ppp. 
	COMPILER = ifort
	ODIR = objectFiles_intel$(label)
	# Fortran Flags.
	FFLAGS = $(R8) -g -O2 -mp1 -xCORE-AVX2 -align array64byte -traceback -module $(ODIR)
	ifeq ($(debug), on)
		FFLAGS = $(R8) -g -O0 -init=snan,arrays -traceback -fpe0 -module $(ODIR)
	endif
	# Library Flags
	LFLAGS = -lnetcdff -lnetcdf -lhdf5_hl -lhdf5 -lz -lcurl
else
	# Serial compiler.
	COMPILER = gfortran
	mode = serial
	ODIR = objectFiles$(label)
	# Fortran Flags.
	FFLAGS = -O3 -g $(R8) -ffree-line-length-none -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR)
	ifeq ($(debug), on)
		FFLAGS = -O0 -g $(R8) -ffree-line-length-none -finit-real=snan -fbacktrace -ffpe-trap=invalid,zero,overflow -fbounds-check -J$(ODIR) #-Wall -Wextra
	endif
	# Include Flags.
	IFLAGS = -I/usr/include
	# Library Flags
	LFLAGS = -lnetcdff -ldl -lz -lm
endif

# Create required directory/.gitignore file, if missing.
VOID := $(shell mkdir -p $(ODIR))
#VOID := $(shell [ ! -f $(ODIR)/.gitignore ] && cp objectFiles/.gitignore $(ODIR))

# RECIPES
# Compile object files from .F90 sources
$(ODIR)/%.o: src/%.F90
	$(COMPILER) $(FFLAGS) $(IFLAGS) -c $< -o $@

# Compile object files from .f90 sources
$(ODIR)/%.o: src/%.f90
	$(COMPILER) $(FFLAGS) $(IFLAGS) -c $< -o $@

# Compile object files from .f (Fortran 77) sources
$(ODIR)/%.o: src/%.f
	$(COMPILER) $(FFLAGS) $(IFLAGS) -c $< -o $@

# Properly reference the ODIR for the linking
OBJD = $(patsubst %,$(ODIR)/%,$(OBJ))

# Link objects together and put executable in the bin/ directory
CLASSIC: $(OBJD)
	$(COMPILER) $(FFLAGS) $(IFLAGS) -o bin/CLASSIC_$(mode)$(label) $(OBJD) $(LFLAGS)

# "make clean mode=supercomputer" removes all object files in objectFiles_supercomputer
clean:
	rm -f $(ODIR)/*.o $(ODIR)/*.mod bin/CLASSIC_$(mode)
