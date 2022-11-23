# Building gl standalone.

## Build

To build on Atos using intel and e.g. 48t3 do

```bash
source ./Setenv ECMWF.atos.intel
make ARCH=ECMWF.atos.intel FAPATH=/home/snh02/pack/48t3_main.01.OMPIIFC2104.x gl
```

To build on Atos using gnu and dev_CY46h1 do

```bash
source ./Setenv ECMWF.atos.gnu
make ARCH=ECMWF.atos.intel FAPATH=$PATH_TO_HARMONIE_EXP_WITH_CMAKE/install gl
```

This will build gl and other tools into ARCH/bin where ARCH is specfied in the Makefile.  
ARCH can be adjusted in the make command.  (See [Make arguments](#make-arguments))


### Controlling the build
---------------------

#### Make arguments

The following Make arguments can be used to control the make. 

- ARCH=MYARCH	# Causes make to include config/config.MYARCH instead of the default in the Makefile
- DEFAULTAPPS="gl fldextr domain_prop"   # Causes make to replace the 'default' target with this list of apps
  - ALADINFLAG=-DALADIN  # Includes [FA support](#fa-support)
  - FAPATH=/path/to/falibs # Path to libraries for FA support

#### FA Support
gl can be built with support for FA data by setting:

- ALADINFLAG=-DALADIN
- FAPATH=/path/to/falibs

where you have the set of required harmonie libs installed in /path/to/falibs

Once installed, simply source the falibs env file thus:

```bash
source /path/to/falibs/env
```

before starting the gl build.

##### Building the FA libraries

Run the program 'makefalibs.sh' to build and install the necessary libraries.

```bash
./makefalibs.sh [-s <Harmonie/dir>] [-t </path/to/falibs>] [-a (<ARCH> | help)] -P [("<lib1> [<lib2>]" | help)] [-bci]
```

###### Usage information.
```bash
./makefalibs.sh -h
```

###### list the available architectures.
```bash
./makefalibs.sh -a help
```




You need a suitable eccodes library.  If you are using environment modules, try 

```bash
module avail eccodes
```

You need a suitable mpi library.  If you are using environment modules, try 

```bash
module avail mpi
```

or

```bash
module avail openmpi
```
