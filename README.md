# Building gl standalone.

## Build

To build on Atos using intel and e.g. 46h1 built with CMake in CI/CD do

```bash
source ./Setenv ECMWF.atos.intel
make ARCH=ECMWF.atos.intel FAPATH=/perm/deployde330/github-actions/install/cy46h1-v1.1.0/install/ AUXLIBS_PATH=/perm/deployde330/github-actions/install/auxlibs-v1.0.0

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
  - AUXLIBS_PATH=/path/to/auxlibs # Path to auxiliary libraries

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
