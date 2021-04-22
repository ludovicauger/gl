Building gl standalone.
==============================================

### Build
-----

make

This will build gl and other tools into ARCH/bin where ARCH is specfied in the Makefile.
ARCH can be adjusted by setting an environment var.  (See [Environment variables](#environment-variables))

### Controlling the build
---------------------

Aladin support for working with FA files is provided by 'ALADINFLAG'.
- On:    set ALADINFLAG := -DALADIN
- On:    set FALIB to wherever libetrans.a libgribex.a etc are to be found.
- Off: unset ALADINFLAG 


gl expects grib_api or eccodes.
- grib_api:   set GRIBLIB := $(GRIB_API_LIB)
- grib_api:   add $(GRIB_API_INCLUDE) to FCFLAGS
- eccodes :   set GRIBLIB := $(ECCODES_LIB)
- eccodes :   add $(ECCODES_INCLUDE) to FCFLAGS

### Environment variables
---------------------

Set the following environment variables to control the make.
- export MYARCH=<ARCH>	# Causes make to include config/config.<ARCH> instead of the default in the Makefile
- export MYDEFAULTAPPS="gl fldextr domain_prop"   # Causes make to replace the 'default' target with this list of apps
