Building gl standalone.
==============================================

### Build
-----

make

This will build gl and other tools into ARCH/bin where ARCH is specfied in the Makefile.
ARCH can be adjusted by setting an environment var.  (See Environment variables)

### Environment variables
---------------------

Set the following environment variables to control the make.
- export MYARCH=<ARCH>	# Causes make to include config/config.<ARCH> instead of the default in the Makefile
- export MYDEFAULTAPPS="gl fldextr domain_prop"   # Causes make to replace the 'default' target with this list of apps
