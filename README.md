Building gl standalone.
==============================================

### Build
-----

make
make ARCH=my_platform DEFAULTAPPS="list of apps"

This will build gl and other tools into ARCH/bin where ARCH is specfied in the Makefile.
ARCH can be adjusted in the make command.  (See [Environment variables](#environment-variables))


### Controlling the build
---------------------

### Make arguments
---------------------

Set the following Make arguments can be used to control the make.
- ARCH=<MYARCH>	# Causes make to include config/config.<MYARCH> instead of the default in the Makefile
- DEFAULTAPPS="gl fldextr domain_prop"   # Causes make to replace the 'default' target with this list of apps
