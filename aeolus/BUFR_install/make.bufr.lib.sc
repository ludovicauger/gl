#!/bin/sh
#-----------------------------------------------------------------------------#
# Bourne shell script for the installation of the ECMWF BUFR library as part  #
# of the L2BP make system.                                                    #
#                                                                             #
# Download the BUFR library tar-archive from ECMWF:                           #
#   http://www.ecmwf.int/products/data/software/download/bufr.html            #
#                                                                             #
# The version of the BUFR library to be used is                               #
# specified in the file ../Scripts/Set_Systemsettings.sc                      #
#                                                                             #
#-----------------------------------------------------------------------------#
# Written by J. de Kloe, knmi, 05-Jan-2007                                    #
# (this is an adapted version of a similar file in KNMI's genscat             #
#  scatterometer software, written by J. de Kloe, created 15-Jul-2004)        #
#                                                                             #
# Modifications:                                                              #
# 09-May-2007 J. de Kloe  Exlicitly passing empty R64 and A64 definitions     #
#                         to the make command for linux, to avoid problems on #
#                         platforms that have the R64 or A64 env variable set #
# 22-May-2008 J. de Kloe  importing BUFR library version from the file        #
#                         ../Systemsettings now                               #
# 06-Oct-2008 J. de Kloe  corrected some syntax errors                        #
# 19-Apr-2010 Krzeminski  use "ibm_power4" architecture on hpc                #
# 07-Aug-2012 J. de Kloe  synchronised partly with version in KNMI            #
#                         scatterometry software (genscat)                    #
#-----------------------------------------------------------------------------#

. ../Systemsettings

bufrpackagename="bufr_${BUFR_VERSION}"
if [ "${BUFR_VERSION}" = "000351" ] ; then
  # this is a funny exception !
  # ECMWF seems to have been mistaken here, by packing a directory
  # named 000350 into a tarfile named bufr_000351.tar.gz !! 
  bufrlibdir="bufr_000350"
else
  bufrlibdir="bufr_${BUFR_VERSION}"
fi
archivefile=${bufrpackagename}".tar"
tarzippedfile=${archivefile}".gz"

echo "Script $0 for installing BUFR library started."
echo "---"
echo "Settings:"
echo "bufrpackagename = ${bufrpackagename}"
echo "bufrlibdir      = ${bufrlibdir}"
echo "archivefile     = ${archivefile}"
echo "tarzippedfile   = ${tarzippedfile}"
echo "---"
echo "Checking for file: ${archivefile}"
if test -s ${archivefile} ; then
  echo "-- found"
else
  echo "-- not found"
  echo "Checking for file: ${tarzippedfile}"
  if test -s ${tarzippedfile} ; then
    echo "-- found"
  else
    echo "-- not found."
    echo "**"
    echo "** ERROR: BUFR LIBRARY FILE NOT FOUND"
    echo "** Copy BUFR library to $(L2BP_Source)/BUFR_install, "
    echo "** download it from ECMWF,"
    echo "** or check the value of bufrlibdir in script make.bufr.lib.sc"
    echo "** Installation of BUFR library failed"
    echo "**"
    exit 1
  fi

  #---------------------------------------------------------------------------#
  # Unzip the tar archive                                                     #
  #---------------------------------------------------------------------------#

  echo "Unzipping file: "${tarzippedfile}

  \cp -f  ${tarzippedfile} tmp.${tarzippedfile}
  chmod u+w tmp.${tarzippedfile}
  gunzip -f tmp.${tarzippedfile}
  \mv -f tmp.${archivefile} ${archivefile}
fi

#-----------------------------------------------------------------------------#
# Untar the archive.                                                          #
#-----------------------------------------------------------------------------#
echo "Untarring the archive"
${TAR_EXE} xvf ${archivefile}
\rm -f ${archivefile}

#-----------------------------------------------------------------------------#
# Remove directory containing unused conversion software.                     #
#-----------------------------------------------------------------------------#
find ${bufrlibdir} -type d -exec chmod a+x {} \;
\rm -rf ${bufrlibdir}/synop2bufr

#-----------------------------------------------------------------------------#
# Find operating system. The tr command converts to uppercase (translate).    #
#-----------------------------------------------------------------------------#
OSNAME=`uname | tr '[a-z]' '[A-Z]' | tr -d " "`
echo "Operating system seems to be: $OSNAME"

#-----------------------------------------------------------------------------#
# Make a configuration file for the compiler on Linux.                        #
# Change dir to BUFR library directory.                                       #
#-----------------------------------------------------------------------------#
case $OSNAME in
LINUX | CYGWIN* )
  ./Set_config.linux_compiler
  \cp -f config.linux_compiler ${bufrlibdir}/config/
  ;;
esac

this_PWD=`pwd`

cd ${bufrlibdir}
#-----------------------------------------------------------------------------#
# Possible commands to the make command for the BUFR library, in case you     #
# wish to use the config files from the ECMWF software package are:           #
# (see the README file within ${bufrlibdir})                                  #
# - architecture: ARCH=sgimips (or: decalpha,hppa,linux,rs6000,sun4)          #
# - 64 bit machine: R64=R64                                                   #
# - compiler name (only for linux or sun machines): CNAME=_gnu                #
#                                                                             #
# Note that we use a custom made config file when compiling for linux         #
# in which case the settings to use are:                                      #
# -ARCH=linux                                                                 #
# -CNAME=_compiler                                                            #
# -R64=""                                                                     #
# -A64=""                                                                     #
#                                                                             #
#-----------------------------------------------------------------------------#
# Compile the BUFR library source code.                                       #
#-----------------------------------------------------------------------------#
case $OSNAME in
LINUX | CYGWIN* )
  # make ARCH=linux CNAME=_compiler R64="" A64=""
  # Changed into:
  ARCH="linux"
  CNAME="_compiler"
  R64="" 
  A64=""
  # to avoid problems on platforms that have R64 or A64 set
  ;;
OSF1)
#-----------------------------------------------------------------------------#
# cxx compiler not available at KNMI Alpha systems, so use cc.                #
# Remove flag '-convert big_endian'.                                          #
#-----------------------------------------------------------------------------#
  cat config/config.decalpha | sed 's/cxx/cc/g' | \
                               sed 's/-convert big_endian//g' > config.tmp
  \mv -f config/config.decalpha config/config.decalpha.orig
  \mv -f config.tmp config/config.decalpha
  ARCH="decalpha"
  CNAME=""
  R64="" 
  A64=""
  ;;
HP-UX)
  echo "No make command for HP-UX. Install BUFR library manually."
  exit 1
  ;;
IRIX)
  echo "No make command for IRIX. Install BUFR library manually."
  exit 1
  ;;
IRIX64)
  ARCH="sgimips"
  CNAME=""
  R64="" 
  A64=""
  ;;
SUNOS)
  #----------------------------------------------------------------------------#
  # Apply optimisation on SUN with -fast flag.                                 #
  #----------------------------------------------------------------------------#
  \mv -f config/config.sun4 config/config.sun4.orig
  cat config/config.sun4.orig | sed 's/ftrap=%none$/ftrap=%none -fast/g' \
     > config/config.sun4
  ARCH="sun4"
  CNAME=""
  R64="" 
  A64=""
  ;;
AIX)
  HOSTNAME=`hostname | tr '[a-z]' '[A-Z]'`
  case $HOSTNAME in
    ECGA*)
      ARCH="rs6000"
      ;;
    *)
      ARCH="ibm_power4"
      ;;
  esac
  CNAME=""
  R64=""
  A64=""
  ;;
*)
  echo "No make command for ${OSNAME}. Install BUFR library manually"
  exit 1
  ;;
esac

#-----------------------------------------------------------------------------#
# Now run the make command, using the choosen settings                        #
#-----------------------------------------------------------------------------#
make ARCH=${ARCH} CNAME=${CNAME} R64=${R64} A64=${A64}

#-----------------------------------------------------------------------------#
# Return to the BUFR_install directory                                        #
#-----------------------------------------------------------------------------#
cd ${this_PWD}

#-----------------------------------------------------------------------------#
# Leave a textfile with the ARCH, CNAME, R64 and A64 settings used for        #
# building the BUFR library.                                                  #
# (this is needed to compile ../BUFR_file_handling/verify_bufr_interface.c)   #
#-----------------------------------------------------------------------------#

# the config file used is: config.$(ARCH)$(CNAME)$(R64)$(A64)
# this file contains all compile and build options
savefile="actual_compile_options.txt"
\rm -f ${savefile}
echo ARCH=${ARCH}   >  ${savefile}
echo CNAME=${CNAME} >> ${savefile}
echo R64=${R64}     >> ${savefile}
echo A64=${A64}     >> ${savefile}

# the options file used is: options_$(ARCH)
# this file contains the automatic rules for building objects from
# .F and .c files using the $(FC) and $(CC) compilers

#-----------------------------------------------------------------------------#
# Copy file libbufr.a to this directory                                       #
#-----------------------------------------------------------------------------#

# NOTE: the created library name will be libbufr$(R64).a
#       but since we never use the R64 setting,
#       libbufr.a works fine for us at the moment

testfile=libbufr.a

echo "Checking for file: ${bufrlibdir}/${testfile}"

if test -s ${bufrlibdir}/${testfile} ; then
  echo "Copying the library"

  rm -f ./${testfile}
  cp ${bufrlibdir}/${testfile} ./
  
  echo ""
  echo "The new BUFR library is now available in:"
  echo ${this_PWD}/${testfile}
else
  echo "Not found"
  exit 1
fi

echo ""
echo "Script $0 ended succesfull"
#-----------------------------------------------------------------------------#
# End of this script.                                                         #
#-----------------------------------------------------------------------------#
