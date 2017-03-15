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
# 26-Feb-2014 J. de Kloe  introduce log files for BUFR library build stage    #
# 14-Mar-2014 J. de Kloe  patch check_tables.sh (needed at Meteo France)      #
#                         and patch  synop2bufr.f to fix octal constants      #
# 16-Apr-2014 J. de Kloe  assure files are writable before overwriting them   #
# 22-Apr-2014 J. de Kloe  add check to ensure path contains no spaces         #
# 03-Nov-2014 J. de Kloe  add 2 echo statements                               #
# 09-Aug-2016 J. de Kloe  disable 2 workarounds that where specific           #
#                         for bufrdc_000400 and add a new workaround needed   #
#                         to fix a bug in the bufrdc_000409/test.sh script    #
#-----------------------------------------------------------------------------#

. ../Systemsettings

bufrpackagename="bufrdc_${BUFR_VERSION}"
bufrlibdir="bufrdc_${BUFR_VERSION}"
archivefile=${bufrpackagename}".tar"
tarzippedfile=${archivefile}".gz"
LOGSTDOUT=BUFR_BUILD_LOG.txt
LOGSTDERR=BUFR_BUILD_ERRORLOG.txt

# remove old log files
\rm -f ${LOGSTDOUT}
\rm -f ${LOGSTDERR}

echo "Script $0 for installing BUFR library started."
echo "---"
echo "Settings:"
echo "bufrpackagename = ${bufrpackagename}"
echo "bufrlibdir      = ${bufrlibdir}"
echo "archivefile     = ${archivefile}"
echo "tarzippedfile   = ${tarzippedfile}"
echo "LOGSTDOUT       = ${LOGSTDOUT}"
echo "LOGSTDERR       = ${LOGSTDERR}"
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
(${TAR_EXE} xvf ${archivefile} >> $LOGSTDOUT) >> $LOGSTDERR 2>&1
\rm -f ${archivefile}

# ensure we have write permission in all subdirs
find ${bufrlibdir} -type d -exec chmod a+x {} \;

#-----------------------------------------------------------------------------#
# Remove directories containing unused conversion software.                   #
#-----------------------------------------------------------------------------#
# disabled since I wish to be able to run the provided test script,
# which in turn needs all parts of the software to be compiled.

#\rm -rf ${bufrlibdir}/synop2bufr
##\rm -rf ${bufrlibdir}/bufrtables* 
#\rm -rf ${bufrlibdir}/fortranC 
#\rm -rf ${bufrlibdir}/tables_tools

#-----------------------------------------------------------------------------#
# Patch the test.sh script to point to the proer BUFR_TABLES dir
#-----------------------------------------------------------------------------#

scr_file=bufrdc_000409/test.sh
echo "Patching file: ${scr_file}"
if test -s ${scr_file}.orig ; then
  chmod 755 ${scr_file}.orig
fi
mv ${scr_file} ${scr_file}.orig
cat ${scr_file}.orig | \
    sed -e "s/BUFR_TABLES=\/var/#BUFR_TABLES=\/var/g" | \
    sed -e "s/set -ex/#set -ex/g" > ${scr_file}
chmod 755 ${scr_file}

# NOTE: \ls bufrdc_000400/*/*.sh | xargs head -1
# shows that there are also 2 ksh scripts that point to 
# #!/usr/bin/ksh in stead of #!/bin/ksh
# if these are also probl
#-----------------------------------------------------------------------------#
# Patch a check script that points to /usr/bin/sh in stead of /bin/sh         #
#-----------------------------------------------------------------------------#

# NO LONGER NEEDED WORKAROUND

#scr_file=bufrdc_000400/tables_tools/check_tables.sh
#echo "Patching file: ${scr_file}"
#if test -s ${scr_file}.orig ; then
#  chmod 755 ${scr_file}.orig
#fi
#mv ${scr_file} ${scr_file}.orig
#echo "#!/bin/sh" > ${scr_file}
#cat ${scr_file}.orig >> ${scr_file}
#chmod 755 ${scr_file}

# NOTE: \ls bufrdc_000400/*/*.sh | xargs head -1
# shows that there are also 2 ksh scripts that point to 
# #!/usr/bin/ksh in stead of #!/bin/ksh
# if these are also problematic we could patch them in the same way.

#-----------------------------------------------------------------------------#
# Patch fortran synop2bufr code to remove an octal bug that triggers g95      #
#-----------------------------------------------------------------------------#

# NO LONGER NEEDED WORKAROUND

# the sed expression searches for:   '[digits]'O
# and replaces this with:            O'[digits]'

#f_file=bufrdc_000400/synop2bufr/synop2bufr.f
#echo "Patching file: ${f_file}"
#if test -s ${f_file}.orig ; then
#  chmod 755 ${f_file}.orig
#fi
#mv ${f_file} ${f_file}.orig
#cat ${f_file}.orig | \
#  sed -e "s/\('[0-7]*'\)\(O\)/\2\1/g" > ${f_file}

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

# note: this absolute path may contain spaces (ESA used this in
#       their v2.00 installation test!). However, the ECMWF BUFR software
#       cannot handle this (a space signals end of string in the
#       BUFR library software during the search for BUFR tables!)
#       so check for this and throw an error in case a space is found
#       in the pwd result.

# it seems that 'cut' returns the full string in case it cannot                 
# split its input, and does not return any error, so the only way to            
# detect a succesfull split is to check if the 1st and 2nd part differ ...      
first_part=`pwd | cut -d' ' -f1`
second_part=`pwd | cut -d' ' -f2`
if [ "x${first_part}" != "x${second_part}" ]; then
    if [ "x${second_part}" != "x" ]; then
	echo
	echo "================================================"
	echo "ERROR: no spaces are allowed in the pathname"
	echo "ERROR: of the path used for the L2BP source code"
	echo "ERROR: or its install directory."
	echo "================================================"
	echo 
	exit 1
    fi
fi


LIBFILE=libbufr.a
LIB=bufr

cd ${bufrlibdir}
LOGSTDOUT=$this_PWD/$LOGSTDOUT
LOGSTDERR=$this_PWD/$LOGSTDERR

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

#------------------------------------------------------------------------------#
# Create Makefiles if necessary (for newer versions of the BUFR library).      #
#------------------------------------------------------------------------------#

# seems not needed at the moment

# the Makefiles may be constructed using the Makefile.in template files.
# If this case the following template variables need to be replaced:
# '%reals%',      set to: R64
# '%install_dir%' set to: install_dir [seems never used!]
# '%arch%',       set to: ARCH
# '%comp%',       set to: CNAME
# '%plat%',       set to: A64
# '%depl%',       set to: 'bufr' [hardcoded]

#------------------------------------------------------------------------------#
# Compile the BUFR library source code.                                        #
#------------------------------------------------------------------------------#
if test ! -z "${ARCH}" ; then
  # Now run the make command using the choosen settings
  # and dump stdout and stderr in logfiles to prevent the many
  # warnings and errors in this makesystem to pollute our own
  # build logfile
  
  echo "Starting compilaton of ECMWF BUFR library"

  (make ARCH=$ARCH CNAME=$CNAME LIB=$LIB A64=$A64 R64=$R64 \
         >> $LOGSTDOUT) >> $LOGSTDERR 2>&1

  echo "Compilaton of ECMWF BUFR library finished"

fi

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

echo "Checking for file: ${bufrlibdir}/${LIBFILE}"

if test -s ${bufrlibdir}/${LIBFILE} ; then
  echo "Copying the library"

  rm -f ./${LIBFILE}
  cp ${bufrlibdir}/${LIBFILE} ./
  
  echo ""
  echo "The new BUFR library is now available in:"
  echo ${this_PWD}/${LIBFILE}
else
  echo "Not found"
  exit 1
fi

echo ""
echo "Script $0 ended succesfull"
#-----------------------------------------------------------------------------#
# End of this script.                                                         #
#-----------------------------------------------------------------------------#
