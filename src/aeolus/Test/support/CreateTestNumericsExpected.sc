#!/bin/sh
#----------------------------------------------------------------------------#
# Bourne shell script for the creation of the expected file                  #
# testoutput.TestNumerics.expected based on the template file                #
# testoutput.TestNumerics.expected.template                                  #
#----------------------------------------------------------------------------#
# Created by: J. de Kloe, KNMI                                               #
#                                                                            #
# Modifications:                                                             #
# 05-Nov-2008 J. de Kloe  initial version                                    #
# 07-Jan-2009 J. de Kloe  recognize pgf90 major_version 5 and 7              #
# 17-Feb-2009 J. de Kloe  recognize pgf90 major_version 6 as well            #
#                         to let it run on Charles machine                   #
# 26-Mar-2009 C. Payan    SUPER-UX case                                      #
# 03-Apr-2009 D. Tan      NR_BYTES_i1 and RANGE_i1 (different for SUPER-UX)  #
# 28-Apr-2009 D. Tan      HP-UX case                                         #
# 07-May-2009 Ch.Desportes add val_HUGE_int1 for SUPER-UX                    #
# 15-Jun-2009 J. de Kloe  NR_BYTES_di and RANGE_di                           #
# 21-Jul-2009 J. de Kloe  added case for pgf90 v8.x                          #
# 27-Jul-2009 J. de Kloe  adapt to changed gfortran behaviour                #
# 04-Aug-2009 J. de Kloe  added SGI IRIX case                                #
# 13-Aug-2009 J. de Kloe  disabled all NaN and Inf conversion test cases     #
# 04-Sep-2009 D. Tan      phase out STRNEGINF                                #
#                                                                            #
#----------------------------------------------------------------------------#

#----------------------------------------------------------------------------#
# Settings                                                                   #
#----------------------------------------------------------------------------#
TEMPLATEFILE=testoutput.TestNumerics.expected.template
EXPEXTEDFILE=testoutput.TestNumerics.expected
MAKEOPTIONSFILE=../../Makeoptions

#----------------------------------------------------------------------------#
# Find operating system. The tr command converts to uppercase (translate).   #
#----------------------------------------------------------------------------#
OSNAME=`uname | tr '[a-z]' '[A-Z]' | tr -d " "`
echo "operating system seems to be: $OSNAME"

# set default value
F90=f90

# get the actual value from the Makeoptions file
teststring=`grep '^F90 ' ${MAKEOPTIONSFILE} 2> /dev/null | awk '{print $3}'`
if test ${teststring} ; then
  F90=${teststring}
  echo "  using ${F90} as f90 compiler"
fi

#----------------------------------------------------------------------------#
# In case of pgf90, get the version number of the compiler.                  #
#----------------------------------------------------------------------------#
#PGF90_MAJOR_VERSION=undefined
#GFORTRAN_REVISION=undefined
#if [ "$OSNAME" = "LINUX" ] ; then
#  if [ "${F90}" = "pgf90" ]; then
#    PGF90_MAJOR_VERSION=`pgf90 -V | grep pgf90 | cut -d' ' -f2 | cut -d '.' -f1`
#  fi
#  if [ "${F90}" = "gfortran" ]; then
#    GFORTRAN_REVISION=`gfortran --version | head -1 | cut -d' ' -f 9 | cut -d']' -f1`
#  fi
#fi

#----------------------------------------------------------------------------#
# Define the expected NaN and Inf strings for each compiler and platform     #
#----------------------------------------------------------------------------#

# set default values
NR_BYTES_di=undefined
NR_BYTES_i1=undefined
RANGE_di=undefined
RANGE_i1=undefined
#STRNEGINF=undefined
#STRPOSINF=undefined
#VALNEGINF4=undefined
#VALPOSINF4=undefined
#VALNEGINF8=undefined
#VALPOSINF8=undefined
#STRNEGNAN=undefined
#STRPOSNAN=undefined
#VALNEGNAN4=undefined
#VALPOSNAN4=undefined
#VALNEGNAN8=undefined
#VALPOSNAN8=undefined
HUGE_int1=undefined

case $OSNAME in
LINUX)
  case $F90 in
  pgf90)
    NR_BYTES_i1=1
    RANGE_i1=2
    #VALNEGINF4=-2147483648
    #VALPOSINF4=-2147483648
    #VALNEGINF8=-9223372036854775808
    #VALPOSINF8=-9223372036854775808
    #VALNEGNAN4=-2147483648
    #VALPOSNAN4=-2147483648
    #VALNEGNAN8=-9223372036854775808
    #VALPOSNAN8=-9223372036854775808
    HUGE_int1=127
#    case $PGF90_MAJOR_VERSION in
#      5)
#      STRNEGINF=-inf
#      STRPOSINF=inf
#      STRNEGNAN=-nan
#      STRPOSNAN=nan
#      ;;
#      6)
#      STRNEGINF=-Inf
#      STRPOSINF=Inf
#      STRNEGNAN=NaN
#      STRPOSNAN=NaN
#      ;;
#      7)
#      STRNEGINF=-Inf
#      STRPOSINF=Inf
#      STRNEGNAN=NaN
#      STRPOSNAN=NaN
#      ;;
#      8)
#      STRNEGINF=-Inf
#      STRPOSINF=Inf
#      STRNEGNAN=NaN
#      STRPOSNAN=NaN
#      ;;
#      *)
#      echo "Expected results for this pgf90 version are not yet known."
#      echo "Please contact us if you wish to use the L2BP software"
#      echo "on this compiler version, so that we may add this testcase."
#      echo "Current settings:"
#      echo "OSNAME=${OSNAME}"
#      echo "F90=${F90}"
#      echo "PGF90_MAJOR_VERSION=${PGF90_MAJOR_VERSION}"
#      echo "File ${EXPEXTEDFILE} could NOT be generated."
#      exit
#    esac
    ;;
  g95)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Inf
#    STRPOSINF=+Inf
#    VALNEGINF4=-2147483648
#    VALPOSINF4=2147483647
#    VALNEGINF8=-9223372036854775808
#    VALPOSINF8=9223372036854775807
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=0
#    VALPOSNAN4=0
#    VALNEGNAN8=0
#    VALPOSNAN8=0
    HUGE_int1=127
    ;;
  gfortran)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Infinity
#    STRPOSINF=+Infinity
#    VALNEGINF4=-2147483648
#    VALNEGINF8=-9223372036854775808
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=-2147483648
#    VALPOSNAN4=-2147483648
#    VALNEGNAN8=-9223372036854775808
#    VALPOSNAN8=-9223372036854775808
    HUGE_int1=127
#    # this behaviour changed with revision 141488
#    # for details see comment #18 in:
#    # http://gcc.gnu.org/bugzilla/show_bug.cgi?id=37930
#    if test ${GFORTRAN_REVISION} -lt 141488 ; then
#      echo "smaller gfortran revision: "$GFORTRAN_REVISION
#      VALPOSINF4=-2147483648
#      VALPOSINF8=-9223372036854775808
#    else
#      echo "larger gfortran revision: "$GFORTRAN_REVISION
#      VALPOSINF4=2147483647
#      VALPOSINF8=9223372036854775807
#    fi
    ;;
  ifort)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Infinity
#    STRPOSINF=Infinity
#    VALNEGINF4=-2147483648
#    VALPOSINF4=-2147483648
#    VALNEGINF8=-9223372036854775808
#    VALPOSINF8=-9223372036854775808
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=-2147483648
#    VALPOSNAN4=-2147483648
#    VALNEGNAN8=-9223372036854775808
#    VALPOSNAN8=-9223372036854775808
    HUGE_int1=127
    ;;
  esac
  ;;
OSF1)
  # to be defined later (if needed)
  ;;
HP-UX)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-INF
#    STRPOSINF=+INF
#    VALNEGINF4=0
#    VALPOSINF4=0
#    VALNEGINF8=-9223372036854775808
#    VALPOSINF8=-9223372036854775808
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=0
#    VALPOSNAN4=0
#    VALNEGNAN8=-9223372036854775808
#    VALPOSNAN8=-9223372036854775808
    HUGE_int1=127
  ;;
IRIX)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Infinity
#    STRPOSINF=Infinity
#    VALNEGINF4=2147483647
#    VALPOSINF4=2147483647
#    VALNEGINF8=9223372036854775807
#    VALPOSINF8=9223372036854775807
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=2147483647
#    VALPOSNAN4=2147483647
#    VALNEGNAN8=9223372036854775807
#    VALPOSNAN8=9223372036854775807
    HUGE_int1=127
  ;;
IRIX64)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Infinity
#    STRPOSINF=Infinity
#    VALNEGINF4=2147483647
#    VALPOSINF4=2147483647
#    VALNEGINF8=9223372036854775807
#    VALPOSINF8=9223372036854775807
#    STRNEGNAN=NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=2147483647
#    VALPOSNAN4=2147483647
#    VALNEGNAN8=9223372036854775807
#    VALPOSNAN8=9223372036854775807
    HUGE_int1=127
  ;;
SUNOS)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-Inf
#    STRPOSINF=Inf
#    VALNEGINF4=-2147483648
#    VALPOSINF4=2147483647
#    VALNEGINF8=-9223372036854775808
#    VALPOSINF8=9223372036854775807
#    STRNEGNAN=-NaN
#    STRPOSNAN=NaN
#    VALNEGNAN4=-2147483648
#    VALPOSNAN4=2147483647
#    VALNEGNAN8=-9223372036854775808
#    VALPOSNAN8=9223372036854775807
    HUGE_int1=127
  ;;
AIX)
    NR_BYTES_i1=1
    RANGE_i1=2
#    STRNEGINF=-INF
#    STRPOSINF=INF
#    VALNEGINF4=-2147483648
#    VALPOSINF4=2147483647
#    VALNEGINF8=-9223372036854775808
#    VALPOSINF8=9223372036854775807
#    STRNEGNAN=-NaNQ
#    STRPOSNAN=NaNQ
#    VALNEGNAN4=-2147483648
#    VALPOSNAN4=-2147483648
#    VALNEGNAN8=-9223372036854775808
#    VALPOSNAN8=-9223372036854775808
    HUGE_int1=127
  ;;
SUPER-UX)
    NR_BYTES_i1=2
    RANGE_i1=4
#    STRNEGINF=-inf
#    STRPOSINF=inf
#    VALNEGINF4=0
#    VALPOSINF4=0
#    VALNEGINF8=0
#    VALPOSINF8=0
#    STRNEGNAN=-nan
#    STRPOSNAN=nan
#    VALNEGNAN4=0
#    VALPOSNAN4=0
#    VALNEGNAN8=0
#    VALPOSNAN8=0
    HUGE_int1=32767
  ;;
esac

#----------------------------------------------------------------------------#
# Request the default integer size                                           #
#----------------------------------------------------------------------------#

NR_BYTES_di=`../../support/GetByteSizeDefaultInteger`
# note that -eq does an integer test, not a string test
# this makes the test insensitive to any additional spaces
if test $NR_BYTES_di -eq 4 ; then
  RANGE_di=9
fi
if test $NR_BYTES_di -eq 8 ; then
  RANGE_di=18
fi

#----------------------------------------------------------------------------#
# Do the actual modification of the template                                 #
#----------------------------------------------------------------------------#

# check to see if HUGE_int1 was defined
# if not, we have an unknown compiler, and an error shoudl bne printed

if test $HUGE_int1 = "undefined" ; then
  echo "Expected results for this platform are not yet known."
  echo "Please contact us if you wish to use the L2BP software"
  echo "on this platform, so that we may add this testcase."
  echo "Current settings:"
  echo "OSNAME=${OSNAME}"
  echo "F90=${F90}"
  echo "File ${EXPEXTEDFILE} could NOT be generated."
  exit
fi

# remove any old copy of this expected file
\rm -f ${EXPEXTEDFILE}

cat ${TEMPLATEFILE} | \
    sed -e "s/val_HUGE_int1/${HUGE_int1}/g" | \
    sed -e "s/val_NR_BYTES_di/${NR_BYTES_di}/g" | \
    sed -e "s/val_RANGE_di/${RANGE_di}/g" | \
    sed -e "s/val_NR_BYTES_i1/${NR_BYTES_i1}/g" | \
    sed -e "s/val_RANGE_i1/${RANGE_i1}/g" > ${EXPEXTEDFILE}

#    sed -e "s/str_NegInf/${STRNEGINF}/g" | \
#    sed -e "s/str_PosInf/${STRPOSINF}/g" | \
#    sed -e "s/str_NegNan/${STRNEGNAN}/g" | \
#    sed -e "s/str_PosNan/${STRPOSNAN}/g" | \
#    sed -e "s/val_NegInf_Int4/${VALNEGINF4}/g" | \
#    sed -e "s/val_PosInf_Int4/${VALPOSINF4}/g" | \
#    sed -e "s/val_NegInf_Int8/${VALNEGINF8}/g" | \
#    sed -e "s/val_PosInf_Int8/${VALPOSINF8}/g" | \
#    sed -e "s/val_NegNan_Int4/${VALNEGNAN4}/g" | \
#    sed -e "s/val_PosNan_Int4/${VALPOSNAN4}/g" | \
#    sed -e "s/val_NegNan_Int8/${VALNEGNAN8}/g" | \
#    sed -e "s/val_PosNan_Int8/${VALPOSNAN8}/g" | \

echo "File "${EXPEXTEDFILE}" generated."
echo "CreateTestNumericsExpected.sc ended"
