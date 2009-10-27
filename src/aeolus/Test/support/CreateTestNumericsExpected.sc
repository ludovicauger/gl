#!/bin/sh
#----------------------------------------------------------------------------#
# Bourne shell script for the cteation of the expected file                  #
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
if [ "$OSNAME" == "LINUX" ] ; then
  if [ "${F90}" == "pgf90" ]; then
    PGF90_MAJOR_VERSION=`pgf90 -V | grep pgf90 | cut -d' ' -f2 | cut -d '.' -f1`
  fi
fi

#----------------------------------------------------------------------------#
# Define the expected NaN and Inf strings for each compiler and platform     #
#----------------------------------------------------------------------------#

# set default values
STRNEGINF=undefined
STRPOSINF=undefined
VALNEGINF4=undefined
VALPOSINF4=undefined
VALNEGINF8=undefined
VALPOSINF8=undefined
STRNEGNAN=undefined
STRPOSNAN=undefined
VALNEGNAN4=undefined
VALPOSNAN4=undefined
VALNEGNAN8=undefined
VALPOSNAN8=undefined

case $OSNAME in
LINUX)
  case $F90 in
  pgf90)
    case $PGF90_MAJOR_VERSION in
      5)
      STRNEGINF=-inf
      STRPOSINF=inf
      VALNEGINF4=-2147483648
      VALPOSINF4=-2147483648
      VALNEGINF8=-9223372036854775808
      VALPOSINF8=-9223372036854775808
      STRNEGNAN=-nan
      STRPOSNAN=nan
      VALNEGNAN4=-2147483648
      VALPOSNAN4=-2147483648
      VALNEGNAN8=-9223372036854775808
      VALPOSNAN8=-9223372036854775808
      ;;
      6)
      STRNEGINF=-Inf
      STRPOSINF=Inf
      VALNEGINF4=-2147483648
      VALPOSINF4=-2147483648
      VALNEGINF8=-9223372036854775808
      VALPOSINF8=-9223372036854775808
      STRNEGNAN=NaN
      STRPOSNAN=NaN
      VALNEGNAN4=-2147483648
      VALPOSNAN4=-2147483648
      VALNEGNAN8=-9223372036854775808
      VALPOSNAN8=-9223372036854775808
      ;;
      7)
      STRNEGINF=-Inf
      STRPOSINF=Inf
      VALNEGINF4=-2147483648
      VALPOSINF4=-2147483648
      VALNEGINF8=-9223372036854775808
      VALPOSINF8=-9223372036854775808
      STRNEGNAN=NaN
      STRPOSNAN=NaN
      VALNEGNAN4=-2147483648
      VALPOSNAN4=-2147483648
      VALNEGNAN8=-9223372036854775808
      VALPOSNAN8=-9223372036854775808
      ;;
    esac
    ;;
  g95)
    STRNEGINF=-Inf
    STRPOSINF=+Inf
    VALNEGINF4=-2147483648
    VALPOSINF4=2147483647
    VALNEGINF8=-9223372036854775808
    VALPOSINF8=9223372036854775807
    STRNEGNAN=NaN
    STRPOSNAN=NaN
    VALNEGNAN4=0
    VALPOSNAN4=0
    VALNEGNAN8=0
    VALPOSNAN8=0
    ;;
  gfortran)
    STRNEGINF=-Infinity
    STRPOSINF=+Infinity
    VALNEGINF4=-2147483648
    VALPOSINF4=-2147483648
    VALNEGINF8=-9223372036854775808
    VALPOSINF8=-9223372036854775808
    STRNEGNAN=NaN
    STRPOSNAN=NaN
    VALNEGNAN4=-2147483648
    VALPOSNAN4=-2147483648
    VALNEGNAN8=-9223372036854775808
    VALPOSNAN8=-9223372036854775808
    ;;
  ifort)
    STRNEGINF=-Infinity
    STRPOSINF=Infinity
    VALNEGINF4=-2147483648
    VALPOSINF4=-2147483648
    VALNEGINF8=-9223372036854775808
    VALPOSINF8=-9223372036854775808
    STRNEGNAN=NaN
    STRPOSNAN=NaN
    VALNEGNAN4=-2147483648
    VALPOSNAN4=-2147483648
    VALNEGNAN8=-9223372036854775808
    VALPOSNAN8=-9223372036854775808
    ;;
  esac
  ;;
OSF1)
  # to be defined later (if needed)
  ;;
HP-UX)
  # to be defined later (if needed)
  ;;
IRIX)
  # to be defined later (if needed)
  ;;
IRIX64)
  # to be defined later (if needed)
  ;;
SUNOS)
    STRNEGINF=-Inf
    STRPOSINF=Inf
    VALNEGINF4=-2147483648
    VALPOSINF4=2147483647
    VALNEGINF8=-9223372036854775808
    VALPOSINF8=9223372036854775807
    STRNEGNAN=-NaN
    STRPOSNAN=NaN
    VALNEGNAN4=-2147483648
    VALPOSNAN4=2147483647
    VALNEGNAN8=-9223372036854775808
    VALPOSNAN8=9223372036854775807
  ;;
AIX)
    STRNEGINF=-INF
    STRPOSINF=INF
    VALNEGINF4=-2147483648
    VALPOSINF4=2147483647
    VALNEGINF8=-9223372036854775808
    VALPOSINF8=9223372036854775807
    STRNEGNAN=-NaNQ
    STRPOSNAN=NaNQ
    VALNEGNAN4=-2147483648
    VALPOSNAN4=-2147483648
    VALNEGNAN8=-9223372036854775808
    VALPOSNAN8=-9223372036854775808
  ;;
esac

#----------------------------------------------------------------------------#
# Do the actual modification of the template                                 #
#----------------------------------------------------------------------------#

# check to see if STRNEGINF was defined
# if not, we have an unknown compiler, and an error shoudl bne printed

if test $STRNEGINF = "undefined" ; then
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
    sed -e "s/str_NegInf/${STRNEGINF}/g" | \
    sed -e "s/str_PosInf/${STRPOSINF}/g" | \
    sed -e "s/val_NegInf_Int4/${VALNEGINF4}/g" | \
    sed -e "s/val_PosInf_Int4/${VALPOSINF4}/g" | \
    sed -e "s/val_NegInf_Int8/${VALNEGINF8}/g" | \
    sed -e "s/val_PosInf_Int8/${VALPOSINF8}/g" | \
    sed -e "s/str_NegNan/${STRNEGNAN}/g" | \
    sed -e "s/str_PosNan/${STRPOSNAN}/g" | \
    sed -e "s/val_NegNan_Int4/${VALNEGNAN4}/g" | \
    sed -e "s/val_PosNan_Int4/${VALPOSNAN4}/g" | \
    sed -e "s/val_NegNan_Int8/${VALNEGNAN8}/g" | \
    sed -e "s/val_PosNan_Int8/${VALPOSNAN8}/g" > ${EXPEXTEDFILE}

echo "File "${EXPEXTEDFILE}" generated."
echo "CreateTestNumericsExpected.sc ended"
