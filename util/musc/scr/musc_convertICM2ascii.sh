#!/bin/sh

# Emily Gleeson adaptation of script originally written by Karl Ivar Ivarsson, SMHI

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Convert MUSC output ICM files (as opposed to the lfa files) to ASCII format for ease of use.

${bold}USAGE${normal}
        ${PROGNAME} -l <run-length> -f <expt-folder-name> -g <path-to-cy40-version-of-gl>

${bold}DESCRIPTION${normal}
        Script for generating ASCII output from MUSC ICM* files. This script uses gl_grib_api to convert the data.

${bold}OPTIONS${normal}
        -l ${unline}run_length${normal}
           Specify the length of the MUSC experiment in hours.

        -f ${unline}expt_folder_name${normal}
           Specify the folder name containing your MUSC experiment outputs

        -g ${unline}path_to_cy40_gl_version${normal}
           Note that the conversion doesn't work with the cy43 version of gl yet!

        -h Help! Print usage information.

USAGE
}

EXPTLENGTH=0
FOLDER=DUMMY
GL_EXE=DUMMY
USAGE=0

if [ "${#}" -lt 2 ]; then
  usage
  exit 1
fi


while getopts l:f:g:h option
do
  case $option in
    l)
       EXPTLENGTH=$OPTARG
       ;;
    f)
       FOLDER=$OPTARG
       ;;
    h)
       USAGE=1
       ;;
    g)
       GL_EXE=$OPTARG
       ;;
    *)
       USAGE=1
       ;;
  esac
done

if [ ${USAGE} -eq 1 ]; then
  usage
  exit 1
fi

# Find path to your work directory

if [ ! -f config-sh/hm_wrk  ]; then
  echo "config-sh/hm_wrk does not exist."
  echo "Have you run musc_compile.sh?"
  echo "Exiting ..."
  exit 1
else
  export MUSCWORK=`cat config-sh/hm_wrk`
fi


if [ "${FOLDER}" == "DUMMY" ]; then
  echo "Please specify ${unline}expt_folder_name${normal} using the -f option"
  echo "Exiting ..."
  exit 1
fi

if [  ! -d ${MUSCWORK}/OUTPUT/${FOLDER} ]; then
  echo "${MUSCWORK}/OUTPUT/${FOLDER} does not exist."
  echo "Please specify valid ${unline}expt_folder_name${normal} using the -f option"
  echo "Exiting ..."
  exit 1
fi

if [  ! -f ${GL_EXE}/gl ]; then
  echo "${GL_EXE}/gl does not exist."
  echo "Please specify valid ${unline}cy40_gl_version${normal} using the -g option"
  echo "Exiting ..."
  exit 1
fi

if [ "${EXPTLENGTH}" == 0 ]; then
  echo "Please specify ${unline}run_length${normal} using the -l option"
  echo "Exiting ..."
  exit 1
fi

###################################

#GL_EXE=${MUSCWORK}/lib/bin/gl_grib_api OK once cy43 gl can handle the task - not currently the case (11/06/2019)

OUTDIR=${MUSCWORK}/OUTPUT/${FOLDER}/convdir
echo $OUTDIR

mkdir -p ${MUSCWORK}/OUTPUT/${FOLDER}/convdir
cd ${MUSCWORK}/OUTPUT/${FOLDER}/convdir
rm -f outgl OUT*

numfiles=`expr ${EXPTLENGTH} \* 60 `

for MM in `seq -w  0000 $numfiles` ; do

    ${GL_EXE}/gl -musc ${MUSCWORK}/OUTPUT/${FOLDER}/ICMSHAROM+$MM -o OUT+$MM >>outglatm # This converts the atmospheric ICM* files

done

for MM in `seq -w  0001 $numfiles` ; do

    ${GL_EXE}/gl -musc ${MUSCWORK}/OUTPUT/${FOLDER}/ICMSHAROM+$MM.sfx -o OUT+${MM}.sfx >>outglsfx # This converts the atmospheric ICM*sfx files

done


