#!/usr/bin/env sh

# a little script to check the stderr of a test for the occurrence
# of the string "internal compiler error", and if it occurs, advice
# the user to move to a more recent compiler version.

#CP: sh needs to do export in 2 steps
TESTINGDIR=$1 ;export TESTINGDIR
EXECUTABLE=$2 ;export EXECUTABLE
TESTOUTPUT=$3 ;export TESTOUTPUT
COUNT=$4 ;export COUNT

if (test -f ${TESTOUTPUT}) then
  grep "internal compiler error" ${TESTOUTPUT} > /dev/null
  # note: #? returns the exit status of the previous command
  if [ "$?" = "0" ]; then
    # note: the '>&2' forces the output to stderr
    echo 'WARNING: detected text: internal compiler error' >&2
    echo 'WARNING: in the output of test'${COUNT} >&2
    echo 'WARNING: on executable '${EXECUTABLE} >&2
    echo 'WARNING: in directory '${TESTINGDIR} >&2
    echo 'CAUSE: This may be caused because you are using an outdated' >&2
    echo 'CAUSE: version of the g95 or gfortran Fortran90 compiler !' >&2
    echo 'ADVICE: Please download a recent version, ' >&2
    echo 'ADVICE: and rerun the L2BP installation.'>&2
  fi
fi
