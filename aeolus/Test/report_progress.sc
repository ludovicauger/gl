#!/usr/bin/env csh

# a simple progress indicator in python to allow easy reporting
# of current test count and total count for each test.
# If needed can can be easily be rewritten in bash or csh code
# to make it more portible.
#
# written by:  Jos de Kloe, KNMI
# Modifications:
#     25-Feb-2016 J. de kloe  convert python version to csh

set countfile  = "../testcount.current"
set feedbackfile = '../../Scripts/run_feedback_agent.py'

# total number of defined tests (only used by progress indicator)
set totalcount = `grep 'expected_nr_of_testresults =' ${feedbackfile} | cut -d' ' -f3`

@ count = 0
if (-e "${countfile}") then
   @ count = `cat ${countfile}`
endif

# increment the test cound
@ count ++
echo "[test ${count} out of ${totalcount}]"

\rm -f ${countfile}
echo ${count} > ${countfile}
