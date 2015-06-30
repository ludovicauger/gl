#!/usr/bin/env python

'''
a simple progress indicator in python to allow easy reporting
of current test count and total count for each test.
If needed can can be easily be rewritten in bash or csh code
to make it more portible.

written by:  Jos de Kloe, KNMI
Modifications:
  27-Jun-2014 J. de kloe  Initial version
'''
import os

countfile  = '../testcount.current'
feedbackfile = '../../Scripts/run_feedback_agent.py'
lines = open(feedbackfile).readlines()
for l in lines:
    if 'expected_nr_of_testresults =' in l:
        totalcount = int(l.split('=')[1])

count = 0
if os.path.exists(countfile):
   fd = open(countfile)
   count = int(fd.read())
   fd.close()

count += 1
print "[test {} out of {}]".format(count,totalcount)

fd = open(countfile,'wt')
fd.write('{}\n'.format(count))
fd.close()
