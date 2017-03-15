#!/usr/bin/env python

# a little convenience script (mainly for my own use)
# to allow quick inspection of differences between actual and
# expected outputs in our test suite without the need of a
# lot of typing ...

# written by: J. de Kloe, KNMI, 2011

# Modifications:
#   31-Mar-2011 J. de Kloe  initial version

import os
testresult_file = 'Test/testresults.accumulated'

prev_l = ''
for l in file(testresult_file):
    if 'is not equal to file:' in l:
        print 'Failure detected: '
        print prev_l
        # expected format:
        # 0        1     2  3   4     5  6     7  
        # ==>File: file1 is not equal to file: file1.expected
        parts = l.split()
        file1 = parts[1]
        file2 = parts[7]
        # expected format:
        # 0    1 2      3  4         5
        # TEST 1 FAILED in directory /a/b/c
        path = prev_l.split()[-1]
        cmd = 'cd '+path+'; xxdiff '+file1+' '+file2
        print 'executing command: ',cmd
        os.system(cmd)
    # prepare for next line
    prev_l = l
