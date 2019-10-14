#!/usr/bin/env python

'''
a simple script to remove all these annoying
Warning: '*.ubound' may be used uninitialized in this function 
messages that seem unavoidable when using all warning options
in gfortran

written by J. de Kloe, KNMI, 2016
'''

import os, sys, re

infile  = sys.argv[1]

start_line = '.*\.F90:.*:.:'
end_line   = 'Warning: .*'
warning_msgs_to_skip = [
    ("Warning: .*\.ubound.* may be used uninitialized "+
     "in this function .*-Wmaybe-uninitialized"),
    ("Warning: .*\.offset.* may be used uninitialized "+
     "in this function .*-Wmaybe-uninitialized"),
    ("Warning: .*\.stride.* may be used uninitialized "+
     "in this function .*-Wmaybe-uninitialized"),
    ]
#warning_msg = "may be used uninitialized"

inside_warning_block = False
block_count = 0
lines_this_block = []
for i, line in enumerate(open(infile)):

    if re.search(start_line, line):
        block_count += 1
        inside_warning_block = True

    if inside_warning_block:
        lines_this_block.append(line)
        if re.search(end_line, line):
            inside_warning_block = False
            # inspect this block
            report_this_block = True
            for l in lines_this_block:
                for msg in warning_msgs_to_skip:
                    if re.search(msg, l):
                        report_this_block = False
                        break
            if report_this_block:
                for l in lines_this_block:
                    # print 'line',i,'block',block_count,':',l
                    print l
            # reset for next block
            lines_this_block = []

    #else:
    #    print i, line
    #    #print line
