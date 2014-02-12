#!/usr/bin/env python

# A small script to check for fortran files that define a module.
# These should have a filename consisting of ONLY lowercase letters
# otherwise the IFS build system breaks!
#
# Written by: J. de Kloe, KNMI, 02-Dec-2011
#
# Modifications:
# 23-Mar-2012 J. de Kloe sort the problem list before printing to make the
#                        output more portable

import os, sys

StartDir = "./"

if len(sys.argv)>1:
    StartDir = sys.argv[1]

num_problems_found = 0
num_unknowns = 0
problem_list = []
for (dirpath,dirnames,filenames) in os.walk(StartDir):
    # print "Checking dir: ",dirpath
    for f in filenames:
        (base,ext) = os.path.splitext(f)
        if (ext.lower() == ".f90"):
            FullName = os.path.join(dirpath,f)
            #print "checking file: ",FullName
            is_module = False
            for line in open(FullName).readlines():
                # print 'checking line: ['+line.strip()+']'
                is_comment = False
                if line.strip() == '':
                    continue # discard empty lines
                if line.strip() != '':
                    if line.strip()[0] == '!':
                        is_comment = True
                if is_comment:
                    continue # discard comments
                # only check first non-comment line for now
                if 'program' in line.lower():
                    # program names dont need checking
                    pass
                elif 'subroutine' in line.lower():
                    # we have some files in external that contain only
                    # a single subroutine, and also these
                    # dont need checking
                    pass
                elif 'module' in line.lower():
                    is_module = True
                else:
                    print 'PROBLEM: fortran file seems neither'
                    print 'program nor module...'
                    print 'please inspect manually: ',FullName
                    num_unknowns += 1
                break # break for loop
            if is_module:
                # verify that the name has no uppercase letters
                if base != base.lower():
                    txt = 'PROBLEMATIC MODULE: '+FullName+' base: '+base
                    problem_list.append(txt)
                    num_problems_found += 1

problem_list.sort()
for txt in problem_list:
    print txt
    
print '='*50
if num_problems_found==0:
    print "All Fortran90 module filenames seem OK"
else:
    print str(num_problems_found)+\
          " illegal fortran module filenames have been detected."
    print "Please make sure these files have names consisting of lowercase"
    print "letters only, since otherwise they break the IFS build system!"
print '='*50
    
if num_unknowns>0:
    print str(num_unknowns)+" fortran files have been encountered by the"
    print "script: "+sys.argv[0]
    print "Please adapt the script to handle these files as well!"
    print '='*50
