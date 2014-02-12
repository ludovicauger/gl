#!/usr/bin/env python

# a small script to remove all items that are installed
# in the source tree by unpacking the binary datapack

# Written by J. de Kloe
# Reimplemented in python 02-Sep-2011
# Idea taken from the older csh script version.

import os, sys

# take the file that contains the datapack content
listfile = 'Scripts/TmpFiles/binary_datapack_listing.txt'
if not os.path.exists(listfile):
    print 'datapack seems not yet installed'
    print 'listing not found: ',listfile
    sys.exit(1)

# loop over the list of files and delete them
for l in open(listfile).readlines():
    filename = l.replace('\n','')
    if os.path.isfile(filename):
        print 'removing file: ',filename
        cmd = 'chmod -R u+w '+filename
        os.system(cmd)
        os.remove(filename)
    if os.path.islink(filename):
        print 'removing symlink: ',filename
        os.remove(filename)
    
