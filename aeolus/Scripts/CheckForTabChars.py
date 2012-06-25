#!/usr/bin/env python

import os

# this command retrieves recursively all directory
# names (in dirpath) and for each directory it constructs
# a list of all files and all directories in it.
# (dirpath,dirnames,filenames) = os.walk("./")
StartDir = "./"

for (dirpath,dirnames,filenames) in os.walk(StartDir):
    print "Checking dir: ",dirpath
    for f in filenames:
        (base,ext) = os.path.splitext(f)
        if (ext.lower() == ".f90"):
            FullName = os.path.join(dirpath,f)
            #print "checking file: ",FullName
            for char in open(FullName).read():
                if (char == "\t"):
                    print "\n\n"
                    print "TabChar found !!!"
                    print "\n\n"
                    print "Tab characters are not allowed by the ansi Fortran90"
                    print "standard, so please remove them from file: "
                    print "==>",FullName
                    print "\n\n"
                    print "(I am just a simple script, so if the tabs are"
                    print "inside a comment I will not notice it, so please"
                    print "remove them from there, even if that may be"
                    print "allowed bu the standard...)"
                    os._exit(1)

print "All Fortran90 files in the L2BP source tree seem OK"
