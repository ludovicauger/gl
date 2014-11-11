#!/usr/bin/env python

#  #[ documentation
# Written by: J. de Kloe

# Modifications:
# 01-Nov-2007 J. de Kloe  added an exception for the new external directory
# 13-Feb-2009 J. de Kloe  removed the exception for the external dir,
#                         since this script is for our own convenience 
#                         anyway, and external users will probably never
#                         use it.
# 10-Jun-2009 J. de Kloe  added exception for the input_data directory
# 13-Dec-2010 J. de Kloe  excluded groundtrack directory
# 24-Aug-2011 J. de Kloe  add exception for FeedbackDirs
# 08-Sep-2011 J. de Kloe  cleanup some no longer needed exceptions
# 09-Nov-2011 J. de Kloe  add exception for BUFR_tables directory
# 02-Mar-2012 J. de Kloe  converted from csh to python
#  #]

import os

# traverse all subdirs, and make a symlink
# from Makefile.aeolus to Makefile
start_dir     = './'
new_count     = 0
replace_count = 0
for (dirpath, dirnames, filenames) in os.walk(start_dir):
    # note: os.walk() internally uses the os.chdir() command as well
    # so we need to save cwd and restiro it before continuing the for loop 
    cwd = os.getcwd()
    os.chdir(dirpath)
    for f in filenames:
        if f=='Makefile.aeolus':
            source = 'Makefile.aeolus'
            dest   = 'Makefile'
            if os.path.islink(dest):
                replace_count+=1
                os.unlink(dest) # remove the old symbolic link
            #print "linking Makefile.aeolus => Makefile, in subdir: "+dirpath
            new_count+=1
            os.symlink(source,dest)
    os.chdir(cwd)
print 'generate_makefiles_for_local_use.py: created: ', \
      new_count-replace_count,' symlinks'
print 'generate_makefiles_for_local_use.py: replaced: ', \
      replace_count,' symlinks'
