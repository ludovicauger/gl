#!/bin/sh

# force executable permissions for all scripts that need this
# remind that the software might be installed by a different user than the
# user that will execute the software and/or the tests, so allow
# everybody to execute everything ....

SCRIPTS=`find Scripts | grep -v TmpFiles`
SC_SCRIPTS=`ls -1 */*.sc`
SCRIPTLIST="BUFR_install/Set_config.linux_compiler \
            Test/check_datafile_exists \
            Test/check_executable_exists \
            Test/check_exists \
            Test/compare_result \
            Test/compare_result_reals \
            Test/compare_result_hexdump \
            Test/simplify_logging_lines \
            Test/Scripts/simplify_ReportFileName"

for SCRIPT in $SCRIPTS $SC_SCRIPTS $SCRIPTLIST; do \
(
  #echo "setting rx permission for: $SCRIPT";
  if test -e ./$SCRIPT; then
    chmod a+rx ./$SCRIPT; 
  else
    # NOTE: this condition may occur if scripts have been removed
    # or renamed from the pre defined list above. 
    # Please correct these cases manually
    echo
    echo "Error in script: ./Scripts/Set_Permissions.sc"
    echo "==>file not found: ./$SCRIPT; "
    echo "==>please report this issue to the L2BP team!"
  fi
);
done

# this code is usefull for debugging the clean targets in the Makefiles
# (it detects dangling symlinks after doing a clean)
# but it is the same functionality as implemented in the 2 for loops
# below, and it also makes the runtime of this script much longer
# so it is disabled by default

#ALLFILES=`find ./`
#for FILE in $ALLFILES; do \
#(
#  #echo "setting r permission for: $FILE";
#  if test -e $FILE; then
#    chmod a+r $FILE
#  else
#    # NOTE: this condition typically happens if some dangling
#    # symbolic links have been created, for example to a Makefile.aeolus
#    # in a directory that does not have a Makefile, etc.
#    echo
#    echo "Error in script: ./Scripts/Set_Permissions.sc"
#    echo "==>file not found: ./$FILE; "
#    echo "==>please report this issue to the L2BP team!"
#  fi
#);
#done

# set read permissions in most directories, but not in ee_cfi_software
# since that one might be a symlink to a location outside the L2B source tree
# TODO: make a similar exception for the BUFR library in case it is
# imported from a location outside the L2B source tree

SUBDIRS=`ls -F -1 | egrep "./" | grep -v CVS | grep -v lost+found | grep -v "Test/" | grep -v ee_cfi_software | cut -d/ -f1`
SUBDIRSTEST=`ls -F -1 ./Test | egrep "./" | grep -v CVS | cut -d/ -f1`

#echo "SUBDIRS = $SUBDIRS"
for SUBDIR in $SUBDIRS; do \
(
  # allow other users to read all files in the tree
  #echo "setting permissions in: $SUBDIR";
  chmod a+rx ./$SUBDIR; 
  chmod -R a+r ./$SUBDIR; 
)
done

#echo "SUBDIRSTEST = $SUBDIRSTEST"
for SUBDIR in $SUBDIRSTEST; do \
(
  # allow other users to read all files in the tree
  #echo "setting permissions in: ./Test/$SUBDIR";
  chmod a+rx ./Test/$SUBDIR; 
  chmod -R a+r ./Test/$SUBDIR; 
)
done
