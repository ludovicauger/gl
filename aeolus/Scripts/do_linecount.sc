#!/usr/bin/env csh

##############################################################################
# written by: J. de Kloe
#
# Modifications:
#   23-Apr-2007 J. de Kloe  adapted to the current branch
#   13-Jan-2012 J. de Kloe  updated to the current situation
#   04-May-2012 J. de Kloe  move 2 use_ scripts to the Scripts dir
#
##############################################################################

#echo "this script needs to be updated to the current situation before use"
#echo "especially the scriptlist at the end ...."
#exit 1

# the next 5 counting commands, piping the find result to recursively generate
# the list of applicable files to wc and then to awk to do the adding,
# should automatically work for any version of the software.

set dirname = ./

set result1=`find $dirname -name "*.F90" -exec wc -l {} \; | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result1files=`find $dirname -name "*.F90" | wc -l`

set result2=`find $dirname -name "*.c"   -exec wc -l {} \; | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result2files=`find $dirname -name "*.c" | wc -l`

# remark that there are 2 testoutput files ending with ".py",
# so remove them from the last, to keep the output correct
set result3=`find $dirname -name "*.py"   -exec wc -l {} \; | grep -v testoutput | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result3files=`find $dirname -name "*.py" | grep -v testoutput | wc -l`

set result4=`find $dirname -name "Make*"   -exec wc -l {} \; | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result4files=`find $dirname -name "Make*" | wc -l`

set result5=`find $dirname -name "Obj*"   -exec wc -l {} \; | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result5files=`find $dirname -name "Obj*" | wc -l`

echo "testting $dirname for *.F90, $result1, nr of files: $result1files"
echo "testting $dirname for *.c,   $result2, nr of files: $result2files"
echo "testting $dirname for *.py,  $result3, nr of files: $result3files"
echo "testting $dirname for Make*, $result4, nr of files: $result4files"
echo "testting $dirname for Obj*,  $result5, nr of files: $result5files"

set ScriptsInRoot = ( \
./configure \
./dummy_lib_def \
./ee_cfi_lib_def \
./Set_Makeoptions.sc )

set ScriptsInTest = ( \
./Test/check_exists \
./Test/check_datafile_exists \
./Test/check_executable_exists \
./Test/compare_result \
./Test/compare_result_hexdump \
./Test/compare_result_reals \
./Test/simplify_logging_lines \
./Test/Scripts/simplify_ReportFileName \
./Test/main/run_one_main_test.sc \
./Test/support/CreateTestNumericsExpected.sc \
)

set ScriptsInTools = ( `ls ./Tools/*.sc` )

set ScriptsInBufr = ( `ls ./BUFR_file_handling/*.sc` )

set ScriptsInMieCoreProcessing = ( `ls ./MieCoreProcessing/*.sc` )

# this would not work, because we are counting the *.py scripts
# with a separate command above
#set ScriptsInScripts = ( `ls -1 ./Scripts`)

set ScriptsInScripts = ( \
`ls -1 ./Scripts/*.sc` \
./Scripts/do_aeolus_setup \
./Scripts/do_aeolus_setup_for_gmkpack \
./Scripts/generate_makefiles_for_local_use \
./Scripts/install.txt \
./Scripts/RemoveObsoleteDirs \
./Scripts/unpack_tarball \
./Scripts/use_f95 \
./Scripts/use_g95 \
./Scripts/use_gfortran \
./Scripts/use_ifort \
./Scripts/use_mpif90 \
./Scripts/use_pgf90 \
./Scripts/use_pgf90_morgana \
./Scripts/use_xlf90 \
)

set ScriptsList = ( ${ScriptsInRoot} ${ScriptsInTest} ${ScriptsInTools} ${ScriptsInScripts} ${ScriptsInBufr} ${ScriptsInMieCoreProcessing} )
#echo $ScriptsList

#echo "total nr of lines in all scripts:"
# This works, but is rather verbose
#ls -1 $ScriptsList | xargs wc -l
#echo "total nr of scripts:"
#echo $ScriptsList | wc -w

set result6=`ls -1 $ScriptsList | xargs -l1 wc -l | awk '{s += $1} {print "nr. of lines is:",s}' | tail -1`
set result6files=`ls -1 $ScriptsList | wc -l`
echo "total nr of lines in scripts: $result6, nr of files: $result6files"
