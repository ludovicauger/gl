#!/usr/bin/env python

#  #[ documentation
#
# This script (inspired on the quality feeback agent from firefox)
# is intended to be run after completion of the test suite.
# It must be run inside the Test/ directory of the L2bP source code tree
# after performing the test stage.
#
# This script should:
#
# 1) check if there are any fails
# 2) if there are failing tests, collect the needed outputfiles
#    in a tarfile for easier analysis by the L2BP team
# 3) display a message to the user what he should do, i.e.
#    send an email to the L2BP team reporting the error, and attached
#    the just composed tarfile.
#
# Note that the output of this script should probably be made visible
# when the build script is being used. This will require some more effort
# since the output of this first version will end up in the
# file build_L2BP.testlog, and will thus not directly be visible to
# the user. Maybe the build script could do a cat of part of this logfile
# if we let this python script write some special markers in its output.
#
# This script was created by: J. de Kloe, KNMI
#
# Modifications:
# 30-Jan-2009 J. de Kloe  initial version
# 09-Feb-2009 J. de Kloe  corrected expected_nr_of_testresults
#                         and added a test which should report if a
#                         mistake is made in this number in the future.
# 18-Feb-2009 J. de Kloe  implemented the collection of settings and files
#                         that may assist us in investigating the
#                         error that occurred.
# 17-Mar-2009 J. de Kloe  added /proc/cpuinfo to be copied, to get some
#                         info on the cpu type used for the test run
# 02-Apr-2009 J. de Kloe  added CommandExists function, and force it to
#                         use the csh to be able to use its which function
# 14-May-2009 J. de Kloe  added reporting targets of the symbolic links
#                         present in the support directory
# 22-Jun-2009 J. de Kloe  updated number of tests
# 29-Jul-2009 J. de Kloe  added some diagostic info on the compiler
#                         path and version (f90 and cc)
# 04-Aug-2009 J. de Kloe  add a number of safety checks before opening files,
#                         implement different options to retrieve the
#                         Fortran90/c compiler version on the different
#                         machines.
# 07-Aug-2009 J. de Kloe  updated compiler version handling
# 13-Aug-2009 J. de Kloe  updated compiler version handling to let it produce
#                         some usefull results on the MF setup as well
# 25-Jun-2010 J. de Kloe  updated number of tests
# 11-Aug-2010 B.Krzeminski increased expected nr of tests by 4
# 13-Apr-2011 J. de Kloe  updated expected number of tests to 260
# 19-Apr-2011 J. de Kloe  updated expected number of tests to 263
# 02-May-2011 J. de Kloe  updated expected number of tests to 264
# 23-May-2011 J. de Kloe  add alternative method for retrieving cpuinfo
# 23-Jun-2011 J. de Kloe  updated expected number of tests to 272
# 08-Jul-2011 J. de Kloe  updated expected number of tests to 279
# 23-Aug-2011 J. de Kloe  updated expected number of tests to 276
# 30-Aug-2011 J. de Kloe  updated expected number of tests to 275
# 01-Sep-2011 J. de Kloe  updated expected number of tests to 272
# 07-Sep-2011 J. de Kloe  updated expected number of tests to 275
# 23-Sep-2011 J. de Kloe  updated expected number of tests to 279
# 02-Nov-2011 J. de Kloe  updated expected number of tests to 280
# 11-Jan-2012 J. de Kloe  updated expected number of tests to 284
# 20-Mar-2012 J. de Kloe  number of tests to 286 and a small bugfix
# 22-Mar-2012 J. de Kloe  number of tests to 299
# 23-Aug-2012 M. Rennie   number of tests to 298, removed lexer test
# 25-Mar-2013 J. de Kloe  number of tests to 301
# 25-Feb-2014 J. de Kloe  number of tests to 305
# 04-Mar-2014 J. de Kloe  number of tests to 304, remove unbuff test
# 14-Mar-2014 J. de Kloe  add logfiles from BUFR_install stage
# 14-Mar-2014 J. de Kloe  retrieve ulimit settings
# 02-Apr-2014 J. de Kloe  updated expected number of tests to 306
# 15-Apr-2014 J. de Kloe  updated expected number of tests to 309
# 23-Jun-2014 J. de Kloe  updated expected number of tests to 312
# 10-Jun-2015 J. de Kloe  updated expected number of tests to 320
# 02-Nov-2015 J. de Kloe  updated expected number of tests to 327
# 03-Dec-2015 J. de Kloe  updated expected number of tests to 331
# 11-Dec-2015 J. de Kloe  updated expected number of tests to 334
# 17-Feb-2016 J. de Kloe  updated expected number of tests to 337
# 21-Mar-2016 J. de Kloe  updated expected number of tests to 344
# 10-Jun-2016 J. de Kloe  updated expected number of tests to 346
# 13-Jun-2016 J. de Kloe  updated expected number of tests to 347
# 13-Jul-2016 J. de Kloe  updated expected number of tests to 350
# 18-Jul-2016 J. de Kloe  updated expected number of tests to 351
# 09-Aug-2016 J. de Kloe  updated expected number of tests to 354
# 15-Aug-2016 J. de Kloe  updated expected number of tests to 358
# 14-Sep-2016 J. de Kloe  updated expected number of tests to 360
# 11-Oct-2016 J. de Kloe  updated expected number of tests to 363
# 18-Nov-2016 J. de Kloe  updated expected number of tests to 365
# 07-Dec-2016 J. de Kloe  updated expected number of tests to 364
# 15-Jun-2017 J. de Kloe  updated expected number of tests to 361
# 27-Jun-2017 J. de Kloe  updated expected number of tests to 362
# 07-Aug-2017 J. de Kloe  updated expected number of tests to 370
#
#  #]
#  #[ imported modules
import os, time
# if needed, symlink to the retrieve_compiler_versions.py file
# to allow it to be imported

Source      = "../Scripts/retrieve_compiler_versions.py"
Destination = "retrieve_compiler_versions.py"
if (not os.path.exists(Destination)):
    os.symlink(Source,Destination)
           
from retrieve_compiler_versions import *
#  #]
#  #[ settings
expected_nr_of_testresults = 370
contact_info = "kloedej@knmi.nl, or Michael.Rennie@ecmwf.int"
Tmpfiles     = "../Scripts/TmpFiles"
TestDirName  = "Test"
TestDir      = os.path.join("..",TestDirName)
accumulated_file_name = "testresults.accumulated"
accumulated_file = os.path.join(TestDir,accumulated_file_name)
#  #]
#  #[ functions
def CommandExists(cmd):
    #  #[
    tmpfile = "tempfile_testresult_CommandExists."+cmd+".txt"
    ExitStatus = os.system("csh -c 'which "+cmd+" >& "+tmpfile+"'")
    if (ExitStatus == 0):
        #print cmd+" command seems installed ...\n"
        NotesFD.write(cmd+" command seems installed ...\n")
        result = True
    else:
        #print cmd+" command seems not installed ...\n"
        result = False
    os.remove(tmpfile)
    return result
    #  #]
#  #]
#  #[ check if there are any fails
# possible fails are:
# -tests reporting a difference between output and expected output
# -tests that are missing, due to failure of creating input files
#  on which they depend, or due to compilation problems.

nr_passed_tests      = 0
nr_failed_tests      = 0
nr_skipped_tests     = 0
problems_found       = False

if (os.path.exists(accumulated_file)):
    lines = open(accumulated_file).readlines()
    for line in lines:
        l=line.lower()
        if (l.find("passed")>-1):  nr_passed_tests  = nr_passed_tests+1
        if (l.find("failed")>-1):  nr_failed_tests  = nr_failed_tests+1
        if (l.find("skipped")>-1): nr_skipped_tests = nr_skipped_tests+1
else:
    problems_found = True

nr_of_missing_testresults = expected_nr_of_testresults - \
                            nr_passed_tests - \
                            nr_failed_tests - \
                            nr_skipped_tests

# Determine the expected number of skipped tests
# Method:
# if the file "../library_definition" contains the line
# "TESTTARGETS_EE_CFI_WRAPPER_MODULE = dummy"
# then 6 tests in Test/ee_cfi_wrapper_module/ are skipped
# if it also contains the line
# "TESTTARGETS_EE_CFI_SOFTWARE       = dummy"
# then 3 tests in Test/ee_cfi_software/ are skipped

lines=[]
if (os.path.exists("../library_definition")):
    lines = open("../library_definition").readlines()
expected_nr_skipped_tests = 0
for line in lines:
    if (line.find("TESTTARGETS_EE_CFI_WRAPPER_MODULE = dummy") > -1):
        expected_nr_skipped_tests = expected_nr_skipped_tests+6
    if (line.find("TESTTARGETS_EE_CFI_SOFTWARE       = dummy") > -1):
        expected_nr_skipped_tests = expected_nr_skipped_tests+3

print "===================================="
print "summary of all tests:"
print "nr of passed  tests: ",nr_passed_tests
print "nr of failed  tests: ",nr_failed_tests
print "nr of skipped tests: ",nr_skipped_tests
if (nr_of_missing_testresults>0):
    print "NR OF MISSING TEST RESULTS: ",nr_of_missing_testresults
if (nr_of_missing_testresults<0):
    print "SCRIPT ERROR: "
    print "A NEGATIVE NR OF MISSING TESTRESULTS WAS DETECTED: ",\
          nr_of_missing_testresults
    print "This may happen for the following reasons:"
    print "  1) The test suite was run multiple times, without doing"
    print "     a proper make clean command in between. If this is the"
    print "     case, please issue a make clean command and try again."
    print "  2) The run_feedback_agent.py script contains an error, and"
    print "     probably the L2B-team forgot to update the expected number"
    print "     of test results. If this happens please report this to"
    print "     the L2B team by email using one of these mail adresses:"
    print "     "+contact_info+"\n"
    
print "===================================="

if (nr_of_missing_testresults>0):
    problems_found = True
    print "TEST SUITE ERROR: some test results seem missing"

if (nr_failed_tests>0):
    problems_found = True
    print "TEST SUITE ERROR: some tests failed"

if (expected_nr_skipped_tests != nr_skipped_tests):
    problems_found = True
    print "SCRIPT ERROR: nr_skipped_tests seems wrong"
    print "expected_nr_skipped_tests = ",expected_nr_skipped_tests
    print "found nr_skipped_tests    = ",nr_skipped_tests
#  #]

if (problems_found):
    #  #[ collect the needed settings and outputfiles in a tarfile
    print "collecting information for easier analysis by the L2BP team ..."
    #  #[ create the FeedbackDir
    CurrentDateTimeValues = time.gmtime()
    CurrentYear   = "%4.4i" % CurrentDateTimeValues[0]
    CurrentMonth  = "%2.2i" % CurrentDateTimeValues[1]
    CurrentDay    = "%2.2i" % CurrentDateTimeValues[2]
    CurrentHour   = "%2.2i" % CurrentDateTimeValues[3]
    CurrentMinute = "%2.2i" % CurrentDateTimeValues[4]
    CurrentSecond = "%2.2i" % CurrentDateTimeValues[5]
    CurrentDateTimeStr = CurrentYear+CurrentMonth +CurrentDay+"T"+\
                         CurrentHour+CurrentMinute+CurrentSecond
    FeedbackBaseDirName = "FeedbackDir_"+CurrentDateTimeStr
    FeedbackDirName = os.path.join(TestDir, FeedbackBaseDirName)

    # delete a previous directory with this name (however unlikely
    # that it exists), and create a fresh new one
    cmd = "rm -rf "+FeedbackDirName+";mkdir "+FeedbackDirName
    #print "executing command: "+cmd
    os.system(cmd)
    # at this point we do not yet have the FeedBackNotesFile open
    # so even if we would check the result this os.system command
    # we would not have a file to write the result to ...
    
    #  #]
    #  #[ open a textfile to collect notes on the feedback process
    FeedBackNotesFile = os.path.join(FeedbackDirName,"FeedbackNotes.txt")
    try:
        NotesFD = open(FeedBackNotesFile,"w")
    except:
        print "ERROR: could not write the FeedBackNotesFile: "+\
              FeedBackNotesFile
        print "Please make sure permissions are correct to allow for"
        print "writing files, before trying to run the L2BP software"
        os._exit(1)

    if (not os.path.exists(accumulated_file)):
        NotesFD.write("The file "+accumulated_file+" seems not present\n")
    #  #]
    #  #[ cat /proc/cpuinfo to a text file
    # try this in 2 ways, since the direct copying of the file seems
    # not to work on Mike's machine.
    cmd = 'cat /proc/cpuinfo > '+os.path.join(Tmpfiles,'cpuinfo2')
    os.system(cmd)
    #  #]
    #  #[ cat ulimit settings to a text file
    # assume the default shell used by os.system is bash
    cmd = 'ulimit -a > '+os.path.join(Tmpfiles,'ulimit_settings')
    os.system(cmd)
    #  #]
    #  #[ collect settings and log files:
    FilesToCollect = ["../Systemsettings",
                      "../Makeoptions",
                      "../build_L2BP.log",
                      "../build_L2BP.testlog",
                      "../BUFR_install/BUFR_BUILD_LOG.txt",
                      "../BUFR_install/BUFR_BUILD_ERRORLOG.txt",
                      "/proc/cpuinfo",
                      os.path.join(Tmpfiles,'cpuinfo2'),
                      os.path.join(Tmpfiles,'ulimit_settings'),
                      ] # note: cpuinfo is present on linux only 
                      
    for file in FilesToCollect:
        if (os.path.exists(file)):
            cmd = "cp "+file+" "+FeedbackDirName
            NotesFD.write("executing command: "+cmd+"\n")
            ExitStatus = os.system(cmd)
            if (ExitStatus != 0):
                NotesFD.write("shell command failed ...\n")
        else:
            NotesFD.write("File not present: "+file+"\n")
    #  #]
    #  #[ retrieve the L2BP version number
    L2BVERSION = "undefined"
    if (os.path.exists("../Systemsettings")):
        for line in open("../Systemsettings","r").readlines():
            if (line.find("L2BP_VERSION") > -1):
                L2BVERSION = line[13:].replace('\n','')
                NotesFD.write("L2BVERSION = "+L2BVERSION+"\n")
    #  #]
    #  #[ retrieve the F90/c compiler name/version and python version number
    NotesFD.write("--------\n")
    NotesFD.write("Reporting RetrieveCompilerVersions results generated "+\
                  "on compilation machine:\n")
    ResultFile = os.path.join(Tmpfiles,"RetrievedVersions.txt")
    if (os.path.exists(ResultFile)):
        fd = open(ResultFile,"r")
        for r in fd.readlines():
            NotesFD.write(r)
        fd.close()

    NotesFD.write("--------\n")
    NotesFD.write("Executing RetrieveCompilerVersions on test machine:\n")
    TmpfileDir = os.path.join(FeedbackDirName,
                              "RetrievedVersionsDuringTesting")
    result = RetrieveCompilerVersions(TmpfileDir)
    for r in result:
        NotesFD.write(r+"\n")
    NotesFD.write("--------\n")        

    # copy all previous version results (requested at the time
    # Set_Systemsettings.sc was run) to the feedback dir.
    Cmd = "cp -R "+Tmpfiles+" "+\
          os.path.join(FeedbackDirName,"RetrievedVersionsDuringCompilation")
    os.system(Cmd)

    #  #]
    #  #[ collect test results for all failing tests
    List_of_Files_to_Copy = []
    if (os.path.exists(accumulated_file)):
        List_of_Files_to_Copy.append(('./',accumulated_file))
        # remember the line above the one with the "not equal"
        # string, since that is the one holding the test number
        prev_line = None
        for line in open(accumulated_file,"r").readlines():
            if (line.find(" is not equal to file: ") > -1):
                pos1 = line.find("==>File:")
                pos2 = line.find(" is not equal to file: ")
                outputfile = line[pos1+9:pos2]
                if (prev_line != None):
                    pos = prev_line.find(" FAILED in directory")
                    TestNumber = prev_line[:pos]
                    TestDirFullPath = prev_line[pos+21:].replace('\n','')
                    (part1,part2)   = os.path.split(TestDirFullPath)
                    ThisTestDir     = part2
                    FullFileName = os.path.join(ThisTestDir,outputfile)
                    List_of_Files_to_Copy.append((ThisTestDir,FullFileName))
                    NotesFD.write("Adding outputfile: "+FullFileName+"\n")
                    NotesFD.write("which caused failure of test: "+\
                                  TestNumber+"\n")
                    NotesFD.write("in directory: "+ThisTestDir+"\n")
                else:
                    NotesFD.write("programming problem in "+\
                                  "run_feedback_agent.py: prev_line seems"+\
                                  "undefined ...\n")

            prev_line = line
            
    # do the actual copying of the found problematic files
    for (dir,file) in List_of_Files_to_Copy:
        resultfile = os.path.join(TestDir,file)
        if (os.path.exists(resultfile)):
            cmd = "mkdir -p "+os.path.join(FeedbackDirName,TestDirName,dir)
            NotesFD.write("executing command: "+cmd+"\n")
            ExitStatus = os.system(cmd)
            if (ExitStatus != 0):
                NotesFD.write("shell command failed ...\n")
            cmd = "cp "+resultfile+" "+\
                  os.path.join(FeedbackDirName,TestDirName,dir)
            NotesFD.write("executing command: "+cmd+"\n")
            ExitStatus = os.system(cmd)
            if (ExitStatus != 0):
                NotesFD.write("shell command failed ...\n")
        else:
            NotesFD.write("File not present: "+resultfile+"\n")
    #  #]
    #  #[ target of the symlinks:
    NotesFD.write("Checking symbolic links in the build tree\n")
    SymLinksToCheck = ["../ee_cfi_software",
                       "../Preproc_module",
                       "../xml_module",
                       "../library_definition",
                       "../support/compiler_features.F90",
                       "../support/latlon_handling.F90"]
    for symlink in SymLinksToCheck:
        if (os.path.exists(symlink)):
            if (os.path.islink(symlink)):
                NotesFD.write("The symbolic link: "+symlink+"\n")
                NotesFD.write("points to: "+os.path.realpath(symlink)+"\n")
            else:
                NotesFD.write(symlink+" was expected to be a symbolic link\n")
                NotesFD.write("but that seems not the case.\n")
                if (os.path.isdir(symlink)):
                    NotesFD.write("it seems to be a dir in stead\n")
                if (os.path.isfile(symlink)):
                    NotesFD.write("it seems to be a regular file i stead\n")
        else:
            NotesFD.write("Symlink not present: "+symlink+"\n")
    #  #]
    #  #[ checking datapack size
    # first get the datapack name used by this L2BP release
    DataPackName = None
    install_script_datapack = "../Scripts/install_binary_datapack.sc"
    if (os.path.exists(install_script_datapack)):
        for line in open(install_script_datapack,"r").readlines():
            if (line.find("set datapackname") > -1):
                DataPackName = line[19:].replace('\n','')

    if (DataPackName == None):
        NotesFD.write("Retrieving the DataPackName failed ...\n")
    else:
        # in case it is a symbolic link, get the real pathname
        realfilename = os.path.realpath(os.path.join("../",DataPackName))
        size = os.path.getsize(realfilename)
        NotesFD.write("DataPackName is:"+DataPackName+"\n")
        NotesFD.write("DataPackSize is:"+str(size)+" bytes\n")
    #  #]
    #  #[ create a tarfile of the result
    # check which tar command to use
    # gnutar is often installed on machines that have a different native
    # tar version. This often gives problems with the very long filenames
    # in our software, so if it exists we prefer to use gnutar
    TarCommand = None
    cmd = "gnutar"
    if (CommandExists(cmd)):
        TarCommand = cmd
    else:
        cmd = "tar"
        if (CommandExists(cmd)):
            TarCommand = cmd
    
    # probe for the existence of the different zip commands
    # to see which to use. gzip seems to give the best compression
    # for now, so make that the first to be tested.
    ZipCommand   = None
    ZipExtension = None
    ExitStatus = os.system("which gzip &> /dev/null")
    if (ExitStatus == 0):
        NotesFD.write("gzip command seems installed ...\n")
        ZipCommand   = "gzip"
        ZipExtension = ".gz"
    else:
        ExitStatus = os.system("which bzip2 &> /dev/null")
        if (ExitStatus == 0):
            NotesFD.write("bzip2 command seems installed ...\n")
            ZipCommand   = "bzip2"
            ZipExtension = ".bz2"
        else:
            ExitStatus = os.system("which zip &> /dev/null")
            if (ExitStatus == 0):
                NotesFD.write("zip command seems installed ...\n")
                ZipCommand   = "zip"
                ZipExtension = ".zip"

    if (TarCommand == None):
        write("No suitable tar command seems installed ...\n")
        if (ZipCommand == None):
            write("No suitable gzip/bzip2/zip command seems installed ...\n")
    else:
        # define the name of the resulting tar archive
        ProblemReportFileName = "L2BP_problem_report_"+L2BVERSION+\
                                "_"+CurrentDateTimeStr
        ProblemReportTarFileName = ProblemReportFileName+".tar"
        ProblemReportZippedFileName = ProblemReportTarFileName+ZipExtension

        # define the tar and zip commands to be executed
        cmd1 = 'cd ../Test/;'+TarCommand+" cvf "+ProblemReportTarFileName+\
               " "+FeedbackBaseDirName
        if (ZipCommand == "zip"):
            cmd2 = 'cd ../Test/;'+ZipCommand+" "+ProblemReportZippedFileName+\
                   " "+ProblemReportTarFileName
        else:
            cmd2 = 'cd ../Test/;'+ZipCommand+" "+ProblemReportTarFileName
            
        # close the FeedBackNotesFile before doing the actual tarring
        NotesFD.write("executing command: "+cmd1+"\n")
        NotesFD.write("      and command: "+cmd2+"\n")
        NotesFD.close()

        # do the tarring and zipping
        os.system(cmd1)
        if (ExitStatus != 0):
            print("shell command failed: "+cmd1)
        os.system(cmd2)
        if (ExitStatus != 0):
            print("shell command failed: "+cmd2)

    #  #]
    #  #[ display a message to the user what he should do
    print "\n\nDear L2BP user,\n"
    print "The L2BP installation test that you have just run detected"
    print "some problems."
    print "Some details about these can be found in the file: "
    print "     ==>"+TestDirName+"/"+accumulated_file_name+"\n"
    print "if you wish to report this problem to the L2BP development"
    print "team, then please attach the file: "
    print "    Test/"+ProblemReportZippedFileName
    print "to an email and send it to: \n"
    print "    "+contact_info+"\n"
    print "Thanks for your cooperation.\n"
    #  #]
    #  #]
