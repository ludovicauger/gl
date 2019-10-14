#!/usr/bin/env python

#  #[ Documentation:

#
# a little script to:
#   -unpack the binary datapack/installtest
#   -to verify that the filenames after extracting are correct
#   -and to try to fix small truncation problems on filenames
#    on some platforms (i.e. ecgate/hpc* at ECMWF)
# 
# written by: J. de Kloe, KNMI
# modifications:
#   29-Jan-2010 original version
#   22-Feb-2010 removed wait() call, which caused trouble at ECMWF
#   27-Apr-2010 fixed tar issues on ibm machines (ecgate, ca1)
#   27-Apr-2011 first attempt to make it compatible with python v2.3.3
#   20-May-2011 fully backported to python v2.2.3 now
#   24-Aug-2011 some small layout changes in error prints
#   31-Oct-2012 adapted to handle the installtest package as well
#   28-Nov-2012 add check on unhandled files in the tarball
#   04-Dec-2012 fix bug that occurred during rename stage at ecgate
#   14-Apr-2017 ensure produced filelist is sorted
#
#  #]
#  #[ imported modules
import os         # operating system functions
import sys        # system functions
#import tarfile    # handle tar archives
import shutil     # provides some easy file copying commands

try:
    import subprocess # handling of sub-processes
    subprocess_loaded = True
except ImportError:
    subprocess_loaded = False
#  #]

def run_cmd(Cmd):
    #  #[
    if subprocess_loaded:
        SubPr = subprocess.Popen(Cmd,shell=True,
                                 stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE)
        # get the output
        lines_stdout = SubPr.stdout.readlines()
        lines_stderr = SubPr.stderr.readlines()
    else:
        os.system(Cmd)
	lines_stdout = []
        lines_stderr = []

    return (lines_stdout,lines_stderr)
    #  #]

print "Running python datapack/installtest helper script"
#  #[ get the datapack/installtest filename
num_args = len(sys.argv)
if not (num_args==2):
    print "Usage: ./Scripts/DatapackHandler.py <datapackname|installtestname>"
    sys.exit(1)

datapackname = sys.argv[1]

packagetype = 'unknown'
if '_datapack_'    in datapackname: packagetype = 'datapack'
if '_installtest_' in datapackname: packagetype = 'installtest'

print packagetype+" name = ",datapackname

#  #]
#  #[ untar the datapack/installtest and get the list of filenames from it

# note that unfortunately in python 2.4 the tarfile module was not yet
# able to handle symbolic links, so the list of contents of the datapack
# would be truncated as soon as a symbolic linke was found.
# This is fixed in python 2.6, but since we need to be compatible to earlier
# versions for now, we need a workaround using os.system() for now.

# get the list of filenames from the tarfile
#TarFileObj = tarfile.open(datapackname,'r:gz')
#list_of_names = TarFileObj.getnames()
#TarFileObj.close()

# get the name of the tar executable
tar_command = "undefined"
try:
    for l in open("Systemsettings").readlines():
        # this is not compatible with python 2.2.3 on Finn's machine!
        # if "TAR_EXE" in l:
        if l.find("TAR_EXE") != -1:
            tar_command = l.split('=')[1].replace('\n','')
except:
    print 'ERROR: could not open the Systemsettings file'
    sys.exit(1)
    
if (tar_command == "undefined"):
    print "ERROR: tar command seems undefined in Systemsettings"
    print "This should never happen ...."
    sys.exit(1)

print "Using: TAR_EXE="+tar_command

# note that this copying, ungzipping and untarring is identical to
# what is done in the unpack_tarball script.
# However, since python is not always available, we need both
# implementations

tarfilename    = "temp.tar"
tarzipfilename = tarfilename+".gz"

# remove an old copy that might be present from a failed previous attempt
if (os.path.exists(tarzipfilename)):
    try:
        os.remove(tarzipfilename)
    except:
        print "ERROR: could not remove old zip file: "+tarzipfilename
        print "might be a permissions problem..."
        sys.exit(1)

# remove an old copy that might be present from a failed previous attempt
if (os.path.exists(tarfilename)):
    try:
        os.remove(tarfilename)
    except:
        print "ERROR: could not remove old tar file: "+tarfilename
        print "might be a permissions problem..."
        sys.exit(1)

if not os.path.exists(datapackname):
    print "ERROR: could not find "+packagetype+" file: ",datapackname
    sys.exit(1)

# making temporary copy of tar.gz file
print "making temporary copy of tar.gz file"
try:
    shutil.copy(datapackname,tarzipfilename)
except:
    print "ERROR: could not copy "+packagetype+" file: "+datapackname
    print "to the temporary file: "+tarzipfilename
    print "might be a quota or permissions problem..."
    sys.exit(1)

# making sure permission to write is set
os.chmod(tarzipfilename,0700)

# unzipping temporary copy of tar.gz file
print "unzipping temporary copy of tar.gz file"
Cmd = "gzip -d "+tarzipfilename
(lines_stdout,lines_stderr) = run_cmd(Cmd)
if (len(lines_stderr)>0):
    print "gzip -d command failed, cannot unzip "+packagetype+"..."
    print "lines_stderr = "
    for l in lines_stderr:
        print '     ['+l.replace('\n','')+']\n'
    sys.exit(1)

# extracting the files from tar file
print "unpacking the "+packagetype
Cmd = tar_command+" xvf "+tarfilename
(lines_stdout,lines_stderr) = run_cmd(Cmd)
if (len(lines_stderr)>0):
    print "tar xvf command failed, cannot untar "+packagetype+"..."
    print "lines_stderr = "
    for l in lines_stderr:
        print '     ['+l.replace('\n','')+']\n'
    sys.exit(1)

# extracting filenames from tar file
print "extracting filenames from the "+packagetype+" tar file"
Cmd = tar_command+" tvf "+tarfilename
(lines_stdout,lines_stderr) = run_cmd(Cmd)
# note: on ecgate the gnutar command prints lines like this to stderr:
#       "gnutar: Skipping to next file header"
#       but only for the tvf command, not for the xvf command!
#       (looks like a bug to me in this gnutar version)
#       For now consider this 'normal' behaviour on this machine and 
#       do not trigger an error if it occurs.
lines_stderr_copy = []
for l in lines_stderr:
    if not "Skipping to next file header" in l:
        lines_stderr_copy.append(l)
if (len(lines_stderr_copy)>0):
    print "lines_stderr = "
    for l in lines_stderr:
        print '     ['+l.replace('\n','')+']\n'
    print "tar tvf command failed, cannot check "+packagetype+" filenames..."
    sys.exit(1)

list_of_names = []
for l in lines_stdout:
    # note that the tar command on ecgate seems to insert blank lines
    # after printing a symbolic link entry, so ignore these
    if not (l.strip() == ""):
        # check for the signature of a symbolic link
        if (" -> " in l):
            # this is how gnutar represents symlinks
            symbparts = l.split(" -> ")
            parts = symbparts[0].split()
        elif (" symbolic link to " in l):
            # this is how the default tar on AIX represents symlinks
            symbparts = l.split(" symbolic link to ")
            parts = symbparts[0].split()        
        else:
            parts = l.split()

        try:
            list_of_names.append(parts[-1].replace('\n',''))
        except:
            print "ERROR interpreting failed for line: "
            print "["+l+"]"
            print "parts = "+str(parts)+""
            sys.exit(1)

# clean up: removing temporary copy of tar file
try:
    os.remove(tarfilename)
except:
    print "WARNING: removing temporary tar file failed"
    print "might be a permissions problem..."
    # continue anyway if we have reached this point

if subprocess_loaded:
    print "filenames successfully extracted from "+packagetype
else:
    print 'subprocess module not available, '+\
          'skipping check on extracted filenames'

#  #]
#  #[ store the filelist to allow it to be reused by this script
# in a next run on a different machine for checking and
# correcting problematic long filenames
# Storing it in TmpFiles assures that the run_feedback_agent.py
# will take a copy and report it back to us in case of trouble
tmp_dir = "Scripts/TmpFiles"
if (not os.path.exists(tmp_dir)):
    try:
        os.mkdir(tmp_dir)
    except:
        print "ERROR: could not create output dir: "+tmp_dir
        sys.exit(1)

if packagetype=='datapack':
    listing_file = os.path.join(tmp_dir,"binary_datapack_listing.txt")
else:
    listing_file = os.path.join(tmp_dir,"installtest_listing.txt")
try:
    fd = open(listing_file,'wt')
    if subprocess_loaded:
        for n in sorted(list_of_names):
            fd.write(n+'\n')
    else:
        fd.write('could not extract filelist because in this python '+\
                 'installation the subprocess module is not available')
    fd.close()
except:
    print "ERROR: could not open or write to file: "+listing_file
    sys.exit(1)
        
print "Generated file: ",listing_file

#  #]
#  #[ read the list of expected filenames

if packagetype=='datapack':
    expected_filename_list = "Scripts/binary_datapack_listing.txt.expected"
else:
    expected_filename_list = "Scripts/installtest_listing.txt.expected"

try:
    fd = open(expected_filename_list,'rt')
    list_of_expected_filenames = []
    for l in fd.readlines():
        list_of_expected_filenames.append(l.replace('\n',''))
except:
    print "ERROR: could not read the file: "+expected_filename_list
    print "This seems a serious problem in your source directory; "
    print "maybe your untar or unzip command failed?"
    sys.exit(1)

#  #]
#  #[ verify result of the tar command
# copy the two lists to allow keeping a registration of non-matching files
copied_list_of_expected_filenames = []
copied_list_of_expected_filenames.extend(list_of_expected_filenames)
copied_list_of_names = []
copied_list_of_names.extend(list_of_names)
copied_list_of_names2 = []

num_good_files = 0
num_fixed_files = 0
num_missing_files = 0

for n in list_of_expected_filenames:
    # check if the file really is present
    if not (os.path.exists(n)):
        print "ERROR: missing file: ",n
        num_missing_files = num_missing_files + 1
    else:
        # print "OK: ",n
        num_good_files = num_good_files + 1

        # remove the verified files from the copied lists
        try:
            copied_list_of_expected_filenames.remove(n)
        except:
            print "ERROR: file "+n
            print "was not present in list: copied_list_of_expected_filenames"
            print "This points at a programming error in DatapackHandler.py"
            print "or a bug in the tar command."
            print "(continuing anyway)"
            
        try:
            copied_list_of_names.remove(n)
        except:
            if subprocess_loaded:
                print "ERROR: file "+n
                print "was not present in list: copied_list_of_names"
                print "This points at a programming error in DatapackHandler.py"
                print "or a bug in the tar command."
                print "(continuing anyway)"
            else:
                # this is expected behaviour because the list_of_names
                # is not available if the subprocess module cannot be loaded
                pass

if not subprocess_loaded and (num_missing_files>0):
    print 'WARNING:'
    print 'sorry, some files seem truncated by your version of the tar'
    print 'command, and because your python version does not have the'
    print 'subprocess module available, the automatic reconstruction algorithm'
    print 'cannot be used on this system'
    print 'You have the following options:'
    print '==>install a recent python version that includes the'
    print '   subprocess module (see http://www.python.org/getit/)'
    print '==>if you cannot change the python version, try to install a'
    print '   standalone version of the subprocess module'
    print '   (see http://www.lysator.liu.se/~astrand/popen5/)'
    print '==>inspect the text output of the tar command called by this'
    print '   DataPackHandler.py script, and compare it to the content of'
    print '   the file: '+expected_filename_list
    print '   Then manually try to correct any truncated filenames'
    print '   BEFORE starting the compile and test stage of the L2BP software.'
    print 'END OF WARNING'
#  #]
#  #[ try to reconstruct truncated filenames
if subprocess_loaded and (num_missing_files>0):
    print "Expected files not found in the tar archive:"
    for n in copied_list_of_expected_filenames:
        print n
    print "Unexpected files found in the tar archive:"
    for n in copied_list_of_names:
        print n
    print "Trying to rename files...."
    # assumptions:
    # -copied_list_of_names contains truncated filenames
    # -copied_list_of_expected_filenames contains the correct filenames

    # a little sorting function to sort a list (largest string first)
    def sort_by_length(a,b):
        if (len(a)>len(b)):
            return -1
        elif (len(a)<len(b)):
            return 1
        else:
            return 0

    copied_list_of_names.sort(cmp=sort_by_length)
    # a 2d copy for administration purposes within the next for loop
    copied_list_of_names2.extend(copied_list_of_names)
    #copied_list_of_expected_filenames.sort(cmp=sort_by_length)
    
    for truncated_name in copied_list_of_names:
        # find the corresponding correct name
        correct_name = None
        for n in copied_list_of_expected_filenames:
            if (truncated_name in n):
                if (correct_name==None):
                    correct_name = n
                else:
                    # this will probably never occur
                    print "ERROR: reconstruction of filenames failed"
                    print "it seems multiple files have the same name after"
                    print "extraction from the "+packagetype+" ...."
                    print "truncated_name = ",truncated_name
                    sys.exit(1)
        if (correct_name is None):
            print "ERROR: reconstruction of filenames failed"
            print "original filename seems not present in list of expected"
            print packagetype+" filenames ...."
            print "truncated_name = ",truncated_name
            for n in copied_list_of_expected_filenames:
                print "available_name = ",n
            sys.exit(1)
            
        # rename the file
        print "Renaming: ",truncated_name
        print "to:       ",correct_name
        try:
            os.rename(truncated_name,correct_name)
        except:
            print "ERROR: could not rename file: "+truncated_name
            print "to the reconstructed name: "+correct_name
            print "might be a permissions problem ..."
            sys.exit(1)
        
        # remove the names from the 2 copied lists
        copied_list_of_expected_filenames.remove(correct_name)
        # don't do this! modifying the list that is currently being
        # iterated on in the for loop confuses this script!
        #copied_list_of_names.remove(truncated_name)
        copied_list_of_names2.remove(truncated_name)
        
        # adjust the counters
        num_missing_files = num_missing_files-1
        num_fixed_files   = num_fixed_files  +1
#  #]
#  #[ print a summary of the results
print "----------------------------"
print "Verified: ",len(list_of_expected_filenames)," files"
print "num_good_files    = ",num_good_files
print "num_fixed_files   = ",num_fixed_files
print "num_missing_files = ",num_missing_files
print "----------------------------"

if (num_missing_files>0):
    print "ERROR: unpacking "+packagetype+" failed"
    print "Are you sure the list of expected filenames is correct???"
    sys.exit(1)

if len(copied_list_of_names2)>0:
    print "ERROR: the "+packagetype+" datapack contained more files than"
    print "are listed in the list of expected files!"
    print "This either is an error by the L2BP developers who maybe forgot"
    print "to update the list, or it is a bug in the unpack script."
    print "Both cases should be reported to the L2BP as a bug!"
    print ""
    print "Leftover files are:"
    print "="*50
    for name in copied_list_of_names2:
        print "==>"+name
    print "="*50
    sys.exit(1)
#  #]
