#!/usr/bin/env python

#  #[ Documentation
#
# a little script, mainly for my own use, but might be usefull to others too,
# to test the L2BP processor with ESA's ThinLayerEmulator (TLE) software.
# It basically just copies a number of files from the just compiled L2BP
# install directory to the appropriate places, does some sanity checking,
# and fires the TLE GUI for testing.
#
# Note that before using this script the software must have been build
# using the build_L2BP.sc script provided in the build directory.
#
# Developed and tested with branch: nl8_CY35R3_Dec04_test
#
# Written by J. de Kloe, 07-Dec-2009
#
#  #]
#  #[ Modifications
# 07-Dec-2009 J.de Kloe   Initial version
# 11-May-2010 J. de Kloe  added a missing dir-create statement (needed when
#                         version number changes) and added some debug prints
#
#  #]
#  #[ imported modules
import os, sys, glob, shutil, subprocess
#  #]

# install TLE L2BP version from an install dir

#NumArgs   = len(sys.argv)
#print "NumArgs = ",NumArgs
#FirstArg  = sys.argv[1]
#print "FirstArg = ",FirstArg

(ScriptPath,ScriptName) = os.path.split(sys.argv[0])
print "ScriptPath = ",ScriptPath
print "ScriptName = ",ScriptName

AbsScriptsPath = os.path.abspath(ScriptPath)
# strip the Scripts dir from the full path
(L2BPsourcepath,part1) = os.path.split(AbsScriptsPath)
# strip the aeolus dir from the full path
(L2BPpath,part2) = os.path.split(L2BPsourcepath)

if ( (not (part1=="Scripts")) or 
     (not (part2=="aeolus"))   ):
    print "ERROR in: do_ThinLayerEmulator_test.py"
    print "The path is which this tool is installed should end with"
    print "aeolus/Scripts, but it seems to be: "+part1+'/'+part2
    sys.exit(1)
    
print "L2BPpath = ",L2BPpath

# retrieve the current software version
L2BPversion = '[undefined]'
lines = open(os.path.join(L2BPsourcepath,'Systemsettings'),'rt').readlines()
for l in lines:                      # 012345678901234567
    # extract a line with the format: "L2BP_VERSION=01.41"
    if (l[:14]=="L2BP_VERSION=0"):
        L2BPversion = l[14:18]

# set the other paths needed for installing the files needed for the
# TLE test run
L2BPinstallpath = os.path.join(L2BPpath,'install')
L2BPinstallTLE  = os.path.join(L2BPinstallpath,'TLE_testfiles')
L2BPname        = 'Test_L2BP_V'+L2BPversion

print "L2BPsourcepath  = ",L2BPsourcepath
print "L2BPpath        = ",L2BPpath
print "L2BPinstallpath = ",L2BPinstallpath
print "L2BPinstallTLE  = ",L2BPinstallTLE
print "L2BPname        = ",L2BPname

InputDataDir = "/TlStandAloneWorkArea/L2BP/InputDataSet"

# make sure InputDataDir exists
if not (os.path.exists(InputDataDir)):
    print "creating dir: ",InputDataDir
    os.makedirs(InputDataDir)

# remove any old files or symlinks in the InputDataDir
filelist = glob.glob(os.path.join(InputDataDir,'AE*'))
for f in filelist:
    print "deleting file: ",f
    os.remove(f)

# copy all needed Aeolus input files to the InputDataDir
filelist = glob.glob(os.path.join(L2BPinstallTLE,'AE*'))
for f in filelist:
    print "Copying file: ",f,' to: ',InputDataDir
    shutil.copy(f,InputDataDir)

ProcessorDir = os.path.join("/usr/acs/processors",L2BPname)

# make sure ProcessorDir exists
if not (os.path.exists(ProcessorDir)):
    print "creating dir: ",ProcessorDir
    os.makedirs(ProcessorDir)

# remove any old Tasktable file in the ProcessorDir
filelist = glob.glob(os.path.join(ProcessorDir,'TaskTable*'))
for f in filelist:
    print "deleting file: ",f
    os.remove(f)

# copy a new TaskTable file to the proper location
f = os.path.join(L2BPinstallTLE,'TaskTable.AE_L1B_L2B_WIND.xml')
print "Copying file: ",f,' to: ',ProcessorDir
shutil.copy(f,ProcessorDir)

LocalConfDir = '/usr/acs/conf/local'

# remove any old copy of the WSconfig file
filelist = glob.glob(os.path.join(LocalConfDir,'WSConfig*'))
for f in filelist:
    print "deleting file: ",f
    os.remove(f)

# copy a new WSconfig file to the proper location
f_src = os.path.join(L2BPinstallTLE,'WorkstationConfigurationFile.xml')
f_dst = os.path.join(LocalConfDir,"WSConfig.xml")
print "Copying file: ",f_src,' to: ',f_dst
shutil.copyfile(f_src,f_dst)

ProcBinDir = os.path.join(ProcessorDir,'bin')

# make sure ProcBinDir exists
if not (os.path.exists(ProcBinDir)):
    print "creating dir: ",ProcBinDir
    os.makedirs(ProcBinDir)

# remove any old processor symlink file in the ProcBinDir
filelist = glob.glob(os.path.join(ProcBinDir,'*'))
for f in filelist:
    print "deleting file: ",f
    os.remove(f)

# creating new symlinks to the needed processor and scripts
f_src = os.path.join(L2BPsourcepath,'main','L2B_processor')
f_dst = os.path.join(ProcBinDir,'L2B_processor')
print "creating symbolic link from: ",f_src," to: ",f_dst
os.symlink(f_src,f_dst)

f_src = os.path.join(AbsScriptsPath,'run_L2BP.sc')
f_dst = os.path.join(ProcBinDir,'run_L2BP.sc')
print "creating symbolic link from: ",f_src," to: ",f_dst
os.symlink(f_src,f_dst)

f_src = os.path.join(AbsScriptsPath,'L2B_ReportGenerator.py')
f_dst = os.path.join(ProcBinDir,'L2B_ReportGenerator.py')
print "creating symbolic link from: ",f_src," to: ",f_dst
os.symlink(f_src,f_dst)

OrdersDir = '/TlStandAloneWorkArea/orders/'

# remove any old order file in the OrdersDir
filelist = glob.glob(os.path.join(OrdersDir,'order*'))
for f in filelist:
    print "deleting file: ",f
    os.remove(f)

files = glob.glob(os.path.join(L2BPinstallTLE,'order*'))
for f_src in files:
    (p,f) = os.path.split(f_src)
    f_dst = os.path.join(OrdersDir,f)
    print "creating symbolic link from: ",f_src," to: ",f_dst
    os.symlink(f_src,f_dst)

EnvSettings = os.environ
EnvSettings["LD_LIBRARY_PATH"] = '/usr/acs/lib/'
#EnvSettings["DISPLAY"] = 'bhw288:0.0'
Cmd = '/usr/acs/bin/TlStandaloneMMI'
SubPr = subprocess.Popen(Cmd,shell=True,env=EnvSettings)

# wait until the child process is done                                  
SubPr.wait()

print "done"

#cd /usr/acs/lib/
#setenv LD_LIBRARY_PATH /usr/acs/lib/
#/usr/acs/bin/TlStandaloneMMI
