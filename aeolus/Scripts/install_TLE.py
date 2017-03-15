#!/usr/bin/env python

import sys, os, string, shutil, glob

#  #[ settings
TLE_package_name = 'RHEL4.X'
branchname = 'nl8_CY40R3_Nov03_test'
#branchname = 'release_2.20'
L2B_source_dir = '/nobackup/users/kloedej/temp_ectrans/'+\
                 branchname+'/aeolus/'
L2B_install_dir = '/nobackup/users/kloedej/temp_ectrans/'+\
                  branchname+'/install/'
L2B_rundir = 'Test_L2BP_V02.20'
TLE_testfiles_dir = os.path.join(L2B_install_dir,'TLE_testfiles')
hostname = 'bhw412.knmi.nl'
#  #]
#  #[ some helper functions
def rpm_unpack(rpm_file):
    cmd = 'rpm2cpio {} | cpio -idmv --no-absolute-filenames'.format(rpm_file)
    os.system(cmd)

def adapt_text_file(text_file):
    current_dir = os.getcwd()
    orig_file = text_file+'.orig'
    shutil.copy(text_file,orig_file)
    txt = open(text_file,'rt').read()
    modified_txt = txt.\
                   replace('/usr/acs/',
                           os.path.join(current_dir,'usr/acs/')).\
                   replace('/TlStandAloneWorkArea/',
                           os.path.join(current_dir,'TlStandAloneWorkArea/'))

    # ensure results are not auto-cleaned after doing a test run
    if 'TlStandalone.xml' in text_file:
        modified_txt = modified_txt.\
                       replace('<Empty_Working_Directory>true',
                               '<Empty_Working_Directory>false')

    fd = open(text_file,'w')
    fd.write(modified_txt)
    fd.close()
    print 'updated: ',text_file

def adapt_executable_file(exe_file):
    orig_exe_file = exe_file+'.orig'
    shutil.copy(exe_file,orig_exe_file)
    bytes = open(exe_file,'rb').read()

    # pos, lastpos = 0, 0
    # while pos>=0:
    #    pos = bytes.find('/usr/',lastpos+1)
    #    print 'pos = ',pos,
    #    txt = bytes[pos:pos+50]
    #    print ''.join(c for c in txt if c in string.printable)
    #    lastpos = pos
    #
    # sys.exit(1)

    modified_bytes = bytes.\
                     replace('/usr/acs/conf',
                             'usr/acs/conf\0').\
                     replace('/usr/acs/debug',
                             'usr/acs/debug\0').\
                     replace('/usr/acs/log',
                             'usr/acs/log\0').\
                     replace('/TlStandAloneWorkArea/orders',
                             'TlStandAloneWorkArea/orders\0')

    fd = open(exe_file,'wb')
    fd.write(modified_bytes)
    fd.close()
    os.system('chmod +x '+exe_file)
    print 'updated: ',exe_file
#  #]
#  #[ unzip package
cmds = ['rm -rf {}'.format(TLE_package_name),
        'unzip {}.zip'.format(TLE_package_name)]
for cmd in cmds:
    os.system(cmd)
#  #]
os.chdir(TLE_package_name)
#  #[ unpack rpm files
rpm_unpack('ACS_ADM_ThinLayerSimulator-1.1-3.el4.i386.rpm')
rpm_unpack('xerces-c-2.1.0-1.el4.i386.rpm')

# these 3 seem not needed on my machine:
#RHEL4.X/ACS_ADM_DummyProcessor-1.1-3.el4.i386.rpm
#RHEL4.X/boost-1.33.1-10.el4.i386.rpm
#RHEL4.X/qt-3.3.5-100.acs.el4.i386.rpm

#  #]
#  #[ adapt executables
executables = ['usr/acs/bin/TlStandaloneMMI',
               'usr/acs/bin/Scheduler',
               'usr/acs/bin/WSConfigMerger']
for exe_file in executables:
    adapt_executable_file(exe_file)
#  #]
#  #[ add symlink to libssh
source = '/usr/lib/libssl.so.10'
dest   = 'usr/lib/libssl.so.4'
os.symlink(source,dest)

#  #]
#  #[ adapt config files
files = ['usr/acs/conf/TlStandalone.xml',
         'usr/acs/conf/host.xml']
for f in files:
    adapt_text_file(f)

source = 'usr/acs/conf/host.xml'
dest   = 'usr/acs/conf/{}.xml'.format(hostname)
shutil.copy(source,dest)
#  #]
#  #[ copy L2B specific files into the TLE config dir
print "creating test configuration"
# dirs to make
proc_base_dir = 'usr/acs/processors'
proc_dir      = os.path.join(proc_base_dir,L2B_rundir)
proc_bin_dir  = os.path.join(proc_dir,'bin')
proc_conf_dir = os.path.join(proc_dir,'conf')
dirs = [proc_base_dir, proc_dir, proc_bin_dir, proc_conf_dir]
for d in dirs:
    os.mkdir(d)

# symlinks to make
source = os.path.join(TLE_testfiles_dir,'TaskTable.AE_L1B_L2B_WIND.xml')
dest   = os.path.join(proc_dir,'TaskTable.AE_L1B_L2B_WIND.xml')
shutil.copy(source, dest)
adapt_text_file(dest)

os.remove('usr/acs/conf/local/WSConfig.xml')
source = os.path.join(L2B_install_dir,
                      'TLE_testfiles/WorkstationConfigurationFile.xml')
dest   = 'usr/acs/conf/local/WSConfig.xml'
shutil.copy(source, dest)
adapt_text_file(dest)

for f in ['L2B_processor', 'run_L2BP.sc', 'run_L2B_ee2bufr.sc', 
          'L2B_ReportGenerator.py', 'L2B_ee2bufr']:
    source = os.path.join(L2B_install_dir,f)
    dest   = os.path.join(proc_bin_dir,   f)
    os.symlink(source, dest)


source = os.path.join(TLE_testfiles_dir,'order.5.xml')
dest = 'TlStandAloneWorkArea/orders/order.5.xml'
shutil.copy(source, dest)

# modify the order.5.xml file to correct path names
adapt_text_file(dest)

L2B_input_DS = 'TlStandAloneWorkArea/L2BP/InputDataSet/'
os.makedirs(L2B_input_DS)
source_pattern = os.path.join(TLE_testfiles_dir,'AE_TEST*')
files = glob.glob(source_pattern)
for source in files:
    basename = os.path.split(source)[1]
    dest = os.path.join('TlStandAloneWorkArea/L2BP/InputDataSet/',basename)
    # print 'source, dest = ', source, dest 
    os.symlink(source, dest)

BUFR_tables_pattern = os.path.join(L2B_install_dir,'BUFR_tables','*.TXT')
files = glob.glob(BUFR_tables_pattern)
for source in files:
    basename = os.path.split(source)[1]
    dest = os.path.join(proc_conf_dir,basename)
    # print 'source, dest = ', source, dest 
    os.symlink(source, dest)

#  #]
#  #[ print user advice on how to start the tool
txt = '''Now execute the following commands to start the TLE tool:

   cd {}
   setenv LD_LIBRARY_PATH `pwd`/usr/lib/
   usr/acs/bin/TlStandaloneMMI
'''.format(TLE_package_name)
print txt
#  #]
