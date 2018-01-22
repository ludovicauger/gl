#!/usr/bin/env python3

'''
experimental script to detect dependency problems in our makefiles.
Method:
* walk over all source dirs
* if a makefile is present:
  * touch the source code files
  * execute make
  * then execute make in the software root to see what else needs a remake

In addition consider running these csh commands:
  (make --warn-undefined-variables) >& build_L2BP.log
  (make test --warn-undefined-variables) >& test_L2BP.log
or these bash commands:
  make --warn-undefined-variables > build_L2BP.log 2>&1
  make test --warn-undefined-variables > test_L2BP.log 2>&1
in the software root to find undefined make variables

written by: J. de Kloe, KNMI, 2016.
'''

import os, glob, subprocess

def run_cmd(cmd):
    print('executing: ', cmd)
    SubPr = subprocess.Popen(cmd, shell=True,
                             stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE)
    # get the output
    lines_stdout = SubPr.stdout.readlines()
    lines_stderr = SubPr.stderr.readlines()
    return lines_stdout

def analyse_make_output(lines_stdout):
    inside_dir = False
    makeoutput_for_this_dir = []
    triggered_dirs = []
    this_dir = ''
    for line in lines_stdout:
        if b'Entering directory' in line:
            makeoutput_for_this_dir.append(line.strip())
            inside_dir = True
            this_dir = line.strip().split()[-1]
        elif b'Leaving directory' in line:
            makeoutput_for_this_dir.append(line.strip())
            inside_dir = False
            # analyse
            problem_detected = True
            for ln in makeoutput_for_this_dir:
                if b'Nothing to be done for' in ln:
                    problem_detected = False
            if problem_detected:
                print('triggered dir detected', this_dir)
                #for ln in makeoutput_for_this_dir:
                #    print(b'**** ',ln)
                triggered_dirs.append(this_dir)
                #break
                #return False
            # done
            makeoutput_for_this_dir = []
        elif inside_dir:
            makeoutput_for_this_dir.append(line.strip())

    if triggered_dirs:
        return False, triggered_dirs

    return True, []

startdir = './'
makefiles = glob.glob('*/Makefile.aeolus')

# comment one at a time in the following list to investigate its behaviour
excepted_dirs = ['DataStructures',
                 'main',
                 'lib',
                 'DirectBinaryIO',
                 'KVT_module',
                 'LiteTestData', # still a problem
                 # ==>triggers double build for
                 # Classification, HLOS_retrieval, main, Application_Client_Example, lib
                 'MolScat', # still a problem
                 # ==>triggers double build for
                 # Classification, HLOS_retrieval, main, Application_Client_Example, lib
                 'RBC_FileHandling', # still a problem
                 # ==>triggers double build for:
                 # HLOS_retrieval, main, Application_Client_Example, lib
                 'simple_xml',
                 'support',
                 'xml_module',
                 # these seem to behave better now
                 'L1B_BRC_Grouping',
                 'L1B_file_handling',
                 'L2B_AuxPar_file_handling',
                 'ThinLayer',
                 # the following ones seem OK
                 'AMD_file_handling',
                 'Application_Client_Example',
                 'AuxCal_file_handling',
                 'AuxClim_file_handling',
                 'BUFR_file_handling',
                 'Classification',
                 'HLOS_retrieval',
                 'InputScreening',
                 'KNMI_ASCII_data_file_handling',
                 'L1B_geolocation_extraction',
                 'L2BC_file_handling',
                 'L2B_WindResultExtraction',
                 'L2C_construction',
                 'Match_AMD',
                 'Meas_Selection_Weighting',
                 'MieCoreProcessing',
                 'ODB2_file_handling',
                 'OpticalProperties',
                 'RayleighBrillouinProcessing',
                 'Tools',
                 'auxiliary',
                 'AUX_MRC_file_handling',
                 'ee_cfi_wrapper_module',
                 'external',
                 ]

for mf in sorted(makefiles):
    dirpath, fn = os.path.split(mf)
    if dirpath in excepted_dirs:
        continue
    
    f90_pattern = os.path.join(dirpath,'*.F90')
    f90_files = glob.glob(f90_pattern)
    if not f90_files: continue
    
    print('dirpath = ', dirpath)

    # update timestamps in the selected dir
    cmd = 'touch '+f90_pattern
    run_cmd(cmd)
    
    # recompile sources in the selected dir
    cmd = 'cd '+dirpath+';make -f Makefile.aeolus'
    run_cmd(cmd)

    # recompile all other dirs
    cmd = 'make -f Makefile.aeolus'
    run_cmd(cmd)

    # should do nothing
    cmd = 'make -f Makefile.aeolus'
    lines_stdout = run_cmd(cmd)
    success, triggered_dirs = analyse_make_output(lines_stdout)

    if not success:
        for td in triggered_dirs:
            print('triggered_dir: ', os.path.split(td)[1])
        break
