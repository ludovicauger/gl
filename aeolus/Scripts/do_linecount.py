#!/usr/bin/env python

##############################################################################
# written by: J. de Kloe
#
# Modifications:
#   23-Apr-2007 J. de Kloe  adapted to the current branch
#   13-Jan-2012 J. de Kloe  updated to the current situation
#   04-May-2012 J. de Kloe  move 2 use_ scripts to the Scripts dir
#   16-Nov-2012 J. de Kloe  converted from csh to python
#   01-Jul-2016 J. de Kloe  exclude the bufrdc_000400 dir
#   09-Aug-2016 J. de Kloe  exclude the bufrdc_000409 dir
#
##############################################################################

# this script walks recursively along all files in the directory structure
# and count the lines for certain types of files.
# In addition it reports uncounted files.
# This should automatically work for any version of the software.
# It's best to run this script before doing the make/compile step
# otherwise all files in the BUFR library are counted as well

import os

startdir = './'

# exceptions
scripts_not_ending_on_sc = [
    'configure', 'dummy_lib_def', 'ee_cfi_lib_def',
    'check_exists', 'check_datafile_exists', 'check_executable_exists',
    'compare_result', 'compare_result_hexdump', 'compare_result_reals',
    'simplify_logging_lines', 'simplify_ReportFileName',
    'do_aeolus_setup', 'do_aeolus_setup_for_gmkpack',
    'generate_makefiles_for_local_use', 'RemoveObsoleteDirs',
    'unpack_tarball','use_f95', 'use_g95', 'use_gfortran', 'use_ifort',
    'use_mpif90', 'use_pgf90', 'use_pgf90_morgana', 'use_xlf90',
    'Set_config.linux_compiler', 'create_testinput']

dirs_to_skip = ['BUFR_install/bufrdc_000409', ]

def get_line_count(file):
    #print 'counting lines in file: ',file
    try:
        lines = open(file,'rt').readlines()
        return len(lines)
    except:
        # be forgiving on failures, and just return 0 if they happen
        return 0

linecount_fortran = 0
linecount_c       = 0
linecount_py      = 0
linecount_xml     = 0
linecount_make    = 0
linecount_obj     = 0
linecount_sc      = 0
linecount_txt     = 0
linecount_dat     = 0

filecount_fortran = 0
filecount_c       = 0
filecount_py      = 0
filecount_xml     = 0
filecount_make    = 0
filecount_obj     = 0
filecount_sc      = 0
filecount_txt     = 0
filecount_dat     = 0

for (dirpath, dirnames, filenames) in os.walk(startdir):
    skip_this_dir = False
    for d in dirs_to_skip:
        if d in dirpath:
            print 'd: ',d
            skip_this_dir = True
            break
    if skip_this_dir:
        continue

    for f in filenames:
        base, ext = os.path.splitext(f)
        fullname = os.path.join(dirpath, f)
        # don't count symlinks
        if os.path.islink(fullname):
            # print 'skipping symlink: ',f
            continue
        if ext.lower() in ['.o',]:
            # print 'skipping file: ',f
            continue
        if ext.lower() in ['.f90','.f77','.f','.h','.f90_in']:
            linecount_fortran += get_line_count(fullname)
            filecount_fortran += 1
            continue
        if ext.lower() in ['.c','.c++']:
            linecount_c += get_line_count(fullname)
            filecount_c += 1
            continue
        if ext.lower() in ['.py','.pyw']:
            # remark that there are several testoutput files ending with ".py",
            # so remove them from the last, to keep the output correct
            if 'testoutput' in f:
                print 'skipping generated output file: ',f
                continue
            else:
                linecount_py += get_line_count(fullname)
                filecount_py += 1
                continue
        if ext.lower() in ['.xml','.xsd']:
            linecount_xml += get_line_count(fullname)
            filecount_xml += 1
            continue
        if ext.lower() in ['.sc', '.sh']:
            linecount_sc += get_line_count(fullname)
            filecount_sc += 1
            continue
        if f in scripts_not_ending_on_sc:
            linecount_sc += get_line_count(fullname)
            filecount_sc += 1
            continue
        if f == 'Objects.txt':
            linecount_obj += get_line_count(fullname)
            filecount_obj += 1
            continue
        if ext.lower() in ['.txt', '.log','.input','.orig','.sun']:
            linecount_txt += get_line_count(fullname)
            filecount_txt += 1
            continue
        if base.startswith('testinput'):
            linecount_txt += get_line_count(fullname)
            filecount_txt += 1
            continue
        if f.startswith('README'):
            linecount_txt += get_line_count(fullname)
            filecount_txt += 1
            continue
        if f == 'arpifs_excluded_files':
            linecount_txt += get_line_count(fullname)
            filecount_txt += 1
            continue
        if ext.lower() in ['.dat', '.eef', '.hdr', '.body', '.rpt', '.asc']:
            linecount_dat += get_line_count(fullname)
            filecount_dat += 1
            continue
        if base.startswith('Make'):
            linecount_make += get_line_count(fullname)
            filecount_make += 1
            continue
        if '.expected' in f:
            # skip expected files
            continue
        
        print 'not counted: ',f

outp_format = '{:7} : {:6} lines in {:3} files'
print outp_format.format('fortran',linecount_fortran,filecount_fortran)
print outp_format.format('c',      linecount_c,      filecount_c)
print outp_format.format('py',     linecount_py,     filecount_py)
print outp_format.format('xml',    linecount_xml,    filecount_xml)
print outp_format.format('make',   linecount_make,   filecount_make)
print outp_format.format('obj',    linecount_obj,    filecount_obj)
print outp_format.format('scripts',linecount_sc,     filecount_sc)
print outp_format.format('txt',    linecount_txt,    filecount_txt)
print outp_format.format('dat',    linecount_dat,    filecount_dat)
