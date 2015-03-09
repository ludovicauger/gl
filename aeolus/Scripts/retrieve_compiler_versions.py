#!/usr/bin/env python

#  #[ documentation
#
# This script requests some version numbers for the Fortran90 and c
# compiler, and for the python interpreter on the current system.
# Note that this script will be run twice. First it will be called
# by Set_Systemsettings.sc on the machine used for compilation of the
# L2BP software. Then is will be run by the run_feedback_agent.py
# script (only in case any trouble is detected in the Test suite),
# on the machine that runs the tests.
# Often this will be twice the same machine, but for instance the
# NEC-SX machine at Meteo France has no compilers installed, and
# cross-compilation is done at a linux machine, so fir this example
# only the first call to this script will yield some results.
# 
# Modifications:
# 13-Aug-2009 J. de Kloe  initial version (code copied from 
#                         ../Test/run_feedback_agent.py)
# 04-Sep-2009 D. Tan      fix syntax error encountered at ECMWF
#
#  #]
#  #[ imported modules
import os
#  #]

def CheckPresence(command,text,TmpfileDir):
    #  #[
    #print "checking for presence of command: "+command

    result = []

    # get the real command, in case it was an alias
    tmp_file = os.path.join(TmpfileDir,"aliascheck.tmpfile")
    if (os.path.exists(tmp_file)): os.remove(tmp_file)
    os.system("which "+command+" >& "+tmp_file)

    line = "[undefined]"
    if (os.path.exists(tmp_file)):
        fd = open(tmp_file,'r')
        line = fd.readline()
        fd.close()
        os.remove(tmp_file)
        
    #print "line=["+line+"]"
    pos = line.find("aliased to")
    if (pos > -1):
        unaliassed_command = line[pos+12:].replace('\n','')
    else:
        unaliassed_command = line.replace('\n','')

    result.append("unaliassed "+command+" command: ["+\
                  unaliassed_command+"]")
    
    if (os.path.exists(unaliassed_command)):
        if (os.path.islink(unaliassed_command)):
            result.append("The symbolic link to the "+text+": ["+\
                          unaliassed_command+"]")
            result.append("points to: ["+\
                          os.path.realpath(unaliassed_command)+"]")
        else:
            result.append("The full path to the "+text+" is: ["+\
                          unaliassed_command+"]")
    else:
        result.append("The specified "+text+" is not present on "+\
                      "this machine: ["+command+"]")
    return result
    #  #]
def RetrieveCompilerVersions(TmpfileDir):
    #  #[ retrieve the F90/c compiler name/version and python version number
    result = []
    F90_COMPILER   = "[undefined]"
    F90_VERSION    = "[undefined]"
    C_COMPILER     = "[undefined]"
    C_VERSION      = "[undefined]"
    PYTHON_VERSION = "[undefined]"
    OSNAME         = "[undefined]"

    # make sure the TmpfileDir exists
    if (not os.path.exists(TmpfileDir)):
        os.makedirs(TmpfileDir)

    #  #[ retrieve the f90 and c compilers from the makeoptions file
    MakeoptionsFilename = "../Makeoptions"
    if (os.path.exists(MakeoptionsFilename)):
        fd = open(MakeoptionsFilename,'r')
        lines = fd.readlines()
        for line in lines:
            if (line[:4] == "F90 "):
                parts = line.split()
                F90_COMPILER = parts[2]
            if (line[:3] == "CC "):
                parts = line.split()
                C_COMPILER = parts[2]                
        fd.close()
    #  #]
    #  #[ request the OS NAME
    
    # use this little piece
    # of code, taken from  ../Test/Set_TestMakeoptions
    #
    # # The tr command converts to uppercase (translate)
    # set OSNAME = `uname | tr '[a-z]' '[A-Z]' | tr -d " "`
    # echo "operating system seems to be: $OSNAME"
    #     # possible results are:
    #     # IRIX (for ecgate1, bgowm3)
    #     # IRIX64 (for the old ecgate1 SGI system)
    #     # AIX (for ecagte)
    #     # SUNOS (for bsf15k)
    #     # HP-UX (for Hans at Eumetsat)
    #     # LINUX (for any personal workstation, for example BHW034)
    #     # OSF1 (DEC Alpha)

    tmp_file = os.path.join(TmpfileDir,"osname.tmpfile")
    Cmd = "uname | tr '[a-z]' '[A-Z]' | tr -d ' ' > "+tmp_file
    os.system(Cmd)

    line="[undefined]"
    OSNAME="[undefined]"
    if (os.path.exists(tmp_file)):
        fd = open(tmp_file,'r')
        line = fd.readline()
        fd.close()
        # if (os.path.exists(tmp_file)): os.remove(tmp_file)
        # print "line=",line
        OSNAME = line.replace('\n','')
    #  #]
    #  #[ define the switch to retrieve the f90 version
    
    # For some more details on the different version commands for fortran
    # compiler on different platforms, see this page:
    # http://www.fortran-2000.com/ArnaudRecipes/Version.html
    
    if   (F90_COMPILER == "g95"):
        version_command = "g95 --version"
    elif (F90_COMPILER == "gfortran"):
        version_command = "gfortran --version"
    elif (F90_COMPILER == "ifort"):
        version_command = "ifort --version"
    elif (F90_COMPILER == "pgf90"):
        version_command = "pgf90 -V"
    elif (F90_COMPILER == "sxf90"):
        version_command = "sxf90 -V"
    elif (F90_COMPILER == "ftn"):
        version_command = "ftn -V"
    else:
        # try to guess a sensible setting, based on OSNAME
        if   (OSNAME == "LINUX"):
            # the linux compilers that we can test are defined above
            # (g95/gfortran/ifort/pgf90) so this is just a fallback for
            # any compiler unknown to us.
            version_command = "f90 --version"
        elif (OSNAME == "OSF1"):
            # no test machine currently available for this one
            version_command = "f90 -V"
        elif (OSNAME == "HP-UX"):
            version_command = "f90 +version"
        elif ((OSNAME == "IRIX") or (OSNAME == "IRIX64")):
            # tested on the bgowm sgi-irix machine at KNMI
            version_command = "f90 -version"
        elif (OSNAME == "SUNOS"):
            # tested on the bsspapl SUN machine at KNMI
            version_command = "f90 -V"
        elif (OSNAME == "AIX"):
            # tested on ecgate and hpcf
            version_command = "f90 -qversion"
        # elif (OSNAME == "SUPER-UX"):
        # no compilers installed on this machine !
        #    version_command = "f90 -V"
        else:
            # general fallback for an unknown fortran compiler
            # on an to us unknown machine
            version_command = "f90 -V"

    # SUNOS f90 uses -V
    # IBM xlf90 uses -qversion
    # [note: f90 is a copy of xlf90 on this machine, not a symlink]
    # SGI-IRIX f90 uses -version (no double dash!)
    # SUPER-UX cross-compiler uses "sxf90 -V"
    #  #]
    #  #[ retrieve the f90 version
    tmp_file = os.path.join(TmpfileDir,"F90_version.tmpfile")
    if (os.path.exists(tmp_file)): os.remove(tmp_file)
    os.system(version_command+" >& "+tmp_file)

    line="[undefined]"
    F90_VERSION="[undefined]"
    if (os.path.exists(tmp_file)):
        fd = open(tmp_file,'r')
        line = fd.readline()
        fd.close()
        # if (os.path.exists(tmp_file)): os.remove(tmp_file)
        # print "line=",line
        F90_VERSION = line.replace('\n','')
    #  #]
    #  #[ define the switch to retrieve the c version
    if   (C_COMPILER == "gcc"):
        version_command = "gcc --version"
    elif (C_COMPILER == "icc"):
        version_command = "icc --version"
    elif (C_COMPILER == "sxc++"):
        version_command = "sxc++ -V"
    elif (C_COMPILER == "cc"):
        version_command = "cc -V"
    else:
        # try to guess a sensible setting, based on OSNAME
        if   (OSNAME == "LINUX"):
            # the linux compilers that we can test are defined above
            # (gcc/icc) so this is just a fallback for
            # any compiler unknown to us.
            version_command = "cc --version"
        elif (OSNAME == "OSF1"):
            # no test machine currently available for this one
            version_command = "cc -V"
        elif (OSNAME == "HP-UX"):
            version_command = "cc -V"
        elif ((OSNAME == "IRIX") or (OSNAME == "IRIX64")):
            # tested on the bgowm sgi-irix machine at KNMI
            version_command = "cc -version"
        elif (OSNAME == "SUNOS"):
            # tested on the bsspapl SUN machine at KNMI
            version_command = "cc -V"
        elif (OSNAME == "AIX"):
            # tested on ecgate and hpcf
            version_command = "cc -qversion"
        #elif (OSNAME == "SUPER-UX"):
        # no compilers installed on this machine !
        #    version_command = "cc -V"
        else:
            # general fallback for an unknown fortran compiler
            # on an to us unknown machine
            version_command = "c -V"

    # SUNOS cc uses -V
    # IBM xlc uses -qversion
    # [note: cc is a copy of xlc on this machine, not a symlink]
    # SGI-IRIX cc uses -version (no double dash!)
    # SUPER-UX cross-compiler uses "sxc++ -V"

    #  #]
    #  #[ retrieve the c version
    tmp_file = os.path.join(TmpfileDir,"c_version.tmpfile")
    if (os.path.exists(tmp_file)): os.remove(tmp_file)
    os.system(version_command+" >& "+tmp_file)
    
    line="[undefined]"
    C_VERSION="[undefined]"
    if (os.path.exists(tmp_file)):
        fd = open(tmp_file,'r')
        line = fd.readline()
        fd.close()
        # if (os.path.exists(tmp_file)): os.remove(tmp_file)
        # print "line=",line
        C_VERSION = line.replace('\n','')
    #  #]
    #  #[ retrieve the python version
    version_command = "python -V"
    tmp_file = os.path.join(TmpfileDir,"python_version.tmpfile")
    if (os.path.exists(tmp_file)): os.remove(tmp_file)
    os.system(version_command+" >& "+tmp_file)
    
    line="[undefined]"
    PYTHON_VERSION="[undefined]"
    if (os.path.exists(tmp_file)):
        fd = open(tmp_file,'r')
        line = fd.readline()
        fd.close()
        # if (os.path.exists(tmp_file)): os.remove(tmp_file)
        # print "line=",line
        PYTHON_VERSION = line.replace('\n','')
    #  #]
    #  #[ check for presence of both compilers
    result1 = CheckPresence(F90_COMPILER,"f90 compiler",TmpfileDir)
    for r in result1: result.append(r)

    result2 = CheckPresence(C_COMPILER,"c compiler",TmpfileDir)
    for r in result2: result.append(r)
    #  #]
    
    result.append("OSNAME         = "+OSNAME)
    result.append("F90_COMPILER   = "+F90_COMPILER)
    result.append("F90_VERSION    = "+F90_VERSION)
    result.append("C_COMPILER     = "+C_COMPILER)
    result.append("C_VERSION      = "+C_VERSION)
    result.append("PYTHON_VERSION = "+PYTHON_VERSION)

    return result
    #  #]

# in case this python script is run as a standalone program,
# typically happens when testing manually from the commandline
# or when being called from Set_Systemsettings.sc, execute the following code:
# (this is skipped when the file is imported into an other python script)
if __name__ == "__main__":
    TmpfileDir="./TmpFiles"
    result = RetrieveCompilerVersions(TmpfileDir)
    print("\n".join([r for r in result]))
    ResultFile = os.path.join(TmpfileDir,"RetrievedVersions.txt")
    if (os.path.exists(ResultFile)): os.remove(ResultFile)
    fd = open(ResultFile,"w")
    for r in result:
        fd.write(r+"\n")
    fd.close()
