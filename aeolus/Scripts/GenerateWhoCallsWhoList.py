#!/usr/bin/env python

#  #[ documentation
# a little script to automatically generate the WhoCallsWho list
# 
# written by: J. de Kloe, KNMI
# modifications:
#   09-Jan-2008 original version (not yet in working order)
#   21-Jan-2008 produces correct dependencies for directories now
#               but nice textual output is still to be implemented
#   12-Jan-2010 reorganised and added checking of Makefiles
#   13-Jan-2010 added circular dependency check in GetDirDependencies()
#
#  #]
#  #[ known limitations
# line continuation characters "&" between for example
# "use" and "<modulename>" or between "module" and "<modulename>"
# are not yet taken into account
#  #]
#  #[ imported modules
import os, sys, string, time
#  #]
#  #[ some constants used by the code
StartDir = "./"
WhoCallsWhoFile = "whocallswho_generated.txt"
FileType    = 1
DirType     = 2
NotFound    = 3
SymLinkType = 4
MaxRecursionDepth = 15 # out maximum currently is 10 !!
CodeExtensions = [".F90",".c"]
AllowedDoubles = ["compiler_features","latlon_handling","aeolus_mpi"]
IgnoredModules = ["f90_unix_env","mpi","mpl_mpif"]
ExcludedDirs   = ["xml_module",
                  "simple_xml",
#                  "ee_cfi_wrapper_module",
                  "Preproc_module",
#                  "src_ecmwf",
                  "ee_cfi_software_3.7.1",
                  "ee_cfi_software"]

# note: support/compiler_features_f95.F90 uses a use of the F90_UNIX_ENV
# to implement iargc and getarg. This is a specific Fortran90 extension
# by the f95 compiler and is not to be included in the dependency resolution
#  #]
#-------------
# subroutines/functions
#-------------
def GetObjectType(Object):
    #  #[
    ObjectType = NotFound
    if (os.path.exists(Object)):
        if (os.path.islink(Object)):
            ObjectType = SymLinkType
        elif (os.path.isdir(Object)):
            ObjectType = DirType
        elif (os.path.isfile(Object)):
            ObjectType = FileType

    return ObjectType
    #  #]                    
def ConstructDirList(Dir):
    #  #[
    FileList = os.listdir(Dir)
    DirList=[]
    for File in FileList:
        if (not File in ExcludedDirs):
            # FullName = os.path.abspath(os.path.join(Dir,File))
            FullName = os.path.join(Dir,File)
            if (GetObjectType(FullName) == DirType):
                DirList.append(FullName)
            if (GetObjectType(FullName) == SymLinkType):
                # follow the symlink
                RealName = os.path.realpath(FullName)
                if (GetObjectType(RealName) == DirType):
                    # print "Dir symlink: "+FullName+" points to: "+RealName
                    # remove the common part and replace by a relative
                    # directory if possible
                    name1 = os.path.abspath(FullName)
                    name2 = os.path.abspath(RealName)
                    prefix = os.path.commonprefix([name1,name2])
                    # print "name1 = "+name1
                    # print "name2 = "+name2
                    (dir1,file1) = os.path.split(name1)
                    (dir2,file2) = os.path.split(name2)
                    # print "prefix = "+prefix
                    if ( (dir1 == prefix) and (dir2 == prefix)):
                        name2 = "./"+file2
                        DirList.append(name2)
                    else:
                        DirList.append(RealName)
    return DirList
    #  #]
def GetSourceFiles(Dir):
    #  #[
    SourceFiles = []
    FileList = os.listdir(Dir)
    for File in FileList:
        FullName = os.path.abspath(os.path.join(Dir,File))
        if (GetObjectType(FullName) == FileType):
            Ext = os.path.splitext(File)
            if (Ext[1] in CodeExtensions):
                #print "Ext: "+Ext[1]+" file: "+File
                SourceFiles.append(File)
    return SourceFiles
    #  #]
def RemoveDoubleModules(Modules):
    #  #[
    UniqueModules = []
    for module in Modules:
        if (not module in UniqueModules):
            UniqueModules.append(module)
    return UniqueModules
    #  #]
def FileGetProvidedModules(Dir,File):
    #  #[
    ProvidedModules = []
    FullName = os.path.join(Dir,File)
    # parse the file
    for Line in file(FullName):
        # if the first 7 non-space characters of the line are "module "
        # or "MODULE " then we found a new module definition
        if (string.lower(string.lstrip(Line)[0:7]) == "module "):
            # do this is 2 steps because if multiple spaces are present
            # the split function will generate words from single spaces
            # (this is the reason I use maxsplit=1 here)
            parts1 = string.split(string.lstrip(Line),sep=' ',maxsplit=1)
            parts2 = string.split(string.lstrip(parts1[1]),sep=' ',maxsplit=1)
            ModuleName = string.lower(string.strip(parts2[0]))

            # note that the sequence "module procedure" may occur inside
            # an interface block. We have to skip these since these
            # are not module definitions
            if (ModuleName != "procedure"):
                #print "module name seems to be: ",ModuleName
                if (not ModuleName in ProvidedModules):
                    ProvidedModules.append(ModuleName)
                else:
                    print "WARNING: parsing problem for line:"
                    print "Line: ["+string.strip(Line)+"]"
                    print "MODULE "+ModuleName+\
                          " seems defined more then once ..."

    return ProvidedModules
    #  #]
def FileGetUsedModules(Dir,File):
    #  #[
    UsedModules = []
    FullName = os.path.join(Dir,File)
    IsMainProgram = False
    # parse the file
    for Line in file(FullName):
        # if the first 8 non-space characters of the line are "program "
        # or "PROGRAM " then we found a main program block
        if (string.lower(string.lstrip(Line)[0:8]) == "program "):
            IsMainProgram = True
            
        # if the first 3 non-space characters of the line are "use "
        # or "USE " then we found a USE statement
        if (string.lower(string.lstrip(Line)[0:4]) == "use "):
            # get the first word after the use statement
            # (this is the module name)
            # use either ',' or ' ' as delimiter
            split1 = string.split(string.lstrip(Line),sep=' ')
            used_name = ""
            for part in split1:
                if (used_name == ""):
                    if (string.lower(part) != 'use'):
                        used_name = string.lower(part)
            if (used_name == ""):
                print "WARNING: parsing problem for line:"
                print "Line: ["+string.strip(Line)+"]"
                print "No name found after USE statement ..."

            # note that the name still may have a comma attached to it,
            # so remove it
            split2 = string.split(used_name,",")
            used_name = split2[0]
            # also note that if no "only" keyword was used, a leading
            # newline may be present, so remove that as well
            used_name = used_name.replace("\n","")
            #print "used_name: ["+used_name+"]"

            if (not used_name in IgnoredModules):
                UsedModules.append(used_name)

    return (UsedModules,IsMainProgram)
    #  #]
def DirGetUsedModules(Dir):
    #  #[
    DirUsedModules = []
    DirUsedModulesMainPrograms = []
    SourceFiles = GetSourceFiles(Dir)
    #print "SourceFiles to inspect:"
    for SFile in SourceFiles:
        #print "==>"+SFile
        (UsedModules,IsMainProgram) = FileGetUsedModules(Dir,SFile)
        # not needed, since doubles are removed again below
        #UsedModules     = RemoveDoubleModules(UsedModules)

        #if (IsMainProgram):
        #    print "file: ",SFile," is a main program"
        #else:
        #    print "file: ",SFile," is not a main program"

        for module in UsedModules:
            if (IsMainProgram):
                DirUsedModulesMainPrograms.append(module)
            else:
                DirUsedModules.append(module)

    # note that doubles may occur, so remove them before
    # reporting the result
    DirUsedModules = RemoveDoubleModules(DirUsedModules)
    DirUsedModulesMainPrograms = \
               RemoveDoubleModules(DirUsedModulesMainPrograms)

    DirUsedModulesMainProgramsOnly = []
    for d in DirUsedModulesMainPrograms:
        if (not d in DirUsedModules):
            DirUsedModulesMainProgramsOnly.append(d)
            
    return (DirUsedModules,DirUsedModulesMainProgramsOnly)
    #  #]
def DirGetProvidedModules(Dir):
    #  #[
    DirProvidedModules = []
    SourceFiles = GetSourceFiles(Dir)
    #print "SourceFiles to inspect:"
    for SFile in SourceFiles:
        #print "==>"+SFile
        ProvidedModules = FileGetProvidedModules(Dir,SFile)
        for ModuleName in ProvidedModules:
            if (not ModuleName in DirProvidedModules):
                DirProvidedModules.append(ModuleName)
            else:
                if (not ModuleName in AllowedDoubles):
                    print "WARNING:"
                    print "MODULE "+ModuleName
                    print "seems to be defined more then once"
                    print "in directory: "+Dir+" !!!"
                #else:
                #    print "found an allowed double: "+ModuleName

    # note that doubles should not occur in this list!
    return DirProvidedModules
    #  #]
def GetExtModulesNeeded(DirUsedModules,DirProvidedModules):
    #  #[
    # check all needed modules in this directory, and
    # If they are not provided by any of the files inside this
    # directory, add them to the list of ExternalModulesNeeded
    ExternalModulesNeeded = []
    for module in DirUsedModules:
        if (not module in DirProvidedModules):
            ExternalModulesNeeded.append(module)
    
    return ExternalModulesNeeded
    #  #]
def GetDirDependencies(DirInfo,ExternalModulesNeeded,RecursionDepth):
    #  #[
    #if (RecursionDepth > 9):
    #    print "RecursionDepth = ",RecursionDepth
    if (RecursionDepth>MaxRecursionDepth):
        print "ERROR in GetDirDependencies: recursion depth = ",RecursionDepth
        print "This exceeds the maximum allowed recursion depth of: ",\
              MaxRecursionDepth
        print "and is most likely caused by some circular dependency of"
        print "the module definitions !!!!"
        print "Any decent fortran compiler should detect this as well"
        print "so please try to compile using another compiler to solve this."
        sys.exit(1)
    
    DirDependencies = []
    for UsedModule in ExternalModulesNeeded:
        #  #[ find the directory in which it is defined
        DefDir = ""
        for ExtDirStruct in DirInfo:
            ExtDirName            = ExtDirStruct[0]
            ExtDirProvidedModules = ExtDirStruct[2]
            if (UsedModule in ExtDirProvidedModules):
                if (DefDir == ""):
                    DefDir = ExtDirName
                else:
                    print "ERROR: UsedModule seems to be defined in 2 "+\
                          "different modules !"
                    print "ModuleName: "+UsedModule
                    print "1: "+DefDir
                    print "2: "+ExtDirName
                
        # print the result
        # print "            [%s] :defined in: [%s]" % (UsedModule,DefDir)
        if (not DefDir in DirDependencies):
            DirDependencies.append(DefDir)
        if (DefDir == ""):
            print "WARNING: No dir found that defined UsedModule: ",UsedModule
        #  #]

    RecursiveDirDependencies = []
    for d in DirDependencies:
        #  #[ recursively get dependency dirs
        # this could be implemented a bit more efficient by
        # making DirInfo a dictionary with DirName as key
        # but since runtime is no issue at all, this is for another time.
        for DirStruct in DirInfo:
            DirName = DirStruct[0]
            if (d == DirName):
                RecExtModulesNeeded = DirStruct[3]
                (DirDeps,RecursiveDirDeps) = \
                       GetDirDependencies(DirInfo,RecExtModulesNeeded,
                                          RecursionDepth=RecursionDepth+1)
                for dd in DirDeps:
                    if ( (dd not in DirDependencies) and
                         (dd not in RecursiveDirDependencies) ):
                        RecursiveDirDependencies.append(dd)
                for dd in RecursiveDirDeps:
                    if ( (dd not in DirDependencies) and
                         (dd not in RecursiveDirDependencies) ):
                        RecursiveDirDependencies.append(dd)
        #  #]

    #print "RecursiveDirDependencies = ",RecursiveDirDependencies
    return DirDependencies,RecursiveDirDependencies
    #  #]
def CheckMakefile(DirName,DirDependencies,RecursiveDirDependencies,
                  DirDependenciesMainProgramsOnly,
                  RecursiveDirDependenciesMainProgramsOnly):
    #  #[
    # parse the Makefile.aeolus for this directory and check:
    # 1) that all needed dependencies are defined
    # 2) that there are no unused dependencies
    
    AllDependencies = []
    AllDependencies.extend(DirDependencies)
    AllDependencies.extend(RecursiveDirDependencies)
    AllDependencies.extend(DirDependenciesMainProgramsOnly)
    AllDependencies.extend(RecursiveDirDependenciesMainProgramsOnly)
    
    makefile = os.path.join(DirName,"Makefile.aeolus")
    included_dirs = []
    IncludeExceptions = ["Makeoptions","Systemsettings",
                         "BUFR_tables","library_definition"]
    
    lines = open(makefile).readlines()
    for l in lines:
        if (l[:7]=="include"):
            parts = l.split('/')
            dir = parts[1].replace('\n','')
            if (dir not in IncludeExceptions):
                included_dirs.append('./'+dir)
    #print "included dirs: ",included_dirs

    for needed_dir in AllDependencies:
        # special case
        if ( (needed_dir == "./ee_cfi_wrapper_module") or
             (needed_dir == "./simple_xml") ):
            if (not "./xml_module" in included_dirs):
                print "WARNING: missing dependency for: ./xml_module"
        else:
            if (not needed_dir in included_dirs):
                print "WARNING: missing dependency for: ",needed_dir

    for incl_dir in included_dirs:
        # special case
        if (incl_dir == "./xml_module"):
            if ( (not "./ee_cfi_wrapper_module" in AllDependencies) and
                 (not "./simple_xml" in AllDependencies) ):
                print "WARNING: unneeded dependency for: ",incl_dir
        else:
            if (not incl_dir in AllDependencies):
                print "WARNING: unneeded dependency for: ",incl_dir

    #if (DirName == "./InputScreening"):
    #    print "DirDependencies = ",DirDependencies
    #    print "RecursiveDirDependencies = ",RecursiveDirDependencies
    #    print "AllDependencies = ",AllDependencies
    #    sys.exit(1)
    
    #  #]
    
#-------------
# main program
#-------------
#  #[ construct the list of directories to be inspected
DirInfo = []
#DirList=["./support","./simple_xml"]
DirList = ConstructDirList(StartDir)
DirList.sort()
#  #]
#  #[ inspecting directories
print "Inspecting directories ..."
for Dir in DirList:
    (DirUsedModules,DirUsedModulesMainProgramsOnly) = DirGetUsedModules(Dir)
    #print "==>"+Dir
    #print "DirUsedModules = ",DirUsedModules
    #print "DirUsedModulesMainProgramsOnly = ",\
    #      DirUsedModulesMainProgramsOnly
        
    DirProvidedModules = DirGetProvidedModules(Dir)

    #print "DirProvidedModules = ",DirProvidedModules
    
    ExternalModulesNeeded = GetExtModulesNeeded(DirUsedModules,
                                                DirProvidedModules)
    ExternalModulesNeededMainProgramsOnly = \
               GetExtModulesNeeded(DirUsedModulesMainProgramsOnly,
                                   DirProvidedModules)
    
    #print "ExternalModulesNeeded = ",ExternalModulesNeeded
    #print "ExternalModulesNeededMainProgramsOnly = ",\
    #      ExternalModulesNeededMainProgramsOnly
    #sys.exit(1)
    
    # store the results for use in the next loop
    if (len(DirUsedModules)        != 0 or
        len(DirProvidedModules)    != 0 or
        len(ExternalModulesNeeded) != 0 or
        len(ExternalModulesNeededMainProgramsOnly) != 0):
        DirInfo.append((Dir,
                        DirUsedModules,
                        DirProvidedModules,
                        ExternalModulesNeeded,
                        ExternalModulesNeededMainProgramsOnly))
    else:
        FileList = GetSourceFiles(Dir)
        if (len(FileList) == 0):
            print "skipping dir: "+Dir+\
                  " [it seems not to contain any F90 code]"
        else:
            print "programming error during skipping of dirs ..."
            os._exit(1)
#  #]
#  #[ checking makefiles
print "Checking makefiles ..."
for (DirName,DirUsedModules,
     DirProvidedModules,ExternalModulesNeeded,
     ExternalModulesNeededMainProgramsOnly) in DirInfo:
    print "Dir: "+DirName
    #print "==>provides: "
    #print "".join("            [%s]\n" % (m) for m in DirProvidedModules)
    #print "==>external uses: "
    (DirDependencies,RecursiveDirDependencies) = \
                         GetDirDependencies(DirInfo,ExternalModulesNeeded,
                                            RecursionDepth=1)
    (DirDependenciesMainProgramsOnly,
     RecursiveDirDependenciesMainProgramsOnly) = \
             GetDirDependencies(DirInfo,ExternalModulesNeededMainProgramsOnly,
                                RecursionDepth=1)

    #print "DirDependencies: ",DirDependencies
    CheckMakefile(DirName,
                  DirDependencies,
                  RecursiveDirDependencies,
                  DirDependenciesMainProgramsOnly,
                  RecursiveDirDependenciesMainProgramsOnly)
#  #]
#  #[ write the output file
TimeTuple = time.localtime()
# convert to a string 
DateTimeFormat = "%d-%m-%Y %H:%M:%S"
DateTime = time.strftime(DateTimeFormat,time.localtime())

print "Writing dependency list to output file ..."
fd = open(WhoCallsWhoFile,'wt')
fd.write("---------------------------------------------------\n")
fd.write("This file describes for the code in each directory,\n"+
         "on which other directory the code depends\n")
fd.write("This file was auto-generated by the tool: \n")
fd.write("==>./Scripts/GenerateWhoCallsWhoList.py\n")
fd.write("Date/Time: "+DateTime+"\n")
fd.write("---------------------------------------------------\n")
fd.write("Legend:\n")
fd.write("\n")
fd.write("+-->dir: this is a direct dependency for the modules "+\
         "in this directory.\n")
fd.write("+-R>dir: this is an indirect dependency for the modules "+\
         "in this directory.\n")
fd.write("+M->dir: this is a direct dependency for one of the Main programs\n")
fd.write("         in this directory.\n")
fd.write("         [and thus not used for the indirect dependency resolution]\n")
fd.write("+MR>dir: this is an indirect dependency for one of the Main programs\n")
fd.write("         in this directory.\n")
fd.write("\n")
fd.write("---------------------------------------------------\n")
fd.write("\n")
for (DirName,DirUsedModules,
     DirProvidedModules,ExternalModulesNeeded,
     ExternalModulesNeededMainProgramsOnly) in DirInfo:

    (DirDependencies,
     RecursiveDirDependencies) = \
                GetDirDependencies(DirInfo,ExternalModulesNeeded,
                                   RecursionDepth=1)
    (DirDependenciesMainProgramsOnly,
     RecursiveDirDependenciesMainProgramsOnly) = \
             GetDirDependencies(DirInfo,ExternalModulesNeededMainProgramsOnly,
                                RecursionDepth=1)
        
    if (len(DirDependencies)==0 and len(DirDependenciesMainProgramsOnly)==0):
        fd.write("\n"+DirName+" [has no dir dependencies]\n")
    else:
        fd.write("\n"+DirName+"\n")
        for d in DirDependencies:
            fd.write("  |"+"\n")
            fd.write("  +-->"+d+"\n")
        for d in RecursiveDirDependencies:
            fd.write("  |"+"\n")
            fd.write("  +-R>"+d+"\n")
        for d in DirDependenciesMainProgramsOnly:
            if ( (d not in DirDependencies) and
                 (d not in RecursiveDirDependencies) ):
                fd.write("  |"+"\n")
                fd.write("  +M->"+d+"\n")
        for d in RecursiveDirDependenciesMainProgramsOnly:
            if ( (d not in DirDependencies) and
                 (d not in RecursiveDirDependencies) ):
                fd.write("  |"+"\n")
                fd.write("  +MR>"+d+"\n")
            

fd.close()
#  #]
print "done"
