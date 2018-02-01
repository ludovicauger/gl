#!/usr/bin/env python
#  #[ documentation
#
# a little script to check if a consistent version numbering has been
# applied. It should detect problems if for example a version number
# in the TaskTable.AE_L1B_L2B_WIND.xml file has not been updated
# after an increase in version number due to a new software release...
#
# written by: J. de Kloe, KNMI
#
# modifications:
#   09-May-2007 J. de Kloe  original version
#   08-Jun-2007 J. de Kloe  added checks for all JobOrder files in the L2BP
#   20-Feb-2008 J. de Kloe  adapted to changed L2B_ReportGenerator.py script
#   25-Feb-2008 J. de Kloe  added checks for the IODD version mentioned in our
#                           AuxPar files (MPH%Ref_Doc field) and for software
#                           release version used in the datapack name
#   08-Dec-2008 J. de Kloe  introduced a new tag to enable retrieving the
#                           L2B_ReportGenerator version more easily
#   10-Dec-2008 J. de Kloe  rename IPF2B_REP_GEN to IPF2_REP_GEN
#   06-Jan-2009 J. de Kloe  added additional tests to verify the correct
#                           version numbering of the targetNamespaces in
#                           the schema files (which should correspond
#                           to the current IODD version numbers).
#   04-Feb-2009 J. de Kloe  fixes needed to let the script run on Finn's
#                           machine (having python 2.2)
#   18-Mar-2009 J. de Kloe  remove the need for installing the additional
#                           PyXml package for python
#   07-Dec-2009 J. de Kloe  added some checks on version numbers included
#                           in path names in the TaskTable and WSconfig files
#   26-Jan-2010 J. de Kloe  fixed bug in handling commented out IODD 
#                           definitions in the aeolusconstants.F90 file
#   04-Jan-2010 J. de Kloe  small fix in handling of version numbers
#                           for some TLE related files.
#   23-May-2011 J. de Kloe  backported to python v2.2.3 
#   22-Jun-2011 J. de Kloe  added new SuperBRC Creation task
#   31-Aug-2011 J. de Kloe  remove SuperBRC Creation task again
#   23-Mar-2012 J. de Kloe  adapt to underscore in version in datapackname
#   02-Nov-2012 J. de Kloe  add check on new install_installtest.sc script
#   28-Nov-2012 J. de Kloe  add special rules for AuxMet/AuxClim IODD versions
#   02-Apr-2014 J. de Kloe  add checks for L2B_EE2BUFR converter tool
#   14-May-2014 J. de Kloe  add checks for Software_Ver in the AuxPar files
#   26-Feb-2015 J. de Kloe  remove check for aux_cfg file
#   09-Mar-2015 J. de Kloe  adapt to new namespace versioning scheme
#   09-Jul-2015 J. de Kloe  add reading the Processor_Configuration file
#   02-Nov-2015 J. de Kloe  adapt to changed report generator script
#   12-Aug-2016 J. de Kloe  add exception for partial joborder files
#                           created by the template system
#   10-Aug-2017 J. de Kloe  add checks for xml test files in schemas dir
#
#  #]
#  #[ imported modules
import os, sys
from StringIO import StringIO

try:
    from xml.dom import minidom # xml document object model functions
#    from xml import xpath
except:
#    print "ERROR could not import python module: xml.dom.minidom or xml.xpath"
    print "ERROR could not import python module: xml.dom.minidom"
    print "These modules are needed for processing xml files."
    print "The CheckVersionNumbers.py script cannot be used without it."
#    print "Please install the PyXml python package."
    os._exit(1)
#  #]
#  #[ settings
# location of this script compared to the L2BP source root
# Note the we expect this script to be run from within the
# directory Test/Scripts
RootDir = "../../"
# if a MakeOptions file is present in "../" then this script is
# being run from the build/Scripts/ directory, and RootDir should
# be adapted accordingly
if (os.path.exists("../Makeoptions")):
    RootDir = "../"

# switch on some debugging prints
#debug = True
debug = False

# files to be checked:
TestFile1 = "ThinLayer/TaskTable.AE_L1B_L2B_WIND.xml"
TestFile2 = "ThinLayer/WorkstationConfigurationFile.xml"
TestFile3 = "ThinLayer/order.5.xml"
TestFile4 = "support/aeolusconstants.F90"
TestFile5 = "Scripts/L2B_ReportGenerator.py"
TestFile6 = "Scripts/install_binary_datapack.sc"
TestFile7 = "Scripts/install_installtest.sc"
TestFile8 = "ThinLayer/Processor_Configuration_IPF2B_L1B_L2B.xml"
TestFiles9 = ["schemas/L2B_HDR.xml", "schemas/L2B_HDR_invalid.xml",
              "schemas/L2C_HDR.xml", "schemas/L2C_HDR_invalid.xml"]
#  #]
#  #[ helper functions
def RemoveXmlNsTag(XmlText):
    #  #[ no longer used
    lines = XmlText.split('\n')
    for line in lines:
        if (line.find('xmlns=') > -1):
            print "problematic line: "
            print line
            line_1st_part = line.split(' ')[0]
            corrected_line = line_1st_part+'>'
            print "corrected line:"
            print corrected_line
    XmlTextMod = '\n'.join([line for line in lines])
    return XmlTextMod
    #  #]
def Retrieve_Ref_Doc(XmlText):
    #  #[
    Ref_Doc = None
    lines = XmlText.split('\n')
    for line in lines:
        if (line.find('<Ref_Doc>') > -1):
            Ref_Doc = line.split('>')[1].split('<')[0]
            # the first occurrence is the one we need (part of the MPH)
            # the next occurrence is in MPH_Default_Fields, so we have
            # to break before reaching that line
            break
    return Ref_Doc
    #  #]
def Retrieve_Software_Ver(XmlText):
    #  #[
    Software_Ver = None
    lines = XmlText.split('\n')
    for line in lines:
        if (line.find('<Software_Ver>') > -1):
            Software_Ver = line.split('>')[1].split('<')[0]
            # the first occurrence is the one we need (part of the MPH)
            # the next occurrence is in MPH_Default_Fields, so we have
            # to break before reaching that line
            break
    return Software_Ver
    #  #]
def SplitXpath(Xpath):
    #  #[
    # example:
    #x = "/Task_Table[3]/Version[1]/jos/hoi[5]/test"
    #parts = SplitXpath(x)
    #print "parts: ",parts
    #results in:
    #parts:  ['/', 'Task_Table[3]', 'Version[1]', 'jos', 'hoi[5]', 'test']

    parts = []
    (xbase,xhead) = os.path.split(Xpath)
    if   (xbase == '/'):
        parts.append(xbase)
    elif (xbase == ""):
        pass
    else:
        # recursively call this routine again
        parts = SplitXpath(xbase)

    if (xhead != ""):
        parts.append(xhead)
    return parts
    #  #]
def MyXpathEvaluate(Xpath,ParsedFile):
    #  #[
    # an alternative implementation of the Xpath.Evaluate function
    # provided by the PyXml package, which is not available in a
    # default python installation (and PyXml is not maintained anymore
    # so asking users to install it is probably not a good idea)
    if debug: print "Inside MyXpathEvaluate:"
    if debug: print "Xpath: ",Xpath

    # split the xpath
    parts = SplitXpath(Xpath)
    if debug: print "parts: ",parts

    # Note: this code only works for multiple matches on
    #       the last tag. Not for intermediate tags !!!!
    CurrentNodes = []
    # copy the start point
    # this is needed when the ParsedFile actually contains a
    # node that is NOT the root node (a bit confusing, I know)
    CurrentNodes.append(ParsedFile)
    
    for tag in parts:
        counttxt=0
        FoundNodes   = []
        if (tag[-1]==']'):
            (tagname,nextpart) = tag.split('[')
            counttxt = int(nextpart.split(']')[0])
            if debug: print "getting ",counttxt,"th child with name ",tagname
        else:
            tagname=tag
            
        if (tag=='/'):
            FoundNodes.append(ParsedFile)
        else:
            # descend to the requested child node
            tagcount=0
            for ThisNode in CurrentNodes:
                #print "available childnodes: ",ThisNode.childNodes
                for c in ThisNode.childNodes:
                    if (c.nodeName == tagname):
                        #print "tag found: ",tagname," !!!"
                        tagcount=tagcount+1
                        if (counttxt>0):
                            if debug: print "tagcount=",tagcount
                            if debug: print "counttxt=",counttxt
                            if (tagcount==counttxt):
                                if debug: print "adding ",tagcount,"th instante of tag"
                                FoundNodes.append(c)
                            else:
                                if debug: print "skipping ",tagcount,"th instante of tag"
                        else:
                            # just report all matches in this case
                            FoundNodes.append(c)
        CurrentNodes = FoundNodes
        #print "result CurrentNodes = ",CurrentNodes 
    return CurrentNodes
    #  #]
#  #]

#  #[ check version numbers in file 1 (TaskTable)
File = os.path.join(RootDir,TestFile1)
print "testing file: "+File
try:
    ParsedFile = minidom.parse(StringIO(open(File).read()))
except:
    print "ERROR: could not open file: "+File
    print "This script is intended only for use in the automatic L2B test"
    print "suite and should always be run from within the directory:"
    print "$BUILD/Test/Scripts"
    print "are you sure your installation is correct?"
    print "(or did you try to execute this script from $BUILD/Scripts...)"
    os._exit(1)

# the is the processor version, which should match the version in the
# WorkStationConfiguration file, otherwise the ThinLayer will not work
Xpath = "/Task_Table/Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Processor_AE_L1B_L2B_WIND_TT = nodes[0].firstChild.nodeValue

# this is the version of the L2B_processor executable
# it should match the one mentioned in the fortran code
Xpath = "/Task_Table/List_of_Pools/Pool[1]/List_of_Tasks/Task/Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Task_IPF2B_L1B_L2B_TT = nodes[0].firstChild.nodeValue

# this is the path to the L2B_processor executable
# that also contains a reference to the version number
# it should match the one mentioned above
Xpath = "/Task_Table/List_of_Pools/Pool[1]/List_of_Tasks/Task/File_Name"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
pathname = nodes[0].firstChild.nodeValue
# typically yields something like
# /usr/acs/processors/Test_L2BP_V1.50/bin/run_L2BP.sc
dirname = pathname.split('/')[4]
# yields Test_L2BP_V1.50
Version_Task_IPF2B_L1B_L2B_TTF = dirname.split('V')[1]

# this is the version of the L2B_EE2BUFR converter tool
# it should match the one mentioned inside the fortran code
Xpath = "/Task_Table/List_of_Pools/Pool[2]/List_of_Tasks/Task/Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Task_IPF2B_L2B2BUFR_TT = nodes[0].firstChild.nodeValue

# this is the path to the L2B_EE2BUFR converter tool
Xpath = "/Task_Table/List_of_Pools/Pool[2]/List_of_Tasks/Task/File_Name"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
pathname = nodes[0].firstChild.nodeValue
dirname = pathname.split('/')[4]
Version_Task_IPF2B_L2B2BUFR_TTF = dirname.split('V')[1]

# this is the version of the L2B_ReportGenerator
# it should match the one mentioned inside this generator
Xpath = "/Task_Table/List_of_Pools/Pool[3]/List_of_Tasks/Task/Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Task_IPF2_REP_GEN_TT = nodes[0].firstChild.nodeValue

# this is the version of the L2B_ReportGenerator
# it should match the one mentioned inside this generator
Xpath = "/Task_Table/List_of_Pools/Pool[3]/List_of_Tasks/Task/File_Name"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
pathname = nodes[0].firstChild.nodeValue
dirname = pathname.split('/')[4]
Version_Task_IPF2_REP_GEN_TTF = dirname.split('V')[1]

print "TaskTable results:"
print "Version_Processor_AE_L1B_L2B_WIND_TT  = ["+\
      Version_Processor_AE_L1B_L2B_WIND_TT+"]"

print "Version_Task_IPF2B_L1B_L2B_TT         = ["+\
      Version_Task_IPF2B_L1B_L2B_TT+"]"
print "Version_Task_IPF2B_L1B_L2B_TTF        = ["+\
      Version_Task_IPF2B_L1B_L2B_TTF+"]"

print "Version_Task_IPF2_REP_GEN_TT         = ["+\
      Version_Task_IPF2_REP_GEN_TT+"]"
print "Version_Task_IPF2_REP_GEN_TTF        = ["+\
      Version_Task_IPF2_REP_GEN_TTF+"]"

print "Version_Task_IPF2B_L2B2BUFR_TT       = ["+\
      Version_Task_IPF2B_L2B2BUFR_TT+"]"
print "Version_Task_IPF2B_L2B2BUFR_TTF      = ["+\
      Version_Task_IPF2B_L2B2BUFR_TTF+"]"

#  #]
#  #[ check version numbers in file 2 (WSconfig)
File = os.path.join(RootDir,TestFile2)
print "testing file: "+File
ParsedFile = minidom.parse(StringIO(open(File).read()))

Xpath = "/Proc_Table/List_of_Processors/Processor/Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Processor_AE_L1B_L2B_WIND_WSC = nodes[0].firstChild.nodeValue

# this is the path to the TaskTable
# that also contains a reference to the version number
# it should match the one mentioned above
Xpath = "/Proc_Table/List_of_Processors/Processor/Task_Table"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
pathname = nodes[0].firstChild.nodeValue
# typically yields something like
# /usr/acs/processors/Test_L2BP_V1.32/TaskTable.AE_L1B_L2B_WIND.xml
dirname = pathname.split('/')[4]
# yields Test_L2BP_V1.32
Version_Processor_AE_L1B_L2B_WIND_WSCF = dirname.split('V')[1]

print "WorkstationConfigurationFile results:"
print "Version_Processor_AE_L1B_L2B_WIND_WSC  = ["+\
      Version_Processor_AE_L1B_L2B_WIND_WSC+"]"
print "Version_Processor_AE_L1B_L2B_WIND_WSCF = ["+\
      Version_Processor_AE_L1B_L2B_WIND_WSCF+"]"

#  #]
#  #[ check version numbers in file 3 (order)
File = os.path.join(RootDir,TestFile3)
print "testing file: "+File
ParsedFile = minidom.parse(StringIO(open(File).read()))

Xpath = "/Root/dbOrder/_processorVersion"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)

Version_Processor_AE_L1B_L2B_WIND_ORD = nodes[0].firstChild.nodeValue

print "order file results:"
print "Version_Processor_AE_L1B_L2B_WIND_ORD = ["+\
      Version_Processor_AE_L1B_L2B_WIND_ORD+"]"

#  #]
#  #[ check version numbers in file 4 (aeolusconstants)

def get_F90_IODD_value(file,def_string):
    #  #[
    IODD_value = "undefined"
    lines = open(file).readlines()
    #print 'nlines = ',len(lines)
    for i in range(len(lines)):
        this_line = lines[i]
        # discard empty lines
        if not (this_line.strip()==''):
            # discard comments
            if not (this_line.strip()[0]=='!'):
                # extract the IODD string
                if this_line.find(def_string) != -1:
                    # allow for one line continuation for now
                    if (this_line.strip()[-1]=='&'):
                        #print 'line continuation detected'
                        #print "inspecting line ",i,":",this_line,
                        this_line = lines[i].strip()[:-1] + \
                                    lines[i+1].strip()
                        #print 'continued line: ',this_line,
                    if (IODD_value=="undefined"):
                        # try splitting on double quotes
                        parts = this_line.split('"')
                        #print '1:parts=',parts
                        if (len(parts)>1):
                            IODD_value = parts[1]
                            break
                    if (IODD_value=="undefined"):
                        # try splitting on single quotes
                        parts = this_line.split("'")
                        #print '2:parts=',parts
                        if (len(parts)>1):
                            IODD_value = parts[1]
                            break

    if (IODD_value=="undefined"):
        print 'IODD value not found'
        print 'probably this is a bug in CheckVersionNumbers.py; '
        print 'please report and/or fix this'
        sys.exit(1)
    
    return IODD_value
    #  #]
    
File = os.path.join(RootDir,TestFile4)
print "testing file: "+File

# retrieve the software version number
Command = "grep software_version "+File+\
          " | grep character | cut -d\'\"\' -f 2 > version.txt"
os.system(Command)

Version_Task_IPF2B_L1B_L2B_F90 = open("version.txt").read().replace("\n","")

Command = "\\rm -rf version.txt"
os.system(Command)

# retrieve the L2B IODD version number
Version_IODD_L2BC = get_F90_IODD_value(File,"iodd_version_L2B_N")

# retrieve the AuxMet IODD version number
Version_IODD_AuxMet = get_F90_IODD_value(File,"iodd_version_AuxMet")

# retrieve the AuxClim IODD version number
Version_IODD_AuxClim = get_F90_IODD_value(File,"iodd_version_AuxClim")

# retrieve the RBC IODD version number
Version_IODD_RBC = get_F90_IODD_value(File,"iodd_version_AuxRBC")

# retrieve the L2B AuxPar IODD version number
Version_IODD_AuxPar = get_F90_IODD_value(File,"iodd_version_AuxPar")

print "Fortran90 results:"
print "Version_Task_IPF2B_L1B_L2B_F90        = ["+\
      Version_Task_IPF2B_L1B_L2B_F90+"]"
print "iodd_version_L2B_N                    = ["+\
      Version_IODD_L2BC+"]"
print "iodd_version_AuxMet                   = ["+\
      Version_IODD_AuxMet+"]"
print "iodd_version_AuxClim                  = ["+\
      Version_IODD_AuxClim+"]"
print "iodd_version_AuxRBC                   = ["+\
      Version_IODD_RBC+"]"
print "iodd_version_AuxPar                   = ["+\
      Version_IODD_AuxPar+"]"

#  #]
#  #[ check version numbers in file 5 (L2B_ReportGenerator)
File = os.path.join(RootDir,TestFile5)
print "testing file: "+File

Command = "grep SCRIPT_VERSION "+File+\
          " | grep CheckVersionTag | cut -d\'\"\' -f 2 > version.txt"
os.system(Command)

Version_Task_IPF2_REP_GEN_PY = open("version.txt").read().replace("\n","")

Command = "\\rm -rf version.txt"
os.system(Command)

print "Python results:"
print "Version_Task_IPF2_REP_GEN_PY         = ["+\
      Version_Task_IPF2_REP_GEN_PY+"]"
#  #]
#  #[ check version numbers in file 6 (install_binary_datapack.sc)
File = os.path.join(RootDir,TestFile6)
print "testing file: "+File

for line in open(File).readlines():
    if (line[:13] == "datapackname="):
        #print "line:"+line
        parts = line.split("Release_")
        #print "parts: ",parts
        SecondPart = parts[1].replace("\n","")
        Version_DataPack =  "0"+SecondPart[:4].replace('_','.')

print "install_binary_datapack.sc, L2B release version = ["+\
      Version_DataPack+"]"
#  #]
#  #[ check version numbers in file 7 (install_installtest.sc)
File = os.path.join(RootDir,TestFile7)
print "testing file: "+File

for line in open(File).readlines():
    if (line[:16] == "installtestname="):
        #print "line:"+line
        parts = line.split("Release_")
        #print "parts: ",parts
        SecondPart = parts[1].replace("\n","")
        Version_InstallTest = "0"+SecondPart[:4].replace('_','.')

print "install_installtest.sc, L2B release version = ["+\
      Version_InstallTest+"]"
#  #]
#  #[ check version numbers in file 8 (Processor_Configuration)
File = os.path.join(RootDir,TestFile8)
print "testing file: "+File
ParsedFile = minidom.parse(StringIO(open(File).read()))

Xpath = "/Processor_Configuration/Software_Version"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Version_Processor_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Level_2B_Task_Name"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Level_2B_Task_Name_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Reference_Document_L2B_EE"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Ref_Doc_L2B_EE_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Reference_Document_L2B_BUFR"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Ref_Doc_L2B_BUFR_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_ALD_U_N_1B"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_ALD_U_N_1B_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_AUX_MET_12"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_AUX_MET_12_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_AUX_RBC_L2"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_AUX_RBC_L2_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_AUX_CLM_L2"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_AUX_CLM_L2_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_AUX_CAL_L2"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_AUX_CAL_L2_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_AUX_PAR_2B"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_AUX_PAR_2B_ProcConf = nodes[0].firstChild.nodeValue

Xpath = "/Processor_Configuration/Namespace_Version_L2B"
#nodes = xpath.Evaluate(Xpath,ParsedFile)
nodes = MyXpathEvaluate(Xpath,ParsedFile)
Namespace_Version_L2B_ProcConf = nodes[0].firstChild.nodeValue

print "Processor_Configuration file results:"
print "Version_Processor_ProcConf = ["+\
      Version_Processor_ProcConf+"]"
print "Level_2B_Task_Name_ProcConf = ["+\
      Level_2B_Task_Name_ProcConf+"]"
print "Ref_Doc_L2B_EE_ProcConf = ["+\
      Ref_Doc_L2B_EE_ProcConf+"]"
print "Ref_Doc_L2B_BUFR_ProcConf = ["+\
      Ref_Doc_L2B_BUFR_ProcConf+"]"
print "Namespace_Version_ALD_U_N_1B_ProcConf = ["+\
      Namespace_Version_ALD_U_N_1B_ProcConf+"]"
print "Namespace_Version_AUX_MET_12_ProcConf = ["+\
      Namespace_Version_AUX_MET_12_ProcConf+"]"
print "Namespace_Version_AUX_RBC_L2_ProcConf = ["+\
      Namespace_Version_AUX_RBC_L2_ProcConf+"]"
print "Namespace_Version_AUX_CLM_L2_ProcConf = ["+\
      Namespace_Version_AUX_CLM_L2_ProcConf+"]"
print "Namespace_Version_AUX_CAL_L2_ProcConf = ["+\
      Namespace_Version_AUX_CAL_L2_ProcConf+"]"
print "Namespace_Version_AUX_PAR_2B_ProcConf = ["+\
      Namespace_Version_AUX_PAR_2B_ProcConf+"]"
print "Namespace_Version_L2B_ProcConf = ["+\
      Namespace_Version_L2B_ProcConf+"]"
#print " = ["+\
#      +"]"
#  #]
#  #[ check version numbers in file 9 (xml test files in schema dir)
Version_schemas_XML_TEST = []
for fn in TestFiles9:
    File = os.path.join(RootDir, fn)
    print "testing file: "+File
    Command = "grep xmlns "+File+\
              " | grep schemaversion | cut -d\'\"\' -f 4 > version.txt"
    os.system(Command)
    v = open("version.txt").read().replace("\n","")
    Version_schemas_XML_TEST.append((v, fn))
    Command = "\\rm -rf version.txt"
    os.system(Command)
    
print "Python results:"
print "Version_schemas_XML_TEST         = ", Version_schemas_XML_TEST

#  #]

#  #[ cross-checking the results
ProblemsFound = False

if (Version_Processor_AE_L1B_L2B_WIND_WSC !=
    Version_Processor_AE_L1B_L2B_WIND_WSCF   ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for processor AE_L1B_L2B_WIND is inconsistent!"
    print "The WorkstationConfigurationFile uses:      ["+\
          Version_Processor_AE_L1B_L2B_WIND_WSC+"]"
    print "While the Task Table path defined in the same WSconfig file uses: ["+\
          Version_Processor_AE_L1B_L2B_WIND_WSCF+"]"
    ProblemsFound = True    

if (Version_Task_IPF2B_L1B_L2B_TT  !=
    Version_Task_IPF2B_L1B_L2B_TTF    ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2B_L1B_L2B is inconsistent!"
    print "The TaskTable uses:      ["+\
          Version_Task_IPF2B_L1B_L2B_TT+"]"
    print "While the processor path defined in the same TaskTable uses: ["+\
          Version_Task_IPF2B_L1B_L2B_TTF+"]"
    ProblemsFound = True

if (Version_Processor_AE_L1B_L2B_WIND_TT  !=
    Version_Processor_AE_L1B_L2B_WIND_WSC    ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Processor AE_L1B_L2B_WIND is inconsistent!"
    print "The TaskTable uses:      ["+\
          Version_Processor_AE_L1B_L2B_WIND_TT+"]"
    print "While the WSconfig uses: ["+\
          Version_Processor_AE_L1B_L2B_WIND_WSC+"]"
    ProblemsFound = True

if (Version_Processor_AE_L1B_L2B_WIND_TT  !=
    Version_Processor_AE_L1B_L2B_WIND_ORD    ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Processor AE_L1B_L2B_WIND is inconsistent!"
    print "The TaskTable uses:      ["+\
          Version_Processor_AE_L1B_L2B_WIND_TT+"]"
    print "While the order file uses: ["+\
          Version_Processor_AE_L1B_L2B_WIND_ORD+"]"
    ProblemsFound = True

if (Version_Task_IPF2B_L1B_L2B_TT !=
    Version_Task_IPF2B_L1B_L2B_F90  ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2B_L1B_L2B is inconsistent!"
    print "The TaskTable uses:                  ["+\
          Version_Task_IPF2B_L1B_L2B_TT+"]"
    print "While the aeolusconstants file uses: ["+\
          Version_Task_IPF2B_L1B_L2B_F90+"]"
    ProblemsFound = True
    
if (Version_Task_IPF2B_L1B_L2B_TTF !=
    Version_Task_IPF2_REP_GEN_TTF   ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2_REP_GEN is inconsistent!"
    print "The TaskTable uses:                 ["+\
          Version_Task_IPF2_REP_GEN_TT+"]"
    print "While the processor path defined in the same TaskTable uses: ["+\
          Version_Task_IPF2_REP_GEN_TTF+"]"
    ProblemsFound = True

if (Version_Task_IPF2_REP_GEN_TT !=
    Version_Task_IPF2_REP_GEN_PY   ):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2_REP_GEN is inconsistent!"
    print "The TaskTable uses:                 ["+\
          Version_Task_IPF2_REP_GEN_TT+"]"
    print "While the L2B_ReportGenerator uses: ["+\
          Version_Task_IPF2_REP_GEN_PY+"]"
    ProblemsFound = True

if (Version_DataPack != Version_Task_IPF2B_L1B_L2B_F90):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2B_L1B_L2B is inconsistent!"
    print "The TaskTable uses:                          ["+\
          Version_Task_IPF2B_L1B_L2B_TT+"]"
    print "While the install_binary_datapack.sc file uses: ["+\
          Version_DataPack+"]"
    ProblemsFound = True

if (Version_InstallTest != Version_Task_IPF2B_L1B_L2B_F90):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Task IPF2B_L1B_L2B is inconsistent!"
    print "The TaskTable uses:                          ["+\
          Version_Task_IPF2B_L1B_L2B_TT+"]"
    print "While the install_installtest.sc file uses: ["+\
          Version_InstallTest+"]"
    ProblemsFound = True

if (float(Version_InstallTest) != float(Version_Processor_ProcConf)):
    print "ERROR in CheckVersionNumbers.py:"
    print "version numbering for Processor_Configuration is inconsistent!"
    print "The Processor_Configuration uses:           ["+\
          Version_Processor_ProcConf+"]"
    print "While the install_installtest.sc file uses: ["+\
          Version_InstallTest+"]"
    ProblemsFound = True

for v, fn in Version_schemas_XML_TEST:
    if v != Version_IODD_L2BC:
        print "ERROR in CheckVersionNumbers.py:"
        print "version numbering for xml test file in schemas dir is inconsistent!"
        print fn+" : ["+v+"]"
        print "While Version_IODD_L2BC has: ["+Version_IODD_L2BC+"]"
        ProblemsFound = True

# how to check these?
#if (Namespace_Version_ALD_U_N_1B_ProcConf != ...
#if (Namespace_Version_AUX_MET_12_ProcConf != ...
#if (Namespace_Version_AUX_RBC_L2_ProcConf != ...
#if (Namespace_Version_AUX_CLM_L2_ProcConf != ...
#if (Namespace_Version_AUX_CAL_L2_ProcConf != ...
#if (Namespace_Version_AUX_PAR_2B_ProcConf != ...
#if (Namespace_Version_L2B_ProcConf != ...

#  #]
#  #[ check version numbers in all JobOrders in the L2BP
print "Checking all JobOrder files in this package ..."
joborder_excepted_files = ['input_section',]
Command = "find "+RootDir+\
          " | grep JobOrder | grep -i xml > list_of_JobOrderFiles.txt"
os.system(Command)

FileList = open("list_of_JobOrderFiles.txt").readlines()

for File in FileList:
    # remove the tailing newline character
    FileName = File.replace("\n","")
    if (debug): print "Checking file: "+FileName

    # skip partial joborder files in the template dir and in Test/main
    skip_this_file = False
    for test_str in joborder_excepted_files:
        if test_str in FileName:
            skip_this_file = True
            break
    if skip_this_file:
        continue
    
    ParsedFile = minidom.parse(StringIO(open(FileName).read()))

    Xpath = "/Ipf_Job_Order/Ipf_Conf/Processor_Name"
    #nodes = xpath.Evaluate(Xpath,ParsedFile)
    nodes = MyXpathEvaluate(Xpath,ParsedFile)

    Proc_Name = nodes[0].firstChild.nodeValue
    Xpath = "/Ipf_Job_Order/Ipf_Conf/Version"
    #nodes = xpath.Evaluate(Xpath,ParsedFile)
    nodes = MyXpathEvaluate(Xpath,ParsedFile)

    Proc_Version = nodes[0].firstChild.nodeValue
    # this check for Proc_Name excludes the L1B JobOrder
    # Matlab_Tools/CREATIONDATA/JobOrderRef.xml
    # which would not pass this test (and doesn't need to pass it)
    if (Proc_Name == "AE_L1B_L2B_WIND"):
        if (Proc_Version != Version_Processor_AE_L1B_L2B_WIND_TT):
            print "Error in file: "+FileName
            print "Version of Processor AE_L1B_L2B_WIND"
            print "should be:       "+Version_Processor_AE_L1B_L2B_WIND_TT
            print "but seems to be: "+Proc_Version
            ProblemsFound = True
        
    Xpath = "/Ipf_Job_Order/List_of_Ipf_Procs/Ipf_Proc"
    #nodes = xpath.Evaluate(Xpath,ParsedFile)
    nodes = MyXpathEvaluate(Xpath,ParsedFile)

    for Node in nodes:
        Xpath = "/Ipf_Job_Order/List_of_Ipf_Procs/Ipf_Proc/Task_Name"
        #nodes = xpath.Evaluate(Xpath,Node)
        nodes = MyXpathEvaluate(Xpath,ParsedFile)
        Task_Name = nodes[0].firstChild.nodeValue

        Xpath = "/Ipf_Job_Order/List_of_Ipf_Procs/Ipf_Proc/Task_Version"
        #nodes = xpath.Evaluate(Xpath,Node)
        nodes = MyXpathEvaluate(Xpath,ParsedFile)
        Task_Version = nodes[0].firstChild.nodeValue

        if (Task_Name == "IPF2B_L1B_L2B"):
            if (Task_Version != Version_Task_IPF2B_L1B_L2B_TT):
                print "Error in file: "+FileName
                print "Version of Task_Name: "+Task_Name
                print "should be:       "+Version_Task_IPF2B_L1B_L2B_TT
                print "but seems to be: "+Task_Version
                ProblemsFound = True
        elif ( (Task_Name == "IPF2_REP_GEN") or
               (Task_Name == "IPF2_REP_GEN")   ):
            if (Task_Version != Version_Task_IPF2_REP_GEN_PY):
                print "Error in file: "+FileName
                print "Version of Task_Name: "+Task_Name
                print "should be:       "+Version_Task_IPF2_REP_GEN_PY
                print "but seems to be: "+Task_Version
                ProblemsFound = True
        elif ( (Task_Name == "IPF1_RAW_L0") or
               (Task_Name == "IPF1_L0_L1A") or
               (Task_Name == "IPF1_L1A_L1B") or
               (Task_Name == "IPF1_REP_GEN") or
               (Task_Name == "IPF2_L1B_L2A") ):
            # pass: these are L1B and L2A software version numbers, so
            #       checking their consistency is not our job
            pass
        elif (Task_Name == "IPF2B_L2B2BUFR"):
            if (Task_Version != Version_Task_IPF2B_L2B2BUFR_TT):
                print "Error in file: "+FileName
                print "Version of Task_Name: "+Task_Name
                print "should be:       "+Version_Task_IPF2B_L2B2BUFR_TT
                print "but seems to be: "+Task_Version
                ProblemsFound = True
        else:
            print "testing file: "+FileName
            print "Task_Name = "+Task_Name
            print "Task_Version = "+Task_Version
            print "No check implemented for this case"
            ProblemsFound = True
                
Command = "\\rm -rf list_of_JobOrderFiles.txt"
os.system(Command)
#  #]
#  #[ check version numbers in all AuxPar files in the L2BP

print "Checking all AuxPar files in this package ..."
Command = "find "+RootDir+\
          " | grep AUX_PAR | grep -i eef > list_of_AuxParFiles.txt"
if (debug): print "executing system command: "+Command
os.system(Command)

FileList = open("list_of_AuxParFiles.txt").readlines()

for File in FileList:
    # remove the tailing newline character
    FileName = File.replace("\n","")
    if (debug): print "Checking file: "+FileName

    if (os.path.islink(FileName)):
        if (debug):
            print "Skipping version number check for symbolic link: "+FileName
    else:
        if (debug): print "debug: reading file"
        XmlText = open(FileName).read()
        if (debug): print "debug: extracting Ref_Doc element"
        Ref_Doc = Retrieve_Ref_Doc(XmlText)
        if (debug): print "Ref_Doc contained: ",Ref_Doc
        Software_Ver = Retrieve_Software_Ver(XmlText)
        if (debug): print "Software_Ver contained: ",Software_Ver
        
        AuxPar_IODD_Version = Ref_Doc[-5:]
        if (AuxPar_IODD_Version != Version_IODD_AuxPar):
            print "Error in file: "+File
            print "Ref_Doc in this AuxPar file should refer to the current IODD"
            print "version used by the Processor:"
            print "it should be:    "+Version_IODD_AuxPar
            print "but seems to be: "+AuxPar_IODD_Version
            print "Ref_Doc = "+Ref_Doc
            ProblemsFound = True

        AuxPar_Software_ver = Software_Ver[-5:]
        if (AuxPar_Software_ver != Version_Task_IPF2B_L1B_L2B_F90):
            print "Error in file: "+File
            print 'Software versions should be consistent!'
            print 'AuxPar_Software_ver = ', AuxPar_Software_ver
            print 'Version_Task_IPF2B_L1B_L2B_F90 = ',\
                  Version_Task_IPF2B_L1B_L2B_F90
            ProblemsFound = True

if (debug): print "removing temp file list_of_AuxParFiles.txt"
Command = "\\rm -rf list_of_AuxParFiles.txt"
if (debug): print "executing system command: "+Command
os.system(Command)

#  #]
#  #[ check version numbers in the xml schema files

print "Checking xml schema files:"
AuxClm_SchemaFile    = "AUX_CLM_HDR.xsd" # refers to L2B IODD
AuxMet_SchemaFile    = "AUX_MET_HDR.xsd" # refers to L2B IODD
L2BAuxPar_SchemaFile = "L2B_AUX_PAR.xsd" # refers to L2B IODD
L2B_HDR_SchemaFile   = "L2B_HDR.xsd"     # refers to L2B IODD
L2C_HDR_SchemaFile   = "L2C_HDR.xsd"     # refers to L2B IODD
AuxRBC_SchemaFile    = "AUX_RBC_HDR.xsd" # refers to the RBC IODD
ProdRep_SchemaFile   = "PROD_REPORT.xsd" # refers to PDS-IPF ICD

def ExtractNameSpace(SchemaFile):
    #  #[
    NS=None
    for line in file(SchemaFile):
        # assume we have lines containing:
        #     targetNamespace="http://www.esa.int/schemas/ae/AUX_CLM_L2"
        #     version="02.20"
        if (line.find("targetNamespace=") >= 0):
            # split it to get the name space
           parts = line.split('"')
           NS = parts[1]
        if (line.find("version=") >= 0):
            # split it to get the name space version
           parts = line.split('"')
           NSV = parts[1]
    return NS, NSV
    #  #]

print "Checking: "+AuxClm_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",AuxClm_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/AUX_CLM_L2"
Expected_NSV = Version_IODD_AuxClim
if (NS != Expected_NS):
    print "ERROR: schema file: "+AuxClm_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current software"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+AuxClm_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

print "Checking: "+AuxMet_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",AuxMet_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/AUX_MET_12"
Expected_NSV = Version_IODD_AuxMet
if (NS != Expected_NS):
    print "ERROR: schema file: "+AuxMet_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current software"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+AuxMet_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

print "Checking: "+L2BAuxPar_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",L2BAuxPar_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/AUX_PAR_2B"
Expected_NSV = Version_IODD_AuxPar
if (NS != Expected_NS):
    print "ERROR: schema file: "+L2BAuxPar_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current L2BC IODD"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+L2BAuxPar_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

print "Checking: "+L2B_HDR_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",L2B_HDR_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/ALD_U_N_2B"
Expected_NSV = Version_IODD_L2BC
if (NS != Expected_NS):
    print "ERROR: schema file: "+L2B_HDR_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current L2BC IODD"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+L2B_HDR_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

print "Checking: "+L2C_HDR_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",L2C_HDR_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/ALD_U_N_2C"
Expected_NSV = Version_IODD_L2BC
if (NS != Expected_NS):
    print "ERROR: schema file: "+L2C_HDR_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current L2BC IODD"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+L2C_HDR_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

print "Checking: "+AuxRBC_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",AuxRBC_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/AUX_RBC_L2"
Expected_NSV = Version_IODD_RBC
if (NS != Expected_NS):
    print "ERROR: schema file: "+AuxRBC_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current RBC IODD"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+AuxRBC_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

# this version number is nowhere available in our source code
# so it is hardcoded here for now
Version_ICD_ProdRep = "02.20"

print "Checking: "+ProdRep_SchemaFile
NS, NSV = ExtractNameSpace(os.path.join(RootDir,
                                        os.path.join("schemas",ProdRep_SchemaFile)))
Expected_NS = "http://www.esa.int/schemas/ae/Product_Report"
Expected_NSV = Version_ICD_ProdRep
if (NS != Expected_NS):
    print "ERROR: schema file: "+ProdRep_SchemaFile
    print "has namespace: "+NS
    print "however, the expected namespace based on the current PDS-IPF ICD"
    print "is: "+Expected_NS
    ProblemsFound = True
if (NSV != Expected_NSV):
    print "ERROR: schema file: "+ProdRep_SchemaFile
    print "has namespace version: "+NSV
    print "however, the expected version is: "+Expected_NSV
    ProblemsFound = True

#  #]
#  #[ print a message about success or failure
if (ProblemsFound):
    print "Please fix these inconsistencies before delivering the software ..."
else:
    print "All version numbers seem consistent"
#  #]
#  #[ some old code using minidom nodes
#print "result:",tree.find("List_of_Pools/Pool#0/List_of_Tasks/Version").text

# this would be the way using minidom nodes directly ...
#e = ParsedFile.documentElement
#print "root tag of this document is: ",e.localName
#ProcNameNode = e.getElementsByTagName("Processor_Name")
#VersionNode  = e.getElementsByTagName("Version")
#print "len(VersionNode) = ",len(VersionNode)
#print "Version = ",VersionNode[0].firstChild.nodeValue
#  #]
