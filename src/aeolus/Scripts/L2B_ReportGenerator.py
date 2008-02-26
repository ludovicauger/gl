#!/usr/bin/env python
# if the above line does not work for you, try replacing it with:
#!/usr/bin/python
#  #[ documentation
#  a little python report generation script
#
# Written by: J. de Kloe, KNMI
#
# Modifications:
#   03-Oct-2006 J. de Kloe   Initial version
#   25-Oct-2006 J. de Kloe   corrected the regular expression to work properly
#                            even if the text contains pairs of [] chars.
#   25-Oct-2006 J. de Kloe   changed the File_Name entry in the report to
#                            hold the name of the report rather than the name
#                            of the log file. Also added some extra
#                            checks and comments.
#   14-Nov-2006 J. de Kloe   reorganised to do the actual work outside the
#                            ProcList loop, and added the commandline option
#                            '-l' to specify a logfile directly.
#   31-Jan-2007 D. Huber     addition of FixedHeader to the XML output 
#   07-Mar-2007 J. de Kloe   changed to construct needed EE headers, in stead
#                            of copying the lines from another EE file.
#   09-Mar-2007 D. Huber     -deleted the unit='UTC' part for date times.
#                            -generated an empty text node for the
#                            Variable_Header tag and now it prints
#                            the EE compliant format.
#                            -generated a new name for the L2A product
#                            report file.
#   16-Mar-2007 J. de Kloe   added a proper error in case JobOrder fileformat
#                            is not valid xml. Changed datetime handling to
#                            use GMT time. Fixed a small bug for the -l option.
#                            Set ValidityStart/Stop to the special datetime
#                            codes for begin/end mission.
#   02-Apr-2007 J. de Kloe   changed naming convention for L2B report files
#   10-Apr-2007 J. de Kloe   added some python trickery to redefine the
#                            writexml functions in xml.dom.minidom, which is
#                            usefull on platforms which have no xml.dom.ext
#                            package installed ...
#   02-May-2007 J. de Kloe   added some logic to circumvent use of the
#                            minicompat module when it is not installed
#   03-May-2007 J. de Kloe   added a few dummy init routines in an attempt to
#                            solve Finn's problems.
#   04-May-2007 J. de Kloe   changed filetype from RP_PRO_L2A/B to ALD_REP_2A/B
#   15-May-2007 J. de Kloe   added an inspect.getargspec() call to prevent the
#                            trouble reported by Dorit when using toprettyxml()
#   24-Jun-2007 J. de Kloe   disabled PrettyPrint, and updated the custom 
#                            to_xml routines to produce similar output.
#                            Then added a workaround to circumvent the huge
#                            memory usage of this script for large log files.
#   27-Jun-2007 J. de Kloe   removed use of the inspect module to prevent
#                            portability problems on Finns machine
#  #]
#  #[ imported modules

import sys                  # system functions
import os                   # operating system specific functions
import re                   # regular expression functions
import time                 # access to current date and time
from xml.dom import minidom # xml document object model functions

use_minicompat = True
try:
    from xml.dom.minicompat import * # defines: StringTypes
except:
    # the xml.dom extention xml.dom.minicompat seems not installed on this
    # machine so set a switch to signal that the software should disable
    # a few tests using this package. This should not change the functionality
    # for correct inputs ....
    use_minicompat = False

# for testing, force this to be false
use_minicompat = False
    
use_xml_dom_ext = True
try:
    import xml.dom.ext      # extended xml document object model functions
                            # used to get nice indentation of the xml file
except:
    # the xml.dom extention xml.dom.ext seems not installed on this machine
    # (this is part of the pyXml package, which extends the default xml
    #  package for python)
    # so set a switch to signal that the software should fallback to
    # using the default xml.dom package ....
    use_xml_dom_ext = False

# for testing, force this to be false
use_xml_dom_ext=False

#  #]
#---------- classes and functions -------------
#  #[ some python hockus-pockus:
#     redefine some functions inside xml.dom.minidom to avoid use of the
#     xml.dom.ext module which seems not available on all platforms
#     (for now, do this only in case it is not available)

# subclass Element, to enable changing the writexml function
class MyElement(minidom.Element):
    #  #[
    # the minidom.Element class defines its own init routine, so use that one
    def writexml(self, writer, indent="", addindent="", newl=""):
        # indent = current indentation
        # addindent = indentation to add to higher levels
        # newl = newline string
        writer.write(indent+"<" + self.tagName)

        attrs = self._get_attributes()
        a_names = attrs.keys()
        a_names.sort()

        for a_name in a_names:
            # write the attributes
            writer.write(" %s='" % a_name)
            minidom._write_data(writer, attrs[a_name].value)
            writer.write("'")

        if self.childNodes:
            if (self.childNodes[0].nodeType == minidom.Node.TEXT_NODE):
                writer.write(">") # no newline in this case!
            else:
                writer.write(">%s"%(newl))

            #if (self.childNodes[0].nodeType == minidom.Node.CDATA_SECTION_NODE):
            #    print "test van Jos: cdata section found !"
            #    print "indent    = ["+indent+"]"
            #    print "addindent = ["+addindent+"]"
            #    print "newl      = ["+newl+"]"
            #    os._exit(1)

            for node in self.childNodes:
                node.writexml(writer,indent+addindent,addindent,newl)

            if (self.childNodes[0].nodeType == minidom.Node.TEXT_NODE):
                writer.write("</%s>%s" % (self.tagName,newl)) # no indentation
            else:
                writer.write("%s</%s>%s" % (indent,self.tagName,newl))
        else:
            # for empty elements, use ESA's preferred style <tag></tag>
            #writer.write("></%s>%s"%(self.tagName,newl))
            # for now, replace this by <tag>\n[indent]</tag>
            # to not break any existing tests in the test suite
            writer.write(">%s"%(newl))
            writer.write("%s</%s>%s"%(indent,self.tagName,newl))
    #  #]
    
# subclass Text, to enable changing the toprettyxml function
class MyText(minidom.Text):
    #  #[
    # the minidom.Text class seems not to define an init routine, which gives
    # trouble when Finn tries to use this program, so define a dummy one
    def __init__(self):
        pass
    def writexml(self, writer, indent="", addindent="", newl=""):
        # my version has no indent, and no newl
        minidom._write_data(writer, "%s"%(self.data))
        # original was:
        #_write_data(writer, "%s%s%s"%(indent, self.data, newl))
    #  #]

# subclass CDATASection,  to enable changing the writexml function
class MyCDATASection(minidom.CDATASection):
    #  #[
    # the minidom.CDATASection class is derived from the minidom.Text class
    # which seems not to define an init routine, which gives trouble
    # when Finn tries to use this program, so define a dummy one
    def __init__(self):
        pass
    def writexml(self, writer, indent="", addindent="", newl=""):
        if self.data.find("]]>") >= 0:
            raise ValueError("']]>' not allowed in a CDATA section")
        # this version uses indentation and newlines (the original doesn't)
        writer.write("%s<![CDATA[%s]]>%s" % (indent,self.data,newl))
    #  #]
    
# subclass Document, to enable changing the writexml function
class MyMinidomDocument(minidom.Document):
    #  #[ 
    def __init__(self):
        # init the new class by calling init for the parent class
        minidom.Document.__init__(self)
    def createTextNode(self, data):
        # override this function, into using an object of
        # the MyText class, rather than the Text class
        if (use_minicompat):
            if not isinstance(data, StringTypes):
                raise TypeError, "node contents must be a string"
        t = MyText()
        t.data = data
        t.ownerDocument = self
        return t
    def createElement(self, tagName):
        # override this function, into using an object of
        # the MyElement class, rather than the Element class
        e = MyElement(tagName)
        e.ownerDocument = self
        return e
    def createCDATASection(self, data):
        # override this function, into using an object of
        # the MyCDATASection class, rather than the CDATASection class        
        if (use_minicompat):
            if not isinstance(data, StringTypes):
                raise TypeError, "node contents must be a string"
        c = MyCDATASection()
        c.data = data
        c.ownerDocument = self
        return c
    def writexml(self, writer, indent="", addindent="", newl="",
                 encoding = None):
        # override this function, into using single quotes around the
        # attributes in stead of double quotes, which makes the result
        # more similar to the result of xml.dom.ext.PrettyPrint()

        #if encoding is None:
        #    writer.write("<?xml version='1.0' ?>\n")
        #else:
        #    writer.write("<?xml version='1.0' encoding='%s'?>\n" % encoding)

        # ignore the encoding settings, and just always use 'UTF-8'
        # because this encoding causes compatibility problems when
        # used with python 2.2
        writer.write("<?xml version='1.0' encoding='UTF-8'?>\n")
        for node in self.childNodes:
            node.writexml(writer, indent, addindent, newl)
    #  #]
#  #]
def PrintUsage():
    #  #[ usage function
    print "nr. of commandline arguments differs from what was expected"
    print "usage:"
    print "  L2B_ReportGenerator.py JobOrder.xml"
    print "or for manual testing:"
    print "  L2B_ReportGenerator.py -l LogFile"
    #  #]
def ConstructMessage(doc, DateTime,NodeName,ProcName,ProcVersion,ProcID,
                     MsgType,LogText):
    #  #[ 
    # create the Message tag pair
    Message = doc.createElement("Message")
                
    # create and fill the Date_Time element
    XmlDateTime  = doc.createElement("Date_Time") # create the tag
    Message.appendChild(XmlDateTime) # make it a child of Message
    XmlDateTime.appendChild(doc.createTextNode(DateTime)) # fill it
        
    # create and fill the Node_Name element
    XmlNodeName = doc.createElement("Node_Name")
    Message.appendChild(XmlNodeName)
    XmlNodeName.appendChild(doc.createTextNode(NodeName))
    
    # create and fill the Processor_Name element
    XmlProcName = doc.createElement("Processor_Name")
    Message.appendChild(XmlProcName)
    XmlProcName.appendChild(doc.createTextNode(ProcName))
    
    # create and fill the Processor_Version element
    XmlProcVersion = doc.createElement("Processor_Version")
    Message.appendChild(XmlProcVersion)
    XmlProcVersion.appendChild(doc.createTextNode(ProcVersion))
    
    # create and fill the PID element
    XmlProcID = doc.createElement("PID")
    Message.appendChild(XmlProcID)
    XmlProcID.appendChild(doc.createTextNode(ProcID))
    
    # create and fill the Type element
    XmlMsgType = doc.createElement("Type")
    Message.appendChild(XmlMsgType)
    XmlMsgType.appendChild(doc.createTextNode(MsgType))
    
    # create and fill the Text element
    # this text is packed in a special !CDATA command
    # to prevent problems when a '<' or '>' character
    # might occur in the log message
    XmlMsgText = doc.createElement("Text")
    Message.appendChild(XmlMsgText)
    XmlMsgText.appendChild(doc.createCDATASection(LogText))

    return Message
    #  #]
def WriteToXmlFile(node, file_object, indent="  "):
    #  #[

    if (use_xml_dom_ext):
        xml.dom.ext.PrettyPrint(node, file_object)
    else:
        # this toprettyxml uses the writexml functions which have been
        # adapted above

        #import inspect
        #if(inspect.getargspec(node.toprettyxml)[0].count("encoding") == 1):
        #    file_object.write(node.toprettyxml(indent,
        #                                       newl="\n",encoding='UTF-8'))
        #else:
        #    file_object.write(node.toprettyxml(indent,newl="\n"))

        # ignore the encoding settings, and just always use 'UTF-8'
        # because this encoding causes compatibility problems when
        # used with python 2.2
        file_object.write(node.toprettyxml(indent,newl="\n"))
            
    # alternative without any indentations or newlines
    #file_object.write(node.toxml())

    #  #]
#---------- main program ----------------------
#  #[ initialisations
ScriptVersion         = "00.32"
JobOrderFile          = "[undefined]"
LogFile               = "[undefined]"
ProductDir            = "[undefined]"
ProductReportFileName = "[undefined]"
ProductListFileName   = "[undefined]"
ListDir               = "[undefined]"
HdrFileName           = "[undefined]"
L2AorL2B              = "[undefined]"
ProductReportFileType = "[undefined]"
# get the current gmt date-time value
CurrentDateTime = time.gmtime()
Year   = CurrentDateTime[0]
Month  = CurrentDateTime[1]
Day    = CurrentDateTime[2]
Hour   = CurrentDateTime[3]
Minute = CurrentDateTime[4]
Second = CurrentDateTime[5]
#  #]
#  #[ define the regexp pattern to use for splitting and filtering
# pattern to be used for parsing the loglines
LogPattern = re.compile(r"""
^                    # beginning of the line
(20[0-1][0-9]-       # year    (yyyy)
 [0-1][0-9]-         # month   (mm)
 [0-3][0-9]T         # day     (dd)
 [0-2][0-9]:         # hour    (hh)
 [0-5][0-9]:         # minute  (mm)
 [0-6][0-9].         # seconds (ss)
 [0-9][0-9][0-9]     # milliseconds (nnn)
 [0-9][0-9][0-9])    # microseconds (nnn)
[ ]                  # a single space
(\S+)                # the node name (1 or more non-white-space characters)
[ ]                  # a single space
(\S+)                # the processor name (1 or more non-white-space chars)
[ ]                  # a single space
(\d{2}.\d{2})        # the processor version (2 digits, a dot, and 2 digits)
[ ]                  # a single space
\[(\d+)\]            # the process ID (1 or more digits)
:[ ]                 # a semicolon and a single space
\[([D,I,P,W,E])\]    # the message type (a single D,I,P,W or E character)
[ ]                  # a single space
(.*)                 # all that remains (i.e. the message text itself)
$                    # end of the line
""",re.VERBOSE)
#  #]
#  #[ commandline handling
if ( (len(sys.argv) != 2) and (len(sys.argv) != 3)):
    PrintUsage()
    os._exit(1)

if (len(sys.argv) == 2):
    JobOrderFile = sys.argv[1]

if (len(sys.argv) == 3):
    if (sys.argv[1] != '-l'):
        PrintUsage()
        os._exit(1)
    LogFile = sys.argv[2] 
#  #]
#  #[ extract some settings from the JobOrder file

if (len(sys.argv) == 2):
    try:
        xmldoc = minidom.parse(JobOrderFile).documentElement
    except:
        print "ERROR while parsing JobOrderFile: "+JobOrderFile
        print "This file seems not to have proper xml formatting!"
        print "Aborting ReportGenerator..."
        os._exit(1)
    ProcList = xmldoc.getElementsByTagName('Ipf_Proc')
    for Proc in ProcList:
        TaskName = Proc.getElementsByTagName('Task_Name')[0].firstChild.data
        #  #[ extract the name of the ProductDir and ListDir 
        if ((TaskName=='IPF2_L1B_L2A') | (TaskName=='IPF2B_REP_GEN')):
            OutputList = Proc.getElementsByTagName('Output')
            FirstOutput = OutputList[0]
            FileNameType = FirstOutput.\
                           getElementsByTagName('File_Name_Type')[0].\
                           firstChild.data
            if (FileNameType == "Directory"):
                ProductDir = FirstOutput.getElementsByTagName('File_Name')[0].\
                             firstChild.data
            else:
                print "Error in ReportGenerator:"
                print "Output specification used by ReportGenerator is"
                print "expected to be Directory, but currently it is: "+\
                      FileNameType
                print "Sorry, this case is not yet defined"
                os._exit(1)
            # make sure the directory name end with a slash
            # (JK: this is not really needed, but as long as we don't try to
            #  be portable with a windows system, it doesn't hurt)
            if (ProductDir[-1] != '/'):
                ProductDir = ProductDir + '/'
            # the ProductList should be written in the same directory as
            # the Product itself, so retrieving the ListDir is not needed
            # (see PDS-IPF-ICD generic interface guidelines, sec. 4.8, p.68)
            ListDir = ProductDir
        #  #]
        #  #[ extract or construct the name of the LogFile
        if (TaskName=='IPF2_L1B_L2A'):
            # construct the name of the LogFile
            LogFile = os.path.join(ProductDir,
                                   "l2ap_" + JobOrderFile.split(".")[1]+".log")
            L2AorL2B = "L2A"
        if (TaskName=='IPF2B_REP_GEN'):
            # get the input log filename from the JobOrder
            InputList = Proc.getElementsByTagName('Input')
            LogFile = InputList[0].getElementsByTagName('File_Name')[0].\
                      firstChild.data
            L2AorL2B = "L2B"

        # I am not sure if it is really needed to add this directory
        # to this filename, but since it's easy to delete code later,
        # let's do this for now
        # LogFile = os.path.join(ProductDir,LogFile)
        #  #]
        #  #[ extract the name of the ProductReport from the JobOrder file
        if ((TaskName=='IPF2B_REP_GEN') | (TaskName=='IPF2_REP_GEN')):
            OutputList = Proc.getElementsByTagName('Output')
            for Output in OutputList:
                FileType = Output.getElementsByTagName('File_Type')[0].\
                              firstChild.data
                if ((FileType == "ALD_REP_2A") | (FileType == "ALD_REP_2B")):
                    ProductReportFileType = FileType
                    ProductReportFileName = \
                        Output.getElementsByTagName('File_Name')[0].\
                               firstChild.data
                    ProductReportFileNameType = \
                        Output.getElementsByTagName('File_Name_Type')[0].\
                               firstChild.data
                    if (ProductReportFileNameType == "Directory"):
                        #  #[ construct the ProductReportFileName
                        if (FileType == "ALD_REP_2A"):
                            JobOrderNumber = "_%8.8i" % int(JobOrderFile.split(".")[1])
                        else:
                            # I do not yet assume the middle part of the
                            # JobOrderFileName to be an integer, so just take
                            # number 1 to fill this field of the name
                            JobOrderNumber = "_%8.8i" % 1

                        ProductReportFileName = ProductReportFileName + \
                                                "AE_OPER_" + FileType
                        StartDateTime = "%4.4i%2.2i%2.2iT%2.2i%2.2i%2.2i" % \
                                        (Year, Month, Day, Hour, Minute, Second)
                        ProductReportFileName = ProductReportFileName + \
                                                "_" + StartDateTime  + \
                                                JobOrderNumber + "_0001.EEF"
                        #  #]
                    else:
                        #  #[ extra check on the ProductReportFileNameType
                        if (ProductReportFileNameType != "Physical"):
                            print "ERROR: expected the ProductReportFileName to be of"
                            print "       type: Physical or Directory, but the actual"
                            print "       type given in this JobOrder file is: "+\
                                  ProductReportFileNameType
                            os._exit(1)
                        # I am not sure if it is really needed to add this directory
                        # to this filename, but since it's easy to delete code later,
                        # let's do this for now
                        ProductReportFileName = os.path.join(ProductDir,
                                                             ProductReportFileName)
                        #  #]
        #  #]
    if (ProductReportFileName == "[undefined]"):
        print "ERROR in ReportGenerator:"
        print "no task named IPF2B_REP_GEN or IPF2_REP_GEN found"
        print "with an outputfile type of ALD_REP_2A or ALD_REP_2B"
        print "Something seems wrong in this JobOrder file..."

    ProductListFileName = os.path.join(ListDir,
                                       JobOrderFile.split(".")[1]+".LIST")
else:
    # in this case the LogFile has been read from the commandline
    # (intended for testing purposes only)
    ProductDir = "./"
    ListDir    = ProductDir
    ProductReportFileName = os.path.join(ProductDir,"DefaultProduct.REPORT")
    ProductListFileName = os.path.join(ListDir,"DefaultProduct.LIST")

#  #]
#  #[ set ProductReportFileBaseName and ProductListFileName
ProductReportFileBaseName = \
       os.path.splitext(os.path.split(ProductReportFileName)[1])[0]

print "Current settings for the ReportGenerator:"
print "ProductDir                = ",ProductDir
print "LogFile                   = ",LogFile
print "ListDir                   = ",ListDir
print "ProductListFileName       = ",ProductListFileName
print "ProductReportFileName     = ",ProductReportFileName
print "ProductReportFileBaseName = ",ProductReportFileBaseName
#os._exit(1)
#  #]
#  #[ start a new xml document for the output xml file
if (use_xml_dom_ext):
    doc = minidom.Document()
else:
    doc = MyMinidomDocument()
    
EERoot = doc.createElement("Earth_Explorer_File")
doc.appendChild(EERoot)
#  #]
#  #[ add empty Earth Explorer Headers (FH and VH)
EEheader = doc.createElement("Earth_Explorer_Header")
EERoot.appendChild(EEheader)
Fixedheader = doc.createElement("Fixed_Header")
EEheader.appendChild(Fixedheader)
VariableHeader = doc.createElement("Variable_Header")
EEheader.appendChild(VariableHeader)
if (use_xml_dom_ext):
    # dorit create empty variable header text node to please EE standard
    # JK: this is not needed when using the adapted minidom functions
    VariableHeader.appendChild(doc.createTextNode("             "))
#  #]
#  #[ define and fill the Fixed Header

# define the Fixed Header items
FHfileName        = doc.createElement("File_Name")
FHfileDescription = doc.createElement("File_Description")
FHnotes           = doc.createElement("Notes")
FHmission         = doc.createElement("Mission")
FHfileClass       = doc.createElement("File_Class")
FHfileType        = doc.createElement("File_Type")
FHvalidityPeriod  = doc.createElement("Validity_Period")
FHsource          = doc.createElement("Source")

# append the Fixed Header items
Fixedheader.appendChild(FHfileName)
Fixedheader.appendChild(FHfileDescription)
Fixedheader.appendChild(FHnotes)
Fixedheader.appendChild(FHmission)
Fixedheader.appendChild(FHfileClass)
Fixedheader.appendChild(FHfileType)
Fixedheader.appendChild(FHvalidityPeriod)
Fixedheader.appendChild(FHsource)

# fill the Fixed Header items
DefaultFHfileDescription = L2AorL2B+" Product Report"
DefaultFHnotes           = "room for some notes"
DefaultFHmission         = "Aeolus"
DefaultFHfileClass       = "TEST"
FHfileName.appendChild(doc.createTextNode(ProductReportFileBaseName))
FHfileDescription.appendChild(doc.createTextNode(DefaultFHfileDescription))
FHnotes.appendChild(doc.createTextNode(DefaultFHnotes))
FHmission.appendChild(doc.createTextNode(DefaultFHmission))
FHfileClass.appendChild(doc.createTextNode(DefaultFHfileClass))
FHfileType.appendChild(doc.createTextNode(ProductReportFileType))

# define the Validity_Period items
ValidityStart = doc.createElement("Validity_Start")
ValidityStop  = doc.createElement("Validity_Stop")

# append the Validity_Period items
FHvalidityPeriod.appendChild(ValidityStart)
FHvalidityPeriod.appendChild(ValidityStop)

# fill the Validity_Period items with special values
# that signal begin and end of mission
# Note that this is only allowed in the FixedHeader and only
# for the ValidityStart/Stop tags.
# See Herberts mail of 9-mar-2007
DefaultValidityStart = "UTC=0000-00-00T00:00:00"
DefaultValidityStop  = "UTC=9999-99-99T99:99:99"
ValidityStart.appendChild(doc.createTextNode(DefaultValidityStart))
ValidityStop.appendChild(doc.createTextNode(DefaultValidityStop))

# define the Source items
SourceSystem         = doc.createElement("System")
SourceCreator        = doc.createElement("Creator")
SourceCreatorVersion = doc.createElement("Creator_Version")
SourceCreationDate   = doc.createElement("Creation_Date")

# append the Source items
FHsource.appendChild(SourceSystem)
FHsource.appendChild(SourceCreator)
FHsource.appendChild(SourceCreatorVersion)
FHsource.appendChild(SourceCreationDate)

# fill the Source items
DefaultSourceSystem = "Aeolus "+L2AorL2B
DefaultSourceCreator = "Aeolus "+L2AorL2B+" Python Report Generator"

CreationDateTime = "UTC=%4.4i-%2.2i-%2.2iT%2.2i:%2.2i:%2.2i" % \
                   (Year, Month, Day, Hour, Minute, Second)
SourceSystem.appendChild(doc.createTextNode(DefaultSourceSystem))
SourceCreator.appendChild(doc.createTextNode(DefaultSourceCreator))
SourceCreatorVersion.appendChild(doc.createTextNode(ScriptVersion))
SourceCreationDate.appendChild(doc.createTextNode(CreationDateTime))
#  #]
#  #[ add the Product_Report in a Data block
DataBlock = doc.createElement("Data_Block")
DataBlock.setAttribute("type","xml")
EERoot.appendChild(DataBlock)
ReportRoot = doc.createElement("Product_Report")
DataBlock.appendChild(ReportRoot)
#  #]
#  #[ the actual work

# fill the report filename in the output report
reportFileName = doc.createElement("File_Name")
text = doc.createTextNode(ProductReportFileBaseName)
reportFileName.appendChild(text)
ReportRoot.appendChild(reportFileName)

# create the list of messages
# the count attribute will only be set after we are done
# with the next for loop
ListOfMessages = doc.createElement("List_of_Messages")
ReportRoot.appendChild(ListOfMessages)

file_object_tmp1 = open(ProductReportFileName+".temp1", "w")

n_ok     = 0
n_not_ok = 0
for line in file(LogFile):
    #  #[ parse the log file and convert to xml
    result = LogPattern.match(line)
    if (result):
        n_ok+=1
        #print "n_ok = ",n_ok
        #print result.groups()
        DateTime    = result.groups()[0]
        NodeName    = result.groups()[1]
        ProcName    = result.groups()[2]
        ProcVersion = result.groups()[3]
        ProcID      = result.groups()[4]
        MsgType     = result.groups()[5]
        LogText     = result.groups()[6]
        
        Message = ConstructMessage(doc,DateTime,NodeName,ProcName,ProcVersion,
                                   ProcID,MsgType,LogText)
        # MsgToXml
        #ListOfMessages.appendChild(Message)

        # print to a temporary file and dispose of this
        # message datastruct. This is necessary because otherwise
        # memoryuse will grow beyond reasonable proportions and
        # this script will bring an average size computer on its knees
        # when nr of log messages is in the order of 100.000 or more.

        WriteToXmlFile(Message, file_object_tmp1)

        #Message.delete()
    else:
        n_not_ok+=1
    #  #]

file_object_tmp1.close()        
print "parsed:    %i lines" % n_ok
print "discarded: %i lines" % n_not_ok

# ok, the looping is now done, so we know the nr of logmsgs
NrMsgs ="%i" % n_ok
ListOfMessages.setAttribute("count",NrMsgs)

# write the result to a temp file
file_object_tmp2 = open(ProductReportFileName+".temp2", "w")
WriteToXmlFile(doc, file_object_tmp2)
file_object_tmp2.close()

# combine both temp files and write the results to the report file
file_object = open(ProductReportFileName, "w")
line_count=0
for line in file(ProductReportFileName+".temp2"):
    line_count=line_count+1
    if (line_count <= 28):
        file_object.write(line)
for line in file(ProductReportFileName+".temp1"):
    file_object.write("        "+line)
line_count=0
for line in file(ProductReportFileName+".temp2"):
    line_count=line_count+1
    if (line_count > 28):
        file_object.write(line)
file_object.close()

# remove the 2 temporary files
os.remove(ProductReportFileName+".temp1")
os.remove(ProductReportFileName+".temp2")

# write the report file into the product list file (append it)
file_object = open(ProductListFileName, "a")
file_object.write(os.path.split(ProductReportFileName)[1])
file_object.write("\n")
file_object.close()

#  #]

print "done"
