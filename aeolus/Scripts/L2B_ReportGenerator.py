#!/usr/bin/env python
#  #[ documentation

'''a report generation script written in python'''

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
#   12-Nov-2007 J. de Kloe   bugfix. The script crashed when called with a
#                            relative path in front of the JobOrderFilename
#                            like: ./L2B_ReportGenerator.py ./JobOrder.1.xml
#                            This is taken into account now.
#   20-Nov-2007 J. de Kloe   get the L2B/L2A product filename from the LIST
#                            file, and use this name to construct the report
#                            filename, and fill the validity start/stop times
#   27-Nov-2007 J. de Kloe   added check for the existence of the file
#                            ProductListFileName before trying to read it.
#   17-Dec-2007 J. de Kloe   Implemented File_Class handling and introduced
#                            new RaiseError function
#   19-Feb-2008 J. de Kloe   added namespace attribute in document root
#                            adressed problems reported in L2B SPR 28
#                            moved a lot of code to smaller subroutines
#                            to make it easier to maintain
#   20-Feb-2008 J. de Kloe   removed use of the minicompat module since it
#                            is not necessary, and gives problems for Finn.
#                            added consistency check for TaskVersion
#   26-Feb-2008 J. de Kloe   changed xmlns reference to point to the
#                            Thinlayer Generic Interface Guidelines doc
#   04-Dec-2008 J. de Kloe   added some workarounds to allow old File_Class
#                            definitions for L2A usage only
#   04-Dec-2008 J. de Kloe   added generation of L2C reports
#   10-Dec-2008 J. de Kloe   added IFS_Mode option and change task name
#                            of the L2B report generator from
#                            IPF2B_REP_GEN to IPF2_REP_GEN in order to make
#                            the task name identical for L2A, L2B and L2C stage
#   28-Jan-2009 J. de Kloe   added explicit setting for dst flag in
#                            DecodeStartStopDateTime to prevent trouble for
#                            python 2.2 versions (as Finn has)
#   26-Feb-2015 M. Rennie    Update based on ESRIN requests of AE-IPF-194
#   05-Mar-2015 J. de Kloe   ensure all variables have default values,
#                            even when running without joborder file and
#                            fix mergen of the 2 temp files
#   07-Jul-2015 M. Rennie    Same additional changes requested by AE-IPF-194
#   08-Jul-2015 J. de Kloe   implement insertion of JobOrder as nodes
#                            in stead of using a CDATA section
#   14-Jul-2015 J. de Kloe   ensure python2.6 compatibility
#   18-Aug-2015 J. de Kloe   large clean-up and fix some remaining issues
#   24-Sep-2015 J. de Kloe   fix extraction of output file list from LIST file
#   24-Sep-2015 M. Rennie    Fix for AE-IPF-238 (JobOrder without comment)
#   28-Sep-2015 J. de Kloe   allow for any number of comment nodes next to the
#                            root element node of the xml joborder structure.
#   14-Oct-2015 J. de Kloe   require LIST file to be part of JobOrder
#                            as discussed with AR AE-IPF-244
#   14-Oct-2015 J. de Kloe   refactor the code to follow the pylint conventions
#                            to allow automatic checking by this tool
#   17-Feb-2016 J. de Kloe   adapt to be used as L1B RepGen as well
#   22-Mar-2016 J. de Kloe   adapt to L1B exit codes in case it aborts
#   28-Jun-2016 J. de Kloe   adapt to new requirement: input LOG file must be
#                            allowed to be missing in the JobOrder file.
#   01-Jul-2016 J. de kloe   ensure assumed LOG/LIST files are in the same
#                            dir as JobOrder file, and add (inactive) option
#                            to allow report to be written in a different dir.
#                            (following discussion with Dorit, 1-Jul-2016)
#   31-Jul-2016 J. de Kloe   ensure Date_Time_of_Operation Start/Stop datetime
#                            also includes microseconds
#   11-Oct-2016 J. de Kloe   fix AR 284 (allow absent LIST file,
#                            rounding of Validity_Stop time)
#   11-Oct-2016 J. de Kloe   fix AR 285 (datetime format issue)
#   09-Nov-2016 J. de Kloe   make parameter settings in call of
#                            xml_encode_datetime() explicit
#   09-Nov-2016 J. de Kloe   reshuflle code so main loop is defined in a class,
#                            add some simple internal testcases,
#                            fix occurence value 60 for seconds
#
# General remark:
#         the "#  #[" and "#  #]" marks are used by the folding feature of the
#         emacs editor that I use. If anyone changes this document please
#         leave them in place. If you are not already using emacs
#         you might want to consider starting to use it now, because of
#         this (extremely usefull) folding option (and many other reasons).
#         If you wonder how to install/activate this feature, feel free
#         to contact me.                   Jos de Kloe, 12-Nov-2007
#

#  #]
#  #[ imported modules

from __future__ import print_function
import sys                  # system functions
import os                   # operating system specific functions
import re                   # regular expression functions
import time                 # access to current date and time
import datetime             # combined datetime handling
import math                 # access to math functions like ceil()
import getopt               # parse commandline arguments
from xml.dom import minidom # xml document object model functions
try:
    from xml.parsers.expat import ExpatError # error raised during parse problems
except:
    class ExpatError(Exception):
        pass
#  #]
#  #[ constants

# According to L2B SPR 28 the Creator_Version, to be used when the script
# is run without JobOrder should correspond to the delivery version
# (so 01.33 for the L2B and 02.01? for the L2A) but since ESA should only
# use this script with a JobOrder to start with, this is not very relevant
# and I'll keep a separate version number for this RepGen script for now
# Note that the Task_Version in the JobOrder file should correspond to this
# version number, otherwise a warning will be issued

SCRIPT_VERSION = "00.40" # CheckVersionTag [please leave this tag here]

# some file types
FileType_L2A = "ALD_U_N_2A"
FileType_L2B = "ALD_U_N_2B"
FileType_L2C = "ALD_U_N_2C"
FileType_L0  = "ALD_U_N_0_"
FileType_L1A = "ALD_U_N_1A"
FileType_L1B = "ALD_U_N_1B"

# define the regexp pattern to use for splitting, filtering and
# parsing of the loglines
LOGPATTERN = re.compile(r"""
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
(\S+)                # the hostname (1 or more non-white-space characters)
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
""", re.VERBOSE)

# regular expression used by WriteToXmlFile
TEXT_RE = re.compile(r"""
>               # end of the preceeding start-tag
\n\s+           # a newline optionally followed by whitespace
([^<>\s].*?)    # not <,> or whitespace, followed by text of at least 1
# character, possibly including newlines
\n\s+           # a newline optionally followed by whitespace
</              # start of the following end-tag
""", re.DOTALL + re.VERBOSE)
# re.DOTALL:
# Makes the '.' special character match any character at all, including
# a newline; without this flag, '.' will match anything except a newline.
# re.VERBOSE
# This flag allows you to write regular expressions that look nicer.
# Whitespace within the pattern is ignored.
# TEXT_RE = re.compile('>\n\s+([^<>\s].*?)\n\s+</', re.DOTALL)
#  #]
#  #[ a custom error for use in this script
class RepGenError(Exception):
    '''a custom exception for the report generator'''
    pass

#  #]
#---------- classes and functions -------------
#  #[ subclass some minidom classes to customise thier writexml methods

#     redefine some functions inside xml.dom.minidom to avoid use of the
#     xml.dom.ext module which seems not available on all platforms
#     (for now, do this only in case it is not available)

# subclass Element, to enable changing the writexml function
class MyElement(minidom.Element):
    #  #[
    '''subclass of the minidom.Element class with custom writexml method'''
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
            writer.write(" %s=\"" % a_name)
            try:
                minidom._write_data(writer, attrs[a_name].value)
            except:
                print('ERROR writing attribute: ', a_name,
                      'with value: ', attrs[a_name].value,
                      ' of node: ', self.tagName)
                raise
            writer.write("\"")

        if self.childNodes:
            if self.childNodes[0].nodeType == minidom.Node.TEXT_NODE:
                writer.write(">") # no newline in this case!
            else:
                writer.write(">%s"%(newl))

            #if (self.childNodes[0].nodeType ==
            #    minidom.Node.CDATA_SECTION_NODE):
            #    print "test van Jos: cdata section found !"
            #    print "indent    = ["+indent+"]"
            #    print "addindent = ["+addindent+"]"
            #    print "newl      = ["+newl+"]"
            #    os._exit(1)

            for node in self.childNodes:
                node.writexml(writer, indent+addindent, addindent, newl)

            if self.childNodes[0].nodeType == minidom.Node.TEXT_NODE:
                writer.write("</%s>%s" % (self.tagName, newl)) # no indentation
            else:
                writer.write("%s</%s>%s" % (indent, self.tagName, newl))
        else:
            # for empty elements, use ESA's preferred style <tag></tag>
            #writer.write("></%s>%s"%(self.tagName,newl))
            # for now, replace this by <tag>\n[indent]</tag>
            # to not break any existing tests in the test suite
            writer.write(">%s"%(newl))
            writer.write("%s</%s>%s"%(indent, self.tagName, newl))
    #  #]

# subclass Text, to enable changing the toprettyxml function
class MyText(minidom.Text):
    #  #[
    '''subclass of the minidom.Text class with custom writexml method'''
    # the minidom.Text class seems not to define an init routine, which gives
    # trouble when Finn tries to use this program, so define a dummy one
    def __init__(self):
        # minidom.Text.__init__(self)
        # pass
        self.name = 'undefined'
        self.data = None
    def writexml(self, writer, indent="", addindent="", newl=""):
        # my version has no indent, and no newl
        try:
            minidom._write_data(writer, "%s"%(self.data))
        except:
            print('ERROR writing text value: ', self.data,
                  ' of node: ', self.name)
            raise
        # original was:
        #_write_data(writer, "%s%s%s"%(indent, self.data, newl))
    #  #]

# subclass CDATASection,  to enable changing the writexml function
class MyCDATASection(minidom.CDATASection):
    #  #[
    '''subclass of the minidom.CDATASection class with custom writexml method'''
    # the minidom.CDATASection class is derived from the minidom.Text class
    # which seems not to define an init routine, which gives trouble
    # when Finn tries to use this program, so define a dummy one
    def __init__(self):
        #minidom.CDATASection.__init__(self)
        #pass
        self.data = None
    def writexml(self, writer, indent="", addindent="", newl=""):
        if self.data.find("]]>") >= 0:
            raise ValueError("']]>' not allowed in a CDATA section")
        # this version uses indentation and newlines (the original doesn't)
        writer.write("%s<![CDATA[%s]]>%s" % (indent, self.data, newl))
    #  #]

# subclass Document, to enable changing the writexml function
class MyMinidomDocument(minidom.Document):
    #  #[
    '''subclass of the minidom.Document class'''
    def __init__(self):
        # init the new class by calling init for the parent class
        minidom.Document.__init__(self)
    def createTextNode(self, data):
        # override this function, into using an object of
        # the MyText class, rather than the Text class
        #if (use_minicompat):
        #    if not isinstance(data, StringTypes):
        #        raise TypeError, "node contents must be a string"
        txt = MyText()
        txt.data = data
        txt.ownerDocument = self
        return txt
    def createElement(self, tagName):
        # override this function, into using an object of
        # the MyElement class, rather than the Element class
        elem = MyElement(tagName)
        elem.ownerDocument = self
        return elem
    def createCDATASection(self, data):
        # override this function, into using an object of
        # the MyCDATASection class, rather than the CDATASection class
        #if (use_minicompat):
        #    if not isinstance(data, StringTypes):
        #        raise TypeError, "node contents must be a string"
        cdata = MyCDATASection()
        cdata.data = data
        cdata.ownerDocument = self
        return cdata
    def writexml(self, writer, indent="", addindent="", newl="",
                 encoding=None):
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
    def load(self, uri):
        pass
    def abort(self):
        pass
    def loadXML(self, source):
        pass
    #  #]

#  #]
class TaskInfo:
    #  #[ a class to collect task info
    def __init__(self):
        self.Task_Name    = '[undefined]'
        self.Task_Version = '[undefined]'
        self.Input_Files  = ['[undefined]', ]
        self.Input_Files_and_Types  = []
        self.Output_Files = ['[undefined]', ]
        self.Output_Files_and_Types = []
    #  #]
class task_log:
    #  #[ a class to collect log info for a given task
    def __init__(self):
        self.n_ok = 0
        self.n_not_ok = 0
        # default value if no exit code found:
        self.synthetic_exit_code = 'SUCCESS'
        self.Date_Time_First_Msg = get_missing_datetime()
        self.Date_Time_Last_Msg = get_missing_datetime()
        self.ProcID = '0000000000'
        self.hostname = 'undefined'
        self.NrMsgs_txt = None
        self.doc = MyMinidomDocument()
        self.tmp_filename = ''
        self.NrMsgs_txt = ''
    #  #]
def print_usage():
    #  #[ usage function
    ''' print the expected usage of this script. '''
    script_name = os.path.split(sys.argv[0])[1]
    print("nr. of commandline arguments differs from what was expected")
    print("usage:")
    print("  "+script_name+" JobOrder.xml")
    print("or on an IFS logfile:")
    print("  "+script_name+" JobOrder.xml -IFS_Mode")
    print("or for manual testing:")
    print("  "+script_name+" -l LogFile")
    print("or for manual testing on an IFS file:")
    print("  "+script_name+" -l LogFile -IFS_Mode")
    #  #]
def raise_error(msg):
    #  #[
    '''raise an error and include the current script name in it'''
    script_name = os.path.split(sys.argv[0])[1]
    errtxt = ("ERROR in "+script_name+":\n"+msg+"\n"+
              "Aborting ReportGenerator...")
    raise RepGenError(errtxt)
    #  #]
def get_undefined_datetime():
    #  #[
    '''fill dattime components with undefined strings'''
    year = "[undefined]"
    month = "[undefined]"
    day = "[undefined]"
    hour = "[undefined]"
    minute = "[undefined]"
    second = "[undefined]"
    datetime = (year, month, day, hour, minute, second)
    return datetime
    #  #]
def get_current_datetime():
    #  #[
    '''get the current gmt date-time value'''
    current_datetime_values = time.gmtime()
    current_year = "%4.4i" % current_datetime_values[0]
    current_month = "%2.2i" % current_datetime_values[1]
    current_day = "%2.2i" % current_datetime_values[2]
    current_hour = "%2.2i" % current_datetime_values[3]
    current_minute = "%2.2i" % current_datetime_values[4]
    current_second = "%2.2i" % current_datetime_values[5]
    current_datetime = (current_year, current_month, current_day,
                        current_hour, current_minute, current_second)
    return current_datetime
    #  #]
def get_missing_datetime():
    #  #[
    '''get a datetime object filled with the missing date of 1-1-1970'''
    Year   = "1970"
    Month  = "01"
    Day    = "01"
    Hour   = "00"
    Minute = "00"
    Second = "00"
    missing_datetime = (Year, Month, Day, Hour, Minute, Second)
    return missing_datetime
    #  #]
def decode_start_stop_datetime(start_stop_datetime_str):
    #  #[ takes datetime string from an AE filename
    '''decodes date time information as specified in a product file name'''
    # assume DateTime has a format like:
    # 20071002T000002_20071002T000040 (at least for L2B this is the case)
    # 0123456789012345678901234567890
    # 0         1         2         3
    # Its format is fairly simple:
    #
    # YYYYMMDD.HHMMSS.YYYYMMDD.HHMMSS
    # (validity start/(validity stop)
    #
    # L2A (as well as L1B) use a datetime field like so:
    # 20071010T080005036_005376000
    # 0123456789012345678901234567
    # 0         1         2
    # This gives the start datetime, the duration in ms and an orbit number:
    # Its format is:
    #
    # YYYYMMDD.HHMMSSzzz.uuuuuuuuu
    # (validity start    duration in ms)
    #
    # in which zzz are the milliseconds of the ValidityStart time
    # and uuuuuuuuu is the duration in milliseconds.
    #
    start_year = start_stop_datetime_str[0:4]
    start_month = start_stop_datetime_str[4:6]
    start_day = start_stop_datetime_str[6:8]
    start_hour = start_stop_datetime_str[9:11]
    start_minute = start_stop_datetime_str[11:13]
    start_second = start_stop_datetime_str[13:15]

    if start_stop_datetime_str[15:16] == "_":
        # this is the L2B datetime format
        stop_year = start_stop_datetime_str[16:20]
        stop_month = start_stop_datetime_str[20:22]
        stop_day = start_stop_datetime_str[22:24]
        stop_hour = start_stop_datetime_str[25:27]
        stop_minute = start_stop_datetime_str[27:29]
        stop_second = start_stop_datetime_str[29:31]
    else:
        # this is the L2A/L1B datetime format

        # not used:
        # start_milliseconds = start_stop_datetime_str[15:18]

        duration = start_stop_datetime_str[19:28]
        datetime_format = "%Y%m%dT%H%M%S"
        start_datetime_string = start_stop_datetime_str[0:15]
        # convert the start_datetime_string to pythons internal
        # date-time structure (tuple)
        start_datetime_tuple_tmp = time.strptime(start_datetime_string,
                                                 datetime_format)

        # NOTE: this one defaults to 0 (=no dst) for python 2.2,
        # but to -1 (dst unknown) for python 2.4.
        # This causes all trouble we have had with Finn's installation.
        # Force it to be -1, and the system default will be used
        # for both the mktime and localtime functions.
        #print("start_datetime_tuple_tmp.dst_flag = ",
        #      start_datetime_tuple_tmp[8])

        start_datetime_tuple = (start_datetime_tuple_tmp[0],
                                start_datetime_tuple_tmp[1],
                                start_datetime_tuple_tmp[2],
                                start_datetime_tuple_tmp[3],
                                start_datetime_tuple_tmp[4],
                                start_datetime_tuple_tmp[5],
                                start_datetime_tuple_tmp[6],
                                start_datetime_tuple_tmp[7],
                                -1) # force dst flag for reproducability

        dst_flag = start_datetime_tuple[8]
        #print("StartDateTimeTuple.dst_flag = ",dst_flag)

        # convert to seconds since the Epoch (in local time not gmt/utc!).
        start_datetime_float = time.mktime(start_datetime_tuple)
        # convert to a float in seconds
        duration_float = float(duration)*1.e-3

        # calculate Stop datetime
        stop_datetime_float = start_datetime_float + duration_float

        # no longer needed
        # apply the TZ correction
        #stop_datetime_float -= TZ_Difference

        # round upwards to whole seconds, as agreed for the ValidityStop time
        stop_datetime_float = math.ceil(stop_datetime_float)

        # convert from seconds to pythons internal date-time structure (tuple)
        # again use localtime, since mktime() above did this also.
        stop_datetime_tuple_tmp = time.localtime(stop_datetime_float)
        #print("stop_datetime_tuple_tmp.dst_flag = ",
        #      stop_datetime_tuple_tmp[8])
        stop_datetime_tuple = (stop_datetime_tuple_tmp[0],
                               stop_datetime_tuple_tmp[1],
                               stop_datetime_tuple_tmp[2],
                               stop_datetime_tuple_tmp[3],
                               stop_datetime_tuple_tmp[4],
                               stop_datetime_tuple_tmp[5],
                               stop_datetime_tuple_tmp[6],
                               stop_datetime_tuple_tmp[7],
                               dst_flag) # force dst flag for reproducability

        # convert to a string
        stop_datetime = time.strftime(datetime_format, stop_datetime_tuple)
        #print("stop_datetime_tuple.dst_flag = ",
        #      stop_datetime_tuple_tmp[8])

        stop_year = stop_datetime[0:4]
        stop_month = stop_datetime[4:6]
        stop_day = stop_datetime[6:8]
        stop_hour = stop_datetime[9:11]
        stop_minute = stop_datetime[11:13]
        stop_second = stop_datetime[13:15]

    start_datetime = (start_year, start_month, start_day,
                      start_hour, start_minute, start_second)
    stop_datetime = (stop_year, stop_month, stop_day,
                     stop_hour, stop_minute, stop_second)
    return (start_datetime, stop_datetime)
    #  #]
def encode_start_stop_datetime(start_datetime, stop_datetime):
    #  #[ as used by AE filenames
    '''encodes date time information for use in file name definitions'''
    # always return the L2B format:
    # YYYYMMDD.HHMMSS.YYYYMMDD.HHMMSS
    # 20071002T000002_20071002T000040 (at least for L2B this is the case)
    # (validity start/(validity stop)

    # this just splits the input strings in smaller chuncks
    (start_year, start_month, start_day,
     start_hour, start_minute, start_second) = start_datetime
    (stop_year, stop_month, stop_day,
     stop_hour, stop_minute, stop_second) = stop_datetime

    # convert seconds+microseconds strings to floats
    start_second_float = float(start_second)
    stop_second_float = float(stop_second)

    # convert other stop date time elements to integers
    stop_year_int   = int(stop_year)
    stop_month_int  = int(stop_month)
    stop_day_int    = int(stop_day)
    stop_hour_int   = int(stop_hour)
    stop_minute_int = int(stop_minute)

    # remove microseconds from second string
    # round validity start downwards and validity stop upwards
    start_second_int = int(math.floor(start_second_float))
    stop_second_floor_int = int(math.floor(stop_second_float))
    stop_second_ceil_int = int(math.ceil(stop_second_float))

    # stop seconds need extra care:
    # add the rounded second using timedelta to take possible
    # minute, hour and date jumps into account
    dt_stop_object = datetime.datetime(stop_year_int,
                                       stop_month_int,
                                       stop_day_int,
                                       stop_hour_int,
                                       stop_minute_int,
                                       stop_second_floor_int)
    second_step = stop_second_ceil_int - stop_second_floor_int
    dt_stop_object += datetime.timedelta(seconds=second_step)
    
    start_second = "%02d" % start_second_int
    stop_datetime =  ["%04d" % dt_stop_object.year,
                      "%02d" % dt_stop_object.month,
                      "%02d" % dt_stop_object.day,
                      "%02d" % dt_stop_object.hour,
                      "%02d" % dt_stop_object.minute,
                      "%02d" % dt_stop_object.second]

    # do this once more, but the values should now reflect
    # the upwards rounded seconds
    (stop_year, stop_month, stop_day,
     stop_hour, stop_minute, stop_second) = stop_datetime
    
    start_datetime_str = (start_year+start_month +start_day+"T"+
                          start_hour+start_minute+start_second)
    stop_datetime_str = (stop_year +stop_month  +stop_day+"T"+
                         stop_hour +stop_minute +stop_second)

    start_stop_datetime_str = start_datetime_str+"_"+stop_datetime_str

    return start_stop_datetime_str
    #  #]
def xml_encode_datetime(datetime_in, microseconds=False,
                        include_UTC=True, round_ceil=False):
    #  #[ as used inside xml files
    '''encodes date time information to be used in the FixedHeader'''
    # The Date_Time in the log messages have YET another format ...
    # (but we don't have to handle that one, since we just copy
    #  it fromt he log file)

    datetime_copy = list(datetime_in)
    if not microseconds:
        year   = int(datetime_in[0])
        mont   = int(datetime_in[1])
        day    = int(datetime_in[2])
        hour   = int(datetime_in[3])
        minute = int(datetime_in[4])
        seconds_and_microseconds = float(datetime_in[5])
        seconds = int(math.floor(seconds_and_microseconds))

        dt_object = datetime.datetime(year, mont, day,
                                      hour, minute, seconds)
        if round_ceil:
            rounded_seconds = int(math.ceil(seconds_and_microseconds))
        else:
            rounded_seconds = int(math.floor(seconds_and_microseconds))

        # add the rounded second using timedelta to take possible
        # minute, hour and date jumps into account
        dt_object += datetime.timedelta(seconds=(rounded_seconds-seconds))

        datetime_copy = ["%04d" % dt_object.year,
                         "%02d" % dt_object.month,
                         "%02d" % dt_object.day,
                         "%02d" % dt_object.hour,
                         "%02d" % dt_object.minute,
                         "%02d" % dt_object.second]

    #(year, month, day, hour, minute, second) = datetime_in
    xml_datetime_string = "%s-%s-%sT%s:%s:%s" % tuple(datetime_copy)
    if include_UTC:
        xml_datetime_string = "UTC="+xml_datetime_string

    return xml_datetime_string
    #  #]
def decode_logging_datetime(logging_datetime_str):
    #  #[ takes datetime string from a log message
    '''decodes date time information from a log message'''

    # this may happen if the log file contains no logging lines at all
    # i.e. when logging level is ERROR and no errors occurred...
    if logging_datetime_str is None:
        return get_missing_datetime()
 
    # assume DateTime has a format like:
    # 2015-08-07T16:18:36.000000
    # 01234567890123456789012345
    # 0         1         2
    # YYYY-MM-DD HH:MM:SS.SSSSSS
    #
    year = logging_datetime_str[0:4]
    month = logging_datetime_str[5:7]
    day = logging_datetime_str[8:10]
    hour = logging_datetime_str[11:13]
    minute = logging_datetime_str[14:16]
    #second = logging_datetime_str[17:19]
    second = logging_datetime_str[17:]

    return (year, month, day, hour, minute, second)
    #  #]
def get_joborder_filename_centerpart(joborder_filename):
    #  #[
    '''return center part of Joborder filename (Id), which is expected to
    have the format: Joborder.Id.xml'''
    # the string JobOrderFile variable may contain a path
    # (possibly containing dots) in front of the JobOrder filename.
    # This path needs to be removed
    # first before inspecting the name itself (since the dots inside the
    # filename are used to extract the center string of the JobOrderFileName).
    (JobOrderPath,JobOrderFileName) = os.path.split(joborder_filename)

    JobOrderFileNameParts = JobOrderFileName.split(".")
    if (not (len(JobOrderFileNameParts) == 3)):
        RaiseError("The JobOrder filename is expected to have the format: "+
                   "JobOrder.Id.xml\n"+
                   "The current name: ["+joborder_filename+"] seems different!")

    JobOrderFilenameCenterpart = JobOrderFileName.split(".")[1]
    return JobOrderFilenameCenterpart

    #  #]
def check_input_file(inp_file, txt, allow_absent=False):
    #  #[
    '''perform several checks on input files'''
    # check to see if it exists
    if not os.path.exists(inp_file):
        if allow_absent:
            # nothing more to do
            return
        # if we reach this line, the file is required but missing
        raise_error("could not find "+txt+": "+inp_file+"\n"+
                    "Please make sure this file exists before calling "+
                    "the ReportGenerator.")

    # check to see if it is a proper file
    if not os.path.isfile(inp_file):
        raise_error(txt+": "+inp_file+"\nseems not a regular file!\n"+
                    "Please make sure this file exists and is readable\n"+
                    "before calling the ReportGenerator.")

    # check for proper read permissions
    if not os.access(inp_file, os.R_OK):
        raise_error(txt+": "+inp_file+"\nseems not readable!\n"+
                    "Please make sure this file exists and is readable\n"+
                    "before calling the ReportGenerator.")
    #  #]
def replace_node_instances(node):
    #  #[
    '''replace minidom node instances by custom MyElement nodes'''
    if node.nodeType == minidom.Node.TEXT_NODE:
        new_node = MyText()
        new_node.nodeValue = node.nodeValue
    elif node.nodeType == minidom.Node.ELEMENT_NODE:
        new_node = MyElement(node.tagName)
        # print 'node: ',node.__dict__
        for attr in node._attrs:
            value = node.getAttribute(attr)
            # print 'adding attribute: ', attr,':',value
            new_node.setAttribute(attr, value)
        new_node.localName = node.localName

        for childNode in node.childNodes:
            newChild = replace_node_instances(childNode)
            new_node.appendChild(newChild)
    elif node.nodeType == minidom.Node.COMMENT_NODE:
        new_node = node
    else:
        msg = 'unhandled node type '+str(node.nodeType)
        raise_error(msg)

    return new_node
    #  #]
def remove_blank_nodes(node):
    #  #[
    '''remove blank nodes that are only in the xml structure
    to get a nice indentation for human readers'''
    #inspired on:
    #http://stackoverflow.com/questions/3310614/remove-whitespaces-in-xml-string
    nodesToRemove = []
    nodeToBeStripped = False
    for childNode in node.childNodes:
        if childNode.nodeType == minidom.Node.TEXT_NODE:
            # remove excess whitespace for all fields
            childNode.nodeValue = childNode.nodeValue.strip()
            # remove empty nodes if they contain just whitespace
            if childNode.nodeValue.strip() == '':
                nodesToRemove.append(childNode)
        # only remove empty text nodes if not a leaf node
        # (i.e. a child element exists)
        if childNode.nodeType == minidom.Node.ELEMENT_NODE:
            nodeToBeStripped = True

    # remove flagged text nodes
    if nodeToBeStripped:
        for childNode in nodesToRemove:
            node.removeChild(childNode)

    # recurse if needed
    for childNode in node.childNodes:
        if childNode.nodeType == minidom.Node.ELEMENT_NODE:
            remove_blank_nodes(childNode)
    #  #]
def ParseJobOrder(JobOrderFile):
    #  #[
    '''parse the joborder file'''
    try:
        xml_all = minidom.parse(JobOrderFile)
    except ExpatError:
        raise_error("error while parsing JobOrderFile: "+JobOrderFile+"\n"+
                    "This file seems not to have proper xml formatting!")

    # note: we expect only one real xml child node, but zero or more
    # xml-comment nodes could exists and this still forms a valid xml
    # joborder file.
    # We wish to copy these comment blocks over into the generated report file
    # so they are stored here, and written to file in the main script below.

    # note used:
    #num_children = len(xml_all.childNodes)

    # for debugging in case of new nodes:
    #for node in xml_all.childNodes:
    #    print 'type(node) = ', node.nodeType
    #sys.exit(1)

    # node types: (see help(minidom.Node) for the full list)
    # minidom.Node.ELEMENT_NODE
    # minidom.Node.COMMENT_NODE

    comment_nodes_before = []
    comment_nodes_after = []
    before_actual_xml_content = True

    for node in xml_all.childNodes:
        if node.nodeType == minidom.Node.COMMENT_NODE:
            if before_actual_xml_content:
                comment_nodes_before.append(node)
            else:
                comment_nodes_after.append(node)
        elif node.nodeType == minidom.Node.ELEMENT_NODE:
            xmldoc = node
            before_actual_xml_content = False
        else:
            raise_error("error while parsing JobOrderFile: "+JobOrderFile+"\n"+
                        "Unexpected type of child node.")

    xmldoc = replace_node_instances(xmldoc)
    remove_blank_nodes(xmldoc)
    return comment_nodes_before, xmldoc, comment_nodes_after
    #  #]
def JobOrderExtractConfSettings(xmldoc, L2AorL2BorL2CorL1B):
    #  #[
    '''extract config settings from the joborder file'''
    # there should be only one Ipf_Conf block in a JobOrder,
    # so no need for looping here
    IpfConf = xmldoc.getElementsByTagName('Ipf_Conf')[0]

    JO_ProcessorName = (IpfConf.getElementsByTagName('Processor_Name')[0].
                        firstChild.data)
    jo_version = IpfConf.getElementsByTagName('Version')[0].firstChild.data
    jo_order_type = (IpfConf.getElementsByTagName('Order_Type')[0].
                    firstChild.data)
    jo_test_switch = IpfConf.getElementsByTagName('Test')[0].firstChild.data
    jo_proc_station = (IpfConf.getElementsByTagName('Processing_Station')[0].
                      firstChild.data)

    # a few workarounds, to allow some old type FileClass settings for L2A
    if L2AorL2BorL2CorL1B == "L2A":
        Tmp_OrderType = jo_order_type
        if Tmp_OrderType == 'Systematic':
            jo_order_type = "OPER"
        elif Tmp_OrderType == 'Reprocess':
            jo_order_type = "RPRO"
        elif Tmp_OrderType == 'Backlog_process':
            jo_order_type = "RPRO"

    # a sanity check
    if len(jo_order_type) != 4:
        raise_error("OrderType is wrong: "+jo_order_type)

    return (JO_ProcessorName, jo_version, jo_order_type,
            jo_test_switch, jo_proc_station)
    #  #]
def JobOrderExtract(xmldoc, JobOrderFile, script_version,
                    allow_missing_log_file, allow_different_output_dir):
    #  #[
    '''extract processor details from the joborder file'''
    InputDir = "[undefined]"
    OutputDir = "[undefined]"
    log_file = "[undefined]"
    log_dir = "[undefined]"
    list_file = "[undefined]"
    list_dir = "[undefined]"
    ProductReportFileType = "[undefined]"

    ProcList = xmldoc.getElementsByTagName('Ipf_Proc')
    taskinfo_list = []

    for Proc in ProcList:
        TaskName = Proc.getElementsByTagName('Task_Name')[0].firstChild.data
        TaskVersion = Proc.getElementsByTagName('Task_Version')[0].\
                           firstChild.data

        # print('TaskName = ', TaskName)

        # extract information from the actual processing
        if TaskName not in ['IPF1_REP_GEN', 'IPF2_REP_GEN']:
            taskinfo = TaskInfo()
            #  #[ extract task version
            taskinfo.Task_Name = TaskName
            taskinfo.Task_Version = TaskVersion
            #  #]
            #  #[ extract the input file names
            inputs = Proc.getElementsByTagName('Input')
            Input_Files_and_Types = []
            for input in inputs:
                input_file_val = input.\
                                 getElementsByTagName('File_Name')[0].\
                                 firstChild.data
                input_filename_type = input.\
                                 getElementsByTagName('File_Name_Type')[0].\
                                 firstChild.data
                input_file_type = input.\
                                 getElementsByTagName('File_Type')[0].\
                                 firstChild.data
                Input_Files_and_Types.append([input_file_val,
                                              input_filename_type,
                                              input_file_type])

            taskinfo.Input_Files_and_Types = Input_Files_and_Types
            #  #]
            #  #[ extract the output file names
            # actually, we only implement output type Directory
            # for the outputs, so we can only extract the
            # ProductReportDir here, not the ProductReportFileName
            outputs = Proc.getElementsByTagName('Output')
            Output_Files_and_Types = []
            for output in outputs:
                output_file_val = output.\
                                 getElementsByTagName('File_Name')[0].\
                                 firstChild.data
                output_filename_type = output.\
                                 getElementsByTagName('File_Name_Type')[0].\
                                 firstChild.data
                output_file_type = output.\
                                 getElementsByTagName('File_Type')[0].\
                                 firstChild.data
                
                Output_Files_and_Types.append([output_file_val,
                                               output_filename_type,
                                               output_file_type])
            taskinfo.Output_Files_and_Types = Output_Files_and_Types
            #  #]
            taskinfo_list.append(taskinfo)

        # extract the name of the ProductDir and list_dir
        # and the log_file, ProductReportDir and ListFile
        if TaskName in ['IPF1_REP_GEN', 'IPF2_REP_GEN']:
            #  #[ check the task version number
            if TaskVersion != script_version:
                print("WARNING: RepGen script_version is not equal "+
                      "to TaskVersion")
                print("WARNING: as specified in the JobOrder!")
                print("WARNING: Inconsistent version numbering may "+
                      "indicate that")
                print("WARNING: an outdated RepGen script or")
                print("WARNING: an outdated JobOrder file is being used")
                print("WARNING: TaskVersion   = "+TaskVersion)
                print("WARNING: script_version = "+script_version)
            #  #]
            #  #[ get the log_file and list_file
            inputs = Proc.getElementsByTagName('Input')
            for input in inputs:
                file_type = input.getElementsByTagName('File_Type')[0].\
                            firstChild.data
                file_name_type = input.\
                                 getElementsByTagName('File_Name_Type')[0].\
                                 firstChild.data
                # sanity check
                if file_name_type == "Physical":
                    input_file_and_dir = input.\
                                         getElementsByTagName('File_Name')[0].\
                                         firstChild.data
                    input_dir = os.path.split(input_file_and_dir)[0]
                else:
                    txt = ("Input specification used by ReportGenerator is\n"+
                           "expected to be Physical, but currently it is: ["+
                           file_name_type+"] for file ["+
                           input_file_and_dir+"]\n"+
                           "Sorry, this case is not yet defined")
                    raise_error(txt)

                if file_type == 'LOG':
                    log_file = input_file_and_dir
                    log_dir = input_dir
                if file_type == 'LIST':
                    list_file = input_file_and_dir
                    list_dir = input_dir
            #  #]
            #  #[ get the OutputDir and ProductReportFileType
            OutputList = Proc.getElementsByTagName('Output')
            for Output in OutputList:
                FileType = (Output.getElementsByTagName('File_Type')[0].
                            firstChild.data)
                if FileType in ["ALD_REP_2A", "RP_PRO_2A",
                                "ALD_REP_2B", "ALD_REP_2C",
                                "ALAPRODRPT"]:
                    ProductReportFileType = FileType
                    FileNameType = Output.\
                                   getElementsByTagName('File_Name_Type')[0].\
                                   firstChild.data
                    if FileNameType == "Directory":
                        OutputDir = (Output.
                                     getElementsByTagName('File_Name')[0].
                                     firstChild.data)
                    else:
                        txt = ("Output specification used by ReportGenerator "+
                               "is\nexpected to be Directory, but currently "+
                               "it is: ["+FileNameType+"]\n"+
                               "Sorry, this case is not yet implemented")
                        raise_error(txt)
            #  #]

    InputDir = log_dir

    #  #[ a number of sanity checks

    if allow_missing_log_file:
        if (InputDir == "[undefined]"):
            # the log file is used to derive the InputDir. and since
            # it is allowed now for this one to be missing (for the l1BP)
            # the fallback is to use the path where the JobOrderFile
            # itself is located
            InputDir = os.path.split(JobOrderFile)[0]

    # note that InputDir may be an empty string, if the input gives only
    # a physical filename without any prepending path, so test for this:
    if InputDir == "":
        InputDir = "./"
    if OutputDir == "":
        OutputDir = "./"

    if (InputDir == "[undefined]") or (OutputDir == "[undefined]"):
        txt = ("InputDir or OutputDir to be used by ReportGenerator are\n"+
               "not properly defined in the JobOrder file. \n"+
               "InputDir =["+InputDir +"]\n"+
               "OutputDir=["+OutputDir+"]\n"+
               "for one of the tasks 'IPF2_L1B_L2A' or 'IPF2_REP_GEN'\n"+
               "Something seems wrong in this JobOrder file, please fix it ...")
        raise_error(txt)

    if not allow_different_output_dir:
        if os.path.abspath(InputDir) != os.path.abspath(OutputDir):
            txt = ("InputDir and OutputDir to be used by "+
                   "ReportGenerator differ\n"+
                   "This is not how we expected the ReportGenerator "+
                   "would be used. \n"+
                   "InputDir =["+InputDir +"]\n"+
                   "OutputDir=["+OutputDir+"]\n"+
                   "Something seems wrong in this JobOrder file, "+
                   "please fix it ...")
            raise_error(txt)
    #  #]

    ProductDir = OutputDir

    # if the joborder only contains the IPF2_REP_GEN task, and no other
    # tasks, we need to supply some defaults
    if not taskinfo_list:
        taskinfo_list.append(TaskInfo())
    
    return (ProductDir, list_dir, list_file, log_file,
            taskinfo_list, ProductReportFileType)
    #  #]
def CleanFilelist(filelist):
    #  #[ strip extensions and remove doubles
    '''reformat the list of input or output files to strip it
    from path elements and extensions, and remove doubles if needed'''
    filelist_cleaned = []
    for fname in filelist:
        barename = os.path.split(fname)[1]
        basename = os.path.splitext(barename)[0]
        if not basename in filelist_cleaned:
            filelist_cleaned.append(basename)
    return filelist_cleaned
    #  #]
def ExtractFilesFromListFile(ProductListFileName, Files_and_Types):
    #  #[ get list of processing outputs
    '''This function Extracts input or output files from the list file.

    The list of input files is not always available in the JobOrder.
    For processors consisting of multiple tasks, such as L0->L1A->L1B
    only a directory and a Regexp is defined as input.
    For these cases the input files to be reported in the report
    must be retrieved from the LIST file, combined with the FileType to
    filter the correct products from it.
    The Input_Files_and_Types list contains these directories, Regexp codes
    and filetypes.
    In case the input files are given (type Physical), they are just copied.

    Also the list of output files is not available in the JobOrder (since that
    one only specifies the output directory) but must be retrieved
    from the LIST file, combined with the FileType to filter the
    correct products from it (in case the processing consists of
    multiple stages). The Files_and_Types list contains these
    directories and filetypes.
    '''

    # just copy explicitely mentioned (Physical) files
    # (for more details on possible filename_type values see:
    # ESA-ID-ACS-GS-0001_PDS-IPF-Generic-Interface-Guidelines_Iss_2.2_060802.pdf
    # page 26 (Task Table interface definition)
    # if we allow additional filename_types then we should probably
    # add some test code to assure they are used in the correct way
    # Physical: path/base.ext
    # Stem:     path/base
    # Logical:  base
    # Regexp:   path/R [allowing wildcards etc. in R]
    extracted_files = []
    for fn, filename_type, file_type in Files_and_Types:
        if filename_type == 'Physical':
        #if filename_type in ['Physical', 'Stem', 'Logical', 'Regexp']:
            # print('added', fn)
            extracted_files.append(fn)

    # then extract filenames from the list file according to their types
    file_types = [file_type for fn, filename_type, file_type in Files_and_Types]
    try:
        for fname in open(ProductListFileName):
            for file_type in file_types:
                if file_type in fname:
                    if fname not in extracted_files:
                        # print('added', fname)
                        extracted_files.append(fname.strip())
    except IOError:
        # no LIST file was present, so list of files must remain empty
        pass

    # reformat the list of output files to strip it
    # from path elements and extensions, and remove doubles if needed
    extracted_files = CleanFilelist(extracted_files)

    return extracted_files
    #  #]
def ExtractReportType(ProductListFileName):
    #  #[
    '''extract product report type from joborder file'''
    # init
    L2AorL2BorL2CorL1B = "[undefined]"
    L2AorL2BorL2CorL1B_product = "[undefined]"

    # determine what type of report to create
    # based on the name of this script.
    # Possible names are:
    #     L2A_ReportGenerator.py
    #     L2B_ReportGenerator.py
    #     L2C_ReportGenerator.py

    ScriptPathAndName = sys.argv[0]
    ScriptName = os.path.split(ScriptPathAndName)[1]

    if ScriptName == "L2A_ReportGenerator.py":
        L2AorL2BorL2CorL1B = "L2A"
    elif ScriptName == "L2B_ReportGenerator.py":
        L2AorL2BorL2CorL1B = "L2B"
    elif ScriptName == "L2C_ReportGenerator.py":
        L2AorL2BorL2CorL1B = "L2C"
    elif ScriptName == "L1B_ReportGenerator.py":
        L2AorL2BorL2CorL1B = "L1B"
    else:
        txt = ("Illegal name for the report generator!!!! "+
               "Allowed names are L2A_ReportGenerator.py, "
               "L2B_ReportGenerator.py or L2C_ReportGenerator.py; "+
               "please rename your script copy or "+
               "symbolic name to one of these names before using it...")
        raise_error(txt)

    if os.path.exists(ProductListFileName):
        #  #[
        # try to read the ProductListFile to extract whether an
        # L2A or L2B or L2C or L1B product is listed
        for line in file(ProductListFileName):
            #  #[ try L2A file type
            pos = line.find(FileType_L2A)
            if pos != -1:
                L2AorL2BorL2CorL1B_product = "L2A"
            #  #]
            #  #[ try L2B file type
            pos = line.find(FileType_L2B)
            if pos != -1:
                L2AorL2BorL2CorL1B_product = "L2B"
            #  #]
            #  #[ try L2C file type
            # see remarks for L2B file type
            pos = line.find(FileType_L2C)
            if pos != -1:
                L2AorL2BorL2CorL1B_product = "L2C"
            #  #]
            #  #[ try L1B file type
            # see remarks for L1B file type
            pos = line.find(FileType_L1B)
            if pos != -1:
                L2AorL2BorL2CorL1B_product = "L1B"
            #  #]
        #  #]

    if L2AorL2BorL2CorL1B_product == "[undefined]":
        print("WARNING: this list file: "+ProductListFileName)
        print("WARNING: did not contain any "+L2AorL2BorL2CorL1B+
              " product filenames !!!")
        print("WARNING: either something is wrong with your processor,")
        print("WARNING: or this processing stage did not produce outputs,")
        print("WARNING: or the LIST file could not be found...")
    elif L2AorL2BorL2CorL1B_product != L2AorL2BorL2CorL1B:
        print("WARNING: this list file: "+ProductListFileName)
        print("WARNING: contains "+L2AorL2BorL2CorL1B_product+
              " product filenames !!!")
        print("WARNING: but your report generator was renamed/linked to: "+
              ScriptName)
        print("WARNING: are you sure this is the way you wish to use "+
              "this script???")

    return L2AorL2BorL2CorL1B
    #  #]
def NoLongerUsed_ExtractProductDateTimes(ProductListFileName):
    #  #[
    '''extract product validity start/stop datetimes from
    the product filenames mentioned in the list file'''
    # note that it is a valid possibility to NOT have a LIST file
    # this happens in our test suite, and when testing manually
    # A LIST file is only required in the TLE environment.
    # therefore an existence test is needed before opening the LIST file

    # initialisations
    Product1DateTime = "[undefined]"
    Product2DateTime = "[undefined]"
    StartDateTime = get_undefined_datetime()
    StopDateTime = get_undefined_datetime()

    if os.path.exists(ProductListFileName):
        #  #[
        # try to read the ProductListFile to extract the datetime of the
        # L2A or L2B or L2C or L1B product, which is needed to construct
        # a product report with the same datetime string.
        # (see email 05-04-07 15:33 by Christophe)
        for line in file(ProductListFileName):
            path, fn = os.path.split(line)
            #print "line = ["+line+"]"
            #  #[ try L2A file type
            pos = fn.find(FileType_L2A)
            if pos != -1:
                #print "string contains "+FileType_L2A+"..."
                # expected filename format:
# AE_OPER_ALD_U_N_2A_20071010T080005036_005376000_000123_0001.HDR
# 012345678901234567890123456789012345678901234567890123456789
# 0         1         2         3         4         5
                #print fn[19:47]
                # see remark on multiple files for L2B
                # (does this also apply for L2A?)
                if Product1DateTime == "[undefined]":
                    Product1DateTime = fn[19:47]
                Product2DateTime = fn[19:47]
            #  #]
            #  #[ try L2B file type
            pos = fn.find(FileType_L2B)
            if pos != -1:
                #print "string contains "+FileType_L2B+"..."
                # expected filename format:
# AE_OPER_ALD_U_N_2B_20071002T000002_20071002T000040_0001.HDR
# 012345678901234567890123456789012345678901234567890123456789
# 0         1         2         3         4         5
                #print fn[19:50]
                #
                # additional remark:
                # it is possible for the L2BP to generate 2 product files
                # based on a single L1B input file (in case 2 AMD files are
                # provided that each partially overlap the L1B file)
                # Both product files should be in the product list.
                # To get a proper report start/stop time, take the start of the
                # first file and the stop of the second file.
                # ASSUMPTION is that the product files are in the proper order
                # in the product list file !!!!
                if Product1DateTime == "[undefined]":
                    Product1DateTime = fn[19:50]
                Product2DateTime = fn[19:50]
            #  #]
            #  #[ try L2C file type
            # see remarks for L2B file type
            pos = fn.find(FileType_L2C)
            if pos != -1:
                #print "string contains "+FileType_L2C+"..."
                if Product1DateTime == "[undefined]":
                    Product1DateTime = fn[19:50]
                Product2DateTime = fn[19:50]
            #  #]
            #  #[ try L1B file type
            # see remarks for L1B file type
            pos = fn.find(FileType_L1B)
            if pos != -1:
                #print "string contains "+FileType_L1B+"..."
                # expected filename format:
# AE_OPER_ALD_U_N_1B_20141002T002412059_003384000_039821_0001.HDR
# 012345678901234567890123456789012345678901234567890123456789
# 0         1         2         3         4         5
                if Product1DateTime == "[undefined]":
                    Product1DateTime = fn[19:54]
                Product2DateTime = fn[19:54]
            #  #]
        #  #]
    if Product1DateTime != "[undefined]":
        #  #[
        # get ValidityStartDateTime from the first product
        StartDateTime = decode_start_stop_datetime(Product1DateTime)[0]

        # get ValidityStopDateTime from the last product
        # the second DateTime is always filled, if the first one is filled,
        # so no additional undefined check is needed.
        StopDateTime = decode_start_stop_datetime(Product2DateTime)[1]
        #  #]

    return (StartDateTime, StopDateTime)
    #  #]
def ConstructProductReportFileName(StartDateTime, StopDateTime,
                                   CurrentDateTime,
                                   FileClass, ProductFileType):
    #  #[

    # construct the first part,
    # for example: AE_RPRO_ALD_REP_2B
    ProductReportFileName = "AE_"+FileClass+"_" + ProductFileType

    StartYear = StartDateTime[0]
    if StartYear == "[undefined]":
        # backup method. No L2A or L2B file was found in the
        # ProductList file, so use current date and time to
        # construct the filename for the report
        StartStopDateTimeString = encode_start_stop_datetime(CurrentDateTime,
                                                             CurrentDateTime)
    else:
        StartStopDateTimeString = encode_start_stop_datetime(StartDateTime,
                                                             StopDateTime)

    ProductReportFileName = ProductReportFileName + \
                            "_" + StartStopDateTimeString  + \
                            "_0001.EEF"

    return ProductReportFileName
    #  #]
def construct_message(doc, DateTime, MsgType, LogText):
    #  #[

    # create the Message tag pair
    Message = doc.createElement("Message")

    # create and fill the Date_Time element
    XmlDateTime = doc.createElement("Date_Time") # create the tag
    Message.appendChild(XmlDateTime) # make it a child of Message
    XmlDateTime.appendChild(doc.createTextNode(DateTime)) # fill it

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

    # this toprettyxml uses the writexml functions which have been
    # adapted above

    #file_object.write(node.toprettyxml(indent,newl="\n"))

    # replaced by:
    # borrowed from: http://stackoverflow.com/questions/749796/
    #                pretty-printing-xml-in-python
    #                (comment of Jul 29 '10 at 22:18 by nbolton)
    # unly usefull for python2.6.x or older
    uglyXml = node.toprettyxml(indent, newl="\n")
    prettyXml = TEXT_RE.sub(r'>\g<1></', uglyXml)
    file_object.write(prettyXml)

    # alternative without any indentations or newlines
    #file_object.write(node.toxml())

    #  #]

def convert_logfile_to_partial_xml(log_file, product_dir, IFS_Mode, verbose):
    #  #[ parse the log file and convert to xml
    task_log_list = []
    tl = None
    
    for line in open(log_file):

        if IFS_Mode:
            # the IFS logfiles are exceptional, since the IFS system prepends
            # a string like "  13:" before the actual processor output. We need
            # to remove that string first before interpreting the lines
            colon_pos = line.find(':')
            first_part = line[:colon_pos]
            second_part = line[colon_pos+1:]
            result = LOGPATTERN.match(second_part)
        else:
            result = LOGPATTERN.match(line)

        if result:
            # print("n_ok = ",n_ok)
            # print(result.groups())
            groups = result.groups()
            DateTime = groups[0]
            hostname = groups[1]
            # ProcName = groups[2] # not used
            # ProcVersion = groups[3] # not used
            ProcID = groups[4]
            MsgType = groups[5]
            LogText = groups[6]

            # check if the LogText includes an exit code
            synthetic_exit_code = None
            if re.search('exit code', LogText):
                exit_code_text = LogText.split()[-1].upper()

                # according to section 4.6, page 60,of:
                # ESA-ID-ACS-GS-0001_PDS-IPF-Generic-Interface-Guidelines_Iss_2.2_060802.pdf
                # these exit codes are expected:
                # val=  0     OK
                # val=  1-127 INCOMPLETE [thin layer may proceed with next step]
                # val=128-255 FAILURE
                # [No product generated, thin layer will abort task table]
                #
                # However, according to page 6 of
                # product_reports_format_05032015.pdf
                # (as attached to AE-IPF-194) the synthetic Exit Codes to
                # be used are: SUCCESS, WARNING, ERROR

                if exit_code_text in ['ERROR', 'WARNING', 'SUCCESS',
                                      'FAILURE', 'INCOMPLETE', 'OK']:
                    synthetic_exit_code = exit_code_text
                    # translate to the latest requirement if needed
                    if exit_code_text == 'FAILURE':
                        synthetic_exit_code = 'ERROR'
                    if exit_code_text == 'INCOMPLETE':
                        synthetic_exit_code = 'WARNING'
                    if exit_code_text == 'OK':
                        synthetic_exit_code = 'SUCCESS'
                else:
                    try:
                        exit_code = int(exit_code_text)
                        # for converting the exit code to a synethic exit code
                        # 0 = SUCCESS
                        # 1-127 = WARNING
                        # 128-255 = ERROR
                        
                        if (exit_code >= 128) and (exit_code <= 255):
                            synthetic_exit_code = 'ERROR'
                        elif (exit_code >= 1) and (exit_code <= 127):
                            synthetic_exit_code = 'WARNING'
                        elif exit_code == 0:
                            synthetic_exit_code = 'SUCCESS'
                    except:
                        print("WARNING: exit_code seems [{}]".
                              format(exit_code_text))
                        print("WARNING: but no action has been defined for "+
                              "this string!")
                        print("WARNING: Reporting UNKNOWN exit code.")
                        synthetic_exit_code = 'UNKNOWN'
            if IFS_Mode:
                # another exception for IFS:
                # the number before the colon represents the processor/node
                # on which the processor ran, and we would like to export this
                # information to the report file as well, therefore it is
                # added to the hostname string
                hostname = hostname+"_"+first_part.lstrip()

            # close the current task_log temp file
            if (not tl is None) and (tl.ProcID != ProcID):
                fd.close()
                task_log_list.append(tl)
                
            # open a new task_log class instance to store some results
            if (tl is None) or (tl.ProcID != ProcID):
                tl = task_log()
                tl.ProcID = ProcID
                tl.hostname = hostname

                tl.tmp_filename = os.path.join(product_dir,
                                               "report.temp_"+ProcID)

                fd = open(tl.tmp_filename, "w")
                
            # convert a single log message line to XML
            Message = construct_message(tl.doc, DateTime, MsgType, LogText)

            tl.n_ok += 1
            if tl.n_ok == 1:
                tl.Date_Time_First_Msg = DateTime
            tl.Date_Time_Last_Msg = DateTime

            if not synthetic_exit_code is None:
                tl.synthetic_exit_code = synthetic_exit_code

            # print to a temporary file and dispose of this
            # message datastruct. This is necessary because otherwise
            # memoryuse will grow beyond reasonable proportions and
            # this script will bring an average size computer on its knees
            # when nr of log messages is in the order of 100.000 or more.

            WriteToXmlFile(Message, fd)

            # this is not explicitely needed,
            # the automatic garbage collection will do this for us
            # Message.delete()
        else:
            if tl:
                tl.n_not_ok += 1

    # close the current task_log temp file
    if tl:
        fd.close()
        task_log_list.append(tl)
    else:
        # no tasks found in logfile, add a dummy one
        tl = task_log()
        task_log_list.append(tl)
        
    for tl in task_log_list:
        if verbose:
            print('Task with process id: ', tl.ProcID)
            print("parsed:    %i lines" % tl.n_ok)
            print("discarded: %i lines" % tl.n_not_ok)
            print("tempfile: ", tl.tmp_filename)
        tl.NrMsgs_txt = "%i" % tl.n_ok

        if tl.n_ok > 0:
            # convert Date_Time_First_Msg/Date_Time_Last_Msg to tuple
            # This will return the missing datetime of 1-1-1970 in case
            # the input is None (so if no logging messages are available).
            tl.Date_Time_First_Msg = \
                    decode_logging_datetime(tl.Date_Time_First_Msg)
            tl.Date_Time_Last_Msg = \
                    decode_logging_datetime(tl.Date_Time_Last_Msg)

    return task_log_list
    #  #]

def define_fixed_header(doc, fh_inputs):
    #  #[ define and fill the Fixed Header
    (fh_fname, fh_descr, fh_notes, fh_mission,
     fh_fileclass, fh_filetype, fh_valstart, fh_valstop,
     fh_fversion, fh_system, fh_creator, fh_cr_version,
     fh_cr_datetime) = fh_inputs
    Fixedheader = doc.createElement("Fixed_Header")

    # define the Fixed Header items
    FHfileName = doc.createElement("File_Name")
    FHfileDescription = doc.createElement("File_Description")
    FHnotes = doc.createElement("Notes")
    FHmission = doc.createElement("Mission")
    FHfileClass = doc.createElement("File_Class")
    FHfileType = doc.createElement("File_Type")
    FHvalidityPeriod = doc.createElement("Validity_Period")
    FHfileVersion = doc.createElement("File_Version")
    FHsource = doc.createElement("Source")

    # define the Fixed Header Validity_Period items
    ValidityStart = doc.createElement("Validity_Start")
    ValidityStop = doc.createElement("Validity_Stop")

    # define the Source items
    SourceSystem = doc.createElement("System")
    SourceCreator = doc.createElement("Creator")
    SourceCreatorVersion = doc.createElement("Creator_Version")
    SourceCreationDate = doc.createElement("Creation_Date")

    # append the Fixed Header items
    Fixedheader.appendChild(FHfileName)
    Fixedheader.appendChild(FHfileDescription)
    Fixedheader.appendChild(FHnotes)
    Fixedheader.appendChild(FHmission)
    Fixedheader.appendChild(FHfileClass)
    Fixedheader.appendChild(FHfileType)
    Fixedheader.appendChild(FHvalidityPeriod)
    Fixedheader.appendChild(FHfileVersion)
    Fixedheader.appendChild(FHsource)

    # append the Fixed Header Validity_Period items
    FHvalidityPeriod.appendChild(ValidityStart)
    FHvalidityPeriod.appendChild(ValidityStop)

    # append the Fixed Header Source items
    FHsource.appendChild(SourceSystem)
    FHsource.appendChild(SourceCreator)
    FHsource.appendChild(SourceCreatorVersion)
    FHsource.appendChild(SourceCreationDate)

    # fill the Fixed Header items
    FHfileName.appendChild(doc.createTextNode(fh_fname))
    FHfileDescription.appendChild(doc.createTextNode(fh_descr))
    FHnotes.appendChild(doc.createTextNode(fh_notes))
    FHmission.appendChild(doc.createTextNode(fh_mission))
    FHfileClass.appendChild(doc.createTextNode(fh_fileclass))
    FHfileType.appendChild(doc.createTextNode(fh_filetype))

    # fill the Validity date/time start/stop items
    ValidityStart.appendChild(doc.createTextNode(fh_valstart))
    ValidityStop.appendChild(doc.createTextNode(fh_valstop))

    # fill the file version
    FHfileVersion.appendChild(doc.createTextNode(fh_fversion))

    # fill the Source items
    SourceSystem.appendChild(doc.createTextNode(fh_system))
    SourceCreator.appendChild(doc.createTextNode(fh_creator))
    SourceCreatorVersion.appendChild(doc.createTextNode(fh_cr_version))
    SourceCreationDate.appendChild(doc.createTextNode(fh_cr_datetime))
    return Fixedheader
    #  #]

    #Ipf_Proc = define_ipf_proc(doc, ti, tl)
    #                              

def define_ipf_proc(doc, ti, tl):
    #  #[ define xml for one ipf
    '''define the xml structure for one processor'''

    Ipf_Proc = doc.createElement("Ipf_Proc")

    # create the task name
    task_name = doc.createElement("Task_Name")

    text = doc.createTextNode(ti.Task_Name)
    task_name.appendChild(text)
    Ipf_Proc.appendChild(task_name)

    # create the task version
    task_version = doc.createElement("Task_Version")
    text = doc.createTextNode(ti.Task_Version)
    task_version.appendChild(text)
    Ipf_Proc.appendChild(task_version)

    # create the PIDnode
    PIDnode = doc.createElement("PID")
    text = doc.createTextNode(tl.ProcID)
    PIDnode.appendChild(text)
    Ipf_Proc.appendChild(PIDnode)

    # create the Node name
    # note that this actually is the hostname of the machine
    # that ran the processor, and has nothing todo with the general
    # xml nodename used in this script to handle the xml.
    Node_name = doc.createElement("Node_Name")
    text = doc.createTextNode(tl.hostname)
    Node_name.appendChild(text)
    Ipf_Proc.appendChild(Node_name)

    # date/time of operation
    date_time_of_operation = doc.createElement("Date_Time_of_Operation")
    Ipf_Proc.appendChild(date_time_of_operation)

    # start date/time
    start_date_time = doc.createElement("Start")
    text = doc.createTextNode(xml_encode_datetime(tl.Date_Time_First_Msg,
                                                  microseconds=True,
                                                  include_UTC=False))
    start_date_time.appendChild(text)
    date_time_of_operation.appendChild(start_date_time)

    # stop date/time
    stop_date_time = doc.createElement("Stop")
    # store the last DateTime in from the messages
    text = doc.createTextNode(xml_encode_datetime(tl.Date_Time_Last_Msg,
                                                  microseconds=True,
                                                  include_UTC=False))
    stop_date_time.appendChild(text)
    date_time_of_operation.appendChild(stop_date_time)

    # list of input file names
    list_of_input_file_names = doc.createElement("List_of_Input_File_Names")
    NrInputs = "%i" % len(ti.Input_Files)
    list_of_input_file_names.setAttribute("count", NrInputs)
    Ipf_Proc.appendChild(list_of_input_file_names)

    for file_n in ti.Input_Files:
        file_name_xml = doc.createElement("File_Name")
        text = doc.createTextNode(file_n)
        file_name_xml.appendChild(text)
        list_of_input_file_names.appendChild(file_name_xml)

    # list of output file names
    list_of_output_file_names = doc.createElement("List_of_Output_File_Names")
    NrOutputs = "%i" % len(ti.Output_Files)
    list_of_output_file_names.setAttribute("count", NrOutputs)
    Ipf_Proc.appendChild(list_of_output_file_names)

    for file_n in ti.Output_Files:
        file_name_xml = doc.createElement("File_Name")
        text = doc.createTextNode(file_n)
        file_name_xml.appendChild(text)
        list_of_output_file_names.appendChild(file_name_xml)

    # list of messages
    ListOfMessages = doc.createElement("List_of_Messages")
    Ipf_Proc.appendChild(ListOfMessages)

    # the looping is done in the convert_logfile_to_partial_xml
    # function above, so we know the nr of logmsgs
    ListOfMessages.setAttribute("count", tl.NrMsgs_txt)

    insert_marker = "InsertMarker_"+tl.ProcID
    InsertMarker = doc.createElement(insert_marker)
    ListOfMessages.appendChild(InsertMarker)

    # Synthetic exit code - this should be filled in properly at some point
    SyntheticExitCode = doc.createElement("Synthetic_Exit_Code")
    text = doc.createTextNode(tl.synthetic_exit_code)
    SyntheticExitCode.appendChild(text)
    Ipf_Proc.appendChild(SyntheticExitCode)

    return Ipf_Proc
    #  #]

def usage():
    #  #[ print usage information
    """ a script to parse a logfile and its matching LIST file
    for one of the Aeolus processors (L1B, L2A, L2B, L2C)
    and creates a product report in the required xml format.
    """
    print('Usage: ')
    print(sys.argv[0] + ' [OPTIONS] [JOBORDERFILE]')
    print('')
    print('With [OPTIONS] being one or more of these possibilities:')
    print('-l        <LOGFILE> or')
    print('--logfile <LOGFILE> manually define the logfile to use')
    print('-v or --verbose print a lot of internal information')
    print('-h or --help    display this help text')
    print('-t or --test    run the internal unit tests for this script')
    #  #]

class ReportGenerator:
    def __init__(self):
        #  #[ init instance; set defaults
        
        # Define some switches that control how the program works.
        # These are defined here to have the option to add commandline
        # options for them later.
        # The 1st switch allows the list file to be absent when running
        # the ReportGenerator script. Some fields cannot be filled if
        # this situation occurs.
        # The next 2 switches will allow the log and list files to be missing
        # in the JobOrder input section of the ReportGenerator.
        # If they are missing, their name is derived from the JobOrder file.
        # The 4th switch allows the report to be written in a different dir
        # not equal to the location of the other products.
        # (defined here so it could be turned into a commandline switch
        #  if needed)
        self.allow_absent_list_file = True
        self.allow_missing_list_file = True
        self.allow_missing_log_file = True
        self.allow_different_output_dir = False

        # these are already controlled by commandline options
        self.UseJobOrder = False
        self.JobOrderFile = None
        self.log_file = None
        self.IFS_Mode = False # if True, the script does not read a JobOrder
        self.run_unit_tests = False
        self.verbose = False
        #  #]
    def parse_commandline(self):
        #  #[ commandline handling
        '''parse the commandline inputs'''
        # todo: replace getopt by argparse
        try:
            # command line handling; the ':' and '=' note that the
            # options must have a value following it
            short_options = 'l:vhit'
            long_options = ['logfile=', 'verbose', 'help', 'ifs_mode', 'test']
            (options, other_args) = getopt.getopt(sys.argv[1:],
                                                  short_options, long_options)
        except getopt.GetoptError as err:
            # print help information and exit:
            # this will print something like "option -a not recognized"
            print(str(err))
            usage()
            sys.exit(2)
            
        # print('options = ', options)
        # print('other_args = ', other_args)
        
        for (opt, value) in options:
            if   (opt == '-h') or (opt == '--help'):
                usage()
                sys.exit(0)
            elif (opt == '-v') or (opt == '--verbose'):
                self.verbose = True
            elif (opt == '-i') or (opt == '--ifs_mode'):
                self.IFS_Mode = True
            elif (opt == '-l') or (opt == '--logfile'):
                self.log_file = value
            elif (opt == '-t') or (opt == '--test'):
                self.run_unit_tests = True

        if other_args:
            self.UseJobOrder = True
            self.JobOrderFile = other_args[0]

        # sanity checks
        if (not self.UseJobOrder) and (self.log_file is None):
            if not self.run_unit_tests:
                errtxt = ('Either a JobOrder file or a logfile should be '+
                          ' passed as input to this script.')
                usage()
                raise RepGenError(errtxt)

        if self.UseJobOrder and self.log_file:
            errtxt = ('Either a JobOrder file or a logfile should be '+
                      ' passed as input to this script.')
            usage()
            raise RepGenError(errtxt)

        if self.verbose:
            self.print_settings()
        #  #]
    def print_settings(self):
        #  #[ deisplay current settings
        print('-'*25)
        print('UseJobOrder = ', self.UseJobOrder)
        print('JobOrderFile = ', self.JobOrderFile)
        print('IFS_Mode = ', self.IFS_Mode)
        print('log_file = ', self.log_file)
        print('allow_absent_list_file = ', self.allow_absent_list_file)
        print('allow_missing_list_file = ', self.allow_missing_list_file)
        print('allow_missing_log_file = ', self.allow_missing_log_file)
        print('allow_different_output_dir = ',
              self.allow_different_output_dir)
        print('verbose = ', self.verbose)
        print('-'*25)
        #  #]
    def run(self):
        #  #[ produce the product report
        '''main function to produce the actual report'''


        # initialisations
        script_version = SCRIPT_VERSION
        L2AorL2BorL2CorL1B = "L2B"  # only used in case the script is run
        #                           # without JobOrder

        # this version number now refers to the version of the PDS-IPF-ICD
        # Generic Interface Guidelines document, in which the format of the
        # product report is defined. This way it is generic, and can be used for
        # both L2A and L2B reports without customisation.
        nameSpace = "http://www.esa.int/schemas/ae/Product_Report"
        schema_version = "02.20"
        
        # get the current gmt date-time value
        CurrentDateTime = get_current_datetime()
        
        if self.UseJobOrder:
            #  #[ extract some settings from the JobOrder file
            # do some sanity tests on the input file
            # (existence, read permission etc.)
            check_input_file(self.JobOrderFile, "JobOrderFile")
            
            # parse the xml, and store it, since
            # we need to write the full joborder xml to the report file
            comment_nodes_before, JobOrderNodes, comment_nodes_after = \
                                  ParseJobOrder(self.JobOrderFile)
            
            # remark: the ProductReportFileName field in the Output block of the
            # report generator should actually contain the specification of the
            # output directory where the product report should be written.
            # This setting is returned in product_dir.
            # Therefore the result is stored in the dummy variable
            # DummyProductReportFileName is not used at the moment
            (product_dir, list_dir, list_file, self.log_file, taskinfo_list,
             ProductReportFileType) = JobOrderExtract(JobOrderNodes,
                                                      self.JobOrderFile,
                                                      script_version,
                                                      self.allow_missing_log_file,
                                                      self.allow_different_output_dir)
            # taskinfo_list contains:
            #   Task_Names, Task_Versions,
            #   Input_Files, Input_Files_and_Types,
            #   Output_Files, Output_Files_and_Types,
            
            # extract the listname from the joborder input file list
            ProductListFileName = list_file

            if not self.allow_missing_log_file:
                if self.log_file == "[undefined]":
                    raise_error("Sorry, could not find any LOG file in "+
                                "the JobOrder file:"+self.JobOrderFile+"\n"+
                                "Something seems wrong in this JobOrder file, "+\
                                "please fix it ...")
            #  #]
        else:
            #  #[ assume some default values
            product_dir = "./"
            list_dir = product_dir
            # log_file is expected to be given on the commandline for this case
            ProductReportFileType = 'ALD_REP_L2B'
            taskinfo_list = [TaskInfo(), ]
            ProductListFileName = os.path.join(list_dir, "DefaultProduct.LIST")
            #  #]

        if self.JobOrderFile is None:
            # assume current dir.
            # this happens when we do a test run without joborder input file
            # using the -l option to feed it directly with a logfile
            # (needed for the L2C processor [is this still true?])
            JobOrderFile_path='./'
        else:
            JobOrderFile_path, jo_name = os.path.split(self.JobOrderFile)
            if JobOrderFile_path=='':
                JobOrderFile_path='./'
    
        if self.allow_missing_list_file:
            # allow the list file to be missing as input for the report
            # generation task in the JobOrder file
            if ProductListFileName == '[undefined]':
                if self.verbose:
                    print('Assuming name of JobOrder file can be used to')
                    print('construct the name of the LIST file ...')

                # list_dir = product_dir
                list_dir = JobOrderFile_path
                # this one is constructed using the name of the JobOrder file,
                JobOrderFilenameCenterpart = \
                             get_joborder_filename_centerpart(self.JobOrderFile)
                ProductListFileName = os.path.join(list_dir,
                             JobOrderFilenameCenterpart+".LIST")  

        if self.allow_missing_log_file:
            if self.log_file == "[undefined]":
                if self.verbose:
                    print('Assuming name of JobOrder file can be used to')
                    print('construct the name of the LOG file ...')

                # list_dir = product_dir
                log_dir = JobOrderFile_path
                # log_dir = product_dir
                # this one is constructed using the name of the JobOrder file,
                JobOrderFilenameCenterpart = \
                        get_joborder_filename_centerpart(self.JobOrderFile)
                self.log_file = os.path.join(log_dir,
                                   JobOrderFilenameCenterpart+".INTERNALLOG")  

        if self.UseJobOrder:
            # find out what type of product report we have to make
            L2AorL2BorL2CorL1B = ExtractReportType(ProductListFileName)

        # now use the output filetypes as defined in the joborder for each task
        # to parse the LIST file, and get the list of output files for each task
        if self.verbose:
            print('-'*50)
        for ti in taskinfo_list:
            # these next 2 calls will return an empty list
            # if the LIST file is not available
            Output_Files = ExtractFilesFromListFile(ProductListFileName,
                                                    ti.Output_Files_and_Types)

            Input_Files = ExtractFilesFromListFile(ProductListFileName,
                                                   ti.Input_Files_and_Types)

            # ensure outputs are not listed as input
            for ofn in Output_Files:
                if ofn in Input_Files:
                    Input_Files.remove(ofn)

            ti.Output_Files = Output_Files
            ti.Input_Files = Input_Files

            if self.verbose:
                print('ti.Task_Name = ', ti.Task_Name)
                print('Input_Files = ')
                for fn in Input_Files:
                    print('               ', fn)
                print('Output_Files = ')
                for fn in Output_Files:
                    print('               ', fn)
                print('-'*50)

        if self.verbose:
            # at this point we should have values for:
            print('-'*25)
            print("product_dir            = ", product_dir)
            print("list_dir               = ", list_dir)
            print("ProductReportFileType  = ", ProductReportFileType)
            print("log_file               = ", self.log_file)
            for ti in taskinfo_list:
                print('taskinfo.Task_Name    = ', ti.Task_Name)
                print('taskinfo.Task_Version = ', ti.Task_Version)
                print('taskinfo.Input_Files  = ')
                for fn in ti.Input_Files:
                    print('==>'+fn)
                # print('taskinfo.Output_Files_and_Types = ')
                # for fn_ft in ti.Output_Files_and_Types:
                #    print('==>'+str(fn_ft))
                print('taskinfo.Output_Files = ')
                for fn in ti.Output_Files:
                    print('==>'+str(fn))
            print("ProductListFileName    = ", ProductListFileName)
            print('-'*25)

        # do some sanity tests on the input file (existence, read permission etc.)
        check_input_file(self.log_file, "log file")
        if self.UseJobOrder:
            # without a joborder file (i.e. when manually passing
            # a logfile to this script) the list file is not used
            check_input_file(ProductListFileName, "list file",
                             allow_absent=self.allow_absent_list_file)

        # create the list of messages, and extract some values from them
        task_log_list = \
                      convert_logfile_to_partial_xml(self.log_file, product_dir,
                                                     self.IFS_Mode, self.verbose)

        if task_log_list:
            Overall_Date_Time_First_Msg = task_log_list[0].Date_Time_First_Msg
            Overall_Date_Time_Last_Msg = task_log_list[-1].Date_Time_Last_Msg
        else:
            # this may happen if the log file is empty
            Overall_Date_Time_First_Msg = get_undefined_datetime()
            Overall_Date_Time_Last_Msg = get_undefined_datetime()

        if self.verbose:
            # at this point we should have values for:
            print('-'*25)
            print('Overall_Date_Time_First_Msg = ', Overall_Date_Time_First_Msg)
            print('Overall_Date_Time_Last_Msg  = ', Overall_Date_Time_Last_Msg)
            print('-'*25)

        if self.UseJobOrder:
            #  #[ process joborder contents
            (JO_ProcessorName, jo_version, jo_order_type,
             jo_test_switch, jo_proc_station) = \
             JobOrderExtractConfSettings(JobOrderNodes, L2AorL2BorL2CorL1B)

            if jo_test_switch.lower() == "true":
                FileClass = "TEST"
            else:
                FileClass = jo_order_type.upper()

            if False:
                # the old way was to extract start/stop datetime codes
                # from the product filename as specified in the list file,
                # i.e. they were based on the data datetime, not on the
                # actual running datetime of the processor operation.
                (StartDateTime, StopDateTime) = \
                                ExtractProductDateTimes(ProductListFileName)

                ProductReportFileName = \
                       ConstructProductReportFileName(StartDateTime,
                                                      StopDateTime,
                                                      CurrentDateTime,
                                                      FileClass,
                                                      ProductReportFileType)
            else:
                # New way of filling FH file name, according to
                # AE-IPF-194, 06/03/2015 i.e. use start/stop time of processor
                # execution to fill datetime of operation
                ProductReportFileName = \
                       ConstructProductReportFileName(Overall_Date_Time_First_Msg,
                                                      Overall_Date_Time_Last_Msg,
                                                      CurrentDateTime,
                                                      FileClass,
                                                      ProductReportFileType)
            #  #]
        else:
            #  #[ in this case the log_file has been read from the commandline
            # (intended for testing purposes only)
            ProductReportFileName = "DefaultProduct.REPORT"
            
            # define some JobOrder (JO) items that we need
            JO_ProcessorName = "[undefined]" # <IPF_Conf><Processor_Name>
            jo_version = "[undefined]" # <IPF_Conf><Version>
            jo_order_type = "[undefined]" # <IPF_Conf><OrderType>
            jo_test_switch = "[undefined]" # <IPF_Conf><Test>
            jo_proc_station = "[undefined]" # <IPF_Conf><Processing_Station>
            
            # other items that need to get a default value
            FileClass = "TEST"
            # StartDateTime = get_undefined_datetime()
            # StopDateTime = get_undefined_datetime()
            #  #]

        # remove the extension to get the base name
        ProductReportFileBaseName = os.path.splitext(ProductReportFileName)[0]

        # combine the constructed Product Report name with the product_dir
        ProductReportFileName = os.path.join(product_dir, ProductReportFileName)

        if self.verbose:
            # at this point we should have values for:
            print('-'*25)
            print("ProductReportFileName = ", ProductReportFileName)
            print("ProductReportFileBaseName = ", ProductReportFileBaseName)
            print("JO_ProcessorName = ", JO_ProcessorName)
            print("jo_version = ", jo_version)
            print("jo_order_type = ", jo_order_type)
            print("jo_test_switch = ", jo_test_switch)
            print("jo_proc_station = ", jo_proc_station)
            print("FileClass = ", FileClass)
            # print("StartDateTime = ", StartDateTime)
            # print("StopDateTime = ", StopDateTime)
            print('-'*25)

        #  #[ collect FH inputs
        # ProductReportFileBaseName was defined above

        ScriptName = os.path.split(sys.argv[0])[1]
        
        if self.UseJobOrder:
            FHfileDescriptionValue = JO_ProcessorName+" Processor Product Report"
        else:
            FHfileDescriptionValue = "L2B Processor Product Report"

        FHnotesValue = ("This product report was generated by the script: "+
                        ScriptName+", version nr: "+script_version)
        DefaultFHmission = "Aeolus"
        FHfileClassValue = FileClass

        # ProductReportFileType was defined above

        # Validity period should be the same as operation period
        # fill the Validity_Period items with special values
        # that signal begin and end of mission
        # Note that this is only allowed in the FixedHeader and only
        # for the ValidityStart/Stop tags.
        # See Herberts mail of 9-mar-2007
        DefaultValidityStart = "UTC=0000-00-00T00:00:00"
        DefaultValidityStop = "UTC=9999-99-99T99:99:99"

        undefined_datetime = get_undefined_datetime()
        missing_datetime = get_missing_datetime()
        if Overall_Date_Time_First_Msg in [undefined_datetime, missing_datetime]:
            ValidityStartString = DefaultValidityStart
            ValidityStopString = DefaultValidityStop
        else:
            ValidityStartString = xml_encode_datetime(Overall_Date_Time_First_Msg,
                                                      microseconds=False,
                                                      include_UTC=True,
                                                      round_ceil=False)
            ValidityStopString = xml_encode_datetime(Overall_Date_Time_Last_Msg,
                                                     microseconds=False,
                                                     include_UTC=True,
                                                     round_ceil=True)

        ProductReportFileVersion = "0001"

        SourceSystemValue = jo_proc_station

        # TaskName = "IPF2_REP_GEN"
        SourceCreatorValue = JO_ProcessorName #+"/"+TaskName
        if jo_version == "[undefined]":
            SourceCreatorVersionValue = script_version
        else:
            SourceCreatorVersionValue = jo_version

        CreationDateTime = xml_encode_datetime(CurrentDateTime,
                                               microseconds=False,
                                               include_UTC=True,
                                               round_ceil=False)

        fh_inputs = (ProductReportFileBaseName, FHfileDescriptionValue,
                     FHnotesValue, DefaultFHmission, FHfileClassValue,
                     ProductReportFileType, ValidityStartString,
                     ValidityStopString, ProductReportFileVersion,
                     SourceSystemValue, SourceCreatorValue,
                     SourceCreatorVersionValue, CreationDateTime)
        #  #]

        print("Current settings for the ReportGenerator:")
        print("product_dir               = ", product_dir)
        print("log_file                  = ", self.log_file)
        print("list_dir                  = ", list_dir)
        print("ProductListFileName       = ", ProductListFileName)
        print("ProductReportFileName     = ", ProductReportFileName)
        print("ProductReportFileBaseName = ", ProductReportFileBaseName)
        print("L2AorL2BorL2CorL1B        = ", L2AorL2BorL2CorL1B)

        #  #[ start a new xml document for the output xml file
        doc = MyMinidomDocument()

        EERoot = doc.createElement("Earth_Explorer_File")
        doc.appendChild(EERoot)

        EERoot.setAttribute("schemaversion", schema_version)
        EERoot.setAttribute("xmlns", nameSpace)
        #  #]
        #  #[ add Earth Explorer Headers (FH and empty VH)
        EEheader = doc.createElement("Earth_Explorer_Header")
        EERoot.appendChild(EEheader)

        Fixedheader = define_fixed_header(doc, fh_inputs)
        EEheader.appendChild(Fixedheader)

        VariableHeader = doc.createElement("Variable_Header")
        EEheader.appendChild(VariableHeader)
        #  #]
        #  #[ add the Product_Report in a Data block
        DataBlock = doc.createElement("Data_Block")
        DataBlock.setAttribute("type", "xml")
        EERoot.appendChild(DataBlock)
        ReportRoot = doc.createElement("Product_Report")
        DataBlock.appendChild(ReportRoot)
        #  #]
        #  #[ write the data block, but without the actual log messages

        # fill the Processor name in the output report
        reportProcessorName = doc.createElement("Processor_Name")
        if self.UseJobOrder:
            text = doc.createTextNode(JO_ProcessorName)
        else:
            text = doc.createTextNode('DefaultProduct')
        reportProcessorName.appendChild(text)
        ReportRoot.appendChild(reportProcessorName)

        # fill the Processor version in the output report
        reportProcessorVersion = doc.createElement("Processor_Version")
        text = doc.createTextNode(jo_version)
        reportProcessorVersion.appendChild(text)
        ReportRoot.appendChild(reportProcessorVersion)

        # create the list of IPF processors
        ListOfIPFprocs = doc.createElement("List_of_Ipf_Procs")

        count = len(task_log_list)
        ListOfIPFprocs.setAttribute("count", str(count))
        ReportRoot.appendChild(ListOfIPFprocs)

        if self.verbose:
            print('-'*25)

        # loop over all tasks
        for ti, tl in zip(taskinfo_list, task_log_list):

            if self.verbose:
                # at this point we should have values for:
                print('ProcID = ', tl.ProcID)
                print('hostname = ', tl.hostname)
                print('Date_Time_First_Msg = ', tl.Date_Time_First_Msg)
                print('Date_Time_Last_Msg  = ', tl.Date_Time_Last_Msg)
                print('NrMsgs_txt = ', tl.NrMsgs_txt)
                print('synthetic_exit_code = ', tl.synthetic_exit_code)
                print('-'*25)

            Ipf_Proc = define_ipf_proc(doc, ti, tl)
            ListOfIPFprocs.appendChild(Ipf_Proc)

        # Copy of the JobOrder
        DumpJobOrder = doc.createElement("Job_Order")
        ReportRoot.appendChild(DumpJobOrder)
        if self.UseJobOrder:
            # comment_nodes and JobOrderNodes have been read above
            for CommentNode in comment_nodes_before:
                DumpJobOrder.appendChild(CommentNode)
            DumpJobOrder.appendChild(JobOrderNodes)
            for CommentNode in comment_nodes_after:
                DumpJobOrder.appendChild(CommentNode)
        else:
            JobOrderDump = "[no joborder available]"
            DumpJobOrder.appendChild(doc.createCDATASection(JobOrderDump))

        # write the result to a temp file
        file_temp_2 = product_dir+"report.temp2"
        file_object_tmp2 = open(file_temp_2, "w")
        WriteToXmlFile(doc, file_object_tmp2)
        file_object_tmp2.close()
        #  #]
        #  #[ combine the temp files into the result report file

        # insert_marker = "InsertMarker_"+tl.ProcID
    
        # combine both temp files and write the results to the report file
        file_object = open(ProductReportFileName, "w")
        for line_count, line in enumerate(file(file_temp_2)):
            if '/InsertMarker_' in line:
                continue # just skip these lines
            if 'InsertMarker_' in line:
                # insert temp file for this task
                ProcID = line.split('_')[1].replace('>','').strip()
                for tl in task_log_list:
                    if tl.ProcID == ProcID:
                        # tmp_filename may be missing in case of a logfile
                        # that has no logmessages at all (this is possible
                        # for log level ERROR in case no error occurs...)
                        if tl.tmp_filename:
                            tmp_fd = open(tl.tmp_filename)
                            for line in tmp_fd:
                                file_object.write("            "+line)
                            tmp_fd.close()
            else:
                file_object.write(line)

        file_object.close()

        # remove the temporary files
        for tl in task_log_list:
            if tl.tmp_filename:
                os.remove(tl.tmp_filename)
        os.remove(file_temp_2)

        # write the report file into the product list file (append it)
        file_object = open(ProductListFileName, "a")
        file_object.write(os.path.split(ProductReportFileName)[1])
        file_object.write("\n")
        file_object.close()
        #  #]

        #  #]

def run_tests():
    #  #[ define and run internal unittests
    print('running unit tests ...')
    import unittest   # import the unittest functionality
    from StringIO import StringIO
    
    class CheckDatetimeHandling(unittest.TestCase):
        def test_decode(self):
            #  #[ decode a log datetime string
            logging_datetime_str = '1999-12-31T23:59:59.789000'
            dt = decode_logging_datetime(logging_datetime_str)
            expected_result = ('1999','12','31','23','59','59.789000')
            self.assertEqual(dt, expected_result)
            #  #]
        def test_encode_floor(self):
            #  #[ xml encode a datetime string using floor second rounding
            logging_datetime_str = '1999-12-31T23:59:59.789000'
            dt = decode_logging_datetime(logging_datetime_str)
            xml_dt = xml_encode_datetime(dt,
                                         microseconds=False,
                                         include_UTC=True,
                                         round_ceil=False)
            expected_result = 'UTC=1999-12-31T23:59:59'
            self.assertEqual(xml_dt, expected_result)
            #  #]
        def test_encode_ceil(self):
            #  #[ xml encode a datetime string using ceil second rounding
            logging_datetime_str = '1999-12-31T23:59:59.789000'
            dt = decode_logging_datetime(logging_datetime_str)
            xml_dt = xml_encode_datetime(dt,
                                         microseconds=False,
                                         include_UTC=True,
                                         round_ceil=True)
            expected_result = 'UTC=2000-01-01T00:00:00'
            self.assertEqual(xml_dt, expected_result)
            #  #]
        def test_encode_report_filename(self):
            #  #[ check date time handling in file name encoding
            logging_start_datetime_str = '1999-12-31T23:54:32.100000'
            logging_stop_datetime_str = '1999-12-31T23:59:59.789000'

            # this still includes microseconds
            dt_start = decode_logging_datetime(logging_start_datetime_str)
            dt_stop = decode_logging_datetime(logging_stop_datetime_str)
            dt_current = get_current_datetime()
            rep_fn = ConstructProductReportFileName(dt_start, dt_stop,
                                                    dt_current,
                                                    FileClass='TEST',
                                                    ProductFileType='ALD_REP_L2B')
            expected_rep_fn = 'AE_TEST_ALD_REP_L2B_19991231T235432_20000101T000000_0001.EEF'
            self.assertEqual(rep_fn, expected_rep_fn)
            #  #]

    #  #[ run the defined tests/test classes
    # since unittest.main() does its own option parsing
    # this call does not work properly
    # unittest.main()

    testclasses = [CheckDatetimeHandling,]
    suites = [unittest.TestLoader().loadTestsFromTestCase(testclass)
              for testclass in testclasses]
    alltests = unittest.TestSuite(suites)
    fd = StringIO()
    runner = unittest.TextTestRunner(stream=fd)
                                     #verbosity=0)
    test_result = runner.run(alltests)
    #print('test_res = ', test_result)
    #print('test_res.testsRun = ', test_result.testsRun)
    #print('test_res.errors   = ', test_result.errors  )
    #print('test_res.failures = ', test_result.failures)
    test_success = test_result.wasSuccessful()
    if not test_success:
        print('test_success = ', test_success)
        print('buffered stderr: ', fd.getvalue())
    
    # run only one test case
    #suite = unittest.TestSuite()
    #suite.addTest(CheckDatetimeHandling("test_encode_ceil"))
    #runner = unittest.TextTestRunner()
    #runner.run(suite)
    #  #]

    #  #]

#---------- main program ----------------------
if __name__ == '__main__':
    rep_gen = ReportGenerator()
    rep_gen.parse_commandline()
    if rep_gen.run_unit_tests:
        run_tests()
    else:
        rep_gen.run()
    print("done")
