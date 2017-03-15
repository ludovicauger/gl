#!/usr/bin/env python
#  #[ documentation
"""
unit tests for Validate.py and EE_DataTypes.xsd

Written by: Jos de Kloe, KNMI

Modifications:
J. de Kloe  26-Apr-2007 initial version
J. de Kloe  27-Apr-2007 added L2B/L2C_SPH, FH, MPH tests
J. de Kloe  29-Apr-2007 added L2B_HDR test
J. de Kloe  14-May-2007 added L2B_AUX_PAR test
J. de Kloe  16-May-2007 added L2B_HDR_SplittedSchema.xml test
J. de Kloe  23-Jan-2008 removed test for splitted schema
J. de Kloe  22-Sep-2008 added new tests for data types with unit
J. de Kloe  11-Dec-2008 added some more tests with units
J. de Kloe  27-Jan-2010 added some more FAdoxy tests
J. de Kloe  24-Mar-2010 added CheckFAdoxy_PixelIndex_GHz tests
J. de Kloe  25-May-2011 added new tests for new datatypes
J. de Kloe  09-Mar-2015 added AuxCal tests
J. de Kloe  13-Jul-2016 update to AUX_RBC fileformat v3.2
"""
#  #]
#  #[ modules used
from Validate import *  # imports the Validate* functions
from minixsv import *   # imports XsvalError
import unittest
#  #]

#  #[ 39 test classes for each Earth Explorer datatype defining 139 tests
class CheckDateTime(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
# empty DateTime's are now allowed, and are used as missing indicator
#    def testDateTimeEmpty(self):
#        XmlTxt = "<DateTimeTest "+self.XmlNs+"></DateTimeTest>"
#        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testDateTimeInvalid(self):
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "UTC=2007-Apr-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "UTC=2007-04-26T19:41:37.4</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "UTC=2007=Apr-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "2007-04-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "UTC=2007-04-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testDateTimeOK(self):
        XmlTxt = "<DateTimeTest "+self.XmlNs+">"+\
                 "UTC=2007-04-26T19:41:37.000000</DateTimeTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckString(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testStringEmpty(self):
        XmlTxt = "<StringTest "+self.XmlNs+"></StringTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testStringOk(self):
        XmlTxt = "<StringTest "+self.XmlNs+">"+\
                 "This is a text string</StringTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<StringTest "+self.XmlNs+""">This is a text string
        containing multiple lines</StringTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckStringOrEmpty(unittest.TestCase):
    #  #[ 1 test
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testStringOrEmpty(self):
        XmlTxt = "<StringOrEmptyTest "+self.XmlNs+"></StringOrEmptyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<StringOrEmptyTest "+self.XmlNs+">"+\
                 "This is a text string</StringOrEmptyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<StringOrEmptyTest "+self.XmlNs+""">This is a text string
        containing multiple lines</StringOrEmptyTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckEnum(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testEnumEmpty(self):
        XmlTxt = "<EnumTest "+self.XmlNs+"></EnumTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testEnumOk(self):
        XmlTxt = "<EnumTest "+self.XmlNs+">N</EnumTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckBoolean(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testBooleanEmpty(self):
        XmlTxt = "<BooleanTest "+self.XmlNs+"></BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanInvalid(self):
        XmlTxt = "<BooleanTest "+self.XmlNs+">"+\
                 "its simply not True</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanWrongCase(self):
        XmlTxt = "<BooleanTest "+self.XmlNs+">fAlse</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<BooleanTest "+self.XmlNs+">falsE</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        # allow this for now, since AUX_RBC v3.2 uses it
        #XmlTxt = "<BooleanTest "+self.XmlNs+">FALSE</BooleanTest>"
        #self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanOk(self):
        XmlTxt = "<BooleanTest "+self.XmlNs+">False</BooleanTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<BooleanTest "+self.XmlNs+">True</BooleanTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAuc(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAucTooSmall(self):
        XmlTxt = "<IntAucTest "+self.XmlNs+">-1</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucTooLarge(self):
        XmlTxt = "<IntAucTest "+self.XmlNs+">256</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucNaN(self):
        XmlTxt = "<IntAucTest "+self.XmlNs+">abc</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucEmpty(self):
        XmlTxt = "<IntAucTest "+self.XmlNs+"></IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucOk(self):
        XmlTxt = "<IntAucTest "+self.XmlNs+">0</IntAucTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAucTest "+self.XmlNs+">255</IntAucTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAucTest "+self.XmlNs+">+005</IntAucTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAc(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAcTooSmall(self):
        XmlTxt = "<IntAcTest "+self.XmlNs+">-129</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcTooLarge(self):
        XmlTxt = "<IntAcTest "+self.XmlNs+">128</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcNaN(self):
        XmlTxt = "<IntAcTest "+self.XmlNs+">abc</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcEmpty(self):
        XmlTxt = "<IntAcTest "+self.XmlNs+"></IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcOk(self):
        XmlTxt = "<IntAcTest "+self.XmlNs+">-128</IntAcTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAcTest "+self.XmlNs+">+127</IntAcTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAus(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAusTooSmall(self):
        XmlTxt = "<IntAusTest "+self.XmlNs+">-1</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusTooLarge(self):
        XmlTxt = "<IntAusTest "+self.XmlNs+">65536</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusNaN(self):
        XmlTxt = "<IntAusTest "+self.XmlNs+">abc</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusEmpty(self):
        XmlTxt = "<IntAusTest "+self.XmlNs+"></IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusOk(self):
        XmlTxt = "<IntAusTest "+self.XmlNs+">+0</IntAusTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAusTest "+self.XmlNs+">+12345</IntAusTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAusTest "+self.XmlNs+">+65535</IntAusTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAs(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAsTooSmall(self):
        XmlTxt = "<IntAsTest "+self.XmlNs+">-32769</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsTooLarge(self):
        XmlTxt = "<IntAsTest "+self.XmlNs+">32768</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsNaN(self):
        XmlTxt = "<IntAsTest "+self.XmlNs+">abc</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsEmpty(self):
        XmlTxt = "<IntAsTest "+self.XmlNs+"></IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsOk(self):
        XmlTxt = "<IntAsTest "+self.XmlNs+">-32768</IntAsTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAsTest "+self.XmlNs+">+32767</IntAsTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAul(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAulTooSmall(self):
        XmlTxt = "<IntAulTest "+self.XmlNs+">-1</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulTooLarge(self):
        XmlTxt = "<IntAulTest "+self.XmlNs+">4294967296</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulNaN(self):
        XmlTxt = "<IntAulTest "+self.XmlNs+">abc</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulEmpty(self):
        XmlTxt = "<IntAulTest "+self.XmlNs+"></IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulOk(self):
        XmlTxt = "<IntAulTest "+self.XmlNs+">0</IntAulTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAulTest "+self.XmlNs+">+4294967295</IntAulTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAl(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAlTooSmall(self):
        XmlTxt = "<IntAlTest "+self.XmlNs+">-2147483649</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlTooLarge(self):
        XmlTxt = "<IntAlTest "+self.XmlNs+">+2147483648</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlNaN(self):
        XmlTxt = "<IntAlTest "+self.XmlNs+">a1b2c3</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlEmpty(self):
        XmlTxt = "<IntAlTest "+self.XmlNs+"></IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlOk(self):
        XmlTxt = "<IntAlTest "+self.XmlNs+">-2147483648</IntAlTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAlTest "+self.XmlNs+">+2147483647</IntAlTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAd(unittest.TestCase):
    #  #[ 5 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAdTooSmall(self):
        XmlTxt = "<IntAdTest "+self.XmlNs+">-9223372036854775809</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdTooLarge(self):
        XmlTxt = "<IntAdTest "+self.XmlNs+">+9223372036854775808</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdNaN(self):
        XmlTxt = "<IntAdTest "+self.XmlNs+">a1b2c3</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdEmpty(self):
        XmlTxt = "<IntAdTest "+self.XmlNs+"></IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdOk(self):
        XmlTxt = "<IntAdTest "+self.XmlNs+">-9223372036854775808</IntAdTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAdTest "+self.XmlNs+">+9223372036854775807</IntAdTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy(unittest.TestCase):
    #  #[ 8 tests (1 disabled for now, depending on a bugfix in minixsv)
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    #
    # remark:
    # for fortran for 8 byte reals the limits are:
    #  r8: huge        1.7976931348623157E+308
    #  r8: tiny        2.2250738585072014E-308
    # (symmetric around zero)

    # the range check for reals seems not yet implemented in pyxsval
    #def testFAdoxyTooSmall(self):
    #    # this is probably just rounded to zero, and I don't know
    #    # any way to test for this, so this raises no error
    #    #XmlTxt = "<FAdoxyTest>1.0e-309</FAdoxyTest>"
    #    #XmlTxt = "<FAdoxyTest>-1.0e+309</FAdoxyTest>"
    #    XmlTxt = "<FAdoxyTest>-1.0e+409</FAdoxyTest>"
    #    self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)

    # the range check for reals seems not yet implemented in pyxsval
    #def testFAdoxyTooLarge(self):
    #    #XmlTxt = "<FAdoxyTest>2.0e+309</FAdoxyTest>"
    #    XmlTxt = "<FAdoxyTest>2.0e+409</FAdoxyTest>"
    #    self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    
    # this check is not possible, because the fractionDigits property
    # seems not allowd for double or float types??? I dont have a clue why ....
    #def testFAdoxyTooManyDigits(self):
    #   XmlTxt = "<FAdoxyTest>1.123456789012345678901234567890e-5</FAdoxyTest>"
    #   self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)

    def testFAdoxyNaN(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">1.234ea34</FAdoxyTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxyEmpty(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+"></FAdoxyTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxyNotNumeric(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">abc</FAdoxyTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)        
    def testFAdoxyOk(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">2.0e-308</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">1.7e+308</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    def testFAdoxyNoDot(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">123</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
    def testFAdoxyLeadingDot(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">.123</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
    def testFAdoxyMiddelDot(self):
        XmlTxt = "<FAdoxyTest "+self.XmlNs+">1.23</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
    def testFAdoxyTrailingDot(self):
        # WARNING:
        # the minixsv python module that we use for schema checking seems to 
        # have a bug regarding checking of doubles (in version 0.9.0).
        # Numbers with trailing dot are not recognised as a valid number
        # and generate an error like this:
        #     minixsv.xsvalErrorHandler.XsvalError: 
        #     ERROR: test_double.xml: line 8: Value of u'z' (u'1.')
        #     is not a double value!
        # I have emailed a bug-report to the minixsv developer on 27-Jan-2010
        # on this issue.

        # for this reason this test is disabled for now
        pass
        
        #XmlTxt = "<FAdoxyTest "+self.XmlNs+">123.</FAdoxyTest>"
        #ValidateXmlString(XmlTxt,self.SchemaFile)        
    #  #]
class CheckSpare(unittest.TestCase):
    #  #[ 3 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testSpareEmpty(self):
        XmlTxt = "<SpareTest "+self.XmlNs+"></SpareTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # according to CC empty spare elements are allowed,
        # so this should not generate any errors
        #self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testSpareHasText(self):
        XmlTxt = "<SpareTest "+self.XmlNs+">some text</SpareTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucOk(self):
        XmlTxt = "<SpareTest "+self.XmlNs+">              </SpareTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<SpareTest "+self.XmlNs+">"+\
                 "            \n       </SpareTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<SpareTest "+self.XmlNs+""">
                    </SpareTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]

class CheckIntAus_PixelLevel(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAus_PixelLevel_missing_unit(self):
        XmlTxt = "<IntAusTest_PixelLevel "+self.XmlNs+">0</IntAusTest_PixelLevel>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAus_PixelLevel_Ok(self):
        XmlTxt = "<IntAusTest_PixelLevel unit='PixelLevel' "+self.XmlNs+">0</IntAusTest_PixelLevel>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAs_PixelLevel(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAs_PixelLevel_missing_unit(self):
        XmlTxt = "<IntAsTest_PixelLevel "+self.XmlNs+">0</IntAsTest_PixelLevel>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAs_PixelLevel_Ok(self):
        XmlTxt = "<IntAsTest_PixelLevel unit='PixelLevel' "+self.XmlNs+">0</IntAsTest_PixelLevel>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAul_s(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAul_s_missing_unit(self):
        XmlTxt = "<IntAulTest_s "+self.XmlNs+">0</IntAulTest_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAul_s_Ok(self):
        XmlTxt = "<IntAulTest_s unit='s' "+self.XmlNs+">0</IntAulTest_s>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAul_km(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAul_km_missing_unit(self):
        XmlTxt = "<IntAulTest_km "+self.XmlNs+">0</IntAulTest_km>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAul_km_Ok(self):
        XmlTxt = "<IntAulTest_km unit='km' "+self.XmlNs+">0</IntAulTest_km>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAul_a_u(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAul_a_u_missing_unit(self):
        XmlTxt = "<IntAulTest_a_u "+self.XmlNs+">0</IntAulTest_a_u>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAul_a_u_wrong_case_unit(self):
        XmlTxt = "<IntAulTest_a_u unit='a.u.' "+self.XmlNs+">0</IntAulTest_a_u>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAul_a_u_Ok(self):
        XmlTxt = "<IntAulTest_a_u unit='A.U.' "+self.XmlNs+">0</IntAulTest_a_u>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAl_bytes(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAl_bytes_missing_unit(self):
        XmlTxt = "<IntAlTest_bytes "+self.XmlNs+">0</IntAlTest_bytes>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAl_bytes_Ok(self):
        XmlTxt = "<IntAlTest_bytes unit='bytes' "+self.XmlNs+">0</IntAlTest_bytes>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAl_DegN(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAl_DegN_missing_unit(self):
        XmlTxt = "<IntAlTest_DegN "+self.XmlNs+">0</IntAlTest_DegN>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAl_DegN_Ok(self):
        XmlTxt = "<IntAlTest_DegN unit='10-6DegN' "+self.XmlNs+">0</IntAlTest_DegN>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAl_DegE(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAl_DegE_missing_unit(self):
        XmlTxt = "<IntAlTest_DegE "+self.XmlNs+">0</IntAlTest_DegE>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAl_DegE_Ok(self):
        XmlTxt = "<IntAlTest_DegE unit='10-6DegE' "+self.XmlNs+">0</IntAlTest_DegE>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAd_bytes(unittest.TestCase):
    #  #[ 2 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    def testIntAd_bytes_missing_unit(self):
        XmlTxt = "<IntAdTest_bytes "+self.XmlNs+">0</IntAdTest_bytes>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAd_bytes_Ok(self):
        XmlTxt = "<IntAdTest_bytes unit='bytes' "+self.XmlNs+">0</IntAdTest_bytes>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]

class CheckFAdoxy_GHz(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "GigaHertz"
    def testFAdoxy_GHz_missing_unit(self):
        XmlTxt = "<FAdoxyTest_GHz "+self.XmlNs+">1.0</FAdoxyTest_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_GHz_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_GHz unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_GHz_missing_value(self):
        XmlTxt = "<FAdoxyTest_GHz unit='GHz' "+self.XmlNs+"></FAdoxyTest_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_GHz_Ok(self):
        XmlTxt = "<FAdoxyTest_GHz unit='GHz' "+self.XmlNs+">1.234</FAdoxyTest_GHz>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_m(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "m"
    def testFAdoxy_m_missing_unit(self):
        XmlTxt = "<FAdoxyTest_m "+self.XmlNs+">1.0</FAdoxyTest_m>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_m unit='GigaHertz' "+self.XmlNs+">1.0</FAdoxyTest_m>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_missing_value(self):
        XmlTxt = "<FAdoxyTest_m unit='m' "+self.XmlNs+"></FAdoxyTest_m>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_Ok(self):
        XmlTxt = "<FAdoxyTest_m unit='m' "+self.XmlNs+">1.234</FAdoxyTest_m>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_s(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "s"
    def testFAdoxy_s_missing_unit(self):
        XmlTxt = "<FAdoxyTest_s "+self.XmlNs+">1.0</FAdoxyTest_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_s_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_s unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_s_missing_value(self):
        XmlTxt = "<FAdoxyTest_s unit='s' "+self.XmlNs+"></FAdoxyTest_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_s_Ok(self):
        XmlTxt = "<FAdoxyTest_s unit='s' "+self.XmlNs+">1.234</FAdoxyTest_s>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_km(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "km"
    def testFAdoxy_km_missing_unit(self):
        XmlTxt = "<FAdoxyTest_km "+self.XmlNs+">1.0</FAdoxyTest_km>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_km_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_km unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_km>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_km_missing_value(self):
        XmlTxt = "<FAdoxyTest_km unit='km' "+self.XmlNs+"></FAdoxyTest_km>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_km_Ok(self):
        XmlTxt = "<FAdoxyTest_km unit='km' "+self.XmlNs+">1.234</FAdoxyTest_km>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_mJ(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "mJ"
    def testFAdoxy_mJ_missing_unit(self):
        XmlTxt = "<FAdoxyTest_mJ "+self.XmlNs+">1.0</FAdoxyTest_mJ>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_mJ_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_mJ unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_mJ>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_mJ_missing_value(self):
        XmlTxt = "<FAdoxyTest_mJ unit='mJ' "+self.XmlNs+"></FAdoxyTest_mJ>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_mJ_Ok(self):
        XmlTxt = "<FAdoxyTest_mJ unit='mJ' "+self.XmlNs+">1.234</FAdoxyTest_mJ>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_Pa(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "Pa"
    def testFAdoxy_Pa_missing_unit(self):
        XmlTxt = "<FAdoxyTest_Pa "+self.XmlNs+">1.0</FAdoxyTest_Pa>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_Pa_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_Pa unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_Pa>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_Pa_missing_value(self):
        XmlTxt = "<FAdoxyTest_Pa unit='Pa' "+self.XmlNs+"></FAdoxyTest_Pa>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_Pa_Ok(self):
        XmlTxt = "<FAdoxyTest_Pa unit='Pa' "+self.XmlNs+">1.234</FAdoxyTest_Pa>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_K(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "K"
    def testFAdoxy_K_missing_unit(self):
        XmlTxt = "<FAdoxyTest_K "+self.XmlNs+">1.0</FAdoxyTest_K>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_K_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_K unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_K>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_K_missing_value(self):
        XmlTxt = "<FAdoxyTest_K unit='K' "+self.XmlNs+"></FAdoxyTest_K>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_K_Ok(self):
        XmlTxt = "<FAdoxyTest_K unit='K' "+self.XmlNs+">1.234</FAdoxyTest_K>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_PixelIndex(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "PixelIndex"
    def testFAdoxy_PixelIndex_missing_unit(self):
        XmlTxt = "<FAdoxyTest_PixelIndex "+self.XmlNs+">1.0</FAdoxyTest_PixelIndex>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_PixelIndex unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_PixelIndex>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_missing_value(self):
        XmlTxt = "<FAdoxyTest_PixelIndex unit='PixelIndex' "+self.XmlNs+"></FAdoxyTest_PixelIndex>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_Ok(self):
        XmlTxt = "<FAdoxyTest_PixelIndex unit='PixelIndex' "+self.XmlNs+">1.234</FAdoxyTest_PixelIndex>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_PixelIndex_GHz(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "PixelIndex/GHz"
    def testFAdoxy_PixelIndex_missing_unit(self):
        XmlTxt = "<FAdoxyTest_PixelIndex_GHz "+self.XmlNs+">1.0</FAdoxyTest_PixelIndex_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_PixelIndex_GHz unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_PixelIndex_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_missing_value(self):
        XmlTxt = "<FAdoxyTest_PixelIndex_GHz unit='PixelIndex/GHz' "+self.XmlNs+"></FAdoxyTest_PixelIndex_GHz>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_PixelIndex_Ok(self):
        XmlTxt = "<FAdoxyTest_PixelIndex_GHz unit='PixelIndex/GHz' "+self.XmlNs+">1.234</FAdoxyTest_PixelIndex_GHz>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_ACCD_Pixel(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "ACCD Pixel"
    def testFAdoxy_ACCD_Pixel_missing_unit(self):
        XmlTxt = "<FAdoxyTest_ACCD_Pixel "+self.XmlNs+">1.0</FAdoxyTest_ACCD_Pixel>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_Pixel_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_ACCD_Pixel unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_ACCD_Pixel>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_Pixel_missing_value(self):
        XmlTxt = "<FAdoxyTest_ACCD_Pixel unit='ACCD pixel' "+self.XmlNs+"></FAdoxyTest_ACCD_Pixel>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_Pixel_Ok(self):
        XmlTxt = "<FAdoxyTest_ACCD_Pixel unit='ACCD pixel' "+self.XmlNs+">1.234</FAdoxyTest_ACCD_Pixel>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_ACCD_counts(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "ACCD counts"
    def testFAdoxy_ACCD_counts_missing_unit(self):
        XmlTxt = "<FAdoxyTest_ACCD_counts "+self.XmlNs+">1.0</FAdoxyTest_ACCD_counts>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_counts_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_ACCD_counts unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_ACCD_counts>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_counts_missing_value(self):
        XmlTxt = "<FAdoxyTest_ACCD_counts unit='ACCD counts' "+self.XmlNs+"></FAdoxyTest_ACCD_counts>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_ACCD_counts_Ok(self):
        XmlTxt = "<FAdoxyTest_ACCD_counts unit='ACCD counts' "+self.XmlNs+">1.234</FAdoxyTest_ACCD_counts>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_m_1(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "m_1"
    def testFAdoxy_m_1_missing_unit(self):
        XmlTxt = "<FAdoxyTest_m_1 "+self.XmlNs+">1.0</FAdoxyTest_m_1>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_1_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_m_1 unit='m/s' "+self.XmlNs+">1.0</FAdoxyTest_m_1>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_1_missing_value(self):
        XmlTxt = "<FAdoxyTest_m_1 unit='m-1' "+self.XmlNs+"></FAdoxyTest_m_1>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_1_Ok(self):
        XmlTxt = "<FAdoxyTest_m_1 unit='m-1' "+self.XmlNs+">1.234</FAdoxyTest_m_1>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_m_s(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "m_s"
    def testFAdoxy_m_s_missing_unit(self):
        XmlTxt = "<FAdoxyTest_m_s "+self.XmlNs+">1.0</FAdoxyTest_m_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_s_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_m_s unit='Pa' "+self.XmlNs+">1.0</FAdoxyTest_m_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_s_missing_value(self):
        XmlTxt = "<FAdoxyTest_m_s unit='m/s' "+self.XmlNs+"></FAdoxyTest_m_s>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_m_s_Ok(self):
        XmlTxt = "<FAdoxyTest_m_s unit='m/s' "+self.XmlNs+">1.234</FAdoxyTest_m_s>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_a_u(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "A.U."
    def testFAdoxy_a_u_missing_unit(self):
        XmlTxt = "<FAdoxyTest_a_u "+self.XmlNs+">1.0</FAdoxyTest_a_u>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_a_u_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_a_u unit='Pa' "+self.XmlNs+">1.0</FAdoxyTest_a_u>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_a_u_missing_value(self):
        XmlTxt = "<FAdoxyTest_a_u unit='A.U.' "+self.XmlNs+"></FAdoxyTest_a_u>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_a_u_Ok(self):
        XmlTxt = "<FAdoxyTest_a_u unit='A.U.' "+self.XmlNs+">1.234</FAdoxyTest_a_u>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_deg(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "deg"
    def testFAdoxy_deg_missing_unit(self):
        XmlTxt = "<FAdoxyTest_deg "+self.XmlNs+">1.0</FAdoxyTest_deg>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_deg_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_deg unit='Pa' "+self.XmlNs+">1.0</FAdoxyTest_deg>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_deg_missing_value(self):
        XmlTxt = "<FAdoxyTest_deg unit='deg' "+self.XmlNs+"></FAdoxyTest_deg>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_deg_Ok(self):
        XmlTxt = "<FAdoxyTest_deg unit='deg' "+self.XmlNs+">1.234</FAdoxyTest_deg>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy_degrees(unittest.TestCase):
    #  #[ 4 tests
    SchemaFile = "Test_EE_DataTypes.xsd"    
    XmlNs = "xmlns=\"http://www.esa.int/schemas/ae/TestEEdataTypes\""
    # this extended type equals type FAdoxy, but requires the presence
    # of an attribute named "unit" with value "deg"
    def testFAdoxy_degrees_missing_unit(self):
        XmlTxt = "<FAdoxyTest_degrees "+self.XmlNs+">1.0</FAdoxyTest_degrees>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_degrees_wrong_unit(self):
        XmlTxt = "<FAdoxyTest_degrees unit='Pa' "+self.XmlNs+">1.0</FAdoxyTest_degrees>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_degrees_missing_value(self):
        XmlTxt = "<FAdoxyTest_degrees unit='degrees' "+self.XmlNs+"></FAdoxyTest_degrees>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxy_degrees_Ok(self):
        XmlTxt = "<FAdoxyTest_degrees unit='degrees' "+self.XmlNs+">1.234</FAdoxyTest_degrees>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
#  #]

# tests for xsd files
class CheckXsdFiles(unittest.TestCase):
    #  #[ 19 tests

    # note that the name MUST start with the 4 characters "test"
    # otherwise the unittest system will not recognise the test
    # note also that the docstring provided after each def is used
    # as name for the test when the result is printed to tstdout
    def testValidateEE_DataTypes(self):
        """testing ValidateFile('EE_DataTypes.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "EE_DataTypes.xsd"
        ValidateFile(TestXsdFile)
    def testValidateTest_EE_DataTypes(self):
        """testing ValidateFile('Test_EE_DataTypes.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "Test_EE_DataTypes.xsd"
        ValidateFile(TestXsdFile)
    def testValidateFixedHeader(self):
        """testing ValidateFile('FixedHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "FixedHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidateMainProductHeader(self):
        """testing ValidateFile('MainProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "MainProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidateDataSetDescriptor(self):
        """testing ValidateFile('DataSetDescriptor.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "DataSetDescriptor.xsd"
        ValidateFile(TestXsdFile)
    def testValidateL2B_SpecificProductHeader(self):
        """testing ValidateFile('L2B_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "L2B_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidateL2C_SpecificProductHeader(self):
        """testing ValidateFile('L2C_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "L2C_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidateL2B_HDR(self):
        """testing ValidateFile('L2B_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "L2B_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidateL2C_HDR(self):
        """testing ValidateFile('L2C_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "L2C_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidateL2B_AUX_PAR(self):
        """testing ValidateFile('L2B_AUX_PAR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "L2B_AUX_PAR.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_CLM_SpecificProductHeader(self):
        """testing ValidateFile('AUX_CLM_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_CLM_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_CLM_HDR(self):
        """testing ValidateFile('AUX_CLM_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_CLM_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_CAL_SpecificProductHeader(self):
        """testing ValidateFile('AUX_CAL_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_CAL_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_CAL_HDR(self):
        """testing ValidateFile('AUX_CAL_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_CAL_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_MET_SpecificProductHeader(self):
        """testing ValidateFile('AUX_MET_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_MET_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_MET_HDR(self):
        """testing ValidateFile('AUX_MET_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_MET_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_RBC_SpecificProductHeader(self):
        """testing ValidateFile('AUX_RBC_SpecificProductHeader.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_RBC_SpecificProductHeader.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_AUX_RBC_HDR(self):
        """testing ValidateFile('AUX_RBC_HDR.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "AUX_RBC_HDR.xsd"
        ValidateFile(TestXsdFile)
    def testValidate_PROD_REPORT(self):
        """testing ValidateFile('PROD_REPORT.xsd') """
        # no errors should occur when validating this file
        TestXsdFile = "PROD_REPORT.xsd"
        ValidateFile(TestXsdFile)
    #  #]

# tests for xml files
class CheckXmlFiles(unittest.TestCase):
    #  #[ 37 tests
    def testValidateTest_EE_DataTypes(self):
        """testing ValidateFile('Test_EE_DataTypes.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "Test_EE_DataTypes.xml"
        ValidateFile(TestXmlFile)
    def testValidateFixedHeader(self):
        """testing ValidateFile('FixedHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "FixedHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidateFixedHeader_invalid(self):
        """testing ValidateFile('FixedHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "FixedHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateFixedHeader_WrongSchemaRef(self):
        """testing ValidateFile('FixedHeader_WrongSchemaReference.xml') """
        # this file should raise an IOError
        TestXmlFile = "FixedHeader_WrongSchemaReference.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateMainProductHeader(self):
        """testing ValidateFile('MainProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "MainProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidateMainProductHeader_invalid(self):
        """testing ValidateFile('MainProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "MainProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateDataSetDescriptor(self):
        """testing ValidateFile('DataSetDescriptor.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "DataSetDescriptor.xml"
        ValidateFile(TestXmlFile)
    def testValidateDataSetDescriptor_invalid(self):
        """testing ValidateFile('DataSetDescriptor_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "DataSetDescriptor_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateL2B_SpecificProductHeader(self):
        """testing ValidateFile('L2B_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2B_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidateL2B_SpecificProductHeader_invalid(self):
        """testing ValidateFile('L2B_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "L2B_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateL2C_SpecificProductHeader(self):
        """testing ValidateFile('L2C_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2C_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidateL2C_SpecificProductHeader_invalid(self):
        """testing ValidateFile('L2C_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "L2C_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateL2B_HDR(self):
        """testing ValidateFile('L2B_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2B_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidateL2B_HDR_invalid(self):
        """testing ValidateFile('L2B_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "L2B_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
# this is an experiment, in using multiple namespaces in a single
# xml file, which should call mutliple schemas
#    def testValidateL2B_HDR_Splitted(self):
#        """testing ValidateFile('L2B_HDR_SplittedSchema.xml') """
#        # no errors should occur when validating this file
#        TestXmlFile = "L2B_HDR_SplittedSchema.xml"
#        ValidateFile(TestXmlFile)
    def testValidateL2C_HDR(self):
        """testing ValidateFile('L2C_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2C_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidateL2C_HDR_invalid(self):
        """testing ValidateFile('L2C_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "L2C_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidateL2B_AUX_PAR(self):
        """testing ValidateFile('L2B_AUX_PAR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2B_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidateL2B_AUX_PAR_invalid(self):
        """testing ValidateFile('L2B_AUX_PAR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "L2B_AUX_PAR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_MET_SPH(self):
        """testing ValidateFile('AUX_MET_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_MET_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_MET_SPH_invalid(self):
        """testing ValidateFile('AUX_MET_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_MET_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_MET(self):
        """testing ValidateFile('AUX_MET_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_MET_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_MET_HDR_invalid(self):
        """testing ValidateFile('AUX_MET_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_MET_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_RBC_SPH(self):
        """testing ValidateFile('AUX_RBC_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_RBC_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_RBC_SPH_invalid(self):
        """testing ValidateFile('AUX_RBC_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_RBC_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_RBC(self):
        """testing ValidateFile('AUX_RBC_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_RBC_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_RBC_HDR_invalid(self):
        """testing ValidateFile('AUX_RBC_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_RBC_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_CLM_SPH(self):
        """testing ValidateFile('AUX_CLM_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_CLM_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_CLM_SPH_invalid(self):
        """testing ValidateFile('AUX_CLM_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_CLM_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_CLM(self):
        """testing ValidateFile('AUX_CLM_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_CLM_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_CLM_HDR_invalid(self):
        """testing ValidateFile('AUX_CLM_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_CLM_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_CAL_SPH(self):
        """testing ValidateFile('AUX_CAL_SpecificProductHeader.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_CAL_SpecificProductHeader.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_CAL_SPH_invalid(self):
        """testing ValidateFile('AUX_CAL_SpecificProductHeader_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_CAL_SpecificProductHeader_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_AUX_CAL(self):
        """testing ValidateFile('AUX_CAL_HDR.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "AUX_CAL_HDR.xml"
        ValidateFile(TestXmlFile)
    def testValidate_AUX_CAL_HDR_invalid(self):
        """testing ValidateFile('AUX_CAL_HDR_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "AUX_CAL_HDR_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    def testValidate_PROD_REPORT(self):
        """testing ValidateFile('PROD_REPORT.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "PROD_REPORT.xml"
        ValidateFile(TestXmlFile)
    def testValidate_PROD_REPORT_invalid(self):
        """testing ValidateFile('PROD_REPORT_invalid.xml') """
        # this file should raise several errors
        TestXmlFile = "PROD_REPORT_invalid.xml"
        self.assertRaises(XsvalError,ValidateFile,TestXmlFile)
    #  #]

if __name__ == "__main__":
    #  #[ execute the tests

    # this just runs all tests
    print "Running unit tests:"
    # 181 defined at the moment, running them
    # takes ... seconds running time on my laptop
    # and    34 seconds running time on my KNMI workstation
    #unittest.main()

    #if (unittest.wasSuccessful()):
    #    print "testjos: all seems ok"
    #else:
    #    print "testjos: some errors occurred..."
    
    #
    # This is how to run some of the tests separately:
    #
    import TestValidate, unittest
    # load all tests of all classes at once
    suite = unittest.TestLoader().loadTestsFromModule(TestValidate)

    # load just a single class of tests
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckDateTime)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckString)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckStringOrEmpty)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckEnum)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckBoolean)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAuc)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAc)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAus)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAs)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAul)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAl)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAd)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckSpare)
    
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAus_PixelLevel)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAs_PixelLevel)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAul_s)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAul_km)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAl_bytes)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckIntAd_bytes)

    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_GigaHertz)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_m)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_s)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_km)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_mJ)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_Pa)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_K)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_PixelIndex)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_PixelIndex_GHz)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_m_1)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckFAdoxy_m_s)
    
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckXsdFiles)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.CheckXmlFiles)
    #suite = unittest.TestLoader().loadTestsFromTestCase(TestValidate.)

    # run the test suite
    results = unittest.TextTestRunner(verbosity=1).run(suite)
    # verbosity=0 prints nothing
    # verbosity=1 prints a dot for each successfull test
    # verbosity=3 prints the test name as it is executed

    print "nr of tests: ",suite.countTestCases()
    if (not results.wasSuccessful()):
        print "some errors occurred"
    if (len(results.errors)>0):
        print "Failed tests:"
        for (test,traceback) in results.errors:
            print "test: ",test
        for (test,traceback) in results.failures:
            print "test: ",test

    #results = unittest.TestResult()
    #print "results=",results
    #for t in results.errors:
    #print "num errors:   ",len(t)
    #print "num failures: ",len(testresult.failures)
    #print "name: ",t._testMethodName

    #  #]
