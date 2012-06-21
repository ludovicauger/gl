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
"""
#  #]
#  #[ modules used
from Validate import *  # imports the Validate* functions
from minixsv import *   # imports XsvalError
import unittest
#  #]

#  #[ separate tests for each Earth Explorer datatype
class CheckDateTime(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testDateTimeEmpty(self):
        XmlTxt = "<DateTimeTest></DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testDateTimeInvalid(self):
        XmlTxt = "<DateTimeTest>UTC=2007-Apr-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest>UTC=2007-04-26T19:41:37.4</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest>UTC=2007=Apr-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<DateTimeTest>2007-04-26T19:41:37</DateTimeTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testDateTimeOK(self):
        XmlTxt = "<DateTimeTest>UTC=2007-04-26T19:41:37</DateTimeTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckString(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testStringEmpty(self):
        XmlTxt = "<StringTest></StringTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testStringOk(self):
        XmlTxt = "<StringTest>This is a text string</StringTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = """<StringTest>This is a text string
        containing multiple lines</StringTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckStringOrEmpty(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testStringOrEmpty(self):
        XmlTxt = "<StringOrEmptyTest></StringOrEmptyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<StringOrEmptyTest>This is a text string</StringOrEmptyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = """<StringOrEmptyTest>This is a text string
        containing multiple lines</StringOrEmptyTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckEnum(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testEnumEmpty(self):
        XmlTxt = "<EnumTest></EnumTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testEnumOk(self):
        XmlTxt = "<EnumTest>N</EnumTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckBoolean(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testBooleanEmpty(self):
        XmlTxt = "<BooleanTest></BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanInvalid(self):
        XmlTxt = "<BooleanTest>its simply not True</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanWrongCase(self):
        XmlTxt = "<BooleanTest>false</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<BooleanTest>falsE</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
        XmlTxt = "<BooleanTest>FALSE</BooleanTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testBooleanOk(self):
        XmlTxt = "<BooleanTest>False</BooleanTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<BooleanTest>True</BooleanTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAuc(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAucTooSmall(self):
        XmlTxt = "<IntAucTest>-1</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucTooLarge(self):
        XmlTxt = "<IntAucTest>256</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucNaN(self):
        XmlTxt = "<IntAucTest>abc</IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucEmpty(self):
        XmlTxt = "<IntAucTest></IntAucTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucOk(self):
        XmlTxt = "<IntAucTest>0</IntAucTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAucTest>255</IntAucTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAc(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAcTooSmall(self):
        XmlTxt = "<IntAcTest>-129</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcTooLarge(self):
        XmlTxt = "<IntAcTest>128</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcNaN(self):
        XmlTxt = "<IntAcTest>abc</IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcEmpty(self):
        XmlTxt = "<IntAcTest></IntAcTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAcOk(self):
        XmlTxt = "<IntAcTest>-128</IntAcTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAcTest>+127</IntAcTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAus(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAusTooSmall(self):
        XmlTxt = "<IntAusTest>-1</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusTooLarge(self):
        XmlTxt = "<IntAusTest>65536</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusNaN(self):
        XmlTxt = "<IntAusTest>abc</IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusEmpty(self):
        XmlTxt = "<IntAusTest></IntAusTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAusOk(self):
        XmlTxt = "<IntAusTest>+0</IntAusTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAusTest>+65535</IntAusTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAs(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAsTooSmall(self):
        XmlTxt = "<IntAsTest>-32769</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsTooLarge(self):
        XmlTxt = "<IntAsTest>32768</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsNaN(self):
        XmlTxt = "<IntAsTest>abc</IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsEmpty(self):
        XmlTxt = "<IntAsTest></IntAsTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAsOk(self):
        XmlTxt = "<IntAsTest>-32768</IntAsTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAsTest>+32767</IntAsTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAul(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAulTooSmall(self):
        XmlTxt = "<IntAulTest>-1</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulTooLarge(self):
        XmlTxt = "<IntAulTest>4294967296</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulNaN(self):
        XmlTxt = "<IntAulTest>abc</IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulEmpty(self):
        XmlTxt = "<IntAulTest></IntAulTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAulOk(self):
        XmlTxt = "<IntAulTest>0</IntAulTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAulTest>+4294967295</IntAulTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAl(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAlTooSmall(self):
        XmlTxt = "<IntAlTest>-2147483649</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlTooLarge(self):
        XmlTxt = "<IntAlTest>+2147483648</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlNaN(self):
        XmlTxt = "<IntAlTest>a1b2c3</IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlEmpty(self):
        XmlTxt = "<IntAlTest></IntAlTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAlOk(self):
        XmlTxt = "<IntAlTest>-2147483648</IntAlTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAlTest>+2147483647</IntAlTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckIntAd(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testIntAdTooSmall(self):
        XmlTxt = "<IntAdTest>-9223372036854775809</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdTooLarge(self):
        XmlTxt = "<IntAdTest>+9223372036854775808</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdNaN(self):
        XmlTxt = "<IntAdTest>a1b2c3</IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdEmpty(self):
        XmlTxt = "<IntAdTest></IntAdTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAdOk(self):
        XmlTxt = "<IntAdTest>-9223372036854775808</IntAdTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<IntAdTest>+9223372036854775807</IntAdTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckFAdoxy(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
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
        XmlTxt = "<FAdoxyTest>1.234ea34</FAdoxyTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxyEmpty(self):
        XmlTxt = "<FAdoxyTest></FAdoxyTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testFAdoxyOk(self):
        XmlTxt = "<FAdoxyTest>2.0e-308</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<FAdoxyTest>1.7e+308</FAdoxyTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
class CheckSpare(unittest.TestCase):
    #  #[
    SchemaFile = "Test_EE_DataTypes.xsd"    
    def testSpareEmpty(self):
        XmlTxt = "<SpareTest></SpareTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testSpareHasText(self):
        XmlTxt = "<SpareTest>some text</SpareTest>"
        self.assertRaises(XsvalError,ValidateXmlString,XmlTxt,self.SchemaFile)
    def testIntAucOk(self):
        XmlTxt = "<SpareTest>              </SpareTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = "<SpareTest>            \n       </SpareTest>"
        ValidateXmlString(XmlTxt,self.SchemaFile)
        XmlTxt = """<SpareTest>
                    </SpareTest>"""
        ValidateXmlString(XmlTxt,self.SchemaFile)
        # this should NOT raise any errors
    #  #]
#  #]

# tests for xsd files
class CheckXsdFiles(unittest.TestCase):
    #  #[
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
    #  #]

# tests for xml files
class CheckXmlFiles(unittest.TestCase):
    #  #[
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
        self.assertRaises(IOError,ValidateFile,TestXmlFile)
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
    def testValidateL2B_HDR_Splitted(self):
        """testing ValidateFile('L2B_HDR_SplittedSchema.xml') """
        # no errors should occur when validating this file
        TestXmlFile = "L2B_HDR_SplittedSchema.xml"
        ValidateFile(TestXmlFile)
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
    #  #]

if __name__ == "__main__":
    # this just runs all tests
    print "Running unit tests:"
    # 82 defined at the moment, running them
    # takes 321 seconds running time on my laptop
    # and   163 seconds running time on my KNMI workstation
    unittest.main()
