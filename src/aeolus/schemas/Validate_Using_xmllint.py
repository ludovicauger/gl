#!/usr/bin/env python

import os

#         xml file                W3C schema file
fs = [("Test_EE_DataTypes.xml","Test_EE_DataTypes.xsd"),
      ("FixedHeader.xml","FixedHeader.xsd"),
      ("MainProductHeader.xml","MainProductHeader.xsd"),
      ("DataSetDescriptor.xml","DataSetDescriptor.xsd"),
      ("L2B_SpecificProductHeader.xml","L2B_SpecificProductHeader.xsd"),
      ("L2C_SpecificProductHeader.xml","L2C_SpecificProductHeader.xsd"),
      ("L2B_HDR.xml","L2B_HDR.xsd"),
      ("L2C_HDR.xml","L2C_HDR.xsd"),
      ("L2B_AUX_PAR.xml","L2B_AUX_PAR.xsd"),
      ("AUX_MET_SpecificProductHeader.xml","AUX_MET_SpecificProductHeader.xsd"),
      ("AUX_MET_HDR.xml","AUX_MET_HDR.xsd"),
      ("AUX_RBC_SpecificProductHeader.xml","AUX_RBC_SpecificProductHeader.xsd"),
      ("AUX_RBC_HDR.xml","AUX_RBC_HDR.xsd"),
      ("AUX_CLM_SpecificProductHeader.xml","AUX_CLM_SpecificProductHeader.xsd"),
      ("AUX_CLM_HDR.xml","AUX_CLM_HDR.xsd"),
      ("PROD_REPORT.xml","PROD_REPORT.xsd")]

for (file,schema) in fs:
    Cmd = "xmllint --noout --schema "+schema+" "+file
    print "running command: "+Cmd
    ExitStatus = os.system(Cmd)
    if (ExitStatus != 0):
        print "\n\nERROR detected !!!"
        print "file:   "+file
        print "schema: "+schema
        print "this schema does not validate this file properly...\n\n"
        os._exit(1)

print "\n\n",len(fs)," files validated against ",len(fs)," schemas"
print "All seems fine\n\n"
