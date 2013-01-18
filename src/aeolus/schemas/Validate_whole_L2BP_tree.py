#!/usr/bin/env python
#  #[ documentation
# a simple script to search the whole L2BP source tree for xml files
# and apply schema checking on them using the xmllint tool.
#
# Written by: Jos de Kloe, KNMI
#
# Modifications:
# 15-Dec-2010  J. de Kloe  added several exceptions for old files
#                          that should be skipped
#
#  #]
#  #[ modules used
import os, glob
#  #]
#  #[ settings

# retrieve the full list of all the files and dirs in the L2BP software
StartDir = "../"

# define which filetypes to check
Check_L2B_HDR     = True
Check_L2C_HDR     = True
Check_RBC_HDR     = True
Check_MET_HDR     = True
Check_CLM_HDR     = True
Check_L2B_AUX_PAR = True
#Check_L2C_AUX_PAR = True # we have no L2C_AUX_PAR files at the moment
Check_PROD_REPORTS = False # True

# find the xml, eef and HDR files that are present
ExcludedDirs  = ["../schemas",
                 "../Test/Scripts/long_filename_test/"+\
                 "a_subdir_with_an_unusually_long_name_aaaaaaaaaaaaaaaaaa"+\
                 "bbbbbbbbbbbbbbbcccccccccccccdddddddddddddddeeeeeeeeeeeeeeefffffffffffffff",
                 "../input_data/l1bv105_example02_20070309_cloudlayers",
                 "../input_data/l1bv105_example02_20070309_cloudlayers/aux_met_format_v01.30",
                 "../input_data/l1bv501_e2sv208_20090506",
                 "../input_data/l1bv501_e2sv208_20090506/TEST_TN3_1_0106_LITE_scene_C",
                 "../input_data/l1bv501_e2sv208_20090506/TEST_TN3_1_0110_LITE_scene_D",
                 "../input_data/l1bv501_e2sv208_20090506/TEST_TN3_1_0113_LITE_scene_H",
                 "../input_data/l1bv501_e2sv208_20090506/TEST_TN3_1_0105_LITE_scene_S",
                 "../input_data/l1bv501_e2sv208_20090506/Test_Pauls_4BRC_case",
                 "../input_data/l1bv505P1_e2sv211Au1/Test_TN3_1_0054",
                 "../input_data/l1bv505P1_e2sv211Au1/Test_TN3_1_0055",
                 "../dummy"
                 ]
ExcludedFiles = ["../Test/ee_cfi_wrapper_module/simple_testdata_written.xml.expected",
                 "../Test/ee_cfi_wrapper_module/simple_testdata_written2.xml.expected",
                 "../simple_xml/simple_testdata.xml",
                 "../ee_cfi_wrapper_module/simple_testdata.xml",
                 "../Test/simple_xml/parsing_result.xml",
                 "../Test/simple_xml/parsing_result.xml.expected",
                 "../Test/ee_cfi_wrapper_module/test.xml.expected",
                 "../ThinLayer/TaskTable.AE_L1B_L2B_WIND.xml",
                 "../ThinLayer/AE_TEST_AUX_CFG_2B_20050331T000000_20111231T000000_0000.EEF",
                 "../ThinLayer/WorkstationConfigurationFile.xml",
                 "../ThinLayer/order.5.xml",
                 "../main/NWPmetaData_2004120100_example.hdr",
                 "../Test/main/NWPmetaData.hdr",
                 "../Test/main/NWPmetaData.hdr.expected",
                 "../dummyfile.txt"]

ExcludedPatterns = ["../input_data/l1bv504_e2sv209_patched_20091012/tn31_0002/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0027_Pauls_4BRC_cloudlayers/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0105_LITE_scene_S/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0106_LITE_scene_C/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0110_LITE_scene_D/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0113_LITE_scene_H/*.orig",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0002/*preL1BPv506",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0027_Pauls_4BRC_cloudlayers/*preL1BPv506",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0105_LITE_scene_S/*preL1BPv506",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0106_LITE_scene_C/*preL1BPv506",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0110_LITE_scene_D/*preL1BPv506",
                    "../input_data/l1bv504_e2sv209_patched_20091012/tn31_0113_LITE_scene_H/*preL1BPv506",
                    "../RayleighBrillouinProcessing/AE_TEST_AUX_RBC_*.HDR_preL1BPv506",
                    "../Test/AMD_file_handling/AE_TEST_AUX_MET_*preL1BPv506",
                    "../Test/AuxClim_file_handling/AE_TEST_AUX_CLM_*preL1BPv506",
                    "../Test/RBC_FileHandling/AE_TEST_AUX_RBC_*preL1BPv506",
                    "../Test/L2C_construction/AE_TEST_ALD_U_N_2B_*_preL1BPv506",
                    "../somedummypattern.*"
                    ]
#  #]
#  #[ init bookkeeping
excluded_files_usage = {}
excluded_dirs_usage = {}

for pattern in ExcludedPatterns:
    additional_excluded_files = glob.glob(pattern)
    if len(additional_excluded_files)==0:
        excluded_files_usage[pattern] = 0
    print 'additional_excluded_files = ',additional_excluded_files
    ExcludedFiles.extend(additional_excluded_files)

dircount         = 0
skippeddircount  = 0
symlinkcount     = 0
filecount        = 0
skippedfilecount = 0
xmlfilecount     = 0
hdrfilecount     = 0
eeffilecount     = 0

for f in ExcludedFiles:
    excluded_files_usage[f] = 0
for d in ExcludedDirs:
    excluded_dirs_usage[d] = 0
#  #]
#  #[ walk over all files and store those that need to be checked
fs = []
walkresult = os.walk(StartDir)
for (dirpath,dirnames,filenames) in walkresult:
    #print "dirpath = ",dirpath
    if (dirpath in ExcludedDirs):
        skippeddircount=skippeddircount+1
        excluded_dirs_usage[dirpath] += 1
    else:
        dircount=dircount+1
        for file in filenames:
            fullfilename = os.path.join(dirpath,file)
            if (os.path.islink(fullfilename)):
                symlinkcount=symlinkcount+1
            elif (file[-1] == "~"):
                # files ending with ~ are backup files generated by emacs,
                # which generally should not be validated since they are by definition
                # outdated when the original is being edited ...
                skippedfilecount=skippedfilecount+1
            elif (file[-4:] == ".tmp"):
                # files ending with .tmp are typically files in the test suite for which
                # whe have deleted some lines holding creation datetime.
                # These should therefore not be checked since they violate the fileformat,
                # and this is no problem because we always have a copy of the original
                # file around anyway.
                # NOTE however that in the tests for L2B_ReportGenerator.py we do it the
                # other way around! i.e. the *.tmp file is the original complete file
                # and the one without .tmp is the copy with stripped creation datetime ...
                skippedfilecount=skippedfilecount+1
            elif (fullfilename in ExcludedFiles):
                skippedfilecount=skippedfilecount+1
                excluded_files_usage[fullfilename] += 1
            else:
                filecount=filecount+1
                if (file.lower().find(".xml")>-1):
                    xmlfilecount=xmlfilecount+1
                    if (file[:8]=="JobOrder"):
                        # no schema available for JobOrder files for now
                        pass
                    else:
                        print "unhandled xml file: "+fullfilename
                        
                elif (file.lower().find(".hdr")>-1):
                    hdrfilecount=hdrfilecount+1
                    if (file.find("ALD_U_N_2B") > -1):
                        # add L2B HDR test
                        if (Check_L2B_HDR):
                            fs.append((fullfilename,"L2B_HDR.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("ALD_U_N_2C") > -1):
                        # add L2C HDR test
                        if (Check_L2C_HDR):
                            fs.append((fullfilename,"L2C_HDR.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("AUX_RBC_L2") > -1):
                        # add RBC HDR test
                        if (Check_RBC_HDR):
                            fs.append((fullfilename,"AUX_RBC_HDR.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("AUX_MET_12") > -1):
                        # add MET HDR test
                        if (Check_MET_HDR):
                            # a different schema is needed for files with different xmlns attributes
                            # so first retrieve the xmlns in this file
                            version = None
                            for line in open(fullfilename).readlines():
                                if (line.find("xmlns") != -1):
                                    # print "line="+line
                                    version = line.split('AUX_MET_12_')[1][:5]
                            # and then add the proper check
                            if (version == "01.50"):
                                fs.append((fullfilename,"AUX_MET_HDR.xsd"))
                            else:
                                # NOTE: this is a temporary workaround needed to let the script
                                #       check the old AUX_MET file versions present in:
                                #       ../input_data/l1bv501_e2sv208_20090506/
                                # TODO: remove this exception as soon as we have removed these
                                #       old file versions
                                fs.append((fullfilename,"AUX_MET_HDR_v"+version+".xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("AUX_CLM_L2") > -1):
                        # add CLM HDR test
                        if (Check_CLM_HDR):
                            fs.append((fullfilename,"AUX_CLM_HDR.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("ALD_U_N_1B") > -1):
                        # no schema available for L1B HDR files for now
                        pass
                    else:
                        print "unhandled hdr file: "+fullfilename
                elif (file.lower().find(".eef")>-1):
                    eeffilecount=eeffilecount+1
                    if (file.find("AUX_PAR_2B") > -1):
                        # add L2B AUX PAR EEF test
                        if (Check_L2B_AUX_PAR):
                            fs.append((fullfilename,"L2B_AUX_PAR.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    elif (file.find("AUX_PAR_2C") > -1):
                        # no schema available for L1B HDR files for now
                        pass
                    elif ( (file.find("RP_PRO_2A") > -1) or
                           (file.find("ALD_REP_2A") > -1) or
                           (file.find("ALD_REP_2B") > -1) or
                           (file.find("ALD_REP_2C") > -1) ):
                        # add REP GEN EEF test
                        if (Check_PROD_REPORTS):
                            fs.append((fullfilename,"PROD_REPORT.xsd"))
                        else:
                            skippedfilecount=skippedfilecount+1
                    else:
                        print "unhandled eef file: "+fullfilename
#  #]
#  #[ do the actual schema checking using xmllint

# fs is a list containing all file to be validated, with
# its associated schema, and looks like this:

#         xml file                W3C schema file
#fs = [("Test_EE_DataTypes.xml","Test_EE_DataTypes.xsd"),
#      ("FixedHeader.xml","FixedHeader.xsd"),
#      ("PROD_REPORT.xml","PROD_REPORT.xsd")]

for (file,schema) in fs:
    Cmd = "xmllint --noout --schema "+schema+" "+file
    #print "running command: "+Cmd
    ExitStatus = os.system(Cmd)
    if (ExitStatus != 0):
        print "\n\nERROR detected !!!"
        print "file:   "+file
        print "schema: "+schema
        print "this schema does not validate this file properly...\n\n"
        print "failing command was:"
        print "   "+Cmd
        os._exit(1)
#  #]
#  #[ display the results
#print "\n\n",len(fs)," files validated against ",len(fs)," schemas"
print "All seems fine\n\n"
print "inspected "+str(dircount)+" dirs"
print "inspected "+str(filecount)+" files"

print "skipped   "+str(symlinkcount)+" symbolic links"
print "skipped   "+str(skippeddircount)+" dirs"
print "skipped   "+str(skippedfilecount)+" files"

print "inspected "+str(xmlfilecount)+" xml files"
print "inspected "+str(hdrfilecount)+" HDR files"
print "inspected "+str(eeffilecount)+" EEF files"

print '\nNot used excluded files and patterns:'
print '\n'.join("%i : %s" % (v,k) for (k,v) in excluded_files_usage.iteritems() if v==0)

print '\nNot used excluded dirs:'
print '\n'.join("%i : %s" % (v,k) for (k,v) in excluded_dirs_usage.iteritems() if v==0)
#  #]
