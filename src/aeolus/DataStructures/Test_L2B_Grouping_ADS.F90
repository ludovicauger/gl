program Testprogram_L2B_Grouping_ADS
  !  #[ documentation
  !
  !   a test program for the l2b_grouping_ads module
  !   NOTE: this dataset is common for the Mie and Rayleigh channel
  !         so a common test program is sufficient.
  !
  !  Modifications:
  !  02-Mar-2012 J. de Kloe initial version 
  !  02-Nov-2012 J. de Kloe remove unused use imports
  !  06-Dec-2012 J. de Kloe move ENDGRP definitions to aeolusconstants
  !  27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE l2b_grouping_ads, only: L2B_Grouping_ADS_type, Init_L2B_Grouping_ADS,&
       Print_L2B_Grouping_ADS, Write_L2B_Grouping_ADS, Read_L2B_Grouping_ADS,&
       Get_ByteSize_L2B_Grouping_ADS
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  ! support modules
  USE AeolusConstants, only: ENDGRP_Rangebin_Misaligned
  USE ErrorHandler, only: no_error !, error_opening_file, error_deleting_file
  USE Logging, only: catch_error
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables

  implicit none
  TYPE(L2B_Grouping_ADS_type) :: test_L2B_grouping_ads
  integer :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = &
       "testfile_L2B_Grouping_ADS.bin"
  !  #]
  print *,"testing L2B_Grouping_ADS module"
  !  #[ initialise
  print *,"initialise ..."

  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for L2B_Wind_Profile_MDS_type
  print *,"==="
  print *,"Testing type: L2B_Grouping_ADS_type"
  ! init
  
  print *,"=== test init"
  call Init_L2B_Grouping_ADS(test_L2B_grouping_ads)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  ! fill some fields to test the write/read sequence
  test_L2B_grouping_ads%grouping_result_id              = 1
  test_L2B_grouping_ads%which_L1B_BRC1                  = 2
  test_L2B_grouping_ads%which_L1B_meas_within_this_BRC1 = 3
  test_L2B_grouping_ads%which_L1B_BRC2                  = 4
  test_L2B_grouping_ads%which_L1B_meas_within_this_BRC2 = 5
  test_L2B_grouping_ads%reason_to_end_this_group        = &
       ENDGRP_Rangebin_Misaligned
  test_L2B_grouping_ads%rangebin_causing_group_to_end   = 7

  call Write_L2B_Grouping_ADS(fileunit, test_L2B_grouping_ads, error_flag)
  call catch_error(error_flag, "Write_L2B_Grouping_ADS")
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_Grouping_ADS(test_L2B_grouping_ads)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")
  
  call Read_L2B_Grouping_ADS(fileunit, test_L2B_grouping_ads, error_flag)
  call catch_error(error_flag, "Read_L2B_Grouping_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  print *,"=== test AsciiWrite"
  call Print_L2B_Grouping_ADS(test_L2B_grouping_ads,&
                              prefix="test_L2B_grouping_ads",&
                              error_flag=error_flag)
  call catch_error(error_flag,"Print_L2B_Grouping_ADS")
  
  ! size test
  print *,"=== test size"
  s = Get_ByteSize_L2B_Grouping_ADS()
  print *,"Get_ByteSize_L2B_Grouping_ADS = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2b_Grouping_ADS:"
     print *,"   Get_ByteSize_L2B_Grouping_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Grouping_ADS!!!"
     print *,"   Get_ByteSize_L2B_Grouping_ADS() reports: ",s
     print *,"   Write_L2B_Grouping_ADS()         writes: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L2B_Grouping_ADS_type"
  !  #]
  print *,"test ended succesfull"

end program Testprogram_L2B_Grouping_ADS
