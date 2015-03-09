program TestL2B_AMD_PCD_ADS
  !  #[ documentation
  !
  !   a test program for the l2b_amd_pcd_ads module
  !
  !   Modifications:
  !   23-Nov-2011 J. de Kloe initial version 
  !                          (split from the older Test_L2B_PCD_ADS.F90)
  !   23-Feb-2012 J. de Kloe adapted to changes in l2bc_datastructure
  !   07-Mar-2012 J. de Kloe adapted to changes in l2b_amd_pcd_ads
  !   22-Mar-2012 J. de Kloe remove some obsolete variables
  !   02-Nov-2012 J. de Kloe remove unused use imports
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_AMD_PCD_ADS
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAus, IntAl
  ! support modules
  USE ErrorHandler, only: no_error !, error_opening_file, error_deleting_file
  USE Logging, only: program_abort, catch_error
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables

  implicit none
  TYPE(L2B_AMD_Screening_Type) :: test_L2B_AMD_Screening
  TYPE(L2B_AMD_PCD_ADS_type) :: test_L2B_AMD_PCD_ADS
  integer :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = "testfile_L2B_AMD_pcd.bin"
  !  #]
  print *,"testing l2b_amd_pcd_ads module"
  !  #[ initialise
  print *,"initialise ..."

  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for L2B_AMD_Screening_Type
  print *,"==="
  print *,"Testing type: L2B_AMD_Screening_Type"
  ! init
  print *,"=== test init"
  call Init_L2B_AMD_Screening(test_L2B_AMD_Screening)
  
  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_AMD_Screening(fileunit, test_L2B_AMD_Screening, &
                               error_flag=error_flag)
  call catch_error(error_flag,"Write_L2B_AMD_Screening")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_AMD_Screening(test_L2B_AMD_Screening)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")
  
  call Read_L2B_AMD_Screening(fileunit, test_L2B_AMD_Screening, error_flag)
  call catch_error(error_flag,"Read_L2B_AMD_Screening")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call Print_L2B_AMD_Screening(test_L2B_AMD_Screening,&
                               prefix="test_L2B_AMD_Screening",&
                               error_flag=error_flag)
  call catch_error(error_flag,"Print_L2B_AMD_Screening")
  
  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_AMD_Screening()
  print *,"GetByteSize_L2B_AMD_Screening() = ",s
  s = GetByteSize_L2B_AMD_Screening()
  print *,"GetByteSize_L2B_AMD_Screening() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L2B_AMD_Screening_Type"
  !  #]
  !  #[ Tests for L2B_AMD_PCD_ADS_type
  print *,"==="
  print *,"Testing type: L2B_AMD_PCD_ADS_type"
  ! init

  print *,"=== test init"
  call Init_L2B_AMD_PCD_ADS(test_L2B_AMD_PCD_ADS)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_AMD_PCD_ADS(fileunit,test_L2B_AMD_PCD_ADS, error_flag)
  call catch_error(error_flag,"Write_L2B_AMD_PCD_ADS")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_AMD_PCD_ADS(test_L2B_AMD_PCD_ADS)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")
  
  call Read_L2B_AMD_PCD_ADS(fileunit,test_L2B_AMD_PCD_ADS,error_flag)
  call catch_error(error_flag,"Read_L2B_AMD_PCD_ADS")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call Print_L2B_AMD_PCD_ADS(test_L2B_AMD_PCD_ADS, &
                             prefix="test_L2B_AMD_PCD_ADS",&
                             error_flag=error_flag)
  call catch_error(error_flag,"Print_L2B_AMD_PCD_ADS")
  
  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_AMD_PCD_ADS()
  print *,"GetByteSize_L2B_AMD_PCD_ADS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in TestL2B_AMD_PCD_ADS():"
     print *,"   GetByteSize_L2B_AMD_PCD_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_AMD_PCD_ADS() !!!"
     print *,"   GetByteSize_L2B_AMD_PCD_ADS() reports: ",s
     print *,"   Write_L2B_AMD_PCD_ADS()       reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: AMD_PCD_ADS_Type"
  !  #]
  print *,"test ended succesfull"

end program TestL2B_AMD_PCD_ADS
