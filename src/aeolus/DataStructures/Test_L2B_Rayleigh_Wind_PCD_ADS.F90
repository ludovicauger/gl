program TestL2B_Wind_PCD_ADS
  !  #[ documentation
  !
  !   a test program for the l2b_wind_pcd_ads module
  !
  !   Modifications:
  !   24-Nov-2011 J. de Kloe initial version 
  !                          (split from the older Test_L2B_PCD_ADS.F90)
  !   23-Feb-2012 J. de Kloe adapted to interface changes
  !   06-Mar-2012 J. de Kloe phase out extinction field
  !   02-Nov-2012 J. de Kloe remove unused use imports
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Rayleigh_Wind_PCD_ADS, only: Rayleigh_Wind_QC_Type, &
       L2B_Rayleigh_Wind_PCD_ADS_type,&
       Init_Rayleigh_Wind_QC, Write_Rayleigh_Wind_QC, Read_Rayleigh_Wind_QC, &
       AsciiWrite_Rayleigh_Wind_QC, GetByteSize_Rayleigh_Wind_QC, &
       Init_L2B_Rayleigh_Wind_PCD_ADS, &
       Write_L2B_Rayleigh_Wind_PCD_ADS, Read_L2B_Rayleigh_Wind_PCD_ADS, &
       AsciiWrite_L2B_RaylWind_PCD_ADS, &
       GetByteSize_L2BRaylWind_PCDADS
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
!  USE EE_CFI_Datatypes, only: IntAus, IntAl
  ! support modules
  USE ErrorHandler, only: no_error !, error_opening_file, error_deleting_file
  USE Logging, only: catch_error
  USE c_support, only: get_filesize, remove_file
  USE LunManager, only: fileunit_stdout
  USE numerics, only: r8_
  !  #]
  !  #[ variables

  implicit none
  TYPE(Rayleigh_Wind_QC_Type)          :: test_Rayleigh_Wind_QC
  TYPE(L2B_Rayleigh_Wind_PCD_ADS_type) :: test_L2B_Rayleigh_Wind_PCD_ADS
  integer  :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = "testfile_L2B_Wind_pcd.bin"

  !  #]
  print *,"testing l2b_rayleigh_wind_pcd_ads module"
  !  #[ initialise
  print *,"initialise ..."

  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag, "Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for Rayleigh_Wind_QC_Type

  print *,"==="
  print *,"Testing type: Rayleigh_Wind_QC_Type"
  ! init
  print *,"=== test init"
  call Init_Rayleigh_Wind_QC(test_Rayleigh_Wind_QC)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_Rayleigh_Wind_QC%Hlos_Error_Estimate = 0.1_r8_ ! [m/s]
  !test_Rayleigh_Wind_QC%Extinction = 2.85_r8_ ! [1/m]
  test_Rayleigh_Wind_QC%Scattering_Ratio = 2.1_r8_

  call Write_Rayleigh_Wind_QC(fileunit, test_Rayleigh_Wind_QC, error_flag)
  call catch_error(error_flag,"Write_Rayleigh_Wind_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_Rayleigh_Wind_QC(test_Rayleigh_Wind_QC)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_Rayleigh_Wind_QC(fileunit, test_Rayleigh_Wind_QC,error_flag)
  call catch_error(error_flag,"Read_Rayleigh_Wind_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
!  print *,"=== test print"
!  call Print_Rayleigh_Wind_QC(test_Rayleigh_Wind_QC)
  print *,"=== test AsciiWrite"
  call AsciiWrite_Rayleigh_Wind_QC(test_Rayleigh_Wind_QC, &
                              fileunit_stdout,&
                              prefix="test_Rayleigh_Wind_QC",&
                              error_flag=error_flag)
  call catch_error(error_flag, "AsciiWrite_Rayleigh_Wind_QC")

  ! size test
  print *,"=== test size"
  s = GetByteSize_Rayleigh_Wind_QC()
  print *,"GetByteSize_Rayleigh_Wind_QC() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: Rayleigh_Wind_QC_Type"

  !  #]
  !  #[ Tests for L2B_Rayleigh_Wind_PCD_ADS_type
  print *,"==="
  print *,"Testing type: L2B_Rayleigh_Wind_PCD_ADS_type"

  ! init
  print *,"=== test init"
  call Init_L2B_Rayleigh_Wind_PCD_ADS(test_L2B_Rayleigh_Wind_PCD_ADS)

  ! fill in some numbers to test the write/read sequence
  test_L2B_Rayleigh_Wind_PCD_ADS%&
       Rayleigh_Wind_QC%Hlos_Error_Estimate = 0.1_r8_ ! [m/s]
  !test_L2B_Rayleigh_Wind_PCD_ADS%&
  !     Rayleigh_Wind_QC%Extinction = 2.85_r8_ ! [1/m]
  test_L2B_Rayleigh_Wind_PCD_ADS%&
       Rayleigh_Wind_QC%Scattering_Ratio = 2.1_r8_

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_L2B_Rayleigh_Wind_PCD_ADS(fileunit,&
                                       test_L2B_Rayleigh_Wind_PCD_ADS, &
                                       error_flag)
  call catch_error(error_flag, "Write_L2B_Rayleigh_Wind_PCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_Rayleigh_Wind_PCD_ADS(test_L2B_Rayleigh_Wind_PCD_ADS)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_L2B_Rayleigh_Wind_PCD_ADS(fileunit,test_L2B_Rayleigh_Wind_PCD_ADS,error_flag)
  call catch_error(error_flag,"Read_L2B_Rayleigh_Wind_PCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
!  print *,"=== test print"
!  call Print_L2B_Rayleigh_Wind_PCD_ADS(test_L2B_Rayleigh_Wind_PCD_ADS)
  print *,"=== test AsciiWrite"
  call AsciiWrite_L2B_RaylWind_PCD_ADS(test_L2B_Rayleigh_Wind_PCD_ADS, &
                                       fileunit_stdout,&
                                       prefix="test_L2B_Rayleigh_Wind_PCD_ADS",&
                                       error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_L2B_Rayleigh_Wind_PCD_ADS")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2BRaylWind_PCDADS()
  print *,"GetByteSize_L2BRaylWind_PCDADS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in TestL2B_Wind_PCD_ADS():"
     print *,"   GetByteSize_L2B_Wind_PCD_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Wind_PCD_ADS() !!!"
     print *,"   GetByteSize_L2B_Wind_PCD_ADS() reports: ",s
     print *,"   Write_L2B_Wind_PCD_ADS()       reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: Rayleigh_Wind_QC_Type"
  !  #]
  print *,"test ended succesfull"

end program TestL2B_Wind_PCD_ADS
