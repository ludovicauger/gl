program TestL2B_Rayleigh_MDS
  !  #[ Description
  !     a simple test program to test the l2b_rayleigh_mds module
  !     created by: J. de Kloe, KNMI 
  !
  !  Modifications: 
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !  23-Feb-2010 J. de Kloe  adapted to changed parameter lists
  !                          of the print routine
  !  01-Sep-2011 J. de Kloe  adapted to interface changes
  !  13-Sep-2011 J. de Kloe  change counters for meas. and obs. to IntAus
  !  15-Nov-2011 J. de Kloe  explicitely set N_Meas_in_group
  !  16-Feb-2012 J. de kloe  simplify Get_ByteSize* functions
  !  21-Feb-2012 J. de Kloe  adapt to rewrite of l2b_rayleigh_mds
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !  03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Rayleigh_MDS, only: L2B_Rayleigh_MDS_type, Init_L2B_Rayleigh_MDS, &
       Print_L2B_Rayleigh_MDS, &
       Write_L2B_Rayleigh_MDS, Read_L2B_Rayleigh_MDS, &
       Get_ByteSize_L2B_RaylWindResult, Get_ByteSize_L2B_Rayleigh_MDS, &
       L2B_RayleighWindResult_type, Print_L2B_RayleighWindResult, &
       Init_L2B_RayleighWindResult, Write_L2B_RayleighWindResult, &
       Read_L2B_RayleighWindResult
  USE L2B_parameters, only: Obs_Type_clear_returns !,Obs_Type_cloudy_returns
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAuc, IntAs, IntAul
  USE Logging, only: catch_error, Init_Logging
  USE ErrorHandler, only: no_error !, error_deleting_file
!  USE numerics, only: r8_
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables
  implicit none
  TYPE(L2B_Rayleigh_MDS_type) :: test_L2B_Rayleigh_MDS
  TYPE(L2B_RayleighWindResult_type) :: test_L2B_RayleighWindResult
  integer :: s_actual, s, error_flag
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test="testfile_L2B_Rayleigh_MDS.bin"
  !  #]
  print *,"Testing L2B_Rayleigh_MDS module"
  !  #[ initialise
  print *,"initialise ..."
  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")

  call Init_Logging("DEBUG","NOOP",error_flag)
  !  #]
  !  #[ tests for L2B_RayleighWindResult_type
  print *,"=== test init"
  call Init_L2B_RayleighWindResult(test_L2B_RayleighWindResult)

  ! fill some fields with numbers to test the write/read calls
  test_L2B_RayleighWindResult%which_range_bin    = 14_IntAuc
  test_L2B_RayleighWindResult%observation_type   = Obs_Type_clear_returns
  test_L2B_RayleighWindResult%Validity_Flag      = .true.
  test_L2B_RayleighWindResult%Rayleigh_Wind_Velocity  = 2345_IntAs ! [cm/s]
  test_L2B_RayleighWindResult%Integration_Length = 1267_IntAul ! [m]

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_L2B_RayleighWindResult(fileunit,&
                                    test_L2B_RayleighWindResult,error_flag)
  call catch_error(error_flag, "Write_L2B_RayleighWindResult")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_L2B_RayleighWindResult(test_L2B_RayleighWindResult)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2B_RayleighWindResult(fileunit,&
                                   test_L2B_RayleighWindResult,error_flag)
  call catch_error(error_flag, "Read_L2B_RayleighWindResult")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print:"
  call Print_L2B_RayleighWindResult(test_L2B_RayleighWindResult, &
       prefix="test_L2B_RayleighWindResult", error_flag=error_flag)
  call catch_error(error_flag, "Print_L2B_RayleighWindResult")

  print *,"=== test size"

  s = Get_ByteSize_L2B_RaylWindResult()
  print *,"Get_ByteSize_L2B_RayleighWindResult() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Rayleigh_MDS():"
     print *,"   Get_ByteSize_L2B_RayleighWindResult() result is not consistent"
     print *,"   with the actual file written by Write_L2B_RayleighMDS() !!!"
     print *,"   Get_ByteSize_L2B_RayleighWindResult() reports: ",s
     print *,"   Write_L2B_RayleighWindResult()        reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: L2B_RayleighWindResult_type"
  !  #]
  !  #[ tests for L2B_Rayleigh_MDS_type
  print *,"=== test init"
  call Init_L2B_Rayleigh_MDS(test_L2B_Rayleigh_MDS)
  call catch_error(error_flag, "Init_L2B_Rayleigh_MDS")

  ! fill some fields with numbers to test the write/read calls
  test_L2B_Rayleigh_MDS%wind_result_id = 48_IntAul
  test_L2B_Rayleigh_MDS%WindResult%which_range_bin = 18_IntAuc
  test_L2B_Rayleigh_MDS%WindResult%observation_type = Obs_Type_clear_returns
  test_L2B_Rayleigh_MDS%WindResult%Validity_Flag      = .true.
  test_L2B_Rayleigh_MDS%WindResult%Rayleigh_Wind_Velocity = 1285_IntAs ! [cm/s]
  test_L2B_Rayleigh_MDS%WindResult%Integration_Length = 50000_IntAul ! [m]

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_L2B_Rayleigh_MDS(fileunit,test_L2B_Rayleigh_MDS,error_flag)
  call catch_error(error_flag, "Write_L2B_Rayleigh_MDS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_L2B_Rayleigh_MDS(test_L2B_Rayleigh_MDS)
  call catch_error(error_flag, "Init_L2B_Rayleigh_MDS")

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2B_Rayleigh_MDS(fileunit,test_L2B_Rayleigh_MDS,error_flag)
  call catch_error(error_flag, "Read_L2B_Rayleigh_MDS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print:"
  call print_L2B_Rayleigh_MDS(test_L2B_Rayleigh_MDS, &
                              prefix="test_L2B_Rayleigh__MDS", &
                              error_flag=error_flag)
  call catch_error(error_flag, "Print_L2B_Rayleigh_MDS")

  print *,"=== test size"

  s = Get_ByteSize_L2B_Rayleigh_MDS()
  print *,"Get_ByteSize_L2B_Rayleigh_MDS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Rayleigh_MDS():"
     print *,"   GetByteSize_L2B_Rayleigh_MDS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Rayleigh_MDS() !!!"
     print *,"   GetByteSize_L2B_Rayleigh_MDS() reports: ",s
     print *,"   Write_L2B_Rayleigh_MDS()       reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: L2B_Rayleigh_MDS_type"
  print *,"==="
  !  #]
  print *,"test ended succesfull"
end program TestL2B_Rayleigh_MDS
