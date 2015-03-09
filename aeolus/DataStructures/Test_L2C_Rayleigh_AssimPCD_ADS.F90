program TestL2C_Rayleigh_AssimPCD_ADS
  !  #[ Description
  !     a simple test program to test the L2C_Rayleigh_AssimPCD_ADS module
  !     created:     17-Oct-2006, by: D. Tan, ECMWF
  !     based on:    Test_L2B_PCD_ADS.F90 by J. de Kloe, KNMI
  !
  !  Modifications:
  !    17-Oct-2006 D. Tan      Original version
  !    16-Jan-2008 J. de Kloe  phase out integer kind i_
  !    27-May-2011 J. de Kloe  remove unused N_Meas field
  !    01-Sep-2011 J. de Kloe  adapted to interface changes
  !    13-Sep-2011 J. de Kloe  change counters for meas. and obs. to IntAus
  !    23-Feb-2012 J. de Kloe  split from Test_L2C_AssimPCD_ADS.F90
  !    02-Nov-2012 J. de Kloe  remove unused use imports
  !    27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !    03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_parameters, only: Obs_Type_cloudy_returns, Obs_Type_clear_returns
  USE L2C_Rayleigh_AssimPCD_ADS, only: &
       L2B_Rayleigh_Obs_Screening_Type, Init_L2B_Rayleigh_Obs_Screening, &
       AsciiWrite_L2B_Rayl_Obs_Screen, GetByteSize_L2B_Rayl_Obs_Scr, &
       Write_L2B_Rayl_Obs_Screening, Read_L2B_Rayleigh_Obs_Screening, &
       L2C_Rayleigh_Bin_QC_Type, Init_L2C_Rayleigh_Bin_QC, &
       AsciiWrite_L2C_Rayleigh_Bin_QC, GetByteSize_L2C_Rayleigh_Bin_QC, &
       Write_L2C_Rayleigh_Bin_QC, Read_L2C_Rayleigh_Bin_QC, &
       L2C_Rayl_Quality_Params_Type, Init_L2C_Rayl_Quality_Params, &
       AsciiWrite_L2C_Rayl_Qual_Params, GetByteSize_L2C_Ray_Qual_Params, &
       Write_L2C_Rayl_Quality_Params, Read_L2C_Rayl_Quality_Params, &
       L2C_Rayleigh_AssimPCD_ADS_type, Init_L2C_Rayleigh_AssimPCD_ADS, &
       Print_L2C_Rayleigh_AssimPCD_ADS, GetByteSize_L2C_RaylAssPCD_ADS, &
       Write_L2C_Rayleigh_AssimPCD_ADS, Read_L2C_Rayleigh_AssimPCD_ADS
  USE EE_CFI_Datatypes, only: IntAuc, IntAs, IntAul
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  ! support modules
  USE ErrorHandler, only: no_error !, error_opening_file, error_deleting_file
  USE Logging, only: catch_error
  USE c_support, only: get_filesize, remove_file
  USE LunManager, only: fileunit_stdout
!  USE numerics, only: r8_
  !  #]
  !  #[ variables
  implicit none
  TYPE(L2B_Rayleigh_Obs_Screening_Type) :: test_L2B_Rayl_Obs_Screening
  TYPE(L2C_Rayleigh_Bin_QC_Type)        :: test_L2C_Rayleigh_Bin_QC
  TYPE(L2C_Rayl_Quality_Params_Type)    :: test_L2C_Rayl_Quality_Params
  TYPE(L2C_Rayleigh_AssimPCD_ADS_type)  :: test_L2C_Rayleigh_AssimPCD_ADS
  integer :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: &
       filename_test = "testfile_L2C_Rayleigh_AssimPCD_ADS"
  !  #]
  print *,"testing L2C_Rayleigh_AssimPCD_ADS module"
  !  #[ initialise
  print *,"initialise ..."
  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag, "Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for L2B_Rayleigh_Obs_Screening_Type
  print *,"==="
  print *,"Testing type: L2B_Rayleigh_Obs_Screening_Type"
  ! init
  print *,"=== test init"
  call Init_L2B_Rayleigh_Obs_Screening(test_L2B_Rayl_Obs_Screening)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_L2B_Rayl_Obs_Screening%L2B_Rayleigh_Obs_QC       = 5_IntAuc
  test_L2B_Rayl_Obs_Screening%L2B_Rayleigh_Obs_QC_Flags = 1_IntAuc

  call Write_L2B_Rayl_Obs_Screening(fileunit, &
       test_L2B_Rayl_Obs_Screening, error_flag)
  call catch_error(error_flag,"Write_L2B_Rayl_Obs_Screening")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_L2B_Rayleigh_Obs_Screening(test_L2B_Rayl_Obs_Screening)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2B_Rayleigh_Obs_Screening(fileunit, &
       test_L2B_Rayl_Obs_Screening, error_flag)
  call catch_error(error_flag,"Read_L2B_Rayleigh_Obs_Screening")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call AsciiWrite_L2B_Rayl_Obs_Screen(test_L2B_Rayl_Obs_Screening, &
       fileunit_stdout, "test_L2B_Rayl_Obs_Screening", error_flag)
  call catch_error(error_flag, "AsciiWrite_L2B_Rayl_Obs_Screen")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_Rayl_Obs_Scr()
  print *,"GetByteSize_L2B_Rayl_Obs_Scr() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  !  #]
  !  #[ Tests for L2C_Rayleigh_Bin_QC_Type
  print *,"==="
  print *,"Testing type: Assimilation_Model_PCD_Type"
  ! init
  print *,"=== test init"
  call Init_L2C_Rayleigh_Bin_QC(test_L2C_Rayleigh_Bin_QC)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_L2C_Rayleigh_Bin_QC%L2B_Rayleigh_Obs_Screening%L2B_Rayleigh_Obs_QC = 5_IntAuc
  test_L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       background_hlos = 456_IntAs ! [cm/s]
  test_L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       HLOS_Observation_Errors%estimated_obs_bias = 987_IntAs ! [cm/s]

  call Write_L2C_Rayleigh_Bin_QC(fileunit, test_L2C_Rayleigh_Bin_QC, error_flag)
  call catch_error(error_flag,"Write_L2C_Rayleigh_Bin_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_L2C_Rayleigh_Bin_QC(test_L2C_Rayleigh_Bin_QC)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2C_Rayleigh_Bin_QC(fileunit, test_L2C_Rayleigh_Bin_QC, error_flag)
  call catch_error(error_flag,"Read_L2C_Rayleigh_Bin_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call AsciiWrite_L2C_Rayleigh_Bin_QC(test_L2C_Rayleigh_Bin_QC, &
       fileunit_stdout, "test_L2C_Rayleigh_Bin_QC", error_flag)
  call catch_error(error_flag, "AsciiWrite_L2C_Rayleigh_Bin_QC")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2C_Rayleigh_Bin_QC()
  print *,"GetByteSize_L2C_Rayleigh_Bin_QC() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  !  #]
  !  #[ Tests for L2C_Rayleigh_Quality_Params_Type
  print *,"==="
  print *,"Testing type: L2C_Rayleigh_Quality_Params_Type"
  ! init
  print *,"=== test init"
  call Init_L2C_Rayl_Quality_Params(test_L2C_Rayl_Quality_Params)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_L2C_Rayl_Quality_Params%Obs_Type = Obs_Type_cloudy_returns
  test_L2C_Rayl_Quality_Params%L2C_Rayleigh_Bin_QC%&
       L2B_Rayleigh_Obs_Screening%L2B_Rayleigh_Obs_QC = 3_IntAuc
  test_L2C_Rayl_Quality_Params%L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       background_hlos = 146_IntAs ! [cm/s]
  test_L2C_Rayl_Quality_Params%L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       HLOS_Observation_Errors%estimated_obs_bias = 857_IntAs ! [cm/s]

  call Write_L2C_Rayl_Quality_Params(fileunit, &
       test_L2C_Rayl_Quality_Params, error_flag)
  call catch_error(error_flag,"Write_L2C_Rayl_Quality_Params")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_L2C_Rayl_Quality_Params(test_L2C_Rayl_Quality_Params)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2C_Rayl_Quality_Params(fileunit, &
       test_L2C_Rayl_Quality_Params, error_flag)
  call catch_error(error_flag,"Read_L2C_Rayl_Quality_Params")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call AsciiWrite_L2C_Rayl_Qual_Params(test_L2C_Rayl_Quality_Params, &
       fileunit_stdout, "test_L2C_Rayl_Quality_Params", error_flag)
  call catch_error(error_flag, "AsciiWrite_L2C_Rayl_Qual_Params")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2C_Ray_Qual_Params()
  print *,"GetByteSize_L2C_Ray_Qual_Params() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  !  #]
  !  #[ Tests for L2C_Rayleigh_AssimPCD_ADS_type
  print *,"==="
  print *,"Testing type: L2C_Rayleigh_AssimPCD_ADS_type"
  ! init

  print *,"=== test init"
  call Init_L2C_Rayleigh_AssimPCD_ADS(test_L2C_Rayleigh_AssimPCD_ADS)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_L2C_Rayleigh_AssimPCD_ADS%wind_result_id = 27_IntAul
  test_L2C_Rayleigh_AssimPCD_ADS%L2C_Rayleigh_Quality_Params%&
       Obs_Type = Obs_Type_clear_returns
  test_L2C_Rayleigh_AssimPCD_ADS%L2C_Rayleigh_Quality_Params%&
       L2C_Rayleigh_Bin_QC%&
       L2B_Rayleigh_Obs_Screening%L2B_Rayleigh_Obs_QC = 7_IntAuc
  test_L2C_Rayleigh_AssimPCD_ADS%L2C_Rayleigh_Quality_Params%&
       L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       background_hlos = 732_IntAs ! [cm/s]
  test_L2C_Rayleigh_AssimPCD_ADS%L2C_Rayleigh_Quality_Params%&
       L2C_Rayleigh_Bin_QC%Assimilation_Model_PCD%&
       HLOS_Observation_Errors%estimated_obs_bias = 172_IntAs ! [cm/s]

  call Write_L2C_Rayleigh_AssimPCD_ADS(fileunit, &
       test_L2C_Rayleigh_AssimPCD_ADS, error_flag)
  call catch_error(error_flag,"Write_L2C_Rayleigh_AssimPCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_L2C_Rayleigh_AssimPCD_ADS(test_L2C_Rayleigh_AssimPCD_ADS)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_L2C_Rayleigh_AssimPCD_ADS(fileunit, &
       test_L2C_Rayleigh_AssimPCD_ADS, error_flag)
  call catch_error(error_flag,"Read_L2C_Rayleigh_AssimPCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test 
  print *,"=== test print"
  call print_L2C_Rayleigh_AssimPCD_ADS(test_L2C_Rayleigh_AssimPCD_ADS, &
       "test_L2C_Rayleigh_AssimPCD_ADS", error_flag)
  call catch_error(error_flag, "print_L2C_Rayleigh_AssimPCD_ADS")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2C_RaylAssPCD_ADS()
  print *,"GetByteSize_L2C_RaylAssPCD_ADS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2C_Rayleigh_AssimPCD_ADS():"
     print *,"   GetByteSize_L2C_Rayleigh_AssPCD_ADS() result is not consistent with"
     print *,"   the actual file written by Write_L2C_Rayleigh_AssimPCD_ADS() !!!"
     print *,"   GetByteSize_L2C_Rayleigh_AssPCD_ADS()  reports: ",s
     print *,"   Write_L2C_Rayleigh_AssimPCD_ADS()      reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")
  !  #]
  print *,"test ended succesfully"
  
end program TestL2C_Rayleigh_AssimPCD_ADS
