program Test_L2C_Common_AssimPCD
  !  #[ Description
  !     a simple test program to test the L2C_Common_AssimPCD_ADS module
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
  !    27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !    03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2C_Common_AssimPCD, only: &
       HLOS_Observation_Errors_type, Assimilation_Model_PCD_type, &
       Init_HLOS_Observation_Errors, AsciiWrite_HLOS_Obs_Errors, &
       GetByteSize_HLOS_Obs_Errors, Write_HLOS_Observation_Errors, &
       Read_HLOS_Observation_Errors, &
       Init_Assimilation_Model_PCD, AsciiWrite_Assim_Model_PCD, &
       GetByteSize_Assim_Model_PCD, Write_Assimilation_Model_PCD, &
       Read_Assimilation_Model_PCD
  USE EE_CFI_Datatypes, only: IntAus, IntAs !, IntAl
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
  TYPE(HLOS_Observation_Errors_Type) :: test_HLOS_Observation_Errors
  TYPE(Assimilation_Model_PCD_Type) :: test_Assimilation_Model_PCD
  integer ::  error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = "testfile_L2C_CommonAssimPCD"
  
  !  #]
  print *,"testing L2C_Common_AssimPCD module"
  !  #[ initialise
  print *,"initialise ..."
  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag, "Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for HLOS_Observation_Errors_Type
  print *,"==="
  print *,"Testing type: HLOS_Observation_Errors_Type"
  ! init
  print *,"=== test init"
  call Init_HLOS_Observation_Errors(test_HLOS_Observation_Errors)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_HLOS_Observation_Errors%persistence_error  = 456_IntAus ! [cm/s]
  test_HLOS_Observation_Errors%estimated_obs_bias = 123_IntAs  ! [cm/s]

  call Write_HLOS_Observation_Errors(fileunit, &
       test_HLOS_Observation_Errors, error_flag)
  call catch_error(error_flag,"Write_HLOS_Observation_Errors")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_HLOS_Observation_Errors(test_HLOS_Observation_Errors)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_HLOS_Observation_Errors(fileunit, &
       test_HLOS_Observation_Errors, error_flag)
  call catch_error(error_flag,"Read_HLOS_Observation_Errors")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call AsciiWrite_HLOS_Obs_Errors(test_HLOS_Observation_Errors, &
       fileunit_stdout, "test_HLOS_Observation_Errors", error_flag)
  call catch_error(error_flag, "AsciiWrite_HLOS_Obs_Errors")

  ! size test
  print *,"=== test size"
  s = GetByteSize_HLOS_Obs_Errors()
  print *,"GetByteSize_HLOS_Obs_Errors() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  !  #]
  !  #[ Tests for Assimilation_Model_PCD_Type
  print *,"==="
  print *,"Testing type: Assimilation_Model_PCD_Type"
  ! init
  print *,"=== test init"
  call Init_Assimilation_Model_PCD(test_Assimilation_Model_PCD)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  ! fill in some numbers to test the write/read sequence
  test_Assimilation_Model_PCD%&
       HLOS_Observation_Errors%persistence_error  = 234_IntAus ! [cm/s]
  test_Assimilation_Model_PCD%&
       HLOS_Observation_Errors%estimated_obs_bias = 345_IntAs  ! [cm/s]

  call Write_Assimilation_Model_PCD(fileunit, &
       test_Assimilation_Model_PCD, error_flag)
  call catch_error(error_flag,"Write_Assimilation_Model_PCD")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init"
  call Init_Assimilation_Model_PCD(test_Assimilation_Model_PCD)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_Assimilation_Model_PCD(fileunit, &
       test_Assimilation_Model_PCD, error_flag)
  call catch_error(error_flag,"Read_Assimilation_Model_PCD")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call AsciiWrite_Assim_Model_PCD(test_Assimilation_Model_PCD, &
       fileunit_stdout, "test_Assimilation_Model_PCD", error_flag)
  call catch_error(error_flag, "AsciiWrite_HLOS_Obs_Errors")

  ! size test
  print *,"=== test size"
  s = GetByteSize_Assim_Model_PCD()
  print *,"GetByteSize_Assim_Model_PCD() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2C_Common_AssimPCD():"
     print *,"   GetByteSize_Assim_Model_PCD() result is not consistent with"
     print *,"   the actual file written by Write_Assimilation_Model_PCD() !!!"
     print *,"   GetByteSize_Assim_Model_PCD()  reports: ",s
     print *,"   Write_Assimilation_Model_PCD() reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")
  !  #]
  print *,"test ended succesfully"

end program Test_L2C_Common_AssimPCD
