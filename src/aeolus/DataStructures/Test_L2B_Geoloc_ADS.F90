program TestL2B_Geoloc_ADS
  !  #[ documentation
  !
  !  Modifications:
  !  14-Nov-2006 J. de Kloe  added tests for the new AsciiWrite routines
  !                          and filled the test of L2B_Geoloc_ADS_type 
  !                          with some numbers to allow proper testing
  !  01-Dec-2006 D. Tan      Change some fill values
  !  15-mar-2007 J. de Kloe  removed use of SummaryVars
  !  23-Apr-2007 J. de Kloe  phase out fillwithzero code
  !  09-Jan-2008 J. de Kloe  removed all old style print routines
  !                          and changed AsciiWrite calls into new style
  !                          print calls
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !  12-Mar-2008 J. de Kloe  adapted to changed interface of DirectBinaryIO
  !  24-Mar-2011 J. de Kloe  phase out use of verbosity module
  !  01-Sep-2011 J. de Kloe  adapted to several interface changes
  !  13-Sep-2011 J. de Kloe  change counters for meas. and obs. to IntAus
  !  21-Feb-2012 J. de Kloe  completely rewritten
  !  21-Mar-2012 J. de Kloe  add forgotten call to CloseDirectBinaryFile
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !  03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Geoloc_ADS, only: &
       WindResult_Geolocation_type, L2B_Geoloc_ADS_type, &
       Init_WindResult_Geolocation, Print_WindResult_Geolocation, &
       GetByteSize_WindResult_Geoloc, &
       Write_WindResult_Geolocation, Read_WindResult_Geolocation, &
       Init_L2B_Geoloc_ADS, Print_L2B_Geoloc_ADS, &
       GetByteSize_L2B_Geoloc_ADS, &
       Write_L2B_Geoloc_ADS, Read_L2B_Geoloc_ADS
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: FAdoxy
  USE Logging, only: catch_error, Init_Logging
  USE ErrorHandler, only: no_error !, error_deleting_file, error_opening_file
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables and parameters
  implicit none

  TYPE(WindResult_Geolocation_type) :: Test_WindResult_Geolocation
  TYPE(L2B_Geoloc_ADS_type)         :: Test_L2B_Geoloc_ADS
  character(len=*), parameter :: filename_test = "testfile_L2B_Geoloc_ADS.bin"
  integer                     :: error_flag, s, s_actual
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  !  #]
  print *,"Testing L2B_Geoloc_ADS module"
  !  #[ initialise 
  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")

  call Init_Logging("DEBUG","NOOP",error_flag)
  !  #]
  !  #[ Tests for the WindResult_Geolocation_type
  print *,"=== test init"
  call Init_WindResult_Geolocation(Test_WindResult_Geolocation)

  ! fill some fields with numbers to test the write/read calls
  Test_WindResult_Geolocation%Latitude_Start  = 123
  Test_WindResult_Geolocation%Longitude_Start = 456
  Test_WindResult_Geolocation%Altitude_Bottom = -789
  Test_WindResult_Geolocation%LOS_Azimuth     = 123._FAdoxy

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_WindResult_Geolocation(fileunit,Test_WindResult_Geolocation, &
                                    error_flag)
  call catch_error(error_flag, "Write_WindResult_Geolocation")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_WindResult_Geolocation(Test_WindResult_Geolocation)

  ! reading test
  print *,"=== test read"
  
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")
  
  call Read_WindResult_Geolocation(fileunit,Test_WindResult_Geolocation, &
                                   error_flag)
  call catch_error(error_flag,"Read_WindResult_Geolocation")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print:"
  call Print_WindResult_Geolocation(Test_WindResult_Geolocation, &
             prefix="Test_WindResult_Geolocation", error_flag = error_flag)
  call catch_error(error_flag,"Print_WindResult_Geolocation")

  ! size test
  print *,"=== test size"

  s = GetByteSize_WindResult_Geoloc()
  print *,"GetByteSize_WindResult_Geoloc() = ",s
  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Rayleigh_MDS():"
     print *,"   GetByteSize_WindResult_Geoloc() result is not consistent"
     print *,"   with the actual file written by Write_L2B_RayleighMDS() !!!"
     print *,"   Get_ByteSize_L2B_RayleighWindResult() reports: ",s
     print *,"   Write_WindResult_Geolocation()        reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: L2B_RayleighWindResult_type"
  !  #]
  !  #[ Tests for the L2B_Geoloc_ADS_type
  print *,"=== test init"
  call Init_L2B_Geoloc_ADS(Test_L2B_Geoloc_ADS)
  call catch_error(error_flag,"Init_L2B_Geoloc_ADS")

  ! fill some fields with numbers to test the write/read calls
  Test_L2B_Geoloc_ADS%WindResult_Geolocation%Latitude_Start  = 321
  Test_L2B_Geoloc_ADS%WindResult_Geolocation%Longitude_Start = -655
  Test_L2B_Geoloc_ADS%WindResult_Geolocation%Altitude_Bottom = 1291
  Test_L2B_Geoloc_ADS%WindResult_Geolocation%LOS_Azimuth     = 345._FAdoxy

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_Geoloc_ADS(fileunit,test_L2B_Geoloc_ADS, error_flag)
  call catch_error(error_flag,"Write_L2B_Geoloc_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_L2B_Geoloc_ADS(Test_L2B_Geoloc_ADS)
  call catch_error(error_flag,"Init_L2B_Geoloc_ADS")

  ! reading test
  print *,"=== test read"

  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")
  
  call Read_L2B_Geoloc_ADS(fileunit,test_L2B_Geoloc_ADS,error_flag)
  call catch_error(error_flag,"Read_L2B_Geoloc_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print:"
  call Print_L2B_Geoloc_ADS(test_L2B_Geoloc_ADS, &
       prefix="test_L2B_Geoloc_ADS",error_flag=error_flag)

  print *,"=== test size"

  s = GetByteSize_L2B_Geoloc_ADS()
  print *,"GetByteSize_L2B_Geoloc_ADS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

 if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Geoloc_ADS():"
     print *,"   GGetByteSize_L2B_Geoloc_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Geoloc_ADS() !!!"
     print *,"   GetByteSize_L2B_Geoloc_ADS() reports: ",s
     print *,"   Write_L2B_Geoloc_ADS()       reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: L2B_Geoloc_ADS_type"
  print *,"==="
  !  #]
  print *,"test ended succesfull"
end program TestL2B_Geoloc_ADS
