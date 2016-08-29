program Test_L2b_Wind_Profiles_MDS
  !  #[ documentation
  !
  !   a test program for the l2b_wind_profiles module
  !   NOTE: this dataset is common for the Mie and Rayleigh channel
  !         so a common test program is sufficient.
  !
  !  Modifications:
  !  25-Nov-2011 J. de Kloe initial version 
  !  29-Feb-2012 J. de Kloe adapt to some interface modifications
  !  18-Apr-2012 J. de Kloe rename num_valid_winds_in_profile variable
  !                         to num_winds_in_profile
  !  02-Nov-2012 J. de Kloe remove unused use imports
  !  27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !  03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE l2b_wind_profiles_mds
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
!  USE EE_CFI_Datatypes, only: IntAus, IntAl
  ! support modules
  USE ErrorHandler, only: no_error !, error_opening_file, error_deleting_file
  USE Logging, only: catch_error
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables

  implicit none
  TYPE(L2B_Wind_Profile_type)     :: test_L2B_Wind_Profile
  TYPE(L2B_Wind_Profile_MDS_type) :: test_L2B_Wind_Profile_MDS
  integer :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = &
       "testfile_L2B_wind_profile_MDS.bin"
  !  #]
  print *,"testing L2B_Wind_Profile module"
  !  #[ initialise
  print *,"initialise ..."

  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for L2B_Wind_Profile_type
  print *,"==="
  print *,"Testing type: L2B_Wind_Profile_type"
  ! init
  print *,"=== test init"
  call Init_L2B_Wind_Profile(test_L2B_Wind_Profile)

  ! fill the profile with some numbers
  call Set_Channel_L2B_Wind_Profile(test_L2B_Wind_Profile, &
                                    Mie_Channel, error_flag)
  call catch_error(error_flag,"Set_Channel_L2B_Wind_Profile")

  call Set_ObsType_L2B_Wind_Profile(test_L2B_Wind_Profile, &
                                    Obs_Type_cloudy_returns, error_flag)
  call catch_error(error_flag,"Set_ObsType_L2B_Wind_Profile")

  test_L2B_Wind_Profile%profile_id_number         = 67
  test_L2B_Wind_Profile%num_winds_in_profile      = 5

  test_L2B_Wind_Profile%wind_result_id_number(3)  = 125
  test_L2B_Wind_Profile%wind_result_id_number(4)  = 126
  test_L2B_Wind_Profile%wind_result_id_number(12) = 127
  test_L2B_Wind_Profile%wind_result_id_number(23) = 128
  test_L2B_Wind_Profile%wind_result_id_number(24) = 129

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_Wind_Profile(fileunit, test_L2B_Wind_Profile, error_flag)
  call catch_error(error_flag,"Write_L2B_Wind_Profile")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_Wind_Profile(test_L2B_Wind_Profile)
  
  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_L2B_Wind_Profile(fileunit, test_L2B_Wind_Profile, error_flag)
  call catch_error(error_flag,"Read_L2B_Wind_Profile")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  print *,"=== test AsciiWrite"
  call AsciiWrite_L2B_Wind_Profile(test_L2B_Wind_Profile,&
                                   fileunit_stdout,&
                                   prefix="test_L2B_Wind_Profile",&
                                   PrintAll=.true.,&
                                   error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_L2B_Wind_Profile")

  ! size test
  print *,"=== test size"
  s = Get_ByteSize_L2B_Wind_Profile()
  print *,"Get_ByteSize_L2B_Wind_Profile() = ",s

  ! clean up
  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L2B_Wind_Profile_type"
  !  #]
  !  #[ Tests for L2B_Wind_Profile_MDS_type
  print *,"==="
  print *,"Testing type: L2B_Wind_Profile_MDS_type"
  ! init
  print *,"=== test init"
  call Init_L2B_Wind_Profile_MDS(test_L2B_Wind_Profile_MDS)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_Wind_Profile_MDS(fileunit, test_L2B_Wind_Profile_MDS, &
                                  error_flag)
  call catch_error(error_flag,"Write_L2B_Wind_Profile_MDS")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_Wind_Profile_MDS(test_L2B_Wind_Profile_MDS)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")
  
  call Read_L2B_Wind_Profile_MDS(fileunit, test_L2B_Wind_Profile_MDS, &
                                 error_flag)
  call catch_error(error_flag,"Read_L2B_Wind_Profile_MDS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  print *,"=== test AsciiWrite"
  call AsciiWrite_L2B_Wind_Profile_MDS(test_L2B_Wind_Profile_MDS,&
                              fileunit_stdout,&
                              prefix="test_L2B_Wind_Profile_MDS",&
                              PrintAll=.false.,&
                              error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_L2B_Wind_Profile_MDS")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_WindProfile_MDS()
  print *,"GetByteSize_L2B_WindProfile_MDS = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2b_Wind_Profiles:"
     print *,"   GetByteSize_L2B_WindProfile_MDS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Wind_Profile_MDS!!!"
     print *,"   GetByteSize_L2B_WindProfile_MDS() reports: ",s
     print *,"   Write_L2B_Wind_Profile_MDS()      writes:  ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L2B_Wind_Profile_MDS_Type"
  !  #]
  print *,"test ended succesfull"

end program Test_L2b_Wind_Profiles_MDS
