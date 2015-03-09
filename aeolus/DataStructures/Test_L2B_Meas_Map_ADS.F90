program Test_L2B_Meas_Map_ADS
  !  #[ Description
  !     a simple test program to test the l2b_meas_map_ads module
  !     created by: J. de Kloe, KNMI
  !
  ! Modifications:
  !   14-Feb-2012 J. de Kloe initial version
  !   08-Mar-2012 J. de Kloe adapted to modified l2b_meas_map_ads
  !   02-Nov-2012 J. de Kloe remove unused use imports
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Meas_Map_ADS, only: Meas_Map_Bin_type, &
       Meas_Map_type, L2B_Meas_Map_ADS_type, Init_Meas_Map_Bin, &
       Write_Meas_Map_Bin, Read_Meas_Map_Bin, Get_ByteSize_Meas_Map_Bin, &
       Print_Meas_Map_Bin, Init_Meas_Map, Write_Meas_Map, Read_Meas_Map, &
       Print_Meas_Map, Get_ByteSize_Meas_Map, Print_Meas_Map, &
       Init_L2B_Meas_Map_ADS, Write_L2B_Meas_Map_ADS, Read_L2B_Meas_Map_ADS, &
       Print_L2B_Meas_Map_ADS, Get_ByteSize_L2B_Meas_Map_ADS, &
       AsciiWrite_2D_Meas_Map
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAul, IntAus !, IntAuc, IntAl
  USE Logging, only: catch_error
  USE ErrorHandler, only: no_error !, error_deleting_file
!  USE numerics, only: r8_
  USE c_support, only: get_filesize, remove_file
  USE LunManager, only: fileunit_stdout
  !  #]
  !  #[ variables and parameters
  implicit none
  TYPE(Meas_Map_Bin_type)     :: test_Meas_Map_Bin
  TYPE(Meas_Map_type)         :: test_Meas_Map
  integer, parameter :: NumRows2 = 60
  TYPE(L2B_Meas_Map_ADS_type), dimension(NumRows2) :: test_L2B_MeasMap_ADS
  integer :: s_actual, s, i, error_flag
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit

  character(len=*), parameter :: filename_test = "testfile_L2B_Meas_Map_ADS.bin"
  integer, dimension(82), parameter :: rowdata1 = &
       (/5,6,7,8,9,10,11,8,8,8,8,5,6,7,8,9,10,11,&                      ! H
         5,6,7,8,9,10,11, 5, 5, 5, 5, 5, 8, 8, 8, 8, 8,11,11,11,11,11,& ! E
          5, 6, 7, 8, 9,10,11,11,11,11,11,11, &                         ! L
          5, 6, 7, 8, 9,10,11,11,11,11,11,11, &                         ! L
          5, 5, 5, 5, 6, 7, 8, 9,10,11,11,11,11,10, 9, 8, 7, 6/)        ! O
  integer, dimension(82), parameter :: coldata1 = &
       (/2,2,2,2,2, 2, 2,3,4,5,6,7,7,7,7,7, 7, 7,&                      ! H
         9,9,9,9,9, 9, 9,10,11,12,13,14,10,11,12,13,14,10,11,12,13,14,& ! E
         16,16,16,16,16,16,16,17,18,19,20,21,&                          ! L
         23,23,23,23,23,23,23,24,25,26,27,28,&                          ! L
         34,33,32,31,30,30,30,30,30,31,32,33,34,35,35,35,35,35/)        ! O
  integer, dimension(87), parameter :: rowdata2 = &
       (/14,15,16,17,18,19,20,19,18,19,20,19,18,17,16,15,14,&           ! W
         14,14,14,14,15,16,17,18,19,20,20,20,20,19,18,17,16,15,&        ! O
         14,15,16,17,18,19,20,14,14,14,14,15,16,17,17,17,17,18,19,20,&  ! R
         14,15,16,17,18,19,20,20,20,20,20,20,&                          ! L
         14,15,16,17,18,19,20,14,14,14,14,20,20,20,20,15,16,17,18,19/)  ! D
  integer, dimension(87), parameter :: coldata2 = &
       (/21,21,21,21,21,22,23,24,25,26,27,28,29,29,29,29,29,&           ! W
         35,34,33,32,31,31,31,31,31,32,33,34,35,36,36,36,36,36,&        ! O
         38,38,38,38,38,38,38,39,40,41,42,43,43,39,40,41,42,41,42,43,&  ! R
         45,45,45,45,45,45,45,46,47,48,49,50,&                          ! L
         52,52,52,52,52,52,52,53,54,55,56,53,54,55,56,57,57,57,57,57/)  ! D

  !  #]
  print *,"Testing L2B_Mie_MDS module"
  !  #[ initialise
  print *,"initialise ..."
  
  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")

  !  #]
  !  #[ tests for Meas_Map_Bin_type
  print *,"=== test init"
  call Init_Meas_Map_Bin(test_Meas_Map_Bin)

  ! fill some fields with numbers to test the write/read calls
  test_Meas_Map_Bin%Which_L2B_Wind_id = 23_IntAul
  test_Meas_Map_Bin%Weight            = 765_IntAus

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_Meas_Map_Bin(fileunit,test_Meas_Map_Bin,error_flag)
  call catch_error(error_flag, "Write_Meas_Map_Bin")

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_Meas_Map_Bin(test_Meas_Map_Bin)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_Meas_Map_Bin(fileunit,test_Meas_Map_Bin,error_flag)
  call catch_error(error_flag, "Read_Meas_Map_Bin")

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test Print:"
  call Print_Meas_Map_Bin(test_Meas_Map_Bin, &
       prefix="test_Meas_Map_Bin", error_flag=error_flag)
  call catch_error(error_flag, "Print_Meas_Map_Bin")

  print *,"=== test size"

  s = Get_ByteSize_Meas_Map_Bin()
  print *,"Get_ByteSize_Meas_Map_Bin() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Meas_Map_ADS():"
     print *,"   Get_ByteSize_Meas_Map_Bin() result is not consistent"
     print *,"   with the actual file written by Write_Meas_Map_Bin() !!!"
     print *,"   Get_ByteSize_Meas_Map_Bin() reports: ",s
     print *,"   Write_Meas_Map_Bin()        reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: Meas_Map_Bin_type"

  !  #]
  !  #[ tests for Meas_Map_type
  print *,"=== test init"
  call Init_Meas_Map(test_Meas_Map)
  call catch_error(error_flag,"Init_Meas_Map")

  ! fill some fields with numbers to test the write/read calls
  test_Meas_Map%Bin(1)%Which_L2B_Wind_id  = 23_IntAul
  test_Meas_Map%Bin(1)%Weight             = 45_IntAus
  test_Meas_Map%Bin(24)%Which_L2B_Wind_id = 67_IntAul
  test_Meas_Map%Bin(24)%Weight            = 89_IntAus

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Write_Meas_Map(fileunit,test_Meas_Map,error_flag)
  call catch_error(error_flag, "Write_Meas_Map")

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  call Init_Meas_Map(test_Meas_Map)
  call catch_error(error_flag,"Init_Meas_Map")

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  call Read_Meas_Map(fileunit,test_Meas_Map,error_flag)
  call catch_error(error_flag, "Read_Meas_Map")

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test Print:"
  call Print_Meas_Map(test_Meas_Map, &
       prefix="test_Meas_Map", PrintAll=.false., &
       error_flag=error_flag)
  call catch_error(error_flag, "Print_Meas_Map")

  print *,"=== test size"

  s = Get_ByteSize_Meas_Map()
  print *,"Get_ByteSize_Meas_Map() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Meas_Map_ADS():"
     print *,"   Get_ByteSize_Meas_Map() result is not consistent"
     print *,"   with the actual file written by Write_Meas_Map() !!!"
     print *,"   Get_ByteSize_Meas_Map() reports: ",s
     print *,"   Write_Meas_Map()        reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: Meas_Map_type"

  !  #]
  !  #[ tests for L2B_Meas_Map_ADS_type

  print *,"=== test init"
  do i=1,NumRows2
     call Init_L2B_Meas_Map_ADS(test_L2B_MeasMap_ADS(i))
  end do

  ! fill some fields with numbers to test the write/read calls
  do i=1,size(rowdata1)
     test_L2B_MeasMap_ADS(coldata1(i))%Mie_Map_of_L1B_Meas_Used%&
          Bin(rowdata1(i))%Which_L2B_Wind_id = 1_IntAul
     test_L2B_MeasMap_ADS(coldata1(i))%Rayleigh_Map_of_L1B_Meas_Used%&
          Bin(rowdata1(i))%Which_L2B_Wind_id = 2_IntAul
  end do
  do i=1,size(rowdata2)
     test_L2B_MeasMap_ADS(coldata2(i))%Mie_Map_of_L1B_Meas_Used%&
          Bin(rowdata2(i))%Which_L2B_Wind_id = 1_IntAul
     test_L2B_MeasMap_ADS(coldata2(i))%Rayleigh_Map_of_L1B_Meas_Used%&
          Bin(rowdata2(i))%Which_L2B_Wind_id = 2_IntAul
  end do

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  do i=1,NumRows2
     call Write_L2B_Meas_Map_ADS(fileunit,test_L2B_MeasMap_ADS(i),error_flag)
     call catch_error(error_flag, "Write_L2B_Meas_Map_ADS")
  end do

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again
  print *,"=== test init again"
  do i=1,NumRows2
     call Init_L2B_Meas_Map_ADS(test_L2B_MeasMap_ADS(i))
  end do

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag, "OpenDirectBinaryFile")

  do i=1,NumRows2
     call Read_L2B_Meas_Map_ADS(fileunit,test_L2B_MeasMap_ADS(i),error_flag)
     call catch_error(error_flag, "Read_L2B_Meas_Map_ADS")
  end do

  call CloseDirectBinaryFile(fileunit,error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test Print:"
  call AsciiWrite_2D_Meas_Map(&
       test_L2B_MeasMap_ADS(:)%Mie_Map_of_L1B_Meas_Used, &
       fileunit_stdout, prefix="Mie", error_flag=error_flag)
  call catch_error(error_flag, "AsciiWrite_2D_Meas_Map")

  call AsciiWrite_2D_Meas_Map(&
       test_L2B_MeasMap_ADS(:)%Rayleigh_Map_of_L1B_Meas_Used, &
       fileunit_stdout, prefix="Rayleigh", error_flag=error_flag)
  call catch_error(error_flag, "AsciiWrite_2D_Meas_Map")

  print *,"=== test size"

  s = NumRows2*Get_ByteSize_L2B_Meas_Map_ADS()
  print *,"NumRows2*Get_ByteSize_Meas_Map() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in Test_L2B_Meas_Map_ADS():"
     print *,"   Get_ByteSize_L2B_Meas_Map_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Meas_Map_ADS() !!!"
     print *,"   Get_ByteSize_L2B_Meas_Map_ADS() reports: ",s
     print *,"   Write_L2B_Meas_Map_ADS()        reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag, "remove_file")

  print *,"Done testing type: L2B_Meas_Map_ADS_type"

  !  #]
end program Test_L2B_Meas_Map_ADS
