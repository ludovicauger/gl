program Test_Meas_Map
  !  #[ Description
  !     a simple test program to test the meas_map module
  !     created by: J. de Kloe, KNMI
  !
  !     Modifications:
  !       16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !       24-Jul-2008 J. de Kloe added test call to LogWrite_Meas_Map
  !       17-Mar-2009 J. de Kloe removed IntAuc type for the test row/col data
  !                              to prevent g95 from issuing warnings for
  !                              precision loss on them
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Meas_Map, only: Meas_Map_type, Init_Meas_Map, &
                      Print_Meas_Map, Delete_Meas_Map, &
                      Get_ByteSize_Meas_Map_Bin, &
                      Get_ByteSize_Meas_Map_Row, &
                      Get_ByteSize_Meas_Map, LogWrite_Meas_Map
  USE EE_CFI_Datatypes, only: IntAs, IntAl, IntAuc
  USE ErrorHandler, only: no_error, program_abort
  USE Logging, only: Init_Logging
  !  #]
  !  #[ variables
  implicit none
  TYPE(Meas_Map_type) :: Map
  integer             :: error_flag, i
  integer(IntAl)      ::c_bytesize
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
  !  #[ program code
  print *,"Init the Map"
  call Init_Meas_Map(Map, 67_IntAs, 24_IntAs, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Meas_Map")

  do i=1,size(rowdata1)
     Map%Row(coldata1(i))%Bin(rowdata1(i))%Which_L2B_Obs = 1_IntAuc
  end do
  do i=1,size(rowdata2)
     Map%Row(coldata2(i))%Bin(rowdata2(i))%Which_L2B_Obs = 2_IntAuc
  end do

  call print_Meas_Map(Map)

  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  call LogWrite_Meas_Map(Map,prefix="Testmap",error_flag=error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"LogWrite_Meas_Map")

  c_bytesize = Get_ByteSize_Meas_Map_Bin()
  print *,"c_bytesize for Meas_Map_Bin = ",c_bytesize

  c_bytesize = Get_ByteSize_Meas_Map_Row(Map%Row(1))
  print *,"c_bytesize for Meas_Map_Row = ",c_bytesize

  c_bytesize = Get_ByteSize_Meas_Map(Map,N_Meas_to_write=67_IntAuc)
  print *,"c_bytesize for Meas_Map     = ",c_bytesize

  call Delete_Meas_Map(Map)
  print *,"done"
  !  #]
end program Test_Meas_Map
