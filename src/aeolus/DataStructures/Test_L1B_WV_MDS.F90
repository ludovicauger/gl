program Test_L1B_WV_MDS
  !  #[ Description
  !     a simple test program to test the L1B_WV_MDS module
  !     created:     04-08-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !
  !  #]

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_WV_MDS
  USE ErrorHandler, only: no_error, program_abort

  implicit none

  integer(i_) :: error_flag
  integer(i_), parameter :: N_meas = 67
  integer(i_), parameter :: N_range_gates = 24
  TYPE(L1B_WV_MDS_type), pointer :: WV_MDS

  print *,"testing L1B_WV_MDS"
  allocate(WV_MDS)

  print *,"initialising"
  call Init_L1B_WV_MDS(WV_MDS, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_WV_MDS")

  print *,"printing datastructure: "
  call Print_L1B_WV_MDS(WV_MDS)

  print *,"deleting"
  call Delete_L1B_WV_MDS(WV_MDS)

  deallocate(WV_MDS)
  print *,"test ended succesfull"

end program Test_L1B_WV_MDS
