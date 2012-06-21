program Test_L1B_US_MDS
  !  #[ Description
  !     a simple test program to test the L1B_US_MDS module
  !     created:     26-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !
  !  #]

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_US_MDS
  USE ErrorHandler, only: no_error, program_abort

  implicit none

  integer(i_) :: error_flag
  integer(i_), parameter :: N_meas = 67
  integer(i_), parameter :: N_range_gates = 24
  TYPE(L1B_US_MDS_type), pointer :: US_MDS

  print *,"testing L1B_US_MDS"
  allocate(US_MDS)

  print *,"initialising"
  call Init_L1B_US_MDS(US_MDS, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_US_MDS")

  print *,"printing datastructure: "
  call Print_L1B_US_MDS(US_MDS)

  print *,"deleting"
  call Delete_L1B_US_MDS(US_MDS)

  deallocate(US_MDS)
  print *,"test ended succesfull"

end program Test_L1B_US_MDS
