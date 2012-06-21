program Test_L1B_PCD_ADS
  !  #[ Description
  !     a simple test program to test the PCD_ADS module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !
  !  #]

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_PCD_ADS
  USE ErrorHandler, only: no_error, program_abort

  implicit none

  integer(i_)                     :: error_flag
  TYPE(L1B_PCD_ADS_type), pointer :: ProdConfData_ADS
  integer(i_), parameter          :: N_meas        = 67
  integer(i_), parameter          :: N_range_gates = 24

  print *,"testing L1B_PCD_ADS"
  allocate(ProdConfData_ADS)

  print *,"initialising"
  call Init_L1B_PCD_ADS(ProdConfData_ADS, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_PCD_ADS")

  print *,"printing ProdConfData_ADS:"
  call Print_L1B_PCD_ADS(ProdConfData_ADS)

  print *,"deleting"
  call Delete_L1B_PCD_ADS(ProdConfData_ADS)

  deallocate(ProdConfData_ADS)
  print *,"test ended succesfull"

end program Test_L1B_PCD_ADS
