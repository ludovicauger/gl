program Testprog_AUX_MRC_SPH
  !  #[ Description
  !
  ! a simple test program to test the aux_MRC_sph module
  ! created by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 19-Jul-2016 J. de Kloe  Initial version
  !
  !  #]
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AUX_MRC_SPH, only: AUX_MRC_SPH_type, Init_AUX_MRC_SPH, &
       Print_AUX_MRC_SPH
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort

  implicit none

  TYPE(AUX_MRC_SPH_type), pointer :: test_AUX_MRC_SPH
  integer :: error_flag

  error_flag = no_error
  nullify(test_AUX_MRC_SPH)

  call Init_AUX_MRC_SPH(test_AUX_MRC_SPH, error_flag)
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Init_AUX_MRC_SPH")
  call print_AUX_MRC_SPH(test_AUX_MRC_SPH,"Test_AUX_MRC_SPH",error_flag)
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"print_AUX_MRC_SPH")

  allocate(test_AUX_MRC_SPH)

  call Init_AUX_MRC_SPH(test_AUX_MRC_SPH, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AUX_MRC_SPH")  
  call print_AUX_MRC_SPH(test_AUX_MRC_SPH,"Test_AUX_MRC_SPH",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"print_AUX_MRC_SPH")

  deallocate(test_AUX_MRC_SPH)

end program Testprog_AUX_MRC_SPH
