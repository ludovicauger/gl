program TestMainProductHeader

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE MainProductHeader, only: MPH_type, Init_MPH, Print_MPH, &
                               GetByteSize_MPH_KVT
  USE ErrorHandler, only: no_error, program_abort
  USE Numerics, only: i_

  implicit none
  TYPE(MPH_type), pointer :: test_MPH
  integer(i_) :: error_flag, size

  nullify(test_MPH)
  error_flag = no_error

  print *,"first try ..."
  call Init_MPH(test_MPH, error_flag)
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) call program_abort(error_flag,"Init_MPH")  
  call print_MPH(test_MPH,prefix="Test_MPH")
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) call program_abort(error_flag,"print_MPH")  

  allocate(test_MPH)

  print *,"second try ..."
  call Init_MPH(test_MPH, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"Init_MPH")  
  call print_MPH(test_MPH,prefix="Test_MPH")
  IF (error_flag .ne. no_error) call program_abort(error_flag,"print_MPH")  

  size = GetByteSize_MPH_KVT()
  print *,"GetByteSize_MPH_KVT() = ",size

  deallocate(test_MPH)

end program TestMainProductHeader
