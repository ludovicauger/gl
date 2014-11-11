program Testprog_AuxCal_SPH
  !  #[ Description
  !     a simple test program to test the auxcal_sph module
  !     created by: J. de Kloe, KNMI
  !
  !     Modifications:
  !       04-Jul-2011 J. de Kloe Initial version
  !
  !  #]
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxCal_SPH, only: AuxCal_SPH_type, Init_AuxCal_SPH, Print_AuxCal_SPH, &
                        GetByteSize_AuxCal_SPH_KVT
  USE Logging, only: program_abort
  USE ErrorHandler, only: no_error

  implicit none

  TYPE(AuxCal_SPH_type), pointer :: test_AuxCal_SPH
  integer :: error_flag, size

  error_flag = no_error
  nullify(test_AuxCal_SPH)

  call Init_AuxCal_SPH(test_AuxCal_SPH, error_flag)
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Init_AuxCal_SPH")
  call print_AuxCal_SPH(test_AuxCal_SPH,prefix="Test_AuxCal_SPH",&
                        error_flag=error_flag)
  ! ignore this error, since it was deliberately added
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"print_AuxCal_SPH")

  allocate(test_AuxCal_SPH)

  call Init_AuxCal_SPH(test_AuxCal_SPH, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AuxCal_SPH")  
  call print_AuxCal_SPH(test_AuxCal_SPH,prefix="Test_AuxCal_SPH",&
                        error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"print_AuxCal_SPH")

  size = GetByteSize_AuxCal_SPH_KVT()
  print *,"GetByteSize_AuxCal_SPH_KVT() = ",size

  deallocate(test_AuxCal_SPH)

end program Testprog_AuxCal_SPH
