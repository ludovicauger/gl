program Test_L1B_MieCorePars_ADS
  !  #[ Description
  !
  !     a simple test program to test the L1B_MieCorePars_ADS module
  !     created:     24-Jun-2010, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_MieCorePars_ADS
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort
  !  #]
  !  #[ variables
  implicit none

  integer :: error_flag
  TYPE(L1B_MieCorePars_ADS_type), pointer :: L1B_MieCorePars
  !  #]
  !  #[ main program
  nullify(L1B_MieCorePars)

  print *,"testing L1B_MieCorePars_ADS"
  allocate(L1B_MieCorePars)

  print *,"initialising"
  call Init_L1B_MieCorePars_ADS(L1B_MieCorePars, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_MieCorePars_ADS")

  print *,"printing L1B_MieCorePars_ADS:"
  call Print_L1B_MieCorePars_ADS(L1B_MieCorePars,&
                                 prefix="L1B_MieCorePars",&
                                 error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L1B_MieCorePars_ADS")

  print *,"size of L1B_MieCorePars dataset is: ",&
       GetByteSize_L1B_MieCorePars_ADS()," bytes"

  !print *,"deleting"
  !call Delete_L1B_MieCorePars_ADS(L1B_MieCorePars)

  deallocate(L1B_MieCorePars)
  print *,"test ended succesful"
  !  #]
end program Test_L1B_MieCorePars_ADS
