program Test_L1B_PCD_ADS
  !  #[ Description
  !     a simple test program to test the PCD_ADS module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications:
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !      17-Oct-2007  J. de Kloe   added a nullify statement
  !      16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  !      07-Nov-2008  J. de Kloe   updated to changed Print_L1B_PCD_ADS
  !      18-Nov-2010  J. de Kloe   updated to changed L1B_PCD_ADS interface
  !      01-Dec-2010  J. de Kloe   updated to changed L1B_PCD_ADS interface
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_PCD_ADS
  USE ErrorHandler, only: no_error, program_abort
  !  #]
  !  #[ variables and parameters
  implicit none

  TYPE(L1B_PCD_ADS_type), pointer :: ProdConfData_ADS
  integer            :: error_flag
  integer, parameter :: N_meas        = 67
  integer, parameter :: N_range_gates = 24
  logical, parameter :: workaround_pre_5_00 = .false.
  logical, parameter :: workaround_pre_5_06 = .false.
  !  #]
  !  #[ program code
  nullify(ProdConfData_ADS)

  print *,"testing L1B_PCD_ADS"
  allocate(ProdConfData_ADS)

  print *,"initialising"
  call Init_L1B_PCD_ADS(ProdConfData_ADS, N_meas, N_range_gates, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_PCD_ADS")

  print *,"printing ProdConfData_ADS:"
  call Print_L1B_PCD_ADS(ProdConfData_ADS,workaround_pre_5_00,&
                         workaround_pre_5_06, &
                         prefix="L1B%PCD_ADS", PrintAll=.false., &
                         error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Print_L1B_PCD_ADS")

  print *,"deleting"
  call Delete_L1B_PCD_ADS(ProdConfData_ADS)

  deallocate(ProdConfData_ADS)
  print *,"test ended succesfull"
  !  #]
end program Test_L1B_PCD_ADS
