program Test_L1B_GWD_ADS
  !  #[ Description
  !     a simple test program to test the GWD_ADS module
  !     created:     11-07-2005, by: J. de Kloe, KNMI
  !
  !     Modifications
  !      12-May-2006  D. Tan       Null use of ParKind1 module
  !      17-Oct-2007  J. de Kloe   added a nullify statement
  !      16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  !      07-Nov-2008  J. de Kloe   adapted to changed Print_L1B_GWD_ADS
  !                                and added GetBytesize tests
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_GWD_ADS
  USE ErrorHandler, only: no_error, program_abort
  !  #]
  !  #[ variables and parameters
  implicit none

  integer :: error_flag
  integer, parameter :: N_meas = 67
  TYPE(L1B_GWD_ADS_type), pointer :: GroundWindConfData_ADS
  !logical, parameter :: workaround_pre_1_08 = .true.
  !logical, parameter :: workaround_pre_5_00 = .true.
  !logical, parameter :: workaround_pre_5_04 = .true.
  logical, parameter :: workaround_pre_1_08 = .false.
  logical, parameter :: workaround_pre_5_00 = .false. !.true.
  logical, parameter :: workaround_pre_5_04 = .false.
  !  #]
  !  #[ program code
  nullify(GroundWindConfData_ADS)

  print *,"testing L1B_GWD_ADS"
  allocate(GroundWindConfData_ADS)

  print *,"initialising"
  call Init_L1B_GWD_ADS(GroundWindConfData_ADS, N_meas, error_flag)

  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_GWD_ADS")

  print *,"printing datastructure: "
  call Print_L1B_GWD_ADS(GroundWindConfData_ADS, &
                         prefix="GroundWindConfData_ADS",&
                         PrintAll=.false., error_flag=error_flag, &
                         workaround_pre_5_00=workaround_pre_5_00, &
                         workaround_pre_5_04=workaround_pre_5_04)

  print *,"ByteSizes:"
  print *,"Ground_Bin_Properties = ",Get_ByteSize_Ground_Bin_Prop()
  if (.not. workaround_pre_5_00) then
     print *,"Common_Meas_GWD       = ",&
          Get_ByteSize_Common_Meas_GWD(GroundWindConfData_ADS%&
                                          Meas_GWD(1)%Mie_Meas_GWD,&
                                       workaround_pre_5_04)
  end if
  print *,"Meas_GWD              = ",&
       Get_ByteSize_Meas_GWD(GroundWindConfData_ADS%Meas_GWD(1),&
                             workaround_pre_5_00,workaround_pre_5_04)
  print *,"Validation_Criteria   = ",Get_ByteSize_Validation_Criter()
  print *,"GWD_ADS               = ",&
       Get_ByteSize_L1B_GWD_ADS(GroundWindConfData_ADS, workaround_pre_1_08, &
                                workaround_pre_5_00,workaround_pre_5_04)

  print *,"deleting"
  call Delete_L1B_GWD_ADS(GroundWindConfData_ADS)

  deallocate(GroundWindConfData_ADS)
  print *,"test ended succesfull"
  !  #]
end program Test_L1B_GWD_ADS
