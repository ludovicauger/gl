program TestConstructObs
  !  #[ Description
  !     A test program for the construct_obs module
  !
  ! created by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 06-Apr-2017 J. de Kloe  Initial version
  !
  !  #]
  !  #[ modules used
  USE parkind1, only: ! For compatability with ECMWF-IFS build.
  USE Construct_Obs, only: Construct_Rayleigh_Obs, Construct_Mie_Obs, &
       Print_Constr_Obs_Mie, Print_Constr_Obs_Rayleigh
  USE L2B_Parameters, only: no_classification_possible, &
       classified_as_cloud, classified_as_no_cloud
  USE Working_DataStructure, only: WorkingDataType,InitWorkingData, &
       MieRangeGateType,RayleighRangeGateType, &
       DeleteWorkingData, AllocateMeasLevelData, &
       AllocateMieGroupResults, AllocateRaylGroupResults
  USE EE_CFI_Datatypes,  only: maxval_IntAul
  
  ! support modules
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error, error_cmdline_options
  USE Logging, only: Init_Logging, program_abort, catch_error
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  integer :: error_flag, num_classes, nr_of_arguments
  character(len=256) :: channel, second_arg
  logical :: do_windindexoverflow_test
  logical :: do_profileindexoverflow_test
  !  #]
  !  #[ Program code
  error_flag = no_error
  num_classes = 0
  do_windindexoverflow_test = .false.
  do_profileindexoverflow_test = .false.
  
  call Init_Logging("DEBUG","NOOP",error_flag)
  call catch_error(error_flag,"Init_Logging")

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  if (nr_of_arguments .ne. 2) then
     print *,"incorrect number of commandline arguments: ", nr_of_arguments
     call print_usage_and_quit()
  end if

  call getarg_aeolus(1, channel)
  call getarg_aeolus(2, second_arg)

  ! input check
  if ( (channel .ne. '-mie') .and. &
       (channel .ne. '-rayleigh')       ) then
     print *,"incorrect first commandline argument: ["//trim(channel)//"]"
     call print_usage_and_quit()
  end if

  select case (trim(second_arg))
  case('0')
     num_classes = 0
  case('1')
     num_classes = 1
  case('2')
     num_classes = 2
  case('windindexoverflow')
     num_classes = 2
     do_windindexoverflow_test = .true.
  case('profileindexoverflow')
     num_classes = 2
     do_profileindexoverflow_test = .true.
  case default
     print *,"incorrect second commandline argument: ["//&
          trim(second_arg)//"]"
     call print_usage_and_quit()
  end select
  
  select case (channel)
  case('-mie')
     call Test_Construct_Mie_Obs(num_classes, do_windindexoverflow_test, &
                                 do_profileindexoverflow_test, error_flag)
     call catch_error(error_flag,"Test_Construct_Mie_Obs")
  case('-rayleigh')
     call Test_Construct_Rayleigh_Obs(num_classes, do_windindexoverflow_test, &
                                      do_profileindexoverflow_test, error_flag)
     call catch_error(error_flag,"Test_Construct_Rayleigh_Obs")
  end select
  !  #]
contains
  !------------------------------
  subroutine print_usage_and_quit()
    !  #[ print available command line options and quit
    print *,"Possible values are:"
    print *,"   -mie [0|1|2|windindexoverflow|profileindexoverflow]"
    print *,"   -rayleigh [0|1|2|windindexoverflow|profileindexoverflow]"

    error_flag = error_cmdline_options
    call program_abort(error_flag,"TestConstructObs")
    
  end subroutine print_usage_and_quit
    !  #]
  subroutine Test_Construct_Rayleigh_Obs(num_classes, &
       do_windindexoverflow_test, do_profileindexoverflow_test, error_flag)
    !  #[ execute tests on Construct_Rayleigh_Obs
    !
    ! inputs for Construct_Rayleigh_Obs:
    ! * a group with measurements that have already been classified
    !   at rangebin level, and has a weight > 0
    !
    ! test cases:
    ! no classes present
    ! 1 class    present
    ! 2 classes  present
    ! * some rangebins should have no classifications
    ! * some rangebins should have one classification
    ! * some rangebins should have 2 classifications
    ! 
    ! in case do_windindexoverflow_test switch is set:
    ! prepare workingdata to have a very large value of
    ! last_used_rayl_wind_result_id and trigger the overflow check
    ! for this variable
    ! 
    ! in case do_profileindexoverflow_test switch is set:
    ! prepare workingdata to have a very large value of
    ! last_used_rayl_profile_result_id and trigger the overflow check
    ! for this variable
    ! 
    ! output:
    ! a profile of observations for each class
    ! in which at least one rangebin has an observation (aka windresult)
    
    ! interface
    integer, intent(in)  :: num_classes
    logical, intent(in)  :: do_windindexoverflow_test
    logical, intent(in)  :: do_profileindexoverflow_test
    integer, intent(out) :: error_flag
    
    ! local variables
    integer               :: m, r, N_Meas, rayl_group_nr
    TYPE(WorkingDataType) :: WorkingData
    type(RayleighRangeGateType), pointer :: WD_RayleighRangeGate

    error_flag = no_error
    N_Meas = 5
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    if (error_flag .ne. no_error) return

    if (do_windindexoverflow_test) then
       ! do index overflow test
       WorkingData%last_used_rayl_wind_result_id = maxval_IntAul - 10
    end if
    
    if (do_profileindexoverflow_test) then
       ! do index overflow test
       WorkingData%last_used_rayl_profile_id = maxval_IntAul - 1
    end if
    
    DO m=1,N_meas
       DO r=2,N_range_gates-1
          WD_RayleighRangeGate => &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)
          
          ! fill working data fields with dummy data
          ! needed to run the different tests
          
          WD_RayleighRangeGate%class = no_classification_possible
          WD_RayleighRangeGate%weight = 0._r8_
          if ( (r+2*m .le. 10) .or. (r+2*m .ge. 20)) then
             if (num_classes .ge. 1) then
                WD_RayleighRangeGate%class = classified_as_no_cloud
                WD_RayleighRangeGate%weight = 1._r8_
             end if
          else
             if (num_classes .ge. 2) then
                WD_RayleighRangeGate%class = classified_as_cloud
                WD_RayleighRangeGate%weight = 1._r8_
             end if
          end if
       END DO
    END DO
    
    ! setup group information
    rayl_group_nr = 1
    call AllocateRaylGroupResults(WorkingData, 1, error_flag)
    if (error_flag .ne. no_error) return
    
    WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas = 1
    WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas  = N_meas
    
    call Construct_Rayleigh_Obs(WorkingData, rayl_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    call Print_Constr_Obs_Rayleigh(WorkingData, rayl_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    ! free allocated memory when done
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine Test_Construct_Rayleigh_Obs
    !  #]
  subroutine Test_Construct_Mie_Obs(num_classes, &
       do_windindexoverflow_test, do_profileindexoverflow_test, error_flag)
    !  #[ execute tests on Construct_Mie_Obs
    !
    ! inputs for Construct_Mie_Obs:
    ! * a group with measurements that have already been classified
    !   at rangebin level, and has a weight > 0
    !
    ! test cases:
    ! no classes present
    ! 1 class    present
    ! 2 classes  present
    ! * some rangebins should have no classifications
    ! * some rangebins should have one classification
    ! * some rangebins should have 2 classifications
    ! 
    ! in case do_windindexoverflow_test switch is set:
    ! prepare workingdata to have a very large value of
    ! last_used_mie_wind_result_id and trigger the overflow check
    ! for this variable
    ! 
    ! in case do_profileindexoverflow_test switch is set:
    ! prepare workingdata to have a very large value of
    ! last_used_mie_profile_result_id and trigger the overflow check
    ! for this variable
    ! 
    ! output:
    ! a profile of observations for each class
    ! in which at least one rangebin has an observation (aka windresult)
    
    ! interface
    integer, intent(in)  :: num_classes
    logical, intent(in)  :: do_windindexoverflow_test
    logical, intent(in)  :: do_profileindexoverflow_test
    integer, intent(out) :: error_flag
    
    ! local variables
    integer               :: m, r, N_Meas, mie_group_nr
    TYPE(WorkingDataType) :: WorkingData
    type(MieRangeGateType), pointer :: WD_MieRangeGate

    error_flag = no_error
    N_Meas = 5
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    if (error_flag .ne. no_error) return

    if (do_windindexoverflow_test) then
       ! do index overflow test
       WorkingData%last_used_mie_wind_result_id = maxval_IntAul - 10
    end if
    
    if (do_profileindexoverflow_test) then
       ! do index overflow test
       WorkingData%last_used_mie_profile_id = maxval_IntAul - 1
    end if
    
    DO m=1,N_meas
       DO r=2,N_range_gates-1
          WD_MieRangeGate => &
               WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)
          
          ! fill working data fields with dummy data
          ! needed to run the different tests
          
          WD_MieRangeGate%class = no_classification_possible
          WD_MieRangeGate%weight = 0._r8_
          if ( (r+2*m .le. 10) .or. (r+2*m .ge. 20)) then
             if (num_classes .ge. 1) then
                WD_MieRangeGate%class = classified_as_no_cloud
                WD_MieRangeGate%weight = 1._r8_
             end if
          else
             if (num_classes .ge. 2) then
                WD_MieRangeGate%class = classified_as_cloud
                WD_MieRangeGate%weight = 1._r8_
             end if
          end if
       END DO
    END DO
    
    ! setup group information
    mie_group_nr = 1
    call AllocateMieGroupResults(WorkingData, 1, error_flag)
    if (error_flag .ne. no_error) return
    
    WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas = 1
    WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas  = N_meas
    
    call Construct_Mie_Obs(WorkingData, mie_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    call Print_Constr_Obs_Mie(WorkingData, mie_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    ! free allocated memory when done
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine Test_Construct_Mie_Obs
    !  #]
  !------------------------------
end program TestConstructObs
