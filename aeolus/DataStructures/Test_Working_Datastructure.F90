program Test_Working_DataStructure
  !  #[ Description
  !     a simple test program to test the Working_DataStructure module
  !     created:     15-Aug-2006, by: J. de Kloe, KNMI
  !
  ! Modifications:
  !   16-Jan-2008 J. de Kloe  phase out integer kind i_
  !   23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  !   01-Sep-2011 J. de Kloe  adapted to interface changes
  !   16-Nov-2011 J. de Kloe  change IntAs to IntAus in a number of places,
  !                           for counters that never can become negative.
  !   01-Dec-2011 J. de Kloe  adapted to rework of workingdata struct
  !   14-Dec-2011 J. de Kloe  adapted to rework of workingdata struct
  !   26-Jan-2012 J. de Kloe  adapted to rework of workingdata struct
  !   02-Feb-2012 J. de Kloe  adapted to rework of workingdata struct
  !   02-Nov-2012 J. de Kloe  remove unused use imports
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Working_Datastructure, only: WorkingDataType, InitWorkingData, &
       DeleteWorkingData, PrintMieRangeGate, PrintMieMeasurement, &
       PrintRayleighRangeGate, PrintRayleighMeasurement, PrintWorkingData, &
       AllocateAMDinputScreening, AllocateMeasLevelData, &
       AllocateMieGroupResults, AllocateRaylGroupResults, MieProfileType, &
       AddMieProfileToGroup, AddMieWindResultToGroup, MieWindResultType, &
       RayleighProfileType, RayleighWindResultType, PrintMieGroupResults, &
       AddRaylProfileToGroup, AddRaylWindResultToGroup, PrintRaylGroupResults
!  USE ErrorHandler, only: no_error
  USE Logging, only: catch_error
  !  #]
  !  #[ variables and parameters
  implicit none

  TYPE(WorkingDataType) :: WorkingData
  TYPE(MieProfileType), pointer :: new_MieProfile
  TYPE(MieWindResultType), pointer :: new_Mie_wind_result
  TYPE(RayleighProfileType), pointer :: new_RayleighProfile
  TYPE(RayleighWindResultType), pointer :: new_Rayleigh_wind_result

  integer :: error_flag
  integer :: i, j, k, wind_cnt, prof_cnt

  integer, parameter :: nr_of_measurements = 7
  integer, parameter :: nr_of_AMD_profiles = 3

!  integer, parameter :: N_Obs_Mie_Max      =  5
!  integer, parameter :: N_Obs_Rayleigh_Max =  3

  integer, parameter :: nr_of_mie_groups      = 3
  integer, parameter :: nr_of_rayleigh_groups = 2
  !  #]
  !  #[ program code
  print *,"--------------------------"
  print *,"test Working_DataStructure"
  print *,"--------------------------"

  call InitWorkingData(WorkingData)

  call AllocateAMDinputScreening(WorkingData,nr_of_AMD_profiles,error_flag)
  call catch_error(error_flag,"AllocateAMDinputScreening")

  call AllocateMeasLevelData(WorkingData, nr_of_measurements,error_flag)
  call catch_error(error_flag,"AllocateMeasLevelData")

  call AllocateMieGroupResults(WorkingData, nr_of_mie_groups, &
                               error_flag)
  call catch_error(error_flag,"AllocateMieGroupResults")

  prof_cnt = 0
  wind_cnt = 0
  do i=1,nr_of_mie_groups
     do j=1,nr_of_mie_groups+1
        prof_cnt = prof_cnt + 1
        call AddMieProfileToGroup(WorkingData%Mie_Group_Results(i),&
                                  new_MieProfile,error_flag)
        call catch_error(error_flag,"AddMieProfileToGroup")
        new_MieProfile%profile_id = prof_cnt

        do k=1,2
           wind_cnt = wind_cnt+1
           call AddMieWindResultToGroup(WorkingData%Mie_Group_Results(i),&
                new_MieProfile,new_Mie_wind_result,k+15,error_flag)
           call catch_error(error_flag,"AddMieWindResultToGroup")
           new_Mie_wind_result%wind_result_id = wind_cnt
        end do
     end do
  end do

  call AllocateRaylGroupResults(WorkingData, nr_of_rayleigh_groups, &
                                error_flag)
  call catch_error(error_flag,"AllocateRaylGroupResults")

  prof_cnt = 0
  wind_cnt = 0
  do i=1,nr_of_rayleigh_groups
     do j=1,nr_of_rayleigh_groups+1
        prof_cnt = prof_cnt + 1
        call AddRaylProfileToGroup(WorkingData%Rayleigh_Group_Results(i),&
                                   new_RayleighProfile,error_flag)
        call catch_error(error_flag,"AddRaylProfileToGroup")
        new_RayleighProfile%profile_id = prof_cnt

        do k=1,2
           wind_cnt = wind_cnt+1
           call AddRaylWindResultToGroup(WorkingData%Rayleigh_Group_Results(i),&
                new_RayleighProfile,new_Rayleigh_wind_result,k+15,error_flag)
           call catch_error(error_flag,"AddRayleighWindResultToGroup")
           new_Rayleigh_wind_result%wind_result_id = wind_cnt
        end do
     end do
  end do

  print *,"structure is initialised"

  print *,"--------------------------"
  print *,"testing PrintMieRangeGate:"
  print *,"--------------------------"
  call PrintMieRangeGate(&
       WorkingData%Meas_Level_Data(1)%MieMeas%Rangegate(1),&
       PrintAll=.false.,&
       prefix="WorkingData%Meas_Level_Data(1)%MieMeas%Rangegate(1)",&
       error_flag=error_flag)
  call catch_error(error_flag,"PrintMieRangeGate")

  print *,"-------------------------------"
  print *,"testing PrintRayleighRangeGate:"
  print *,"-------------------------------"
  call PrintRayleighRangeGate(&
       WorkingData%Meas_Level_Data(1)%RayleighMeas%Rangegate(1),&
       "WorkingData%Meas_Level_Data(1)%RayleighMeas%Rangegate(1)",error_flag)
  call catch_error(error_flag,"PrintRayleighRangeGate")

  print *,"----------------------------"
  print *,"testing PrintMieMeasurement:"
  print *,"----------------------------"
  call PrintMieMeasurement(&
       WorkingData%Meas_Level_Data(1)%MieMeas,&
       "WorkingData%Meas_Level_Data(1)%MieMeas",.false.,error_flag)
  call catch_error(error_flag,"PrintMieMeasurement")

  print *,"---------------------------------"
  print *,"testing PrintRayleighMeasurement:"
  print *,"---------------------------------"
  call PrintRayleighMeasurement(&
       WorkingData%Meas_Level_Data(1)%RayleighMeas,&
       "WorkingData%Meas_Level_Data(1)%RayleighMeas",.false.,error_flag)
  call catch_error(error_flag,"PrintRayleighMeasurement")

  print *,"---------------------------------"
  print *,"testing PrintMieGroupResults:"
  print *,"---------------------------------"
  call PrintMieGroupResults(WorkingData%Mie_Group_Results(3),&
                            "WorkingData%Mie_Group_Results(3)",&
                            .true.,error_flag)
  call catch_error(error_flag,"PrintMieGroupResults")

  print *,"---------------------------------"
  print *,"testing PrintRaylGroupResults:"
  print *,"---------------------------------"
  call PrintRaylGroupResults(WorkingData%Rayleigh_Group_Results(2),&
                             "WorkingData%Rayleigh_Group_Results(2)",&
                             .true.,error_flag)
  call catch_error(error_flag,"PrintRaylGroupResults")

  print *,"---------------------------------"
  print *,"testing PrintWorkingData:"
  print *,"---------------------------------"
  call PrintWorkingData(WorkingData,"WorkingData",.false.,error_flag)
  call catch_error(error_flag,"PrintWorkingData")

  print *,"---------------------------------"
  print *,"deleting datastructure"
  print *,"---------------------------------"
  call DeleteWorkingData(WorkingData, error_flag)
  call catch_error(error_flag,"DeleteWorkingData")
  
  print *,"test ended succesfull"
  !  #]
end program Test_Working_DataStructure
