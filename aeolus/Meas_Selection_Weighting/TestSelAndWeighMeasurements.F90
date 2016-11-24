program TestSelAndWeighMeasurements
  !  #[ description
  !
  ! A test program to do some basic testing on the
  ! Select_And_Weigh_Measurements module, without the need to
  ! read any datafiles.
  !
  ! Created 22-Jul-2011 by J. de Kloe (KNMI)
  !
  ! Modifications
  ! 22-Jul-2011 J. de Kloe  Initial version
  ! 01-Sep-2011 J. de Kloe  adapted to interface changes
  ! 13-Sep-2011 J. de Kloe  adapted to interface changes
  ! 24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  ! 01-Dec-2011 J. de Kloe  adapted to changes in the workingdata structure
  ! 12-Dec-2011 J. de Kloe  adapted to changes in the workingdata structure
  ! 10-Jan-2012 J. de Kloe  bugfix: remove use of uninitialised L2B fields
  ! 30-Jan-2012 J. de Kloe  adapted to changes in the workingdata structure
  ! 03-Feb-2012 J. de Kloe  adapted to changes in the workingdata structure
  ! 27-Feb-2012 J. de Kloe  clean-up of error handlers
  ! 08-mar-2012 J. de kloe  adapted to interface changes
  ! 02-Nov-2012 J. de Kloe  remove unused use imports
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Select_And_Weigh_Measurements, only: &
       Select_And_Weigh_Rayleigh_Meas, Select_And_Weigh_Mie_Meas, &
       LogWrite_RayleighSelectionMap,  LogWrite_MieSelectionMap
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
       Scat_Ratio_from_L1B_Mie, Scat_Ratio_One_If_No_Mie, &
       Class_Backscat_Ratio, &
       Init_L2B_AuxPar_Data, Init_L2B_AuxPar, Delete_L2B_AuxPar
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
       AllocateMeasLevelData, AllocateRaylGroupResults, &
       AllocateMieGroupResults, DeleteWorkingData !, PrintWorkingData
  USE L2B_Parameters, only: no_classification_possible, &
       classified_as_cloud, classified_as_no_cloud!, &
  USE L2B_Meas_PCD_ADS, only: L1B_Rayl_Bin_OK, L1B_Mie_Bin_OK, &
       L1B_Rayl_Bin_Invalid, L1B_Mie_Meas_Invalid_Ref_Pulses
  USE EE_CFI_Datatypes, only: FAdoxy, missing_indicator_FAdoxy
  !     IntAus

  !support modules
  USE ErrorHandler, only: no_error
  USE Logging, only: logmsg,log_debug,Init_Logging, catch_error
  !                  log_progress,log_warn,log_info,log_error, 
  USE AeolusConstants, only: N_range_gates
  !  #]
  !  #[ variables and parameters
  implicit none

  TYPE(WorkingDataType)   :: WorkingData
  TYPE(L2B_AuxPar_Type)   :: L2B_AuxPar
  integer :: error_flag, m, r, status

  ! constants
  integer, parameter :: N_Meas = 14 ! number of meas. per BRC
  !  #]
  !  #[ init and prepare input test data
  error_flag = no_error

  call Init_Logging("DEBUG","NOOP",error_flag)
  call catch_error(error_flag, "Init_Logging")

  ! define the input data structures
  call InitWorkingData(WorkingData)

  call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
  call catch_error(error_flag, "AllocateMeasLevelData")
  
  call AllocateRaylGroupResults(WorkingData, 1, error_flag)
  call catch_error(error_flag, "AllocateRaylGroupResults")

  call AllocateMieGroupResults(WorkingData, 1, error_flag)
  call catch_error(error_flag, "AllocateMieGroupResults")

  call Init_L2B_AuxPar(L2B_AuxPar,error_flag)
  call catch_error(error_flag, "Init_L2B_AuxPar")

  allocate(L2B_AuxPar%Data,stat=status)

  call Init_L2B_AuxPar_Data(L2B_AuxPar%Data,error_flag)
  call catch_error(error_flag, "Init_L2B_AuxPar_Data")

  ! fill the input data structures with dummy data
  L2B_AuxPar%Data%WVM_Params%Classification_Params%&
                  Classification_Type_Rayleigh = Class_Backscat_Ratio
  L2B_AuxPar%Data%WVM_Params%Classification_Params%&
                  Classification_Type_Mie      = Class_Backscat_Ratio

  meas_loop: DO m=1,N_meas
     rangegateloop: DO r=1,N_range_gates
        WorkingData%Meas_Level_Data(m)%&
             RayleighMeas%RangeGate(r)%class = classified_as_no_cloud
        WorkingData%Meas_Level_Data(m)%&
             MieMeas%RangeGate(r)%class = classified_as_no_cloud
        if ( (r .eq. 12) .or. (r .eq. 13) ) then
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%class = &
                classified_as_cloud
           WorkingData%Meas_Level_Data(m)%&
                MieMeas%RangeGate(r)%class = &
                classified_as_cloud
        end if
        if ( (m .eq. 7) .or. (m .eq. 8) ) then
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%class = &
                no_classification_possible
           WorkingData%Meas_Level_Data(m)%&
                MieMeas%RangeGate(r)%class = &
                no_classification_possible
        end if

        WorkingData%Meas_Level_Data(m)%&
             RayleighMeas%RangeGate(r)%&
             Applied_ScatRatio_Method = Scat_Ratio_from_L1B_Mie
        WorkingData%Meas_Level_Data(m)%&
             MieMeas%RangeGate(r)%&
             Applied_ScatRatio_Method = Scat_Ratio_from_L1B_Mie
        if ( (r .eq. 1) .or. (r .eq. 2) ) then
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%&
                Applied_ScatRatio_Method = Scat_Ratio_One_If_No_Mie
        end if

        WorkingData%Meas_Level_Data(m)%&
             RayleighMeas%RangeGate(r)%selected_scattering_ratio = 1._FAdoxy
        WorkingData%Meas_Level_Data(m)%&
             MieMeas%RangeGate(r)%selected_scattering_ratio      = 1._FAdoxy
        if ( (m .eq.  1) .or. (m .eq.  2) .or. &
             (m .eq. 13) .or. (m .eq. 14)     ) then
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%selected_scattering_ratio = &
                missing_indicator_FAdoxy
           WorkingData%Meas_Level_Data(m)%&
                MieMeas%RangeGate(r)%selected_scattering_ratio = &
                missing_indicator_FAdoxy
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%class = &
                no_classification_possible
           WorkingData%Meas_Level_Data(m)%&
                MieMeas%RangeGate(r)%class = &
                no_classification_possible
        end if

        WorkingData%Meas_Level_Data(m)%L1B_Input_Screening%Rayl_Meas%&
             Bin_Screening(r)%Bin_QC = L1B_Rayl_Bin_OK
        WorkingData%Meas_Level_Data(m)%L1B_Input_Screening%Mie_Meas%&
             Bin_Screening(r)%Bin_QC = L1B_Mie_Bin_OK

        if ( (r .eq. 23) .or. (r .eq. 24) ) then
           WorkingData%Meas_Level_Data(m)%L1B_Input_Screening%Rayl_Meas%&
                Bin_Screening(r)%Bin_QC = L1B_Rayl_Bin_Invalid
           WorkingData%Meas_Level_Data(m)%L1B_Input_Screening%Mie_Meas%&
                Bin_Screening(r)%Bin_QC = L1B_Mie_Meas_Invalid_Ref_Pulses
        end if

     END DO rangegateloop
  END DO meas_loop
  !  #]
  !  #[ test calling the actual algorithms
  meas_loop2: DO m=1,N_meas
     call logmsg(log_debug,"calling: Select_And_Weigh_Rayleigh_Meas")
     call Select_And_Weigh_Rayleigh_Meas(WorkingData, m, error_flag)
     call catch_error(error_flag, "Select_And_Weigh_Rayleigh_Meas")

     call logmsg(log_debug,"calling: Select_And_Weigh_Mie_Meas")
     call Select_And_Weigh_Mie_Meas(WorkingData, m, error_flag)
     call catch_error(error_flag, "Select_And_Weigh_Mie_Meas")

  END DO meas_loop2
  !  #]
  !  #[ display the results
  call LogWrite_RayleighSelectionMap(WorkingData, L2B_AuxPar, &
                                     "Rayleigh selection result",error_flag)
  call catch_error(error_flag, "LogWrite_RayleighSelectionMap")

  call LogWrite_MieSelectionMap(WorkingData, L2B_AuxPar, &
                                "Mie selection result",error_flag)
  call catch_error(error_flag, "LogWrite_MieSelectionMap")

  !call PrintWorkingData(WorkingData,"WorkingData",&
  !                      PrintAll=.true.,error_flag=error_flag)
  call catch_error(error_flag, "PrintWorkingData")

  !  #]
  !  #[ clean up
  call DeleteWorkingData(WorkingData, error_flag)
  call catch_error(error_flag, "DeleteWorkingData")
  
  call Delete_L2B_AuxPar(L2B_AuxPar)
  !  #]
  print *,"done"
end program TestSelAndWeighMeasurements
