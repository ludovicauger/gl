program TestClassification
  !  #[ Description:
  !     A test program for the Classification module

! REMARKS/TODO:
! -currently this test program tests the Classification,
!  and Meas_Selection_Weighting and ConstructObservations
!  modules.
!  Should we clean this and split this in 3 programs? JK.
! -currently the Classification and ConstructObservations
!  modules are both located in the Classification directory.
! -Should we clean this and give ConstructObservations
!  its own directory? JK.

  !   
  !  created:     08-04-2005, by: J. de Kloe, KNMI
  !
  !  Modifications:
  !  23-Jun-2006 J. de Kloe adapted to interface changes in 
  !                         OpticalProperties
  !  09-Aug-2006 J. de Kloe updated to changes in the Classification module
  !  17-Aug-2006 P. Poli    removed obsolete variables
  !  06-Oct-2006 J. de Kloe added use of WorkingDataType
  !  23-Oct-2006 D. Tan     Use of WorkingDataType for old L2B-working
  !  24-Apr-2007 J. de Kloe phase out the SummaryVars code
  !  28-Aug-2007 D. Tan     Remove reference to obsolete init routine.
  !  03-Sep-2007 P. Poli    Modified calls to Init_L... and Delete_L...
  !  04-Sep-2007 P. Poli    change L2BC_DataType to L2BC_BRC_DataType,
  !                         L1B_DataType to L1B_BRC_DataType
  !  05-Oct-2007 J. de Kloe added use of the new Meas_Selection_Weighting 
  !                         module
  !  26-Oct-2007 J. de Kloe removed 2 return statements in this main program
  !  16-Jan-2008 J. de Kloe phase out integer kind i_
  !  17-Jul-2008 J. de Kloe adapted to changed interface of
  !                         select_and_weigh_measurements
  !  10-Oct-2008 J. de Kloe added a missing deallocation
  !  23-Oct-2008 J. de Kloe adapted to changed InitWorkingdata call
  !  27-Oct-2008 J. de Kloe adapted interface of Init_L1B_BRC_DataStructure
  !  29-Mar-2011 J. de Kloe adapt to changed meas_map interface
  !  21-Jul-2011 J. de Kloe add looping on measurements
  !  01-Sep-2011 J. de Kloe adapted to several interface changes
  !  13-Sep-2011 J. de Kloe adapted to several interface changes
  !  14-Nov-2011 J. de Kloe add filling of the N_Meas_in_group and
  !                         N_BRC_in_group fields
  !  24-Nov-2011 J. de Kloe adapted to l2b_pcd changes
  !  02-Dec-2011 J. de Kloe adapted to changed workingdata
  !  12-Dec-2011 J. de Kloe adapted to changed workingdata
  !  02-Feb-2012 J. de Kloe adapted to changed workingdata
  !  23-Feb-2012 J. de Kloe adapted to interface changes
  !  27-Feb-2012 J. de Kloe cleanup L2B_AuxPar usage
  !  02-Nov-2012 J. de Kloe remove unused use imports
  !  06-Nov-2015 J. de Kloe adapt to new Opt.Prop. code by GJM
  !  15-Mar-2017 J. de Kloe adapt to modified interface of Opt.Prop. code
  !  06-Apr-2017 J. de Kloe largely rewritten and added several tests
  !  16-Jun-2017 J. de Kloe fix a small memory leak
  !
  !  #]
  !  #[ Modules used:
  USE Classification, only: InitClassification, &
       Classify_Mie_Meas_No_Clouds, Classify_Rayl_Meas_No_Clouds, &
       Classify_Mie_Meas_Backsc_Ratio, Classify_Rayl_Meas_Backsc_Ratio, &
       Classify_Mie_Ext_Threshold, Classify_Rayl_Ext_Threshold, &
       Classify_Rayl_Using_OptProp, Classify_Mie_Using_OptProp
  USE Construct_Obs, only:  Construct_Rayleigh_Obs, Construct_Mie_Obs, &
                            Print_Constr_Obs_Rayleigh, Print_Constr_Obs_Mie
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar, &
                                      Init_L2B_AuxPar_Data
  USE Working_DataStructure, only: WorkingDataType,InitWorkingData, &
       DeleteWorkingData, AllocateMeasLevelData, &
       AllocateMieGroupResults, AllocateRaylGroupResults, &
       AsciiWrite_WhichL2BObs_Map, &
       MieRangeGateType, RayleighRangeGateType
  USE EE_CFI_Datatypes, only: missing_indicator_FAdoxy
 !                             IntAuc, IntAus, & !, IntAul
  
  ! support modules
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error, error_allocate, error_cmdline_options
  USE ProfileInterpolate, only: profile_type, init_profile, delete_profile, &
                                interp_type_linear, extrap_type_linear
  USE Logging, only: Init_Logging, program_abort, catch_error
  USE lunmanager, only: fileunit_stdout
  USE AeolusConstants, only: N_range_gates

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  integer :: class_algo

  integer, parameter :: undefined_algo = 0
  integer, parameter :: no_clouds      = 1
  integer, parameter :: scatratio      = 2
  integer, parameter :: extiontion     = 3
  integer, parameter :: optprop        = 4
  
!  real(r8_)          :: Threshold_BackscatterRatio ! never used
  integer            :: error_flag
  integer            :: AllocStatus
  integer            :: m, r
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  
  ! define how the measurements are organised
  ! (test using 3 measurements consisting of 24 range gates each)
  integer, parameter :: N_meas = 3

  ! a struct to hold all necessary data for the processor
  TYPE(WorkingDataType)      :: WorkingData
  TYPE(profile_type)         :: BackscRatio_Thresh_Profile, Extinction_Thresh_Profile
  TYPE(L2B_AuxPar_Type)      :: L2B_AuxPar

  type(MieRangeGateType),      pointer :: WD_MieRangeGate
  type(RayleighRangeGateType), pointer :: WD_RayleighRangeGate
  !  #]
  !  #[ program code
  print *,"running testprogram: TestClassification"

  ! init
  error_flag = no_error
  class_algo = undefined_algo
  
  call Init_Logging("DEBUG","NOOP",error_flag)
  call catch_error(error_flag,"Init_Logging")

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0  
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     SELECT CASE (trim(current_argument))
     CASE ("-noclouds") 
        print *,"using the noclouds classification"
        class_algo = no_clouds
     CASE ("-scatratio")
        print *,"using scatratio threshold classification"
        class_algo = scatratio
     CASE ("-extinction")
        print *,"using extiontion threshold classification"
        class_algo = extiontion
     CASE ("-optprop")
        print *,"using optical properties based classification"
        class_algo = optprop
     CASE DEFAULT
        print *,"commandline argument not recognised: ",trim(current_argument)
        call print_usage()
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestClassification")
     END SELECT
     !  #]
  END DO

  if (class_algo .eq. undefined_algo) then
     print *,'You are required to select one algorithm using a commandline switch.'
     call print_usage()
     error_flag = error_cmdline_options
     call program_abort(error_flag,"TestClassification")
  end if

  ! initialise the modules used by the program

  ! note: in the actual processor this next init routine copies the different threshold
  ! profiles from the AUX_PAR datastructure into the specific profiles to be used.
  ! Since this test program defines its own threshold profiles, this step is not needed.
  !call InitClassification(ChoosenVerbosity=VerbosityError)

  ! initialise the data structures used by the program

  call Init_L2B_AuxPar(L2B_AuxPar, error_flag)
  call catch_error(error_flag,"Init_L2B_AuxPar")

  allocate(L2B_AuxPar%Data,STAT=AllocStatus)
  if (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"TestClassification")

  call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
  call catch_error(error_flag,"Init_L2B_AuxPar_Data")

  
  ! define a dummy threshold profile with value 2.0 everywhere
  call init_profile(BackscRatio_Thresh_Profile,&
       (/0._r8_,30.e3_r8_/),(/2._r8_,2._r8_/),2, &
       "BackscRatio_Thresh_Profile", error_flag, &
       interpolation_type      = interp_type_linear,&
       extrapolation_type_down = extrap_type_linear,&
       extrapolation_type_up   = extrap_type_linear)
  call catch_error(error_flag,"init_profile")
  
  ! define a dummy threshold profile with value 0.5 everywhere
  call init_profile(Extinction_Thresh_Profile,&
       (/0._r8_,30.e3_r8_/),(/0.5_r8_,0.5_r8_/),2, &
       "Extinction_Thresh_Profile", error_flag, &
       interpolation_type      = interp_type_linear,&
       extrapolation_type_down = extrap_type_linear,&
       extrapolation_type_up   = extrap_type_linear)
  call catch_error(error_flag,"init_profile")
  
  call InitWorkingData(WorkingData)
  
  call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
  call catch_error(error_flag,"AllocateMeasLevelData")
  
  DO m=1,N_meas
     DO r=1,N_range_gates
        WD_RayleighRangeGate => WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)
        WD_MieRangeGate      => WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)
        
        ! fill working data fields with dummy data
        ! needed to run the different classification algorithms

        ! 0.5 km bins between 0 and 12 km
        WD_MieRangeGate%alt_bottom_from_geoid      = 0.5_r8_*(r-1)
        WD_MieRangeGate%alt_top_from_geoid         = 0.5_r8_*r
        
        ! 1.0 km bins between 0 and 24 km
        WD_RayleighRangeGate%alt_bottom_from_geoid = 1._r8_*(r-1)
        WD_RayleighRangeGate%alt_top_from_geoid    = 1._r8_*r
        
        ! (for m=1) linear increase from 1.15 upto 2.30 in steps of 0.05
        WD_MieRangeGate%selected_scattering_ratio      = 1._r8_ + 0.1_r8_*m + 0.05_r8_*r
        ! (for m=1) linear increase from 1.3 upto 3.6 in steps of 0.1
        WD_RayleighRangeGate%selected_scattering_ratio = 1._r8_ + 0.2_r8_*m + 0.1_r8_*r

        ! (for m=1) linear increase from 0.24 upto 0.70 in steps of 0.02
        WD_MieRangeGate%extinction      = 0.2_r8_ + 0.02_r8_*m + 0.02_r8_*r
        ! (for m=1) linear increase from 0.14 upto 0.6 in steps of 0.02
        WD_RayleighRangeGate%extinction = 0.1_r8_ + 0.02_r8_*m + 0.02_r8_*r

        WD_MieRangeGate%Layer_present    = .false.
        WD_RayleighRangeGate%layer_nbins = 0

        ! manually insert a layer as test
        if ( (r+2*m .gt. 10) .and. (r+2*m .lt. 15) ) then
           WD_MieRangeGate%Layer_present    = .true.
           WD_RayleighRangeGate%layer_nbins = 1
        end if
        
        ! insert some missing input values to test correct handling of these
        if ((m .eq. 2) .and. (r .eq. 1)) then
           WD_MieRangeGate%selected_scattering_ratio      = missing_indicator_FAdoxy
           WD_RayleighRangeGate%selected_scattering_ratio = missing_indicator_FAdoxy
           WD_MieRangeGate%extinction                     = missing_indicator_FAdoxy
           WD_RayleighRangeGate%extinction                = missing_indicator_FAdoxy
        end if
     END DO
  END DO

  !
 
  DO m=1,N_meas

     select case(class_algo)
     case(no_clouds)
        ! switch to no-clouds for all rangebins
        call Classify_Mie_Meas_No_Clouds(WorkingData, m)
        call Classify_Rayl_Meas_No_Clouds(WorkingData, m)
     case(scatratio)
        call Classify_Mie_Meas_Backsc_Ratio(WorkingData, m, &
                                            BackscRatio_Thresh_Profile, &
                                            error_flag)
        call catch_error(error_flag,"Classify_Mie_Meas_Backsc_Ratio")
        call Classify_Rayl_Meas_Backsc_Ratio(WorkingData, m, &
                                             BackscRatio_Thresh_Profile, &
                                             error_flag)
        call catch_error(error_flag,"Classify_Rayl_Meas_Backsc_Ratio")
     case(extiontion)
        call Classify_Mie_Ext_Threshold(WorkingData, m, &
                                        Extinction_Thresh_Profile,&
                                        error_flag)
        call catch_error(error_flag,"Classify_Mie_Ext_Threshold")
        call Classify_Rayl_Ext_Threshold(WorkingData, m, &
                                         Extinction_Thresh_Profile,&
                                         error_flag)
        call catch_error(error_flag,"Classify_Rayl_Ext_Threshold")
     case(optprop)
        call Classify_Rayl_Using_OptProp(WorkingData, m, error_flag)
        call catch_error(error_flag,"Classify_Rayl_Using_OptProp")
        call Classify_Mie_Using_OptProp(WorkingData, m, error_flag)
        call catch_error(error_flag,"Classify_Mie_Using_OptProp")
     end select

     ! print the results
     write(fileunit_stdout,"(a,i2,1x,a)",advance="no") "Mie,  m=",m, "class="
     DO r=1,24
        write(fileunit_stdout,"(1x,i1)",advance="no") &
             WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%class
     END DO
     print *,""
     
     write(fileunit_stdout,"(a,i2,1x,a)",advance="no") "Rayl, m=",m, "class="
     DO r=1,24
        write(fileunit_stdout,"(1x,i1)",advance="no") &
             WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%class
     END DO
     print *,""
     
  END DO

  ! reminder:
  print *,'not_yet_classified         = 0'
  print *,'classified_as_cloud        = 1'
  print *,'classified_as_no_cloud     = 2'
  print *,'no_classification_possible = 9'
  
  ! free allocated memory when done
  call DeleteWorkingData(WorkingData, error_flag)
  call catch_error(error_flag,"DeleteWorkingData")

  call delete_profile(BackscRatio_Thresh_Profile, error_flag)
  call catch_error(error_flag,"delete_profile")

  call delete_profile(Extinction_Thresh_Profile, error_flag)
  call catch_error(error_flag,"delete_profile")
  
  deallocate(L2B_AuxPar%Data)

  !  #]
contains
  subroutine print_usage()
    !  #[ print available command line options
    print *,"Possible values are:"
    print *,"   -noclouds"
    print *,"   -scatratio"
    print *,"   -extinction"
    print *,"   -optprop"
  end subroutine print_usage
    !  #]
end program TestClassification
