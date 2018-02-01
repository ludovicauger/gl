program TestOpticalProperties
  !  #[ Description:
  !     A test program for the OpticalProperties module
  !   
  !     created:     05-01-2006, by: J. de Kloe
  !
  ! Modifications:
  !  23-Jun-2006 J. de Kloe  updated to new interface of Opt.Prop. module
  !  05-Oct-2006 J. de Kloe  added use of WorkingDataType
  !  23-Oct-2006 D. Tan      Use of WorkingDataType for old L2B-working
  !  24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  !  28-Aug-2007 D. Tan      Phase out obsolete init routine.
  !  03-Sep-2007 P. Poli     Modified calls to Init_L1B_ and Delete_L1B_
  !  04-Sep-2007 P. Poli     change L1B_DataType to L1B_BRC_DataType
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_
  !  23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  !  27-Oct-2008 J. de Kloe  adapted to use new interface of 
  !                          Init_L1B_BRC_DataStructure
  !  21-Jul-2011 J. de Kloe  adapt to changed interface in opticalproperties.F90
  !  01-Sep-2011 J. de Kloe  adapted to interface changes
  !  01-Dec-2011 J. de Kloe  adapted to changes in the workingdata structure
  !  08-Dec-2011 J. de Kloe  adapted to changes in the opticalproperties module
  !  04-Jan-2012 J. de Kloe  adapted to changes in the workingdata structure
  !  11-Jan-2012 J. de Kloe  small bugfix in filling of scatratio
  !  27-Feb-2012 J. de Kloe  remove 2 unused parameters
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  10-Feb-2014 J. de Kloe  make method types consistent
  !  06-Nov-2015 J. de Kloe  adapt to new Opt.Prop. code (OPC) by GJM
  !  20-Jan-2016 J. de Kloe  add some REALACC statements
  !                          and adapt to small interface change
  !  06-Sep-2016 Marseille   Include latest version of OPC in recent L2B version
  !                          and reading of the AUX_CAL file
  !  15-Mar-2017 J. de Kloe  adapt to modified interface of Opt.Prop. code
  !  14-Apr-2017 J. de Kloe  remove Lite code
  !  13-Jul-2017 J. de Kloe  introduce handle_optical_properties
  !
  !  #]
  !  #[ Modules used:
  USE OpticalProperties, only: InitOpticalProperties, CloseOpticalProperties, &
       handle_optical_properties

  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar_Data, &
       Optical_Properties_Params_type, &
       Scat_Ratio_from_L1B_Mie, Scat_Ratio_from_L1B_Mie_refined, &
       Scat_Ratio_from_RaylOnly, Scat_Ratio_Dont_Use,&
       Get_Scat_Ratio_Method_Text, &
       PartExt_Method_Iterative, PartExt_Method_Dont_Use,&
       Get_PartExt_Method_Text, &
       MolExt_Method_Parametrised, MolExt_Method_Proper, &
       MolExt_Method_Dont_Use, Get_MolExt_Method_Text
  
  ! a routine to define the globally used L1B data struct
  USE L1B_DataStructure, only: L1B_BRC_DataType, Init_L1B_BRC_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE L1B_PCD_ADS, only: Init_L1B_PCD_ADS, Delete_L1B_PCD_ADS
  USE Working_Datastructure, only: WorkingDataType,InitWorkingData, &
       DeleteWorkingData, AllocateMeasLevelData, AllocateRaylGroupResults
                                   !, PrintWorkingData
  ! USE EE_CFI_Datatypes, only: IntAuc, & ! IntAus, IntAul, &
  !                             missing_indicator_FAdoxy
  USE MolScat,  only: get_ref_mol_scat ! InitMolScatModule, 

  ! support modules
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: r8_
  ! , missing_real,missing_indicator_integer,missing_indicator_real
  USE ErrorHandler, only: no_error, error_programming, error_cmdline_options !, &
                          !error_opening_file, error_reading_file, error_allocate, 
  USE logging, only: program_abort,Init_Logging,logmsg !,log_debug

  ! for debugging only
  USE Working_Datastructure, only: PrintWorkingData

  ! Needed for reading AUX_CAL
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure, Check_CAL_DS_with_Dummy_data
  USE ReadAuxCaldata, only: ReadAuxCalfile, InitReadAuxCalfileModule
  USE OpticalProperties, only:get_ray_calib_from_auxcal

  ! Needed for interpolation of AUX_CAL
  USE LUT_RayCalib_handling, only: copy_AUXCAL_data
  
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  character(len=256) :: filename,filename_auxcal
  integer            :: error_flag
  integer            :: nr_BRCs_available
  integer            :: read_which_BRC
  integer            :: N_meas !, m
  integer            :: rayl_group_nr
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  character(len=256) :: scatteringratio_type
  character(len=256) :: molext_type
  character(len=256) :: partext_type
  !real(r8_)          :: alt_mid
  logical            :: is_LIPAS
  type(Optical_Properties_Params_type) :: Optical_Properties_Params
  integer, parameter :: N_meas_max    = 30 ! max used nr of meas. per BRC
  
  ! a struct to hold all necessary data for the processor
  TYPE(WorkingDataType)      :: WorkingData
  TYPE(AuxCal_DataType)      :: AuxCal

  character(len=100) :: partext_method_text, molext_method_text
  character(len=100) :: scat_ratio_method_text, scat_ratio_method_text2

  logical :: Extinction_Needed, BackscatterRatio_Needed
  
  ! activate this to allow model wind (u,v) as input for the
  ! optical properties routines
  logical :: allow_use_of_model_wind = .false.
  
  !  #]
  !  #[ program code
  print *,"running testprogram: TestClassification"

  ! init
  error_flag = no_error
  Extinction_Needed = .true.
  BackscatterRatio_Needed = .true.
  
  call Init_Logging("DEBUG","NOOP",error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  N_meas = N_meas_max
  call InitOpticalProperties()
  ! replaces: call InitMolScatModule()
  
  ! set defaults
  ! manually fill the relevant AuxPar fields,
  ! so we don't have to read a full AuxPar file in this test program
  Optical_Properties_Params%ScatRatio_Method = Scat_Ratio_from_L1B_Mie
  Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_Dont_Use
  Optical_Properties_Params%PartExt_Method = PartExt_Method_Iterative
  Optical_Properties_Params%MolExt_Method = MolExt_Method_Proper
  Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1 = 10._r8_ ! [km]
  Optical_Properties_Params%k_power = 0.5_r8_
  !Optical_Properties_Params%FP_Xtalk_factor = 
  Optical_Properties_Params%window_width_x = 5
  Optical_Properties_Params%window_width_y = 1
  ! For calibration, the default setting is to make use of AUX_CAL.
  ! In principle, this should be better than calculating it from
  ! Rayleigh channel top bin (noisy) data.
  Optical_Properties_Params%calibr_from_auxcal = .true.
  ! For the cross-talk factor, the default setting is to make use of AUX_CAL.
  ! In principle, this should be better than calculating it from the
  ! optical properties code.
  Optical_Properties_Params%xtalk_from_auxcal = .true.
  Optical_Properties_Params%Apply_Median_Filter = .true.
  ! to be added to Optical_Properties_Params
  !  do_feature_detect_2D = .true.
  !  FP_On_Upper_Bin_Std_Threshold = 3._r8_

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  print *,"nr_of_arguments: ",nr_of_arguments
  current_argument_nr = 0  
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments

     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     print*,'current_argument ',trim(current_argument)
     SELECT CASE (trim(current_argument))
     CASE("-ScatteringRatio")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -ScatteringRatio option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,scatteringratio_type)
        select case (scatteringratio_type)
        case("L1BMie")
            Optical_Properties_Params%ScatRatio_Method = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
            Optical_Properties_Params%ScatRatio_Method = Scat_Ratio_from_L1B_Mie_refined
        case("RaylOnly")
           ! this is the new Optical Properties code
            Optical_Properties_Params%ScatRatio_Method = Scat_Ratio_from_RaylOnly
        case("DontUse")
           print *,"ERROR: the DontUse switch is only usefull for the"
           print *,"fall-back method, not for the 1st choice method !!"
           print *,"Update the L2B_Proc_Settings module if you really need"
           print *,"the option to switch off this calculation..."
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        case default
           print *,"unrecognised scatteringratio type: ",&
                trim(scatteringratio_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        call Get_Scat_Ratio_Method_Text(Optical_Properties_Params%ScatRatio_Method, &
                                        Scat_Ratio_Method_Text,error_flag)
        if (error_flag .ne. no_error) then
           print *,"error in: Get_Scat_Ratio_Method_Text"
           error_flag = error_programming
           call program_abort(error_flag,"Get_Scat_Ratio_Method_Text")
        end if
        print *,'using scatteringratio type: '//trim(Scat_Ratio_Method_Text)
        !  #]
     CASE("-ScatteringRatio2")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -ScatteringRatio2 option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,scatteringratio_type)
        select case (scatteringratio_type)
        case("L1BMie")
           Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
           Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie_refined
        case("RaylOnly")
           ! this is the new Optical Properties code
           Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_from_RaylOnly
        case("DontUse")
           Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_Dont_Use
        case default
           print *,"unrecognised scatteringratio2 type: ",&
                trim(scatteringratio_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        call Get_Scat_Ratio_Method_Text(Optical_Properties_Params%ScatRatio_Method2, &
                                        Scat_Ratio_Method_Text2, error_flag)
        if (error_flag .ne. no_error) then
           print *,"error in: Get_Scat_Ratio_Method_Text"
           error_flag = error_programming
           call program_abort(error_flag,"Get_Scat_Ratio_Method_Text")
        end if
        print *,'using scatteringratio2 type: '//trim(Scat_Ratio_Method_Text2)
        !  #]
     CASE("-MolExt")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -MolExt option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,molext_type)
        select case (molext_type)
        case("Parametrised")
           Optical_Properties_Params%MolExt_Method = MolExt_Method_Parametrised
        case("Proper")
           Optical_Properties_Params%MolExt_Method = MolExt_Method_Proper
        case("DontUse")
           Optical_Properties_Params%MolExt_Method = MolExt_Method_Dont_Use
        case default
           print *,"unrecognised MolExt method: ",&
                trim(molext_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        call Get_MolExt_Method_Text(Optical_Properties_Params%MolExt_Method, &
                                    MolExt_Method_Text, error_flag)
         if (error_flag .ne. no_error) then
           print *,"error in: MolExt_Method_Text"
           error_flag = error_programming
           call program_abort(error_flag,"MolExt_Method_Text")
        end if
        print *,'using MolExt method: '//trim(MolExt_Method_Text)
        !  #]
     CASE("-PartExt")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -PartExt option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,partext_type)
        select case (partext_type)
        case("Iterative")
           ! this gets the extinction from the Rayleigh channel
           ! through the new Optical Properties code
           Optical_Properties_Params%PartExt_Method = PartExt_Method_Iterative
        case("DontUse")
           Optical_Properties_Params%PartExt_Method = PartExt_Method_Dont_Use
        case default
           print *,"unrecognised PartExt method: ",&
                trim(partext_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        call Get_PartExt_Method_Text(Optical_Properties_Params%PartExt_Method, &
                                     PartExt_Method_Text, error_flag)
        if (error_flag .ne. no_error) then
           print *,"error in: Get_PartExt_Method_Text"
           error_flag = error_programming
           call program_abort(error_flag,"Get_PartExt_Method_Text")
        end if
        print *,'using PartExt method: '//trim(PartExt_Method_Text)
        !  #]
     CASE DEFAULT
        print *,"commandline argument not recognised: ",trim(current_argument)
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestOpticalProperties")
     END SELECT
     !  #]
  END DO

  IF (Optical_Properties_Params%calibr_from_auxcal) THEN

     call Init_AuxCal_DataStructure(AuxCal, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AuxCal_DataStructure")  

     call InitReadAuxCalfileModule(error_flag=error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"InitReadAuxCalfileModule")

     ! filename without extension. Both the .HDR and .DBL are needed
     filename_auxcal = "auxcal"

     ! check availability of AUX_CAL file and read if available
     call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag)
     !call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag, Only_DBL=.true.)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag, "ReadAuxCalfile")

  ENDIF

  ! initialise the modules used by the program
  ! not needed, only calls InitMolScatModule
  !call InitOpticalProperties() !PartExt_Method, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"InitOpticalProperties")

  ! filename containing LIPAS or converted L2B or L2A Rayleigh and Mie channel data
  filename = "backscatterdata.dat"

  is_LIPAS = .true.
  !call Check_is_LIPAS(filename, is_LIPAS, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"Check_is_LIPAS")
  !print *,"is_LIPAS = ", is_LIPAS

!  print *,"testing subroutine: get_dimensions"
!  call get_dimensions(filename, nr_of_BRCs_in_file, &
!       nr_of_measurements_in_file, nr_of_range_gates_in_file, error_flag)
!  IF (error_flag .ne. no_error) &
!       call program_abort(error_flag,"get_dimensions")
!  print *,"nr_of_BRCs_in_file = ", nr_of_BRCs_in_file
!  print *,"nr_of_measurements_in_file = ", nr_of_measurements_in_file
!  print *,"nr_of_range_gates_in_file = ", nr_of_range_gates_in_file

  ! GJM 6/9/2016. This is not correct Jos, N_meas is the number of measurements
  !               per BRC.
  !N_meas = nr_of_measurements_in_file

  ! ============================================================
  !
  !       Read lookup table for featue detection thresholding
  !
  ! ============================================================

  ! loop over all BRCs in the file
  read_which_BRC = 1
  brc_loop: DO

     ! WorkingData must be initialized/deleted every BRC so that
     ! working values from a previous BRC are not retained 
     call InitWorkingData(WorkingData)

     call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AllocateMeasLevelData")

     ! allocate a single group for testing
     call AllocateRaylGroupResults(WorkingData, 1, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AllocateRaylGroupResults")
      
     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
     !                      error_flag=error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"PrintWorkingData")
     
     ! GJM, change this routine. Read L1B instead of LITE
     nr_BRCs_available = 0
!     if (is_LIPAS) then
!        call Fill_WorkingData_With_LIPASdata(WorkingData, filename, &
!                          read_which_BRC, nr_BRCs_available, error_flag)
!        IF (error_flag .ne. no_error) &
!             call program_abort(error_flag,"Fill_WorkingData_With_LIPASdata")
!        print *,"LIPAS generated Lite data was successfully read"
!     else
!        ! the next routine only fills the altitudes, signal levels
!        ! and bin_QC flags.
!        call Fill_WorkingData_With_Lite_Old(WorkingData, filename, &
!                          read_which_BRC, nr_BRCs_available, error_flag)
!        IF (error_flag .ne. no_error) &
!             call program_abort(error_flag,"Fill_WorkingData_With_Lite_Old")
!        print *,"Old Lite data was successfully read"
!     end if

     ! print*,'GJM - N_meas,N_range_gates ',N_meas,N_range_gates

     ! GJM 6/9/2016. Commented all lines below; no dummy values.
     
     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
     !                      error_flag=error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"PrintWorkingData")

     ! ================================================================
     !
     ! ====  1.  Aeolus Rayleigh channel calibration

     rayl_group_nr = 1
     WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas = 1
     WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas = N_meas

     call handle_optical_properties(WorkingData, rayl_group_nr, &
          Optical_Properties_Params, AuxCal, &
          Extinction_Needed, BackscatterRatio_Needed, &
          allow_use_of_model_wind, error_flag)
     
     ! print BackscatterRatio, and Extinction
     ! result for a single Measurement
     !call PrintBackscatterRatio(WorkingData,Meas_Nr=1,&
     !                           PrintClass=.false.)

     ! delete the WorkingData structure, it will be allocated again for
     ! the next BRC after reading the next BRC from the L1B file.
     call DeleteWorkingData(WorkingData, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"DeleteWorkingData")

     ! as test, just loop once
     ! exit brc_loop

     read_which_BRC =  read_which_BRC + 1
     IF (read_which_BRC .gt. nr_BRCs_available) exit brc_loop

  END DO brc_loop

  print *,"=================================="
  print *,"nr of processed BRC's was: ",nr_BRCs_available
  print *,"=================================="

  goto 100

100 continue

  ! free allocated memory when done
  !call DeleteWorkingData(WorkingData, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"DeleteWorkingData"))

  call CloseOpticalProperties()

  !  #]
end program TestOpticalProperties

