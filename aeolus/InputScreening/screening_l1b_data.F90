module screening_l1b_data
  !  #[ Description:
  !
  !     A module to screen all elements of the L1B product
  !     of the Aeolus instrument before actually using them.
  !     
  !     [is the following still true? JK]
  !     This also includes setting the value to the missing_indicator
  !     in case the corresponding flag indicates an invalid value
  !     that should not be used.
  !
  ! created:     08-Jun-2006 by J. de Kloe
  !
  ! Modifications: 
  ! 30-Jun-2006 G.J. Marseille  new generic subroutine ThresholdCheck_IntAl
  !                             new generic subroutine ThresholdCheck_FAdoxy
  ! 04-Jul-2006 G.J. Marseille  addition of a string parameter to the header of
  !                             the generic subroutines (see 30-jun-2006 mod.)
  ! 09-Jul-2006 G.J. Marseille  Implementation of double loop, i.e. for 
  !                             screening over measurement scale and range bin
  !                             scale for Mie and Rayleigh data
  ! 12-Jul-2006 G.J. Marseille  The following parameters only have a lower 
  !                             threshold: Mie_snr, ...........
  !                             To screen parameters with a lower threshold 
  !                             only, the upper threshold, that is passed to 
  !                             the generic routine, is set to  the parameter 
  !                             value since this check always passes.
  ! 14-Jul-2006 G.J. Marseille  1) Checking L1B Mie_invalid and Rayl_invalid
  !                                flags
  !                             2) Two new parameters, meas_string and
  !                                bin_string, to make logmsg unique for the
  !                                different tests, i.e. logmsg as a function
  !                                of measurement number  and range bin level.
  !                             3) character length of string_param increased
  !                                from  31 to 70
  ! 27-Jul-2006 P. Poli         1) Correct L1B parameter names in logmsg calls
  !                             2) Comment out obs-bin level screening
  ! 08-Aug-2006 D. Tan          1) Add realacc_on for logmsg calls involving
  !                                FAdoxy
  !                             2) Improve formatting of text strings
  ! 18-Aug-2006 G.J. Marseille  Re-shuffling of the order of tests. The order
  !                             is now in line with the ECMWF L2BP IODD
  !                             document: AE-IF-ECMWF-L2BP-001_IODD_Iss_...
  !                             1.0_draft_060217.pdf 
  ! 24-Jul-2007 J. de Kloe      adapted ThresholdCheck_FAdoxy() to allow it to
  !                             silently accept missing values if needed.
  !                             Also adapted both ThresholdCheck routines to
  !                             return a CheckResultType variable, which allows
  !                             returning the error_flag in a proper way as
  !                             well.
  !                             Added checking of the error_flag in many places
  !                             Added a number of folding marks
  ! 07-Aug-2007 D. Tan          Fix SPR#20 (extra underscores)
  ! 04-Sep-2007 P. Poli         change L1B_DataType to L1B_BRC_DataType
  ! 16-Jan-2008 J. de Kloe      phase out integer kind i_
  ! 27-Mar-2008 J. de Kloe      added workaround to disable screening of 
  !                             Mie_meas_invalid and Rayleigh_meas_invalid
  !                             since the L1B v1.09 flags ALL data as invalid
  !                             for  most of the alternative rangebin scenarios
  !                             that we defined for the VAMP study ......
  ! 26-Sep-2008 J. de Kloe      moved some subroutines to screening_checks.F90
  !                             to allow common use by screening_rbc_data.F90
  ! 18-Nov-2009 D. Tan          First implementation of L1B_GWD_ADS_Screening
  ! 26-Nov-2009 D. Tan          Change ignore_mie_meas_invalid to .false.
  ! 10-Dec-2009 D. Tan          Change ignore_rayl_meas_invalid to .false.
  ! 05-Jan-2010 J. de Kloe      turned ignore_mie/rayl_meas_invalid into
  !                             l2b_aux_par items, with default value .false.
  ! 21-Jul-2011 J. de Kloe      ensure the L1B data is intent(in) in all
  !                             subroutines, since it should only be checked
  !                             but never be changed here.
  ! 13-Sep-2011 J. de Kloe      adapt to changed interfaces
  ! 21-Sep-2011 J. de Kloe      adapt to new grouping scheme
  ! 24-Nov-2011 J. de Kloe      adapted to l2b_pcd changes
  ! 01-Dec-2011 J. de Kloe      adapted to workingdata changes
  ! 12-Dec-2011 J. de Kloe      adapted to workingdata changes
  ! 26-Jan-2012 J. de Kloe      adapted to workingdata changes
  ! 08-Mar-2012 J. de Kloe      adapted to l2b_pcd changes
  ! 11-Jun-2013 M. Rennie       fix: ensure Rayleigh GWD QC is called
  ! 06-Dec-2013 M. Rennie       fix: L1B_US_MDS_{Mie,Rayl}Meas_Screening
  !                             the flag US_invalid was incorrectly set
  ! 06-Nov-2015 J. de Kloe      add log_science_warn logmsg calls
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE screening_checks, only: CheckResultType, &
                              ThresholdCheck_IntAl, ThresholdCheck_FAdoxy
  USE L1B_DataStructure, only: L1B_BRC_DataType !, L1B_SPH_type
  USE L2B_Meas_PCD_ADS, only: &
       L1B_File_OK, L1B_Laser_Freq_Unlocked, &
       L1B_Ref_Pulses_Unlocked,L1B_Sat_Not_on_Target, &
       L1B_Mie_Invalid_Ref_Pulses,L1B_Mie_Corrupt,&
       L1B_Rayleigh_Corrupt,L1B_Mie_Ref_Pulses_Corrupt,&
       L1B_Rayl_Ref_Pulses_Corrupt,L1B_Laser_Freq_Offset,&
       L1B_Laser_UV_Energy,L1B_Laser_Freq_Offs_Stdev,&
       L1B_Laser_UV_Energy_Stdev,L1B_Mie_Invalid_Meas,&
       L1B_Mie_Invalid_Ref_Pulses,L1B_Rayl_Invalid_Meas,&
       L1B_Rayl_Invalid_Ref_Pulses,L1B_Mie_Mean_Emit_Freq,&
       L1B_Mie_Emit_Freq_Stdev,L1B_Rayl_Mean_Emit_Freq,&
       L1B_Rayl_Emit_Freq_Stdev,L1B_Mie_Scattering_Ratio,&
       L1B_Mie_SNR,L1B_Rayl_SNR_A,L1B_Rayl_SNR_B,&
       L1B_Mie_Bin_Below_Surface,L1B_Rayl_Bin_Below_Surface,&
       L1B_Mie_Meas_OK,L1B_Rayl_Meas_OK,&
       L1B_Rayl_Bin_OK,&
       L1B_Mie_Bin_OK,L1B_Mie_SNR,L1B_Mie_Meas_Invalid_Ref_Pulses,&
       L1B_Mie_Avg_UV_Energy,L1B_Mie_Vel_of_Att_Uncert_Error,&
       L1B_Mie_Mean_Emitted_Freq,L1B_Mie_Avg_Laser_Freq_Offset,&
       L1B_Mie_Laser_Freq_Offset_Stdev,L1B_Mie_UV_Energy_Stdev,&
       L1B_Rayl_Meas_Invalid_Ref_Pls,L1B_Rayl_Avg_Laser_Freq_Offset,&
       L1B_Rayl_Avg_UV_Energy,L1B_Rayl_Laser_Freq_Offs_Stdev,&
       L1B_Rayl_UV_Energy_Stdev,L1B_Rayl_Vel_of_Att_Uncert_Err,&
       L1B_Rayl_Mean_Emitted_Freq,L1B_Rayl_Emitted_Freq_Stdev,&
       L1B_Mie_Bin_Invalid,L1B_Rayl_Bin_Invalid, &
       L1B_Invalid_Num_Mie_Peaks, &
       L1B_Rayl_Bin_US_Invalid, L1B_Mie_Bin_US_Invalid
  USE L2B_AuxPar_DataStructure, only: L1B_Screening_Params_type

  USE L1B_Geoloc_ADS, only: L1B_Geoloc_ADS_type
  USE L1B_PCD_ADS, only: L1B_PCD_ADS_type, Measurement_PCD_type, &
       Observation_PCD_type
  USE L1B_GWD_ADS, only: L1B_GWD_ADS_type,Common_Meas_GWD_Type,Meas_GWD_type
  USE L1B_US_MDS, only: US_type
!  USE BrcGrouping, only: brc_group_type

! todo: add screening for all these datatypes:
!  USE L1B_Meas_ADS, only: L1B_Meas_ADS_type
!  USE L1B_WV_MDS, only: L1B_WV_MDS_type
!  USE L1B_Cal_ADS, only: L1B_Cal_ADS_type
!  USE FixedHeader, only: FH_type
!  USE MainProductHeader, only: MPH_type

  USE Working_DataStructure, only: WorkingDataType, L1B_Input_Screening_type
  USE EE_CFI_Datatypes, only: IntAl, FAdoxy, IntAus, IntAuc, &
       ee_bit_set, ee_bit_clear, ee_bit_test, missing_indicator_FAdoxy, &
       maxlen_IntAucFlags, SetIntAucFlags
  USE AeolusConstants, only: N_range_gates
  USE Numerics, only: r8_, missing_real8
  USE ErrorHandler, only: no_error, error_programming
  USE Logging, only: logmsg, log_debug, log_info, log_progress, log_warn, &
       log_error, log_science_warn

  !  #]  
  !  #[ Parameter/Variable/Type declarations
  implicit none
  !  #]
  !  #[ Module interface
  public :: Screen_L1B_Data
  !  #]
contains
  !-----------------------------
  subroutine L1B_PCD_ADS_MieMeas_Screening(L1B_Meas_PCD,WorkingData,&
                                           L1B_Screening,&
                                           L1B_Screening_Params,&
                                           screening_type,m,&
                                           error_flag)
    !  #[
    TYPE(Measurement_PCD_type),      intent(in)    :: L1B_Meas_PCD ! input
    TYPE(WorkingDataType),           intent(inout) :: WorkingData
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(in)    :: m
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer(IntAl)          :: val_IntAl, val_IntAl_thr
    real(FAdoxy)            :: val_FAdoxy, val_FAdoxy_thr
    real(FAdoxy)            :: val_FAdoxy_min, val_FAdoxy_max
    integer                 :: r
    character(len=70)       :: string_param
    character(len=50)       :: meas_string,bin_string
    logical                 :: val_logical
    type(CheckResultType)   :: CheckResult

    !call logmsg(log_debug, &
    !            "L1B_PCD_ADS_MieMeas_Screening not yet fully implemented")

    ! init
    error_flag = no_error

    ! ===============  START SCREENING  ========================

    ! ===========  2. Set L1B_Screening%Mie_Meas by screening
    !                 L1B PCD Measurement-Scale data
    
    ! Section 2.1. Set L1B_Screening%Mie_Meas%Meas_QC
    !
    !    screening of parameters defined for entire measurement independent 
    !    of range-bin
    !    (Parameters from L2B ECMWF IODD document table 20 are screened in m-loop)
    !
    
    ! measurement value to be added to logmsg
    write(meas_string, '(I3)') m
    
    ! Initialization of L1B_Screening%Mie_Meas%Meas_QC
    L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Meas_OK
    
    !
    !  Start screening
    !
    
    !  #[ screen: num_mie_invalid_ref_pulses
    val_IntAl     = L1B_Meas_PCD%num_mie_invalid_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                        L1B_MieMeasInvalidRefPlssThresh
    
    string_param  = "Num_of_Mie_Invalid_Reference_Pulse, Meas="//&
                        trim(meas_string)
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
         upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Meas_Invalid_Ref_Pulses
    endif
    !  #]
    !  #[ screen: avg_laser_freq_offset
    val_FAdoxy     = L1B_Meas_PCD%avg_laser_freq_offset
    val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Avg_Laser_Freq_Offset_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Avg_Laser_Freq_Offset_Max
    
    string_param  = "Avg_Laser_Frequency_Offset, Meas="//trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Avg_Laser_Freq_Offset
    endif
    !  #]
    !  #[ screen: avg_UV_energy
    ! REMARK: this check is performed twice ! once for Mie and once for Rayleigh
    ! TODO: merge them into one check
    val_FAdoxy     = L1B_Meas_PCD%avg_UV_energy
    val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Avg_UV_Energy_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Avg_UV_Energy_Max
    
    string_param  = "Avg_UV_Energy, Meas="//trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Avg_UV_Energy
    endif
    !  #]
    !  #[ screen: laser_freq_offset_std_dev
    val_FAdoxy     = L1B_Meas_PCD%laser_freq_offset_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Laser_FreqOffsetStdevThresh
    
    string_param  = "Laser_Frequency_Offset_Std_Dev, Meas="//trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Laser_Freq_Offset_Stdev
    endif
    !  #]
    !  #[ screen: UV_energy_std_dev
    ! REMARK: this check is performed twice ! once for Mie and once for Rayleigh
    ! TODO: merge them into one check
    val_FAdoxy     = L1B_Meas_PCD%UV_energy_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_UV_Energy_Stdev_Thresh
    
    string_param  = "UV_Energy_Std_Dev, Meas="//trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_UV_Energy_Stdev
    endif
    !  #]
    !  #[ screen: vel_of_att_uncertainty_error
    val_FAdoxy     = L1B_Meas_PCD%vel_of_att_uncertainty_error
    val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_VelofAttUncertaintyErrorMin
    val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_VelofAttUncertaintyErrorMax
    
    string_param  = "Velocity_of_Attitude_Uncertainty_Error, Meas="//&
                         trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Vel_of_Att_Uncert_Error
    endif
    !  #]
    !  #[ screen: mie_mean_emitted_freq
    val_FAdoxy     = L1B_Meas_PCD%mie_mean_emitted_freq
    val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Mie_Mean_Emitted_Freq_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                         L1B_Mie_Mean_Emitted_Freq_Max
    
    string_param  = "Mie_Mean_Emitted_Frequency, Meas="//trim(meas_string)
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Mie_Meas%Meas_QC .eq. L1B_Mie_Meas_OK) &
            L1B_Screening%Mie_Meas%Meas_QC = L1B_Mie_Mean_Emitted_Freq
    endif
    !  #]

    ! the following items are not yet screened. JK, 24-Jul-2007
    ! TODO: add these
    !? mie_emitted_std_dev
    !? reference_pulse_FWHM
    !? uv_energy_quality_flag
    
    
    ! NOTE GJM 10/7/2006
    !   1) parameter mie_emitted_freq_std_dev is commented in l1b_pcd_ads.F90,
    !      but its threshold is still available in l2b_pcd_ads.F90. Also enum
    !      L1B_Mie_Emitted_FreqStdevThresh is still defined in
    !      l2b_auxpar_datastructure.F90.
    !   11/7/2006. It was decided by phone with David to leave the thresholds in
    !              the thresholds and enum values in the corresponding files.
    !   2) l1b_pcd_ads.F90 contains parameter reference_pulse_FWHM, but no 
    !      thresholds and enum value available for this one.
    !      No screening is applied to this parameter !!
    !   11/7/2006. Decided by phone with David:
    !              TODO. Implement threshold and enum values for this parameter

    do r=1,N_range_gates
       !  #[

       ! Section 2.2. Set L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC
       !
       !    Screening of L1B PCD Measurement-range-bin scale data.
       !    screening of parameters defined for entire measurement
       !    and range bin (loop over range-bins)
       !    (Parameters from L2B ECMWF IODD document table 22 
       !          are screened in (m,r)-loop)
       
       ! bin value to be added to logmsg
       write(bin_string, '(I3)') r
       
       ! Initialization of L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC
       L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC = L1B_Mie_Bin_OK
       
       !  #[ screen: Mie_meas_invalid; 
       ! this logical parameter includes the validity check by L1BP
       val_logical   = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%Mie_meas_invalid
       if (val_logical) then
          
          string_param = "Mie_Measurement_Invalid, (meas,bin)=("//&
               trim(meas_string)//","//trim(bin_string)//")"
          if ( L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
               Ignore_Mie_Meas_Invalid_Switch) then
             call logmsg(log_science_warn,"Information from "//&
                  trim(screening_type)//": "//&
                  "ignoring raised L1B flag: "//trim(string_param)//&
                  "; val= invalid or missing")
          else
             ! disable printing this logmsg, because we are just copying
             ! a L1B result here, and don't draw any new conclusion.
             ! Flagged results ARE valid inputs so should not generate
             ! warnings in our log file
             !call logmsg(log_science_warn,&
             !     "Warning in "//trim(screening_type)//": "//&
             !     "validity check failed for "//trim(string_param)//&
             !     "; val= invalid or missing")
             
             IF ( L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC .eq.&
                  L1B_Mie_Bin_OK) &
                  L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC =&
                  L1B_Mie_Bin_Invalid
          end if
       endif
       !  #]
       !  #[ screen: scattering_ratio
       val_FAdoxy     = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%scattering_ratio
       val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                            L1B_Scattering_Ratio_Min
       val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                            L1B_Scattering_Ratio_Max
       
       ! NOTE: the rho_L1B_Mie_ok flag will be copied to the rho_ok flag
       ! in the  Copy_Mie_BackscRatio_from_L1B() routine defined in
       ! opticalproperties.F90, but only if the L1B rho value is actually
       ! used. Therefore don't fill
       ! WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%rho_ok here!
       string_param  = "Scattering_Ratio_Mie, (meas,bin)=("//&
            trim(meas_string)//","//trim(bin_string)//")"
       CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
            screening_type,&
            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min,&
            AllowMissing=.true.)
       if (CheckResult%error_flag .ne. no_error) return
       
       if (.not. CheckResult%CheckOK) then
          WorkingData%Meas_Level_Data(m)%MieMeas%&
               RangeGate(r)%scattering_ratio = missing_indicator_FAdoxy
          ! only set the L2B PCD flag if it was not already set
          ! by a problem with higher priority
          IF ( L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC .eq. &
               L1B_Mie_Bin_OK) &
               L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC = &
               L1B_Mie_Scattering_Ratio
       endif
       !  #]
       !  #[ screen: Mie_snr
       ! This parameter has a lower threshold only
       val_FAdoxy     = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%Mie_snr
       val_FAdoxy_thr = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
                            L1B_Mie_SNR_Thresh
       
       string_param  = "Mie_Signal_to_Noise_Ratio, (meas,bin)=("//&
            trim(meas_string)//","//trim(bin_string)//")"
       CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
            screening_type,&
            upper_thr=val_FAdoxy,lower_thr=val_FAdoxy_thr,&
            AllowMissing=.true.)
       if (CheckResult%error_flag .ne. no_error) return
       if (.not. CheckResult%CheckOK) then
          ! only set the L2B PCD flag if it was not already set
          ! by a problem with higher priority
          IF ( L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC .eq.&
               L1B_Mie_Bin_OK) &
               L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC =&
               L1B_Mie_SNR
       endif
       !  #]

       !  #]
    enddo
    
  end subroutine L1B_PCD_ADS_MieMeas_Screening
    !  #]
  subroutine L1B_PCD_ADS_RaylMeas_Screening(L1B_Meas_PCD,&
                                            L1B_Screening,&
                                            L1B_Screening_Params,&
                                            screening_type,m,& 
                                            error_flag)
    !  #[
    TYPE(Measurement_PCD_type),      intent(in)    :: L1B_Meas_PCD ! input
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(in)    :: m
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer(IntAl)          :: val_IntAl, val_IntAl_thr
    real(FAdoxy)            :: val_FAdoxy, val_FAdoxy_thr
    real(FAdoxy)            :: val_FAdoxy_min, val_FAdoxy_max
    integer                 :: r
    character(len=70)       :: string_param
    character(len=50)       :: meas_string,bin_string
    logical                 :: val_logical
    type(CheckResultType)   :: CheckResult


    !call logmsg(log_debug,&
    !            "L1B_PCD_ADS_RaylMeas_Screening not yet fully implemented")

    ! init
    error_flag = no_error

    ! ===============  START SCREENING  ========================
    !
    ! ===========  3. Set L1B_Screening%Rayl_Meas by screening
    !                 L1B PCD Measurement-Scale data

    ! Section 3.1. Set L1B_Screening%Rayl_Meas%Meas_QC
    !
    !    screening of parameters defined for entire measurement independent 
    !    of range-bin (Parameters from L2B ECMWF IODD document 
    ! table 20 are screened in m-loop)
    !
    ! measurement value to be added to logmsg
    write(meas_string, '(I3)') m
    

    ! Initialization of L1B_Screening%Rayl_Meas%Meas_QC
    L1B_Screening%Rayl_Meas%Meas_QC = L1B_Rayl_Meas_OK
    
    !
    !  Start screening
    !
    
    !  #[ screen: num_rayleigh_invalid_ref_pulses
    val_IntAl     = L1B_Meas_PCD%num_rayleigh_invalid_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                        L1B_RayMeasInvalidRefPlssThresh
    
    string_param  = "Num_of_Rayleigh_Invalid_Reference_Pulse"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
         upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC = L1B_Rayl_Meas_Invalid_Ref_Pls
    endif
    !  #]
    !  #[ screen: avg_laser_freq_offset
    val_FAdoxy     = L1B_Meas_PCD%avg_laser_freq_offset
    val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Avg_Laser_Freq_Offset_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Avg_Laser_Freq_Offset_Max
    
    string_param  = "Avg_Laser_Frequency_Offset"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC =&
            L1B_Rayl_Avg_Laser_Freq_Offset
    endif
    !  #]
    !  #[ screen: avg_UV_energy
    val_FAdoxy     = L1B_Meas_PCD%avg_UV_energy
    val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Avg_UV_Energy_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Avg_UV_Energy_Max
    
    string_param  = "Avg_UV_Energy"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC = L1B_Rayl_Avg_UV_Energy
    endif
    !  #]
    !  #[ screen: laser_freq_offset_std_dev
    val_FAdoxy     = L1B_Meas_PCD%laser_freq_offset_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Laser_FreqOffsetStdevThresh
    
    string_param  = "Laser_Frequency_Offset_Std_Dev"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC =&
            L1B_Rayl_Laser_Freq_Offs_Stdev
    endif
    !  #]
    !  #[ screen: UV_energy_std_dev
    val_FAdoxy     = L1B_Meas_PCD%UV_energy_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_UV_Energy_Stdev_Thresh
    
    string_param  = "UV_Energy_Std_Dev"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC =&
            L1B_Rayl_UV_Energy_Stdev
    endif
    !  #]
    !  #[ screen: vel_of_att_uncertainty_error
    val_FAdoxy     = L1B_Meas_PCD%vel_of_att_uncertainty_error
    val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_VelofAttUncertaintyErrorMin
    val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_VelofAttUncertaintyErrorMax
    
    string_param  = "Velocity_of_Attitude_Uncertainty_Error"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC =&
            L1B_Rayl_Vel_of_Att_Uncert_Err
    endif
    !  #]
    !  #[ screen: rayleigh_mean_emitted_freq
    val_FAdoxy     = L1B_Meas_PCD%rayleigh_mean_emitted_freq
    val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Rayl_Mean_Emitted_Freq_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Rayl_Mean_Emitted_Freq_Max
    
    string_param  = "Rayleigh_Mean_Emitted_Frequency"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC = L1B_Rayl_Mean_Emitted_Freq
    endif
    !  #]
    !  #[ screen: rayleigh_emitted_freq_std_dev
    val_FAdoxy     = L1B_Meas_PCD%rayleigh_emitted_freq_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                         L1B_Rayl_EmittedFreqStdevThresh
    
    string_param  = "Rayleigh_Emitted_Frequency_Std_Dev"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
         upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Meas_Level checks failed before
       IF (L1B_Screening%Rayl_Meas%Meas_QC .eq. L1B_Rayl_Meas_OK) &
            L1B_Screening%Rayl_Meas%Meas_QC = L1B_Rayl_Emitted_Freq_Stdev
    endif
    !  #]
    
    do r=1,N_range_gates
       
       ! Section 3.2. Set L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC
       !
       !   Screening of L1B PCD Measurement-range-bin scale data.
       !   screening of parameters defined for entire measurement and range bin 
       !   (loop over range-bins)
       !   (Parameters from L2B ECMWF IODD document table 22 are 
       !           screened in (m,r)-loop)
       
       ! bin value to be added to logmsg
       write(bin_string, '(I3)') r
       
       ! Initialization of L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC
       L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC = L1B_Rayl_Bin_OK
       
       !  #[ screen: Rayleigh_meas_invalid; 
       ! this logical parameter includes the validity check by L1BP
       val_logical   = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%Rayleigh_meas_invalid

       if (val_logical) then
          
          string_param  = "Rayleigh_Meas_Bin_Invalid, (meas,bin)=("//&
               trim(meas_string)//","//trim(bin_string)//")"
          
          if ( L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
               Ignore_Rayl_Meas_Invalid_Switch) then
             call logmsg(log_science_warn, &
                  "Information from "//trim(screening_type)//": "//&
                  "ignoring raised L1B flag: "//trim(string_param)//&
                  "; val= invalid or missing")
          else
             ! disable printing this logmsg, because we are just copying
             ! a L1B result here, and don't draw any new conclusion.
             ! Flagged results ARE valid inputs so should not generate
             ! warnings in our log file
             !call logmsg(log_science_warn, &
             !     "Warning in "//trim(screening_type)//": "//&
             !     "validity check failed for "//trim(string_param)//&
             !     "; val= invalid or missing")
             
             IF ( L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC .eq.&
                  L1B_Rayl_Bin_OK) &
                  L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC =&
                  L1B_Rayl_Bin_Invalid
          end if
       endif
       !  #]
       !  #[ screen: Rayleigh_snr_channel_A
       val_FAdoxy     = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%Rayleigh_snr_channel_A
       val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                            L1B_Rayleigh_SNR_Min
       val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                            L1B_Rayleigh_SNR_Max
       
       string_param  = "Rayleigh_Signal_to_Noise_Ratio_Channel_A, "//&
            "(meas,bin)=("//trim(meas_string)//","//trim(bin_string)//")"
       CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
            screening_type,&
            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min,&
            AllowMissing=.true.)
       if (CheckResult%error_flag .ne. no_error) return
       if (.not. CheckResult%CheckOK) then
          ! only set the L2B PCD flag if it was not already set
          ! by a problem with higher priority
          IF ( L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC .eq.&
               L1B_Rayl_Bin_OK) &
               L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC =&
               L1B_Rayl_SNR_A
       endif
       !  #]
       !  #[ screen: Rayleigh_snr_channel_B
       val_FAdoxy     = L1B_Meas_PCD%Meas_Alt_Bin_PCD(r)%Rayleigh_snr_channel_B
       val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                            L1B_Rayleigh_SNR_Min
       val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
                            L1B_Rayleigh_SNR_Max
       
       string_param  = "Rayleigh_Signal_to_Noise_Ratio_Channel_B, "//&
            "(meas,bin)=("//trim(meas_string)//","//trim(bin_string)//")"
       
       CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
            screening_type,&
            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min,&
            AllowMissing=.true.)
       if (CheckResult%error_flag .ne. no_error) return
       if (.not. CheckResult%CheckOK) then
          ! only set the L2B PCD flag if it was not already set
          ! by a problem with higher priority
          IF ( L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC .eq.&
               L1B_Rayl_Bin_OK) &
               L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC =&
               L1B_Rayl_SNR_B
       endif
       !  #]
    enddo

  end subroutine L1B_PCD_ADS_RaylMeas_Screening
    !  #]
  subroutine L1B_PCD_ADS_Obs_Screening(L1B_Obs_PCD,&
                                       L1B_Screening,&
                                       L1B_Screening_Params,&
                                       screening_type,m,&
                                       error_flag)
    !  #[
    TYPE(Observation_PCD_type),      intent(in)    :: L1B_Obs_PCD ! input
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(in)    :: m
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer(IntAl)          :: val_IntAl, val_IntAl_thr
    real(FAdoxy)            :: val_FAdoxy, val_FAdoxy_thr
    real(FAdoxy)            :: val_FAdoxy_min, val_FAdoxy_max
    character(len=70)       :: string_param
    type(CheckResultType)   :: CheckResult

    !call logmsg(log_debug,, &
    !            "L1B_PCD_ADS_Obs_Screening not yet fully implemented")

    ! init
    error_flag = no_error

    ! ===============  START SCREENING  ========================
    !
    ! ===========  1. Set L1B_Screening%Obs_Screening by screening
    !                 L1B PCD Observation-Scale data
    !
    ! Section 1.1 - Screening of scalar parameters
    !               (Parameters from L2B ECMWF IODD document table 18 
    !                are screened)
    !
    ! initialize L1B_Screening%Obs_Screening
    L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_File_OK

    ! NOTE: the order of these test is different form the order in
    !       which these items are defined in the L1B IODD.
    !       Leading is the numbering used for the enum type defined
    !       in l2b_pcd_ads.F90 to define the numbers stored in 
    !       L1B_Screening%Obs_Screening

    !  #[ screen: nr_meas_laser_freq_unlocked
    val_IntAl     = l1b_Obs_PCD%nr_meas_laser_freq_unlocked
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                    L1B_Laser_Freq_Unlocked_Thresh

    string_param  = "Num_Measurement_Laser_Freq_Unlocked, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Laser_Freq_Unlocked
    endif
    !  #]
    !  #[ screen: nr_ref_laser_freq_unlocked
    val_IntAl     = l1b_Obs_PCD%nr_ref_laser_freq_unlocked
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                    L1B_Ref_Pulses_Unlocked_Thresh

    string_param  = "Num_Reference_Pulse_Laser_Freq_Unlocked, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Ref_Pulses_Unlocked
    endif
    !  #]
    !  #[ screen: avg_laser_freq_offset
    val_FAdoxy     = L1B_Obs_PCD%avg_laser_freq_offset
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Laser_Freq_Offset_Thresh

    string_param  = "Avg_Laser_Frequency_Offset, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Laser_Freq_Offset
    endif
    !  #]
    !  #[ screen: avg_UV_energy
    val_FAdoxy     = L1B_Obs_PCD%avg_UV_energy
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                     L1B_Laser_UV_Energy_Thresh

    string_param  = "Avg_UV_Energy, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                 upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Laser_UV_Energy
    endif
    !  #]
    !  #[ screen: laser_freq_offset_std_dev
    val_FAdoxy     = L1B_Obs_PCD%laser_freq_offset_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Laser_Freq_Offs_StdevThresh

    string_param  = "Laser_Frequency_Offset_Std_Dev, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                 upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Laser_Freq_Offs_Stdev
    endif
    !  #]
    !  #[ screen: UV_energy_std_dev
    val_FAdoxy     = L1B_Obs_PCD%UV_energy_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Laser_UV_Energy_StdevThresh

    string_param  = "UV_Energy_Std_Dev, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                 upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Laser_UV_Energy_Stdev
    endif
    !  #]
    !  #[ screen: mie_mean_emitted_freq
    val_FAdoxy     = L1B_Obs_PCD%mie_mean_emitted_freq
    val_FAdoxy_min = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Mie_Mean_Emit_Freq_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Mie_Mean_Emit_Freq_Max

    string_param  = "Mie_Mean_Emitted_Frequency, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Mie_Mean_Emit_Freq
    endif
    !  #]
    !  #[ screen: mie_emitted_freq_std_dev
    val_FAdoxy     = L1B_Obs_PCD%mie_emitted_freq_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Mie_Emit_Freq_Stdev_Thresh

    string_param  = "Mie_Emitted_Frequency_Std_Dev, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                 upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Mie_Emit_Freq_Stdev
    endif
    !  #]
    !  #[ screen: rayleigh_mean_emitted_freq
    val_FAdoxy     = L1B_Obs_PCD%rayleigh_mean_emitted_freq
    val_FAdoxy_min = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Rayleigh_Mean_Emit_Freq_Min
    val_FAdoxy_max = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_Rayleigh_Mean_Emit_Freq_Max

    string_param  = "Rayleigh_Mean_Emitted_Frequency, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Rayl_Mean_Emit_Freq
    endif
    !  #]
    !  #[ screen: rayleigh_emitted_freq_std_dev
    val_FAdoxy     = L1B_Obs_PCD%rayleigh_emitted_freq_std_dev
    val_FAdoxy_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                         L1B_RayleighEmitFreqStdevThresh

    string_param  = "Rayleigh_Emitted_Frequency_Std_Dev, Obs level"
    CheckResult=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,screening_type,&
                                 upper_thr=val_FAdoxy_thr,lower_thr=0._FAdoxy)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Rayl_Emit_Freq_Stdev
    endif
    !  #]
    !  #[ screen: nr_sat_not_on_target_meas
    val_IntAl     = L1B_Obs_PCD%nr_sat_not_on_target_meas
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                    L1B_Sat_Not_on_Target_Thresh

    string_param  = "Num_Sat_Not_on_Target_Measurements, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Sat_Not_on_Target
    endif
    !  #]
    !  #[ screen: nr_corrupt_mie_meas
    val_IntAl     = L1B_Obs_PCD%nr_corrupt_mie_meas
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                    L1B_Mie_Corrupt_Thresh

    string_param  = "Num_Corrupt_Mie_Measurements, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)

    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Mie_Corrupt
    endif
    !  #]
    !  #[ screen: nr_corrupt_rayleigh_meas
    val_IntAl     = L1B_Obs_PCD%nr_corrupt_rayleigh_meas
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Rayleigh_Corrupt_Thresh

    string_param  = "Num_Corrupt_Rayleigh_Measurements, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Rayleigh_Corrupt
    endif
    !  #]
    !  #[ screen: nr_corrupt_mie_ref_pulses
    val_IntAl     = L1B_Obs_PCD%nr_corrupt_mie_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Mie_Ref_PulsesCorruptThresh

    string_param  = "Num_Corrupt_Mie_Reference_Pulses, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check, 
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Mie_Ref_Pulses_Corrupt
    endif
    !  #]
    !  #[ screen: nr_corrupt_rayleigh_ref_pulses
    val_IntAl     = L1B_Obs_PCD%nr_corrupt_rayleigh_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Rayl_RefPulsesCorruptThresh

    string_param  = "Num_Corrupt_Rayleigh_Reference_Pulses, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Rayl_Ref_Pulses_Corrupt
    endif
    !  #]
    !  #[ screen: nr_mie_invalid_meas
    val_IntAl     = L1B_Obs_PCD%nr_mie_invalid_meas
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Mie_Invalid_Meas_Thresh

    string_param  = "Num_Mie_Invalid_Measurements, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Mie_Invalid_Meas
    endif
    !  #]
    !  #[ screen: nr_mie_invalid_ref_pulses
    val_IntAl     = L1B_Obs_PCD%nr_mie_invalid_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Mie_Invalid_RefPulsesThresh

    string_param  = "Num_Mie_Invalid_Reference_Pulse, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Mie_Invalid_Ref_Pulses
    endif
    !  #]
    !  #[ screen: nr_rayleigh_invalid_meas
    val_IntAl     = L1B_Obs_PCD%nr_rayleigh_invalid_meas
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Rayl_Invalid_Meas_Thresh

    string_param  = "Num_Rayleigh_Invalid_Measurements, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = L1B_Rayl_Invalid_Meas
    endif
    !  #]
    !  #[ screen: nr_rayleigh_invalid_ref_pulses
    val_IntAl     = L1B_Obs_PCD%nr_rayleigh_invalid_ref_pulses
    val_IntAl_thr = L1B_Screening_Params%L1B_Obs_Screening_Params%&
                       L1B_Rayl_InvalidRefPulsesThresh

    string_param  = "Num_Rayleigh_Invalid_Ref_Pulse, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Rayl_Invalid_Ref_Pulses
    endif
    !  #]
    !  #[ screen: nr_invalid_mie_peak
    ! GJM  3/7/2006
    ! I am not quite sure which parameter to use for val_IntAl_thr
    ! and L1B_Screening%Obs_Screening
    ! JK, 24/7/2007
    ! L1B Observation Mie core results are irrelevant for L2B processing
    ! but screening is possible anyway, since the value should always be
    ! between N_range_gates (no results) and 0 (all bins processed)
    ! If this threshold failes it may indicate a damaged file, or a
    ! bug in the L1B processing.
    val_IntAl     = L1B_Obs_PCD%nr_invalid_mie_peak
    val_IntAl_thr = N_range_gates

    string_param  = "nr_invalid_mie_peak, Obs level"
    CheckResult=ThresholdCheck_IntAl(val_IntAl,string_param,screening_type,&
                                     upper_thr=val_IntAl_thr,lower_thr=0_IntAl)
    if (CheckResult%error_flag .ne. no_error) return
    if (.not. CheckResult%CheckOK) then
       ! store the failed check,
       ! but only if no other Obs_Level checks failed before
       IF (L1B_Screening%L1B_Obs_scr%Obs_Screening .eq. L1B_File_OK) &
            L1B_Screening%L1B_Obs_scr%Obs_Screening = &
            L1B_Invalid_Num_Mie_Peaks
    endif
    !  #]

! ? array: Obs_Alt_Bin_PCD

!  #[ notes on out-of-place tests (TODO: reconsider activating them)

! Poli: the section below seems out-of-place. Applying the tests below to
! each altitude_bin_pcd will mean that the flag L1B_Screening%Obs_Screening
! will be set to non-zero as soon as one of the altitude bins (on the
! L1B observation level) presents a problem. We do not want to 
! reject an entire BRC if just one altitude (even on observation level)
! has a problem.
!
! However, the information contained in the L1B altitude_bin_pcd at
! observation level could be of some use ? -- so the tests could be
! moved somewhere else ?
!
!    !
!    ! Section 1.2 - Screening of parameters over vertical range bin
!    !
!    ! Note GJM 12/7/2006. The parameters below of type Obs_Alt_Bin_PCD_type
!    ! are not in Table 18 of the ECMWF L2B IODD doc. (Ref: AE_IF_ECMWF_L2BP_001).
!    ! I have not included them in the screening documentation (TN2.3, chapter 6)
!    !
!    
!! Screen parameters of type Obs_Alt_Bin_PCD_type
!! Mie_wind_velocity_std_dev, Rayleigh_wind_velocity_std_dev.
!! Mie_useful_signal_std_dev, Rayleigh_useful_signal_stdev_A and
!! Rayleigh_useful_signal_stdev_B are not screened since they are no input
!! for the L2B processor.
!
!    ! Looping over the number of range bins still at observation-scale
!    do r=1,N_range_gates
!    
!       ! bin value to be added to logmsg
!       write(bin_string, '(I3)') r
!    
!       !
!       ! screen scattering_ratio
!       val_FAdoxy     = brc_group%L1B(brc_group%first_BRC)%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)%&
!                        scattering_ratio
!       val_FAdoxy_min = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
!                        L1B_Scattering_Ratio_Min
!       val_FAdoxy_max = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
!                        L1B_Scattering_Ratio_Max
!
!       string_param  = "scattering_ratio, Obs bin "//trim(bin_string)
!       ThresholdCheckOK=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
!            screening_type,error_flag,&
!            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
!       if (.not. ThresholdCheckOK) then
!          IF (L1B_Screening%Obs_Screening .eq. L1B_File_OK) &
!               L1B_Screening%Obs_Screening = L1B_Mie_Scattering_Ratio
!       endif
!       
!       ! screen Mie_snr
!       ! This parameter has a lower threshold only
!       val_FAdoxy     = brc_group%L1B(brc_group%first_BRC)%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)%&
!                        Mie_snr
!       val_FAdoxy_thr = L1B_Screening_Params%L1B_Mie_Meas_Screening_Params%&
!                        L1B_Mie_SNR_Thresh
!
!       string_param  = "Mie_snr, Obs bin "//trim(bin_string)
!       ThresholdCheckOK=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
!            screening_type,error_flag,&
!            upper_thr=val_FAdoxy,lower_thr=val_FAdoxy_thr)
!       if (.not. ThresholdCheckOK) then
!          IF (L1B_Screening%Obs_Screening .eq. L1B_File_OK) &
!               L1B_Screening%Obs_Screening = L1B_Mie_SNR
!       endif
!       
!       ! screen Rayleigh_snr_channel_A
!       val_FAdoxy     = brc_group%L1B(brc_group%first_BRC)%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)%&
!                        Rayleigh_snr_channel_A
!       val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
!                        L1B_Rayleigh_SNR_Min
!       val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
!                        L1B_Rayleigh_SNR_Max
!
!       string_param  = "Rayleigh_snr_channel_A, Obs bin "//trim(bin_string)
!       ThresholdCheckOK=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
!            screening_type,error_flag,&
!            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
!       if (.not. ThresholdCheckOK) then
!          IF (L1B_Screening%Obs_Screening .eq. L1B_File_OK) &
!               L1B_Screening%Obs_Screening = L1B_Rayl_SNR_A
!       endif
!       
!       ! screen Rayleigh_snr_channel_B
!       val_FAdoxy     = brc_group%L1B(brc_group%first_BRC)%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)%&
!                        Rayleigh_snr_channel_B
!       val_FAdoxy_min = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
!                        L1B_Rayleigh_SNR_Min
!       val_FAdoxy_max = L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params%&
!                        L1B_Rayleigh_SNR_Max
!
!       string_param  = "Rayleigh_snr_channel_B, Obs bin "//trim(bin_string)
!       ThresholdCheckOK=ThresholdCheck_FAdoxy(val_FAdoxy,string_param,&
!            screening_type,error_flag,&
!            upper_thr=val_FAdoxy_max,lower_thr=val_FAdoxy_min)
!       if (.not. ThresholdCheckOK) then
!          IF (L1B_Screening%Obs_Screening .eq. L1B_File_OK) &
!               L1B_Screening%Obs_Screening = L1B_Rayl_SNR_B
!       endif
!
!    enddo
!    
!    
!    
!    !do r=1,N_range_gates
!       ! screen .........
!       ! to do: error quantifiers
!       !     real(r8_)   :: error_quant_Mie
!       !     real(r8_)   :: error_quant_Rayleigh
!       !     real(r8_)   :: error_quant_Rayleigh_channel_A
!       !     real(r8_)   :: error_quant_Rayleigh_channel_B
!
!       ! This parameter is not screened; no threshold parameter available !!!
!     !  val_IntAl     = brc_group%L1B(brc_group%first_BRC)%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)&
!     !                  %Mie_wind_velocity_std_dev
!       !val_IntAl_thr = ???
!
!   ! enddo
!   
! Poli: end of out-of-place section.
    
!  #]

  end subroutine L1B_PCD_ADS_Obs_Screening
    !  #]
  !-----------------------------
  subroutine L1B_GWD_ADS_MieMeas_Screening(L1B_Meas_GWD, m, &
                                           L1B_Screening,&
                                           L1B_Screening_Params,&
                                           screening_type,&
                                           error_flag)
    !  #[
    type(Meas_GWD_type),             intent(in)    :: L1B_Meas_GWD
    integer,                         intent(in)    :: m
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer :: r
    integer :: first_excluded_range_gate
    logical :: val_logical

    ! init
    error_flag = no_error

    ! ===========  3. Set L1B_Screening%Mie_Meas() by screening
    !                 L1B GWD Measurement-Scale data
    
    ! Initialization of L1B_Screening%Mie_Meas(m)%Meas_QC already done
    ! by L1B_PCD_ADS_Screening

    ! Section 3.2a. Update L1B_Screening%Mie_Meas(m)%Bin_Screening(r)%Bin_QC
    !               if L1B reports the range bin as "below ground"
    
    !  screen: Mie_Meas_GWD%Ground_Wind_Detected; 

    ! this logical parameter includes the validity check by L1BP
    val_logical   = L1B_Meas_GWD%Mie_Meas_GWD%Ground_Wind_Detected
    
    if (val_logical) then
       
       call get_first_excluded_bin(L1B_Meas_GWD%Mie_Meas_GWD,&
                                   first_excluded_range_gate, error_flag)
       
       do r=first_excluded_range_gate,N_range_gates
          
          IF ( L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC .eq.&
               L1B_Mie_Bin_OK) &
               L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC =&
               L1B_Mie_Bin_Below_Surface
          
       enddo
       
    endif

  end subroutine L1B_GWD_ADS_MieMeas_Screening
    !  #]
  subroutine L1B_GWD_ADS_RaylMeas_Screening(L1B_Meas_GWD, m, &
                                            L1B_Screening,&
                                            L1B_Screening_Params,&
                                            screening_type,&
                                            error_flag)
    !  #[
    type(Meas_GWD_type),             intent(in)    :: L1B_Meas_GWD
    integer,                         intent(in)    :: m
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer :: r
    integer :: first_excluded_range_gate
    logical :: val_logical

    ! init
    error_flag = no_error

    ! ===========  3. Set L1B_Screening%Rayl_Meas() by screening
    !                 L1B GWD Measurement-Scale data
    
    ! Initialization of L1B_Screening%Rayl_Meas%Meas_QC already done
    ! by L1B_PCD_ADS_Screening
    
    ! Section 3.2b. Update L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC
    !               if L1B reports the range bin as "below ground"
    
    !  screen: Rayleigh_Meas_GWD%Ground_Wind_Detected; 
    ! this logical parameter includes the validity check by L1BP
    val_logical   = L1B_Meas_GWD%Rayleigh_Meas_GWD%Ground_Wind_Detected
    
    if (val_logical) then
       
       call get_first_excluded_bin(L1B_Meas_GWD%Rayleigh_Meas_GWD,&
                                   first_excluded_range_gate, error_flag)
       IF (error_flag .ne. no_error) return
       
       do r=first_excluded_range_gate,N_range_gates
          
          IF ( L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC .eq.&
               L1B_Rayl_Bin_OK) &
               L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC =&
               L1B_Rayl_Bin_Below_Surface
          
       enddo
       
    endif

  end subroutine L1B_GWD_ADS_RaylMeas_Screening
    !  #]
  !-----------------------------
  subroutine L1B_US_MDS_MieMeas_Screening(L1B_US, m, &
                                          L1B_Screening,&
                                          L1B_Screening_Params,&
                                          screening_type,&
                                          error_flag)
    !  #[
    type(US_type),                   intent(in)    :: L1B_US
    integer,                         intent(in)    :: m
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer :: r
    integer(IntAuc) :: flags, flags_copied
    logical :: use_signal
    character(len=50)  :: meas_string, bin_string
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=512) :: log_text

    ! init
    error_flag = no_error

    !call logmsg(log_debug, &
    !            "L1B_US_MDS_MieMeas_screening not yet fully implemented")

    ! check the validity of the Data_Quality_Flag
    rangegate_loop: DO r=1,N_range_gates

       ! bit 1: overall validity. Data invalid 1, otherwise 0
       ! bit 2: SNR ratio below given threshold 1, otherwise 0
       ! bit 3: Data saturation found 1, otherwise 0 
       ! bit 4: Data spike found 1, otherwise 0
       ! bit 5: Measurement-level validity spare. Default 0
       ! bit 6: Source packet invalid 1, otherwise 0
       ! bit 7: Laser frequency not locked 1, otherwise 0
       ! bit 8: Spacecraft attitude not on target 1, otherwise 0
       flags = L1B_US%Mie(r)%Data_Quality_Flag
       
       ! NOTE: bit 2 is now a flag indicating a SNR threshold check result
       !       on measurement level. This does not mean that there is no
       !       proper SNR after accumulation upto 1 or more BRC's!!!
       !       Therefore the L2BP code does not consider it sufficient
       !       reason to flag the data invalid if this bit is set.
       !       (currently the L1BP v6.00 uses SNR_Threshold=15.0 as default
       !       for the Rayleigh channel and SNR_Threshold=10.0 as default
       !       for the Mie channel)
       
       use_signal = .true.
       IF (flags .gt. 0) then
          ! see if any bits remain set if we remove bit 2 (SNR flag)
          ! and bit 1 (overall flag, which is always set if bit 2 is set)
          flags_copied = flags
          call ee_bit_clear(flags_copied,1)
          call ee_bit_clear(flags_copied,2)
          IF (flags_copied .ne. 0) THEN
             ! some other bit flag is raised, so don't trust this 
             ! measurement and prevent further processing
             use_signal = .false.
          END IF
       END IF

       IF (.not. use_signal) then
          ! measurement value to be added to logmsg
          write(meas_string, '(I3)') m
          ! bin value to be added to logmsg
          write(bin_string, '(I3)') r

          call SetIntAucFlags(flags, &
                              str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return

          log_text(:) = ' '
          log_text = "Mie US data flagged as invalid !!! "//&
               "for measurement "//trim(meas_string)//" rangebin "//&
               trim(bin_string)//" TEST: flags = "//trim(str_IntAucFlags)

          IF (ee_bit_test(flags,1)) &
               log_text = trim(log_text)//" bit 1 set: overall validity"
          ! disabled, see above NOTE for details
          !IF (ee_bit_test(flags,2)) &
          !    log_text = trim(log_text)//" bit 2 set: Bin-level validity spare"
          IF (ee_bit_test(flags,3)) &
               log_text = trim(log_text)//" bit 3 set: Data saturation found"
          IF (ee_bit_test(flags,4)) &
               log_text = trim(log_text)//" bit 4 set: Data spike found"
          IF (ee_bit_test(flags,5)) &
               log_text = trim(log_text)//" bit 5 set: "//&
                          "Measurement-level validity spare"
          IF (ee_bit_test(flags,6)) &
               log_text = trim(log_text)//" bit 6 set: Source packet invalid"
          IF (ee_bit_test(flags,7)) &
               log_text = trim(log_text)//" bit 7 set: "//&
                          "Laser frequency not locked"
          IF (ee_bit_test(flags,8)) &
               log_text = trim(log_text)//" bit 8 set: "//&
                          "Spacecraft attitude not on target"

          call logmsg(log_science_warn, trim(log_text))
          
          ! store the result
          if (L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC .eq. &
              L1B_Mie_Bin_OK) &
              L1B_Screening%Mie_Meas%Bin_Screening(r)%Bin_QC = &
              L1B_Mie_Bin_US_Invalid
       END IF

    END DO rangegate_loop
    
  end subroutine L1B_US_MDS_MieMeas_Screening
    !  #]
  subroutine L1B_US_MDS_RaylMeas_Screening(L1B_US, m, &
                                           L1B_Screening,&
                                           L1B_Screening_Params,&
                                           screening_type,&
                                           error_flag)
    !  #[
    type(US_type),                   intent(in)    :: L1B_US
    integer,                         intent(in)    :: m
    TYPE(L1B_Input_Screening_type),  intent(inout) :: L1B_Screening
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    character(31),                   intent(in)    :: screening_type
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer :: r
    integer(IntAuc) :: flags, flags_copied
    logical :: use_signal
    character(len=50)  :: meas_string, bin_string
    character(len=maxlen_IntAucFlags) :: str_IntAucFlags
    character(len=512) :: log_text

    ! init
    error_flag = no_error

    !call logmsg(log_debug,&
    !            "L1B_US_MDS_RaylMeas_screening not yet fully implemented")

    ! check the validity of the Data_Quality_Flag
    rangegate_loop: DO r=1,N_range_gates

       ! bit 1: overall validity. Data invalid 1, otherwise 0
       ! bit 2: SNR ratio below given threshold 1, otherwise 0
       ! bit 3: Data saturation found 1, otherwise 0 
       ! bit 4: Data spike found 1, otherwise 0
       ! bit 5: Measurement-level validity spare. Default 0
       ! bit 6: Source packet invalid 1, otherwise 0
       ! bit 7: Laser frequency not locked 1, otherwise 0
       ! bit 8: Spacecraft attitude not on target 1, otherwise 0
       flags = L1B_US%Rayleigh(r)%Data_Quality_Flag
       
       ! NOTE: bit 2 is now a flag indicating a SNR threshold check result
       !       on measurement level. This does not mean that there is no
       !       proper SNR after accumulation upto 1 or more BRC's!!!
       !       Therefore the L2BP code does not consider it sufficient
       !       reason to flag the data invalid if this bit is set.
       !       (currently the L1BP v6.00 uses SNR_Threshold=15.0 as default
       !       for the Rayleigh channel and SNR_Threshold=10.0 as default
       !       for the Mie channel)
       
       use_signal = .true.
       IF (flags .gt. 0) then
          ! see if any bits remain set if we remove bit 2 (SNR flag)
          ! and bit 1 (overall flag, which is always set if bit 2 is set)
          flags_copied = flags
          call ee_bit_clear(flags_copied,1)
          call ee_bit_clear(flags_copied,2)
          IF (flags_copied .ne. 0) THEN
             ! some other bit flag is raised, so don't trust this 
             ! measurement and prevent further processing
             use_signal = .false.
          END IF
       END IF

       IF (.not. use_signal) then
          ! measurement value to be added to logmsg
          write(meas_string, '(I3)') m
          ! bin value to be added to logmsg
          write(bin_string, '(I3)') r

          call SetIntAucFlags(flags, &
                              str_IntAucFlags,error_flag)
          if (error_flag .ne. no_error) return

          log_text(:) = ' '
          log_text = "Rayleigh US data flagged as invalid !!! "//&
               "for measurement "//trim(meas_string)//" rangebin "//&
               trim(bin_string)//" TEST: flags = "//trim(str_IntAucFlags)
          
          IF (ee_bit_test(flags,1)) &
               log_text = trim(log_text)//" bit 1 set: overall validity"
          ! disabled, see above NOTE for details
          !IF (ee_bit_test(flags,2)) &
          !    log_text = trim(log_text)//" bit 2 set: Bin-level validity spare"
          IF (ee_bit_test(flags,3)) &
               log_text = trim(log_text)//" bit 3 set: Data saturation found"
          IF (ee_bit_test(flags,4)) &
               log_text = trim(log_text)//" bit 4 set: Data spike found"
          IF (ee_bit_test(flags,5)) &
               log_text = trim(log_text)//" bit 5 set: "//&
                          "Measurement-level validity spare"
          IF (ee_bit_test(flags,6)) &
               log_text = trim(log_text)//" bit 6 set: Source packet invalid"
          IF (ee_bit_test(flags,7)) &
               log_text = trim(log_text)//" bit 7 set: "//&
                          "Laser frequency not locked"
          IF (ee_bit_test(flags,8)) &
               log_text = trim(log_text)//" bit 8 set: "//&
                          "Spacecraft attitude not on target"

           call logmsg(log_science_warn, trim(log_text))
          
          ! store the result
          if (L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC .eq. &
              L1B_Rayl_Bin_OK) &
              L1B_Screening%Rayl_Meas%Bin_Screening(r)%Bin_QC = &
              L1B_Rayl_Bin_US_Invalid
       END IF

    END DO rangegate_loop
    
  end subroutine L1B_US_MDS_RaylMeas_Screening
    !  #]
  !-----------------------------
  subroutine Screen_L1B_Data(L1B,WorkingData, m, &
                             L1B_Screening_Params,&
                             error_flag)
    !  #[
    ! this routine screens L1B input values and writes
    ! the results to the L2B_PCD_ADS%L1B_Screening_Params data structure
    TYPE(L1B_BRC_DataType), dimension(:), pointer  :: L1B ! input 
    TYPE(WorkingDataType),           intent(inout) :: WorkingData
    integer,                         intent(in)    :: m
    TYPE(L1B_Screening_Params_type), intent(in)    :: L1B_Screening_Params
    integer,                         intent(out)   :: error_flag
    
    ! local variable
    character(31)   :: screening_type
    integer :: L1B_brc, L1B_meas

    ! init
    error_flag = no_error

    L1B_brc  = WorkingData%Meas_Level_Data(m)%Which_L1B_BRC
    L1B_meas = WorkingData%Meas_Level_Data(m)%Which_L1B_Meas_within_this_BRC

    !  #[ screen L1B PCD ADS Mie-measurement data
    screening_type = "L1B_PCD_ADS_MieMeas_Screening"
    call L1B_PCD_ADS_MieMeas_Screening(&
         L1B(L1B_brc)%PCD_ADS%Measurement_PCD(L1B_meas),&
         WorkingData,&
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,screening_type,m,&
         error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ screen L1B PCD ADS Rayleigh-measurement data
    screening_type = "L1B_PCD_ADS_RaylMeas_Screening"
    call L1B_PCD_ADS_RaylMeas_Screening(&
         L1B(L1B_brc)%PCD_ADS%Measurement_PCD(L1B_meas),&
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,screening_type,m,&
         error_flag)
    IF (error_flag .ne. no_error) return
       !  #]
    !  #[ screen L1B PCD ADS observation level data
    ! Obs. screening stores L1B BRC Obs level screening results
    ! on measurement level. This is needed because a L2B group
    ! no longer corresponds by definition to a L1B BRC
    screening_type = "L1B_PCD_ADS_Obs_Screening"
    call L1B_PCD_ADS_Obs_Screening(&
         L1B(L1B_brc)%PCD_ADS%Observation_PCD, &
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,screening_type,m,&
         error_flag)
    !  #]
    
    !call logmsg(log_debug,"L1B_GWD_ADS_Meas_screening not fully implemented")
    ! TODO: screen all pcd items associated with this dataset
    ! TODO: fill WorkingData items with missing_indicator when invalid
    ! (and maybe move this step into Copy_L1B_fields_to_WorkingData)
    ! TODO: screen L1B_GWD_ADS items that interest us to be in a sensible
    !       range and fill L1B_Screening items accordingly
    
    !  #[ screen L1B GWD ADS Mie-measurement data
    screening_type = "L1B_GWD_ADS_MieMeas_Screening"
    call L1B_GWD_ADS_MieMeas_Screening(&
         L1B(L1B_brc)%GWD_ADS%Meas_GWD(L1B_meas), &
         m, &
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,screening_type,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ screen L1B GWD ADS Rayleigh-measurement data
    screening_type = "L1B_GWD_ADS_RaylMeas_Screening"
    call L1B_GWD_ADS_RaylMeas_Screening(&
         L1B(L1B_brc)%GWD_ADS%Meas_GWD(L1B_meas), &
         m, &
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,screening_type,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !call logmsg(log_debug,"L1B_GWD_ADS_ObsMeas_screening not yet implemented")
    
    !call logmsg(log_debug,"L1B_Meas_ADS_MieMeas_screening not yet implemented")
    !call logmsg(log_debug,&
    !            "L1B_Meas_ADS_RaylMeas_screening not yet implemented")
    !call logmsg(log_debug,"L1B_Meas_ADS_ObsMeas_screening not yet implemented")
    ! see todo remarks above
    
    !call logmsg(log_debug, &
    !            "L1B_US_MDS_MieMeas_screening not yet fully implemented"
    !  #[ screen L1B US MDS Mie-measurement data
    screening_type = "L1B_US_MDS_MieMeas_Screening"
    call L1B_US_MDS_MieMeas_Screening(&
         L1B(L1B_brc)%US_MDS%Meas_US(L1B_meas), m, &
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,&
         screening_type,&
         error_flag)
    !  #]
    !  #[ screen L1B US MDS Rayleigh-measurement data
    screening_type = "L1B_US_MDS_RaylMeas_Screening"
    call L1B_US_MDS_RaylMeas_Screening(&
         L1B(L1B_brc)%US_MDS%Meas_US(L1B_meas), m, &
         WorkingData%Meas_Level_Data(m)%L1B_Input_Screening,&
         L1B_Screening_Params,&
         screening_type,&
         error_flag)
    !  #]
    !call logmsg(log_debug,,"L1B_US_MDS_ObsMeas_screening not yet implemented")
    ! see todo remarks above
    
    !call logmsg(log_debug,"L1B_WV_MDS_MieMeas_screening not yet implemented")
    !call logmsg(log_debug,"L1B_WV_MDS_RaylMeas_screening not yet implemented")
    !call logmsg(log_debug,"L1B_WV_MDS_ObsMeas_screening not yet implemented")
    ! see todo remarks above
    
  end subroutine Screen_L1B_Data
  !  #]
  subroutine get_first_excluded_bin(&
                      Common_Meas_GWD,&
                      first_excluded_range_gate, error_flag)
    !  #[
    ! this routine determines the first range gate to be excluded because
    ! of ground detection in L1B processing and writes
    ! the results to first_excluded_range_gate
    TYPE(Common_Meas_GWD_Type),      intent(in)    :: Common_Meas_GWD
    integer,                         intent(out)   :: first_excluded_range_gate
    integer,                         intent(out)   :: error_flag

    ! local variables
    integer                 :: i

    ! init
    error_flag = no_error

    first_excluded_range_gate = N_range_gates + 1
    do i = 1, size(Common_Meas_GWD%Ground_Bin_Properties)

       if ( Common_Meas_GWD%Ground_Bin_Properties(i)%Ground_Bin_Num /= 0 ) then
         if ( Common_Meas_GWD%Ground_Bin_Properties(i)%Ground_Bin_Num .lt. &
              first_excluded_range_gate ) &
                 first_excluded_range_gate = &
                    Common_Meas_GWD%Ground_Bin_Properties(i)%Ground_Bin_Num
       endif
    enddo

    ! TODO: Possibly check for invalid value of first_excluded_range_gate?

    ! Because of vertical error correlation, exclude from one range gate above
    IF ( first_excluded_range_gate <= N_range_gates ) &
         first_excluded_range_gate = first_excluded_range_gate - 1

  end subroutine get_first_excluded_bin
  !  #]
  !-----------------------------
end module screening_l1b_data
