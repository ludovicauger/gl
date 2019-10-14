module HLOS_retrieval
  !  #[ Description:

  !     A module to
  !     - compute HLOS retrievals for the Mie and Rayleigh channels
  !     - compute associated error quantifiers
  !
  ! code extracted from the file ../Classification/classification.F90
  ! on: 30-Aug-2006 by D. Tan, ECMWF
  ! 
  ! Modifications: 
  ! 30-Aug-2006 D. Tan       First extraction from another file
  ! 22-Sep-2006 J. de Kloe   Add checks for missing values
  ! 13-Oct-2006 David Tan    Bug fix in a print statement
  ! 23-Oct-2006 D. Tan       Use of WorkingDataStructure for old L2B-working
  ! 03-Nov-2006 J. de Kloe   added check to prevent crash when no 
  !                          collocated AMD profile is present
  ! 07-Nov-2006 P. Poli     Move definition of numMRCFreqSteps to L1B_Cal_ads
  ! 08-Nov-2006 P. Poli     Remove the spectrometer_index_offset that was
  !                         previously required to handle the missing first
  !                         2 pixels in Mie_reference_pulses and
  !                         Mie_measurement_data spectrometer counts.
  !                         TODO: check if we still need
  !                         to overwrite pixels 1 and 2 using pixels 3 and 4.
  ! 13-Nov-2006 J. de Kloe  replaced the use of L2B%Obs elements by the
  !                         corresponding working data struct elements
  !                         and moved some copy/scaling instructions
  !                         to Format_and_Copy_WD_to_L2B_Outp()
  ! 08-Feb-2007 P. Poli     Use proper elevation angles
  ! 14-Feb-2007 P. Poli     Remove tobs correction (now done in L1bP)
  ! 18-Apr-2007 D. Tan      Use WorkingDataStructure T and p in Rayleigh 
  !                         processing
  ! 24-Apr-2007 D. Tan      Remove L2B%PreProcAuxMetData, other commented
  !                         code, and obsolete alt_geoid_from_wgs84.
  ! 29-May-2007 D. Tan      Tidy some comments
  ! 30-Jul-2007 P. Poli     Make RBC dataflow explicit
  ! 04-Sep-2007 P. Poli     change L1B_DataType to L1B_BRC_DataType,
  !                         change L2BC_DataType to L2BC_BRC_DataType
  ! 03-Oct-2007 G.J. Marseille Use proper definition for elevation and 
  !                            incidence angle in subroutines
  !                            ErrorQuantRay_1Bweighted and 
  !                            ErrorQuantMie_1Bweighted
  ! 17-Oct-2007 G.J. Marseille Internal reference calibration bug giving 
  !                            50 m/s Mie bias
  !                            Temporary solution to set 
  !                            raw_response_int_ref = 10.5
  ! 03-Dec-2007 P. Poli     move spectrometer_index_offset to module
  !                         mieresponse.F90 for consistency with where 
  !                         variables num*ACCDCols are defined
  !                         re-introduce tobs correction (no more done in
  !                         L1bP)
  ! 16-Jan-2008 J. de Kloe  phase out integer kind i_
  ! 12-Mar-2008 J. de Kloe  adapted to changed interface of DirectBinaryIO
  ! 29-May-2008 J. de Kloe  adapted Process_Mie_Observations to store whether
  !                         warmup pulses where used for a given observation 
  !                         and rangebin, or not.
  ! 30-May-2008 J. de Kloe  same thing for the Rayleigh channel
  ! 12-Jun-2008 J. de Kloe  updated the ground_velocity corrections to be
  !                         consistent with the L1b DPM again (i.e. introduced
  !                         HBE terms for Mie and Rayleigh, and cross correcting
  !                         the Rayleigh channel with Mie results).
  !                         All terms are still zero, no data is yet copied from
  !                         L1B, so the output should not yet change.
  ! 17-Jul-2008 J. de Kloe  moved the actual determination of the use of warmup
  !                         pulses to a new module in the
  !                         Meas_Selection_Weighting dir, to allow discarding
  !                         measurements using warmup pulses below a given
  !                         altitude
  ! 26-Sep-2008 J. de Kloe  added a number of additional NaN and Inf tests
  !                         to verify the outputs of Rayl_Brill_Proc_Single()
  ! 22-Oct-2008 J. de Kloe  added filling the fields 
  !                         L2B%Mie_MDS%start_of_obs_datetime and
  !                         L2B%Rayleigh_MDS%start_of_obs_datetime
  ! 24-Oct-2008 J. de Kloe  removing printing warnings about 3 already
  !                         removed placeholders
  ! 07-Nov-2008 J. de Kloe  rename Geoid_Separation_of_Height_Bin to 
  !                         Geoid_Separation
  ! 28-Nov-2008 J. de Kloe  change the zero_wind_correction for both 
  !                         channels to use the actual number used by 
  !                         the L1B processing stage (which might
  !                         be either the local or the HBE correction).
  ! 01-Dec-2008 J. de Kloe  rewired the ZWC calculation to actually
  !                         use the new L2B AuxPar settings
  ! 08-Dec-2008 J. de Kloe  added REALACC commands around a number of logging
  !                         messages that print real numbers
  ! 28-Jan-2009 J. de Kloe  converted a number of threshold warnings on the 
  !                         results from the Rayl_Brill_Proc_Single call
  !                         from normal prints to logmsg() calls
  ! 06-Feb-2009 J. de Kloe  added some code to visualise the accd counts
  !                         and the Mie-Core fit results
  ! 16-Apr-2009 J. de Kloe  fixed lat,lon,alt problem with L1B v1.11 and newer
  ! 29-May-2009 Ch. Desportes: alpha(j)**2 --> alpha(j)*alpha(j)
  ! 08-Jul-2009 J. de Kloe  fix the bug using the backscatter_ratio from the
  !                         wrong rangebin level for Rayleigh HLOS
  !                         processing ....
  ! 09-Sep-2009 D. Tan      Linear inversion of Rayleigh Reference Pulse signals
  ! 21-Sep-2009 D. Tan      Sign convention for frequency_to_wind_factor
  ! 28-Sep-2009 D. Tan      AUX_RBC inversion for Rayleigh Reference Pulse
  !                         signals
  ! 16-Nov-2009 D. Tan      Prototype asymmetric height assignment for Rayleigh
  ! 24-Nov-2009 D. Tan      Check ValFlag_[meas,ref] from Mie core outputs
  ! 30-Nov-2009 D. Tan      Check 4 places for missing to prevent overwriting
  ! 01-Dec-2009 D. Tan      Tidying, especially frequency_to_wind_factor
  ! 02-Dec-2009 D. Tan      Activate spectral nonlinearity correction for Mie
  ! 04-Dec-2009 J. de Kloe  added some deallocation statements
  ! 08-Jan-2010 J. de Kloe  small cleanup, and a todo added
  ! 15-Jan-2010 D. Tan      Switches for Mie zero_frequency terms
  ! 03-Feb-2010 J. de Kloe  added exception handling to subroutine
  !                         spectral_nonlinear_correction
  ! 17-Mar-2010 J. de Kloe  use profileinterpolate in stead of reimplementing
  !                         linear interpolation using hunt_nearest
  ! 25-Mar-2010 J. de Kloe  implemented SNR_threshold profile
  ! 31-Mar-2010 J. de Kloe  moved correction data used by
  !                         spectral_nonlinear_correction
  !                         into the WorkingData structure, and removed the old
  !                         annotated versions of spectral_nonlinear_correction
  ! 20-Apr-2010 D. Tan      Activate some aux_par_2b switches
  ! 22-Apr-2010 D. Tan      Trapping of negative lid_term
  ! 22-Apr-2010 D. Tan      Use FAdoxy_to_IntAs to set Bin%Mie_Wind_Velocity
  ! 07-May-2010 J. de Kloe  wired weight_col20 to the corresponding L2B
  !                         AuxPar setting
  ! 24-May-2010 D. Tan      Add checks for missing values
  ! 07-Jul-2011 J. de Kloe  remove workarounds to read old L1B file versions
  ! 01-Sep-2011 J. de Kloe  remove handling of warmup pulses
  ! 21-Sep-2011 J. de Kloe  adapt to new grouping scheme
  ! 14-Nov-2011 J. de Kloe  small bugfix in usage of N_Meas_in_Group
  ! 24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  ! 02-Dec-2011 J. de Kloe  adapted to workingdata changes
  ! 14-Dec-2011 J. de Kloe  adapted to workingdata changes
  ! 04-Jan-2012 J. de Kloe  adapted to workingdata changes
  ! 11-Jan-2012 J. de Kloe  changed looping to new grouping scheme
  ! 20-Jan-2012 J. de Kloe  adjustment of the thresholds on the Rayleigh 
  !                         core results
  ! 23-Jan-2012 J. de Kloe  move ZWC/ground velocity calculation to separate 
  !                         subroutines for Mie and Rayleigh and fill
  !                         a number of extra fields that where still missing
  ! 25-Jan-2012 J. de Kloe  implement setting of flags in case Mie validity
  !                         problems are detected
  ! 26-Jan-2012 J. de Kloe  adapted to workingdata changes
  ! 30-Jan-2012 J. de Kloe  reworked Mie channel processing to use linked lists
  !                         for windresults and profiles
  ! 02-Feb-2012 J. de Kloe  ditto for the Rayleigh channel
  ! 08-Feb-2012 J. de Kloe  small bugfix (correct length of rangebin_str)
  !                         and a small realacc adjustment
  ! 23-Feb-2012 J. de Kloe  remove some unused subroutine parameters
  ! 06-Mar-2012 J. de Kloe  store some more results in workingdata
  ! 26-Mar-2012 J. de KLoe  bugfix in calculation of Integration_Length
  ! 28-Mar-2012 J. de Kloe  added filling of flags for the Rayleigh processing
  ! 05-May-2012 J. de Kloe  use MieCore parameters as defined in WorkingData
  !                         in stead of directly using the AuxPar values
  !                         to allow copying the L1B settings if desired.
  ! 09-May-2012 J. de Kloe  define an additional QC flag
  ! 15-Nov-2012 J. de Kloe  remove all raw print statements and replace
  !                         relevant ones with logmsg() calls
  ! 21-Nov-2012 J. de Kloe  add workaround for gfortran bug in warning print
  ! 31-Jan-2013 M. Rennie   Changed check on RR to have min and max 
  !                         and alter corr0drho_min value
  ! 13-Aug-2013 M. Rennie   Included internal reference error in Mie error
  !                         quantifier
  ! 15-Aug-2013 M. Rennie   Add a new Mie error quantifier based on
  !                         weighted/non-weighted
  !                         linear least-squares fit error covariance
  ! 22-Aug-2013 M. Rennie   Mie validity flag dependent on error estimate
  !                         being OK
  ! 12-Nov-2013 M. Rennie   Ray validity flag dependent on error estimate
  !                         being OK  
  ! 10-Feb02914 J. de Kloe  adapt case statements to F90 standard
  ! 06-Feb-2014 M. Rennie   Put a few prints inside scientific_debug
  ! 25-Feb-2014 J. de Kloe  remove obsolete debugplot feature
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !
  ! 17-Mar-2014 M. Rennie   Added a refined SNR calculation for Mie
  ! 07-Apr-2014 J. de Kloe  phase out verbosity module
  ! 10-Apr-2014 M. Rennie   Include int ref error in Rayleigh error
  !                         calculation   
  ! 15-Apr-2014 J. de Kloe  clean-ups to prevent real comparison warnings
  ! 16-Apr-2014 J. de Kloe  add filling of SatRange fields
  ! 29-Apr-2014 J. de Kloe  rename IncAngle to IncAngle_bottom/vcog/top
  ! 24-Oct-2014 M. Rennie   Ensure skip_Mie_nonlin_correction is from AUX_PAR_2B
  !                         not hardcoded.
  ! 19-Dec-2014 M. Rennie   Allow calculation of LOS wind
  ! 06-Feb-2015 M. Rennie   Pass freq_to_wind_factor to Rayleigh processing
  ! 17-Mar-2015 M. Rennie   Set hlos_error estimate > max_hlos_error to missing
  ! 13-May=2015 M. Rennie   Include radiometric gain in Mie error estimates
  ! 25-Jun-2015 J. de Kloe  change some prints into logmsg calls and
  !                         make some logmsg calls less verbose
  ! 07-Oct-2015 J. de Kloe  correct Integration_Length calculation
  ! 08-Oct-2015 J. de Kloe  reshuffle code to move height assignment
  !                         algorithm in its own function
  ! 19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  ! 17-Mar-2016 J. de Kloe  implement new Rayleigh height assignment method
  !                         as agreed in ccn6 wp2550, item 1;
  !                         and activate AuxPar switches
  ! 24-Mar-2016 J. de Kloe  prevent division by zero
  ! 27-Sep-2016 M. Rennie   Provide RBC algorithm params via AUX_PAR
  ! 30-Sep-2016 M. Rennie   Allow control of RB Mie correction via AUX_PAR
  ! 04-Oct-2016 M. Rennie   Add range dependent bias (RDB) correction
  !                         controlled via AUX_PAR
  ! 14-Dec-2016 J. de Kloe  implement flag_cloud_Rayl_results_invalid
  !                         and flag_clear_Mie_results_invalid switches
  ! 22-Dec-2016 M. Rennie   Avoid crash if top/bottom of range-bin have same
  !                         altitude in determine_vcog
  ! 03-Mar-2017 M. Rennie   Avoid crash using
  !                         calculate_from_pressure_and_temperature
  !                         due to missing beta_m, due to missing p,T
  ! 14-Apr-2017 J. de Kloe  some clean-ups in vcog calculation
  ! 03-Aug-2017 M. Rennie   Modify ErrorQuantMie_core2 to allow < 1
  !                         ACCD counts (change in Mie internal illumination)
  !                         and add more prints for scientific_debug 
  ! 08-Aug-2017 J. de Kloe  add 2nd set of MieCore parameters for intref fitting
  ! 10-Aug-2018 M. Rennie   bug-fix: the peak location pixel values should be 
  !                         indexed in the useful range (1-16) when compared to MRC
  !
  !  #]
  !  #[ Modules used:

  USE RBC_DataStructure, only: RBC_DataType
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
       RBC_Algorithm_Params_Type, &
       Mie_Algorithm_Params_type, &
       !Mie_Core_Algorithm_Params_type, &
       ErrorQuantMethod_Ray_1Bweighted, &
       ErrorQuantMethod_Ray_iliad_sens, &
       ErrorQuantMethod_Mie_1Bweighted, &
       ErrorQuantMethod_Mie_core_sens,  &
       ErrorQuantMethod_Mie_core_sens2, &       
       ZWC_scheme_use_total_L1B_corr, &
       ZWC_scheme_copy_L1B_settings, &
       ZWC_scheme_use_L2B_settings, &
       ZWC_Params_Type, Altitude_Reference_Geoid, &
       Altitude_Reference_DEM, &
       Rayl_HghtAssMeth_UseFixedWeight, &
       Rayl_HghtAssMeth_Calc_From_P_T, &
       Rayl_HghtAssMeth_Climatological, &
       Mie_HghtAss_Meth_UseFixedWeight
  USE RayleighBrillouinProcessing, only: Rayl_Brill_Proc_Single, &
                                         RRmes_threshold_min, &
                                         RRmes_threshold_max
  USE MieResponse, only: ComputeMieResponse, numACCDCols, numUsefulACCDCols, &
                         spectrometer_index_offset
  USE MolScat, only: get_ref_mol_scat, calc_molecular_backscatter3, &
       calc_molecular_backscatter, calc_molecular_backscatter2
       
  USE Working_DataStructure, only: WorkingDataType, &
       WD_MieWindResultType      => MieWindResultType, &
       WD_RayleighWindResultType => RayleighWindResultType, &
       MieRangeGateType,      & ! on meas. level !
       RayleighRangeGateType, & ! on meas. level !
       Meas_Level_Data_Type, Mie_Core_Pars_Type, &
       PrintRaylGroupResults, RayleighMeasurementType, & ! for debugging only
       PrintWorkingData
  USE EE_CFI_Datatypes,  only: IntAl, IntAs, IntAus, IntAuc, &
                         missing_IntAl,              &
                         DateTimeMissing,            &
                         FAdoxy_to_IntAl,  FAdoxy_to_IntAs,  &
                         FAdoxy_to_IntAul, FAdoxy_to_IntAus, &
                         FAdoxy, missing_indicator_IntAul, &
                         SetFadoFull_or_Missing, maxlen_FAdoxy_full, &
                         SetIntAl, maxlen_IntAl, missing_indicator_IntAl,&
                         missing_indicator_FAdoxy, ee_bit_set_IntAuc
!  USE BrcGrouping, only: brc_group_type

  !support modules
  USE Numerics, only: r8_, &
                      int_to_real8, intarr_to_real8arr, &
                      missing_indicator_real_r8, missing_real,&
                      missing_indicator_integer, missing_int, &
                      is_PosInf, is_NegInf, is_NaN
  USE ErrorHandler, only: no_error, error_allocate, error_reading_file, &
                          error_programming, error_out_of_valid_range
  USE AeolusConstants,   only: pi, N_range_gates
  !USE Interp1,           only: hunt_nearest
  USE StringTools, only :  to_lowercase, chararray2string, string2chararray
  USE Logging, only: logmsg, log_warn, log_error, log_info, &
                     log_debug, log_progress, log_science_warn
  USE L1B_Meas_ADS, only: Mie_spectrometer_count_type
  USE L1B_US_MDS,   only: Rangebin_US_Rayleigh_type
  USE L1B_PCD_ADS,  only: Meas_Alt_Bin_PCD_type
  USE ProfileInterpolate, only: profile_type, interpolate
  USE latlon_handling, only: get_distance_grcircle
  USE Arraytools, only: finvert_simple 

  USE L2B_parameters, only: Obs_Type_clear_returns, Obs_Type_cloudy_returns
  USE L2B_proc_settings, only: scientific_debug
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! for near_zero checks
  real(r8_), parameter :: eps = 1.e-10_r8_
  !logical, parameter :: scientific_debug = .true.
  
! [not needed anymore]
  ! a variable to remember if the module was initialised or not.
!  logical, save :: hlos_retrieval_initialised = .false.

  !  #]
  !  #[ Module interface

  ! all routines/functions are public unless stated otherwise below
  ! private section empty
  !  #]
contains
  !--------------------------------------------- 
  function variance_from_us_and_snr( useful_signal, snr ) result(variance)
    !  #[
    real(r8_), intent(in) :: useful_signal
    real(r8_), intent(in) :: snr

    real(r8_) :: variance ! output

    ! local variables
    real(r8_) :: standard_error

    variance = missing_indicator_real_r8

    ! TODO: More robust checks including
    !       snr below threshold
    if ( ( abs(snr) .gt. eps )                          .and. &
         ( .not. missing_real( snr ) )           .and. &
         ( .not. missing_real( useful_signal ) )       &
       ) then
       standard_error = useful_signal / snr
       variance = standard_error ** 2
    end if

  end function variance_from_us_and_snr
    !  #]
  function EQRab_L1B( Useful_Signal, K2, K3 ) result(hlos_error)! FAdoxy, m/s
    !  #[
    real(r8_), intent(in) :: Useful_Signal
    real(r8_), intent(in) :: K2, K3

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output
    hlos_error = missing_indicator_real_r8

    ! Check on K3 could be done in L1B_Screening

    if ( (abs(K3) .gt. eps ) .and. ( abs(Useful_Signal) .gt. 0 ) ) then
       hlos_error = ( Useful_Signal + K2 ) ** K3
       hlos_error = hlos_error / Useful_Signal 
    end if

  end function EQRab_L1B
    !  #]
  function ErrorQuantRay_1Bweighted() result(hlos_error)! FAdoxy, m/s
!WorkingData,rayl_group_nr,weights,range_bin_index)
    !  #[
    ! these inputs are not yet used !
!    TYPE(WorkingDataType),   intent(in) :: WorkingData     ! input
!    integer,                 intent(in) :: rayl_group_nr   ! input
!    real(r8_), dimension(:), intent(in) :: weights         ! input
!    integer,                 intent(in) :: range_bin_index ! input

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    ! local variables
    real(r8_) :: Useful_Signal_A, Useful_Signal_B
    real(r8_) :: EQRa, EQRb, EQRx, fac1, fac2, EQR
    real(r8_) :: Ka2, Ka3, Kb2, Kb3
    real(r8_) :: lambda0
    real(r8_) :: elevation
    real(r8_) :: incidence
    real(r8_) :: RRSR

    hlos_error = missing_indicator_real_r8

    ! Placeholders, to be replaced by L1B values/computations
    Useful_Signal_A = 1020._r8_
    Useful_Signal_B =  250._r8_
    Ka2 = 1.1_r8_
    Ka3 = 1.2_r8_
    Kb2 = 1.3_r8_
    Kb3 = 1.4_r8_
    lambda0 = 1.5_r8_
    elevation = 1.6_r8_
    ! GJM 3-10-2007. This is a strange value (91.67 degrees) for elevation. 
    ! For now I leave it like that, but use incidence angle instead for proper
    ! definition.
    incidence = elevation
    RRSR = 1.7_r8_

    EQRa = EQRab_L1B( Useful_Signal_A, Ka2, Ka3 )
    EQRb = EQRab_L1B( Useful_Signal_B, Kb2, Kb3)
    ! TODO/WARNING: EQRa and EQRb might be missing at this point!!!
    ! so handle this before entering the next sqrt()
    EQRx = sqrt( EQRa ** 2 + EQRb ** 2 )
    ! GJM 3-10-2007. Use proper defintion for elevation and incidence angle
    !fac1 = 0.5_r8_ * lambda0 / sin( elevation )
    fac1 = 0.5_r8_ * lambda0 / sin( incidence )
    fac2 = 1._r8_ / RRSR
    EQR  = fac1 * fac2 * EQRx

    hlos_error = EQR

  end function ErrorQuantRay_1Bweighted
    !  #]
  function ErrorQuantRay_ILIAD(WorkingData,&
       rayl_group_nr,weights,range_bin_index, &
       dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho, &
       useful_signal_A, useful_signal_B) &
       result(hlos_error)! FAdoxy, m/s
    !  #[
    TYPE(WorkingDataType),   intent(in) :: WorkingData   ! input
    integer,                 intent(in) :: rayl_group_nr ! input
    real(r8_), dimension(:), intent(in) :: weights       ! input
    integer,   intent(in) :: range_bin_index ! input
    real(r8_), intent(in) :: dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho
    real(r8_), intent(in) :: useful_signal_A, useful_signal_B ! input
    ! TODO: put useful_signal_A,  useful_signal_B, etc in WorkingDataStructure?

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    ! local variables
    integer :: m, m_in_group, N_Meas_in_Group
    real(r8_) :: sum_weights
    real(r8_), dimension(size(weights)) :: squared_weights
    real(r8_), dimension(size(weights)) :: variance_meas_A
    real(r8_), dimension(size(weights)) :: variance_meas_B
    ! real(r8_) :: dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho
    real(r8_) :: useful_signal_AB
    real(r8_) :: variance_A,  variance_B
    real(r8_) :: sigma_R,  sigma_T,  sigma_P,  sigma_rho
    real(r8_) :: EQR
    type(RayleighRangeGateType), pointer :: WD_RayleighRangeGate

    ! See the document: AE-TN-ECMWF-L2P-0023, version 0.2 draft etc,
    ! (Mathematical Description of the Aeolus
    !  Level-2B Processor) for details of the derivation of these equations.

    hlos_error = missing_indicator_real_r8

    ! Working values needed for variance calculations

    N_Meas_in_Group = &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas - &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas + 1

    do m = 1, N_Meas_in_Group
       m_in_group = &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_meas + &
            m - 1

       ! Variances at measurement level for current range gate
       WD_RayleighRangeGate => &
            WorkingData%Meas_Level_Data(m_in_group)%RayleighMeas%&
                        RangeGate(range_bin_index)

       variance_meas_A(m) = variance_from_us_and_snr( &
            WD_RayleighRangeGate%Useful_Signal_Channel_A, &
            WD_RayleighRangeGate%Rayleigh_snr_channel_A)

       variance_meas_B(m) = variance_from_us_and_snr( &
            WD_RayleighRangeGate%Useful_Signal_Channel_B, &
            WD_RayleighRangeGate%Rayleigh_snr_channel_B)
       ! note that elements of variance_meas_A/B might be missing at this point,
       ! depending on what inputs we had
    end do

    sum_weights = sum(weights)
    ! determine the square of the normalised weights
    do m = 1, size(weights)
       squared_weights(m) = ( weights(m) / sum_weights ) ** 2
    end do

    ! Comment (DT): the computation of squared_weights would be tidier if
    ! the input weights were already normalized to sum to unity

    ! useful_signal_A  is an input argument
    ! useful_signal_B  is an input argument

    ! check for missing !
    IF (       .not. missing_real(useful_signal_A) &
         .and. .not. missing_real(useful_signal_B) ) THEN
       useful_signal_AB = useful_signal_A + useful_signal_B
    ELSE
       useful_signal_AB = missing_indicator_real_r8
    END IF

    ! L2B variance computations
    variance_A   = sum_with_weights( variance_meas_A, squared_weights, &
                                     normalize = .false. )
    variance_B   = sum_with_weights( variance_meas_B, squared_weights, &
                                     normalize = .false. )
    ! note that variance_A/B might be missing, depending on the inputs

    ! debug prints
    !print *,'dt_debug: useful_signal_A, useful_signal_B =', &
    !          useful_signal_A, useful_signal_B
    !print *,'dt_debug: variance_A, variance_B =', variance_A, variance_B

    ! Placeholders, to be replaced by aux met data
    sigma_T   = 0._r8_ ! Kelvin
    sigma_P   = 0._r8_ ! Check Pa or hPa for ILIAD factor
    sigma_rho = 0._r8_

    ! check all inputs for missing
    IF (       .not. missing_real(useful_signal_A) &
         .and. .not. missing_real(useful_signal_B) &
         .and. .not. missing_real(variance_A) &
         .and. .not. missing_real(variance_B) &
         .and. .not. missing_real(useful_signal_AB) &
         .and. .not. missing_real(sigma_T) &
         .and. .not. missing_real(sigma_P) &
         .and. .not. missing_real(sigma_rho) &
         .and. .not. missing_real(dHLOS_dR) &
         .and. .not. missing_real(dHLOS_dT) &
         .and. .not. missing_real(dHLOS_dP) &
         .and. .not. missing_real(dHLOS_drho) ) THEN

       ! Standard error on the L2B Rayleigh response
       sigma_R   =           (useful_signal_A**2) * variance_B ! Not variance_A
       sigma_R   = sigma_R + (useful_signal_B**2) * variance_A ! Not variance_B
       sigma_R   = sqrt( sigma_R )
       sigma_R   = 2._r8_/(useful_signal_AB**2) * sigma_R

       EQR =       ( dHLOS_dR   * sigma_R   ) ** 2
       EQR = EQR + ( dHLOS_dT   * sigma_T   ) ** 2
       EQR = EQR + ( dHLOS_dP   * sigma_P   ) ** 2
       EQR = EQR + ( dHLOS_drho * sigma_rho ) ** 2
       
       EQR = sqrt( EQR )
       hlos_error = EQR
    ELSE
       hlos_error = missing_indicator_real_r8
    END IF

    !print *,'dt_debug: dHLOS_dR, sigma_R, hlos_error =', dHLOS_dR, sigma_R, hlos_error

  end function ErrorQuantRay_ILIAD
    !  #]
  function bin_RayErrQuant(WorkingData,rayl_group_nr,weights,range_bin_index,&
                           dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho, &
                           useful_signal_A, useful_signal_B &
                          ) result(hlos_error)! FAdoxy, m/s
    !  #[
    TYPE(WorkingDataType),   intent(in) :: WorkingData   ! input
    integer,                 intent(in) :: rayl_group_nr ! input
    real(r8_), dimension(:), intent(in) :: weights       ! input
    integer,   intent(in) :: range_bin_index             ! input
    real(r8_), intent(in) :: dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho
    real(r8_), intent(in) :: useful_signal_A, useful_signal_B ! input

!    integer(IntAuc), intent(in) :: ErrorQuantMethod_Rayleigh ! input
!
!   TODO: REMOVE the following temporary hard-wired method selection
!see:
!L2BP_Settings%L2B_AuxPar%Data%WVM_Params%Error_Quantifier_Params%ErrorQuantMethod_Rayleigh
    integer(IntAuc), parameter :: ErrorQuantMethod_Rayleigh = ErrorQuantMethod_Ray_iliad_sens

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    hlos_error = missing_indicator_real_r8

    select case (ErrorQuantMethod_Rayleigh)
    case(ErrorQuantMethod_Ray_1Bweighted)
       hlos_error = ErrorQuantRay_1Bweighted() ! WorkingData,rayl_group_nr,&
!                                                weights,range_bin_index)
    case(ErrorQuantMethod_Ray_iliad_sens)
       hlos_error = ErrorQuantRay_ILIAD(WorkingData,rayl_group_nr,&
                                        weights,range_bin_index, &
                                        dHLOS_dR, dHLOS_dT, &
                                        dHLOS_dP, dHLOS_drho, &
                                        useful_signal_A, useful_signal_B)
    case default
       ! Method not known, should have been intercepted when
       ! parsing processing options
       ! return missing_indicator_real as set above
       call logmsg(log_science_warn,"WARNING in bin_RayErrQuant: "//&
                   "unknown method, returning with missing_indicator_real")
    end select

  end function bin_RayErrQuant
    !  #]
  function bin_RayErrQuant_ref(WorkingData,rayl_group_nr,weights,&
                           dHLOS_dR, &
                           useful_signal_A, useful_signal_B &
                          ) result(hlos_error)! FAdoxy, m/s
    !  #[
    TYPE(WorkingDataType),   intent(in) :: WorkingData   ! input
    integer,                 intent(in) :: rayl_group_nr ! input
    real(r8_), dimension(:), intent(in) :: weights       ! input
    real(r8_), intent(in) :: dHLOS_dR
    real(r8_), intent(in) :: useful_signal_A, useful_signal_B ! input

    ! local variables
    integer :: m, m_in_group, N_Meas_in_Group
    real(r8_) :: sum_weights
    real(r8_), dimension(size(weights)) :: squared_weights
    real(r8_), dimension(size(weights)) :: variance_meas_A
    real(r8_), dimension(size(weights)) :: variance_meas_B
    real(r8_) :: useful_signal_AB
    real(r8_) :: variance_A,  variance_B
    real(r8_) :: sigma_R
    real(r8_) :: EQR
    type(RayleighMeasurementType), pointer :: WD_Rayleigh

    real(r8_) :: hlos_error ! output
    
    ! For internal reference Rayleigh error propagation
    !--------------------------------------------------
    
    hlos_error = missing_indicator_real_r8    

    ! Working values needed for variance calculations

    N_Meas_in_Group = &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas - &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas + 1

    do m = 1, N_Meas_in_Group
       m_in_group = &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_meas + &
            m - 1

       ! Variances at measurement level
       WD_Rayleigh => &
            WorkingData%Meas_Level_Data(m_in_group)%RayleighMeas

       variance_meas_A(m) = variance_from_us_and_snr( &
            WD_Rayleigh%ref_pulses_A_spectr_count, &
            WD_Rayleigh%ref_pulses_A_SNR)

       variance_meas_B(m) = variance_from_us_and_snr( &
            WD_Rayleigh%ref_pulses_B_spectr_count, &
            WD_Rayleigh%ref_pulses_B_SNR)
       ! note that elements of variance_meas_A/B might be missing at this point,
       ! depending on what inputs we had
    end do

    sum_weights = sum(weights)
    ! determine the square of the normalised weights
    do m = 1, size(weights)
       squared_weights(m) = ( weights(m) / sum_weights ) ** 2
    end do

    ! Comment (DT): the computation of squared_weights would be tidier if
    ! the input weights were already normalized to sum to unity

    ! useful_signal_A  is an input argument
    ! useful_signal_B  is an input argument

    ! check for missing !
    IF (       .not. missing_real(useful_signal_A) &
         .and. .not. missing_real(useful_signal_B) ) THEN
       useful_signal_AB = useful_signal_A + useful_signal_B
    ELSE
       useful_signal_AB = missing_indicator_real_r8
    END IF

    ! L2B variance computations
    variance_A   = sum_with_weights( variance_meas_A, squared_weights, &
                                     normalize = .false. )
    variance_B   = sum_with_weights( variance_meas_B, squared_weights, &
                                     normalize = .false. )

    ! check for missing !
    IF (       .not. missing_real(useful_signal_A) &
         .and. .not. missing_real(useful_signal_B) ) THEN
       useful_signal_AB = useful_signal_A + useful_signal_B
    ELSE
       useful_signal_AB = missing_indicator_real_r8
    END IF    
    
    
    ! Standard error on the L2B Rayleigh response
    sigma_R   =           (useful_signal_A**2) * variance_B ! Not variance_A
    sigma_R   = sigma_R + (useful_signal_B**2) * variance_A ! Not variance_B
    sigma_R   = sqrt( sigma_R )
    sigma_R   = 2._r8_/(useful_signal_AB**2) * sigma_R

    EQR =       ( dHLOS_dR   * sigma_R   ) ** 2    
    EQR = sqrt( EQR )
    hlos_error = EQR


  end function bin_RayErrQuant_ref
    !  #]
  function ErrorQuantMie_1Bweighted(&
  ! weights, & ! never used
  ! range_bin_index,& ! never used
                                    WorkingData, &
                                    useful_signal_weighted &
                                    ) result(hlos_error)! FAdoxy, m/s
    !  #[

!    real(r8_), dimension(:), intent(in) :: weights ! input ! never used
!    integer,   intent(in) :: range_bin_index ! input ! never used
    TYPE(WorkingDataType),  intent(in)  :: WorkingData ! input
    real(r8_), intent(in) :: useful_signal_weighted ! input

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    ! local variables
    real(r8_) :: K1, K2, K3
    real(r8_) :: frequency_to_wind_factor
    !real(r8_) :: elevation
    real(r8_) :: incidence
    real(r8_) :: Mi, EQMx, fac1, fac2, EQM

    hlos_error = missing_indicator_real_r8

    ! L1B Cal_ADS is identical for all L1B BRCs so just take BRC 1
    K1 = WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K1
    K2 = WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K2
    K3 = WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K3
    !
    ! TODO: replace placeholder with L1B value
    ! GJM 3-10-2007. Changed elevation to incidence
    !elevation = 35._r8_ * pi / 180._r8_
    incidence = 35._r8_ * pi / 180._r8_

    Mi   = useful_signal_weighted

    EQMx = ( Mi + K2 ) ** K3
    EQMx = EQMx / Mi
    frequency_to_wind_factor = &
         WorkingData%L1B_File_Level_Data%frequency_to_wind_factor
    ! GJM 3-10-2007. Changed elevation to incidence
    !fac1 = abs(frequency_to_wind_factor) / sin( elevation )
    fac1 = abs(frequency_to_wind_factor) / sin( incidence )
    fac2 = K1
    EQM  = fac1 * fac2 * EQMx

    hlos_error = EQM

  end function ErrorQuantMie_1Bweighted

    !  #]
  function ErrorQuantMie_core( & 
  ! brc_group_Mie, & ! never used 
  ! weights, & ! never used
                               WorkingData, &
                               L2B_AuxPar, &
                               sin_incidence_angle, &
                               tobs, &
                               accd, &
                               PeakLoc, &
                               PeakHeight_pixel_index, &
                               FWHM_pixel_index, &
                               mie_response_slope_alt_bin &
                             ) result(hlos_error)! FAdoxy, m/s
    !  #[
!    TYPE(brc_group_type),   intent(in)    :: brc_group_Mie ! input
!    real(r8_), dimension(:), intent(in) :: weights ! input ! never used
    TYPE(WorkingDataType),  intent(in)  :: WorkingData ! input
    TYPE(L2B_AuxPar_Type),  intent(in)  :: L2B_AuxPar ! input
    real(r8_), intent(in) :: sin_incidence_angle, &
                             PeakLoc, &
                             PeakHeight_pixel_index, &
                             FWHM_pixel_index, &
                             mie_response_slope_alt_bin ! input
    real(r8_), dimension(1:numUsefulACCDCols), intent(in) :: tobs
    real(r8_), dimension(1:numACCDCols), intent(in) :: accd
    ! TODO: put useful_signal_weighted etc in WorkingDataStructure?

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output
    real(r8_), dimension(1:numACCDCols) :: alpha

    ! local variables
    !real(r8_) :: K1, K2, K3
    real(r8_) :: frequency_to_wind_factor
    real(r8_) :: alpha_term1, f_m, f_p, term_m, term_p, PeakHeight_freq
    real(r8_) :: lid_term, fac1, EQM
    integer :: j

    hlos_error = missing_indicator_real_r8

    !
    frequency_to_wind_factor = &
         WorkingData%L1B_File_Level_Data%frequency_to_wind_factor

    IF (L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag) THEN
      ! LOS wind
      fac1     = abs(frequency_to_wind_factor)      
    ELSE 
      ! HLOS wind
      fac1     = abs(frequency_to_wind_factor) / sin_incidence_angle
    END IF

    PeakHeight_freq = PeakHeight_pixel_index * abs(mie_response_slope_alt_bin)

    ! set up the alpha_j array
    DO j=1+spectrometer_index_offset, &
         numUsefulACCDCols+spectrometer_index_offset
       f_m = REAL(j,r8_)
       f_p = REAL(j+1,r8_)
       term_m=1._r8_+4._r8_*(f_m-PeakLoc)**2/FWHM_pixel_index**2
       term_m=1._r8_/term_m
       term_p=1._r8_+4._r8_*(f_p-PeakLoc)**2/FWHM_pixel_index**2
       term_p=1._r8_/term_p
       alpha(j)=tobs(j-spectrometer_index_offset)*PeakHeight_freq*(term_m - term_p)
    END DO

    ! calculate sums for j=3,18
    alpha_term1=0._r8_
    lid_term = 0._r8_
    DO j=1+spectrometer_index_offset,numUsefulACCDCols+spectrometer_index_offset
       lid_term = lid_term + accd(j) * alpha(j)*alpha(j)
       alpha_term1 = alpha_term1 + alpha(j)*alpha(j)
    END DO
    IF (lid_term.gt.0._r8_) THEN
      lid_term = sqrt( lid_term )

      alpha_term1 = 1._r8_ / alpha_term1

      !print *,"REALACC(6)"
      !print *,'fac1',fac1
      !print *,'alpha_term1',alpha_term1
      !print *,'lid_term',lid_term
      !print *,'mie_response_slope_alt_bin',mie_response_slope_alt_bin
      !print *,'accd',accd
      !print *,'PeakLoc',PeakLoc
      !print *,'FWHM_pixel_index',FWHM_pixel_index
      !print *,"ENDREALACC"

      EQM = fac1 * alpha_term1 * lid_term

      hlos_error = EQM

      ! print *,'debug: Mie_core_hlos_error =', hlos_error
    ELSE
       call logmsg(log_science_warn, &
                   "in ErrorQuantMie_core: lid_term is negative, "//&
                   "returning a missing value for hlos_error")
      ! Initialization of hlos_error to missing_indicator_real_r8 done above
    ENDIF

  end function ErrorQuantMie_core
    !  #]
  function ErrorQuantMie_core2( & 
  ! brc_group_Mie, & ! never used 
  ! weights, & ! never used
                               WorkingData, &
                               L2B_AuxPar, &
                               sin_incidence_angle, &
                               tobs, &
                               accd, &
                               PeakLoc, &
                               PeakHeight_pixel_index, &
                               FWHM_pixel_index, &
                               mie_response_slope_alt_bin &
                             ) result(hlos_error)! FAdoxy, m/s
    !  #[
!    TYPE(brc_group_type),   intent(in)    :: brc_group_Mie ! input
!    real(r8_), dimension(:), intent(in) :: weights ! input ! never used
    TYPE(WorkingDataType),  intent(in)  :: WorkingData ! input
    TYPE(L2B_AuxPar_Type),  intent(in)  :: L2B_AuxPar ! input
    real(r8_), intent(in) :: sin_incidence_angle, &
                             PeakLoc, &
                             PeakHeight_pixel_index, &
                             FWHM_pixel_index, &
                             mie_response_slope_alt_bin ! input
    real(r8_), dimension(1:numUsefulACCDCols), intent(in) :: tobs
    real(r8_), dimension(1:numACCDCols), intent(in) :: accd
    ! TODO: put useful_signal_weighted etc in WorkingDataStructure?

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    ! local variables
    real(r8_) :: frequency_to_wind_factor, r_gain
    real(r8_), dimension(1:numUsefulACCDCols)  :: p_grid
    real(r8_), dimension(1:numACCDCols) :: accd_copy
    real(r8_), dimension(4,1:numUsefulACCDCols)  :: H_matrix
    real(r8_), dimension(1:numUsefulACCDCols,1:numUsefulACCDCols) :: O_matrix_inv, O_matrix
    real(r8_), dimension(4,4)  :: tmp,tmp2,tmp3,sol_matrix
    real(r8_), dimension(4)    :: x
    real(r8_) :: fac1, freq_var, EQM
    integer :: i, j
    logical :: weighted_fit
    
    ! Function to calculate the error covariance matrix of a "weighted"
    ! or "non-weighted" linear least squares fit of an integrated Lorentzian
    ! to the ACCD counts

    hlos_error = missing_indicator_real_r8
 
    !Is the fit a weighted fit using the ACCD error covariance matrix?  
    !i.e. what does the current L2B Mie-core algorithm do?
    weighted_fit=.false. 
   
    !local copy
    accd_copy=accd
    IF (ANY(accd_copy(3:18) .lt. 1.0_r8_)) THEN
      call logmsg(log_science_warn, &
                   "in ErrorQuantMie_core2: Useful ACCD has values <1")

      ! set the <1 values to be 1 to avoid problems for Poisson noise estimate
      WHERE (accd_copy .lt. 1.0_r8_) accd_copy=1.0_r8_
    END IF

    !
    frequency_to_wind_factor = &
        WorkingData%L1B_File_Level_Data%frequency_to_wind_factor

    IF (L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag) THEN
      ! LOS wind
      fac1     = abs(frequency_to_wind_factor)
    ELSE
      ! HLOS wind
      fac1     = abs(frequency_to_wind_factor) / sin_incidence_angle
    END IF

    !print *, 'fac1',fac1
    ! set up the pixel grid array
    DO i=1,numUsefulACCDCols
      p_grid(i)=i+spectrometer_index_offset
    END DO
    
    !set-up state vector x with the Mie core retrieved values
    x(1)=PeakLoc     !pixel position of Lorentzian peak
    x(2)=FWHM_pixel_index  !pixel size of the FWHM
    x(3)=PeakHeight_pixel_index  !ACCD counts of the peak height
    x(4)=0.0_r8_  ! ACCD counts of the offset - perhaps not necessary
    
    
    !calculate the Jacobian matrix H i.e. partial dH(x)/dx
    H_matrix(:,:)=0.0_r8_   !initialise
    DO i=1,numUsefulACCDCols
      !calculate a row of the H_matrix
      H_matrix(:,i)=forward_model_gradient(x,p_grid(i)-0.5_r8_,p_grid(i)+0.5_r8_,tobs(i))    
    END DO
    
    ! Radiometric gain Mie is needed in standard error estimates of ACCD counts
    r_gain=WorkingData%L1B_File_Level_Data%Mie_Radiometric_Gain

    IF (weighted_fit) THEN
      !set-up the inverse covariance matrix of the observation errors (i.e. ACCD counts)
      O_matrix_inv(:,:)=0.0_r8_   !initialise
      DO i=1,numUsefulACCDCols
        DO j=1,numUsefulACCDCols
          IF(i .eq. j) THEN
            !diagonal elements only i.e. assume errors on ACCD counts are independent
            !assuming Poisson noise on the ACCD count, taking account radiometric gain
            ! see ATBD eq. 96
            O_matrix_inv(i,j)=1.0_r8_/(r_gain*accd_copy(i+spectrometer_index_offset))         
          ENDIF
        END DO
      END DO
    ELSE
      !inverse of O matrix is not needed for non-weighted
      !set-up the covariance matrix of the observation errors (i.e. ACCD counts)
      O_matrix(:,:)=0.0_r8_   !initialise
      DO i=1,numUsefulACCDCols
        DO j=1,numUsefulACCDCols
          IF(i .eq. j) THEN
            !diagonal elements only i.e. assume errors on ACCD counts are independent
            !assuming Poisson noise on the ACCD count
            ! see ATBD eq. 96
            O_matrix(i,j)=r_gain*accd_copy(i+spectrometer_index_offset)
          ENDIF
        END DO
      END DO
    ENDIF
      
    IF (weighted_fit) THEN  
      !calculate weighted linear least squares fit solution error covariance matrix (H^TO^-1H)^-1
      ! see ATBD eq 87
      tmp=MATMUL(H_matrix,MATMUL(O_matrix_inv,transpose(H_matrix)))
      !print *, 'matrix to be inverted:'
      !print *, tmp
      sol_matrix = finvert_simple(tmp)
      IF (ANY(sol_matrix .ge. missing_indicator_real_r8*0.99_r8_)) THEN
        !do not trust matrix inversion result
        hlos_error=missing_indicator_real_r8
        call logmsg(log_science_warn, &
                    "in ErrorQuantMie_core2 (1): Matrix inversion failed, "//&
                    "returning a missing value for hlos_error")
      ELSE
        !convert pixel variance to frequency variance delta_f^2=(df/dp)^2 * delta_p^2
        freq_var=sol_matrix(1,1)*(1.0_r8_/mie_response_slope_alt_bin)**2.0_r8_  !Hz^2

        EQM=sqrt(freq_var)*fac1   ! HLOS m/s
        hlos_error = EQM
      ENDIF
    ELSE
      !calculate non-weighted linear least squares fit solution error covariance matrix
      !(HTH)^-1 H^TOH (HTH)^-1, see ATBD eq. 86
      tmp=MATMUL(H_matrix,transpose(H_matrix))
      !print *, 'matrix to be inverted HH^T:'
      !print *, tmp
      tmp2 = finvert_simple(tmp)
      IF (ANY(tmp2 .ge. missing_indicator_real_r8*0.99_r8_)) THEN
          !do not trust matrix inversion result
          hlos_error=missing_indicator_real_r8
          call logmsg(log_science_warn, &
                    "in ErrorQuantMie_core2 (2): Matrix inversion failed, "//&
                    "returning a missing value for hlos_error")
        ELSE
          tmp3=MATMUL(H_matrix,MATMUL(O_matrix,transpose(H_matrix)))
          sol_matrix=MATMUL(tmp2,MATMUL(tmp3,tmp2))
          !convert pixel variance to frequency variance delta_f^2=(df/dp)^2 * delta_p^2
          freq_var=sol_matrix(1,1)*(1.0_r8_/mie_response_slope_alt_bin)**2.0_r8_  !Hz^2

          EQM=sqrt(freq_var)*fac1   ! HLOS m/s
          hlos_error = EQM
        ENDIF
              
    ENDIF
    
  end function ErrorQuantMie_core2
      !  #]
  function forward_model_gradient(  &
                           x,       &
                           lower_f, &
                           upper_f, &
                           tobs     &
                          ) result(FM_val_grad)! FAdoxy, row of d(pixel)/dx
    !  #[
    real(r8_), dimension(4), intent(in) :: x
    real(r8_), intent(in) :: lower_f, upper_f, tobs
    
    real(r8_), dimension(4)  :: FM_val_grad
            
    !This function calculates a row (4 elements) of the gradient of the integrated Lorentzian 
    ! forward model.  This FM is effectively fit by weighted least squares in the Mie Core alg.
    !  H(x)=tobs*integral(Lorentzian + offset)d(pixel)
    
    !gradient of integrated Lorentzian is a Lorentzian!
    !dH/df0, ATBD eq. 91
    FM_val_grad(1)= tobs*(x(3)*x(2)**2.0_r8_*(1.0_r8_/(4.0_r8_*(x(1)-lower_f)**2.0_r8_ + &
                    x(2)**2.0_r8_) - 1.0_r8_/(4.0_r8_*(x(1)-upper_f)**2.0_r8_ + x(2)**2.0_r8_)))

    !dH/fw, ATBD eq. 92
    FM_val_grad(2)=tobs*(-0.5_r8_*x(3)*(atan((2.0_r8_/x(2))*(x(1)-upper_f)) - atan((2.0_r8_/x(2))*(x(1)-lower_f))) + &
                  x(3)*((x(1)-upper_f)/((4.0_r8_/x(2))*(x(1)-upper_f)**2.0_r8_ +x(2)) + &
                  (x(1)-lower_f)/((4.0_r8_/x(2))*(x(1)-lower_f)**2.0_r8_ +x(2))))

    !dH/da, ATBD eq. 93
    FM_val_grad(3)=tobs*(-0.5_r8_*x(2)*(atan((2.0_r8_/x(2))*(x(1)-upper_f)) - atan((2.0_r8_/x(2))*(x(1)-lower_f))))

    !dH/db, ATBD eq. 94
    FM_val_grad(4)=tobs*(upper_f-lower_f)
    
    
  end function forward_model_gradient                 
    !  #]
  function bin_MieErrQuant(&
  ! weights, & ! never used
  ! range_bin_index,& ! never used
                           WorkingData, &
                           L2B_AuxPar, &
                           sin_incidence_angle, &
                           tobs, &
                           accd, &
                           PeakLoc, &
                           PeakHeight, &
                           FWHM, &
                           mie_response_slope_alt_bin, &
                           useful_signal_weighted &
                          ) result(hlos_error)! FAdoxy, m/s
    !  #[
!    real(r8_), dimension(:), intent(in) :: weights ! input ! never used
!    integer, intent(in) :: range_bin_index ! input ! never used
    TYPE(WorkingDataType),  intent(in)  :: WorkingData ! input
    TYPE(L2B_AuxPar_Type),  intent(in)  :: L2B_AuxPar ! input
    real(r8_), intent(in) :: sin_incidence_angle, &
                             PeakLoc, &
                             PeakHeight, &
                             FWHM, &
                             mie_response_slope_alt_bin, &
                             useful_signal_weighted ! input
    real(r8_), dimension(1:numUsefulACCDCols), intent(in) :: tobs
    real(r8_), dimension(1:numACCDCols), intent(in) :: accd

!    integer(IntAuc), intent(in) :: ErrorQuantMethod_Mie ! input
!
!   TODO: REMOVE the following temporary hard-wired method selection
!see:
!L2BP_Settings%L2B_AuxPar%Data%WVM_Params%Error_Quantifier_Params%ErrorQuantMethod_Mie

    integer(IntAuc), parameter :: ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_core_sens2
    !integer, parameter :: ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_core_sens

    ! remark: intent statements are not allowed for function results
    real(r8_) :: hlos_error ! output

    hlos_error = missing_indicator_real_r8

    select case (ErrorQuantMethod_Mie)
    case(ErrorQuantMethod_Mie_1Bweighted)
       hlos_error = ErrorQuantMie_1Bweighted(&
       ! weights, & ! never used
       ! range_bin_index, & ! never used
                                        WorkingData, &
                                        useful_signal_weighted)
    case(ErrorQuantMethod_Mie_core_sens)
       hlos_error = ErrorQuantMie_core( &
       ! brc_group_Mie, & ! never used
       ! weights, & ! never used
                                        WorkingData, &
                                        L2B_AuxPar, &
                                        sin_incidence_angle, &
                                        tobs, &
                                        accd, &
                                        PeakLoc, &
                                        PeakHeight, &
                                        FWHM, &
                                        mie_response_slope_alt_bin)
    case(ErrorQuantMethod_Mie_core_sens2)
       hlos_error = ErrorQuantMie_core2( &
       ! brc_group_Mie, & ! never used
       ! weights, & ! never used
                                        WorkingData, &
                                        L2B_AuxPar, &
                                        sin_incidence_angle, &
                                        tobs, &
                                        accd, &
                                        PeakLoc, &
                                        PeakHeight, &
                                        FWHM, &
                                        mie_response_slope_alt_bin)                                        
    case default
       ! Method not know, should have been intercepted when
       ! parsing processing options
       ! return missing_indicator_real as set above
    end select

  end function bin_MieErrQuant
    !  #]
  subroutine get_index_start_stop(weights, meas_index_start, meas_index_stop)
    !  #[ get first/last index in weights array that have non-zero weight
    real(r8_), dimension(:) :: weights ! input
    integer, intent(out) :: meas_index_start, meas_index_stop ! output

    ! local variables
    integer :: i !, nr_elements

    meas_index_start = missing_indicator_integer
    meas_index_stop  = missing_indicator_integer

    do i = size(weights), 1, -1
       if ( .not.missing_real(weights(i)) ) then
          if ( weights(i) .gt. 0._r8_ ) then
             meas_index_start = i
          end if
       end if
    end do

    do i = 1, size(weights)
       if ( .not.missing_real(weights(i)) ) then
          if ( weights(i) .gt. 0._r8_ ) then
             meas_index_stop  = i
          end if
       end if
    end do

  end subroutine get_index_start_stop
    !  #]
  !------------------------------------------
  ! local subroutines, private to this module
  !---------------------------------------------
  function sum_with_weights(values,weights,normalize) result(weighted_sum)
    !  #[
    real(r8_), dimension(:) :: values  ! input
    real(r8_), dimension(:) :: weights ! input
    logical,   optional, intent(in)    :: normalize
    real(r8_) :: weighted_sum

    ! local variables
    integer   :: i, nr_elements
    real(r8_) :: sum_of_values
    real(r8_) :: sum_of_weights

    sum_of_values  = 0._r8_
    sum_of_weights = 0._r8_
    nr_elements = size(values)

    ! report missing if we encounter a serious problem,
    ! like input arrays of different size ...
    IF (nr_elements .ne. size(weights)) THEN
       call logmsg(log_error,"programming problem in sum_with_weights(): "//&
            "array sizes differ! This is a programming problem !" )
       weighted_sum = missing_indicator_real_r8
       return
    END IF

    DO i=1,nr_elements
       ! report missing if we encounter a serious problem,
       ! like negative weights
       IF (weights(i) .lt. 0.0_r8_) THEN
          call logmsg(log_error,"programming problem in sum_with_weights():"//&
               "negative weight found!")
          weighted_sum = missing_indicator_real_r8
          return
       END IF

       IF (.not. missing_real(values(i))) THEN
          sum_of_values  = sum_of_values + values(i)*weights(i)
          sum_of_weights = sum_of_weights + weights(i)
       END IF
    END DO

    IF ( (nr_elements .gt. 0) .and. (sum_of_weights .le. 0._r8_)) THEN
       ! this happens if all values are missing
       weighted_sum = missing_indicator_real_r8
       return ! no normalisation neeeded in this case!
    ELSE
       ! Return sum_of_values when normalization is not required
       weighted_sum = sum_of_values
    END IF

    ! Check to see whether normalization is required
    IF (present(normalize)) THEN
       IF ( normalize ) THEN
          ! if no data is selected for averaging, return the missing indicator
          IF (sum_of_weights .le. 0._r8_) THEN
             weighted_sum = missing_indicator_real_r8
             return
          END IF
          weighted_sum = sum_of_values/sum_of_weights
       END IF
    END IF

  end function sum_with_weights
    !  #]
  function sum_with_weights_int(values,weights,normalize) result(weighted_sum)
    !  #[

    integer,   dimension(:) :: values  ! input
    real(r8_), dimension(:) :: weights ! input
    logical,   optional, intent(in)    :: normalize
    integer :: weighted_sum ! result

    ! local variables
    ! integer :: i ! not used anymore
    integer   :: nr_elements
    real(r8_) :: weighted_sum_real

    ! use automatic allocation for this array
    real(r8_), dimension(1:size(values)) :: values_real

    nr_elements = size(values)

    ! report missing if we encounter a serious problem,
    ! like input arrays of different size ...
    IF (nr_elements .ne. size(weights)) THEN
       call logmsg(log_error,"programming problem in sum_with_weights_int():"//&
            "array sizes differ!")
       weighted_sum = missing_indicator_integer
       return
    END IF

    ! Copy real values from integer ones
    !DO i=1,nr_elements
       !if (missing_int(values(i))) then
       !   values_real(i) = missing_indicator_real_r8
       !else
       !   values_real(i)=real(values(i),r8_)
       !end if
       ! please use the generic routine from the numerics module for this type of thing
       !values_real(i) = int_to_real8(values(i))
    !END DO

    values_real = intarr_to_real8arr(values)

    ! Real-valued weighted_sum
    weighted_sum_real = sum_with_weights(values_real,weights,normalize)

    ! Integer part
    weighted_sum = floor( weighted_sum_real )

  end function sum_with_weights_int
    !  #]
  function sum_with_weights_accd(values,weights,offset,normalize) &
       result(weighted_sum)
    !  #[
    type(Mie_spectrometer_count_type), dimension(:) :: values  ! input
    real(r8_), dimension(:) :: weights                         ! input
    real(r8_), optional, intent(in)    :: offset               ! input
    logical,   optional, intent(in)    :: normalize            ! input
    real(FAdoxy), dimension(1:numACCDCols) :: weighted_sum     ! output

    ! local variables
    integer :: i, nr_elements
    integer :: spectrometer_index
    real(FAdoxy) :: weighted_sum_real

    ! use automatic allocation for this array
    real(FAdoxy), dimension(1:size(values)) :: values_real

    ! Initialize
    DO i=1,size(weighted_sum)
       weighted_sum(i) = missing_indicator_integer
    END DO

    nr_elements = size(values)

    ! report missing if we encounter a serious problem,
    ! like input arrays of different size ...
    IF (nr_elements .ne. size(weights)) THEN
       call logmsg(log_error,&
            "programming problem in sum_with_weights_accd():"//&
            "array sizes differ!")
       return
    END IF

    DO spectrometer_index = spectrometer_index_offset + 1, size(weighted_sum)

       ! Copy one spectrometer line
       DO i=1,nr_elements
          values_real(i)=Real(values(i)%spectrometer_count(spectrometer_index))
          if (present(offset)) values_real(i)=values_real(i)-offset
       END DO

       ! Real-valued weighted_sum
       weighted_sum_real = sum_with_weights(values_real,weights,normalize)

       ! Real part
       weighted_sum(spectrometer_index) = weighted_sum_real

    END DO ! spectrometer_index

    ! TODO: Check with L1B/L2B teams for suitable filling of columns 1 and 2
    DO spectrometer_index = 1, spectrometer_index_offset
       weighted_sum(spectrometer_index) = weighted_sum( numACCDcols + 1 - spectrometer_index )
    END DO ! spectrometer_index

  end function sum_with_weights_accd
    !  #]
  subroutine spectral_nonlinear_correction(correction_data, raw_response,&
                                           corrected_response, error_flag)
    !  #[
    type(profile_type), intent(inout) :: correction_data     ! input/output
    real(r8_),          intent(in)    :: raw_response        ! input
    real(r8_),          intent(out)   :: corrected_response  ! result
    integer,            intent(out)   :: error_flag          ! output

    ! local variables
    real(r8_)          :: response_correction

    error_flag = no_error

    response_correction = interpolate(correction_data,raw_response)

    if (missing_real(response_correction)) then
       call logmsg(log_science_warn, &
                   "in spectral_nonlinear_correction: response correction "//&
                   "returned a missing value ")
       corrected_response = missing_indicator_FAdoxy
       return
    end if

    corrected_response = raw_response - response_correction 

    if (scientific_debug) then
      print *, 'raw_response', raw_response
      print *, 'response_correction',response_correction
      print *, 'corrected_response',corrected_response 
    end if

  end subroutine spectral_nonlinear_correction
    !  #]
  subroutine convert_arr_to_str(realarr, text_out, error_flag)
    !  #[
    real(r8_), dimension(:), intent(in)  :: realarr
    integer,                 intent(out) :: error_flag
    character(len=1), dimension(:), pointer :: text_out

    ! local variables
    character(len=maxlen_FAdoxy_full) :: value_str
    integer :: i, arr_size
    character(len=size(text_out)) :: text

    error_flag = no_error
    arr_size = size(realarr)
    text(:) = ' '

    do i=1,arr_size
       call SetFAdoFull_or_Missing(realarr(i),value_str,error_flag)
       if (error_flag .ne. no_error) return
       text = trim(text)//' '//trim(adjustl(value_str))
    end do

    text_out = string2chararray(text)
    
  end subroutine convert_arr_to_str
    !  #]
  !---------------------------------------------
  ! public subroutines
  !---------------------------------------------

! to add (as discussed with Ad, 23-11-2005, 
!         see also the email conversation on this date on this subject):
! determine lat/lon/alt of DEM intersection for observations by:
! ==> recording an altitude profile by recording the values given
!     in the L1B file for the DEM for each measurement
! ==> report the highest value for the DEM intersection for the selection
!     of measurements used to construct the current observation.
! ==> this way we will be on the safe side since this will probably 
!     mainly be used to flag data that probably is in the boundary layer
! ==> at a later time effort can be put in to refine this further

  subroutine Process_Rayleigh_Observations( &
       WorkingData, L2B_AuxPar, RBC,rayl_group_nr,error_flag)
    !  #[

    ! process the constructed accumulations of Rayleigh data:
    ! determine the weighted values from the L1B Measurements
    ! and determine a hlos result for it.

    TYPE(WorkingDataType),  intent(inout) :: WorkingData ! input
    TYPE(L2B_AuxPar_Type),  intent(in)    :: L2B_AuxPar  ! input
    TYPE(RBC_DataType),     intent(in)    :: RBC         ! input
    integer,                intent(in)    :: rayl_group_nr ! temporary input
    integer,                intent(out)   :: error_flag  ! output

    ! local variables
    integer :: m, r, N_Meas_in_Group, AllocStatus, m_in_group

    TYPE(WD_RayleighWindResultType), pointer :: WD_RayleighWindResult

    real(r8_), dimension(:), allocatable :: meas_index_data
!    real(r8_), dimension(:), allocatable :: alt_data_upper
!    real(r8_), dimension(:), allocatable :: alt_data_lower
    real(r8_), dimension(:), allocatable :: temperature_data_rayleigh
    real(r8_), dimension(:), allocatable :: pressure_data_rayleigh
    real(r8_), dimension(:), allocatable :: useful_sig_data_Ray_RefPulseA
    real(r8_), dimension(:), allocatable :: useful_sig_data_Ray_RefPulseB
    real(r8_), dimension(:), allocatable :: useful_signal_data_rayleigh_A
    real(r8_), dimension(:), allocatable :: useful_signal_data_rayleigh_B
    real(r8_), dimension(:), allocatable :: rho_meas
    real(r8_), dimension(:), allocatable :: spacecraft_los_velocity_meas
    real(r8_), dimension(:), allocatable :: weights

    ! Variables for centre-of-gravity calculations
    real(r8_) :: meas_index_cog_real
    integer   :: meas_index_cog_int_in_group

    ! Rayleigh processing local variables
    real(r8_) :: useful_sig_weighted_RefPulseA, useful_sig_weighted_RefPulseB 
    real(r8_) :: useful_signal_weighted_A, useful_signal_weighted_B 
    real(r8_) :: rho_weighted, RRmes_weighted
    real(r8_) :: RR_RefPulse_weighted

    real(r8_) :: iliad_los_velocity

    ! needed for ground correction on the Rayleigh ground echo
    character(len=maxlen_FAdoxy_full) :: min_value_str
    character(len=maxlen_FAdoxy_full) :: max_value_str
    character(len=maxlen_FAdoxy_full) :: value_str
    character(len=maxlen_FAdoxy_full) :: p_ref_str
    character(len=maxlen_FAdoxy_full) :: T_ref_str
    character(len=maxlen_FAdoxy_full) :: rho_weighted_str
    character(len=35)                 :: rangebin_str
    character(len=35)                 :: id_str
    character(len=35)                 :: useful_signal_weighted_A_str
    character(len=35)                 :: useful_signal_weighted_B_str
    character(len=35)                 :: RRmes_weighted_str

    character(len=1), dimension(:), pointer :: useful_signal_data_rayl_A_str
    character(len=1), dimension(:), pointer :: useful_signal_data_rayl_B_str
    character(len=1), dimension(:), pointer :: weights_str
    integer :: needed_str_len

    real(r8_) :: ground_corr_velocity

    !  Local variables
    real(r8_) :: incidence_angle_rad
    real(r8_) :: sin_incidence_angle
    real(r8_) :: spacecraft_los_velocity
    real(r8_) :: internal_reference_los_velocity
    real(r8_) :: corrected_los_velocity
    real(r8_) :: freq_to_wind_fac
    real(r8_) :: Rayleigh_Slope_OffNadir
    real(r8_) :: Zero_Reference_Range_OffNadir
    real(r8_) :: RDB_corr_velocity
    logical   :: Ray_RDB_corr

    ! variables needed to use the Rayleigh-Brillouin processing
    real(r8_) :: Pmod,Tmod,RRmes,rho
    real(r8_) :: corr0,corr0dR,corr0dR_RefPulse,corr0dT,corr0dP,corr0drho
    real(r8_) :: corr0_RefPulse

    ! Variables needed for Geoloc(ation)
    integer :: meas_index_start, meas_index_stop

    ! Variables needed for PCD
    real(r8_) :: hlos_error, hlos_error_meas, hlos_error_ref

    ! Variables needed for PCD and Rayleigh_MDS
    real(r8_) :: dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho, dHLOS_dR_RefPulse


    ! a number of limits, to check the validity of the
    ! results of the Rayl_Brill_Proc_Single routine, this is needed now
    ! that we have seen that it can return with NaN values if the 
    ! RBC input file contains rubbish

    ! local variables to be filled from AUX_PAR file
    real(r8_)  :: corr0_min
    real(r8_)  :: corr0_max
    real(r8_)  :: corr0_RefPulse_min
    real(r8_)  :: corr0_RefPulse_max
    real(r8_)  :: corr0dR_min
    real(r8_)  :: corr0dR_max
    real(r8_)  :: corr0dT_min
    real(r8_)  :: corr0dT_max
    real(r8_)  :: corr0dP_min
    real(r8_)  :: corr0dP_max
    real(r8_)  :: corr0drho_min
    real(r8_)  :: corr0drho_max
    logical    :: do_Mie_corr

    ! init
    error_flag = no_error
    m_in_group = -1
    
    N_Meas_in_Group = &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas - &
         WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas + 1

    allocate(meas_index_data(1:N_Meas_in_Group),&
!             alt_data_upper(1:N_meas_in_Group),&
!             alt_data_lower(1:N_meas_in_Group),&
             temperature_data_rayleigh(1:N_meas_in_Group),&
             pressure_data_rayleigh(1:N_meas_in_Group),&
             useful_sig_data_Ray_RefPulseA(1:N_meas_in_Group),&
             useful_sig_data_Ray_RefPulseB(1:N_meas_in_Group),&
             useful_signal_data_rayleigh_A(1:N_meas_in_Group),&
             useful_signal_data_rayleigh_B(1:N_meas_in_Group),&
             rho_meas(1:N_meas_in_Group),&
             spacecraft_los_velocity_meas(1:N_meas_in_Group),&
             weights(1:N_meas_in_Group),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,'Allocation problem in '//&
            'Process_Rayleigh_Observations')
       error_flag = error_allocate
       return
    END IF

    ! Apply the AUX_PAR_2B values for a selection of RBC thresholds

    do_Mie_corr = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%Do_Mie_Decontamination

    ! this is the LOS wind, which should always be
    ! between -150 and +150 m/s
    corr0_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_min
    corr0_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_max
    corr0_RefPulse_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_min
    corr0_RefPulse_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_max

    ! typical values are -280 +/-20
    corr0dR_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_min
    corr0dR_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_max

    ! typical values are -5.e-3 +/-1.e-3 but also positive
    ! values upto 0.15 occur
    corr0dT_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_min
    corr0dT_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_max

    ! typical values are -3.5e-3 upto 0
    ! but a value of 0 seems also to occur
    corr0dP_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_min
    corr0dP_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_max

    ! typical values are 0.02 upto 0.2
    ! but also values around -6.5 and 5 seems to occur sometimes
    corr0drho_min = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_min
    corr0drho_max = L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_max

    ! Decide if Ray RDB correction is done
    Ray_RDB_corr=L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Rayleigh_RDB_corr

    rangegateloop: DO r=1, N_range_gates
       meas_loop2: DO m=1, N_Meas_in_Group
          !  #[ copy some data to arrays
          m_in_group = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                                   first_meas + m - 1

          ! copy the meas index to a real, to enable using it
          ! in sum_with_weights()
          meas_index_data(m) = Real( m, r8_ ) 
! NOT USED
!          alt_data_upper(m) = WorkingData%Meas_Level_Data(m_in_group)%&
!               RayleighMeas%RangeGate(r)%alt_top_from_geoid
! NOT USED
!          alt_data_lower(m) = WorkingData%Meas_Level_Data(m_in_group)%&
!               RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
          
          !TODO: should we check for missing with this item?
          spacecraft_los_velocity_meas(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%AOCS_LOS_Velocity
          
          !! Reference Pulse processing, rangegate-weight-independent
          !! Note: useful_sig_data_Ray_RefPulse[A/B] are independent 
          !! of range-bin so the same L1B->working transfer is being 
          !! repeated for each r in 
          !! rangegateloop, but the weighting is different for each r!
          !! TODO: should we check for missing with this item?
          useful_sig_data_Ray_RefPulseA(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%RayleighMeas%&
               ref_pulses_A_spectr_count
          !!TODO: should we check for missing with this item?
          useful_sig_data_Ray_RefPulseB(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%RayleighMeas%&
               ref_pulses_B_spectr_count
          
          ! Rayleigh UsefulSignal processing, rangegate-weight-independent
          useful_signal_data_rayleigh_A(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%&
               RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A
          useful_signal_data_rayleigh_B(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%&
               RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B
          
          ! note that we CANNOT simple use the L1B value reported 
          ! for rangebin r here, since that one is derived from the 
          ! Mie rangebin r and will probably be at a different altitude 
          ! then the Rayleigh range bin r for which processing we need 
          ! this number!
          ! Therefore use the workingdata element, which takes care of this
          ! rangebin shift, and if needed averages multiple Mie rangebins to
          ! form a value for one Rayleigh rangebin as well.
          rho_meas(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%&
               RayleighMeas%RangeGate(r)%selected_scattering_ratio
          
          ! temporary workaround for faulty values in the 108 BRC L1B file:
          ! This has already been added to the screening subroutine
          ! [JK 6-Apr-2017: not sure about this]]
! TODO: remove these next 4 lines !
          if (rho_meas(m) .lt.   1.0_r8_) &
               rho_meas(m) = missing_indicator_real_r8
          if (rho_meas(m) .gt. 100.0_r8_) &
               rho_meas(m) = missing_indicator_real_r8
          
          ! get the temperature & pressure data for the appropriate
          ! altitude for each range bin, and copy it to a simple array
          
          ! recall that in Copy_AMD_to_WorkingData() in
          ! auxiliary.F90 these elements are already interpolated 
          ! on measurement level using the interpolate() function from 
          ! Interp1.F90
          
          ! DT, 20091117:
          ! Currently, range gate T and p are from the mid-point altitude
          ! whereas alt_cog_from_wgs84 and alt_cog_from_geoid
          ! allow for unequal weights for upper and lower altitudes of 
          ! the range bin.
          
          ! TODO: check how this interpolation is done (does it take
          ! proper vcog altitude into account or not?)
          ! JK, 02-Feb-2012
          m_in_group = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                                   first_meas + m - 1
          
          temperature_data_rayleigh(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%&
               RayleighMeas%RangeGate(r)%T
          pressure_data_rayleigh(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%&
               RayleighMeas%RangeGate(r)%p
          !  #]
       END DO meas_loop2
       
       ! construct the centre-of-gravity values from the measurements
       ! for each windresult at rangebin level
       WD_RayleighWindResult => &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                        first_wind_result

       wind_result_loop: DO while (associated(WD_RayleighWindResult))

          ! only proces windresult for this rangebin nr (to keep the
          ! rangegateloop in place)
          if (WD_RayleighWindResult%which_range_bin .ne. r) &
               goto 111 ! end_of_wind_result_loop

          write(id_str,*,err=998) WD_RayleighWindResult%wind_result_id
          write(rangebin_str,*,err=999) r
          call logmsg(log_info,"processing Rayleigh wind result id nr. "//&
               trim(adjustl(id_str))//" for bin "//&
               trim(adjustl(rangebin_str)))

          ! compose the weights array for this accumulation
          meas_loop1: DO m=1,N_Meas_in_Group
             m_in_group = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                                   first_meas + m - 1
             IF (WorkingData%Meas_Level_Data(m_in_group)%RayleighMeas%&
                     RangeGate(r)%which_L2B_wind_result_id .eq. &
                     WD_RayleighWindResult%wind_result_id) THEN
                weights(m) = WorkingData%Meas_Level_Data(m_in_group)%&
                                    RayleighMeas%RangeGate(r)%weight/1000._r8_
             ELSE
                weights(m) = 0._r8_
             END IF
          END DO meas_loop1
          !
          ! In the old convention, the sum of the real-valued weights would be 
          ! unity and the sum of the integer-valued weights would be 1000.
          ! In the new convention, the max of the real-valued weights should be 
          ! unity and the max of the integer-valued weights sould be 1000.
          ! Care must be taken when using weights in weighted sums, in
          ! particular whether the Normalize argument should be true or false.

          ! Determine the L1B measurement indices for the start and
          ! stop geolocations for the current observation type, both
          ! indices as integers
          call get_index_start_stop(weights, meas_index_start, meas_index_stop)

          if ( missing_int(meas_index_start) .or. &
               missing_int(meas_index_stop) ) then
             call logmsg(log_error,'ERROR in Process_Rayleigh_Observations: '//&
                  "meas_index_start or meas_index_stop or both are missing. "//&
                  "This should never happen!")
             error_flag = error_programming
             return
          end if

          ! Take lat and lon from L1B measurement index meas_index_start
          if (.not.missing_int(meas_index_start)) then
             !  #[
             m_in_group = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                                   first_meas + meas_index_start - 1

             ! NOTE: m_in_group may be different from 
             ! WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_meas
             ! in case the first meas. is not selected for this obs. !
             WD_RayleighWindResult%lat_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                  RayleighMeas%RangeGate(r)%lat
             WD_RayleighWindResult%lon_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                  RayleighMeas%RangeGate(r)%lon
             WD_RayleighWindResult%datetime_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                  meas_centroid_datetime
             !  #]
          end if

          ! Take lat and lon from L1B measurement index meas_index_stop
          if (.not.missing_int(meas_index_stop )) then
             !  #[
             m_in_group = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                                   first_meas + meas_index_stop - 1
             ! NOTE: m_in_group may be different from 
             ! WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_meas
             ! in case the last meas. is not selected for this obs. !
             WD_RayleighWindResult%lat_stop  = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                            RayleighMeas%RangeGate(r)%lat
             WD_RayleighWindResult%lon_stop  = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                            RayleighMeas%RangeGate(r)%lon
             WD_RayleighWindResult%datetime_stop = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                  meas_centroid_datetime
             !  #]
          end if

          if (.not. (missing_int(meas_index_stop) .or. &
                     missing_int(meas_index_start)     ) ) then
             ! calculate the integration length in [km] from the start/stop
             ! lat,lon values determined above 
             ! For a correct result one measurement length must
             ! be added to the start/stop calculation performed
             ! by the get_distance_grcircle function
             WD_RayleighWindResult%Integration_Length = &
                  get_distance_grcircle(WD_RayleighWindResult%lat_start,&
                                        WD_RayleighWindResult%lon_start,&
                                        WD_RayleighWindResult%lat_stop, &
                                        WD_RayleighWindResult%lon_stop) + &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              copied_BRC_level_data%Measurement_Length
          end if

          ! Determine the L1B measurement index for the centre-of-gravity
          ! First as a real number, then as an integer
          meas_index_cog_real = sum_with_weights(meas_index_data,weights,&
                                                 normalize=.true.)

          ! Determine meas_index_cog_int and copy over meas.level data
          ! for lat,lon,datetime,vcog.
          ! In addition calculate and fill ZWC/ground correction at COG
          meas_index_cog_int_in_group = -1
          if(.not.missing_real(meas_index_cog_real))then
             !  #[
             meas_index_cog_int_in_group = &
                  WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                  first_meas + nint(meas_index_cog_real) - 1

             WD_RayleighWindResult%meas_index_cog_int_in_group = &
                  meas_index_cog_int_in_group

             ! sanity check
             if (meas_index_cog_int_in_group .gt. &
                  WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                  last_meas) then
                call logmsg(log_error,&
                     "ERROR in Process_Rayleigh_Observations: "//&
                     "meas_index_cog_int_in_group > nmeas!!!!")
                error_flag = error_programming
                return
             end if

             ! For now, use the COG ZWC results
             ! Alternatively we could use an average over the current
             ! selection of measurements
             WD_RayleighWindResult%lat_of_DEM_intersection = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_Level_Data%lat_of_DEM_intersection
             
             WD_RayleighWindResult%lon_of_DEM_intersection = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_Level_Data%lon_of_DEM_intersection
             
             WD_RayleighWindResult%alt_of_DEM_intersect_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_Level_Data%alt_of_DEM_intersect_from_geoid
             
             WD_RayleighWindResult%Geoid_Separation = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_Level_Data%Geoid_Separation
             
             ! Take from L1B measurement index meas_index_cog_int_in_group
             WD_RayleighWindResult%lat_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%lat
             WD_RayleighWindResult%lon_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%lon
             WD_RayleighWindResult%datetime_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  meas_centroid_datetime

             WD_RayleighWindResult%alt_bottom_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
             WD_RayleighWindResult%alt_top_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%alt_top_from_geoid
             WD_RayleighWindResult%alt_vcog_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%alt_vcog_from_geoid

             WD_RayleighWindResult%satrange_bottom = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%SatRange_bottom
             WD_RayleighWindResult%satrange_top    = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%SatRange_top
             WD_RayleighWindResult%satrange_vcog   = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  RayleighMeas%RangeGate(r)%satrange_vcog

             ! Ground correction handling:
             ! NOTE: this ZWC velocity depends on the choosen cog index
             ! and thus may differ for each rangebin since accumulations
             ! may differ for each rangebin even for the same group/class
             call calc_rayl_ground_corr_velocity(&
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group),&
                  L2B_AuxPar%Data%WVM_Params%ZWC_Params, &
                  ground_corr_velocity, error_flag)
             if (error_flag .ne. no_error) return
             WD_RayleighWindResult%ground_corr_velocity = ground_corr_velocity
             !  #]
          end if ! missing_real(meas_index_cog_real)

          ! Rayleigh processing

          ! Note: the Mie channel has this test for non-missing weights.
          ! but for the Rayleigh channel RR_RefPulse_weighted and RRmes_weighted
          ! will automatically become missing in case all weights are
          ! missing, so this check is not needed here.

          !do_RayleighWind_processing = .not.missing_real(meas_index_cog_real)
          !if (do_RayleighWind_processing) then

          ! average the NWP data, using the proper weights
          WD_RayleighWindResult%T_ref = &
               sum_with_weights(temperature_data_rayleigh,weights,&
                                normalize=.true.)
          WD_RayleighWindResult%p_ref = &
               sum_with_weights(pressure_data_rayleigh,weights,&
                                normalize=.true.)

          !! Reference Pulse processing, rangegate-weight-dependent
          !! For Rayleigh channels A & B separately,
          !! accumulate the Reference Pulse signals, using the proper weights
          useful_sig_weighted_RefPulseA = &
            sum_with_weights(useful_sig_data_Ray_RefPulseA,weights,&
                             normalize=.true.)
          useful_sig_weighted_RefPulseB = &
            sum_with_weights(useful_sig_data_Ray_RefPulseB,weights,&
                             normalize=.true.)
          !
          ! calculated the RR_RefPulse_weighted value.
          ! this is the input for the RayleighBrillouin algorithm using Fint_R
          RR_RefPulse_weighted = missing_indicator_real_r8
          IF (       .not. missing_real(useful_sig_weighted_RefPulseA) &
               .and. .not. missing_real(useful_sig_weighted_RefPulseB) ) THEN
             !! TODO remark: due to offset subtraction negative A/B signals 
             !! may occur now and then. Should we just process these? or 
             !! check for this (in screening)
             !! and set RR_RefPulse_weighted to missing if this happens?
             IF ( abs(useful_sig_weighted_RefPulseA + &
                      useful_sig_weighted_RefPulseB     )  .gt. 0._r8_) THEN
                RR_RefPulse_weighted = &
                     ( useful_sig_weighted_RefPulseA - &
                       useful_sig_weighted_RefPulseB   ) / &
                     ( useful_sig_weighted_RefPulseA + &
                       useful_sig_weighted_RefPulseB   )
             END IF
          END IF

          if (missing_real(useful_sig_weighted_RefPulseA) ) &
               call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,1)
          if (missing_real(useful_sig_weighted_RefPulseB) ) &
               call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,2)

          ! DT 20091201: see below for check on whether 
          !              RR_RefPulse_weighted is missing

          !! Rayleigh UsefulSignal processing, rangegate-weight-dependent
          ! For Rayleigh channels A & B separately,
          ! accumulate the useful signals, using the proper weights
          useful_signal_weighted_A = &
               sum_with_weights(useful_signal_data_rayleigh_A,weights,&
                                normalize=.true.)

          IF (scientific_debug) THEN
            print *, 'useful_signal_data_rayleigh_A',useful_signal_data_rayleigh_A(:)
            print *, 'useful_signal_weighted_A',useful_signal_weighted_A
          END IF
          useful_signal_weighted_B = &
               sum_with_weights(useful_signal_data_rayleigh_B,weights,&
                                normalize=.true.)
          IF (scientific_debug) THEN
            print *, 'useful_signal_data_rayleigh_B',useful_signal_data_rayleigh_B(:)
            print *, 'useful_signal_weighted_B',useful_signal_weighted_B
          END IF
           
          ! calculate scattering ratio
          rho_weighted = sum_with_weights(rho_meas,weights,normalize=.true.)  
          WD_RayleighWindResult%rho = rho_weighted
          
          ! calculated the RRmes value.
          ! this is the input for the RayleighBrillouin algorithm 
          RRmes_weighted = missing_indicator_real_r8
          IF (       .not. missing_real(useful_signal_weighted_A) &
               .and. .not. missing_real(useful_signal_weighted_B) ) THEN
             ! TODO remark: due to offset subtraction negative A/B signals
             ! may occur now and then. Should we just process these? or 
             ! check for this (in screening)
             ! and set RRmes_weighted to missing if this happens?
             IF ( abs(useful_signal_weighted_A + useful_signal_weighted_B) &
                  .gt. 0._r8_) THEN
                RRmes_weighted = &
                     (useful_signal_weighted_A-useful_signal_weighted_B) / &
                     (useful_signal_weighted_A+useful_signal_weighted_B)
             END IF
          END IF

          if (missing_real(useful_signal_weighted_A) ) &
               call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,3)
          if (missing_real(useful_signal_weighted_B) ) &
               call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,4)

          IF (missing_real(RRmes_weighted)) THEN
             ! we had no Rayleigh signal in one or both channels
             ! so nothing to do, except logging it
             ! this is a valid condition and can occur below clouds
             call logmsg(log_science_warn, "no Rayleigh signal available")

             ! flag this condition
             call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,6)
          ELSEIF (missing_real(RR_RefPulse_weighted)) THEN
             ! we had no Rayleigh signal in one or both channels
             ! so nothing to do, except logging it
             ! this is a valid condition and can occur below clouds
             call logmsg(log_science_warn, &
                         "no Rayleigh reference pulse signal available")

             ! flag this condition
             call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,7)
          ELSE
             ! Test for values beyond expected range for Aeolus instrument
             IF ( (RRmes_weighted .ge. RRmes_threshold_min) .AND. &
                  (RRmes_weighted .le. RRmes_threshold_max) ) THEN
                !  #[ do the Rayleigh processing

                ! Rayleigh-Brillouin processing
                ! check all needed inputs for missing, to make sure the 
                ! Rayl_Brill_Proc_Single routine is not called with invalid data
                ! since no missing checks are implemented inside
                IF (       .not. missing_real(WD_RayleighWindResult%p_ref) &
                     .and. .not. missing_real(WD_RayleighWindResult%T_ref) &
                     .and. .not. missing_real(rho_weighted)           ) THEN
                   !  #[ do the actual Rayleigh processing

                   ! Setup for Iliad correction scheme
                   Pmod  = WD_RayleighWindResult%p_ref/100._r8_ ! Pa to hPa
                   Tmod  = WD_RayleighWindResult%T_ref
                   rho   = rho_weighted
                   RRmes = RRmes_weighted !determined from L1B Useful_Signal

                   ! debug prints
                   IF (scientific_debug) THEN
                     !print *,"REALACC(6)"
                     print *,"Rayl_Brill_Proc_Single: inputs"
                     print *,"Pmod = ",Pmod
                     print *,"Tmod = ",Tmod
                     print *,"RRmes = ",RRmes
                     print *,"rho = ",rho
                     print *,"RR_RefPulse_weighted = ",RR_RefPulse_weighted
                     !print *,"ENDREALACC"
                   END IF

                   ! The Rayleigh processing should use the L1B provided 
                   ! laser wavelength; N.B. factor has units [m]
                   freq_to_wind_fac = WorkingData%L1B_File_Level_Data%Frequency_to_Wind_Factor
                   
                   call Rayl_Brill_Proc_Single(&
                            RBC, &                        ! input/output
                            RR_RefPulse_weighted, &       ! input
                            Pmod,Tmod,RRmes,rho, freq_to_wind_fac, do_Mie_corr, &! inputs
                            corr0_RefPulse,&              ! output
                            corr0, corr0dR, corr0dR_RefPulse, & !outputs
                            corr0dT,&       ! outputs
                            corr0dP,corr0drho,error_flag) ! outputs
                   if (error_flag .ne. no_error) return

                   ! debug prints
                   IF (scientific_debug) THEN
                     !print *,"REALACC(6)"
                     print *,"Rayl_Brill_Proc_Single: outputs"
                     print *,"corr0     = ",corr0
                     print *,"corr0dR   = ",corr0dR
                     print *,"corr0dT   = ",corr0dT
                     print *,"corr0dP   = ",corr0dP
                     print *,"corr0drho = ",corr0drho            
                     print *,"corr0_RefPulse     = ",corr0_RefPulse
                     !print *,"ENDREALACC"
                   END IF

                   ! some sanity check on the results of Rayl_Brill_Proc_Single

                   ! TODO: create a small subroutine to perform the checks
                   ! below, to prevent having to repeat the same code
                   ! 6 times

                   ! check corr0
                   if ( is_NaN(corr0) .or. &
                        is_PosInf(corr0) .or. is_NegInf(corr0) .or. &
                        (corr0 .lt. corr0_min) .or. &
                        (corr0 .gt. corr0_max) ) then
                      call SetFAdoFull_or_Missing(corr0_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0,value_str,error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=6)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,3)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   ! check corr0dR
                   if ( is_NaN(corr0dR) .or. &
                        is_PosInf(corr0dR) .or. is_NegInf(corr0dR) .or. &
                        (corr0dR .lt. corr0dR_min) .or. &
                        (corr0dR .gt. corr0dR_max) ) then
                      call SetFAdoFull_or_Missing(corr0dR_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dR_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dR,value_str,error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0dR: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=12)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,4)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   ! check corr0dR_refpulse
                   if ( is_NaN(corr0dR_RefPulse) .or. &
                        is_PosInf(corr0dR_RefPulse) .or. is_NegInf(corr0dR_RefPulse) .or. &
                        (corr0dR_RefPulse .lt. corr0dR_min) .or. &
                        (corr0dR_RefPulse .gt. corr0dR_max) ) then
                      call SetFAdoFull_or_Missing(corr0dR_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dR_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dR_RefPulse,value_str,error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0dR_RefPulse: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=12)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,4)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   ! check corr0dT
                   if ( is_NaN(corr0dT) .or. &
                        is_PosInf(corr0dT) .or. is_NegInf(corr0dT) .or. &
                        (corr0dT .lt. corr0dT_min) .or. &
                        (corr0dT .gt. corr0dT_max) ) then
                      call SetFAdoFull_or_Missing(corr0dT_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dT_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dT,value_str,error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0dT: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=12)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,5)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   ! check corr0dP
                   if ( is_NaN(corr0dP) .or. &
                        is_PosInf(corr0dP) .or. is_NegInf(corr0dP) .or. &
                        (corr0dP .lt. corr0dP_min) .or. &
                        (corr0dP .gt. corr0dP_max) ) then
                      call SetFAdoFull_or_Missing(corr0dP_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dP_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0dP,value_str,error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0dP: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=12)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,6)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   ! check corr0drho
                   if ( is_NaN(corr0drho) .or. &
                        is_PosInf(corr0drho) .or. is_NegInf(corr0drho) .or. &
                        (corr0drho .lt. corr0drho_min) .or. &
                        (corr0drho .gt. corr0drho_max) ) then
                      call SetFAdoFull_or_Missing(corr0drho_min,min_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0drho_max,max_value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0drho,value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0drho: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=6)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,7)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   iliad_los_velocity = corr0

                   ! check corr0_RefPulse
                   if ( is_NaN(corr0_RefPulse) .or. &
                        is_PosInf(corr0_RefPulse) .or. &
                        is_NegInf(corr0_RefPulse) .or. &
                        (corr0_RefPulse .lt. corr0_RefPulse_min) .or. &
                        (corr0_RefPulse .gt. corr0_RefPulse_max) ) then
                      call SetFAdoFull_or_Missing(corr0_RefPulse_min,&
                           min_value_str, error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0_RefPulse_max,&
                           max_value_str, error_flag)
                      if (error_flag .ne. no_error) return
                      call SetFAdoFull_or_Missing(corr0_RefPulse,value_str,&
                                                  error_flag)
                      if (error_flag .ne. no_error) return
                      call logmsg(log_science_warn,&
                           "NO results for Rayleigh wind id nr. "//&
                           trim(adjustl(id_str))//" rangebin "//&
                           trim(adjustl(rangebin_str))//&
                           " due to invalid value of corr0_RefPulse: "//&
                           trim(value_str)//" allowed range is: "//&
                           trim(min_value_str)//" upto "//&
                           trim(max_value_str),realacc_precision=6)

                      ! flag this condition
                      call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,8)

                      goto 111 ! end_of_wind_result_loop
                   end if

                   internal_reference_los_velocity = corr0_RefPulse

                   ! post-Iliad Rayleigh-Brillouin processing

                   ! use the horizontal cog meas. vcog result
                   incidence_angle_rad = WorkingData%&
                        Meas_Level_Data(meas_index_cog_int_in_group)%&
                        RayleighMeas%RangeGate(r)%IncAngle_VCOG * pi/180._r8_
                   sin_incidence_angle = sin(incidence_angle_rad)

                   !TODO: should we check for missing with this item?
                   ! (sum_with_weights returns missing if all inputs 
                   !  are missing which may occur)
                   spacecraft_los_velocity = &
                        sum_with_weights(spacecraft_los_velocity_meas,&
                                         weights,normalize=.true.)

                   ! Range dependent bias (RDB) correction for Rayleigh
                   ! Following the method outlined in L1Bp DPM 15.2.2

                   ! initialise
                   Rayleigh_Slope_OffNadir = missing_indicator_real_r8
                   Zero_Reference_Range_OffNadir = missing_indicator_real_r8
                   RDB_corr_velocity = missing_indicator_real_r8

                   IF (.NOT. (missing_real(WorkingData%L1B_File_Level_Data% &
                                           Rayleigh_Slope_OffNadir)   .OR.  &
                              missing_real(WorkingData%L1B_File_Level_Data% &
                                           Zero_Reference_Range_OffNadir) ) ) THEN
                     ! Change units from [MHz/km] to [Hz/m]
                     Rayleigh_Slope_OffNadir = 1.0E3_r8_ * WorkingData%L1B_File_Level_Data% &
                                                           Rayleigh_Slope_OffNadir
                     ! Change units from [km] to [m]
                     Zero_Reference_Range_OffNadir = 1.0E3_r8_ * WorkingData%L1B_File_Level_Data% &
                                                                 Zero_Reference_Range_OffNadir

                     ! Calculate the RDB correction [m/s] LOS
                     RDB_corr_velocity = freq_to_wind_fac * Rayleigh_Slope_OffNadir *( &
                                WD_RayleighWindResult%satrange_vcog &
                                - Zero_Reference_Range_OffNadir )

                     ! Set the correction to zero if switched off
                     IF (.NOT. Ray_RDB_corr) RDB_corr_velocity = 0.0_r8_
                   ELSE
                     call logmsg(log_error,"Missing input parameters to Rayleigh RDB correction")
                   END IF

                   IF (scientific_debug) THEN
                     print *, 'Rayleigh_Slope_OffNadir [Hz/m]',Rayleigh_Slope_OffNadir
                     print *, 'Zero_Reference_Range_OffNadir [m]',Zero_Reference_Range_OffNadir
                     print *, 'WD_RayleighWindResult%satrange_vcog [m]',WD_RayleighWindResult%satrange_vcog
                     print *, 'RDB_corr_velocity [m/s]',RDB_corr_velocity
                   END IF  
                  
                   ! TODO: differentiate this IF-THEN a bit, i.e.
                   ! only those factors that are actually used need to be valid,
                   ! if the weight is zero, the velocity that goes with it
                   ! may be missing without any problems.
                   IF (.not. (missing_real(iliad_los_velocity)        .or. &
                        missing_real(spacecraft_los_velocity)         .or. &
                        missing_real(ground_corr_velocity)            .or. &
                        missing_real(RDB_corr_velocity)               .or. &
                        missing_real(internal_reference_los_velocity)  ) ) THEN
                      !
                      ! Document reference: AE-TN-ECMWF-L2BP-0023 (L2BP-ATBD)
                      ! version 2.2, Feb 2009, sec 12.4
                      corrected_los_velocity = iliad_los_velocity           - &
                                               spacecraft_los_velocity      - &
                                               ground_corr_velocity         - &
                                               RDB_corr_velocity            - &
                                               internal_reference_los_velocity

                      IF (L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag) THEN
                        ! LOS wind
                        WD_RayleighWindResult%hlos_cog = corrected_los_velocity
                      ELSE
                        ! HLOS wind
                        WD_RayleighWindResult%hlos_cog = &
                             corrected_los_velocity / sin_incidence_angle
                      END IF
                     
                      IF (scientific_debug) THEN
                        print *, 'iliad_los_velocity',iliad_los_velocity
                        print *, 'spacecraft_los_velocity',spacecraft_los_velocity
                        print *, 'ground_corr_velocity',ground_corr_velocity
                        print *, 'RDB_corr_velocity',RDB_corr_velocity
                        print *, 'internal_reference_los_velocity',internal_reference_los_velocity
                        print *, 'sin_incidence_angle',sin_incidence_angle
                        print *, 'WD_RayleighWindResult%hlos_cog',WD_RayleighWindResult%hlos_cog
                      END IF

                   ELSE
                      corrected_los_velocity       = missing_indicator_real_r8
                      WD_RayleighWindResult%hlos_cog = missing_indicator_real_r8
                   END IF

                   if (missing_real(iliad_los_velocity)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags3,1)
                   if (missing_real(spacecraft_los_velocity)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags3,2)
                   if (missing_real(ground_corr_velocity)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags3,3)
                   if (missing_real(internal_reference_los_velocity)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags3,4)
                   !TODO: Add QC flag for RDB_corr_velocity missing

                   WD_RayleighWindResult%AziAngle = WorkingData%&
                        Meas_Level_Data(meas_index_cog_int_in_group)%&
                        RayleighMeas%RangeGate(r)%AziAngle ! [deg]
                   
                   WD_RayleighWindResult%IncAngle_Bottom = WorkingData%&
                        Meas_Level_Data(meas_index_cog_int_in_group)%&
                        RayleighMeas%RangeGate(r)%IncAngle_Bottom ! [deg]
                   WD_RayleighWindResult%IncAngle_VCOG = WorkingData%&
                        Meas_Level_Data(meas_index_cog_int_in_group)%&
                        RayleighMeas%RangeGate(r)%IncAngle_VCOG ! [deg]
                   WD_RayleighWindResult%IncAngle_Top = WorkingData%&
                        Meas_Level_Data(meas_index_cog_int_in_group)%&
                        RayleighMeas%RangeGate(r)%IncAngle_Top ! [deg]

                   WD_RayleighWindResult%LOS_Sat_Velocity = &
                        spacecraft_los_velocity  ! [m/s]

                   ! To do: Computation of PCD parameters
                   !        and copying to PCD_ADS
                   !        Some may be done in Construct_Rayleigh_PCD?

                   IF (L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag) THEN 
                     ! LOS wind
                     dHLOS_dR   = corr0dR
                     dHLOS_dR_RefPulse = corr0dR_RefPulse
                     dHLOS_dT   = corr0dT
                     dHLOS_dP   = corr0dP
                     dHLOS_drho = corr0drho

                   ELSE
                     !HLOS wind
                     dHLOS_dR   = corr0dR   / sin_incidence_angle
                     dHLOS_dR_RefPulse = corr0dR_RefPulse / sin_incidence_angle
                     dHLOS_dT   = corr0dT   / sin_incidence_angle
                     dHLOS_dP   = corr0dP   / sin_incidence_angle
                     dHLOS_drho = corr0drho / sin_incidence_angle
                                          
                   END IF

                   ! ILIAD (atmospheric) error estimate
                   hlos_error_meas = &
                        bin_RayErrQuant(WorkingData,rayl_group_nr,weights,r, &
                              dHLOS_dR, dHLOS_dT, dHLOS_dP, dHLOS_drho, &
                              useful_signal_weighted_A, &
                              useful_signal_weighted_B ) ! [m/s]

                   ! Internal reference error estimate
                   hlos_error_ref = &
                        bin_RayErrQuant_ref(WorkingData,rayl_group_nr,weights, &
                              dHLOS_dR_RefPulse, &
                              useful_sig_weighted_RefPulseA, &
                              useful_sig_weighted_RefPulseB ) ! [m/s]


                   IF (scientific_debug) THEN
                     print *, 'hlos_error_ref',hlos_error_ref
                     print *, 'hlos_error_meas',hlos_error_meas
                   END IF
                   !combine meas and ref error            
                   if (missing_real(hlos_error_meas) .or. missing_real(hlos_error_ref)) then
                     ! set to missing
                     hlos_error= missing_indicator_real_r8
                   else
                     hlos_error=sqrt(hlos_error_meas*hlos_error_meas + hlos_error_ref*hlos_error_ref)
                   endif

                   WD_RayleighWindResult%hlos_error    = hlos_error ! [m/s]
                   if (missing_real(hlos_error)) then 
                     ! class observation as invalid if the error estimate is missing
                     WD_RayleighWindResult%Validity_Flag = .false.  ! [boolean]
                   else
                     WD_RayleighWindResult%Validity_Flag = .true.  ! [boolean]
                   end if

                   if (L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%&
                        flag_cloud_Rayl_results_invalid) then
                      if (WD_RayleighWindResult%observation_type .eq. &
                           Obs_Type_cloudy_returns) then
                         ! force observation as invalid at user request
                         ! (i.e. if the user decides that 
                         !  cloudy Rayleigh results are not to be trusted)
                         WD_RayleighWindResult%Validity_Flag = .false.
                         call ee_bit_set_IntAuc(WD_RayleighWindResult%flags3, 8)
                         call logmsg(log_science_warn, &
                              "flagged Cloudy Rayleigh wind as untrusted.")
                      end if
                   end if
                  
                   WD_RayleighWindResult%dHLOS_dP   = dHLOS_dP   ! [m/s/pa]
                   WD_RayleighWindResult%dHLOS_dT   = dHLOS_dT   ! [m/s/K]
                   WD_RayleighWindResult%dHLOS_drho = dHLOS_drho ! [m/s]
                   WD_RayleighWindResult%rho        = rho        ! [-]
                   ! note: rho is just a copy of rho_weighted

                   !  #]
                ELSE
                   ! Exception, needed nwp values seem invalid:
                   ! this is a problem in the input data, and should have
                   ! been flagged earlier in the program.
                   ! So just continue and leave this result missing,
                   ! and only report the condition
                   call SetFAdoFull_or_Missing(WD_RayleighWindResult%p_ref,&
                                               p_ref_str,error_flag)
                   if (error_flag .ne. no_error) return
                   call SetFAdoFull_or_Missing(WD_RayleighWindResult%T_ref,&
                                               T_ref_str,error_flag)
                   if (error_flag .ne. no_error) return
                   call SetFAdoFull_or_Missing(rho_weighted,&
                                               rho_weighted_str,error_flag)
                   if (error_flag .ne. no_error) return
                   
                   call logmsg(log_science_warn,&
                        'WARNING: Rayleigh calculation failed due to '//&
                        'missing p_ref and/or T_ref, and/or rho_weighted: '//&
                        " WD_RayleighWindResult%p_ref = "//&
                        trim(adjustl(p_ref_str))//&
                        " WD_RayleighWindResult%T_ref = "//&
                        trim(adjustl(T_ref_str))//&
                        " rho_weighted = "//&
                        trim(adjustl(rho_weighted_str)), realacc_precision=6)

                   if (missing_real(WD_RayleighWindResult%p_ref)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,8)
                   if (missing_real(WD_RayleighWindResult%T_ref)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,1)
                   if (missing_real(rho_weighted)) &
                        call ee_bit_set_IntAuc(WD_RayleighWindResult%flags2,2)

                END IF ! p_ref/T_ref/rho_weighted check
                !  #]
             ELSE ! threshold check on RRmes_weighted
                !  #[ Exception, Rayleigh signal seems invalid:
                ! this is a problem in the input data, so the program
                ! should just continue and leave this result missing,
                ! so only report the condition
                call SetFAdoFull_or_Missing(RRmes_weighted,&
                                            RRmes_weighted_str,error_flag)
                if (error_flag .ne. no_error) return
                call SetFAdoFull_or_Missing(useful_signal_weighted_A,&
                     useful_signal_weighted_A_str,error_flag)
                if (error_flag .ne. no_error) return
                call SetFAdoFull_or_Missing(useful_signal_weighted_B,&
                     useful_signal_weighted_B_str,error_flag)
                if (error_flag .ne. no_error) return

                needed_str_len = (maxlen_FAdoxy_full+1)*N_meas_in_Group
                allocate(useful_signal_data_rayl_A_str(needed_str_len),&
                         useful_signal_data_rayl_B_str(needed_str_len),&
                         weights_str(needed_str_len),stat=AllocStatus)
                if (AllocStatus .ne. 0) then
                   call logmsg(log_error,'Allocation problem in '//&
                        'Process_Rayleigh_Observations')
                   error_flag = error_allocate
                   return
                end if

                useful_signal_data_rayl_A_str(:) = ' '
                useful_signal_data_rayl_B_str(:) = ' '
                weights_str(:) = ' '

                call convert_arr_to_str(useful_signal_data_rayleigh_A,&
                                        useful_signal_data_rayl_A_str,&
                                        error_flag)
                if (error_flag .ne. no_error) return

                call convert_arr_to_str(useful_signal_data_rayleigh_B,&
                                        useful_signal_data_rayl_B_str,&
                                        error_flag)
                if (error_flag .ne. no_error) return

                call convert_arr_to_str(weights, weights_str, error_flag)
                if (error_flag .ne. no_error) return

                call logmsg(log_science_warn,&
                     'WARNING: Rayleigh response out of range. '//&
                     'RRmes_weighted = '//trim(adjustl(RRmes_weighted_str))//&
                     ' useful_signal_weighted_A = '//&
                     trim(adjustl(useful_signal_weighted_A_str))//&
                     ' useful_signal_weighted_B = '//&
                     trim(adjustl(useful_signal_weighted_B_str))//&
                     ' useful_signal_data_rayleigh_A(:) = '//&
                     trim(adjustl(chararray2string(&
                          useful_signal_data_rayl_A_str)))//&
                     ' useful_signal_data_rayleigh_B(:) = '//&
                     trim(adjustl(chararray2string(&
                          useful_signal_data_rayl_B_str)))//&
                     ' weights(:) = '//&
                     trim(adjustl(chararray2string(&
                          weights_str))), realacc_precision=6)

                ! flag this condition
                call ee_bit_set_IntAuc(WD_RayleighWindResult%flags1,5)

                ! cleanup memory when done
                deallocate(useful_signal_data_rayl_A_str,&
                           useful_signal_data_rayl_B_str, weights_str)
                !  #]
             END IF ! threshold check on RRmes_weighted

          END IF ! missing check on RRmes_weighted

          ! debug prints
          IF (scientific_debug) THEN
            print *,"results for Rayleigh wind id nr. "//&
                trim(adjustl(id_str))//" rangebin "//&
               trim(adjustl(rangebin_str))
          !print *,"REALACC(6)"
            print *,"lat_cog  = ",WD_RayleighWindResult%lat_cog
            print *,"lon_cog  = ",WD_RayleighWindResult%lon_cog
            print *,"Ref_T    = ",WD_RayleighWindResult%T_ref
            print *,"Ref_p    = ",WD_RayleighWindResult%p_ref
          !print *,"ENDREALACC"
          !print *,"REALACC(5)"
            print *,"hlos_cog = ",WD_RayleighWindResult%hlos_cog
          !print *,"ENDREALACC"
          END IF

111       continue ! end_of_wind_result_loop
          
          ! step to the next windresult to continue the looping
          WD_RayleighWindResult => WD_RayleighWindResult%next_wind_result

       END DO wind_result_loop       
    END DO rangegateloop

    ! deallocate / clean-up memory
    deallocate(meas_index_data, & ! alt_data_upper,alt_data_lower,&
               temperature_data_rayleigh,pressure_data_rayleigh,&
               useful_sig_data_Ray_RefPulseA,useful_sig_data_Ray_RefPulseB,&
               useful_signal_data_rayleigh_A,useful_signal_data_rayleigh_B,&
               rho_meas,spacecraft_los_velocity_meas,weights)

    return

998 call logmsg(log_error,"ERROR in Process_Rayleigh_Observations: "//&
         "could not convert integer wind_result_id to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Process_Rayleigh_Observations: "//&
         "could not convert integer r to string")
    error_flag = error_programming
    return

  end subroutine Process_Rayleigh_Observations
    !  #]
  subroutine Process_Mie_Observations(WorkingData, &
                                      L2B_AuxPar, mie_group_nr, error_flag)
    !  #[

    ! process the constructed accumulations of Mie data:
    ! determine the weighted values from the L1B Measurements
    ! and determine a hlos result for it.

    TYPE(WorkingDataType),  target, intent(inout) :: WorkingData ! input/output
    TYPE(L2B_AuxPar_Type),  intent(in)    :: L2B_AuxPar    ! input
    integer,                intent(in)    :: mie_group_nr  ! temporary input
    integer,                intent(out)   :: error_flag    ! output

    ! local variables
    integer :: m, r, N_Meas_in_Group, AllocStatus
    integer :: m_in_group

    real(r8_), dimension(:), allocatable :: meas_index_data
!    real(r8_), dimension(:), allocatable :: alt_data_upper
!    real(r8_), dimension(:), allocatable :: alt_data_lower
    real(r8_), dimension(:), allocatable :: spacecraft_los_velocity_meas
    real(r8_), dimension(:), allocatable :: weights

    ! Variables for centre-of-gravity calculations
    real(r8_) :: meas_index_cog_real
    integer   :: meas_index_cog_int_in_group
    real(FAdoxy) :: alt_cog_from_geoid

    ! Mie processing local variables
    logical :: do_MieWind_processing
    logical :: skip_Mie_nonlin_correction=.false.  ! default
    !real(FAdoxy) :: SNR_Threshold
    real(FAdoxy) :: SNR_alt_bin, SNR_refined_meas, SNR_refined_ref
    type(Mie_spectrometer_count_type), dimension(:), &
         allocatable :: spectrometer_count_Mie_alt_bin
    type(Mie_spectrometer_count_type), dimension(:), &
         allocatable :: spectrometer_count_Mie_int_ref
    !character(len=50) :: SNR_alt_bin_txt
    real(FAdoxy) :: sum_of_weights

    integer         :: n_threshold_Steps
    real(FAdoxy)    :: SNR_threshold_to_apply
    real(FAdoxy)    :: Alt_Low, Alt_High, alt_obs_from_DEM
    integer(IntAuc) :: Alt_Ref

    TYPE(Mie_Algorithm_Params_type),      pointer :: Mie_Algorithm_Params
    !TYPE(Mie_Core_Algorithm_Params_type), pointer :: Mie_Core_Algorithm_Params
    
    ! interface to Mie response Core algorithm
    real(FAdoxy)   :: StartFWHM,ResErrThresh,FWHMUpThresh   ! input
    real(FAdoxy)   :: FWHMLoThresh, PeakHeightUpThresh      ! input
    real(FAdoxy)   :: PeakHeightLoThresh,PeakLocThresh      ! input
    real(FAdoxy)   :: NonLinOptThresh                       ! input
    integer(IntAs) :: MaxItLorFit                           ! input
    integer(IntAs) :: MaxItNonLinOpt,NumSpecSubSamp         ! input

    real(FAdoxy)   :: StartFWHM_rp,ResErrThresh_rp,FWHMUpThresh_rp   ! input
    real(FAdoxy)   :: FWHMLoThresh_rp, PeakHeightUpThresh_rp      ! input
    real(FAdoxy)   :: PeakHeightLoThresh_rp,PeakLocThresh_rp      ! input
    real(FAdoxy)   :: NonLinOptThresh_rp                       ! input
    integer(IntAs) :: MaxItLorFit_rp                           ! input
    integer(IntAs) :: MaxItNonLinOpt_rp,NumSpecSubSamp_rp         ! input

    real(FAdoxy), dimension(1:numUsefulACCDCols) :: tobs    ! input
    real(FAdoxy), dimension(1:numUsefulACCDCols) :: tobs_edit! input
    ! real(FAdoxy), dimension(1:numACCDCols) :: accd          ! input
    logical        :: isMeas                                ! input
    real(FAdoxy)   :: weight_col20                          ! input
    real(FAdoxy)   :: PeakLoc_meas,FWHM_meas, &
                      Offset_meas,OffsetSub_meas, &
                      PeakHeight_meas,ResErr_meas ! output
    real(FAdoxy)   :: PeakLoc_ref ,FWHM_ref , &
                      Offset_ref ,OffsetSub_ref , &
                      PeakHeight_ref ,ResErr_ref  ! output
    logical        :: ValFlag_meas                          ! output
    logical        :: ValFlag_ref                           ! output
    integer(IntAs) :: NumIt_meas                            ! output
    integer(IntAs) :: NumIt_ref                             ! output
    integer(IntAs) :: error_flag_mieresponse             ! output ! Not IntAl?
    
    logical :: flag_MaxItLorFit_meas                     ! output
    logical :: flag_ResErrThresh_meas                    ! output
    logical :: flag_MaxItNonLinOpt_meas                  ! output
    logical :: flag_PeakHeightLoThresh_meas              ! output
    logical :: flag_PeakHeightUpThresh_meas              ! output
    logical :: flag_FWHMLoThresh_meas                    ! output
    logical :: flag_FWHMUpThresh_meas                    ! output
    logical :: flag_PeakLocThresh_meas                   ! output
    !
    logical :: flag_MaxItLorFit_ref                      ! output
    logical :: flag_ResErrThresh_ref                     ! output
    logical :: flag_MaxItNonLinOpt_ref                   ! output
    logical :: flag_PeakHeightLoThresh_ref               ! output
    logical :: flag_PeakHeightUpThresh_ref               ! output
    logical :: flag_FWHMLoThresh_ref                     ! output
    logical :: flag_FWHMUpThresh_ref                     ! output
    logical :: flag_PeakLocThresh_ref                    ! output
    !
    real(FAdoxy)   :: OffsetSub_single_meas, OffsetSub_single_ref
    real(FAdoxy), dimension(1:numACCDCols) :: accd_meas     ! input
    real(FAdoxy), dimension(1:numACCDCols) :: accd_meas_weighted_offset
    real(FAdoxy), dimension(1:numACCDCols) :: accd_ref_weighted_offset
    real(FAdoxy), dimension(1:numACCDCols) :: accd_intref   ! input
    
    real(r8_) :: raw_response_alt_bin
    real(r8_) :: nonlin_response_alt_bin, mie_response_slope_alt_bin
    real(r8_) :: raw_response_int_ref
    real(r8_) :: nonlin_response_int_ref, mie_response_slope_int_ref
    logical   :: ValFlag_Mie

    real(r8_) :: internal_reference_zero_freq
    real(r8_) :: measurement_zero_freq

    real(r8_) :: ground_corr_velocity
    real(r8_) :: mie_los_velocity

    !  Local variables
    real(r8_) :: incidence_angle_rad
    real(r8_) :: sin_incidence_angle
    real(r8_) :: frequency_to_wind_factor
    real(r8_) :: spacecraft_los_velocity
    real(r8_) :: internal_reference_los_velocity
    real(r8_) :: corrected_los_velocity
    real(r8_), parameter:: max_hlos_error = 1000._r8_  ! m/s
    real(r8_) :: Mie_Slope_OffNadir
    real(r8_) :: Zero_Reference_Range_OffNadir
    real(r8_) :: RDB_corr_velocity
    logical   :: Mie_RDB_corr

    ! Variables need for Geoloc(ation)
    integer   :: meas_index_start, meas_index_stop

    ! Variables needed for PCD
    real(r8_) :: useful_signal_weighted,useful_signal_weighted_ref
    real(r8_) :: hlos_error, hlos_error_meas, hlos_error_ref

    integer :: i
    TYPE(WD_MieWindResultType), pointer :: WD_MieWindResult
    type(Mie_Core_Pars_Type), pointer :: mcpars, mcpars_rp

    character(len=35)                 :: rangebin_str
    character(len=35)                 :: id_str
    
    ! init
    error_flag = no_error
    m_in_group = -1
    nullify(WD_MieWindResult)

    N_Meas_in_Group = &
         WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas - &
         WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas + 1

    allocate(meas_index_data(1:N_Meas_in_Group),&
!             alt_data_upper(1:N_meas_in_Group),&
!             alt_data_lower(1:N_meas_in_Group),&
             spectrometer_count_Mie_alt_bin(1:N_meas_in_Group),&
             spectrometer_count_Mie_int_ref(1:N_meas_in_Group),&
             spacecraft_los_velocity_meas(1:N_meas_in_Group),&
             weights(1:N_meas_in_Group),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,'Allocation problem in '//&
                        'Process_Mie_Observations')
       error_flag = error_allocate
       return
    END IF

    ! get Mie Algorithm settings
    Mie_Algorithm_Params => &
         L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params

    ! Decide if Mie RDB correction is done
    Mie_RDB_corr=L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Mie_RDB_corr


    rangegateloop: DO r=1, N_range_gates
       meas_loop2: DO m=1, N_Meas_in_Group
          !  #[ copy some data to arrays
          m_in_group = WorkingData%Mie_Group_Results(mie_group_nr)%&
                                   first_meas + m - 1

          ! copy the meas index to a real, to enable using it
          ! in sum_with_weights()
          meas_index_data(m) = Real( m, r8_ )
! NOT USED
!          alt_data_upper(m) = WorkingData%Meas_Level_Data(m_in_group)%&
!               MieMeas%RangeGate(r)%alt_top_from_geoid
! NOT USED
!          alt_data_lower(m) = WorkingData%Meas_Level_Data(m_in_group)%&
!               MieMeas%RangeGate(r)%alt_bottom_from_geoid
          
          spacecraft_los_velocity_meas(m) = &
               WorkingData%Meas_Level_Data(m_in_group)%AOCS_LOS_Velocity
          
          spectrometer_count_Mie_alt_bin(m)%spectrometer_count(:) = &
               WorkingData%Meas_Level_Data(m_in_group)%MieMeas%&
               RangeGate(r)%spectrometer_count(:)
          
          spectrometer_count_Mie_int_ref(m)%spectrometer_count = &
               WorkingData%Meas_Level_Data(m_in_group)%MieMeas%&
               ref_pulses_spectr_count(:)
          !  #]
       END DO meas_loop2

       ! construct the centre-of-gravity values from the measurements
       ! for each windresult at rangebin level

       WD_MieWindResult => WorkingData%Mie_Group_Results(mie_group_nr)%&
                                       first_wind_result
       wind_result_loop: DO while (associated(WD_MieWindResult))

          ! only proces windresult for this rangebin nr (to keep the
          ! rangegateloop in place)
          if (WD_MieWindResult%which_range_bin .ne. r) &
               goto 111 ! end_of_wind_result_loop

          write(id_str,*,err=998) WD_MieWindResult%wind_result_id
          write(rangebin_str,*,err=999) r
          call logmsg(log_info,"processing Mie wind result id nr. "//&
                trim(adjustl(id_str))//" for bin "//&
               trim(adjustl(rangebin_str)))
          
          ! compose the weights array for this accumulation
          meas_loop1: DO m=1,N_Meas_in_Group
             m_in_group = WorkingData%Mie_Group_Results(mie_group_nr)%&
                                   first_meas + m - 1
             IF (WorkingData%Meas_Level_Data(m_in_group)%MieMeas%&
                  RangeGate(r)%which_L2B_wind_result_id .eq. &
                  WD_MieWindResult%wind_result_id) THEN
                weights(m) = WorkingData%Meas_Level_Data(m_in_group)%&
                                MieMeas%RangeGate(r)%weight/1000._r8_
             ELSE
                weights(m) = 0._r8_
             END IF
          END DO meas_loop1
          !
          ! In the old convention, the sum of the real-valued weights would be 
          ! unity and the sum of the integer-valued weights would be 1000._r8_
          ! In the new convention, the max of the real-valued weights should be 
          ! unity and the max of the integer-valued weights sould be 1000._r8_
          ! Care must be taken when using weights in weighted sums, in
          ! particular whether the Normalize argument should be true or false.

          ! Determine the L1B measurement indices for the start and
          ! stop geolocations for the current observation type, both
          ! indices as integers
          call get_index_start_stop(weights, meas_index_start, meas_index_stop)

          if ( missing_int(meas_index_start) .or. &
               missing_int(meas_index_stop) ) then
             call logmsg(log_error,'ERROR in Process_Mie_Observations: '//&
                  "meas_index_start or meas_index_stop or both are missing. "//&
                  "This should never happen!")
             error_flag = error_programming
             return
          end if

          ! Take lat and lon from L1B measurement index meas_index_start
          if(.not.missing_int(meas_index_start))then
             !  #[
             m_in_group = WorkingData%Mie_Group_Results(mie_group_nr)%&
                                   first_meas + meas_index_start - 1
             ! NOTE: m_in_group may be different from 
             ! WorkingData%Mie_Group_Results(mie_group_nr)%first_meas
             ! in case the first meas. is not selected for this obs. !
             WD_MieWindResult%lat_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              MieMeas%RangeGate(r)%lat
             WD_MieWindResult%lon_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              MieMeas%RangeGate(r)%lon
             WD_MieWindResult%datetime_start = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              meas_centroid_datetime
             !  #]
          end if

          ! Take lat and lon from L1B measurement index meas_index_stop
          if(.not.missing_int(meas_index_stop ))then
              !  #[
             m_in_group = WorkingData%Mie_Group_Results(mie_group_nr)%&
                                   first_meas + meas_index_stop - 1
             ! NOTE: m_in_group may be different from 
             ! WorkingData%Mie_Group_Results(mie_group_nr)%last_meas
             ! in case the last meas. is not selected for this obs. !
             WD_MieWindResult%lat_stop  = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              MieMeas%RangeGate(r)%lat
             WD_MieWindResult%lon_stop  = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              MieMeas%RangeGate(r)%lon
             WD_MieWindResult%datetime_stop = &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              meas_centroid_datetime
             !  #]
          end if

          if (.not. (missing_int(meas_index_stop) .or. &
                     missing_int(meas_index_start)     ) ) then
             ! calculate the integration length in [km] from the start/stop
             ! lat,lon values determined above
             ! For a correct result one measurement length must
             ! be added to the start/stop calculation performed
             ! by the get_distance_grcircle function
             WD_MieWindResult%Integration_Length = &
                  get_distance_grcircle(WD_MieWindResult%lat_start,&
                                        WD_MieWindResult%lon_start,&
                                        WD_MieWindResult%lat_stop, &
                                        WD_MieWindResult%lon_stop) + &
                  WorkingData%Meas_Level_Data(m_in_group)%&
                              copied_BRC_level_data%Measurement_Length
          end if

          ! Determine the L1B measurement index for the centre-of-gravity
          ! First as a real number, then as an integer
          meas_index_cog_real = sum_with_weights(meas_index_data,weights,&
                                                 normalize=.true.)

          ! Determine meas_index_cog_int and copy over meas.level data
          ! for lat,lon,datetime,vcog
          ! In addition calculate and fill ZWC/ground correction at COG
          meas_index_cog_int_in_group = -1
          if(.not.missing_real(meas_index_cog_real))then
             !  #[
             meas_index_cog_int_in_group = &
                  WorkingData%Mie_Group_Results(mie_group_nr)%&
                  first_meas + nint(meas_index_cog_real) - 1

             WD_MieWindResult%meas_index_cog_int_in_group = &
                  meas_index_cog_int_in_group

             ! sanity check
             if (meas_index_cog_int_in_group .gt. &
                  WorkingData%Mie_Group_Results(mie_group_nr)%&
                  last_meas) then
                call logmsg(log_error,"ERROR in Process_Mie_Observations: "//&
                     "meas_index_cog_int_in_group > nmeas!!!!")
                error_flag = error_programming
                return
             end if

             ! For now, use the COG ZWC results
             ! Alternatively we could use an average over the current
             ! selection of measurements
             WD_MieWindResult%lat_of_DEM_intersection = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_level_data%lat_of_DEM_intersection
             
             WD_MieWindResult%lon_of_DEM_intersection = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_level_data%lon_of_DEM_intersection
             
             WD_MieWindResult%alt_of_DEM_intersect_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_level_data%alt_of_DEM_intersect_from_geoid
             
             WD_MieWindResult%Geoid_Separation = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  copied_BRC_level_data%Geoid_Separation

             ! Take from L1B measurement index meas_index_cog_int_in_group
             WD_MieWindResult%lat_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                         MieMeas%RangeGate(r)%lat
             WD_MieWindResult%lon_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                         MieMeas%RangeGate(r)%lon
             WD_MieWindResult%datetime_cog = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                         meas_centroid_datetime

             WD_MieWindResult%alt_bottom_from_geoid = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%alt_bottom_from_geoid
             WD_MieWindResult%alt_top_from_geoid   = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%alt_top_from_geoid
             WD_MieWindResult%alt_vcog_from_geoid   = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%alt_vcog_from_geoid

             WD_MieWindResult%satrange_bottom = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%SatRange_bottom
             WD_MieWindResult%satrange_top    = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%SatRange_top
             WD_MieWindResult%satrange_vcog   = &
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                  MieMeas%RangeGate(r)%satrange_vcog

             ! Ground correction handling:
             ! NOTE: this ZWC velocity depends on the choosen cog index
             ! and thus may differ for each rangebin since accumulations
             ! may differ for each rangebin even for the same group/class
             call calc_mie_ground_corr_velocity(&
                  WorkingData%Meas_Level_Data(meas_index_cog_int_in_group),&
                  L2B_AuxPar%Data%WVM_Params%ZWC_Params, &
                  ground_corr_velocity, error_flag)
             if (error_flag .ne. no_error) return
             WD_MieWindResult%ground_corr_velocity = ground_corr_velocity

             !  #]
          end if ! missing_real(meas_index_cog_real)

          ! Mie processing

          ! test for non-missing weights.
          do_MieWind_processing = .not.missing_real(meas_index_cog_real)

          if (do_MieWind_processing) then
             if (scientific_debug) print *, 'weights', weights
             ! accumulate the spectra, using the proper weights
             accd_meas   = &
                  sum_with_weights_accd(spectrometer_count_Mie_alt_bin,&
                                        weights,normalize=.false.)
             accd_intref = &
                  sum_with_weights_accd(spectrometer_count_Mie_int_ref,&
                                        weights,normalize=.false.)
             
             ! get Mie Core settings
             !Mie_Core_Algorithm_Params => &
             !     L2B_AuxPar%Data%WVM_Params%&
             !               Common_Processing_Params%Mie_Core_Algorithm_Params

             ! use pointers for sake of shorter notation
             mcpars => WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use
             mcpars_rp => WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use_rp

             !SNR_Threshold = mcpars%SNR_threshold
                  !Mie_Core_Algorithm_Params%SNR_Threshold
             StartFWHM          = mcpars%start_FWHM
                  !Mie_Core_Algorithm_Params%Start_FWHM
             ResErrThresh       = mcpars%residual_error_threshold
                  !Mie_Core_Algorithm_Params%Residual_Error_Threshold
             MaxItLorFit        = mcpars%max_iterations_Lorentz_fit
                  !Mie_Core_Algorithm_Params%Max_Iterations_Lorentz_Fit
             FWHMUpThresh       = mcpars%FWHM_upper_threshold
                  !Mie_Core_Algorithm_Params%FWHM_Upper_Threshold
             FWHMLoThresh       = mcpars%FWHM_lower_threshold
                  !Mie_Core_Algorithm_Params%FWHM_Lower_Threshold
             PeakHeightUpThresh = mcpars%peak_height_upper_threshold
                  !Mie_Core_Algorithm_Params%Peak_Height_Upper_Threshold
             PeakHeightLoThresh = mcpars%peak_height_lower_threshold
                  !Mie_Core_Algorithm_Params%Peak_Height_Lower_Threshold
             PeakLocThresh      = mcpars%peak_location_threshold
                  !Mie_Core_Algorithm_Params%Peak_Location_Threshold
             NonLinOptThresh    = mcpars%nonlinear_opt_threshold
                  !Mie_Core_Algorithm_Params%Nonlinear_Optimization_Thresh
             MaxItNonLinOpt     = int(mcpars%max_iterations_nonlin_opt,IntAs)
                  !Mie_Core_Algorithm_Params%Max_Iter_Nonlinear_Optimization
             NumSpecSubSamp     = int(mcpars%num_spectral_sub_samples,IntAs)
                  !Mie_Core_Algorithm_Params%Num_Spectral_Sub_Samples

             ! we have a second copy of these parameters now
             ! to control internal reference pulse fitting
             ! (starting from L1bP v7.00)
             
             !SNR_Threshold_rp = mcpars%SNR_threshold_rp
                  !Mie_Core_Algorithm_Params_rp%SNR_Threshold
             StartFWHM_rp          = mcpars_rp%start_FWHM
                  !Mie_Core_Algorithm_Params_rp%Start_FWHM
             ResErrThresh_rp       = mcpars_rp%residual_error_threshold
                  !Mie_Core_Algorithm_Params_rp%Residual_Error_Threshold
             MaxItLorFit_rp        = mcpars_rp%max_iterations_Lorentz_fit
                  !Mie_Core_Algorithm_Params_rp%Max_Iterations_Lorentz_Fit
             FWHMUpThresh_rp       = mcpars_rp%FWHM_upper_threshold
                  !Mie_Core_Algorithm_Params_rp%FWHM_Upper_Threshold
             FWHMLoThresh_rp       = mcpars_rp%FWHM_lower_threshold
                  !Mie_Core_Algorithm_Params_rp%FWHM_Lower_Threshold
             PeakHeightUpThresh_rp = mcpars_rp%peak_height_upper_threshold
                  !Mie_Core_Algorithm_Params_rp%Peak_Height_Upper_Threshold
             PeakHeightLoThresh_rp = mcpars_rp%peak_height_lower_threshold
                  !Mie_Core_Algorithm_Params_rp%Peak_Height_Lower_Threshold
             PeakLocThresh_rp      = mcpars_rp%peak_location_threshold
                  !Mie_Core_Algorithm_Params_rp%Peak_Location_Threshold
             NonLinOptThresh_rp    = mcpars_rp%nonlinear_opt_threshold
                  !Mie_Core_Algorithm_Params_rp%Nonlinear_Optimization_Thresh
             MaxItNonLinOpt_rp     = int(mcpars_rp%max_iterations_nonlin_opt,IntAs)
                  !Mie_Core_Algorithm_Params%Max_Iter_Nonlinear_Optimization
             NumSpecSubSamp_rp     = int(mcpars_rp%num_spectral_sub_samples,IntAs)
                  !Mie_Core_Algorithm_Params_rp%Num_Spectral_Sub_Samples
             
             tobs(:) = WorkingData%L1B_File_Level_Data%Tripod_Obscur_Corr(:)
               
             if (scientific_debug) then 
               print *, 'Mie core parameters'
               print *, 'StartFWHM',StartFWHM
               print *, 'ResErrThresh',ResErrThresh
               print *, 'MaxItLorFit',MaxItLorFit
               print *, 'FWHMUpThresh',FWHMUpThresh
               print *, 'FWHMLoThresh',FWHMLoThresh
               print *, 'PeakHeightUpThresh',PeakHeightUpThresh
               print *, 'PeakHeightLoThresh',PeakHeightLoThresh
               print *, 'PeakLocThresh',PeakLocThresh
               print *, 'NonLinOptThresh',NonLinOptThresh
               print *, 'MaxItNonLinOpt',MaxItNonLinOpt
               print *, 'NumSpecSubSamp', NumSpecSubSamp

               print *, 'tobs', tobs

               print *, 'Mie core parameters for ref. pulses'
               print *, 'StartFWHM_rp',StartFWHM_rp
               print *, 'ResErrThresh_rp',ResErrThresh_rp
               print *, 'MaxItLorFit_rp',MaxItLorFit_rp
               print *, 'FWHMUpThresh_rp',FWHMUpThresh_rp
               print *, 'FWHMLoThresh_rp',FWHMLoThresh_rp
               print *, 'PeakHeightUpThresh_rp',PeakHeightUpThresh_rp
               print *, 'PeakHeightLoThresh_rp',PeakHeightLoThresh_rp
               print *, 'PeakLocThresh_rp',PeakLocThresh_rp
               print *, 'NonLinOptThresh_rp',NonLinOptThresh_rp
               print *, 'MaxItNonLinOpt_rp',MaxItNonLinOpt_rp
               print *, 'NumSpecSubSamp_rp', NumSpecSubSamp_rp
             end if             

! Disabled following the recommendations from the VAMP study;
! the processor will process all data now, and report a flag if 
! the SNR is below the threshold profile defined in Mie_Algorithm_Params
! TODO: implement filling this flag
!             if ( ( SNR_alt_bin .gt. SNR_Threshold ) ) then
                
                IF (scientific_debug) PRINT *,'Mie response for atmospheric measurements ...'
             
                isMeas = .true.  ! Triggers TripodObscurationCorrection

                weight_col20 = Mie_Algorithm_Params%Offset_Subtr_Col20_Weight

                tobs_edit=tobs  ! use the normal tobs for the measurement
                call ComputeMieResponse(StartFWHM, &
                            ResErrThresh,MaxItLorFit,FWHMUpThresh,&
                            FWHMLoThresh, PeakHeightUpThresh, &
                            PeakHeightLoThresh, PeakLocThresh, &
                            NonLinOptThresh, MaxItNonLinOpt, &
                            NumSpecSubSamp, tobs_edit, accd_meas, &
                            PeakLoc_meas, FWHM_meas, &
                            Offset_meas, OffsetSub_meas, &
                            PeakHeight_meas, &
                            flag_MaxItLorFit_meas,&
                            flag_ResErrThresh_meas,&
                            flag_MaxItNonLinOpt_meas,&
                            flag_PeakHeightLoThresh_meas,&
                            flag_PeakHeightUpThresh_meas,&
                            flag_FWHMLoThresh_meas,&
                            flag_FWHMUpThresh_meas,&
                            flag_PeakLocThresh_meas,&
                            ValFlag_meas, &
                            ResErr_meas, isMeas, weight_col20, &
                            NumIt_meas, error_flag_mieresponse, &
                            SNR_refined_meas)
                
                if (error_flag_mieresponse.ne.no_error) then
!                   error_flag = error_flag_mieresponse
!                   return
! Poli: changed the error return so that processor does not stop on Mie
! processing errors: TODO: clean this up!!
                   goto 111 ! end_of_wind_result_loop
                endif

                ! store the fitting results (except the hlos itself)
                WD_MieWindResult%Fitting_Amplitude = PeakHeight_meas
                WD_MieWindResult%Fitting_Residual  = ResErr_meas
                WD_MieWindResult%Fitting_Offset    = Offset_meas
                WD_MieWindResult%Fitting_FWHM      = FWHM_meas

! TODO: see whether it is usefull or not to check Offset_meas
! with some threshold. This would be needed to fill the 
! L2B_Mie_Wind_PCD%Mie_Background_High field.

                ! For a single measurement the average offset is
                ! the total offset from the accumulated measurements divided
                ! by the sum of the weights
                sum_of_weights = sum(weights)
                OffsetSub_single_meas = OffsetSub_meas / sum_of_weights
 
                ! Used in the Mie error estimation
                accd_meas_weighted_offset = &
                     sum_with_weights_accd(spectrometer_count_Mie_alt_bin,&
                                           weights**2., &
                                           offset=OffsetSub_single_meas,&
                                           normalize=.false.)

                !The MRC indexes from pixel 0 to 16 (useful signal range)
                raw_response_alt_bin = PeakLoc_meas - REAL(spectrometer_index_offset,r8_)

                ! Save the useful_signal result for use in error quantifier
                ! TODO: check whether FWHM factor is redundant
                useful_signal_weighted = PeakHeight_meas * FWHM_meas

                !Fill in SNR value from measurement result 
                SNR_alt_bin = SNR_refined_meas
                            
                !     Call to Mie spectral response nonlinearity correction 
                !     for alt_bin
                skip_Mie_nonlin_correction =   L2B_AuxPar%Data%WVM_Params%&
                 Mie_Algorithm_Params%Skip_Mie_Non_Linearity_Corr

                IF (scientific_debug) print *,'skip_Mie_nonlin_correction',skip_Mie_nonlin_correction
                if ( skip_Mie_nonlin_correction ) then
                   IF (scientific_debug) THEN
                     print *,'WARNING: '//&
                          'spectral_nonlinearity_correction not used'
                     PRINT *,'for alt_bin Mie processing'
                   END IF
                   !
                   ! Placeholder for output of Mie spectral response
                   ! nonlinearity correction for alt_bin
                   nonlin_response_alt_bin = raw_response_alt_bin
                else
                   call spectral_nonlinear_correction(&
                           WorkingData%L1B_File_Level_Data%&
                              mie_meas_nonlin_correct_data,&
                           raw_response_alt_bin,&
                           nonlin_response_alt_bin,&
                           error_flag)
                   if (error_flag .ne. no_error) return
                endif
                 
                IF (scientific_debug) THEN
                  print *,'nonlin_response_alt_bin =', nonlin_response_alt_bin

                  PRINT *,'Mie response for internal reference ...'
                END IF

!               if ( SNR_int_ref .gt. SNR_Threshold ) then
                isMeas = .false. ! Omits TripodObscurationCorrection

                weight_col20 = Mie_Algorithm_Params%Offset_Subtr_Col20_Weight

                ! note: tobs correction was also switched of by the isMeas
                !       switch, but to make things more consistent this
                !       next line is added as well
                !       (todo: remove the isMeas switch from the next call)
                tobs_edit(:)=1.0_r8_   !tobs is not needed for internal ref
                
                call ComputeMieResponse(StartFWHM_rp, &
                            ResErrThresh_rp,MaxItLorFit_rp,FWHMUpThresh_rp,&
                            FWHMLoThresh_rp, PeakHeightUpThresh_rp, &
                            PeakHeightLoThresh_rp, PeakLocThresh_rp, &
                            NonLinOptThresh_rp, MaxItNonLinOpt_rp, &
                            NumSpecSubSamp_rp, tobs_edit, accd_intref, &
                            PeakLoc_ref, FWHM_ref, &
                            Offset_ref, OffsetSub_ref, &
                            PeakHeight_ref, &
                            flag_MaxItLorFit_ref,&
                            flag_ResErrThresh_ref,&
                            flag_MaxItNonLinOpt_ref,&
                            flag_PeakHeightLoThresh_ref,&
                            flag_PeakHeightUpThresh_ref,&
                            flag_FWHMLoThresh_ref,&
                            flag_FWHMUpThresh_ref,&
                            flag_PeakLocThresh_ref,&
                            ValFlag_ref, &
                            ResErr_ref, isMeas, weight_col20, &
                            NumIt_ref, error_flag_mieresponse, SNR_refined_ref)

                if (error_flag_mieresponse.ne.no_error)then
!                   error_flag = error_flag_mieresponse
!                   return
! Poli: changed the error return so that processor does not stop on Mie
! processing errors: TODO: clean this up!!
                   goto 111 ! end_of_wind_result_loop
                endif

                ! store the fitting results
                ! store the intref fitting results (except the hlos itself)
                WD_MieWindResult%RefPulse_Fitting_Amplitude = &
                     PeakHeight_ref
                WD_MieWindResult%RefPulse_Fitting_Residual = &
                     ResErr_ref
                WD_MieWindResult%RefPulse_Fitting_Offset = &
                     Offset_ref
                WD_MieWindResult%RefPulse_Fitting_FWHM = &
                     FWHM_ref

                ! For a single measurement the average offset is
                ! the total offset from the accumulated measurements divided
                ! by the sum of the weights
                sum_of_weights = sum(weights)
                OffsetSub_single_ref = OffsetSub_ref / sum_of_weights

                ! Used in the Mie error estimation
                accd_ref_weighted_offset = &
                     sum_with_weights_accd(spectrometer_count_Mie_int_ref,&
                                           weights**2., &
                                           offset=OffsetSub_single_ref,&
                                           normalize=.false.)

                ! Save the useful_signal result internal for use in error quantifier
                ! TODO: check whether FWHM factor is redundant
                useful_signal_weighted_ref = PeakHeight_ref * FWHM_ref


                ! TODO: More quality checks on Mie core outputs
                ValFlag_Mie = ValFlag_meas .AND. ValFlag_ref

                ! set individual flags to remember what went wrong
                if (flag_MaxItLorFit_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,1)
                if (flag_ResErrThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,2)
                if (flag_MaxItNonLinOpt_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,3)
                if (flag_PeakHeightLoThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,4)
                if (flag_PeakHeightUpThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,5)
                if (flag_FWHMLoThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,6)
                if (flag_FWHMUpThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,7)
                if (flag_PeakLocThresh_meas) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags1,8)

                if (flag_MaxItLorFit_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,1)
                if (flag_ResErrThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,2)
                if (flag_MaxItNonLinOpt_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,3)
                if (flag_PeakHeightLoThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,4)
                if (flag_PeakHeightUpThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,5)
                if (flag_FWHMLoThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,6)
                if (flag_FWHMUpThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,7)
                if (flag_PeakLocThresh_ref) &
                     call ee_bit_set_IntAuc(WD_MieWindResult%flags2,8)

                !The MRC indexes from pixel 0 to 16 (useful signal range)
                raw_response_int_ref = PeakLoc_ref - REAL(spectrometer_index_offset,r8_)
                
                ! dt: Call to Mie spectral response nonlinearity correction 
                !     for int_ref
                if ( skip_Mie_nonlin_correction ) then
                   IF (scientific_debug) THEN
                     print *,'dt: WARNING: '//&
                          'spectral_nonlinearity_correction not yet'
                     PRINT *,'implemented for int_ref Mie processing'
                   END IF
                   ! Placeholders for output of Mie spectral response
                   ! nonlinearity  correction
                   nonlin_response_int_ref = raw_response_int_ref
                else
                   call spectral_nonlinear_correction(&
                           WorkingData%L1B_File_Level_Data%&
                              mie_intref_nonlin_correct_data,&
                           raw_response_int_ref,&
                           nonlin_response_int_ref,&
                           error_flag)
                   if (error_flag .ne. no_error) return
                endif

                IF (scientific_debug) THEN
                  print *,"REALACC(6)"
                  print *,'nonlin_response_int_ref =', nonlin_response_int_ref
                  print *,"ENDREALACC"
                END IF

!               else
!                 print *, 'No int_ref Mie response computed '//&
!                          'because SNR_Threshold not met.'
!                 print *,"REALACC(6)"
!                 print *, 'SNR_int_ref, SNR_Threshold =', 
!                          SNR_int_ref, SNR_Threshold
!                 print *,"ENDREALACC"
!                 print *,'Assuming zero response for internal reference'
!                 raw_response_int_ref = 0._r8_
!                 nonlin_response_int_ref = 0._r8_
!               end if
             
                ! It seems sufficient to set the zero frequency terms to
                ! zero in accordance with the L1B Mie algorithm.
                ! Using the L1B parameters introduces a wind error of around
                ! 11 m/s in basic tests conducted in June 2006.
                ! The L1B Zero frequency terms can only be introduced after
                ! resolution of Anomaly AE-IPF-77 (DT, 20091201)

                if (Mie_Algorithm_Params%Use_Ref_Pulse_Zero_Freq) then
                   internal_reference_zero_freq = &
                        WorkingData%L1B_File_Level_Data%Mie_Ref_Pulse_Zero_Freq
                else
                   internal_reference_zero_freq = 0._r8_
                end if

                if (Mie_Algorithm_Params%Use_Meas_Zero_Freq) then
                  measurement_zero_freq = &
                       WorkingData%L1B_File_Level_Data%Mie_Meas_Zero_Freq
                else
                  measurement_zero_freq = 0._r8_
                end if
                
                mie_response_slope_int_ref = &
                     WorkingData%L1B_File_Level_Data%&
                        Ref_Pulse_Mean_Sensitivity ! [PixelIndex/Hz]
                
                mie_response_slope_alt_bin = &
                     WorkingData%L1B_File_Level_Data%&
                        Meas_Mean_Sensitivity ! [PixelIndex/Hz]

                if (scientific_debug) then
                  print *, 'mie_response_slope_int_ref',mie_response_slope_int_ref
                  print *, 'mie_response_slope_alt_bin',mie_response_slope_alt_bin
                  print *, 'internal_reference_zero_freq',internal_reference_zero_freq
                  print *, 'measurement_zero_freq',measurement_zero_freq
                end if

                incidence_angle_rad = &
                     WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                     MieMeas%RangeGate(r)%IncAngle_VCOG * pi/180._r8_
                sin_incidence_angle = sin(incidence_angle_rad)

                spacecraft_los_velocity = &
                     sum_with_weights(spacecraft_los_velocity_meas, &
                                      weights,normalize=.true.)

                frequency_to_wind_factor = &
                     WorkingData%L1B_File_Level_Data%frequency_to_wind_factor

                IF (       .not. missing_real(frequency_to_wind_factor) &
                     .and. .not. missing_real(nonlin_response_int_ref) &
                     .and. .not. missing_real(internal_reference_zero_freq) &
                     .and. .not. missing_real(mie_response_slope_int_ref) ) THEN
                   internal_reference_los_velocity = &
                        frequency_to_wind_factor * &
                        ( nonlin_response_int_ref - &
                          internal_reference_zero_freq ) / &
                        mie_response_slope_int_ref
                ELSE
                   internal_reference_los_velocity =  missing_indicator_real_r8
                END IF

                IF (       .not. missing_real(frequency_to_wind_factor) &
                     .and. .not. missing_real(nonlin_response_alt_bin) &
                     .and. .not. missing_real(measurement_zero_freq) &
                     .and. .not. missing_real(mie_response_slope_alt_bin) ) THEN
                   mie_los_velocity =  frequency_to_wind_factor * &
                        ( nonlin_response_alt_bin - measurement_zero_freq ) / &
                        mie_response_slope_alt_bin
                ELSE
                   mie_los_velocity =  missing_indicator_real_r8
                END IF

                if (scientific_debug) then
                  print *, 'mie_los_velocity = ', mie_los_velocity
                  print *, 'spacecraft_los_velocity = ', spacecraft_los_velocity
                  print *, 'internal_reference_los_velocity = ', &
                           internal_reference_los_velocity
                end if


                ! Range dependent bias (RDB) correction for Mie
                ! Following the method outlined in L1Bp DPM 15.2.1

                ! initialise
                Mie_Slope_OffNadir = missing_indicator_real_r8
                Zero_Reference_Range_OffNadir = missing_indicator_real_r8
                RDB_corr_velocity = missing_indicator_real_r8

                IF (.NOT. (missing_real(WorkingData%L1B_File_Level_Data% &
                                        Mie_Slope_OffNadir)        .OR.  &
                           missing_real(WorkingData%L1B_File_Level_Data% &
                                       Zero_Reference_Range_OffNadir) ) ) THEN
                  ! Change units from [MHz/km] to [Hz/m]
                  Mie_Slope_OffNadir = 1.0E3_r8_ * WorkingData%L1B_File_Level_Data% &
                                                   Mie_Slope_OffNadir
                  ! Change units from [km] to [m]
                  Zero_Reference_Range_OffNadir = 1.0E3_r8_ * WorkingData%L1B_File_Level_Data% &
                                                              Zero_Reference_Range_OffNadir

                  ! Calculate the RDB correction [m/s] LOS
                  RDB_corr_velocity = frequency_to_wind_factor * Mie_Slope_OffNadir *( &
                             WD_MieWindResult%satrange_vcog &
                             - Zero_Reference_Range_OffNadir )

                  ! Set the correction to zero if switched off
                  IF (.NOT. Mie_RDB_corr) RDB_corr_velocity = 0.0_r8_
                ELSE
                  call logmsg(log_error,"Missing input parameters to Mie RDB correction")
                END IF

                IF (scientific_debug) THEN
                  print *, 'Range dependent bias params:'
                  print *, 'Mie_Slope_OffNadir [Hz/m]',Mie_Slope_OffNadir
                  print *, 'Zero_Reference_Range_OffNadir [m]',Zero_Reference_Range_OffNadir
                  print *, 'WD_MieWindResult%satrange_vcog [m]',WD_MieWindResult%satrange_vcog
                  print *, 'RDB_corr_velocity [m/s]',RDB_corr_velocity
                END IF

                IF (       .not. missing_real(internal_reference_los_velocity) &
                     .and. .not. missing_real(spacecraft_los_velocity) &
                     .and. .not. missing_real(ground_corr_velocity) &
                     .and. .not. missing_real(RDB_corr_velocity)    &
                     .and. .not. missing_real(mie_los_velocity) ) THEN

                   corrected_los_velocity = mie_los_velocity        - &
                                            spacecraft_los_velocity - &
                                            ground_corr_velocity    - &
                                            RDB_corr_velocity       - &
                                            internal_reference_los_velocity

                   IF (L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag) THEN
                     !LOS wind
                     WD_MieWindResult%hlos_cog = corrected_los_velocity                     
                   ELSE
                     !HLOS wind
                     WD_MieWindResult%hlos_cog = &
                          corrected_los_velocity / sin_incidence_angle
                   END IF

                  IF (scientific_debug) THEN
                    print *, 'Components of the final wind result:'
                    print *, 'mie_los_velocity',mie_los_velocity
                    print *, 'spacecraft_los_velocity',spacecraft_los_velocity
                    print *, 'ground_corr_velocity',ground_corr_velocity
                    print *, 'RDB_corr_velocity',RDB_corr_velocity
                    print *, 'internal_reference_los_velocity',internal_reference_los_velocity
                    print *,'WD_MieWindResult%hlos_cog',WD_MieWindResult%hlos_cog                    
                  END IF
                ELSE
                   corrected_los_velocity    = missing_indicator_real_r8
                   WD_MieWindResult%hlos_cog = missing_indicator_real_r8
                END IF

                WD_MieWindResult%AziAngle = &
                     WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                     MieMeas%RangeGate(r)%AziAngle ! [deg]

                WD_MieWindResult%IncAngle_Bottom = &
                     WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                     MieMeas%RangeGate(r)%IncAngle_Bottom ! [deg]
                WD_MieWindResult%IncAngle_VCOG = &
                     WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                     MieMeas%RangeGate(r)%IncAngle_VCOG ! [deg]
                WD_MieWindResult%IncAngle_Top = &
                     WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
                     MieMeas%RangeGate(r)%IncAngle_Top ! [deg]

                WD_MieWindResult%LOS_Sat_Velocity = &
                     spacecraft_los_velocity  ! [m/s]

                ! To do: Computation of PCD parameters
                !        and copying to PCD_ADS
                !        Some may be done in Construct_Mie_PCD?
                !         hlos_error = 5. ! Placeholder

                !print *,"REALACC(6)"
                !print *,'PeakHeight',PeakHeight_meas
                !print *,"ENDREALACC"

                !calculate Mie error for measurement signal
                IF (scientific_debug) print *, 'Mie error estimate for measurement signal'
                tobs_edit=tobs  !use the normal tobs for the measurement
                hlos_error_meas = bin_MieErrQuant(& ! weights, & ! never used
!                                r, & ! never used
                                 WorkingData, &
                                 L2B_AuxPar, &
                                 sin_incidence_angle, &
                                 tobs_edit, &
                                 accd_meas_weighted_offset, &
                                 PeakLoc_meas, &
                                 PeakHeight_meas, &
                                 FWHM_meas, &
                                 mie_response_slope_alt_bin, &
                                 useful_signal_weighted ) ! [m/s]


                !calculate Mie error for internal reference signal
                IF (scientific_debug) print *, 'Mie error estimate for internal reference signal'
                tobs_edit(:)=1.0_r8_   !tobs is not needed for internal ref
                hlos_error_ref = bin_MieErrQuant(& ! weights, & ! never used
!                                r, & ! never used
                                 WorkingData, &
                                 L2B_AuxPar, &
                                 sin_incidence_angle, &
                                 tobs_edit, &
                                 accd_ref_weighted_offset, &
                                 PeakLoc_ref, &
                                 PeakHeight_ref, &
                                 FWHM_ref, &
                                 mie_response_slope_int_ref, &
                                 useful_signal_weighted_ref ) ! [m/s]
               
                !print *, 'hlos_error_ref',hlos_error_ref
                !print *, 'hlos_error_meas',hlos_error_meas
                !combine meas and ref error            
                if (missing_real(hlos_error_meas) .or. missing_real(hlos_error_ref)) then
                  hlos_error= missing_indicator_real_r8
                  ValFlag_Mie=.FALSE.  !i.e. invalid if error estimate is missing
                else
                  hlos_error=sqrt(hlos_error_meas*hlos_error_meas + hlos_error_ref*hlos_error_ref)
                  
                  ! include a check for the extreme Mie hlos_error values, there are inconsistencies
                  ! between compilers for the extreme error estimate values due bit-reproducibility 
                  ! issues in the matrix inversion
                  if (hlos_error .gt. max_hlos_error) then
                    hlos_error= missing_indicator_real_r8
                    ValFlag_Mie=.FALSE.  !i.e. invalid if error estimate is missing$
                  end if
                  
                endif

                WD_MieWindResult%hlos_error = hlos_error ! [m/s]                
                WD_MieWindResult%Validity_Flag = ValFlag_Mie ! [boolean]

                if (Mie_Algorithm_Params%flag_clear_Mie_results_invalid) then
                   if (WD_MieWindResult%observation_type .eq. &
                           Obs_Type_clear_returns) then
                      ! force observation as invalid at user request
                      ! (i.e. if the user decides that clear Mie 
                      !  results are not to be trusted)
                      WD_MieWindResult%Validity_Flag = .false.
                      call ee_bit_set_IntAuc(WD_MieWindResult%flags3, 8)
                      call logmsg(log_science_warn, &
                              "flagged Clear Mie wind as untrusted.")
                   end if
                end if
                
                IF (scientific_debug) THEN
                  print *,"accd_meas", accd_meas
                  print *,"accd_meas_weighted_offset",accd_meas_weighted_offset
                  print *,"accd_intref", accd_intref
                  print *,"accd_ref_weighted_offset",accd_ref_weighted_offset
                  print *,"ValFlag_Mie",ValFlag_Mie
                  print *,"Mie wind_result_id: ",WD_MieWindResult%wind_result_id
                  print *,"Mie Range Gate nr. ",r
                  print *,"REALACC(6)"
                  print *,"lat_cog = ",WD_MieWindResult%lat_cog
                  print *,"lon_cog = ",WD_MieWindResult%lon_cog
                  print *,"Mie_hls = ",WD_MieWindResult%hlos_cog
                  print *,"Mie_err = ",WD_MieWindResult%hlos_error
                  print *,"ENDREALACC"
                END IF

!             else ! SNR_Threshold exceeded
!                ! remark: the SNR_alt_bin number comes directly from the L1B input file 
!                !         without any processing, so the infinite values we see are really
!                !         a L1BP problem, not ours. Even so, it is better to use the
!                !         SetFAdoFull_or_Missing() function to convert reals to txt
!                !         in stead of the real2txt() function combined with to_lowercase()
!                call SetFadoFull_or_Missing(SNR_alt_bin,SNR_alt_bin_txt,error_flag)
!                if (error_flag .ne. no_error) return
!                print *, 'No alt_bin Mie response computed because SNR_Threshold not met.'
!                print *," REALACC(6)"
!                print *, 'SNR_alt_bin, SNR_Threshold = ', &
!                     trim(SNR_alt_bin_txt), SNR_Threshold
!                print *,"ENDREALACC"
!             end if ! SNR_Threshold exceeded

             ! apply SNR threshold profile
             n_threshold_Steps = size(Mie_Algorithm_Params%SNR_Threshold)
             SNR_threshold_to_apply = missing_indicator_real_r8
             alt_obs_from_DEM = &
                  WD_MieWindResult%alt_of_DEM_intersect_from_geoid
             alt_cog_from_geoid = &
                  WD_MieWindResult%alt_vcog_from_geoid 

             !print *,"REALACC(12)"
             !print *,"Starting search for SNR Threshold value: "//&
             !     "alt_obs_from_DEM   = ",alt_obs_from_DEM
             
             do i=1,n_threshold_Steps
                Alt_Low  = Mie_Algorithm_Params%SNR_Threshold(i)%&
                               Altitude_Low*1.e3_r8_ ! convert to [km]
                Alt_High = Mie_Algorithm_Params%SNR_Threshold(i)%&
                               Altitude_High*1.e3_r8_ ! convert to [km]
                Alt_Ref  = Mie_Algorithm_Params%SNR_Threshold(i)%&
                               Altitude_Reference

                !print *,"Alt_Low = ",Alt_Low," Alt_High = ",Alt_High,&
                !        " Alt_Ref = ",Alt_Ref

                ! Geoid referenced thresholds have less priority than
                ! DEM referenced thresholds, so these may only be used
                ! if no DEM threshold was found within this altitude range
                if (missing_real(SNR_threshold_to_apply)) then
                   if ( (alt_cog_from_geoid .ge. Alt_Low) .and. &
                        (alt_cog_from_geoid .lt. Alt_High) .and. &
                        (Alt_Ref .eq. Altitude_Reference_Geoid)  ) then
                      SNR_threshold_to_apply = Mie_Algorithm_Params%&
                                              SNR_Threshold(i)%Threshold_Value
                      !print *,"SNR Threshold match found:"
                      !print *,"Alt_Low, Alt_High = ",Alt_Low,Alt_High
                      !print *,"SNR Threshold = ",SNR_threshold_to_apply,&
                      !     " type: Geoid referenced"
                   end if
                end if

                ! DEM referenced thresholds have higher priority than
                ! Geoid referenced thresholds, so these may replace
                ! a previously found threshold within this altitude range
                if ( (alt_obs_from_DEM .ge. Alt_Low) .and. &
                     (alt_obs_from_DEM .lt. Alt_High) .and. &
                     (Alt_Ref .eq. Altitude_Reference_DEM)  ) then
                   SNR_threshold_to_apply = Mie_Algorithm_Params%&
                                             SNR_Threshold(i)%Threshold_Value
                      !print *,"SNR Threshold match found:"
                      !print *,"Alt_Low, Alt_High = ",Alt_Low,Alt_High
                      !print *,"SNR Threshold = ",SNR_threshold_to_apply,&
                      !     " type: DEM referenced"
                end if
                
             end do
             !print *,"final SNR threshold to be applied: ",&
             !     SNR_threshold_to_apply," SNR = ",SNR_alt_bin
             !print *,"ENDREALACC"

             if ( SNR_alt_bin .lt. SNR_threshold_to_apply) then
                !print *,"SNR threshold test failed! signal too low."
                call ee_bit_set_IntAuc(WD_MieWindResult%flags3,1)
             end if

             WD_MieWindResult%SNR = SNR_alt_bin
             WD_MieWindResult%SNR_threshold_to_apply = SNR_threshold_to_apply

          end if ! do_MieWind_processing

111       continue ! end_of_wind_result_loop
          
          ! step to the next windresult to continue the looping
          WD_MieWindResult => WD_MieWindResult%next_wind_result

       END DO wind_result_loop
    END DO rangegateloop

! debug
!call PrintWorkingData(WorkingData, prefix="testjos", PrintAll=.true.,&
!                      error_flag=error_flag)
!stop 1
    
    ! deallocate / clean-up memory
    deallocate(meas_index_data, & !alt_data_upper,alt_data_lower,&
               spectrometer_count_Mie_alt_bin,spectrometer_count_Mie_int_ref,&
               spacecraft_los_velocity_meas,weights)

    return
    
998 call logmsg(log_error,"ERROR in Process_Mie_Observations: "//&
         "could not convert integer wind_result_id to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Process_Mie_Observations: "//&
         "could not convert integer r to string")
    error_flag = error_programming
    return
    
  end subroutine Process_Mie_Observations
    !  #]

  function calc_rayl_height_assignment(Rangegate, L2B_AuxPar) &
       result(assigned_altitude)
    !  #[
    TYPE(L2B_AuxPar_Type), intent(in)    :: L2B_AuxPar  ! input
    type(RayleighRangeGateType), pointer :: Rangegate
    real(FAdoxy) :: assigned_altitude ! result

    ! local variables
    real(FAdoxy) :: weight_upper, weight_lower
    integer :: height_assignment_method_rayl
    real(FAdoxy) :: beta_m, bin_size, D1, dz_to_dist, inc_angle
    real(FAdoxy) :: k, w_m, z_avg, z_mol, diff_alt, p_hPa
    ! eps is a global constant defined in the top of this module file
    
    height_assignment_method_rayl = &
         L2B_AuxPar%Data%WVM_Params%&
             RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method

    diff_alt=abs(Rangegate%alt_top_from_geoid - Rangegate%alt_bottom_from_geoid)
    if (diff_alt .le. eps) then
       ! The altitudes are the same, which is non-nominal behaviour
       call logmsg(log_science_warn, "WARNING in calc_rayl_height_assignment: "//&
            "top and bottom of Ray range-bin seem to have same altitude - not expected")
       assigned_altitude = missing_indicator_FAdoxy
       return
    end if
    
    select case (height_assignment_method_rayl)
    case(Rayl_HghtAssMeth_UseFixedWeight)
       ! for method: fixed_position
       weight_upper = &
            L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%&
            Rayleigh_Height_Weight_Upper ! = 0.4
       weight_lower = 1.0_FAdoxy - weight_upper ! = 0.6
       
       assigned_altitude = &
            weight_lower * Rangegate%alt_bottom_from_geoid + &
            weight_upper * Rangegate%alt_top_from_geoid
    case(Rayl_HghtAssMeth_Calc_From_P_T, &
         Rayl_HghtAssMeth_Climatological)
       ! for these equations see this paper:
       ! "The performance of Aeolus in heterogeneous atmospheric conditions"
       ! by" X.J. Sun et al, Atmos. Meas. Tech., 7, 2695-2717, 2014
       ! (et al. includes G. J. Marseille)
       
       z_avg =  (Rangegate%alt_bottom_from_geoid + Rangegate%alt_top_from_geoid)/2
       bin_size = Rangegate%alt_top_from_geoid - Rangegate%alt_bottom_from_geoid

       ! note that this function uses the hardcoded laser wevelength from 
       ! aeolusconstants but this is of no concern at all for this calulation
       if ( height_assignment_method_rayl .eq. &
            Rayl_HghtAssMeth_Climatological    ) then
          beta_m = get_ref_mol_scat(z_avg)
       else
          ! use the calculated value based on p,T
          ! note: InitMolScatModule() must be called before using
          ! calc_molecular_extinction. Currently this is done in
          ! InitOpticalProperties, so for now we trust that init will run
          ! before this routine is called
          ! NOTE: input pressure must be converted from Pa to hPa
          if (missing_real(Rangegate%p)) then
             p_hPa = missing_indicator_FAdoxy
          else
             p_hPa = Rangegate%p*1.e-2_r8_
          end if

          ! print *,'z_avg = ', z_avg, &
          !      'p = ', Rangegate%p*1.e-2_r8_, &
          !      'T = ', Rangegate%T
          ! beta_m = get_ref_mol_scat(z_avg)
          ! print *,'case 0: ', beta_m
          ! beta_m = calc_molecular_backscatter(p_hPa, Rangegate%T)
          ! print *,'case 1: ', beta_m
          ! beta_m = calc_molecular_backscatter2(p_hPa, Rangegate%T)
          ! print *,'case 2: ', beta_m
          beta_m = calc_molecular_backscatter3(p_hPa, Rangegate%T)
          ! print *,'case 3: ', beta_m
       end if

       if (missing_real(beta_m))then
          call logmsg(log_science_warn,"beta_m value is missing, so reverting"//&
                   "to fixed weighting in assigned altitude")

          ! revert to the fixed_position method (because p, T are missing)
          weight_upper = &
              L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%&
              Rayleigh_Height_Weight_Upper ! = 0.4
          weight_lower = 1.0_FAdoxy - weight_upper ! = 0.6

          assigned_altitude = &
              weight_lower * Rangegate%alt_bottom_from_geoid + &
              weight_upper * Rangegate%alt_top_from_geoid

          return
       end if
       
       inc_angle = (Rangegate%IncAngle_top + Rangegate%IncAngle_bottom)/2
       dz_to_dist = 1._FAdoxy / sin(pi*(90._FAdoxy-inc_angle)/180._FAdoxy)
       z_mol = 8000.0_FAdoxy

       ! note: this constant dz_to_dist takes incidence angle into account.
       !       this is never mentioned in the article by Sun et al. but
       !       must be added, otherwise I cannot reproduce their results!!!
       k = dz_to_dist * 16 * pi * z_mol / 3
       D1 = -beta_m * exp(-k*beta_m) * (1-k*beta_m) / z_mol
       w_m = beta_m * exp(-k*beta_m)
       assigned_altitude = z_avg + D1*bin_size**2/(12*w_m)
    case default
       call logmsg(log_science_warn, &
                   "Unknown Rayleigh height assignment method! "//&
                   "Assuming mid of Rayleigh rangebin...")
       assigned_altitude = (Rangegate%alt_bottom_from_geoid + &
                            Rangegate%alt_top_from_geoid       )/2
    end select
    
  end function calc_rayl_height_assignment
    !  #]  
  function calc_mie_height_assignment(Rangegate, L2B_AuxPar) &
       result(assigned_altitude)
    !  #[
    TYPE(L2B_AuxPar_Type), intent(in)    :: L2B_AuxPar  ! input
    type(MieRangeGateType), pointer :: Rangegate
    real(FAdoxy) :: assigned_altitude ! result

    ! local variables
    real(FAdoxy) :: weight_upper, weight_lower, diff_alt
    integer :: height_assignment_method_mie
    ! eps is a global constant defined in the top of this module file

    height_assignment_method_mie = &
         L2B_AuxPar%Data%WVM_Params%&
             Mie_Algorithm_Params%Mie_Height_Assignment_Method

    diff_alt=abs(Rangegate%alt_top_from_geoid - Rangegate%alt_bottom_from_geoid)
    if (diff_alt .le. eps) then
       ! The altitudes are the same, which is non-nominal behaviour
       call logmsg(log_science_warn, "WARNING in calc_mie_height_assignment: "//&
            "top and bottom of Mie range-bin seem to have same altitude - not expected")
       assigned_altitude = missing_indicator_FAdoxy
       return
    end if

    select case (height_assignment_method_mie)
    case(Mie_HghtAss_Meth_UseFixedWeight)
       ! for method: fixed_position
       weight_upper = &
            L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%&
            Mie_Height_Weight_Upper ! = 0.5
       weight_lower = 1.0_FAdoxy - weight_upper ! = 0.5
       
       assigned_altitude = &
            weight_lower * Rangegate%alt_bottom_from_geoid + &
            weight_upper * Rangegate%alt_top_from_geoid
    case default
       call logmsg(log_science_warn, &
                   "Unknown Mie height assignment method! "//&
                   "Assuming mid of Mie rangebin...")
       assigned_altitude = (Rangegate%alt_bottom_from_geoid + &
                            Rangegate%alt_top_from_geoid       )/2
    end select
    
  end function calc_mie_height_assignment
    !  #]  
  subroutine determine_vcog(WorkingData, L2B_AuxPar, error_flag)
    !  #[  to be refined later (this is just a first try)
    !
    ! determine the vertical centre-of-gravity
    !
    ! try to determine whether most of the photons came from
    ! the top or bottom region of this layer, using the extinction
    ! value for this layer.
    ! ==> high extinction: most photons came from the upper part of the layer
    ! ==> low extinction:  photons came from the complete layer,
    !     center of gravity depends on the backscatter profile
    !     (do we have a way to estimate it ? maybe look at surrounding layers?)

    ! for now:
    ! this sets the vcog altitudes halfway in the range-bins.
    ! which is used to determine the altitudes for the NWP preprocessing

    ! TODO: once we have a reliable extinction for this obs.
    !       use this to get a more precise cog value
    ! TODO: pay attention to Rayleigh_Height_Assignm_Method from
    !       AUX_PAR_2B
    ! TODO: pay attention to Mie_Height_Assignment_Method 
    !       from AUX_PAR_2B

    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    TYPE(L2B_AuxPar_Type), intent(in)    :: L2B_AuxPar  ! input
    integer,               intent(out)   :: error_flag  ! output

    ! local variables
    integer :: i_meas, i_rangegate
    real(FAdoxy) :: rayl_height_weight_upper, rayl_height_weight_lower
    real(FAdoxy) :: mie_height_weight_upper, mie_height_weight_lower
    real(FAdoxy) :: assigned_altitude_rayl, assigned_altitude_mie
    type(RayleighRangeGateType), pointer :: WD_Rayl_Rangegate
    type(MieRangeGateType),      pointer :: WD_Mie_Rangegate
    
    error_flag = no_error
    measloop: DO i_meas = 1,size(WorkingData%Meas_Level_Data)
    
       rangegateloop: DO i_rangegate=1, N_range_gates
          !  #[ vcog calculation for Rayleigh bins
          WD_Rayl_Rangegate => WorkingData%Meas_Level_Data(i_meas)%&
                                   RayleighMeas%Rangegate(i_rangegate)

          assigned_altitude_rayl = calc_rayl_height_assignment(WD_Rayl_Rangegate, L2B_AuxPar)

          if (.not. missing_real(assigned_altitude_rayl)) then
             rayl_height_weight_lower = &
                  (WD_Rayl_Rangegate%alt_top_from_geoid-assigned_altitude_rayl)/&
                  (WD_Rayl_Rangegate%alt_top_from_geoid-WD_Rayl_Rangegate%alt_bottom_from_geoid) ! = 0.6
          else
             ! this only happens for invalud rangebins in A2D data
             ! where top and bottom altitude have the same value
             rayl_height_weight_lower = 1.0_FAdoxy
          end if
          
          rayl_height_weight_upper = &
               1.0_FAdoxy - rayl_height_weight_lower ! = 0.4
          
          WD_Rayl_Rangegate%alt_vcog_from_geoid = &
             rayl_height_weight_lower*WD_Rayl_Rangegate%alt_bottom_from_geoid+&
             rayl_height_weight_upper*WD_Rayl_Rangegate%alt_top_from_geoid
          
          WD_Rayl_Rangegate%satrange_vcog = &
               rayl_height_weight_lower*WD_Rayl_Rangegate%SatRange_bottom+&
               rayl_height_weight_upper*WD_Rayl_Rangegate%SatRange_top

          WD_Rayl_Rangegate%IncAngle_vcog = &
               rayl_height_weight_lower*WD_Rayl_Rangegate%IncAngle_bottom+&
               rayl_height_weight_upper*WD_Rayl_Rangegate%IncAngle_top
          !  #]
          !  #[ vcog calculation for Mie bins
          WD_Mie_Rangegate => WorkingData%Meas_Level_Data(i_meas)%&
                                   MieMeas%Rangegate(i_rangegate)

          assigned_altitude_mie  = calc_mie_height_assignment(WD_Mie_Rangegate, L2B_AuxPar)

          if (.not. missing_real(assigned_altitude_mie)) then
             mie_height_weight_lower = &
                  (WD_Mie_Rangegate%alt_top_from_geoid-assigned_altitude_mie)/&
                  (WD_Mie_Rangegate%alt_top_from_geoid-WD_Mie_Rangegate%alt_bottom_from_geoid) ! = 0.5
          else
             ! this only happens for invalud rangebins in A2D data
             ! where top and bottom altitude have the same value
             mie_height_weight_lower = 1.0_FAdoxy
          end if
          
          mie_height_weight_upper = &
               1.0_FAdoxy - mie_height_weight_lower ! = 0.5
          
          WD_Mie_Rangegate%alt_vcog_from_geoid = &
               mie_height_weight_lower*WD_Mie_Rangegate%alt_bottom_from_geoid+&
               mie_height_weight_upper*WD_Mie_Rangegate%alt_top_from_geoid

          WD_Mie_Rangegate%satrange_vcog = &
               mie_height_weight_lower*WD_Mie_Rangegate%SatRange_bottom+&
               mie_height_weight_upper*WD_Mie_Rangegate%SatRange_top

          WD_Mie_Rangegate%IncAngle_vcog = &
               mie_height_weight_lower*WD_Mie_Rangegate%IncAngle_bottom+&
               mie_height_weight_upper*WD_Mie_Rangegate%IncAngle_top
          !  #]
       END DO rangegateloop
    END DO measloop

  end subroutine determine_vcog
    !  #]
  subroutine calc_rayl_ground_corr_velocity(WD_Meas_Level_Data, ZWC_Params,&
                      rayleigh_ground_corr_velocity, error_flag, &
                      debug_prints)
    !  #[ Rayleigh ground correction handling:
    TYPE(Meas_Level_Data_Type), intent(in) :: WD_Meas_Level_Data ! input
    TYPE(ZWC_Params_Type),      intent(in) :: ZWC_Params         ! input
    real(r8_), intent(out) :: rayleigh_ground_corr_velocity ! result
    integer,   intent(out) :: error_flag  ! output
    logical, optional :: debug_prints
    
    ! local variables
    real(r8_) :: L1B_Rayl_ground_corr_velocity
    real(r8_) :: HBE_Rayl_grnd_corr_vel
    real(r8_) :: L1B_Mie_ground_corr_velocity
    real(r8_) :: HBE_Mie_grnd_corr_vel
    character(len=maxlen_FAdoxy_full) :: value_FAdoxy
    logical :: do_debug_prints
    
    ! POSSIBLE TODO: 
    ! add additional algorithm variants, similar to the ones we have now,
    ! which use a (weighted?) average over the current selection
    ! of measurements, in stead of the CoG value
    ! using these counters:
    ! L1B_brc  = WorkingData%MieMeas(m)%Which_L1B_BRC
    ! L1B_meas = WorkingData%MieMeas(m)%Which_L1B_Meas_within_this_BRC

    do_debug_prints = .true.
    if (present(debug_prints)) do_debug_prints = debug_prints
    
    rayleigh_ground_corr_velocity = missing_indicator_real_r8
    select case (ZWC_Params%ZWC_scheme_Rayleigh)
    case(ZWC_scheme_use_total_L1B_corr)
       !  #[
       ! this is the default: just use whatever the L1BP did
       if (do_debug_prints) then
          call logmsg(log_debug,"using ZWC_scheme_Rayleigh: "//&
               "ZWC_scheme_use_total_L1B_corr")
       end if
       rayleigh_ground_corr_velocity = &
            WD_Meas_Level_Data%copied_BRC_Level_Data%&
            Rayl_ch_tot_zero_wind_corr

       ! test prints
       if (do_debug_prints) then
          call SetFAdoFull_or_Missing(rayleigh_ground_corr_velocity,&
               value_FAdoxy,error_flag)
          call logmsg(log_debug,"ZWC input: Rayl_ch_tot_zero_wind_corr = "//&
               trim(value_FAdoxy),realacc_precision=12)
       end if
       !  #]
    case(ZWC_scheme_copy_L1B_settings)
       !  #[

       ! the idea was to redo the L1B calculation
       ! but since this is identical to ZWC_scheme_use_total_L1B_corr
       ! (assuming the L1BP has no bugs) it is not yet implemented.
       call logmsg(log_error,"Not yet implemented case for "//&
            "Rayleigh ZWC calculation: ZWC_scheme_copy_L1B_settings")
       error_flag = error_reading_file
       return
       ! The L1B elements to be used here are:
       ! L1B%GWD_ADS%Rayleigh_ground_corr_velocity
       ! L1B%GWD_ADS%Mie_ground_corr_velocity
       ! L1B%GWD_ADS%HBE_Rayl_grnd_corr_vel
       ! L1B%GWD_ADS%HBE_Mie_grnd_corr_vel
       ! L1B%GWD_ADS%Rayleigh_grnd_corr_wght_factor
       ! (Note that the next four where only added in L1B file version 5.00
       !  and since none of our testsuite L1B files are of this type, we
       !  cannot yet test this case)
       ! L1B%GWD_ADS%Rayl_Harmonic_Corr_Factor
       ! L1B%GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor
       ! L1B%GWD_ADS%Rayl_Corr_With_MH_Wght_Factor
       ! L1B%GWD_ADS%Mie_Rayl_Correction_Offset

       !  #]
    case(ZWC_scheme_use_L2B_settings)
       !  #[
       ! do the calculation again, using the weights as defined
       ! in our own L2B AuxPar file
       if (do_debug_prints) then
          call logmsg(log_debug,"using ZWC_scheme_Rayleigh: "//&
               "ZWC_scheme_use_L2B_settings")
       end if
       
       L1B_Rayl_ground_corr_velocity = &
            WD_Meas_Level_Data%copied_BRC_Level_Data%&
            Rayleigh_ground_corr_velocity
       HBE_Rayl_grnd_corr_vel        = &
            WD_Meas_Level_Data%copied_BRC_Level_Data%&
            HBE_Rayl_grnd_corr_vel
       L1B_Mie_ground_corr_velocity      = &
            WD_Meas_Level_Data%copied_BRC_Level_Data%&
            Mie_ground_corr_velocity
       HBE_Mie_grnd_corr_vel         = &
            WD_Meas_Level_Data%copied_BRC_Level_Data%&
            HBE_Mie_grnd_corr_vel

       if (.not.(missing_real(L1B_Rayl_ground_corr_velocity)         .or. &
            missing_real(ZWC_Params%rayleigh_ground_corr_weighting)  .or. &
            missing_real(HBE_Rayl_grnd_corr_vel)                     .or. &
            missing_real(ZWC_Params%rayl_HBE_ground_corr_weighting)  .or. &
            missing_real(L1B_Mie_ground_corr_velocity)               .or. &
            missing_real(ZWC_Params%mie_rayl_ground_corr_weighting)  .or. &
            missing_real(HBE_Mie_grnd_corr_vel)                      .or. &
            missing_real(ZWC_Params%mie_rayl_HBE_ground_corr_wghtng) .or. &
            missing_real(ZWC_Params%mie_rayl_ground_corr_offset)        ) ) then
          rayleigh_ground_corr_velocity = &
               L1B_Rayl_ground_corr_velocity*&
               ZWC_Params%rayleigh_ground_corr_weighting + &
               HBE_Rayl_grnd_corr_vel*&
               ZWC_Params%rayl_HBE_ground_corr_weighting + &
               L1B_Mie_ground_corr_velocity*&
               ZWC_Params%mie_rayl_ground_corr_weighting + &
               HBE_Mie_grnd_corr_vel*&
               ZWC_Params%mie_rayl_HBE_ground_corr_wghtng + &
               ZWC_Params%mie_rayl_ground_corr_offset

          if (do_debug_prints) then
             ! test prints
             call SetFAdoFull_or_Missing(&
                  L1B_Rayl_ground_corr_velocity,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: Rayleigh_ground_corr_velocity   = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(&
                  ZWC_Params%rayleigh_ground_corr_weighting,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: rayleigh_ground_corr_weighting  = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(HBE_Rayl_grnd_corr_vel,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: HBE_Rayl_grnd_corr_vel          = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(&
                  ZWC_Params%rayl_HBE_ground_corr_weighting,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: rayl_HBE_ground_corr_weighting  = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(L1B_Mie_ground_corr_velocity,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: Mie_ground_corr_velocity        = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(&
                  ZWC_Params%mie_rayl_ground_corr_weighting,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: mie_rayl_ground_corr_weighting  = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(HBE_Mie_grnd_corr_vel,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: HBE_Mie_grnd_corr_vel           = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(&
                  ZWC_Params%mie_rayl_HBE_ground_corr_wghtng,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: mie_rayl_HBE_ground_corr_wghtng = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(&
                  ZWC_Params%mie_rayl_ground_corr_offset,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug,&
                  "ZWC input: mie_rayl_ground_corr_offset     = "//&
                  trim(value_FAdoxy),realacc_precision=12)
          end if
          
          ! L1B%GWD_ADS%Rayleigh_ground_corr_velocity:
          ! This is the ground velocity detected for the current
          ! observation, or if no ground was detected for
          ! any measurement it is the value from the last observation
          ! that did have a ground echo. (or if in the current 
          ! L1B file no previous ground echos have been detected
          ! the number is imported from the ZWC input file to the L1BP)
          ! L1B%GWD_ADS%HBE_Rayl_grnd_corr_vel:
          ! this is the result of the HBE calculation from the L1BP
          ! based on processing of previous orbits of data
       end if
       !  #]
    case default
       !  #[
       ! this point should never be reached, so issue an error and quit
       call logmsg(log_error,"undefined case for Rayleigh ZWC calculation !!!")
       error_flag = error_programming
       return
       !  #]
    end select

    if (do_debug_prints) then
       call SetFAdoFull_or_Missing(rayleigh_ground_corr_velocity,&
                                   value_FAdoxy,error_flag)
       call logmsg(log_debug,&
            "calculated ZWC value: rayleigh_ground_corr_velocity = "//&
            trim(value_FAdoxy),realacc_precision=12)
    end if
    
  end subroutine calc_rayl_ground_corr_velocity
    !  #]
  subroutine calc_mie_ground_corr_velocity(WD_Meas_Level_Data, ZWC_Params,&
                      mie_ground_corr_velocity, error_flag, &
                      debug_prints)
    !  #[ Mie ground correction handling:
    TYPE(Meas_Level_Data_Type), intent(inout) :: WD_Meas_Level_Data ! modified
    TYPE(ZWC_Params_Type),      intent(in)    :: ZWC_Params  ! input
    real(r8_), intent(out) :: mie_ground_corr_velocity ! result
    integer,   intent(out) :: error_flag  ! output
    logical, optional :: debug_prints
    
    ! local variables
    real(r8_) :: L1B_Mie_ground_corr_velocity
    real(r8_) :: L1B_HBE_Mie_grnd_corr_vel
    character(len=maxlen_FAdoxy_full) :: value_FAdoxy
    logical :: do_debug_prints

    do_debug_prints = .true.
    if (present(debug_prints)) do_debug_prints = debug_prints

    mie_ground_corr_velocity = missing_indicator_real_r8
    select case (ZWC_Params%ZWC_scheme_Mie)
    case(ZWC_scheme_use_total_L1B_corr)
       !  #[
       ! this is the default: just use whatever the L1BP did
       if (do_debug_prints) then
          call logmsg(log_debug,&
                      "using ZWC_scheme_Mie: ZWC_scheme_use_total_L1B_corr")
       end if
       ! for now, take the simple approach to use the ZWC results
       ! defined by the first measurement from the group
       mie_ground_corr_velocity = &
            WD_Meas_Level_Data%copied_BRC_level_data%&
            Mie_ch_tot_zero_wind_corr

       ! TODO: change this to use an average over the current selection
       !       of measurements

       ! test prints
       if (do_debug_prints) then
          call SetFAdoFull_or_Missing(mie_ground_corr_velocity,&
                                      value_FAdoxy,error_flag)
          call logmsg(log_debug,"ZWC input: Mie_ch_tot_zero_wind_corr = "//&
                                trim(value_FAdoxy),realacc_precision=12)
       end if
       !  #]
    case(ZWC_scheme_copy_L1B_settings)
       !  #[
       ! the idea was to redo the L1B calculation
       ! but since this is identical to ZWC_scheme_use_total_L1B_corr
       ! (assuming the L1BP has no bugs) it is not yet implemented.
       call logmsg(log_error,"Not yet implemented case for Mie ZWC calculation: "//&
                             "ZWC_scheme_copy_L1B_settings")
       error_flag = error_reading_file
       return
       ! The L1B elements to be used here are:
       ! L1B%GWD_ADS%Mie_grnd_corr_wght_factor
       ! L1B%GWD_ADS%HBE_Mie_grnd_corr_vel
       ! L1B%GWD_ADS%Mie_ground_corr_velocity
       ! (Note that the next one was only added in L1B file version 5.00
       !  and since none of our testsuite L1B files are of this type, we
       !  cannot yet test this case)
       ! L1B%GWD_ADS%Mie_Harmonic_Corr_Factor
       !
       ! These are all available now as fields in:
       ! WorkingData%Meas_Level_Data(1)%copied_BRC_level_data
       !
       !  #]
    case(ZWC_scheme_use_L2B_settings)
       !  #[
       ! do the calculation again, using the weights as defined
       ! in our own L2B AuxPar file
       if (do_debug_prints) then
          call logmsg(log_debug,&
               "using ZWC_scheme_Mie: ZWC_scheme_use_L2B_settings")
       end if
       
       ! for now, take the simple approach to use the ZWC results
       ! defined by the first measurement from the L1B file
       L1B_Mie_ground_corr_velocity = &
            WD_Meas_Level_Data%copied_BRC_level_data%&
            Mie_ground_corr_velocity
       L1B_HBE_Mie_grnd_corr_vel = &
            WD_Meas_Level_Data%copied_BRC_level_data%&
            HBE_Mie_grnd_corr_vel

       if ( .not. missing_real(L1B_Mie_ground_corr_velocity) .and. &
            .not. missing_real(ZWC_Params%mie_ground_corr_weighting) .and. &
            .not. missing_real(L1B_HBE_Mie_grnd_corr_vel)    .and. &
            .not. missing_real(ZWC_Params%mie_HBE_ground_corr_weighting) ) then
          mie_ground_corr_velocity = &
               L1B_Mie_ground_corr_velocity*&
               ZWC_Params%mie_ground_corr_weighting + &
               L1B_HBE_Mie_grnd_corr_vel*&
               ZWC_Params%mie_HBE_ground_corr_weighting

          if (do_debug_prints) then
             ! test prints
             call SetFAdoFull_or_Missing(L1B_Mie_ground_corr_velocity,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug, &
                  "ZWC input: mie_ground_corr_velfactor    = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(ZWC_Params%mie_ground_corr_weighting,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug, &
                  "ZWC input: mie_ground_corr_weighting    = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing(L1B_HBE_Mie_grnd_corr_vel,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug, &
                  "ZWC input: mie_HBE_ground_corr_velocity = "//&
                  trim(value_FAdoxy),realacc_precision=12)
             call SetFAdoFull_or_Missing( &
                  ZWC_Params%mie_HBE_ground_corr_weighting,&
                  value_FAdoxy,error_flag)
             call logmsg(log_debug, &
                  "ZWC input: mie_HBE_ground_corr_weighting = "//&
                  trim(value_FAdoxy),realacc_precision=12)
          end if
          
          ! L1B%GWD_ADS%Mie_ground_corr_velocity:
          ! This is the ground velocity detected for the current
          ! observation, of if no ground was detected for
          ! any measurement it is the value from the last observation
          ! that did have a ground echo. (or if in the current 
          ! L1B file no previous ground echos have been detected
          ! the number is imported from the ZWC input file to the L1BP)
          ! L1B%GWD_ADS%HBE_Mie_grnd_corr_vel:
          ! this is the result of the HBE calculation from the L1BP
          ! based on processing of previous orbits of data
       end if
       !  #]
    case default
       !  #[
       ! this point should never be reached, so issue an error and quit
       call logmsg(log_error,"undefined case for Mie ZWC calculation !!!")
       error_flag = error_programming
       return
       !  #]
    end select

    if (do_debug_prints) then
       call SetFAdoFull_or_Missing(mie_ground_corr_velocity,&
                                   value_FAdoxy,error_flag)
       call logmsg(log_debug, &
            "calculated ZWC value: mie_ground_corr_velocity = "//&
            trim(value_FAdoxy),realacc_precision=12)
    end if

  end subroutine calc_mie_ground_corr_velocity
    !  #]
  !-------------------------------------------------
end module HLOS_retrieval
