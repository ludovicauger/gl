module adm_bufr_descr_codes
  !  #[ documentation
  !
  ! - this module lists all BUFR descriptor codes used by the ADM-Aeolus
  !   software, and defines them as parameters to provide access
  !   to them using symbolic names. 
  !   This makes it much easier to adapt the software when for 
  !   example descriptor id's get a different value
  !   (could this happen during the official WMO approval of the template?)
  !    and makes the code much easier to read.
  !   It also prevents hardcoding these descriptor values in multiple
  !   places (encoding and decoding), which is always good to enforce
  !   consistency in the code.
  !
  ! Created by J. de Kloe, KNMI
  !
  ! Modifications:
  !   05-Feb-2009 J. de Kloe initial version, inspired on the 
  !                          EcmwfBufrMod/KnmiBufrMod/WmoBufrMod modules
  !                          used in the scatterometer software at KNMI 
  !   19-Mar-2009 J. de Kloe added a few more descriptors
  !   01-Apr-2009 J. de Kloe add function get_replication_factor()
  !   23-Apr-2009 J. de Kloe small interface change to adapt to 64-bit linux
  !   10-Aug-2009 J. de Kloe add some items needed by L2BC_ee2bufr
  !   27-May-2010 B.Krzeminski   Additional parameters for L2BP v01.50
  !
  !  #]
  !  #[ modules used
  ! why is parkind1 not needed here?
  !USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  use numerics, only: i4_
  !  #]
  implicit none
  !---------------------------------------------
  !  #[ table B descriptors
  !---------------------------------------------
  ! general descriptors
  !                     1234567890123456789012345678901
  integer, parameter :: DD_satellite_identifier         = 001007 ! SATELLITE IDENTIFIER [CODE TABLE 001007]
  integer, parameter :: DD_id_of_originating_center     = 001033 ! IDENTIFICATION OF ORIGINATING/GENERATING CENTRE [CODE TABLE 001033]
  integer, parameter :: DD_id_of_originating_subcenter  = 001034 ! IDENTIFICATION OF ORIGINATING/GENERATING SUB-CENTRE [CODE TABLE 001034]
  integer, parameter :: DD_satellite_instruments        = 002019 ! SATELLITE INSTRUMENTS [CODE TABLE 002019]
  integer, parameter :: DD_year                         = 004001 ! YEAR
  integer, parameter :: DD_month                        = 004002 ! MONTH
  integer, parameter :: DD_day                          = 004003 ! DAY
  integer, parameter :: DD_hour                         = 004004 ! HOUR
  integer, parameter :: DD_minute                       = 004005 ! MINUTE
  integer, parameter :: DD_seconds_within_a_minute      = 004007 ! SECONDS WITHIN A MINUTE (MICROSECOND ACCURACY) [SECOND]
  integer, parameter :: DD_latitude_high_accuracy       = 005001 ! LATITUDE (HIGH ACCURACY) [DEGREE]
  integer, parameter :: DD_bearing_or_azimuth           = 005021 ! BEARING OR AZIMUTH [DEGREE TRUE]
  integer, parameter :: DD_longitude_high_accuracy      = 006001 ! LONGITUDE (HIGH ACCURACY) [DEGREE]
  integer, parameter :: DD_pressure                     = 007004 ! PRESSURE [PA]
  integer, parameter :: DD_elevation                    = 007021 ! ELEVATION (SEE NOTE 2) [DEGREE]
  integer, parameter :: DD_time_significance            = 008021 ! TIME SIGNIFICANCE [CODE TABLE 008021]
  integer, parameter :: DD_first_order_statistics       = 008023 ! FIRST ORDER STATISTICS [CODE TABLE 008023]
  integer, parameter :: DD_sun_glint_indicator          = 008065 ! (CBS) SUN-GLINT INDICATOR [CODE TABLE 008065]
  integer, parameter :: DD_temperature                  = 012001 ! TEMPERATURE/DRY-BULB TEMPERATURE [K]

  ! ADM related descriptors
  integer, parameter :: ADM_receiver_channel            = 017001 ! ADM RECEIVER CHANNEL [CODE TABLE 017001]
  integer, parameter :: ADM_data_section                = 017002 ! ADM DATA SECTION TYPE WHICH FOLLOWS [CODE TABLE 017002]
  integer, parameter :: ADM_height_bin_index            = 017003 ! ADM HEIGHT BIN INDEX [NUMERIC]
  integer, parameter :: ADM_measurement_index           = 017004 ! ADM MEASUREMENT INDEX [NUMERIC]
  integer, parameter :: ADM_instrum_target_pos_signific = 017005 ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  integer, parameter :: ADM_geod_separation             = 017006 ! GEOID SEPARATION [M]
  integer, parameter :: ADM_height_bin_altitude         = 017010 ! ADM HEIGHT BIN ALTITUDE [M]
  integer, parameter :: ADM_backscatter_high_accuracy   = 017020 ! BACKSCATTER (HIGH ACCURACY) [dB]
  integer, parameter :: ADM_SNR_high_accuracy           = 017021 ! SIGNAL TO NOISE RATIO (HIGH ACCURACY) [dB]
  integer, parameter :: ADM_LOS_ground_corr_velocity    = 017030 ! ADM LOS GROUND CORRECTION VELOCITY [M/S]
  integer, parameter :: ADM_LOS_ground_corr_wght_factor = 017031 ! ADM LOS GROUND CORRECTION WEIGHTING FACTOR [NUMERIC]
  integer, parameter :: ADM_bin_integration_time        = 017040 ! ADM BIN INTEGRATION TIME [NUMERIC]
  !                     1234567890123456789012345678901
  integer, parameter :: ADM_background_integration_time = 017041 ! ADM BACKGROUND INTEGRATION TIME [NUMERIC]
  integer, parameter :: ADM_bin_integration_length      = 017042 ! ADM BIN INTEGRATION LENGTH [METER]
  integer, parameter :: ADM_useful_signal_quality_flag  = 017050 ! ADM USEFUL SIGNAL QUALITY FLAG [FLAG TABLE 017050]
  integer, parameter :: ADM_useful_signal               = 017051 ! ADM USEFUL SIGNAL [NUMERIC]
  integer, parameter :: ADM_bin_quality_flag            = 017060 ! ADM BIN QUALITY FLAG [FLAG TABLE 017060]
  integer, parameter :: ADM_los_velocity                = 017062 ! ADM LOS VELOCITY [M/S]
  integer, parameter :: ADM_los_velocity_error          = 017063 ! ADM LOS VELOCITY ERROR [M/S]
  integer, parameter :: ADM_product_name                = 017100 ! PRODUCT NAME [CCITTIA5]
  integer, parameter :: ADM_wind_velocity               = 017122 ! ADM WIND VELOCITY [CM/S]
  integer, parameter :: ADM_wind_velocity_error         = 017123 ! ADM WIND VELOCITY ERROR [CM/S]
  integer, parameter :: ADM_wind_validity_code          = 017124 ! ADM WIND VALIDITY CODE [CODE TABLE]
  integer, parameter :: ADM_deriv_wind_to_pressure      = 017130 ! DERIVATIVE WIND TO PRESSURE [MICROM/S/PA]=[10-2CM/S/hPA]
  integer, parameter :: ADM_deriv_wind_to_temperature   = 017131 ! DERIVATIVE WIND TO TEMPERATURE [CM/S/K]
  integer, parameter :: ADM_deriv_wind_to_backscatter   = 017132 ! DERIVATIVE WIND TO BACKSCATTER [CM/S]
  integer, parameter :: ADM_L2B_bin_classification_flag = 017145 ! ADM L2B BIN CLASSIFICATION FLAG [FLAG TABLE]
  integer, parameter :: ADM_L2B_background_flag         = 017149 ! ADM L2B BACKGROUND FLAG [FLAG TABLE]

! these are used for the calibration and characterization data
  integer, parameter :: ADM_laser_wavelength            = 017200 ! LASER WAVELENGTH [NANO METER]
  integer, parameter :: ADM_error_quantifier            = 017201 ! ADM ERROR QUANTIFIER [NUMERIC]
  integer, parameter :: ADM_tripod_correction           = 017202 ! ADM TRIPOD CORRECTION [NUMERIC]
  integer, parameter :: ADM_calibration_validity_code   = 017203 ! ADM CALIBRATION VALIDITY CODE [CODE TABLE]
  integer, parameter :: ADM_frequency_validity_code     = 017204 ! ADM FREQUENCY VALIDITY CODE [CODE TABLE]
  integer, parameter :: ADM_sat_channel_freq_offset     = 017205 ! SATELLITE CHANNEL FREQUENCY OFFSET [GHz]
  integer, parameter :: ADM_meas_response               = 017206 ! ADM MEASUREMENT RESPONSE [NUMERIC]
  integer, parameter :: ADM_meas_response_error         = 017207 ! ADM MEASUREMENT RESPONSE ERROR [NUMERIC]
  integer, parameter :: ADM_ref_pulse_response          = 017208 ! ADM REFERENCE PULSE RESPONSE [NUMERIC]
  integer, parameter :: ADM_ref_pulse_response_error    = 017209 ! ADM REFERENCE PULSE RESPONSE ERROR [NUMERIC]

  integer, parameter :: ADM_meas_response_slope         = 017218 ! ADM MEASUREMENT RESPONSE SLOPE [NUMERIC]
  integer, parameter :: ADM_meas_response_intercept     = 017219 ! ADM MEASUREMENT RESPONSE INTERCEPT [NUMERIC]
  integer, parameter :: ADM_meas_response_stddev        = 017220 ! ADM MEASUREMENT RESPONSE STDDEV [NUMERIC]
  integer, parameter :: ADM_ref_pulse_response_slope    = 017221 ! ADM REFERENCE PULSE RESPONSE SLOPE [NUMERIC]
  integer, parameter :: ADM_ref_pulse_response_intercpt = 017222 ! ADM REFERENCE PULSE RESPONSE INTERCEPT [NUMERIC]
  integer, parameter :: ADM_ref_pulse_response_stddev   = 017223 ! ADM REFERENCE PULSE RESPONSE STDDEV [NUMERIC]
  integer, parameter :: ADM_meas_calibration_flag       = 017224 ! ADM MEASUREMENT CALIBRATION FLAG [FLAG TABLE]
  integer, parameter :: ADM_ref_pulse_calibration_flag  = 017225 ! ADM REFERENCE PULSE CALIBRATION FLAG [FLAG TABLE]
  !                     1234567890123456789012345678901
  integer, parameter :: ADM_reference_pulses            = 017226 ! REFERENCE PULSES [NUMERIC]
  integer, parameter :: ADM_spectrometer_counts         = 017227 ! SPECTROMETER COUNTS [NUMERIC]
  integer, parameter :: ADM_sat_range_of_height_bin     = 017228 ! ADM SATELLITE RANGE OF HEIGHT BIN [M]
  integer, parameter :: ADM_mie_snr                     = 017229 ! ADM MIE SIGNAL TO NOISE RATIO [NUMERIC]
  integer, parameter :: ADM_ref_pulse_quality_count     = 017230 ! ADM REFERENCE PULSE QUALITY COUNT [NUMERIC]
  integer, parameter :: ADM_meas_quality_count          = 017231 ! ADM MEASUREMENT QUALITY COUNT [NUMERIC]
  integer, parameter :: ADM_average_laser_freq_offset   = 017232 ! ADM AVERAGE LASER FREQUENCY OFFSET [Hz]
  integer, parameter :: ADM_average_uv_energy           = 017233 ! ADM AVERAGE UV ENERGY [J]
  integer, parameter :: ADM_mean_emitted_freq           = 017236 ! ADM MEAN EMITTED FREQUENCY [Hz]
  integer, parameter :: ADM_invalid_mie_peak_count      = 017238 ! ADM INVALID MIE PEAK COUNT [NUMERIC]
!  integer, parameter :: ADM_ = 

  integer, parameter ::  Delayed_Descr_Repl_Factor      = 031001 ! delayed descriptor replication factor

  !  #]
  !---------------------------------------------
  !  #[ table D descriptors
  !---------------------------------------------

  integer, parameter :: DD_D_date_YYYYMMDD = 301011 ! date
  ! this defines the sequence:
  ! 004001 ! year
  ! 004002 ! month
  ! 004003 ! day  

  integer, parameter :: DD_D_time_HHMM = 301012 ! time
  ! this defines the sequence:
  ! 004004 ! hour
  ! 004005 ! minute
  
  integer, parameter :: ADM_D_geolocation = 331001 ! geolocation
  ! this defines the sequence: 331004, 017010, 005021, 007021, 008065
  ! or expanded: 
  ! 207001 = modifier
  ! 005001 = LATITUDE (HIGH ACCURACY)  [DEGREE]
  ! 006001 = LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = end of modifier
  ! 017010 = ADM HEIGHT BIN ALTITUDE   [M]
  ! 017228 = ADM SATELLITE RANGE OF HEIGHT BIN [M]
  ! 005021 = BEARING OR AZIMUTH        [DEGREE TRUE]
  ! 007021 = ELEVATION (SEE NOTE 2)    [DEGREE]
  ! 008065 = (CBS) SUN-GLINT INDICATOR [CODE TABLE 008065]

  integer, parameter :: ADM_D_wind_result = 331002 !
  ! this defines the sequence: 
  ! 017060 = ADM_bin_quality_flag [FLAG TABLE 017060]
  ! 017062 = ADM_los_velocity     [M/S]

  integer, parameter :: ADM_D_geoloc_of_height_bin = 331003
  ! this defines the sequence: 
  ! 017005 = ADM_instrum_target_pos_signific ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  ! 207001 = change scale
  ! 005001 = DD_latitude_high_accuracy       ! LATITUDE (HIGH ACCURACY) [DEGREE]
  ! 006001 = DD_longitude_high_accuracy      ! LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = cancel change scale
  ! 017005 = ADM_instrum_target_pos_signific ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  ! 207001 = change scale
  ! 005001 = DD_latitude_high_accuracy       ! LATITUDE (HIGH ACCURACY) [DEGREE]
  ! 006001 = DD_longitude_high_accuracy      ! LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = cancel change scale
  ! 017005 = ADM_instrum_target_pos_signific ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  ! 017010 = ADM_height_bin_altitude         ! ADM HEIGHT BIN ALTITUDE [M]
  ! 017005 = ADM_instrum_target_pos_signific ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  ! 017010 = ADM_height_bin_altitude         ! ADM HEIGHT BIN ALTITUDE [M]
  ! 017005 = ADM_instrum_target_pos_signific ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
  ! 207001 = change scale
  ! 005001 = DD_latitude_high_accuracy       ! LATITUDE (HIGH ACCURACY) [DEGREE]
  ! 006001 = DD_longitude_high_accuracy      ! LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = cancel change scale
  ! 017010 = ADM_height_bin_altitude         ! ADM HEIGHT BIN ALTITUDE [M]
  ! 005021 = DD_bearing_or_azimuth           ! BEARING OR AZIMUTH [DEGREE TRUE]

  integer, parameter :: ADM_D_geolocation_latlon = 331004 
  ! this defines the sequence: 
  ! 207001 = modifier: increase scale, ref. value and data width
  ! 005001 = LATITUDE (HIGH ACCURACY)  [DEGREE]
  ! 006001 = LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = end of modifier: undo scale change

  integer, parameter :: ADM_D_laser_freq_properties = 331005 
  ! this defines the sequence:
  ! 017001 = ADM RECEIVER CHANNEL               [CODE TABLE 017001]
  ! 017205 = SATELLITE CHANNEL FREQUENCY OFFSET [GHz]
  ! 008023 = FIRST ORDER STATISTICS             [CODE TABLE 008023]
  ! 017205 = SATELLITE CHANNEL FREQUENCY OFFSET [GHz]
  ! 017230 = ADM REFERENCE PULSE QUALITY COUNT  [NUMERIC]
  ! 017001 = ADM RECEIVER CHANNEL               [CODE TABLE 017001]
  ! 017205 = SATELLITE CHANNEL FREQUENCY OFFSET [GHz]
  ! 008023 = FIRST ORDER STATISTICS             [CODE TABLE 008023]
  ! 017205 = SATELLITE CHANNEL FREQUENCY OFFSET [GHz]

  integer, parameter :: ADM_D_ref_pulse_properties = 331006
  ! this defines the sequence:
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 101020 = replicate the next descriptor 20 times
  ! 017226 = ADM_reference_pulses                [NUMERIC]
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 017226 = ADM_reference_pulses                [NUMERIC]
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 017226 = ADM_reference_pulses                [NUMERIC]

  integer, parameter :: ADM_D_signal_to_noise = 331007
  ! this defines the sequence:
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]
  ! 102025 = replicate the next 2 descriptors 25 times
  ! 017003 = ADM_height_bin_index                [NUMERIC]
  ! 017021 = ADM_SNR_high_accuracy               [dB]
  !  #]
  !---------------------------------------------
contains
  !---------------------------------------------
 function get_replication_code(num_descriptors,num_repeats) result(repl_factor)
   !  #[
    integer, intent(in) :: num_descriptors
    integer, intent(in) :: num_repeats
    integer(i4_)        :: repl_factor ! result

    repl_factor = int(100000 + num_descriptors*1000 + num_repeats,i4_)

    ! so for example replicating 2 descriptors 25 times will
    ! be encoded as: 102025

    ! for delayed replication, set num_repeats to 0
    ! then add the Delayed_Descr_Repl_Factor after this code

  end function get_replication_code
    !  #]
  !---------------------------------------------
end module adm_bufr_descr_codes
