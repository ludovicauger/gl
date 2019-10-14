module adm_bufr_descr_codes
  !  #[ documentation
  !
  ! - this module lists all BUFR descriptor codes used by the ADM-Aeolus
  !   software, and defines them as parameters to provide access
  !   to them using symbolic names. 
  !   This makes it much easier to adapt the software when for 
  !   example descriptor id's get a different value
  !   (this could happen during the official WMO approval of the template)
  !   and makes the code much easier to read.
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
  !   20-Mar-2014 J. de Kloe update to new draft for L2B CM BUFR template
  !   14-May-2014 J. de Kloe add extended delayed replication
  !   11-Jun-2015 J. de Kloe adapt to changed template
  !   06-Aug-2015 J. de Kloe adapt to changed template
  !   08-Sep-2015 J. de Kloe change template again as suggested by Enrico
  !   15-Jun-2017 J. de Kloe phase out no longer needed L1B items
  !
  !  #]
  !  #[ modules used
  use numerics, only: i4_
  !  #]
  implicit none
  !---------------------------------------------
  !  #[ table B descriptors

  !---------------------------------------------
  ! general descriptors
  !                     1234567890123456789012345678901          !  user   !
  integer, parameter :: DD_satellite_identifier         = 001007 ! L1B L2B ! SATELLITE IDENTIFIER [CODE TABLE 001007]
  integer, parameter :: DD_id_of_originating_center     = 001033 ! L1B L2B ! IDENTIFICATION OF ORIGINATING/GENERATING CENTRE [CODE TABLE 001033]
  integer, parameter :: DD_id_of_originating_subcenter  = 001034 ! L1B L2B ! IDENTIFICATION OF ORIGINATING/GENERATING SUB-CENTRE [CODE TABLE 001034]
  integer, parameter :: DD_satellite_instruments        = 002019 ! L1B L2B ! SATELLITE INSTRUMENTS [CODE TABLE 002019]
  integer, parameter :: DD_year                         = 004001 !     L2B ! YEAR
  integer, parameter :: DD_month                        = 004002 !     L2B ! MONTH
  integer, parameter :: DD_day                          = 004003 !     L2B ! DAY
  integer, parameter :: DD_hour                         = 004004 !     L2B ! HOUR
  integer, parameter :: DD_minute                       = 004005 !     L2B ! MINUTE
  integer, parameter :: DD_seconds_within_a_minute      = 004007 ! L1B L2B ! SECONDS WITHIN A MINUTE (MICROSECOND ACCURACY) [SECOND]
  integer, parameter :: DD_time_increment               = 004016 !     L2B ! TIME INCREMENT [SECOND]
  integer, parameter :: DD_latitude_high_accuracy       = 005001 ! L1B L2B ! LATITUDE (HIGH ACCURACY) [DEGREE]
  integer, parameter :: DD_bearing_or_azimuth           = 005021 !     L2B ! BEARING OR AZIMUTH [DEGREE TRUE]
  integer, parameter :: DD_profile_id                   = 005068 !     L2B ! PROFILE ID NUMBER [NUMERIC]
  ! WMO:                                                  005068
  ! LOCAL:                                                005234
  integer, parameter :: DD_wind_id                      = 005070 !     L2B ! OBSERVATION IDENTIFIER [NUMERIC]
  ! WMO:                                                  005070
  ! LOCAL:                                                005236
  integer, parameter :: DD_longitude_high_accuracy      = 006001 ! L1B L2B ! LONGITUDE (HIGH ACCURACY) [DEGREE]
  integer, parameter :: DD_elevation                    = 007021 ! L1B L2B ! ELEVATION (SEE NOTE 2) [DEGREE]
  integer, parameter :: DD_altitude                     = 007071 !     L2B ! HEIGHT (HIGH RESOLUTION) [M]
  ! WMO:                                                  007071
  ! LOCAL:                                                007200
!  integer, parameter :: DD_time_significance            = 008021 ! L1B     ! TIME SIGNIFICANCE [CODE TABLE 008021]
!  integer, parameter :: DD_first_order_statistics       = 008023 ! L1B     ! FIRST ORDER STATISTICS [CODE TABLE 008023]
!  integer, parameter :: DD_sun_glint_indicator          = 008065 ! L1B     ! (CBS) SUN-GLINT INDICATOR [CODE TABLE 008065]
  integer, parameter :: DD_pressure                     = 010004 !     L2B ! PRESSURE [PA]
  integer, parameter :: DD_temperature                  = 012001 !     L2B ! TEMPERATURE/DRY-BULB TEMPERATURE [K]

  ! ADM related descriptors
  integer, parameter :: ADM_receiver_channel            = 005069 ! L1B L2B ! ADM RECEIVER CHANNEL [CODE TABLE 005237]
  ! WMO:                                                  005069
  ! LOCAL:                                                005237
!  integer, parameter :: ADM_data_section                = 017002 ! L1B     ! ADM DATA SECTION TYPE WHICH FOLLOWS [CODE TABLE 017002]
!  integer, parameter :: ADM_height_bin_index            = 017003 ! L1B x   ! ADM HEIGHT BIN INDEX [NUMERIC]
!  integer, parameter :: ADM_measurement_index           = 017004 ! L1B     ! ADM MEASUREMENT INDEX [NUMERIC]
!  integer, parameter :: ADM_instrum_target_pos_signific = 017005 ! L1B     ! ADM INSTRUMENT TARGET POSITION SIGNIFICANCE [CODE TABLE 017005]
!  integer, parameter :: ADM_geod_separation             = 017006 ! L1B     ! GEOID SEPARATION [M]

  ! to be phased out once it is removed from TestBufrWrapper.F90
  integer, parameter :: ADM_height_bin_altitude         = 017010 ! L1B x   ! ADM HEIGHT BIN ALTITUDE [M]
  integer, parameter :: ADM_backscatter_ratio           = 040037 ! L1B L2B ! BACKSCATTER RATIO [UNITLESS]
  ! WMO:                                                  040037
  ! LOCAL:                                                040219
!  integer, parameter :: ADM_SNR_high_accuracy           = 017021 ! L1B x   ! SIGNAL TO NOISE RATIO (HIGH ACCURACY) [dB]
!  integer, parameter :: ADM_LOS_ground_corr_velocity    = 017030 ! L1B     ! ADM LOS GROUND CORRECTION VELOCITY [M/S]
!  integer, parameter :: ADM_LOS_ground_corr_wght_factor = 017031 ! L1B     ! ADM LOS GROUND CORRECTION WEIGHTING FACTOR [NUMERIC]
!  integer, parameter :: ADM_bin_integration_time        = 017040 ! L1B     ! ADM BIN INTEGRATION TIME [NUMERIC]
!  integer, parameter :: ADM_background_integration_time = 017041 ! L1B     ! ADM BACKGROUND INTEGRATION TIME [NUMERIC]
  integer, parameter :: ADM_bin_integration_length      = 040029 !     L2B ! HORIZONTAL OBSERVATION INTEGRATION LENGTH [M]
  ! WMO:                                                  040029
  ! LOCAL:                                                040216
!  integer, parameter :: ADM_useful_signal_quality_flag  = 017050 ! L1B     ! ADM USEFUL SIGNAL QUALITY FLAG [FLAG TABLE 017050]
!  integer, parameter :: ADM_useful_signal               = 017051 ! L1B     ! ADM USEFUL SIGNAL [NUMERIC]
  ! to be phased out once it is removed from TestBufrWrapper.F90
  integer, parameter :: ADM_bin_quality_flag            = 017060 ! L1B     ! ADM BIN QUALITY FLAG [FLAG TABLE 017060]
  integer, parameter :: ADM_hlos_velocity               = 040030 ! L1B L2B ! HORIZONTAL LINE OF SIGHT WIND [M/S]
  ! WMO:                                                  040030
  ! LOCAL:                                                040217
  integer, parameter :: ADM_hlos_velocity_error         = 040031 ! L1B L2B ! ERROR ESTIMATE OF HORIZONTAL LINE OF SIGHT WIND [M/S]
  ! WMO:                                                  040031
  ! LOCAL:                                                040218
  ! to be phased out once it is removed from TestBufrWrapper.F90
  integer, parameter :: ADM_product_name                = 017100 ! L1B x   ! PRODUCT NAME [CCITTIA5]
  integer, parameter :: ADM_wind_validity_code          = 025187 !     L2B ! ADM WIND VALIDITY CODE [CODE TABLE]
  ! WMO:                                                  025187
  ! LOCAL:                                                025192
  integer, parameter :: ADM_deriv_wind_to_pressure      = 040032 !     L2B ! DERIVATIVE WIND TO PRESSURE [M/S/PA]
  ! WMO:                                                  040032
  ! LOCAL:                                                040220
  integer, parameter :: ADM_deriv_wind_to_temperature   = 040033 !     L2B ! DERIVATIVE WIND TO TEMPERATURE [M/S/K]
  ! WMO:                                                  040033
  ! LOCAL:                                                040221
  integer, parameter :: ADM_deriv_wind_to_backsc_ratio  = 040034 !     L2B ! DERIVATIVE WIND TO BACKSCATTER RATIO [M/S]
  ! WMO:                                                  040034
  ! LOCAL:                                                040222
  integer, parameter :: ADM_L2B_bin_classification      = 040036 !     L2B ! LIDAR L2B CLASSIFICATION TYPE [CODE TABLE 040036]
  ! WMO:                                                  040036                                                       040036
  ! LOCAL:                                                040214                                                       040214
  integer, parameter :: ADM_L2B_background_flag         = 017149 !     x   ! ADM L2B BACKGROUND FLAG [FLAG TABLE]
  integer, parameter :: ADM_coordinate_label            = 008091 !     L2B ! COORDINATES SIGNIFICANCE [CODE TABLE 008091]
  ! WMO:                                                  008091                                                  008091
  ! LOCAL:                                                008201                                                  008201
  
  ! these are used for the calibration and characterization data
!  integer, parameter :: ADM_laser_wavelength            = 017200 ! L1B     ! LASER WAVELENGTH [NANO METER]
!  integer, parameter :: ADM_error_quantifier            = 017201 ! L1B     ! ADM ERROR QUANTIFIER [NUMERIC]
!  integer, parameter :: ADM_tripod_correction           = 017202 ! L1B     ! ADM TRIPOD CORRECTION [NUMERIC]
!  integer, parameter :: ADM_calibration_validity_code   = 017203 ! L1B     ! ADM CALIBRATION VALIDITY CODE [CODE TABLE]
!  integer, parameter :: ADM_frequency_validity_code     = 017204 ! L1B     ! ADM FREQUENCY VALIDITY CODE [CODE TABLE]
!  integer, parameter :: ADM_sat_channel_freq_offset     = 017205 ! L1B     ! SATELLITE CHANNEL FREQUENCY OFFSET [GHz]
!  integer, parameter :: ADM_meas_response               = 017206 ! L1B     ! ADM MEASUREMENT RESPONSE [NUMERIC]
!  integer, parameter :: ADM_meas_response_error         = 017207 ! L1B     ! ADM MEASUREMENT RESPONSE ERROR [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_response          = 017208 ! L1B     ! ADM REFERENCE PULSE RESPONSE [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_response_error    = 017209 ! L1B     ! ADM REFERENCE PULSE RESPONSE ERROR [NUMERIC]
!  integer, parameter :: ADM_meas_response_slope         = 017218 ! L1B     ! ADM MEASUREMENT RESPONSE SLOPE [NUMERIC]
!  integer, parameter :: ADM_meas_response_intercept     = 017219 ! L1B     ! ADM MEASUREMENT RESPONSE INTERCEPT [NUMERIC]
!  integer, parameter :: ADM_meas_response_stddev        = 017220 ! L1B     ! ADM MEASUREMENT RESPONSE STDDEV [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_response_slope    = 017221 ! L1B     ! ADM REFERENCE PULSE RESPONSE SLOPE [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_response_intercpt = 017222 ! L1B     ! ADM REFERENCE PULSE RESPONSE INTERCEPT [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_response_stddev   = 017223 ! L1B     ! ADM REFERENCE PULSE RESPONSE STDDEV [NUMERIC]
!  integer, parameter :: ADM_meas_calibration_flag       = 017224 ! L1B     ! ADM MEASUREMENT CALIBRATION FLAG [FLAG TABLE]
!  integer, parameter :: ADM_ref_pulse_calibration_flag  = 017225 ! L1B     ! ADM REFERENCE PULSE CALIBRATION FLAG [FLAG TABLE]
!  integer, parameter :: ADM_reference_pulses            = 017226 ! L1B     ! REFERENCE PULSES [NUMERIC]
!  integer, parameter :: ADM_spectrometer_counts         = 017227 ! L1B     ! SPECTROMETER COUNTS [NUMERIC]
  integer, parameter :: ADM_sat_range                   = 040035 ! L1B L2B ! SATELLITE RANGE [M]
  ! WMO:                                                  040035
  ! LOCAL:                                                040215
!  integer, parameter :: ADM_mie_snr                     = 017229 ! L1B     ! ADM MIE SIGNAL TO NOISE RATIO [NUMERIC]
!  integer, parameter :: ADM_ref_pulse_quality_count     = 017230 ! L1B     ! ADM REFERENCE PULSE QUALITY COUNT [NUMERIC]
!  integer, parameter :: ADM_meas_quality_count          = 017231 ! L1B     ! ADM MEASUREMENT QUALITY COUNT [NUMERIC]
!  integer, parameter :: ADM_average_laser_freq_offset   = 017232 ! L1B     ! ADM AVERAGE LASER FREQUENCY OFFSET [Hz]
!  integer, parameter :: ADM_average_uv_energy           = 017233 ! L1B     ! ADM AVERAGE UV ENERGY [J]
!  integer, parameter :: ADM_mean_emitted_freq           = 017236 ! L1B     ! ADM MEAN EMITTED FREQUENCY [Hz]
!  integer, parameter :: ADM_invalid_mie_peak_count      = 017238 ! L1B     ! ADM INVALID MIE PEAK COUNT [NUMERIC]

  ! special codes
  ! to be phased out once it is removed from TestBufrWrapper.F90
  integer, parameter :: Delayed_Descr_Repl_Factor       = 031001 ! L1B x   ! delayed descriptor replication factor
!  integer, parameter :: Ext_Delayed_Descr_Repl_Factor   = 031002 ! L1B x   ! extended delayed descriptor replication factor
  !                     1234567890123456789012345678901

  !  #]
  !---------------------------------------------
  !  #[ table D descriptors

  !---------------------------------------------

!  integer, parameter :: DD_D_date_YYYYMMDD = 301011 ! date ! L1B
  ! this defines the sequence:
  ! 004001 ! year
  ! 004002 ! month
  ! 004003 ! day  

!  integer, parameter :: DD_D_time_HHMM = 301012 ! time ! L1B
  ! this defines the sequence:
  ! 004004 ! hour
  ! 004005 ! minute
   
!  integer, parameter :: ADM_D_geolocation = 331001 ! geolocation ! L1B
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

  ! to be phased out once it is removed from TestBufrWrapper.F90
  integer, parameter :: ADM_D_wind_result = 331002 ! wind result ! L1B
  ! this defines the sequence: 
  ! 017060 = ADM_bin_quality_flag [FLAG TABLE 017060]
  ! 017062 = ADM_los_velocity     [M/S]

!  integer, parameter :: ADM_D_geoloc_of_height_bin = 331003 ! ??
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

!  integer, parameter :: ADM_D_geolocation_latlon = 331004 ! L1B
  ! this defines the sequence: 
  ! 207001 = modifier: increase scale, ref. value and data width
  ! 005001 = LATITUDE (HIGH ACCURACY)  [DEGREE]
  ! 006001 = LONGITUDE (HIGH ACCURACY) [DEGREE]
  ! 207000 = end of modifier: undo scale change

!  integer, parameter :: ADM_D_laser_freq_properties = 331005 ! L1B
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

!  integer, parameter :: ADM_D_ref_pulse_properties = 331006 ! L1B
  ! this defines the sequence:
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 101020 = replicate the next descriptor 20 times
  ! 017226 = ADM_reference_pulses                [NUMERIC]
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 017226 = ADM_reference_pulses                [NUMERIC]
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]                                                             
  ! 017226 = ADM_reference_pulses                [NUMERIC]

!  integer, parameter :: ADM_D_signal_to_noise = 331007 ! L1B
  ! this defines the sequence:
  ! 017001 = ADM RECEIVER CHANNEL                [CODE TABLE 017001]
  ! 102025 = replicate the next 2 descriptors 25 times
  ! 017003 = ADM_height_bin_index                [NUMERIC]
  ! 017021 = ADM_SNR_high_accuracy               [dB]

  ! WMO:   integer, parameter :: ADM_L2B_WIND_INFO = 340013 ! L2B
  ! LOCAL: integer, parameter :: ADM_L2B_WIND_INFO = 340192 ! L2B
  integer, parameter :: ADM_L2B_WIND_INFO = 340013 ! L2B
  ! this defines the sequence:
  ! 001007 = satellite id number: 48 for ADM Aeolus [CODE TABLE 001007]
  ! 002019 = instrument id number: 130 for ALADIN   [CODE TABLE 002019]
  ! 001033 = originating center: 97 for ESA         [CODE TABLE 001033]
  ! 001034 = orig. subcenter: 98 for ECMWF          [CODE TABLE 001034]
  ! 004001 = year    of reference date (observation start)
  ! 004002 = month   of reference date (observation start)
  ! 004003 = day     of reference date (observation start)
  ! 004004 = hour    of reference time (observation start)
  ! 004005 = minute  of reference time (observation start)
  ! 004007 = seconds of reference time (observation start)
  ! 005068 = profile id number
  ! WMO:   005068 = profile id number
  ! LOCAL: 005234 = profile id number
  ! 005070 = wind id number
  ! WMO:   005070 = wind id number
  ! LOCAL: 005236 = wind id number
  ! 005069 = channel: Mie=0 or Rayleigh=1
  ! WMO:   005069 = channel: Mie=0 or Rayleigh=1
  ! LOCAL: 005237 = channel: Mie=0 or Rayleigh=1
  ! 040036 = bin classification type [CODE TABLE 040036]: Clear=0 or Cloud=1 or ...
  ! WMO:   040036 = bin classification type [CODE TABLE 040036]: Clear=0 or Cloud=1 or ...
  ! LOCAL: 040214 = bin classification type [CODE TABLE 040214]: Clear=0 or Cloud=1 or ...
  ! 
  ! start of obs. block
  ! 008091 = coordinate label (CODE TABLE 008091) # Start of observation =>2
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # Start of observation =>2
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # Start of observation =>2
  ! 005001 = Latitude [Start]
  ! 006001 = Longitude [Start]
  ! 004016 = Timedelta [Start]
  !
  ! end of obs. block
  ! 008091 = coordinate label (CODE TABLE 008091) # End of observation =>3
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # End of observation =>3
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # End of observation =>3
  ! 005001 = Latitude [Stop]
  ! 006001 = Longitude [Stop]
  ! 004016 = Timedelta [Stop]

  ! Horizontal Center-of-Gravity of obs. block
  ! 008091 = coordinate label (CODE TABLE 008091) # Horizontal centre of gravity of observation => 4
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # Horizontal centre of gravity of observation => 4
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # Horizontal centre of gravity of observation => 4
  ! 005001 = Latitude [CoG]
  ! 006001 = Longitude [CoG]
  ! 004016 = Timedelta [CoG]
  !
  ! Vertical Top of obs.block
  ! 008091 = coordinate label (CODE TABLE 008091) # Top of the observation => 6
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # Top of the observation => 6
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # Top of the observation => 6
  ! 007071 = altitude [Top]
  ! WMO:   007071 = altitude [Top]
  ! LOCAL: 007200 = altitude [Top]
  ! 005021 = azimuth [Top]
  ! 007021 = elevation [Top]
  ! 040035 = satellite range [Top]
  ! WMO:   040035 = satellite range [Top]
  ! LOCAL: 040215 = satellite range [Top]
  !
  ! Vertical Bottom of obs.block
  ! 008091 = coordinate label (CODE TABLE 008091) # Bottom of the observation => 7
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # Bottom of the observation => 7
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # Bottom of the observation => 7
  ! 007071 = altitude [Bottom]
  ! WMO:   007071 = altitude [Top]
  ! LOCAL: 007200 = altitude [Top]
  ! 005021 = azimuth [Bottom]
  ! 007021 = elevation [Bottom]
  ! 040035 = satellite range [Bottom]
  ! WMO:   040035 = satellite range [Top]
  ! LOCAL: 040215 = satellite range [Top]
  !
  ! Vertical Center of Gravity of obs.block
  ! 008091 = coordinate label (CODE TABLE 008091) # Vertical centre of gravity of the obs. => 5
  ! WMO:   008091 = coordinate label (CODE TABLE 008091) # Vertical centre of gravity of the obs. => 5
  ! LOCAL: 008201 = coordinate label (CODE TABLE 008201) # Vertical centre of gravity of the obs. => 5
  ! 007071 = altitude [VCoG]
  ! WMO:   007071 = altitude [VCoG]
  ! LOCAL: 007200 = altitude [VCoG]
  ! 005021 = azimuth [VCoG]
  ! 007021 = elevation [VCoG]
  ! 040035 = satellite range [VCoG]
  ! WMO:   040035 = satellite range [VCoG]
  ! LOCAL: 040215 = satellite range [VCoG]
  !
  ! 040029 = integration length
  ! WMO:   040029 = integration length
  ! LOCAL: 040216 = integration length
  ! 040030 = HLOS Wind_Velocity
  ! WMO:   040030 = HLOS Wind_Velocity
  ! LOCAL: 040217 = HLOS Wind_Velocity
  ! 040031 = HLOS Error Estimate
  ! WMO:   040031 = HLOS Error Estimate
  ! LOCAL: 040218 = HLOS Error Estimate
  ! 025187 = Validity_Flag: valid=0, invalid=1 [CODE TABLE 025187]
  ! WMO:   025187 = Validity_Flag: valid=0, invalid=1 [CODE TABLE 025187]
  ! LOCAL: 025192 = Validity_Flag: valid=0, invalid=1 [CODE TABLE 025192]
  ! 010004 = Reference_Pressure
  ! 012001 = Reference_Temperature
  ! 040037 = Reference_Backscatter_Ratio
  ! WMO:   040037 = Reference_Backscatter_Ratio
  ! LOCAL: 040219 = Reference_Backscatter_Ratio
  ! 040032 = Rayleigh_Wind_to_Pressure
  ! WMO:   040032 = Rayleigh_Wind_to_Pressure
  ! LOCAL: 040220 = Rayleigh_Wind_to_Pressure
  ! 040033 = Rayleigh_Wind_to_Temperature
  ! WMO:   040033 = Rayleigh_Wind_to_Temperature
  ! LOCAL: 040221 = Rayleigh_Wind_to_Temperature
  ! 040034 = Rayleigh_Wind_to_Backscatter_ratio
  ! WMO:   040034 = Rayleigh_Wind_to_Backscatter_ratio
  ! LOCAL: 040222 = Rayleigh_Wind_to_Backscatter_ratio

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
    ! then add the Delayed_Descr_Repl_Factor (031001) after this code
    ! or for larger number of repeats
    ! add the Ext_Delayed_Descr_Repl_Factor (031002) after this code
    
  end function get_replication_code
    !  #]
  !---------------------------------------------
end module adm_bufr_descr_codes
