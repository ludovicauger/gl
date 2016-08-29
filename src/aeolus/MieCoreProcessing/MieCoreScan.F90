program MieCoreScan
  !  #[ Description
  !---------------------------------------------------
  ! purpose: another test program for the MieResponse module
  !          
  !    Written by:  Jos de Kloe.
  !    created:     22-Aug-2008
  !
  ! this routine tests the MieCore algorithm in several ways:
  ! ==>it may scan the response of the MieCore algorithm
  ! to albedo, surface windspeed, and surface aerosol backscatter,
  ! as follows:
  !      ==>assume albedo values of 0%, 5% and 100% (3 discrete steps)
  !      ==>surface windspeed 0..50 m/s (steps of 10 m/s)
  !      ==>ground atmosphere bin fraction above surface 0...1 (steps of 0.1)
  !      ==>assume atm. aer. backsc. value of 10^-3,10^-4,10^-5
  !
  !      calculate the equivalent ground backscatter to enable
  !      direct comparison of ground and atmospheric signals:
  !
  !      beta_g = 2.albedo/(pi.dR)
  !
  !      beta_a close to the surface typically is 10-5 to 10-6 (very clean)
  !      to 10-2 to 10-3 (dense clouds, fog)
  !      (see TN on atm_database, section 5.4.1, AtmState, fig.1,
  !      and section 5.4.6, Clouds, table 6)
  !      ==>beta_a = 10-3 ==> albedo = 40%
  !      ==>beta_a = 10-4 ==> albedo =  4%
  !      ==>beta_a = 10-5 ==> albedo =  0.4%
  !
  !      with dR the size of the rangebin to which the ground
  !      return is to be compared.
  !      (see my TN_Ocean_Albedo, section 3.2 on ground backscatter)
  !
  !      signal atmosphere: 
  !             S_a = const.dR.(beta_a+beta_m)
  !      assume transmission to sattelite and range are identical for
  !      lowest rangebin and ground return
  !
  !      signal ground: (note that albedo=rho_g)
  !             S_g = const.albedo/pi = const.dR.beta_g/2

  ! or:

  ! ==>it takes a file from the KNMI Atm.Database, simulates the spectrum
  !    for all range bins for a given range bin definition, and then stores
  !    the fit result together with the value of wind-shear and 
  !    backscatter-shear.

  !---------------------------------------------------
  !  #]
  !  #[ Modifications:
  !   25-Aug-2008  J. de Kloe initial functional version
  !   10-Sep-2008  J. de Kloe activated commandline handling to 
  !                           enable two types of tests
  !   07-Oct-2008  J. de Kloe avoid using ** with a real argument
  !                           in a constant definition (gives an ANSI
  !                           warning on SUNOS)
  !   09-Jan-2009  J. de Kloe fully implemented do_atm_db_scan now
  !   30-Jan-2009  J. de Kloe changed to pre-calculate and store the 
  !                           transmission for each ACCD channel
  !   03-Feb-2009  J. de Kloe major restructuring
  !   04-Feb-2009  J. de Kloe added error multiplier method
  !   09-Feb-2009  D. Tan     Remove sqrt from parameter
  !   18-Mar-2009  J. de Kloe Remove 2 unused variables
  !   10-Apr-2009  J. de Kloe small fix needed if Atm.DB. gives hlos
  !                           in stead of u,v,w components
  !   21-Apr-2009  J. de Kloe fixes related to the error multiplier
  !                           and in u,v,w to los conversion
  !   20-May-2009  J. de Kloe change hardcoded error multiplier value
  !                           from 2. to 3.
  !   15-Jun-2009  J. de Kloe remove some unused parameters from the
  !                           subroutine simulate_one_measurement
  !   15-Jul-2009  J. de Kloe added handling of InnerLoopIterations
  !                           to allow studying the inner loop properties
  !                           and some bugfixes to better handle missing
  !                           numbers in the profiles
  !   12-Jan-2010  J. de Kloe fixed severe bug in calculation of
  !                           AccdMeas (accumulated signal by mistake
  !                           in a rangebin in stead of treating each
  !                           50 m subbin seperately) and changed
  !                           scaling of the background and peak height.
  !   07-May-2010  J. de Kloe hardcoded weight_col20 to the value of 1.0
  !   25-Jan-2012  J. de Kloe added boolean flags to signal Mie problems
  !   02-Nov-2012  J. de Kloe remove unused use imports
  !   19-Feb-2014  J. de kloe fix some real .eq. comparisons
  !   17-Mar-2014  M. Rennie  Add refined SNR
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE MieResponse, only: ComputeMieResponse, numACCDCols, numUsefulACCDCols
  USE ProfileInterpolate,only: profile_type, init_profile, interpolate, &
                   delete_profile, get_arrays, get_profile_size, &
                   print_profile,&
                   interp_type_log, extrap_type_log, interp_type_spline, &
                   extrap_type_edgeval!, interp_type_linear
                   

  USE ErrorHandler, only: no_error, error_programming, &
                          error_cmdline_options, error_reading_file, &
                          error_opening_file, error_allocate
  USE EE_CFI_Datatypes, only: IntAus, IntAuc, maxval_IntAus, IntAs
  USE random_gaussian, only: init_random_nr_generator, gaussian_rnd_nr
  USE gaussian_module, only: gaussian
  USE lorentzian_module, only: lorentzian, airy
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE LunManager, only: get_lun, free_lun
  USE Numerics, only: r8_,missing_indicator_real, missing_real
  USE AeolusConstants, only: pi, &
                             speed_of_light=>c, &      ! [m/s]
                             Laser_Wavelength=>lambda  ! [m]
  USE logging, only: program_abort
  ! for debugging only!
  USE gnuplot_module, only: gp_plot_type, gp_init_plot, &
                            gp_set_plot_property, gp_add_dataset, &
                            gp_create_plot, gp_close_plot, &
                            DataStyle_Lines, DataStyle_LinesPoints, &
                            gp_color_blue, gp_color_green, gp_color_red
  !  #]
  !  #[ variables and types
  implicit none 

  ! type definition
  TYPE rangebin_definition
     integer :: nbins
     real(r8_), dimension(:), pointer :: bottom_altitude
     real(r8_), dimension(:), pointer :: top_altitude
  END TYPE rangebin_definition

  TYPE lldt_type
     real(r8_) :: latitude  ! [deg]
     real(r8_) :: longitude ! [deg]
     integer   :: date      ! [yyyymmdd]
     integer   :: time      ! [hhmmss]
  END TYPE lldt_type

  ! main program variables
  integer            :: nr_of_arguments, error_flag
  integer            :: current_arg_nr
  character(len=256) :: arg, txt_prof_nr, txt_bin_nr
  logical            :: switch_do_ground_echo_scan
  logical            :: switch_do_atm_db_scan
  character(len=256) :: atm_db_filename
  character(len=256) :: rangebin_def_filename
  integer            :: AccdPrintSignal_prof_nr
  integer            :: AccdPrintSignal_bin_nr
  logical            :: AddPoissonNoise
  logical            :: DoApplyErrorMultiplier

  ! these are used to construct and save the transmission curves
  real(r8_), dimension(:),   pointer :: f,wavelength
  real(r8_), dimension(:,:), pointer :: Fizeau_transmission
  
  !  #]
  !  #[ parameters: orbit properties
  real(r8_), parameter :: sat_altitude = 408.e3_r8_ ! [km] 
  !  #]
  !  #[ parameters: spectrum simulation

  ! number of steps used to simulate the spectral transmission
  !integer, parameter :: nsteps = 2401
  integer, parameter :: nsteps = 1201 ! 21 ! 1001
  ! The E2S also uses 1201 points ! See E2S DPM, sec. 6.4, last line
  ! but on a much larger frequency domain
  ! E2S uses (-6 pm)/2 upto (+6 pm)/2, while I use -0.42 to +0.42 pm
  ! for this MieCore simulation

  ! define frequency range used for the transmission calculation
  real(r8_), parameter :: min_freq_diff = -1.0e9_r8_ ! [Hz] = -0.5 [GHz]
  real(r8_), parameter :: max_freq_diff =  1.0e9_r8_ ! [Hz] =  0.5 [GHz]
  
  ! NOTE:
  ! MRC/RRC calibrations use the range -0.5 to +0.5 GHz which 
  ! corresponds to column numbers 3.16 en 13.55 in my example file,
  ! so these calibrations do not use the full ACCD surface.
  ! Therefore the boundaries used here to calculate transmission
  ! have been made a factor 2 larger, i.e. -1 [GHz] to +1 [GHz].
  ! See file: lidarInstrumentCalibrationModeParameters.xml
  ! in the current E2S defaults, section <InstrumentResponse> 
  ! tags: <startLaserFreq>=0.5 GHz, <numFreqSteps>=40 and <freqStep>=-25MHz

  !  #]
  !  #[ parameters: Fizeau spectrometer simulation
  ! number of steps used to scan/integrate over a single ACCD column
  integer, parameter :: n_sub_ACCD_Wavelen_steps = 10
  
  ! Fiz_CenterColumn 
  real(r8_), parameter :: Fiz_CenterColumn = 8.5_r8_ ! [pixel]
  ! defined in file: lidarInstrumentDetectorParameters.xml <fiz355Col>
  !          in the current E2S software defaults dir
  
  
  ! USR => The useful spectral range (USR) of the FZE is defined as the 
  !        spectral range between the maxima of the transmission spectra 
  !        for the positions on the plates that correspond to the two
  !        outside edges of the ACCD.
  real(r8_), parameter :: Fiz_USR_Freq = 1.502e9_r8_ ! [Hz]
  ! = 1502 [MHz] according to lidarInstrumentMieParameters.xml <USR>
  !             in the current E2S software defaults dir
  ! LIPAS uses: USR=0.53 [pm], this equals 1.26 [GHz]
  
  real(r8_), parameter :: Fiz_FSR_Freq = 2.15e9_r8_ ! [Hz]
  ! = 2150 [MHz] according to lidarInstrumentMieParameters.xml <FSR>
  !              in the current E2S software defaults dir
  
  ! assuming there is no void between the different accd columns,
  ! then the freq. width of a single column is:
  real(r8_), parameter :: Fiz_ColumnWidth_Freq = &
       Fiz_USR_Freq/numUsefulACCDCols
  ! see also the E2S matlab code: SLS_FizTransfer.m, lines 34/35
  
  ! Fiz_FWHM => full-width at half-maximum of the spectral transmission
  !             function calculated at a single point on the Fizeau 
  real(r8_), parameter :: Fiz_FWHM_Freq = 184.e6_r8_ ! [Hz]
  ! = 184 [MHz] according to lidarInstrumentMieParameters.xml <FWHM>
  !             in the current E2S software defaults dir
  ! NOTE: LIPAS used 104 MHz (or 0.044 pm)

  real(r8_), parameter :: Response = -16._r8_/Fiz_USR_Freq ! [pixel/Hz]
  real(r8_), parameter :: PeakPos_to_LosWind = &
                          Laser_Wavelength/(Response*2._r8_) ! [m/s/pixel]
  ! The response should be: -16./Fiz_USR_Freq
  !                       = -16./1.502e9 = -10.65246e9

  ! a typical MRC value would be: -10.6e-9_r8_ ! [pixel/Hz]
  ! taken from the <Measurement_Mean_Sensitivity> field from
  ! file: L1bP_Runtime_1.10/working/Test_TN3_1_0001/
  !       AE_OPER_AUX_MRC_1B_20080115T030005_20080115T031818_0001.EEF

  !  #]
  !  #[ parameters: laser
  real(r8_), parameter :: Mie_Line_Width = 50.e6_r8_ ! [Hz] = 50 [MHz] [FWHM]
  ! see: lidarInstrumentLinkParameters.xml <laserLinewidth>
  ! This is consistent with a width if 0.021 pm (DPM E2S, p.6-9)
  ! NOTE: LIPAS used 25 [MHz] 
  ! see file: LIPAS_InitModule.f, line 368
  ! see: Matra Marconi report, p.12

  ! take a constant local inc. angle of 37.5 deg
  real(r8_), parameter :: alpha_deg       = 37.5_r8_  ! [deg]
  real(r8_), parameter :: alpha_rad = alpha_deg*pi/180._r8_ ! [rad]

  ! assume a signal level at the top
  real(r8_) :: lidar_signal_above_atmosphere = 100._r8_   ! [a.u.]
  !  #]
  !  #[ parameters: accd
  ! imported from MieResponse: numACCDCols        = 20
  ! imported from MieResponse: numUsefulACCDCols  = 16
  integer(IntAuc), parameter :: firstUsefulACCDCol = 3

  logical, parameter :: DiscardData_with_IntOverflow = .true.
  !logical, parameter :: DiscardData_with_IntOverflow = .false.
  !  #]
  !  #[ atmosphere and ground
  ! scaled to get a background level of 800 counts 
  ! which is similar to what LIPAS gets for N=14
  real(r8_), parameter :: BackgroundLevel = 57._r8_ ! [counts] ! for N=14
  !real(r8_), parameter :: BackgroundLevel =  40._r8_ ! [counts] ! for N=20

  ! at aer. backsc. = 10^-5: (used for do_ground_echo_scan only)
  real(r8_), parameter :: AtmPeakHeightMin5 = 1679._r8_-BackgroundLevel 

  ! max. altitude to be considered from atmospheric profiles
  real(r8_), parameter :: alt_top_of_atmosphere = 100.e3_r8_ ! 100 km
  real(r8_), parameter :: sub_rangebin_alt_step   = 50._r8_ ! [m]
  real(r8_), parameter :: above_rangebin_alt_step = 5000._r8_ ! [m] 100._r8_

  ! issue a warning if local min/max values in the profile would
  ! lead to higher shear than the use of top/bottom values
  logical, parameter :: ShearWarning = .false.

  ! (used for do_atm_db_scan only)
  ! Tested again for ChainScriptTest_E2S_2.08_L1B_5.04_delivery_20091012:
  ! this gives an atm peak of 2697 counts for my current test in the
  ! rangebin 7 for the single_RMA_midlat_winter_and_cirrus scenario
  ! 4146-1449=2697
  ! see file: SLS_Readout_Seg0001_BRC0001_Meas10.m 
  ! in: E2S_Runtime_2.08/scenarios/ \
  !     Test_single_RMA_midlat_winter_and_cirrus_WVM1/instrumentData
  ! the actual accd data reported int that E2S output file is:
  !    fizData(7,1:20)=[1444 1444 1587 1597 1625 1685 1783 1975 2590 3947
  !                     4146 2664 2016 1789 1685 1635 1605 1587 1444 1444 ];
  !    fizData(25,1:20)=[1444 1444 1450 1449 1449 1450 1450 1449 1449 1449
  !                      1449 1450 1450 1450 1450 1450 1450 1450 1444 1444 ];

  ! NOTE THAT THE E2S RESULTS ARE ON MEASUREMENT LEVEL AND THE MieCoreScan
  ! REPORTS ON OBSERVATION LEVEL!!!
  ! Therefore this following AtmPeakNormFactor value gives a peak of around
  !    2697*20 = 53940 counts for rangebin 7 for this scenario (for N=20)
  ! or 2697*14 = 37758 counts for rangebin 7 for this scenario (for N=14)
  !real(r8_), parameter :: AtmPeakNormFactor = 1.223e4_r8_ ! for N=20
  ! this now gives 53953. counts (set for display_accd_obs=.true. to see them)
  real(r8_), parameter :: AtmPeakNormFactor = 3.033e3_r8_ ! for N=14
  ! this now gives 37771. counts (set for display_accd_obs=.true. to see them)

  ! before fixing signal bug in propagate_signal:
  !real(r8_), parameter :: AtmPeakNormFactor = 1.96e4_r8_
  ! wrong old value
  !real(r8_), parameter :: AtmPeakNormFactor = 3.555e4_r8_
  ! wrong old value:
  !real(r8_), parameter :: AtmPeakNormFactor = 2.4e6_r8_

  ! sources for these numbers:
  
  ! BackgroundLevel was taken as it is in file:
  ! E2S_Runtime_2.08/scenarios/Test_TN3_1_0102/instrumentData/
  !  SLS_Readout_Seg0001_BRC0001_Meas01.m
  ! Note that accd bins 1,2 have 1444 counts which is the detection chain 
  ! offset (since there should be no signal on these bins)
  ! fizData(25) holds the data for the background illuminance
  ! which typically is around 5 counts in this case.

  ! MaxAtmPeakHeight for rangebin just above the surface was taken
  ! from the same file, line 23 ( fizData(23,1:20)), 11th column
  ! which has a Aer. backscatter around 1e-5
  !  #]
  !  #[ other switches
  ! check for neg. background in the SNR calculation or not
  ! (this is an extension to the L1B algorithm)
  logical, parameter :: do_neg_bg_check = .true.

  ! how much data is combined in an accumulated observation?
  integer, parameter :: num_meas_per_accumulation = 14

  ! use a single atm. db. profile for all measurements in a 
  ! scenario, or take a new profile for every new measurement?
  !logical, parameter :: repeat_atm_db_prof_for_all_meas = .false.
  logical, parameter :: repeat_atm_db_prof_for_all_meas = .true.

  ! this setting is only used for calibrating to the single_RMA_midlat_winter_and_cirrus
  ! WVM1 scenario
  logical, parameter :: repeat_one_profile_many_times = .false.
  !logical, parameter :: repeat_one_profile_many_times = .true.
  integer, parameter :: single_profile_repeat_count = 100

  ! mainly for debugging
  logical, parameter :: display_accd_meas = .false.
  logical, parameter :: display_accd_obs  = .false.

  !  #]
  !  #[ initialisations
  print *,"Starting testprogram: MieCoreScan"
  
  ! init the random number generator
  call init_random_nr_generator(386147,219)

  ! pre-calculate all 16 transmission curves
  call Init_Transmission_Curves()
  !  #]
  !  #[ commandline handling
  switch_do_ground_echo_scan = .false.
  switch_do_atm_db_scan      = .false.
  atm_db_filename(:)         = ' '
  rangebin_def_filename(:)   = ' '
  AccdPrintSignal_prof_nr    = -1
  AccdPrintSignal_bin_nr     = -1
  AddPoissonNoise            = .true. ! add poisson noise or not? default=.true.
  DoApplyErrorMultiplier     = .true. ! apply err. mult. or not? default=.true.

  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     print *,"ERROR: missing commandline argument(s)"
     call PrintUsage
     call program_abort(error_cmdline_options,"MieCoreScan")
  END IF

  current_arg_nr = 0
  argloop: do while (current_arg_nr .lt. nr_of_arguments)
     current_arg_nr = current_arg_nr + 1
     call getarg_aeolus(current_arg_nr,arg)
     select case(trim(arg))
     case("--do_ground_echo_scan")
        !  #[ handle --do_ground_echo_scan option
        switch_do_ground_echo_scan = .true.
        switch_do_atm_db_scan      = .false.
        !  #]
     case("--do_atm_db_scan")
        !  #[ handle --do_atm_db_scan option
        switch_do_ground_echo_scan = .false.
        switch_do_atm_db_scan      = .true.
  
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing argument after option: --do_atm_db_scan"
           call PrintUsage
           call program_abort(error_cmdline_options,"MieCoreScan")
        END IF
        call getarg_aeolus(current_arg_nr,atm_db_filename)

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing argument after option: --do_atm_db_scan"
           call PrintUsage
           call program_abort(error_cmdline_options,"MieCoreScan")
        END IF
        call getarg_aeolus(current_arg_nr,rangebin_def_filename)
        !  #]
     case("--AccdPrintSignal")
        !  #[ handle --AccdPrintSignal option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing argument after option: --AccdPrintSignal"
           call PrintUsage
           call program_abort(error_cmdline_options,"MieCoreScan")
        END IF
        call getarg_aeolus(current_arg_nr,txt_prof_nr)

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing argument after option: --AccdPrintSignal"
           call PrintUsage
           call program_abort(error_cmdline_options,"MieCoreScan")
        END IF
        call getarg_aeolus(current_arg_nr,txt_bin_nr)

        read(txt_prof_nr,*) AccdPrintSignal_prof_nr
        read(txt_bin_nr,*)  AccdPrintSignal_bin_nr
        !  #]
     case("--NoPoissonNoise")
        !  #[ handle --NoPoissonNoise option
        AddPoissonNoise = .false.
        !  #]
     case("--NoErrorMultiplier")
        !  #[ handle --NoErrorMultiplier option
        ! apply the Error Multiplier method or not
        DoApplyErrorMultiplier = .false.
        !  #]
     case default
        !  #[
        print *,"ERROR: unknown commandline argument: "//trim(arg)
        call PrintUsage
        call program_abort(error_cmdline_options,"MieCoreScan")
        !  #]
     end select
  end do argloop
  !  #]
  !  #[ execute the tests
  if (switch_do_ground_echo_scan) then
     call do_ground_echo_scan(error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"do_ground_echo_scan")
  end if
  if (switch_do_atm_db_scan) then
     call do_atm_db_scan(atm_db_filename,rangebin_def_filename,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"do_atm_db_scan")
  end if
  !  #]
  !  #[ clean up
  deallocate(f,wavelength,Fizeau_transmission)
  !  #]
contains
  !-------------------
  subroutine do_ground_echo_scan(error_flag)
    !  #[
    implicit none
    
    ! interface
    integer, intent(out) :: error_flag

    ! variables needed to write the results to file
    integer :: fileunit
    character(len=*), parameter :: resultfile="MieCoreGndEchoScanResult.dat"

    ! variables/parameters needed for the looping/scanning
    real(r8_)            :: albedo
    real(r8_), parameter :: albedo_water     = 0.00_r8_
    real(r8_), parameter :: albedo_land      = 0.05_r8_
    real(r8_), parameter :: albedo_ice       = 1.00_r8_
    integer,   parameter :: num_albedo_steps = 3
    
    real(r8_)            :: windspeed
    real(r8_), parameter :: windspeed_min       =  0._r8_
    real(r8_), parameter :: windspeed_max       = 50._r8_
    real(r8_), parameter :: windspeed_step      = 10._r8_
    integer                 num_windspeed_steps
    
    real(r8_)            :: ground_atm_bin_fraction
    real(r8_), parameter :: ground_atm_bin_fraction_min  = 0.0_r8_
    real(r8_), parameter :: ground_atm_bin_fraction_max  = 1.0_r8_
    real(r8_), parameter :: ground_atm_bin_fraction_step = 0.1_r8_
    integer              :: num_gnd_atm_bin_fr_steps
    
    real(r8_)            :: aer_backscatter
    real(r8_)            :: log_aer_backscatter
    integer,   parameter :: log_aer_backscatter_min  = -5
    integer,   parameter :: log_aer_backscatter_max  = -3
    integer,   parameter :: log_aer_backscatter_step =  1
    real(r8_), parameter :: aer_backscatter_min = &
                            10._r8_**log_aer_backscatter_min

    integer              :: num_aer_backsc_steps

    real(r8_) :: equiv_ground_backsc
    
    integer   :: i,j,k,l
    integer   :: Num_Int_Overflows
    logical   :: Int_Overflow
    integer   :: Num_Mie_Core_Fails

    real(r8_) :: AtmPeakHeight, GndPeakHeight
    real(r8_) :: GndPeakPos, AtmPeakPos
    real(r8_), dimension(numACCDCols) :: AccdMeas
    real(r8_), dimension(numACCDCols) :: AccdMeasRounded
    real(r8_), dimension(numACCDCols) :: AccdObs

    ! results reported by the ComputeMieResponse SimpleMieCoreCall routine
    real(r8_) :: PeakLoc
    real(r8_) :: FWHM
    real(r8_) :: Offset
    real(r8_) :: OffsetSub
    real(r8_) :: PeakHeight
    real(r8_) :: ResErr
    logical   :: ValFlag
    integer   :: NumIt
    integer   :: InnerLoopIt_minval
    integer   :: InnerLoopIt_maxval
    real(r8_) :: InnerLoopIt_avgval
    integer   :: InnerLoopIt_num_min_vals

    ! assume a 250 m range bin close to the surface
    real(r8_), parameter :: dR  = 250._r8_ ! [m]

    ! init
    error_flag = no_error
    Num_Int_Overflows = 0
    Num_Mie_Core_Fails = 0

    ! define the nr of cases to be used for the looping
    num_windspeed_steps = &
         floor( (windspeed_max-&
                 windspeed_min  )/windspeed_step)+1
    num_gnd_atm_bin_fr_steps = &
         floor( (ground_atm_bin_fraction_max-&
                 ground_atm_bin_fraction_min  )/ground_atm_bin_fraction_step)+1
    num_aer_backsc_steps = &
         floor( real(log_aer_backscatter_max-&
                     log_aer_backscatter_min, r8_)/log_aer_backscatter_step)+1

    fileunit = get_lun()
    open(unit=fileunit,file=resultfile,status="replace",&
         action="write",form="formatted",err=999)
    write(fileunit,*) "albedo,equiv_ground_backsc,windspeed,"//&
                      "bin_fraction,aer_backsc,GroundPeakPos,AtmPeakPos,"//&
                      "found_peak_loc"

    albedo_loop: DO i=1,num_albedo_steps
       select case (i)
       case(1)
          albedo = albedo_water
          print *,"simulating water albedo value of: ",albedo
       case(2)
          albedo = albedo_land
          print *,"simulating land albedo value of: ",albedo
       case(3)
          albedo = albedo_ice
          print *,"simulating ice albedo value of: ",albedo
       case default
          print *,"undefined albedo case"
          stop 1
       end select
       
       equiv_ground_backsc = 2._r8_*albedo/(pi*dR)
       print *,"equiv_ground_backsc = ",equiv_ground_backsc
       
       windspeed_loop: DO j=1,num_windspeed_steps
          windspeed = windspeed_min+(j-1)*windspeed_step
          !print *,"simulating windspeed: ",windspeed
          gnd_atm_loop: DO k=1,num_gnd_atm_bin_fr_steps
             ground_atm_bin_fraction = ground_atm_bin_fraction_min + &
                  (k-1)*ground_atm_bin_fraction_step
             !print *,"simulating ground_atm_bin_fraction: ",&
             !     ground_atm_bin_fraction
             backsc_loop: DO l=1,num_aer_backsc_steps
                log_aer_backscatter = real(log_aer_backscatter_min,r8_) + &
                     (l-1)*log_aer_backscatter_step
                aer_backscatter = 10._r8_**log_aer_backscatter
                !print *,"simulating aer_backscatter: ",aer_backscatter
                
                AtmPeakHeight = AtmPeakHeightMin5*&
                                ground_atm_bin_fraction*&
                                aer_backscatter/aer_backscatter_min
                GndPeakheight = AtmPeakHeightMin5*&
                                equiv_ground_backsc/aer_backscatter_min
                call simulate_spectrum(AccdMeas,        & ! output
                                       error_flag,      & ! output
                                       AtmPeakPos,      & ! output
                                       windspeed,       & ! input
                                       AtmPeakHeight,   & ! input
                                       GndPeakHeight,   & ! optional input
                                       GndPeakPos)        ! optional output
                if (error_flag .ne. no_error) return

                !BackgroundLevel = defined as parameter for now
                call DiscretizeSpectrum(AccdMeasRounded, &           ! output
                                        AccdMeas,BackgroundLevel, &  ! input
                                        Int_Overflow, &              ! output
                                        error_flag)                  ! output
                if (error_flag .ne. no_error) return

! dirty quick fix:
AccdObs(:) = AccdMeasRounded*num_meas_per_accumulation

                call SimpleMieCoreCall(AccdObs,&                 ! input
                                       PeakLoc,FWHM,Offset,&     ! output
                                       OffsetSub,PeakHeight,&    ! output
                                       ResErr,ValFlag,NumIt,&    ! output
                                       error_flag,&              ! output
                                       InnerLoopIt_minval,&      ! output
                                       InnerLoopIt_maxval,&      ! output
                                       InnerLoopIt_avgval,&      ! output
                                       InnerLoopIt_num_min_vals) ! output
                if (error_flag .ne. no_error) then
                   ! handle Mie Core errors.
                   ! remember that this routine will generate errors when
                   ! for example all bins have the same photon count
                   ! (this happends for instance when the Mie signal 
                   ! is zero and noise is switched off)
                   print *,"NO Mie Core result"
                   Num_Mie_Core_Fails = Num_Mie_Core_Fails + 1
                   error_flag = no_error
                   cycle backsc_loop
                end if

                if (DiscardData_with_IntOverflow) then
                   ! in case of integer overflow, don't use the data
                   Num_Int_Overflows = Num_Int_Overflows+1
                   if (Int_Overflow) cycle backsc_loop
                end if

                ! write keyresults to an output file 
                ! for all different combinations of parameters
                
                write(fileunit,"(8es10.3)") &
                     albedo,equiv_ground_backsc,windspeed,&
                     ground_atm_bin_fraction,aer_backscatter,&
                     GndPeakPos,AtmPeakPos,PeakLoc
             END DO backsc_loop
          END DO gnd_atm_loop
       END DO windspeed_loop
    END DO albedo_loop

    close(unit=fileunit)
    call free_lun(fileunit)

    ! there are 596 test cases in the above looping!
    print *,"simulated num cases: ",num_albedo_steps*num_windspeed_steps*&
                               num_gnd_atm_bin_fr_steps*num_aer_backsc_steps
    print *,"discarded cases due to integer overflow: ",Num_Int_Overflows
    print *,"discarded cases due to MieCore failure: ",Num_Mie_Core_Fails,&
         " [usually due to zero signal]"
    print *,"test ground_echo_scan done"

    return

    ! error handlers
999 print *,"error opening resultfile: "//trim(resultfile)  
    error_flag = error_opening_file
    return

  end subroutine do_ground_echo_scan
    !  #]
  subroutine do_atm_db_scan(atm_db_filename,rangebin_def_filename,&
                            error_flag)
    !  #[
    implicit none

    ! interface
    character(len=*), intent(in)  :: atm_db_filename
    character(len=*), intent(in)  :: rangebin_def_filename
    integer,          intent(out) :: error_flag

    ! local variables
    type(rangebin_definition) :: bin_def_Mie
    type(rangebin_definition) :: bin_def_Rayleigh ! not used for now
    integer :: num_knmi_profiles, prof_nr, fileunit, obs_nr, meas_nr
    integer :: rangebin_nr, NumObs
    character(len=*), parameter :: resultfile="MieCoreAtmDBScanResult.dat"
    real(r8_), dimension(24,numACCDCols) :: AccdMeasRounded
    real(r8_), dimension(24,numACCDCols) :: AccdObs
    integer   :: Num_Int_Overflows
    integer   :: Num_Mie_Core_Fails
    logical   :: do_init_obs, new_profile
    logical,   dimension(24) :: Int_Overflow
    logical   :: hlos_flag

     ! results reported by the ComputeMieResponse SimpleMieCoreCall routine
    real(r8_) :: PeakLoc
    real(r8_) :: FWHM
    real(r8_) :: Offset
    real(r8_) :: OffsetSub
    real(r8_) :: PeakHeight
    real(r8_) :: ResErr
    logical   :: ValFlag
    integer   :: NumIt
    real(r8_) :: SNR
    logical   :: MieCore_failed
    integer   :: InnerLoopIt_minval
    integer   :: InnerLoopIt_maxval
    real(r8_) :: InnerLoopIt_avgval
    integer   :: InnerLoopIt_num_min_vals

    ! to enable interpolation using the ProfileInterpolate module
    type(profile_type), dimension(:), pointer :: p_prof
    type(profile_type), dimension(:), pointer :: T_prof
    type(profile_type), dimension(:), pointer :: u_prof
    type(profile_type), dimension(:), pointer :: v_prof
    type(profile_type), dimension(:), pointer :: w_prof
    type(profile_type), dimension(:), pointer :: beta_a_prof
    type(profile_type), dimension(:), pointer :: sigma_a_prof
    type(profile_type), dimension(:), pointer :: beta_m_prof
    type(profile_type), dimension(:), pointer :: u_prof_mod
    type(profile_type), dimension(:), pointer :: v_prof_mod
    type(profile_type), dimension(:), pointer :: los_prof

    ! needed to store latlon/datetime for each set of profiles
    type(lldt_type), dimension(:), pointer :: latlon_datetime

    ! needed to calculate atmospheric properties
    real(r8_), dimension(24) :: LOS_windspeed_obs_top_avg    ! result
    real(r8_), dimension(24) :: LOS_windspeed_obs_bottom_avg ! result
    real(r8_), dimension(24) :: LOS_windspeed_obs_min_avg    ! result
    real(r8_), dimension(24) :: LOS_windspeed_obs_max_avg    ! result
    real(r8_), dimension(24) :: LOS_windspeed_obs_avg        ! result
    real(r8_), dimension(24) :: LOS_windspeed_obs_shear      ! result
    real(r8_), dimension(24) :: beta_a_obs_bottom_avg        ! result
    real(r8_), dimension(24) :: beta_a_obs_top_avg           ! result
    real(r8_), dimension(24) :: beta_a_obs_min_avg           ! result
    real(r8_), dimension(24) :: beta_a_obs_max_avg           ! result
    real(r8_), dimension(24) :: beta_a_obs_avg               ! result
    real(r8_), dimension(24) :: beta_a_obs_shear             ! result

    !  #[ init
    error_flag         = no_error

    nullify(p_prof, T_prof, u_prof, v_prof, w_prof)
    nullify(beta_a_prof, sigma_a_prof, beta_m_prof)
    nullify(u_prof_mod, v_prof_mod, los_prof, latlon_datetime)

    Num_Int_Overflows  = 0
    Num_Mie_Core_Fails = 0
    MieCore_failed     = .false.
    nullify(p_prof,T_prof,u_prof,v_prof,w_prof,&
            beta_a_prof,sigma_a_prof,beta_m_prof,los_prof,&
            latlon_datetime)

    LOS_windspeed_obs_top_avg(:)    = 0._r8_
    LOS_windspeed_obs_bottom_avg(:) = 0._r8_
    LOS_windspeed_obs_min_avg(:)    = 0._r8_
    LOS_windspeed_obs_max_avg(:)    = 0._r8_
    LOS_windspeed_obs_avg(:)        = 0._r8_
    LOS_Windspeed_obs_shear(:)      = 0._r8_
    beta_a_obs_top_avg(:)    = 0._r8_
    beta_a_obs_bottom_avg(:) = 0._r8_
    beta_a_obs_min_avg(:)    = 0._r8_
    beta_a_obs_max_avg(:)    = 0._r8_
    beta_a_obs_avg(:)        = 0._r8_
    beta_a_obs_shear(:)      = 0._r8_

    !  #]
    !  #[ load the rangebin definition
    print *,"loading file: rangebin_def_filename = "//&
                      trim(rangebin_def_filename)
    call load_rangebin_definition(rangebin_def_filename,&        ! input
                                  bin_def_Mie,bin_def_Rayleigh,& ! output
                                  error_flag)                    ! output
    if (error_flag .ne. no_error) return

    !call PrintRangebinDef(bin_def_Mie,     "bin_def_Mie")
    !call PrintRangebinDef(bin_def_Rayleigh,"bin_def_Rayleigh")
    !  #]
    !  #[ load all the atm. profiles in the choosen scenario

    print *,"loading atm. DB, atm_db_filename = "//trim(atm_db_filename)
    call load_knmi_atm_db_data(atm_db_filename,          & ! input
                               num_knmi_profiles,        & ! output
                               p_prof,T_prof,            & ! output
                               u_prof,v_prof,w_prof,     & ! output
                               beta_a_prof,sigma_a_prof, & ! output
                               beta_m_prof,hlos_flag,    & ! output
                               latlon_datetime,          & ! output
                               error_flag)                 ! output
    IF (error_flag .ne. no_error) return

    if (DoApplyErrorMultiplier) then
       allocate(u_prof_mod(num_knmi_profiles),&
                los_prof(  num_knmi_profiles)  )
       if (.not. hlos_flag) allocate(v_prof_mod(num_knmi_profiles))
    else
       allocate(los_prof(  num_knmi_profiles)  )
    end if

    do prof_nr=1,num_knmi_profiles

       !print *,"TESTJOS: get_profile_size(u_prof(",prof_nr,")) = ",&
       !      get_profile_size(u_prof(prof_nr)) 
       !if (.not. hlos_flag) then
       !   print *,"TESTJOS: get_profile_size(v_prof(",prof_nr,")) = ",&
       !        get_profile_size(v_prof(prof_nr)) 
       !   print *,"TESTJOS: get_profile_size(w_prof(",prof_nr,")) = ",&
       !        get_profile_size(w_prof(prof_nr)) 
       !end if

       if (DoApplyErrorMultiplier) then
          print *,"applying error multiplier for profile nr ",prof_nr
          !if (missing_real(v(i))) then
          call apply_error_multiplier(u_prof(prof_nr),     & ! input
                                      u_prof_mod(prof_nr), & ! output
                                      error_flag)            ! output
          IF (error_flag .ne. no_error) return
          if (.not. hlos_flag) then
             call apply_error_multiplier(v_prof(prof_nr),     & ! input
                                         v_prof_mod(prof_nr), & ! output
                                         error_flag)            ! output
             IF (error_flag .ne. no_error) return
          end if

          print *,"calculating LOS profile nr ",prof_nr
          call convert_uvw_to_los(u_prof_mod(prof_nr),  & ! input
                                  v_prof_mod(prof_nr),  & ! input
                                  w_prof(prof_nr),      & ! input
                                  hlos_flag,            & ! input
                                  los_prof(prof_nr),    & ! result
                                  error_flag)             ! output
          IF (error_flag .ne. no_error) return
       else
          print *,"calculating LOS profile nr ",prof_nr
          call convert_uvw_to_los(u_prof(prof_nr),  & ! input
                                  v_prof(prof_nr),  & ! input
                                  w_prof(prof_nr),  & ! input
                                  hlos_flag,        & ! input
                                  los_prof(prof_nr),& ! result
                                  error_flag)         ! output
          IF (error_flag .ne. no_error) return
       end if

       ! fromt his point onwards, only the los_prof is used, so
       ! the u,v,w and modified profiles may be deleted
       call delete_profile(u_prof(prof_nr))
       call delete_profile(v_prof(prof_nr))
       call delete_profile(w_prof(prof_nr))
       if (DoApplyErrorMultiplier) then
          call delete_profile(u_prof_mod(prof_nr))
          if (.not. hlos_flag) &
               call delete_profile(v_prof_mod(prof_nr))
       end if
    end do

    !  #]
    !  #[ open result file

    fileunit = get_lun()
    open(unit=fileunit,file=resultfile,status="replace",&
         action="write",form="formatted",err=999)
    write(fileunit,"(a)") &
         "#"//&
         "obs_nr,bin_nr,"//&
         "bottom_alt,top_alt,"//&
         "LOS_windspeed_top,LOS_windspeed_bottom,"//&
         "LOS_windspeed_min,LOS_windspeed_max,"//&
         "LOS_windspeed_avg,LOS_Wind_shear,"//&
         "beta_a_top,beta_a_bottom,"//&
         "beta_a_min,beta_a_max,"//&
         "beta_a_avg,beta_a_shear,"//&
         "Found_PeakLoc, FWHM, Offset,OffsetSub,"//&
         "PeakHeight,ResErr,ValFlag,NumIt,"//&
         "FoundWindSpeed,Windspeed_Error,SNR,"//&
         "InnerLoopIt_minval,InnerLoopIt_maxval,"//&
         "InnerLoopIt_avgval,InnerLoopIt_num_min_vals,"//&
         "latitude,longitude,date,time"
    !  #]
    obs_nr  = 1
    prof_nr = 0
    if (repeat_atm_db_prof_for_all_meas) prof_nr = 1
    meas_nr = 0
    AccdObs(:,:) = 0._r8_
    do_init_obs = .true.
    new_profile = .true.
    if (repeat_atm_db_prof_for_all_meas) then
       NumObs = num_knmi_profiles
    else
       NumObs = 1+(num_knmi_profiles-1)/num_meas_per_accumulation
    end if
    print *,"doing: ",NumObs," observations"
    sim_loop: do 
       !  #[ define the loop logic
       if (repeat_one_profile_many_times) then
          meas_nr = meas_nr+1
          if (meas_nr .gt. num_meas_per_accumulation) then
             meas_nr = 1
             obs_nr  = obs_nr  + 1
             do_init_obs = .true.
          end if
          prof_nr = 1
       else
          if (repeat_atm_db_prof_for_all_meas) then
             meas_nr = meas_nr+1
             if (meas_nr .gt. num_meas_per_accumulation) then
                meas_nr = 1
                prof_nr = prof_nr + 1
                new_profile = .true.
                obs_nr  = obs_nr  + 1
                do_init_obs = .true.
             end if
          else
             meas_nr = meas_nr+1
             prof_nr = prof_nr + 1
             new_profile = .true.
             if (meas_nr .gt. num_meas_per_accumulation) then
                meas_nr = 1
                obs_nr  = obs_nr + 1
                do_init_obs = .true.
             end if
          end if
       end if

       if (repeat_one_profile_many_times) then
          if (obs_nr .gt. single_profile_repeat_count) exit sim_loop
       else
          if (obs_nr .gt. NumObs) exit sim_loop
       end if

       if (do_init_obs) &
            print *,"==== simulating obs_nr:",obs_nr,&
                "using profile: ",prof_nr," [out of ",num_knmi_profiles,"]"

       if (prof_nr .gt. num_knmi_profiles) then
          ! TODO: let is count backward to get more variability
          ! For now: repeat the last profile untill the end of the 
          ! obs. is reached
          prof_nr = num_knmi_profiles
       end if
       !  #]
       !  #[ init
       if (do_init_obs) then
          do_init_obs = .false.
          AccdObs(:,:) = 0._r8_
          call calc_shear_profile(error_flag,init=.true.)
          if (error_flag .ne. no_error) return
       end if
       if ((new_profile) .or. (repeat_one_profile_many_times)) then
          new_profile = .false.
          call calc_shear_profile(error_flag,      & ! output
               bin_def_Mie = bin_def_Mie,          & ! input
               los_prof    = los_prof(prof_nr),    & ! input
               beta_a_prof = beta_a_prof(prof_nr), & ! input
               accumulate  = .true.)                 ! input
           if (error_flag .ne. no_error) return
       end if
       !  #]
       !print *,"==== simulating meas_nr:",meas_nr," obs_nr:",obs_nr,&
       !     "using profile: ",prof_nr," [out of ",num_knmi_profiles,"]"
       !  #[ simulate one measurement
       call simulate_one_measurement(&
                  bin_def_Mie,       & ! input
                  los_prof(prof_nr), & ! input
                  beta_a_prof(prof_nr), & ! input
                  sigma_a_prof(prof_nr),& ! input
                  beta_m_prof(prof_nr), & ! input
                  prof_nr, &              ! input
                  AccdMeasRounded, &      ! result
                  Int_Overflow)           ! result
       !  #]
       
       ! accumulate the spectrum into a single observation
       AccdObs(:,:) = AccdObs(:,:) + AccdMeasRounded(:,:)

       if (display_accd_meas) then
          call display_accd_values(AccdMeasRounded,"accd meas spectrum")
          stop 1
       end if

       if (meas_nr .eq. num_meas_per_accumulation) then
          ! process this observation

          if (display_accd_obs) then
             !if (prof_nr .gt. 12) then
                !call print_profile(sigma_a_prof(prof_nr))
                call print_profile(beta_a_prof(prof_nr))
                call display_accd_values(AccdObs,"accd obs spectrum")
                stop 1
             !end if
          end if

          call calc_shear_profile(error_flag,&
                  bin_def_Mie                 = bin_def_Mie, & ! input
                  LOS_windspeed_obs_top_avg   = LOS_windspeed_obs_top_avg,&
                  LOS_windspeed_obs_bottom_avg= LOS_windspeed_obs_bottom_avg,&
                  LOS_windspeed_obs_min_avg   = LOS_windspeed_obs_min_avg,&
                  LOS_windspeed_obs_max_avg   = LOS_windspeed_obs_max_avg,&
                  LOS_windspeed_obs_avg       = LOS_windspeed_obs_avg,&
                  LOS_windspeed_obs_shear     = LOS_windspeed_obs_shear,&
                  beta_a_obs_top_avg    = beta_a_obs_top_avg,    &
                  beta_a_obs_bottom_avg = beta_a_obs_bottom_avg, &
                  beta_a_obs_min_avg    = beta_a_obs_min_avg,    &
                  beta_a_obs_max_avg    = beta_a_obs_max_avg,    &
                  beta_a_obs_avg        = beta_a_obs_avg,        &
                  beta_a_obs_shear      = beta_a_obs_shear,      &
                  retrieve=.true.)
          if (error_flag .ne. no_error) return

          rangebin_loop: do rangebin_nr=1,bin_def_Mie%nbins ! = 24
             ! process and write the result to the output file
             call process_observation(AccdObs(rangebin_nr,:), &
                     PeakLoc, FWHM, Offset, OffsetSub, PeakHeight, &
                     ResErr, ValFlag, NumIt, SNR,&
                     MieCore_failed, error_flag,&
                     InnerLoopIt_minval,InnerLoopIt_maxval,&
                     InnerLoopIt_avgval,InnerLoopIt_num_min_vals)
             if (error_flag .ne. no_error) return
             
             ! generate some debug output if needed
             if ( (prof_nr .eq. AccdPrintSignal_prof_nr)   .and. &
                  (rangebin_nr .eq. AccdPrintSignal_bin_nr)      ) then
                print *,"DEBUG print for profile ",prof_nr,&
                     " and rangebin ",rangebin_nr,":"
                print *,"AccdMeasRounded(rangebin_nr,1:20) = ",&
                     AccdMeasRounded(rangebin_nr,1:20)
                stop 1
             end if

             if (MieCore_failed) then
                Num_Mie_Core_Fails = Num_Mie_Core_Fails + 1
                cycle rangebin_loop
             end if

             if (DiscardData_with_IntOverflow) then
                ! in case of integer overflow, don't use the data
                ! (result will be garbage)
                if (Int_Overflow(rangebin_nr)) then
                   Num_Int_Overflows = Num_Int_Overflows+1
                   cycle rangebin_loop
                end if
             end if

             call write_result(fileunit, bin_def_Mie,&
                  obs_nr, rangebin_nr, &
                  LOS_windspeed_obs_top_avg(rangebin_nr),&
                  LOS_windspeed_obs_bottom_avg(rangebin_nr),&
                  LOS_windspeed_obs_min_avg(rangebin_nr),&
                  LOS_windspeed_obs_max_avg(rangebin_nr),&
                  LOS_windspeed_obs_avg(rangebin_nr),&
                  LOS_windspeed_obs_shear(rangebin_nr), &
                  beta_a_obs_top_avg(rangebin_nr), &
                  beta_a_obs_bottom_avg(rangebin_nr), &
                  beta_a_obs_min_avg(rangebin_nr), &
                  beta_a_obs_max_avg(rangebin_nr), &
                  beta_a_obs_avg(rangebin_nr), &
                  beta_a_obs_shear(rangebin_nr), &
                  PeakLoc, FWHM, Offset, OffsetSub, PeakHeight, &
                  ResErr, ValFlag, NumIt, SNR,&
                  InnerLoopIt_minval,InnerLoopIt_maxval,&
                  InnerLoopIt_avgval,InnerLoopIt_num_min_vals,&
                  latlon_datetime(prof_nr)%latitude,&
                  latlon_datetime(prof_nr)%longitude,&
                  latlon_datetime(prof_nr)%date,&
                  latlon_datetime(prof_nr)%time)

          end do rangebin_loop
       end if

    end do sim_loop

    ! close result file
    close(unit=fileunit)
    call free_lun(fileunit)

    print *,"simulated num cases: ",24*num_knmi_profiles
    print *,"discarded cases due to integer overflow: ",Num_Int_Overflows
    print *,"discarded cases due to MieCore failure: ",Num_Mie_Core_Fails,&
         " [usually due to zero signal]"
    print *,"test atm_db_scan done"

    !  #[ clean up
    profile_loop2: do prof_nr=1,num_knmi_profiles
       call delete_profile(p_prof(prof_nr))
       call delete_profile(T_prof(prof_nr))
       call delete_profile(beta_a_prof(prof_nr))
       call delete_profile(sigma_a_prof(prof_nr))
       call delete_profile(beta_m_prof(prof_nr))
       call delete_profile(los_prof(prof_nr))
       ! these have already been deleted in the top of the program
       ! (they are only needed to get the los profile)
       !call delete_profile(u_prof(prof_nr))
       !call delete_profile(v_prof(prof_nr))
       !call delete_profile(w_prof(prof_nr))
       !if (DoApplyErrorMultiplier) then
       !   call delete_profile(u_prof_mod(prof_nr))
       !   call delete_profile(v_prof_mod(prof_nr))
       !end if
    end do profile_loop2
    deallocate(p_prof,T_prof,u_prof,v_prof,w_prof,&
               beta_a_prof,sigma_a_prof,beta_m_prof,los_prof,&
               latlon_datetime)
    if (DoApplyErrorMultiplier) then
       deallocate(u_prof_mod,v_prof_mod)
    end if

    call DeleteRangebinDef(bin_def_Mie)
    call DeleteRangebinDef(bin_def_Rayleigh)
    !  #]
    return
    !  #[ error handlers
999 print *,"error opening resultfile: "//trim(resultfile)  
    error_flag = error_opening_file
    return
    !  #]
  end subroutine do_atm_db_scan
    !  #]
  subroutine display_accd_values(Accd,title)
    !  #[
    real(r8_), dimension(24,numACCDCols), intent(in) :: Accd
    character(len=*), intent(in) :: title

    ! local variables
    type(gp_plot_type) :: gp
    character(len=50)  :: legend_str
    integer            :: rangebin_nr, i

    call gp_init_plot(gp,error_flag,output_format="png")
    call gp_set_plot_property(gp,error_flag,&
         title=title,&
         xrange=(/2._r8_,19._r8_/),&
! use this to zoom in on the noisy bins on top
!         yrange=(/0._r8_,3500._r8_/))
         yrange=(/0._r8_,1000._r8_/))
!         yrange=(/minval(Accd(:,3:18))-1,&
!                  maxval(Accd(:,3:18))+1/))
    
    do rangebin_nr=1,24
       write(legend_str,"(a,i2)") "Rangebin ",rangebin_nr
       call gp_add_dataset(gp,&
            (/ (real(i,r8_),i=3,18) /),&
            Accd(rangebin_nr,3:18),&
            error_flag,&
            name=trim(legend_str),&
            datastyle=DataStyle_LinesPoints)
       print *,"rangebin ",rangebin_nr,"maxval-minval = ",&
            maxval(Accd(rangebin_nr,3:18))-&
            minval(Accd(rangebin_nr,3:18))
    end do
    
    call gp_create_plot(gp,"Testplot",error_flag)
    call gp_close_plot(gp)
    !stop 1
  end subroutine display_accd_values
    !  #]
  subroutine simulate_one_measurement(bin_def_Mie, los_prof,&
                 beta_a_prof, sigma_a_prof, beta_m_prof, prof_nr, &
                 AccdMeasRounded, Int_Overflow)
    !  #[
    implicit none
    type(rangebin_definition), intent(in)    :: bin_def_Mie  ! input
    type(profile_type), intent(inout) :: los_prof     ! input
    type(profile_type), intent(inout) :: beta_a_prof  ! input
    type(profile_type), intent(inout) :: sigma_a_prof ! input
    type(profile_type), intent(inout) :: beta_m_prof  ! input
    integer,            intent(in)    :: prof_nr      ! input
    real(r8_), dimension(24,numACCDCols), &
                              intent(out) :: AccdMeasRounded      ! result
    logical,   dimension(24), intent(out) :: Int_Overflow         ! result

    ! local variables
    real(r8_), dimension(24,numACCDCols), save :: AccdMeas
    real(r8_), dimension(numACCDCols) :: subbin_AccdMeas
    real(r8_) :: z, LOS_windspeed
    integer   :: num_subrangebins, i
    real(r8_) :: alt_bottom, alt_top, alt_step
    real(r8_) :: subbin_top, subbin_bottom
    real(r8_) :: AtmPeakHeight, AtmPeakPos
    logical   :: end_reached
    real(r8_) :: scatt_signal_top, detected_signal
    real(r8_) :: lidar_signal_bottom, lidar_signal_top
    real(r8_) :: two_way_layer_transm, summed_two_way_transm
    real(r8_) :: rangebin_size, subbin_size

    integer, save :: prev_prof_nr = -1

    ! step through the atmosphere above the rangebins
    ! to estimate extinction above the highest rangebin
    ! (only important if there is variability in the atm. db above
    ! the highest rangebin, which is rare, but may occur, especially
    ! if the upperMie bin is not very high)

    ! Note: only do the expensive atmospheric propagation in case
    ! the profile number differs from the previous profile number.
    ! If it remains the same it is safe to reuse the saved AccdMeas
    ! array.
    ! Note also that the call to DiscretizeSpectrum cannot be skipped because
    ! that one adds the noise, which should be different from call to call !!!!

    if (prev_prof_nr .ne. prof_nr) then
       ! set integration boundaries
       alt_top    = alt_top_of_atmosphere
       alt_bottom = bin_def_Mie%top_altitude(1)
       alt_step   = above_rangebin_alt_step
       lidar_signal_top = lidar_signal_above_atmosphere
       call propagate_signal(lidar_signal_top, lidar_signal_bottom,&
                             scatt_signal_top, two_way_layer_transm, &
                             beta_a_prof,&
                             sigma_a_prof,&
                             beta_m_prof,&
                             alt_top,alt_bottom,alt_step)
       !print *,"alt_top:    ",alt_top,   &
       !     " lidar_signal_top: ",lidar_signal_top
       !print *,"alt_bottom: ",alt_bottom,&
       !     " lidar_signal_bottom: ",lidar_signal_bottom
       !print *,"scatt_signal_top: ",scatt_signal_top,&
       !     " two_way_layer_transm: ",two_way_layer_transm
       
       ! for each rangebin starting from the top:
       lidar_signal_top = lidar_signal_bottom
       alt_step         = sub_rangebin_alt_step
       summed_two_way_transm = two_way_layer_transm
       AccdMeasRounded(:,:) = 0._r8_
       
       rangebin_loop: do i=1,bin_def_Mie%nbins ! = 24
          alt_top    = bin_def_Mie%top_altitude(i)
          alt_bottom = bin_def_Mie%bottom_altitude(i)
          rangebin_size = (alt_top-alt_bottom)
          detected_signal = 0._r8_
          subbin_top      = alt_top
          
          ! step through the rangebin in small steps (50 m subrangebins)
          end_reached = .false.
          num_subrangebins = 0
          AccdMeas(i,:)    = 0._r8_
          subrangebin_loop: do 
             subbin_bottom = subbin_top - alt_step
             if (subbin_bottom .le. alt_bottom) end_reached=.true.
             if (subbin_bottom .lt. alt_bottom) subbin_bottom=alt_bottom
             subbin_size = (subbin_top-subbin_bottom)
             num_subrangebins = num_subrangebins + 1
             
             call propagate_signal(lidar_signal_top, lidar_signal_bottom,&
                      scatt_signal_top, two_way_layer_transm, &
                      beta_a_prof,&
                      sigma_a_prof,beta_m_prof,&
                      subbin_top,subbin_bottom,alt_step)
             !print *,"subbin_top:    ",subbin_top,   &
             !     " lidar_signal_top: ",lidar_signal_top
             !print *,"subbin_bottom: ",subbin_bottom,&
             !     " lidar_signal_bottom: ",lidar_signal_bottom
             !print *,"scatt_signal_top: ",scatt_signal_top,&
             !     " two_way_layer_transm: ",two_way_layer_transm
             
             detected_signal = scatt_signal_top*summed_two_way_transm
             
             summed_two_way_transm = summed_two_way_transm*two_way_layer_transm
             !print *,"summed_two_way_transm: ",summed_two_way_transm, &
             !     " detected_signal = ",detected_signal
             
             ! get the altitude to be used to retrieve hlos and beta_a
             z = 0.5_r8_*(subbin_bottom+subbin_top)
             
             ! get the LOS windspeed
             LOS_windspeed = interpolate(los_prof, z)
             AtmPeakHeight = detected_signal*AtmPeakNormFactor
             
             if (detected_signal .gt. 1.) &
                  print *,"Warning signal above 1! detected_signal = ",&
                          detected_signal," AtmPeakHeight = ",AtmPeakHeight
             
             subbin_AccdMeas(:) = 0._r8_
             call simulate_spectrum(subbin_AccdMeas, & ! output
                                    error_flag, &      ! output
                                    AtmPeakPos, &      ! output
                                    LOS_windspeed, &   ! input
                                    AtmPeakHeight)     ! input
             if (error_flag .ne. no_error) return
             
             ! accumulate the spectra for all subrangebins inside this rangebin
             ! use the subbin size weighting factor
             ! Note that the actual signal level is already applied through
             ! the AtmPeakHeight parameter in the simulate_spectrum() call
             AccdMeas(i,:) = AccdMeas(i,:) + &
                             subbin_AccdMeas(:)*subbin_size
             
             !print *,"TESTJOS: subbin_AccdMeas(:) = ",subbin_AccdMeas(:)
             !print *,"TESTJOS: AccdMeas(i,:) = ",AccdMeas(i,:)
             !print *,"subbin_size = ",subbin_size
             
             if (end_reached) exit subrangebin_loop
             lidar_signal_top = lidar_signal_bottom
             subbin_top = subbin_bottom

             !print *,"TESTJOS: lidar_signal_top = ",lidar_signal_top
          end do subrangebin_loop
          
          ! normalize using rangebin thickness, because subbin thickness was
          ! used as weighting factor within the subbin loop
          AccdMeas(i,:) = AccdMeas(i,:)/rangebin_size
          
          !if (maxval(AccdMeas(i,:)) .gt. 100.)&
          !     print *,"max(AccdMeas(i,:)) = ",maxval(AccdMeas(i,:))

       end do rangebin_loop
    !else
    !   print *,"skipping atm. propagation and spectrum simulation"
    end if

    rangebin_loop2: do i=1,bin_def_Mie%nbins ! = 24
       !BackgroundLevel = defined as parameter for now
       call DiscretizeSpectrum(AccdMeasRounded(i,:), &  ! output
                               AccdMeas(i,:),&          ! input
                               BackgroundLevel, &       ! input
                               Int_Overflow(i), &       ! output
                               error_flag)              ! output
       if (error_flag .ne. no_error) return
    end do rangebin_loop2

    ! save the prof_nr for next time
    prev_prof_nr = prof_nr

  end subroutine simulate_one_measurement
    !  #]
  subroutine calc_shear_profile(error_flag, &
                                bin_def_Mie,los_prof,beta_a_prof,&
                                LOS_windspeed_obs_top_avg, &
                                LOS_windspeed_obs_bottom_avg,&
                                LOS_windspeed_obs_min_avg, &
                                LOS_windspeed_obs_max_avg, &
                                LOS_windspeed_obs_avg,     &
                                LOS_windspeed_obs_shear,   &
                                beta_a_obs_top_avg,        &
                                beta_a_obs_bottom_avg,     &
                                beta_a_obs_min_avg,        &
                                beta_a_obs_max_avg,        &
                                beta_a_obs_avg,            &
                                beta_a_obs_shear,          &
                                init,accumulate,retrieve)
    !  #[
    implicit none

    !  #[ interface
    integer, intent(out) :: error_flag
    type(rangebin_definition), optional, intent(in) :: bin_def_Mie ! input
    type(profile_type),        optional, intent(in) :: los_prof    ! input
    type(profile_type),        optional, intent(in) :: beta_a_prof ! input
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_top_avg    ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_bottom_avg ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_min_avg    ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_max_avg    ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_avg        ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: LOS_windspeed_obs_shear      ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_top_avg      ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_bottom_avg   ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_min_avg      ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_max_avg      ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_avg          ! result
    real(r8_), dimension(24), &
         optional, intent(out) :: beta_a_obs_shear        ! result
    logical, optional, intent(in) :: init       ! input switch
    logical, optional, intent(in) :: accumulate ! input switch
    logical, optional, intent(in) :: retrieve   ! input switch
    !  #]
    !  #[ local variables
    integer   :: i, num_subrangebins
    real(r8_) :: alt_top, alt_bottom, rangebin_size, z
    real(r8_) :: subbin_top, subbin_bottom, alt_step, subbin_size
    logical   :: end_reached
    real(r8_) :: LOS_windspeed
    real(r8_) :: LOS_windspeed_meas_bottom
    real(r8_) :: LOS_windspeed_meas_top
    real(r8_) :: LOS_windspeed_meas_min
    real(r8_) :: LOS_windspeed_meas_max
    real(r8_) :: LOS_windspeed_binavg
    real(r8_) :: LOS_windspeed_binsum
    real(r8_) :: beta_a
    real(r8_) :: beta_a_meas_bottom
    real(r8_) :: beta_a_meas_top
    real(r8_) :: beta_a_meas_min
    real(r8_) :: beta_a_meas_max
    real(r8_) :: beta_a_binavg
    real(r8_) :: beta_a_binsum
    !  #]
    !  #[ local saved variables
    integer, save :: num_measurements = 0
    logical, save :: is_initialised   = .false.
    real(r8_), dimension(24), save :: LOS_windspeed_meas_bottom_sum
    real(r8_), dimension(24), save :: LOS_windspeed_meas_top_sum
    real(r8_), dimension(24), save :: LOS_windspeed_meas_min_sum
    real(r8_), dimension(24), save :: LOS_windspeed_meas_max_sum
    real(r8_), dimension(24), save :: LOS_windspeed_meas_sum
    real(r8_), dimension(24), save :: beta_a_meas_bottom_sum
    real(r8_), dimension(24), save :: beta_a_meas_top_sum
    real(r8_), dimension(24), save :: beta_a_meas_min_sum
    real(r8_), dimension(24), save :: beta_a_meas_max_sum
    real(r8_), dimension(24), save :: beta_a_meas_sum
    !  #]

    error_flag = no_error
    if (present(init)) then
       !  #[
       !print *,"testjos: calc_shear_profile: init"
       if (.not. init) then 
          print *,"error in calc_shear_profile:"
          print *,"init switch should be set to true if it is present"
          error_flag = error_programming
          return
       end if

       is_initialised   = .true.
       num_measurements = 0

       LOS_windspeed_meas_top_sum(:)    = 0._r8_
       LOS_windspeed_meas_bottom_sum(:) = 0._r8_
       LOS_windspeed_meas_min_sum(:)    = 0._r8_
       LOS_windspeed_meas_max_sum(:)    = 0._r8_
       LOS_windspeed_meas_sum(:)        = 0._r8_

       beta_a_meas_top_sum(:)    = 0._r8_
       beta_a_meas_bottom_sum(:) = 0._r8_
       beta_a_meas_min_sum(:)    = 0._r8_
       beta_a_meas_max_sum(:)    = 0._r8_
       beta_a_meas_sum(:)        = 0._r8_

       !  #]
    end if

    if (present(accumulate)) then
       !  #[
       !print *,"testjos: calc_shear_profile: accumulate"
       if (.not. accumulate) then 
          print *,"error in calc_shear_profile:"
          print *,"accumulate switch should be set to true if it is present"
          error_flag = error_programming
          return
       end if
       if (.not. present(bin_def_Mie)) then
          print *,"error in calc_shear_profile:"
          print *,"bin_def_Mie should be present as parameter when"
          print *,"the accumulate switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. is_initialised) then
          print *,"error in calc_shear_profile:"
          print *,"This routine should be initialised by calling it with the"
          print *,"init flag, before trying to accumulate data in it..."
          error_flag = error_programming
          return
       end if

       ! count how many accumulations we have
       num_measurements = num_measurements + 1

       alt_step = sub_rangebin_alt_step
       rangebin_loop: do i=1,bin_def_Mie%nbins ! = 24
          alt_top    = bin_def_Mie%top_altitude(i)
          alt_bottom = bin_def_Mie%bottom_altitude(i)
          rangebin_size = (alt_top-alt_bottom)
          subbin_top      = alt_top

          ! step through the rangebin in small steps (50 m subrangebins)
          end_reached = .false.
          num_subrangebins = 0
          LOS_windspeed_meas_top    = 0._r8_
          LOS_windspeed_meas_bottom = 0._r8_
          LOS_windspeed_meas_min    =  999._r8_
          LOS_windspeed_meas_max    = -999._r8_
          LOS_windspeed_binsum      = 0._r8_

          beta_a_meas_top    = 0._r8_
          beta_a_meas_bottom = 0._r8_
          beta_a_meas_min    =  999._r8_
          beta_a_meas_max    = -999._r8_
          beta_a_binsum      = 0._r8_

          subrangebin_loop: do 
             subbin_bottom = subbin_top - alt_step
             if (subbin_bottom .le. alt_bottom) end_reached=.true.
             if (subbin_bottom .lt. alt_bottom) subbin_bottom=alt_bottom
             subbin_size = (subbin_top-subbin_bottom)
             num_subrangebins = num_subrangebins + 1
             ! get the altitude to be used to retrieve hlos and beta_a
             z = 0.5_r8_*(subbin_bottom+subbin_top)
             LOS_windspeed = interpolate(los_prof, z)

             if (num_subrangebins .eq. 1) &
                  LOS_windspeed_meas_top = LOS_windspeed
             LOS_windspeed_meas_bottom = LOS_windspeed
             
             if (LOS_windspeed .lt. LOS_windspeed_meas_min) &
                  LOS_windspeed_meas_min = LOS_windspeed
             if (LOS_windspeed .gt. LOS_windspeed_meas_max) &
                  LOS_windspeed_meas_max = LOS_windspeed

             LOS_windspeed_binsum = &
                  LOS_windspeed_binsum + LOS_windspeed*subbin_size

             ! get the aerosol backscatter value
             beta_a = interpolate(beta_a_prof,z)

             beta_a_meas_bottom = beta_a
             if (num_subrangebins .eq. 1) beta_a_meas_top = beta_a
          
             if (beta_a .gt. beta_a_meas_max) beta_a_meas_max = beta_a
             if (beta_a .lt. beta_a_meas_min) beta_a_meas_min = beta_a
             beta_a_binsum = beta_a_binsum + beta_a*subbin_size       

             if (end_reached) exit subrangebin_loop
             subbin_top = subbin_bottom
          end do subrangebin_loop

          LOS_windspeed_meas_top_sum(i) = &
               LOS_windspeed_meas_top_sum(i) + LOS_windspeed_meas_top
          LOS_windspeed_meas_bottom_sum(i) = &
               LOS_windspeed_meas_bottom_sum(i) + LOS_windspeed_meas_bottom
          LOS_windspeed_meas_min_sum(i) = &
               LOS_windspeed_meas_min_sum(i) + LOS_windspeed_meas_min
          LOS_windspeed_meas_max_sum(i) = &
               LOS_windspeed_meas_max_sum(i) + LOS_windspeed_meas_max

          LOS_windspeed_binavg = LOS_windspeed_binsum/rangebin_size
          LOS_windspeed_meas_sum(i) = &
               LOS_windspeed_meas_sum(i) + LOS_windspeed_binavg

          beta_a_meas_top_sum(i) = &
               beta_a_meas_top_sum(i) + beta_a_meas_top
          beta_a_meas_bottom_sum(i) = &
               beta_a_meas_bottom_sum(i) + beta_a_meas_bottom
          beta_a_meas_min_sum(i) = &
               beta_a_meas_min_sum(i) + beta_a_meas_min
          beta_a_meas_max_sum(i) = &
               beta_a_meas_max_sum(i) + beta_a_meas_max
          beta_a_binavg = beta_a_binsum/rangebin_size               
          beta_a_meas_sum(i) = &
               beta_a_meas_sum(i) + beta_a_binavg

       end do rangebin_loop

       !  #]
    end if

    if (present(retrieve)) then
       !  #[
       !print *,"testjos: calc_shear_profile: retrieve"
       if (.not. retrieve) then 
          print *,"error in calc_shear_profile:"
          print *,"retrieve switch should be set to true if it is present"
          error_flag = error_programming
          return
       end if
       if (.not. present(bin_def_Mie)) then
          print *,"error in calc_shear_profile:"
          print *,"bin_def_Mie should be present as parameter when"
          print *,"the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_bottom_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_bottom_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_top_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_top_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_min_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_min_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_max_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_max_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(LOS_windspeed_obs_shear)) then
          print *,"error in calc_shear_profile:"
          print *,"LOS_windspeed_obs_shear should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(beta_a_obs_top_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"beta_a_obs_top_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(beta_a_obs_bottom_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"beta_a_obs_bottom_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(beta_a_obs_min_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"beta_a_obs_min_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(beta_a_obs_max_avg)) then
          print *,"error in calc_shear_profile:"
          print *,"beta_a_obs_max_avg should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if
       if (.not. present(beta_a_obs_shear)) then
          print *,"error in calc_shear_profile:"
          print *,"beta_a_obs_shear should be present as parameter"
          print *,"when the retrieve switch is set!"
          error_flag = error_programming
          return
       end if

       ! take for the observation the average of all measurement results
       LOS_windspeed_obs_bottom_avg(:) = &
            LOS_windspeed_meas_bottom_sum(:)/num_measurements
       LOS_windspeed_obs_top_avg(:) = &
            LOS_windspeed_meas_top_sum(:)/num_measurements
       LOS_windspeed_obs_min_avg(:) = &
            LOS_windspeed_meas_min_sum(:)/num_measurements
       LOS_windspeed_obs_max_avg(:) = &
            LOS_windspeed_meas_max_sum(:)/num_measurements
       LOS_windspeed_obs_avg(:) = &
            LOS_windspeed_meas_sum(:)/num_measurements

!if (maxval(LOS_windspeed_obs_avg) .gt. 1.e25) then
!   print *,"TESTJOS: LOS_windspeed_obs_avg = ",LOS_windspeed_obs_avg
!   print *,"TESTJOS: LOS_windspeed_meas_sum = ",LOS_windspeed_meas_sum
!   print *,"TESTJOS: num_measurements = ",num_measurements
!stop 1
!end if

       beta_a_obs_top_avg(:)    = beta_a_meas_top_sum(:)/num_measurements
       beta_a_obs_bottom_avg(:) = beta_a_meas_bottom_sum(:)/num_measurements
       beta_a_obs_min_avg(:)    = beta_a_meas_min_sum(:)/num_measurements
       beta_a_obs_max_avg(:)    = beta_a_meas_max_sum(:)/num_measurements
       beta_a_obs_avg(:)        = beta_a_meas_sum(:)/num_measurements

       rangebin_loop2: do i=1,bin_def_Mie%nbins ! = 24
          !print *,"filling shear dfor bin ",i
          alt_top    = bin_def_Mie%top_altitude(i)
          alt_bottom = bin_def_Mie%bottom_altitude(i)
          rangebin_size = (alt_top-alt_bottom)
          LOS_windspeed_obs_shear(i) = &
            calc_shear(LOS_windspeed_obs_bottom_avg(i),&
                       LOS_windspeed_obs_top_avg(i),&
                       LOS_windspeed_obs_min_avg(i),&
                       LOS_windspeed_obs_max_avg(i),&
                       rangebin_size,"LOS_windspeed",&
                       ShearWarning)
          beta_a_obs_shear(i) = &
            calc_shear(beta_a_obs_bottom_avg(i),&
                       beta_a_obs_top_avg(i),&
                       beta_a_obs_min_avg(i),&
                       beta_a_obs_max_avg(i),&
                       rangebin_size,"beta_a",&
                       ShearWarning)              
       end do rangebin_loop2

        !  #]
    end if

  end subroutine calc_shear_profile
    !  #]
  subroutine process_observation(AccdObs,&
                PeakLoc, FWHM, Offset, OffsetSub, PeakHeight, &
                ResErr, ValFlag, NumIt, SNR, MieCore_failed, error_flag,&
                InnerLoopIt_minval,InnerLoopIt_maxval,&
                InnerLoopIt_avgval,InnerLoopIt_num_min_vals)
    !  #[
    implicit none
    real(r8_), dimension(numACCDCols) :: AccdObs
    ! results reported by the ComputeMieResponse SimpleMieCoreCall routine
    real(r8_), intent(out) :: PeakLoc
    real(r8_), intent(out) :: FWHM
    real(r8_), intent(out) :: Offset
    real(r8_), intent(out) :: OffsetSub
    real(r8_), intent(out) :: PeakHeight
    real(r8_), intent(out) :: ResErr
    logical,   intent(out) :: ValFlag
    integer,   intent(out) :: NumIt
    real(r8_), intent(out) :: SNR
    logical,   intent(out) :: MieCore_failed
    integer,   intent(out) :: error_flag
    integer,   intent(out) :: InnerLoopIt_minval       ! output
    integer,   intent(out) :: InnerLoopIt_maxval       ! output
    real(r8_), intent(out) :: InnerLoopIt_avgval       ! output
    integer,   intent(out) :: InnerLoopIt_num_min_vals ! output


    ! local variables: none

    call Calc_SNR(AccdObs,&          ! input
                  BackgroundLevel, & ! input
                  SNR,    &   ! output
                  error_flag) ! output
    if (error_flag .ne. no_error) return

    MieCore_failed = .false.
    call SimpleMieCoreCall(AccdObs,&                 ! input
                           PeakLoc,FWHM,Offset,&     ! output
                           OffsetSub,PeakHeight,&    ! output
                           ResErr,ValFlag,NumIt,&    ! output
                           error_flag,&              ! output
                           InnerLoopIt_minval,&      ! output
                           InnerLoopIt_maxval,&      ! output
                           InnerLoopIt_avgval,&      ! output
                           InnerLoopIt_num_min_vals) ! output
    if (error_flag .ne. no_error) then
       ! handle Mie Core errors.
       ! remember that this routine will generate errors when
       ! for example all bins have the same photon count
       ! (this happends for instance when the Mie signal 
       ! is zero and noise is switched off)
       print *,"NO Mie Core result"
       MieCore_failed = .true.
       error_flag = no_error
    end if
    
  end subroutine process_observation
    !  #]
  subroutine write_result(fileunit, bin_def_Mie,&
                obs_nr, rangebin_nr, &
                LOS_windspeed_top, LOS_windspeed_bottom,&
                LOS_windspeed_min, LOS_windspeed_max,&
                LOS_windspeed_avg, LOS_Windspeed_shear, &
                beta_a_top, beta_a_bottom, beta_a_min, &
                beta_a_max, beta_a_avg, beta_a_shear, &
                PeakLoc, FWHM, Offset, OffsetSub, PeakHeight, &
                ResErr, ValFlag, NumIt, SNR, &
                InnerLoopIt_minval,InnerLoopIt_maxval,&
                InnerLoopIt_avgval,InnerLoopIt_num_min_vals,&
                latitude,longitude,date,time)
    !  #[
    implicit none
    integer,   intent(in)  :: fileunit     ! input
    type(rangebin_definition), &
               intent(in)  :: bin_def_Mie  ! input
    integer,   intent(in)  :: obs_nr       ! input
    integer,   intent(in)  :: rangebin_nr  ! input
    ! atmospheric properties
    real(r8_), intent(in)  :: LOS_windspeed_top
    real(r8_), intent(in)  :: LOS_windspeed_bottom
    real(r8_), intent(in)  :: LOS_windspeed_min
    real(r8_), intent(in)  :: LOS_windspeed_max
    real(r8_), intent(in)  :: LOS_windspeed_avg
    real(r8_), intent(in)  :: LOS_windspeed_shear
    real(r8_), intent(in)  :: beta_a_top
    real(r8_), intent(in)  :: beta_a_bottom
    real(r8_), intent(in)  :: beta_a_min
    real(r8_), intent(in)  :: beta_a_max
    real(r8_), intent(in)  :: beta_a_avg
    real(r8_), intent(in)  :: beta_a_shear
    ! results reported by the ComputeMieResponse SimpleMieCoreCall routine
    real(r8_), intent(in)  :: PeakLoc
    real(r8_), intent(in)  :: FWHM
    real(r8_), intent(in)  :: Offset
    real(r8_), intent(in)  :: OffsetSub
    real(r8_), intent(in)  :: PeakHeight
    real(r8_), intent(in)  :: ResErr
    logical,   intent(in)  :: ValFlag
    integer,   intent(in)  :: NumIt
    ! additional signal properties
    real(r8_), intent(in)  :: SNR
    ! experimental Mie Core outputs
    integer,   intent(in) :: InnerLoopIt_minval
    integer,   intent(in) :: InnerLoopIt_maxval
    real(r8_), intent(in) :: InnerLoopIt_avgval
    integer,   intent(in) :: InnerLoopIt_num_min_vals
    real(r8_), intent(in) :: latitude
    real(r8_), intent(in) :: longitude
    integer,   intent(in) :: date
    integer,   intent(in) :: time

    ! local variables
    real(r8_) :: alt_bottom, alt_top
    real(r8_) :: FoundWindSpeed, Windspeed_Error

    alt_top    = bin_def_Mie%top_altitude(rangebin_nr)
    alt_bottom = bin_def_Mie%bottom_altitude(rangebin_nr)

    FoundWindSpeed = (PeakLoc-10.5)*PeakPos_to_LosWind
    Windspeed_Error = LOS_windspeed_avg - FoundWindSpeed
       
    !print "(a,f6.2,a,f5.2,a,f10.2,a,a,f10.2,a)","SNR = ",SNR,&
    !     " MieCore PeakLoc = ",PeakLoc,&
    !     " FoundWindSpeed = ",FoundWindSpeed," [m/s]",&
    !     " windspeed error = ",Windspeed_Error," [m/s]"
    !print *,"SNR = ",SNR,&
    !     " MieCore PeakLoc = ",PeakLoc,&
    !     " FoundWindSpeed = ",FoundWindSpeed," [m/s]",&
    !     " LOS_windspeed_avg = ",LOS_windspeed_avg," [m/s]",&
    !     " windspeed error = ",Windspeed_Error," [m/s]"
    
    ! write keyresults to an output file 
    ! for all simulated cases
    
    write(fileunit,&
         "(2(i4,1x),20(es10.3,1x),l1,1x,i2,1x,3(es10.3,1x),"//&
         "i2,1x,i3,1x,f7.4,1x,i2,2(1x,f8.2),1x,i8,1x,i6.6)") &
         obs_nr,rangebin_nr, &  ! observation and rangebin number
         alt_bottom,& ! bottom alt. for this rangebin
         alt_top,&    ! top alt. for this rangebin
         LOS_windspeed_top,     & ! derived from simulation input
         LOS_windspeed_bottom,  & ! derived from simulation input
         LOS_windspeed_min,     & ! derived from simulation input
         LOS_windspeed_max,     & ! derived from simulation input
         LOS_windspeed_avg,     & ! derived from simulation input
         LOS_windspeed_shear,   & ! derived from simulation input
         beta_a_top,    & ! derived from simulation input
         beta_a_bottom, & ! derived from simulation input
         beta_a_min,    & ! derived from simulation input
         beta_a_max,    & ! derived from simulation input
         beta_a_avg,    & ! derived from simulation input
         beta_a_shear,  & ! derived from simulation input
         PeakLoc,    & ! Mie Core output
         FWHM,       & ! Mie Core output
         Offset,     & ! Mie Core output
         OffsetSub,  & ! Mie Core output
         PeakHeight, & ! Mie Core output
         ResErr,     & ! Mie Core output
         ValFlag,    & ! Mie Core output
         NumIt,      & ! Mie Core output
         FoundWindSpeed, & ! derived from Mie Core Output
         Windspeed_Error,& ! derived from Mie Core Output
         SNR,            & ! derived from spectrum
         InnerLoopIt_minval, &       ! Experimental Mie Core Output
         InnerLoopIt_maxval, &       ! Experimental Mie Core Output
         InnerLoopIt_avgval, &       ! Experimental Mie Core Output
         InnerLoopIt_num_min_vals, & ! Experimental Mie Core Output
         latitude, &   ! meta-data
         longitude, &  ! meta-data
         date, &       ! meta-data
         time          ! meta-data

  end subroutine write_result
    !  #]
  subroutine Init_Transmission_Curves()
    !  #[
    ! outputs are the global arrays:
    !    f,wavelength,Fizeau_transmission

    ! local variables and parameters:
    implicit none
    integer :: i,j,col
    real(r8_) :: Laser_Freq, Start_Freq, End_Freq, Freq_Step
    real(r8_) :: Center_Fiz_Freq_This_Col, Center_Fiz_Wavelength_This_Col
    real(r8_) :: Fiz_FSR_Wavelength, Fiz_FWHM_Wavelength
    real(r8_) :: sub_ACCD_Wavelen_step
    real(r8_) :: Start_Fiz_Wavelength_This_Col, Start_Fiz_Freq_This_Col
    real(r8_) :: End_Fiz_Wavelength_This_Col, End_Fiz_Freq_This_Col

    ! nullify the pointers
    nullify(f,wavelength,Fizeau_transmission)

    allocate(f(nsteps), wavelength(nsteps),&
             Fizeau_transmission(16,nsteps) )

    ! simulated frequency range
    Laser_Freq = wavelen_to_freq(Laser_Wavelength)
    Start_Freq = Laser_Freq + min_freq_diff ! = -1.0 [GHz]
    End_Freq   = Laser_Freq + max_freq_diff ! =  1.0 [GHz]
    Freq_Step  = (End_Freq-Start_Freq)/(nsteps-1)

    !  calculate the frequency and wavelength arrays
    DO i=1,nsteps
       f(i)          = Start_Freq + (i-1)*Freq_Step
       wavelength(i) = freq_to_wavelen(f(i))
    END DO

    ! convert FSR and FWHM to wavelength range
    Fiz_FSR_Wavelength  = freq_range_to_wavelen_range(Laser_Freq,Fiz_FSR_Freq)
    Fiz_FWHM_Wavelength = freq_range_to_wavelen_range(Laser_Freq,Fiz_FWHM_Freq)

    col_loop: DO col=1,16
       ! determine the center, start and end frequency for this column
       Center_Fiz_Freq_This_Col = &
            Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn) + Laser_Freq
       Start_Fiz_Freq_This_Col = &
            Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn-0.5_r8_) + Laser_Freq
       End_Fiz_Freq_This_Col   = &
            Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn+0.5_r8_) + Laser_Freq

       ! determine the corresponding wavelengths
       Center_Fiz_Wavelength_This_Col = &
            freq_to_wavelen(Center_Fiz_Freq_This_Col)
       Start_Fiz_Wavelength_This_Col  = &
            freq_to_wavelen(Start_Fiz_Freq_This_Col)
       End_Fiz_Wavelength_This_Col    = &
            freq_to_wavelen(End_Fiz_Freq_This_Col)

       ! define the wavelength step needed to take 10 steps 
       ! along the width of the ACCD column
       sub_ACCD_Wavelen_step = &
            (End_Fiz_Wavelength_This_Col-Start_Fiz_Wavelength_This_Col)/&
            (n_sub_ACCD_Wavelen_steps-1)

       ! calculate transmission using the airy function
       DO i=1,nsteps
          if (n_sub_ACCD_Wavelen_steps .eq. 1) then
             Fizeau_transmission(col,i)   = &
                  airy(Center_Fiz_Wavelength_This_Col,&
                       Fiz_FSR_Wavelength,&
                       Fiz_FWHM_Wavelength,&
                       wavelength(i))
          else
             Fizeau_transmission(col,i) = 0._r8_
             DO j=1,n_sub_ACCD_Wavelen_steps
                Fizeau_transmission(col,i) = Fizeau_transmission(col,i) + &
                     airy(Start_Fiz_Wavelength_This_Col+&
                          sub_ACCD_Wavelen_step*(j-1),&
                          Fiz_FSR_Wavelength,&
                          Fiz_FWHM_Wavelength,&
                          wavelength(i))
             END DO
             ! not needed, due to normalisation below
             !Fizeau_transmission(col,i) = &
             !     Fizeau_transmission(col,i)/n_sub_ACCD_Wavelen_steps
          end if
       END DO

       ! normalise
       Fizeau_transmission(col,:) = Fizeau_transmission(col,:)/&
                                    maxval(Fizeau_transmission(col,:) )
    END DO col_loop

  end subroutine Init_Transmission_Curves
    !  #]
  subroutine simulate_spectrum(AccdMeas, error_flag, & ! output
                               AtmPeakPos, &           ! output
                               windspeed, &            ! input
                               AtmPeakHeight, &        ! input
                               GndPeakheight, &        ! optional input
                               GndPeakPos)             ! optional output
    !  #[ define the test spectrum
    implicit none
    real(r8_), dimension(numACCDCols), intent(out) :: AccdMeas
    integer,             intent(out) :: error_flag
    real(r8_),           intent(out) :: AtmPeakPos
    real(r8_),           intent(in)  :: windspeed
    real(r8_),           intent(in)  :: AtmPeakHeight
    real(r8_), optional, intent(in)  :: GndPeakheight
    real(r8_), optional, intent(out) :: GndPeakPos

    integer   :: i,col,c
    logical   :: simulate_ground_echo
    
    ! local variables and parameters needed for spectrum simulation
    real(r8_) :: LOS_Doppler_shift, Laser_Freq

    real(r8_), dimension(:), pointer :: Mie_Signal,Gnd_Signal

    ! for debugging only
    type(gp_plot_type) :: gp
    !logical, parameter :: debug = .true.
    logical, parameter :: debug = .false. ! .true.

    error_flag = no_error

    simulate_ground_echo = .false.
    if (present(GndPeakheight)) then
       simulate_ground_echo = .true.
    end if
    
    AtmPeakPos = 10.5_r8_ + windspeed/PeakPos_to_LosWind
    
    AccdMeas(:) = 0._r8_

    if (simulate_ground_echo) then
       GndPeakPos = 10.5_r8_ ! pixels
    end if

    nullify(Mie_Signal,Gnd_Signal)
    allocate(Mie_Signal(nsteps),Gnd_Signal(nsteps))

    ! init
    Mie_Signal(:) = 0._r8_
    Gnd_Signal(:) = 0._r8_

    Laser_Freq = wavelen_to_freq(Laser_Wavelength)
    LOS_Doppler_shift = windspeed_to_doppler_df(windspeed,Laser_Freq) ! [Hz]

    ! calculate the atmospheric Mie response as a simple Gaussian
    ! and fill the frequency and wavelength arrays
    DO i=1,nsteps
       Mie_Signal(i) = gaussian(Laser_Freq+LOS_Doppler_shift,&
                                f(i),fwhm=Mie_Line_Width)
       if (simulate_ground_echo) then
          Gnd_Signal(i) = gaussian(Laser_Freq,&
                                   f(i),fwhm=Mie_Line_Width)
       end if
    END DO

    ! normalise
    ! beware, we have testcases with zero aerosols, 
    ! so check before normalising ...
    if (maxval(Mie_Signal) .gt. 0._r8_) then
       Mie_Signal(:) = AtmPeakHeight*Mie_Signal(:)/maxval(Mie_Signal)
    else
       Mie_Signal(:) = 0._r8_
    end if
    if (simulate_ground_echo) then
       if (maxval(Gnd_Signal) .gt. 0._r8_) then
          Gnd_Signal(:) = GndPeakHeight*Gnd_Signal(:)/maxval(Gnd_Signal)
       else
          Gnd_Signal(:) = 0._r8_
       end if
    end if

    do col=1,numUsefulACCDCols
       ! NOTE: to mimic the hardware the accd array has 20 elements, not 16,
       ! and the first and last 2 are not used in this simulation.
       ! This is why the following offset is needed
       ! (col runs from 1 to 16, c from 3 to 18)
       c=col+firstUsefulACCDCol-1

       ! use the interpolation structure to get the data
       DO i=1,nsteps
          if (simulate_ground_echo) then
             ! add both atmospheric and ground signal
             AccdMeas(c) = AccdMeas(c) + &
                  Fizeau_transmission(col,i)*(Mie_Signal(i)+Gnd_Signal(i))
          else
             ! add atmospheric signal only
             AccdMeas(c) = AccdMeas(c) + &
                  Fizeau_transmission(col,i)*Mie_Signal(i)
          end if
       END DO

       !print *,"TESTJOS: AccdMeas(",c,") = ",AccdMeas(c)

       if (debug) then
          if (maxval(Mie_Signal) .gt. 0._r8_) then
             call gp_init_plot(gp,error_flag,output_format="ps")
             call gp_set_plot_property(gp,error_flag,title="test plot")
             call gp_add_dataset(gp,&
                                 f-Laser_Freq,&
                                 Mie_Signal/maxval(Mie_Signal),&
                                 error_flag,name="plot 1",&
                                 datastyle=DataStyle_LinesPoints)
             call gp_add_dataset(gp,&
                                 f-Laser_Freq,&
                                 Fizeau_transmission(col,:),&
                                 error_flag,name="plot 1",&
                                 datastyle=DataStyle_LinesPoints)
             call gp_create_plot(gp,"Testplot.ps",error_flag)
             call gp_close_plot(gp)
             print *,"windspeed = ",windspeed
             print *,"LOS_Doppler_shift = ",LOS_Doppler_shift
             print *,"Mie_Line_Width = ",Mie_Line_Width
             stop 1
          end if
       end if

    end do

    ! cleaning up
    deallocate(Mie_Signal,Gnd_Signal)
    
  end subroutine simulate_spectrum
    !  #]
  subroutine DiscretizeSpectrum(AccdMeasRounded, & ! output
                                AccdMeas,        & ! input
                                BackgroundLevel, & ! input
                                Int_Overflow,    & ! output
                                error_flag)        ! output
    !  #[
    implicit none
    real(r8_), dimension(numACCDCols), intent(out) :: AccdMeasRounded
    real(r8_), dimension(numACCDCols), intent(in)  :: AccdMeas
    real(r8_),                         intent(in)  :: BackgroundLevel
    logical,                           intent(out) :: Int_Overflow
    integer,                           intent(out) :: error_flag

    ! local variables
    integer   :: col,c
    integer(IntAus) :: AccdInt
    real(r8_) :: AccdMeasWithBG, AccdMeasWithNoise, NoiseLevel

    ! add the background signal level,
    ! then add noise,
    ! then convert the counts to 2 byte unsigned integer
    ! to simulate storage in a L1B datafile

    ! init
    error_flag = no_error
    Int_Overflow = .false.

    do col = 1,numUsefulACCDCols
       ! NOTE: to mimic the hardware the accd array has 20 elements, not 16,
       ! and the first and last 2 are not used in this simulation.
       ! This is why the following offset is needed
       ! (col runs from 1 to 16, c from 3 to 18)
       c=col+firstUsefulACCDCol-1

       ! add the background level
       AccdMeasWithBG = AccdMeas(c)+BackgroundLevel

       ! add some noise if desired
       if (AddPoissonNoise) then
          NoiseLevel = sqrt(AccdMeasWithBG)
          AccdMeasWithNoise = AccdMeasWithBG + NoiseLevel*gaussian_rnd_nr()
       else
          AccdMeasWithNoise = AccdMeasWithBG
       end if

       AccdInt  = int(AccdMeasWithNoise,IntAus)
       if (AccdMeasWithNoise .gt. real(AccdInt+1,r8_) ) then
          print *,"WARNING: integer conversion failed in DiscretizeSpectrum!!"
          print *,"col,c             = ",col,c
          print *,"AccdMeas(:)       = ",AccdMeas
          print *,"AccdMeasWithNoise = ",AccdMeasWithNoise
          print *,"AccdInt           = ",AccdInt
          print *,"int(AccdMeasWithNoise,IntAus) = ",&
                   int(AccdMeasWithNoise,IntAus)
          Int_Overflow = .true.
       end if

       if (AccdInt .gt. maxval_IntAus) &
            AccdInt = modulo(AccdInt,maxval_IntAus+1_IntAus)
       AccdMeasRounded(c) = AccdInt
       if (AccdMeasWithNoise .gt. maxval_IntAus) then
          print *,"WARNING: integer overflow occurred in DiscretizeSpectrum!!"
          print *,"col,c             = ",col,c
          print *,"AccdMeas(:)       = ",AccdMeas
          print *,"AccdMeasWithNoise = ",AccdMeasWithNoise
          print *,"AccdInt           = ",AccdInt
          Int_Overflow = .true.
       end if
    end do

    !print *,"AccdMeas = ",AccdMeas
    !print "(a,20f7.2)","AccdMeas        = ",AccdMeas
    !print "(a,20i7)",  "AccdMeasRounded = ",AccdMeasRounded
    !stop 1
    
  end subroutine DiscretizeSpectrum
    !  #]
  subroutine Calc_SNR(Accd, BackgroundLevel, SNR, error_flag)
    !  #[
    implicit none
    real(r8_), &
         dimension(numACCDCols), intent(in)  :: Accd
    real(r8_),                   intent(in)  :: BackgroundLevel
    real(r8_),                   intent(out) :: SNR
    integer,                     intent(out) :: error_flag

    ! local variables
    real(r8_), dimension(numACCDCols) :: AccdSorted
    real(r8_) :: tmp
    integer   :: i,j
    real(r8_) :: sum_all, sum_lowest

    ! take the the lowest 4 accd bins as background level
    integer, parameter :: n_snr = 4

    ! init
    error_flag = no_error
    SNR = -1.0_r8_

    ! sort the accd bin signals in ascending order
    AccdSorted(:) = Accd(:)
    do i=1+2,15+2
       do j=i+1,16+2
          if (AccdSorted(i) .gt. AccdSorted(j)) then
             ! swap them
             tmp = AccdSorted(i)
             AccdSorted(i) = AccdSorted(j)
             AccdSorted(j) = tmp
          end if
       end do
    end do
    !print *,"TESTJOS: Accd       = ",Accd
    !print *,"TESTJOS: AccdSorted = ",AccdSorted

    sum_all     = 0._r8_
    do i=1+2,16+2
       sum_all = sum_all + Accd(i)
    end do
    sum_all = sum_all-BackgroundLevel*16

    sum_lowest = 0._r8_
    do i=1+2,n_snr+2
       sum_lowest = sum_lowest + AccdSorted(i)
    end do
    sum_lowest = sum_lowest-BackgroundLevel*n_snr
    ! rescale to be able to compare to the 16 accd bin sum
    sum_lowest = sum_lowest*16/n_snr

    !print *,"sum_all = ",sum_all
    !print *,"sum_lowest = ",sum_lowest

    ! prevent the sqrt() below tro return NaN
    if (sum_all .lt. 0._r8_) then
       ! ok, we have no signal at all here
       SNR = 0._r8_
       return
    end if

    if (do_neg_bg_check) then
       ! although we have perfect knowledge in this simulation on the
       ! background level, due to noise, the lowest n_snr accd bins
       ! may prove to be negative.
       ! This typically happens if there is barely any signal.
       ! This exception sets sum_lowest to zero, and basically
       ! changes to SNR algorithm to SNR=sqrt(summed_signal)
       if (sum_lowest .lt. 0._r8_) then
          SNR = sqrt(sum_all)
          return
       end if
    end if

    ! calc SNR using the equation from L1B DPM sec.14.4.4, eq.79.5
    SNR = (sum_all - sum_lowest)/sqrt(sum_all)
    !print *,"SNR = ",SNR

    if (sum_all .lt. 0._r8_) stop 1
    if (sum_lowest .lt. 0._r8_) stop 1

  end subroutine Calc_SNR
    !  #]
  subroutine SimpleMieCoreCall(Accd,&                          ! input
                   PeakLoc,FWHM,Offset,&                       ! output
                   OffsetSub,PeakHeight,&                      ! output
                   ResErr,ValFlag,NumIt,error_flag,&           ! output
                   InnerLoopIt_minval,InnerLoopIt_maxval, &    ! output
                   InnerLoopIt_avgval,InnerLoopIt_num_min_vals)! output
    !  #[

    implicit none
    ! inputs to the ComputeMieResponse routine
    real(r8_), dimension(numACCDCols), intent(in) :: Accd   ! input
    ! results reported by the ComputeMieResponse routine
    real(r8_),      intent(out) :: PeakLoc                  ! output
    real(r8_),      intent(out) :: FWHM                     ! output
    real(r8_),      intent(out) :: Offset                   ! output
    real(r8_),      intent(out) :: OffsetSub                ! output
    real(r8_),      intent(out) :: PeakHeight               ! output
    real(r8_),      intent(out) :: ResErr                   ! output
    logical,        intent(out) :: ValFlag                  ! output
    integer,        intent(out) :: NumIt                    ! output
    integer,        intent(out) :: error_flag               ! output
    integer,        intent(out) :: InnerLoopIt_minval       ! output
    integer,        intent(out) :: InnerLoopIt_maxval       ! output
    real(r8_),      intent(out) :: InnerLoopIt_avgval       ! output
    integer,        intent(out) :: InnerLoopIt_num_min_vals ! output

    ! local output from the ComputeMieResponse routine
    real(r8_) :: SNR_refined                                ! output
    integer(IntAs)              :: error_flag_IntAs         ! output
    integer(IntAs)              :: NumIt_IntAs              ! output
    logical   :: flag_MaxItLorFit
    logical   :: flag_ResErrThresh
    logical   :: flag_MaxItNonLinOpt
    logical   :: flag_PeakHeightLoThresh
    logical   :: flag_PeakHeightUpThresh
    logical   :: flag_FWHMLoThresh
    logical   :: flag_FWHMUpThresh
    logical   :: flag_PeakLocThresh

    ! local inputs to the ComputeMieResponse routine
    ! 
    real(r8_)      :: StartFWHM,ResErrThresh,FWHMUpThresh   ! input
    real(r8_)      :: FWHMLoThresh, PeakHeightUpThresh      ! input
    real(r8_)      :: PeakHeightLoThresh,PeakLocThresh      ! input
    real(r8_)      :: NonLinOptThresh                       ! input
    integer(IntAs) :: MaxItLorFit                           ! input
    integer(IntAs) :: MaxItNonLinOpt,NumSpecSubSamp         ! input
    real(r8_), dimension(1:numUsefulACCDCols) :: tobs       ! input
    logical        :: isMeas                                ! input
    real(r8_)      :: weight_col20                          ! input
    integer, dimension(:), pointer :: InnerLoopIterations  ! output

    ! local variables
    integer :: i, InnerLoopIt_sum, InnerLoopIt_count

    ! Mie Core algorithm settings
    StartFWHM          = 2._r8_
    ResErrThresh       = 0.001_r8_
    MaxItLorFit        = 30
    FWHMUpThresh       = 2.5_r8_ ! 4.5
    FWHMLoThresh       = 1.5_r8_ ! 1.5
    PeakHeightUpThresh = 1.6_r8_
    PeakHeightLoThresh = 0.9_r8_
    PeakLocThresh      = 1.0_r8_
    NonLinOptThresh    = 0.01_r8_
    MaxItNonLinOpt     = 20
    NumSpecSubSamp     = 5
    tobs(:)            = 1._r8_
    
    ! this switch enables tripod-obscuration correction for measurements
    ! Set it to false, so this test doesn't use this feature
    isMeas             = .false.

    weight_col20 = 1._r8_ 
    ! This number is hardcoded for this test. It will be taken 
    ! from the Aux_Par_2B parameter file for the real processing

    nullify(InnerLoopIterations)
    allocate(InnerLoopIterations(MaxItLorFit+1))

    error_flag = no_error
    call ComputeMieResponse(StartFWHM, &
                ResErrThresh,MaxItLorFit, FWHMUpThresh, &
                FWHMLoThresh, PeakHeightUpThresh, &
                PeakHeightLoThresh, PeakLocThresh, &
                NonLinOptThresh, MaxItNonLinOpt, &
                NumSpecSubSamp, tobs, accd, PeakLoc, FWHM, &
                Offset, OffsetSub, PeakHeight, &
                flag_MaxItLorFit,flag_ResErrThresh,flag_MaxItNonLinOpt,&
                flag_PeakHeightLoThresh,flag_PeakHeightUpThresh,&
                flag_FWHMLoThresh,flag_FWHMUpThresh,flag_PeakLocThresh,&
                ValFlag, ResErr, &
                isMeas, weight_col20, NumIt_IntAs, &
                error_flag_IntAs, SNR_refined, &
                InnerLoopIterations)
    error_flag = error_flag_IntAs
    NumIt      = numIt_IntAs

    if (error_flag .ne. no_error) then
       print *,"call to ComputeMieResponse failed!"
       print *,"input:"
       print *,"accd: ",accd

    !  print *,"results:"
    !  print *,"PeakLoc    = ",PeakLoc
    !  print *,"FWHM       = ",FWHM
    !  print *,"Offset     = ",Offset
    !  print *,"OffsetSub  = ",OffsetSub
    !  print *,"PeakHeight = ",PeakHeight
    !  print *,"ResErr     = ",ResErr
    !  print *,"ValFlag    = ",ValFlag
    !  print *,"NumIt      = ",NumIt
    !  print *,"error_flag = ",error_flag 
    !  print *,"found location: ",PeakLoc
    end if

    !print *,"InnerLoopIterations: ",InnerLoopIterations
    ! typical result for InnerLoopIterations (31 numbers):
    !  9 10 6 2 8 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4

    InnerLoopIt_minval = MaxItLorFit+2
    InnerLoopIt_maxval = -1
    InnerLoopIt_sum    = 0
    InnerLoopIt_count  = 0
    do i=1,size(InnerLoopIterations)
       if (InnerLoopIterations(i) .ne. -1) then
          if (InnerLoopIterations(i) .lt. InnerLoopIt_minval) &
               InnerLoopIt_minval = InnerLoopIterations(i)
          if (InnerLoopIterations(i) .gt. InnerLoopIt_maxval) &
               InnerLoopIt_maxval = InnerLoopIterations(i)
          InnerLoopIt_count = InnerLoopIt_count + 1
          InnerLoopIt_sum = InnerLoopIt_sum + InnerLoopIterations(i)
       end if
    end do

    InnerLoopIt_avgval = 0._r8_
    if (InnerLoopIt_count .gt. 0) &
         InnerLoopIt_avgval = real(InnerLoopIt_sum,r8_)/InnerLoopIt_count

    InnerLoopIt_num_min_vals = 0
    do i=1,size(InnerLoopIterations)
       if (InnerLoopIterations(i) .ne. -1) then
          if (InnerLoopIterations(i) .eq. InnerLoopIt_minval) &
               InnerLoopIt_num_min_vals = InnerLoopIt_num_min_vals + 1
       end if
    end do

    !print *,"min,max,avg,num_min = ",InnerLoopIt_minval,InnerLoopIt_maxval,&
    !     InnerLoopIt_avgval, InnerLoopIt_num_min_vals
    !if (InnerLoopIt_count .ne. NumIt) &
    !     print *,"WARNING: NumIt=",NumIt,&
    !     " but InnerLoopIt_count=",InnerLoopIt_count

    deallocate(InnerLoopIterations)

  end subroutine SimpleMieCoreCall

    !  #]
  subroutine load_rangebin_definition(rangebin_def_filename,&
                                      bin_def_Mie,bin_def_Rayleigh,error_flag)
    !  #[
    implicit none
    character(len=*),          intent(in)  :: rangebin_def_filename
    type(rangebin_definition), intent(out) :: bin_def_Mie
    type(rangebin_definition), intent(out) :: bin_def_Rayleigh
    integer,                   intent(out) :: error_flag

    !  #[ local variables

    character(len=256) :: comment_text
    character(len=256) :: expected_text
    integer   :: AllocStat, ios, fileunit, count, i
    real(r8_) :: bottom, top

    !  #]
    !  #[ file format:
    !      Rayleigh range bins
    !      bin_number bottom [km] top [km]
    !        1 24.18 26.18
    !       ...
    !       24 -0.32  0.18
    !      Mie range bins
    !      bin_number bottom [km] top [km]
    !        1 22.18 24.18
    !       ...
    !       24 -0.82 -0.32
    !  #]
    !  #[ init
    error_flag = no_error

    bin_def_Mie%nbins      = 24
    allocate(bin_def_Mie%bottom_altitude(24), &
             bin_def_Mie%top_altitude(   24), stat=AllocStat)
    if (AllocStat .ne. 0) then
       error_flag = error_allocate
       return
    end if

    bin_def_Rayleigh%nbins = 24
    allocate(bin_def_Rayleigh%bottom_altitude(24), &
             bin_def_Rayleigh%top_altitude(   24), stat=AllocStat)
    if (AllocStat .ne. 0) then
       error_flag = error_allocate
       return
    end if
    !  #]
    !  #[ open file
    fileunit = get_lun()
    open(unit=fileunit, file=rangebin_def_filename, status="old",&
         action="read",form="formatted",err=99)
    !  #]
    !  #[ Read Rayleigh data
    read(fileunit,"(A)",iostat=ios) comment_text
    IF (ios .ne. 0) goto 98
    expected_text = "Rayleigh range bins"
    if (trim(comment_text) .ne. trim(expected_text)) then
       print *,"unexpected comment line! This does not seem to be a"
       print *,"proper rangebin definition file !!!"
       print *,"expected: ["//trim(expected_text)//"]"
       print *,"but found: ["//trim(comment_text)//"]"
       error_flag = error_reading_file
       goto 111 ! close file and return
    end if

    read(fileunit,"(A)",iostat=ios) comment_text
    IF (ios .ne. 0) goto 98
    expected_text = "bin_number bottom [km] top [km]"
    if (trim(comment_text) .ne. trim(expected_text)) then
       print *,"unexpected comment line! This does not seem to be a"
       print *,"proper rangebin definition file !!!"
       print *,"expected: ["//trim(expected_text)//"]"
       print *,"but found: ["//trim(comment_text)//"]"
       error_flag = error_reading_file
       goto 111 ! close file and return
    end if
 
    DO i=1,24
       read(fileunit,*,iostat=ios) count,bottom,top
       IF (ios .ne. 0) goto 98
       if (count .ne. i) then
          print *,"invalid count found !!! This does not seem to be a"
          print *,"proper rangebin definition file !!!"
          print *,"expected: count = i = ",i
          print *,"but found: count = ",count
          error_flag = error_reading_file
          goto 111 ! close file and return"
       end if
       ! copy the numbers and convert [km] to [m]
       bin_def_Rayleigh%bottom_altitude(i) = bottom * 1.e3_r8_
       bin_def_Rayleigh%top_altitude(i)    = top    * 1.e3_r8_
    END DO
    !  #]
    !  #[ Read mie data
    read(fileunit,"(A)",iostat=ios) comment_text
    IF (ios .ne. 0) goto 98
    expected_text = "Mie range bins"
    if (trim(comment_text) .ne. trim(expected_text)) then
       print *,"unexpected comment line! This does not seem to be a"
       print *,"proper rangebin definition file !!!"
       print *,"expected: ["//trim(expected_text)//"]"
       print *,"but found: ["//trim(comment_text)//"]"
       error_flag = error_reading_file
       goto 111 ! close file and return
    end if

    read(fileunit,"(A)",iostat=ios) comment_text
    IF (ios .ne. 0) goto 98
    expected_text = "bin_number bottom [km] top [km]"
    if (trim(comment_text) .ne. trim(expected_text)) then
       print *,"unexpected comment line! This does not seem to be a"
       print *,"proper rangebin definition file !!!"
       print *,"expected: ["//trim(expected_text)//"]"
       print *,"but found: ["//trim(comment_text)//"]"
       error_flag = error_reading_file
       goto 111 ! close file and return
    end if
 
    DO i=1,24
       read(fileunit,*,iostat=ios) count,bottom,top
       IF (ios .ne. 0) goto 98
       if (count .ne. i) then
          print *,"invalid count found !!! This does not seem to be a"
          print *,"proper rangebin definition file !!!"
          print *,"expected: count = i = ",i
          print *,"but found: count = ",count
          error_flag = error_reading_file
          goto 111 ! close file and return"
       end if
       ! copy the numbers and convert [km] to [m]
       bin_def_Mie%bottom_altitude(i) = bottom * 1.e3_r8_
       bin_def_Mie%top_altitude(i)    = top    * 1.e3_r8_
    END DO
    !  #]
111 continue
    !  #[ close file
    close(unit=fileunit)
    call free_lun(fileunit)
    !  #]
    return
    !  #[ error handlers

98  print *,"error reading data from file: "//trim(rangebin_def_filename)
    error_flag = error_reading_file
    return

99  print *,"error opening datafile: "//trim(rangebin_def_filename)
    error_flag = error_opening_file
    return
    !  #]
  end subroutine load_rangebin_definition
    !  #]
  subroutine PrintRangebinDef(rangebin_def,prefix)
    !  #[
    implicit none
    type(rangebin_definition), intent(in) :: rangebin_def
    character(len=*),          intent(in) :: prefix
    
    print *,trim(prefix)//"%nbins           = ",rangebin_def%nbins
    print *,trim(prefix)//"%bottom_altitude = ",rangebin_def%bottom_altitude
    print *,trim(prefix)//"%top_altitude    = ",rangebin_def%top_altitude

  end subroutine PrintRangebinDef
    !  #]
  subroutine DeleteRangebinDef(rangebin_def)
    !  #[
    implicit none
    type(rangebin_definition), intent(inout) :: rangebin_def
    
    deallocate(rangebin_def%bottom_altitude)
    deallocate(rangebin_def%top_altitude)

  end subroutine DeleteRangebinDef
    !  #]
  subroutine load_knmi_atm_db_data(atm_db_filename,  & ! input
                  n_knmi_profiles,                   & ! output
                  p_prof,T_prof, u_prof,v_prof,w_prof, & ! output
                  beta_a_prof,sigma_a_prof,beta_m_prof,& ! output
                  hlos_flag, &                           ! output
                  latlon_datetime, &                     ! output
                  error_flag)                            ! output
    !  #[
    ! reads NWP and backscatter data from a KNMI ascii file
    implicit none

    ! inputs
    ! filename for reading input KNMI data
    character(len=*),intent(in) :: atm_db_filename

    ! outputs
    integer, intent(out) :: n_knmi_profiles
    type(profile_type), dimension(:), pointer :: p_prof
    type(profile_type), dimension(:), pointer :: T_prof
    type(profile_type), dimension(:), pointer :: u_prof
    type(profile_type), dimension(:), pointer :: v_prof
    type(profile_type), dimension(:), pointer :: w_prof
    type(profile_type), dimension(:), pointer :: beta_a_prof
    type(profile_type), dimension(:), pointer :: sigma_a_prof
    type(profile_type), dimension(:), pointer :: beta_m_prof
    type(lldt_type), dimension(:), pointer :: latlon_datetime

    logical, intent(out) :: hlos_flag
    integer, intent(out) :: error_flag
    
    ! local variables
    integer   :: AllocStatus, ios, file_unit
    integer   :: n_knmi_levels, prof, l
    integer   :: hs,he
    real(r8_) :: P,T,u,v,w, w_p
    real(r8_) :: beta_a, sigma_a, beta_c, sigma_c, beta_m, beta_pr 
    integer   :: mask,year,month,day,hour,minute
    real(r8_) :: lat,lon,orogr,beta_g, B, albedo, second
    character(len=150) :: astuff150
    character(len=150) :: test150

!    real(r8_), allocatable, dimension(:) :: knmi_z_base, knmi_z_top ! not used
    real(r8_), allocatable, dimension(:) :: knmi_z_mid
    real(r8_), allocatable, dimension(:) :: knmi_p
    real(r8_), allocatable, dimension(:) :: knmi_T
    real(r8_), allocatable, dimension(:) :: knmi_u
    real(r8_), allocatable, dimension(:) :: knmi_v
    real(r8_), allocatable, dimension(:) :: knmi_w
    !real(r8_), allocatable, dimension(:) :: knmi_w_p ! not used
    real(r8_), allocatable, dimension(:) :: knmi_beta_a
    real(r8_), allocatable, dimension(:) :: knmi_sigma_a
    !real(r8_), allocatable, dimension(:) :: knmi_beta_c ! added to beta_a
    !real(r8_), allocatable, dimension(:) :: knmi_sigma_c ! added to sigma_a
    real(r8_), allocatable, dimension(:) :: knmi_beta_m
    !real(r8_), allocatable, dimension(:) :: knmi_beta_pr ! not used

    ! init
    error_flag = no_error
    n_knmi_profiles = 0
    hlos_flag = .false.
    nullify(p_prof,T_prof,u_prof,v_prof,w_prof,&
            beta_a_prof,sigma_a_prof,beta_m_prof,&
            latlon_datetime)

    !  #[ open KNMI file
    file_unit = get_lun()
    IF (file_unit .lt. 0) THEN
       ! no fileunits available, so report an error
       error_flag = error_opening_file
       return
    END IF
    open(unit=file_unit,file=atm_db_filename,&
         form='formatted',status="old", err=998)
    !  #]
    ! read KNMI file first lines
    ! read the comment lines and verify that the file format is as expected
    !  #[ check format for line definition 1
    read( file_unit, '(A150)', iostat=ios ) astuff150
    IF (ios .ne. 0) goto 997
    DO WHILE (astuff150(1:9) .ne. '# format:')
       read( file_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
    END DO

    ! note that the format changed 27-jun-2007 to accomodate
    ! use of more than 999 profiles per scene (needed for Lite scenes
    ! at 0.5km hor. resolution, which have 1600 profiles !)
    IF ( (astuff150(1:20) .ne. '# format: (i3,1x,i3)') .and. &
         (astuff150(1:20) .ne. '# format: (i4,1x,i3)')       ) THEN
       print *,"ERROR in load_knmi_atm_db_data: "
       print *,"expected format: (i3,1x,i3) or"
       print *,"expected format: (i4,1x,i3)"
       print *,"but found       "//astuff150(3:len_trim(astuff150))
       error_flag = error_reading_file
       return
    ENDIF
    !  #]
    !  #[ check format for line definition 2
    read( file_unit, '(A150)', iostat=ios ) astuff150
    IF (ios .ne. 0) goto 997
    DO WHILE (astuff150(1:9) .ne. '# format:')
       read( file_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
    END DO
    test150 = "# format: (f8.2,1x,f8.2,1x,f6.1,1x,es10.3e2,1x,f6.3,"//&
              "1x,f6.3,1x,i1,1x,i4,1x,i2,1x,i2,1x,i2,1x,i2,1x,f5.2)"
    IF (astuff150(1:104) .ne. test150(1:104) ) THEN
       print *,"ERROR in load_knmi_atm_db_data:"
       print *,"expected format: "//trim(test150)
       print *,"but found:       "//trim(astuff150(3:))
       error_flag = error_reading_file
       return
    ENDIF
    !  #]
    !  #[ check format for line definition 3

    read( file_unit, '(A150)', iostat=ios ) astuff150
    IF (ios .ne. 0) goto 997
    DO WHILE (astuff150(1:9) .ne. '# format:')
       read( file_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
    END DO
    test150 = "# format: (i6,1x,i6,1x,f6.1,1x,f5.1,1x,f6.1,1x,f6.1,1x,"//&
              "f5.1,1x,f5.1,1x,es10.3e2,1x,es10.3e2,1x,es10.3e2,1x,"//&
              "es10.3e2,1x,es10.3e2,1x,es10.3e2)"
    IF (astuff150(1:140) .ne. test150(1:140)) THEN
       print *,"ERROR in load_knmi_atm_db_data:"
       print *,"expected format: "//trim(test150)
       print *,"but found:       "//trim(astuff150(3:))
       error_flag = error_reading_file
       return
    ENDIF

    !  #]
    !  #[ skip all remaining commented lines, and read the first data line
    DO WHILE (astuff150(1:1) .eq. '#')
       read( file_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
    END DO
    !  #]
    !  #[ read definition line 1
    ! note that astuff150 now contains data, read by the list 
    ! read statement executed in the above loop
    read( astuff150, *, iostat=ios ) n_knmi_profiles, n_knmi_levels
    IF (ios .ne. 0) goto 997
    print *,"load_knmi_atm_db_data: n_knmi_profiles =",n_knmi_profiles
    print *,"load_knmi_atm_db_data: n_knmi_levels   =",n_knmi_levels
    !  #]
    !  #[ initialisations and allocations

    ! allocate profiles to hold the available knmi ascii data
    allocate (knmi_z_mid(  n_knmi_levels), &
!              knmi_z_base( n_knmi_levels), &
!              knmi_z_top(  n_knmi_levels), &
              knmi_p(      n_knmi_levels), &
              knmi_T(      n_knmi_levels), &
              knmi_u(      n_knmi_levels), &
              knmi_v(      n_knmi_levels), &
              knmi_w(      n_knmi_levels), &
              knmi_beta_a( n_knmi_levels), &
              knmi_sigma_a(n_knmi_levels), &
              knmi_beta_m( n_knmi_levels), &
              STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(p_prof(         n_knmi_profiles),&
             T_prof(         n_knmi_profiles),&
             u_prof(         n_knmi_profiles),&
             v_prof(         n_knmi_profiles),&
             w_prof(         n_knmi_profiles), &
             beta_a_prof(    n_knmi_profiles), &
             sigma_a_prof(   n_knmi_profiles), &
             beta_m_prof(    n_knmi_profiles), &
             latlon_datetime(n_knmi_profiles),&
             STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    !  #]
    
    readloop: DO prof=1, n_knmi_profiles
       !  #[  read a KNMI ascii profiles
       print *,"load_knmi_atm_db_data: reading KNMI profile: ",prof
       !  #[ read surface and ancillary information line 
       astuff150(:) = ' '
       read(file_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
       read(astuff150,'(f8.2,1x,f8.2,1x,f6.1,1x,es10.3e2,'//&
            '1x,f6.3,1x,f6.3,1x,i1,1x,i4,1x,i2,1x,i2,1x,i2,'//&
            '1x,i2,1x,f5.2)',iostat=ios) &
            lat, lon, orogr, beta_g, B, albedo,&
            mask, year, month, day, hour, minute, second
       IF (ios .ne. 0) goto 997
       !  #]
       !  #[ store latlon/datetime
       latlon_datetime(prof)%latitude  = lat
       latlon_datetime(prof)%longitude = lon
       latlon_datetime(prof)%date      = year*10000+month*100+day
       latlon_datetime(prof)%time      = hour*10000+minute*100+floor(second)
       !  #]
       !  #[ read entire profile

       DO l=1,n_knmi_levels
          astuff150(:) = ' '
          read(file_unit, '(A150)', iostat=ios ) astuff150
          IF (ios .ne. 0) goto 997
          read(astuff150,'(2(i6,1x),f6.1,1x,f5.1,1x,2(f6.1,1x),2(f5.1,1x),6(es10.3e2,1x))',&
               iostat=ios) &
               hs,he,P,T,u,v,w, w_p, &
               beta_a, sigma_a, beta_c, sigma_c, beta_m, beta_pr 

          IF (ios .ne. 0) goto 997

!          knmi_z_base(l)  = hs
!          knmi_z_top(l)   = he
          knmi_z_mid(l)   = (hs+he)*0.5_r8_ ! take the bin center
          knmi_P(l)       = P*100._r8_  ! convert Pa to hPa
          knmi_T(l)       = T
          knmi_u(l)       = u
          knmi_v(l)       = v
          knmi_w(l)       = w
          knmi_beta_a(l)  = beta_a+beta_c
          knmi_sigma_a(l) = sigma_a+sigma_c
          knmi_beta_m(l)  = beta_m

          ! handle missing values
          ! hs,he should never be missing
          if (knmi_P(l) .lt. -998.0_r8_) knmi_P(l) = missing_indicator_real
          if (knmi_T(l) .lt.  -98.0_r8_) knmi_T(l) = missing_indicator_real
          if (knmi_u(l) .gt.  998.0_r8_) knmi_u(l) = missing_indicator_real
          if (knmi_v(l) .gt.  998.0_r8_) knmi_v(l) = missing_indicator_real
          if (knmi_w(l) .gt.  998.0_r8_) knmi_w(l) = missing_indicator_real
          if (knmi_beta_a(l) .lt.  -0.9_r8_) &
               knmi_beta_a(l) = missing_indicator_real
          if (knmi_sigma_a(l) .lt.  -0.9_r8_) &
               knmi_sigma_a(l) = missing_indicator_real
          if (knmi_beta_m(l) .lt.  -0.9_r8_) &
               knmi_beta_m(l) = missing_indicator_real

          if (       missing_real(knmi_v(l)) .and. &
               .not. missing_real(knmi_u(l))       ) then
             hlos_flag = .true.
          end if
       ENDDO

       !  #]
       !  #[ convert knmi data to ProfileInterpolate datastructures

       call init_profile(p_prof(prof),&
            knmi_z_mid,knmi_P,n_knmi_levels,&
            "pressure profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_log,&
            extrapolation_type_down=extrap_type_log,&
            extrapolation_type_up=extrap_type_log)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising p profile failed"
          return
       end if

       call init_profile(T_prof(prof),&
            knmi_z_mid,knmi_T,n_knmi_levels,&
            "temperature profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising T profile failed"
          return
       end if

       call init_profile(u_prof(prof),&
            knmi_z_mid,knmi_u,n_knmi_levels,&
            "wind u-component profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising u profile failed"
          return
       end if

       ! don't skip missing_data for this one,
       ! since missing v signals that u is to be taken as hlos
       call init_profile(v_prof(prof),&
            knmi_z_mid,knmi_v,n_knmi_levels,&
            "wind v-component profile",&
            error_flag, SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising v profile failed"
          return
       end if

       call init_profile(w_prof(prof),&
            knmi_z_mid,knmi_w,n_knmi_levels,&
            "wind w-component profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising w profile failed"
          return
       end if

       call init_profile(beta_a_prof(prof),&
            knmi_z_mid,knmi_beta_a,n_knmi_levels,&
            "aerosol backscatter beta_a profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            !interpolation_type=interp_type_linear,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising beta_a profile failed"
          return
       end if

       call init_profile(sigma_a_prof(prof),&
            knmi_z_mid,knmi_sigma_a,n_knmi_levels,&
            "aerosol extinction sigma_a profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising sigma_a profile failed"
          return
       end if

       call init_profile(beta_m_prof(prof),&
            knmi_z_mid,knmi_beta_m,n_knmi_levels,&
            "aerosol backscatter beta_m profile",&
            error_flag,SkipMissingData=.true.,&
            interpolation_type=interp_type_spline,&
            extrapolation_type_down=extrap_type_edgeval,&
            extrapolation_type_up=extrap_type_edgeval)
       if (error_flag .ne. no_error) then
          print *,"load_knmi_atm_db_data: initialising beta_m profile failed"
          return
       end if

       !  #]
       !  #]
    END DO readloop

    ! Close input file
    close(file_unit)
    call free_lun(file_unit)

    !  #[ clean up after the work is done
!    deallocate(knmi_z_base,knmi_z_top)
    deallocate(knmi_z_mid)
    deallocate(knmi_p,knmi_T)
    deallocate(knmi_u,knmi_v,knmi_w)

    !  #]
    return
    !  #[ error handlers 

    ! print warning and report the error in case a read statement failed
997 print *,"Could not properly read inputfile: ",trim(atm_db_filename)
    ! printing of these dummy variables suppresses several warnings about 
    ! variables that are set but never used, when compiling with g95, and
    ! since these prints may also be usefull for debugging, I added them here
    print *,"lat,lon,orogr,beta_g, B, albedo, second = ",&
             lat,lon,orogr,beta_g, B, albedo, second
    print *,"mask,year,month,day,hour,minute = ",&
             mask,year,month,day,hour,minute
    print *,"w_p,beta_pr = ",w_p,beta_pr
    print *,"astuff150 = ["//trim(astuff150)//"]"
    error_flag = error_reading_file
    return

    ! print warning and report the error in case the file could not be opened
998 print *,"Could not open inputfile: ",trim(atm_db_filename)
    error_flag = error_opening_file
    return

    ! print a warning and report the error in case of allocation problems
999 print *,"ERROR: allocation failure in: load_knmi_atm_db_data"
    error_flag = error_allocate
    return
    !  #]
  end subroutine load_knmi_atm_db_data
    !  #]
  subroutine propagate_signal(lidar_signal_top, lidar_signal_bottom,&
                              scatt_signal_top, two_way_layer_transm, &
                              beta_a_prof,sigma_a_prof,beta_m_prof,&
                              alt_top,alt_bottom,alt_step)
    !  #[
    implicit none

    real(r8_), intent(in)  :: lidar_signal_top
    real(r8_), intent(out) :: lidar_signal_bottom
    real(r8_), intent(out) :: scatt_signal_top
    real(r8_), intent(out) :: two_way_layer_transm
    real(r8_), intent(in)  :: alt_bottom
    real(r8_), intent(in)  :: alt_top
    real(r8_), intent(in)  :: alt_step
    type(profile_type), intent(inout) :: beta_a_prof
    type(profile_type), intent(inout) :: sigma_a_prof
    type(profile_type), intent(inout) :: beta_m_prof

    ! this routine propagates a lidar signal down into an atmosphere layer,
    ! applies extinction and backscatter to it, and reports the
    ! signal found at the bottom of the layer, the scattered signal
    ! returning upward from the top of the layer, and the 
    ! two way layer transmission

    ! local variables
    real(r8_) :: alt1, alt2, z, dz_along_LOS
    real(r8_) :: beta_a, sigma_a, beta_m, sigma_m
    real(r8_) :: signal, signal_below, transm_to_layer_top, trans
    real(r8_) :: scatt_signal
    real(r8_) :: range, range_at_top, range_correction
    logical   :: end_reached

    ! saved between subsequent calls
    real(r8_), save :: one_over_cos_alpha_rad
    logical,   save :: first_call = .true.

    if (first_call) then
       one_over_cos_alpha_rad = 1._r8_/cos(alpha_rad)
       first_call = .false.
    end if

    ! init the accumulating results
    transm_to_layer_top = 1._r8_
    scatt_signal_top    = 0._r8_

    ! init the inputs for the first sublayer
    alt1 = alt_top
    signal = lidar_signal_top
    end_reached = .false.
    range_at_top = (sat_altitude-alt_top)

    !print *,"propagate_signal starting"

    alt_step_loop: do 
       alt2 = alt1 - alt_step
       if (alt2 .le. alt_bottom) end_reached=.true.
       if (alt2 .lt. alt_bottom) alt2 = alt_bottom

       z = 0.5_r8_*(alt1+alt2)
       beta_a  = interpolate(beta_a_prof, z)
       sigma_a = interpolate(sigma_a_prof,z)
       beta_m  = interpolate(beta_m_prof, z)
       sigma_m = (8._r8_*pi/3._r8_)*beta_m

       ! WARNING:
       ! if a profile contains blocks of data, and in between blocks of zeros
       ! then the spline interpolation can produce negative values close
       ! to the jump locations !!!!
       ! To prevent this, check for a minimum allowed value

       if (beta_a  .lt. 1.e-15_r8_) beta_a  = 1.e-15_r8_
       if (sigma_a .lt. 1.e-15_r8_) sigma_a = 1.e-15_r8_
       if (beta_m  .lt. 1.e-15_r8_) beta_m  = 1.e-15_r8_
       if (sigma_m .lt. 1.e-15_r8_) sigma_m = 1.e-15_r8_

       ! note that dz may differ from alt_step, when the layer cannot
       ! be split in an integer number of sublayers with size alt_step!
       ! Note also that the actual path is not vertical, hence the
       ! 1/cos(inc_angle) correction
       dz_along_LOS = (alt1-alt2)*one_over_cos_alpha_rad
       
       trans = exp(-1._r8_*(sigma_a+sigma_m)*dz_along_LOS)
       signal_below = signal*trans

       ! for backscatter use 2-way transmission upto the mid of the sublayer
       ! but since it has to be squared, this is just the trans
       ! calculated above.
       range = sat_altitude-z
       range_correction = (range_at_top/range)**2
       scatt_signal = signal*beta_a*dz_along_LOS*trans*&
                      transm_to_layer_top*range_correction
       scatt_signal_top = scatt_signal_top + scatt_signal
       ! disregard the telescope diameter (solid angle) and range for now

       ! for use by the next sublayers, store the 2-way transmission
       transm_to_layer_top = transm_to_layer_top*trans*trans

       !if ( (beta_a .gt. 1.e-11) .and. (z .lt. 24.e3))then
       !   print *,"TESTJOS: z = ",z
       !   print *,"TESTJOS: beta_a = ",beta_a
       !   print *,"TESTJOS: sigma_a = ",sigma_a
       !   print *,"TESTJOS: beta_m = ",beta_m
       !   print *,"TESTJOS: sigma_m = ",sigma_m
       !   print *,"TESTJOS: dz_along_LOS = ",dz_along_LOS
       !   print *,"TESTJOS: trans = ",trans
       !   print *,"TESTJOS: signal_below = ",signal_below
       !   print *,"TESTJOS: range = ",range
       !   print *,"TESTJOS: range_correction = ",range_correction
       !   print *,"TESTJOS: scatt_signal = ",scatt_signal
       !   print *,"TESTJOS: scatt_signal_top = ",scatt_signal_top
       !   print *,"TESTJOS: transm_to_layer_top = ",transm_to_layer_top
       !   print *,"TESTJOS: lidar_signal_top = ",lidar_signal_top
       !   stop 1
       !end if


       if (scatt_signal_top .lt. 0.0) then
          print *,"ERROR: negative signal detected !!!"
          print *,"testjos: alt1,alt2,alt_step,z,dz_along_LOS = ",&
                            alt1,alt2,alt_step,z,dz_along_LOS
          print *,"testjos: beta_a,sigma_a,beta_m,sigma_m = ",&
                            beta_a,sigma_a,beta_m,sigma_m
          print *,"testjos: trans,signal_below,scatt_signal,transm_to_layer_top = ",&
                            trans,signal_below,scatt_signal,transm_to_layer_top
          print *,"testjos: scatt_signal_top = ",scatt_signal_top

          !call print_profile(beta_a_prof)
          !call print_profile(sigma_a_prof)
          !call print_profile(beta_m_prof)
          stop 1
       end if

       if (end_reached) exit alt_step_loop

       ! init the inputs for the next sublayer
       alt1=alt2
       signal=signal_below

       if (signal .gt. lidar_signal_top) then
          print *,"ERROR: signals seems to grow ....."
          print *,"lidar_signal_top = ",lidar_signal_top
          print *,"signal = ",signal
          stop 1
       end if

    end do alt_step_loop

    ! these results are to be returned
    lidar_signal_bottom  = signal_below
    two_way_layer_transm = transm_to_layer_top

    !print *,"propagate_signal done"

  end subroutine propagate_signal
    !  #]
  subroutine convert_uvw_to_los(u_prof,v_prof,w_prof,& ! input
                                hlos_flag,&            ! input
                                los_prof,error_flag)   ! result
    !  #[
    implicit none
    type(profile_type), intent(in)  :: u_prof
    type(profile_type), intent(in)  :: v_prof
    type(profile_type), intent(in)  :: w_prof
    logical,            intent(in)  :: hlos_flag
    type(profile_type), intent(out) :: los_prof
    integer,            intent(out) :: error_flag
        
    ! local variables
    real(r8_), dimension(:), pointer :: zu,zv,zw,u,v,w,LOS_windspeed
    integer   :: i,size_u, size_v, size_w, size
    real(r8_) :: hor_speed !, beta_rad
    real(r8_) :: half_sqrt_2, sin_alpha_rad, cos_alpha_rad

    half_sqrt_2 = 0.5_r8_*sqrt(2._r8_)
    sin_alpha_rad = sin(alpha_rad)
    cos_alpha_rad = cos(alpha_rad)

    nullify(zu,zv,zw,u,v,w,LOS_windspeed)
    ! these might differ if for example v is filled with only missing numbers
    ! (in which case size=240) and u has one or a few missing items that are 
    ! automatically removed (in which case size=239 or less).
    ! Also if u,v have both just 1 or a few missing layers, they will be
    ! removed from u but now from v (since that is the signal to use
    ! it as hlos!)
    ! Usually the missing layers are just some layers at the bottom 
    ! due to orography
    size_u = get_profile_size(u_prof)
    allocate(zu(size_u),u(size_u))
    size = size_u
    
    if (.not. hlos_flag) then
       size_v = get_profile_size(v_prof)
       size_w = get_profile_size(w_prof)
       allocate(zv(size_v),v(size_v))
       allocate(zw(size_w),w(size_w))
       size = min(size_u,size_v,size_w)
    end if

    allocate(LOS_windspeed(size))

    ! retrieve data from the profile structures
    call get_arrays(u_prof,zu,u,error_flag)
    if (error_flag .ne. no_error) then
       print *,"problem while retrieving zu,u arrays"
       return
    end if

    if (.not. hlos_flag) then
       call get_arrays(v_prof,zv,v,error_flag)
       if (error_flag .ne. no_error) then
          print *,"problem while retrieving zv,v arrays"
          return
       end if
       call get_arrays(w_prof,zw,w,error_flag)
       if (error_flag .ne. no_error) then
          print *,"problem while retrieving zw,w arrays"
          return
       end if
    end if

    if (hlos_flag) then
       do i=1,size
          ! v is missing in this case, so assume u equals hlos
          LOS_windspeed(i) = u(i)
       end do
    else       
       do i=1,size
          if ( missing_real(u(i)) .or. &
               missing_real(v(i)) .or. &
               missing_real(w(i))       ) then
             ! if v is missing, assume u equals hlos
             LOS_windspeed(i) = missing_indicator_real
          else
             ! new way, following eq.11 from TN3, as defined by GertJan
             !LOS_windspeed(i) = u(i)*sin(psi)+&
             !                   v(i)*cos(psi))*sin(fi)+&
             !                             w(i)*cos(fi)
             ! which equals
             hor_speed = (u(i)+v(i))*half_sqrt_2
             LOS_windspeed(i) = hor_speed*sin_alpha_rad+&
                                     w(i)*cos_alpha_rad
             LOS_windspeed(i) = -1._r8_ * LOS_windspeed(i) 

             ! old way

             ! see: http://en.wikipedia.org/wiki/Vector_resolute
             ! see: pages 80 and 81 of my notebook
             ! assume a looking direction in between u and v,
             ! to take into account variability in both components
             !hor_speed = (u(i)+v(i))*half_sqrt_2
             
             ! take vertical windspeed into account by assuming the look
             ! angle is tilted with angle beta_rad to compensate for it
             !beta_rad = atan2(abs(hor_speed),abs(w(i))) ! in radians
             ! now get the LOS windspeed
             !LOS_windspeed(i) = hor_speed*sin(alpha_rad+beta_rad)
          end if
          !
          ! quick and dirty hack to get constant zero input winds:
          ! (used for Figure 9 in TN3.1)
          !LOS_windspeed(i) = 0._r8_
          !
       end do

    end if

    call init_profile(los_prof,&
         zu(1:size),LOS_windspeed(1:size),size,&
         "LOS wind profile",&
         error_flag,SkipMissingData=.true.,&
         interpolation_type=interp_type_spline,&
         extrapolation_type_down=extrap_type_edgeval,&
         extrapolation_type_up=extrap_type_edgeval)
    if (error_flag .ne. no_error) then
       print *,"convert_uvw_to_los: initialising LOS wind profile failed"
       return
    end if

    deallocate(zu,u,LOS_windspeed)
    deallocate(zv,zw,v,w)

  end subroutine convert_uvw_to_los
    !  #]
  subroutine apply_error_multiplier(u_or_v_prof,     & ! input
                                    u_or_v_prof_mod, & ! output
                                    error_flag)   ! output
    !  #[
    ! Method:
    ! -look at one component only (u or v, called u inhere for convenience)
    ! -take slices of 1 km atmosphere
    ! -for each slice calc the shear profile using 30 m steps
    ! -calc the variance of this shear
    ! -multiply this varaince with the error multiplier
    ! -apply this enhanced variance to add extra noise on the
    !  wind profile

    implicit none
    type(profile_type), intent(in)  :: u_or_v_prof
    type(profile_type), intent(out) :: u_or_v_prof_mod
    integer,            intent(out) :: error_flag
        
    ! local variables
    real(r8_), dimension(:), pointer :: zu,u,u_mod
    integer   :: i,j,size,num_km_slices, km_index
    real(r8_) :: dz, du
    real(r8_) :: u_shear_local
    real(r8_) :: u_shear_std
    real(r8_) :: u_shear_mod
    real(r8_) :: added_u_error
    real(r8_) :: z_min, z_max, z_start, z_end, z_mid
    real(r8_) :: z1, z2
    real(r8_) :: u_val_z1, u_val_z2
    real(r8_), dimension(:), pointer :: u_shear
    real(r8_), dimension(:), pointer :: u_shear_std_ECMWF
    real(r8_), dimension(:), pointer :: z_shear, u_shear_prof
    real(r8_), dimension(:), pointer :: u_shear_min_prof, u_shear_plus_prof

    ! this might become a profile as well later on
    real(r8_), parameter :: EM = 3._r8_
    real(r8_) :: multiplier ! = sqrt(EM*EM-1._r8_)

    ! number of steps within each km slice 
    ! (33 steps gives 30.303 m steps)
    integer, parameter :: num_z_steps = 33

    ! for debugging only
    type(gp_plot_type) :: gp
    !logical, parameter :: debug = .true.
    logical, parameter :: debug = .false.
!    logical :: missing_data_found

    ! Init
    multiplier = sqrt(EM*EM-1._r8_)
!    missing_data_found = .false.

    nullify(zu,u,u_mod)
    size = get_profile_size(u_or_v_prof)
    allocate(zu(size),u(size),u_mod(size))

    ! retrieve data from the profile structures
    call get_arrays(u_or_v_prof,zu,u,error_flag)
    if (error_flag .ne. no_error) then
       print *,"problem while retrieving zu,u arrays in apply_error_multiplier"
       return
    end if
    
    ! WARNING: these arrays may contain missing numbers in case of
    ! orography, orhlos stored in the u profile !

    z_min = minval(zu)
    z_max = maxval(zu)
    if (debug) print *,"original: z_min = ",z_min," z_max = ",z_max

    ! round z limits to whole kilometers
    z_min = floor(  z_min*1.e-3_r8_)*1.e3_r8_
    z_max = ceiling(z_max*1.e-3_r8_)*1.e3_r8_
    if (debug) print *,"rounded:  z_min = ",z_min," z_max = ",z_max

    num_km_slices = floor((z_max-z_min+1)*1.e-3_r8_)
    if (debug) print *,"num_km_slices = ",num_km_slices
    nullify(u_shear_std_ECMWF)
    allocate(u_shear_std_ECMWF(num_km_slices))

    ! this array will store the shear over each km slice
    nullify(u_shear)
    allocate(u_shear(num_z_steps))
    u_shear(:) = missing_indicator_real

    ! loop over all km slices
    get_std_loop: do i=1,num_km_slices
       ! define slice
       z_start = z_min   + 1.e3_r8_*(i-1)
       z_end   = z_start + 1.e3_r8_
       if (debug) print *,"doing slice: ",z_start," upto ",z_end
       !do the trick

       dz = 1.e3_r8_/num_z_steps
       do j=1,num_z_steps
          z1 = z_start+dz*(j-1)
          z2 = z1     +dz
          u_val_z1 = interpolate(u_or_v_prof,z1)
          u_val_z2 = interpolate(u_or_v_prof,z2)
          if (missing_real(u_val_z1) .or. missing_real(u_val_z2)) then
!missing_data_found = .true.
             u_shear(j) = missing_indicator_real
          else
             du = u_val_z2 - u_val_z1
             u_shear(j) = du/dz
          end if
       end do
!if (missing_data_found) then
!   print *,"TESTJOS: u_shear=",u_shear
!   print *,"TESTJOS: calc_std(u_shear)=",calc_std(u_shear)
!end if

       u_shear_std_ECMWF(i) = calc_std(u_shear)
       if (debug) print *,"u_shear_std_ECMWF = ",u_shear_std_ECMWF(i)
    end do get_std_loop

!if (missing_data_found) then
!   print *,"TESTJOS: u_shear_std_ECMWF = ",u_shear_std_ECMWF
!   stop 1
!end if

    ! don't modify lowest value (is close to surface, so 
    ! should have small wind anyway)
    ! other alternative is start at top, but this may yield
    ! unrealistic high surface winds
    ! However, take care of the exception that the lowest
    ! levels are missing !
    u_mod(1) = u(1)
    modloop: do i=2,size

       if (missing_real(u(i-1))) then
          ! take this one as starting point
          u_mod(i) = u(i)
          ! set previous level to missing
          u_mod(i-1) = missing_indicator_real
          cycle modloop
       end if

       ! safety catch (this should never happen!)
       if (missing_real(u(i))) then
          print *,"PROBLEMS in apply_error_multiplier algo!!!!"
          print *,"missing number found:"
          print *,"u(",i,") = ",u(i)
          print *,"zu(",i,") = ",zu(i)
          stop 1
       end if

       dz = zu(i)-zu(i-1)
       du = u(i)-u(i-1)
       if (abs(dz) .lt. 1.e-20_r8_) then
          print *,"ERROR in apply_error_multiplier: dz almost zero !!! ",dz
          stop 1
       end if
       
       u_shear_local = du/dz

       z_mid = 0.5_r8_*(zu(i)+zu(i-1))
       km_index = floor((z_mid-z_min)*1.e-3_r8_)+1
       !print *,"z_mid = ",z_mid," km_index = ",km_index
       u_shear_std = u_shear_std_ECMWF(km_index)*multiplier
       
       added_u_error = u_shear_std*gaussian_rnd_nr()

       u_shear_mod = u_shear_local + added_u_error

       ! old wrong code:
       !u_mod(i) = u(i-1) + dz*u_shear_mod

       ! corrected code:
       u_mod(i) = u_mod(i-1) + dz*u_shear_mod
    end do modloop

    if (debug) then
       
       call gp_init_plot(gp,error_flag,output_format="png")
       call gp_set_plot_property(gp,error_flag,title="u, u_mod and shear")!,&
!            xrange=(/-35._r8_,35._r8_/))
       call gp_add_dataset(gp,u,zu,error_flag,name="u-component",&
            datastyle=DataStyle_Lines,linecolor=gp_color_green)
       call gp_add_dataset(gp,u_mod,zu,error_flag,name="modified u-component",&
            datastyle=DataStyle_Lines,linecolor=gp_color_blue)

       dz = zu(2)-zu(1)
       nullify(z_shear, u_shear_prof, u_shear_min_prof, u_shear_plus_prof)
       allocate(z_shear(size-1), u_shear_prof(size-1), &
                u_shear_min_prof(size-1), u_shear_plus_prof(size-1))
       z_shear(:)      = 0.5_r8_*(zu(1:size-1)+zu(2:size))
       u_shear_prof(:) = (u(2:size)-u(1:size-1))/dz

       DO i=1,size-1
          km_index = floor((z_shear(i)-z_min)*1.e-3_r8_)+1
          u_shear_min_prof(i)  = u_shear_prof(i) + &
                                 u_shear_std_ECMWF(km_index)*multiplier
          u_shear_plus_prof(i) = u_shear_prof(i) - &
                                 u_shear_std_ECMWF(km_index)*multiplier
       END DO

       call gp_add_dataset(gp, u_shear_prof*10._r8_*dz, z_shear,&
            error_flag,name="u-shear (*10*dz)",&
            datastyle=DataStyle_Lines,linecolor=gp_color_green)
       call gp_add_dataset(gp, (u_mod(2:size)-u_mod(1:size-1))*10._r8_,&
            0.5_r8_*(zu(1:size-1)+zu(2:size)),&
            error_flag,name="modified u-shear (*10*dz)",&
            datastyle=DataStyle_Lines,linecolor=gp_color_blue)
       call gp_add_dataset(gp,u_shear_min_prof*10._r8_*dz,z_shear,&
            error_flag,name="+u-shear+std (*10*dz)",&
            datastyle=DataStyle_Lines,linecolor=gp_color_red)
       call gp_add_dataset(gp,u_shear_plus_prof*10._r8_*dz,z_shear,&
            error_flag,name="+u-shear+std (*10*dz)",&
            datastyle=DataStyle_Lines,linecolor=gp_color_red)

       call gp_create_plot(gp,"Testplot",error_flag)
       call gp_close_plot(gp)
    end if

    call init_profile(u_or_v_prof_mod,&
         zu,u_mod,size,&
         "modified u wind profile (using error multiplier method)",&
         error_flag,SkipMissingData=.true.,&
         interpolation_type=interp_type_spline,&
         extrapolation_type_down=extrap_type_edgeval,&
         extrapolation_type_up=extrap_type_edgeval)
    if (error_flag .ne. no_error) then
       print *,"apply_error_multiplier: initialising u_or_v_prof_mod profile failed"
       return
    end if

    ! clean up
    deallocate(zu,u,u_mod,u_shear,u_shear_std_ECMWF)

    return

  end subroutine apply_error_multiplier
    !  #]
  subroutine PrintUsage
    !  #[
    implicit none
    print *,"Usage:"
    print *,"MieCoreScan [--do_ground_echo_scan]"
    print *,"            [--do_atm_db_scan <atm_db_filename>"//&
                                         " <rangebindef_filename>]"
    print *,"            [--AccdPrintSignal <profnr> <binnr>]"
    print *,"            [--NoPoissonNoise]"
    print *,"            [--NoErrorMultiplier]"

  end subroutine PrintUsage
    !  #]
  !-------------------
  ! some small helper functions
  !-------------------
  function calc_std(x) result(std)
    !  #[
    real(r8_), dimension(:), intent(in) :: x   ! input
    real(r8_)                           :: std ! result
    
    ! local variables
    real(r8_) :: sum, mean, var
    integer   :: n,i, num_valid_points

    n = size(x)
    std = missing_indicator_real

    ! calculate the mean
    sum = 0._r8_
    num_valid_points = 0
    do i=1,n
       if (.not. missing_real(x(i))) then
          num_valid_points = num_valid_points + 1
          sum = sum + x(i)
       end if
    end do

    ! abort and return missing in case no valid data was found
    if (num_valid_points .eq. 0) return

    mean = sum/num_valid_points

    ! calculate the variance
    sum = 0._r8_
    do i=1,n
       if (.not. missing_real(x(i))) then
          sum = sum + (x(i)-mean)**2
       end if
    end do
    var = sum/num_valid_points

    ! calculate the standard deviation
    std = sqrt(var)

  end function calc_std
    !  #]
  !-------------------
  !  #[ wavelength<->frequency conversion details
  ! definitions:
  ! f=frequency [Hz]
  ! l=wavelength [m]
  ! df=frequency difference
  ! dl=wavelength difference
  ! T=wave period [s]
  ! c=speed_of_light
  !
  ! using: l=c.T=c/f and f=c/l you then get:
  ! (f+df)=c/(l+dl) so df=c/(l+dl)-f = c/(l+dl)-c/l
  ! (l+dl)=c/(f+df) so dl=c/(f+df)-l = c/(f+df)-c/f
  !
  !  #]
  !-------------------
  function freq_to_wavelen(f) result(l)
    !  #[ ! convert freqency to wavelength
    implicit none
    real(r8_), intent(in) :: f ! [Hz]
    real(r8_)             :: l ! [m] result
    l = speed_of_light/f
  end function freq_to_wavelen
    !  #]
  function wavelen_to_freq(l) result(f)
    !  #[ ! convert wavelength to freqency
    implicit none
    real(r8_), intent(in) :: l ! [m]
    real(r8_)             :: f ! [Hz] result
    f = speed_of_light/l
  end function wavelen_to_freq
    !  #]
  function dfreq_to_dwavelen(f,df) result(dl)
    !  #[ ! convert freqency diff to wavelength diff
    !       note that a positive df will result in a negative dl !
    implicit none
    real(r8_), intent(in) :: f,df ! [Hz]
    real(r8_)             :: dl   ! [m] result
    ! NOTE: that this function is defined to give negative dl 
    ! for positive df, and vice versa.
    ! This differs from what is done in the E2S.
    ! (see appendix D of the E2S DPM)
    dl=freq_to_wavelen(f+df)-freq_to_wavelen(f)
  end function dfreq_to_dwavelen
    !  #]
  function dwavelen_to_dfreq(l,dl) result(df)
    !  #[ ! convert wavelength diff to freqency diff
    !       note that a positive dl will result in a negative df !
    implicit none
    real(r8_), intent(in) :: l,dl ! [m]
    real(r8_)             :: df   ! [Hz] result
    ! NOTE: that this function is defined to give negative df 
    ! for positive dl, and vice versa.
    ! This differs from what is done in the E2S.
    ! (see appendix D of the E2S DPM)
    df=wavelen_to_freq(l+dl)-wavelen_to_freq(l)
  end function dwavelen_to_dfreq
    !  #]
  function freq_range_to_wavelen_range(f,df) result(dl)
    !  #[ ! convert frequency range to wavelength range
    !       same as dfreq_to_dwavelen, but now dl is 
    !       defined to always be positive
    implicit none
    real(r8_), intent(in) :: f,df ! [Hz]
    real(r8_)             :: dl   ! [m] result
    ! NOTE: this is equivalent to the function freqShift2WaveLenShift
    ! used by the E2S and defined in E2S DPM app. D.
    dl=abs(dfreq_to_dwavelen(f,df))
  end function freq_range_to_wavelen_range
    !  #]
  function wavelen_range_to_freq_range(l,dl) result(df)
    !  #[ ! convert wavelength range to freqency range
    !       same as dwavelen_to_dfreq, but now df is 
    !       defined to always be positive
    implicit none
    real(r8_), intent(in) :: l,dl ! [m]
    real(r8_)             :: df   ! [Hz] result
    ! NOTE: this is the inversion of the function freqShift2WaveLenShift
    ! used by the E2S and defined in E2S DPM app. D.
    df=abs(dwavelen_to_dfreq(l,dl))
  end function wavelen_range_to_freq_range
    !  #]
  !----------------
  !  #[ Doppler effect details
    ! see for example wikipedia, http://en.wikipedia.org/wiki/Doppler_effect
    ! or E2S DPM. sec.7.5.1, p.7-11
    !
!
! review this !
! using proper sign definitions of dl and df !!!!!
!
    ! doppler-shift (apply factor of 2, due to reflection!)
    ! in terms of frequency f:
    !     f'=(c/(c+2v))f   so f'(c+2v) = fc
    !     so (f-f')c=2vf'  so df=f'-f=-2vf'/c
    !     so df=-2v(f+df)/c = -2vf/c -2vdf/c
    !     so df(1+2v/c) = -2vf/c
    !     so df = (-2v/c).(1/(1+2v/c)).f = -2vf/(c+2v)
    ! or reversed:
    !     v = -cdf/2f'= -cdf/(2(f+df))
    !
    ! or in terms of wavelength l
    !     use cT=l=c/f so l/c=1/f
    !     then (c+2v)f' = cf so (c+2v)/f = c/f'
    !     so (c+2v)l/c = (1+2v/c)l = cl'/c = l'
    !     so dl = l'-l = 2vl/c
    ! or reversed:
    !     v = cdl/2l
    !
    ! an alternative formula is used in the L1B/L2B DPM's:
    !     v = -ldf/2
    ! this equals:
    !     v = -(l/2)df = -(l/2)(f'-f) = 
    !       = -(l/2)(c/(l+dl)-c/l) = -(l/2)((cl-c(l+dl))/(l(l+dl)))
    !       = cdl/(2(l+dl))
    !       ~ =cdl/(2l)
    ! 
  !  #]
  !----------------
  function doppler_df_to_windspeed(df,f) result(sp)
    !  #[
    implicit none
    real(r8_), intent(in) :: df,f ! input [Hz]
    real(r8_)             :: sp   ! result [m/s]

    sp = -speed_of_light*df/(2._r8_*(f+df))
  end function doppler_df_to_windspeed
    !  #]
  function windspeed_to_doppler_df(sp,f) result(df)
    !  #[
    implicit none
    real(r8_), intent(in) :: sp,f ! input [m/s],[Hz]
    real(r8_)             :: df   ! result [Hz]

    df = -2._r8_*sp*f/(speed_of_light+2._r8_*sp)
  end function windspeed_to_doppler_df
    !  #]
  function doppler_dl_to_windspeed(dl,l) result(sp)
    !  #[
    implicit none
    real(r8_), intent(in) :: dl,l ! input [m]
    real(r8_)             :: sp   ! result [m/s]

    sp = speed_of_light*dl/(2._r8_*l)
  end function doppler_dl_to_windspeed
    !  #]
  function windspeed_to_doppler_dl(sp,l) result(dl)
    !  #[
    implicit none
    real(r8_), intent(in) :: sp,l ! input [m/s],[m]
    real(r8_)             :: dl   ! result [m]

    dl = 2._r8_*sp*l/speed_of_light
  end function windspeed_to_doppler_dl
    !  #]
  !----------------
  function calc_shear(value_bottom,value_top,&
                      value_min,value_max,dz,txt_val,&
                      Warn) result(shear)
    !  #[
    implicit none
    real(r8_), intent(in) :: value_bottom   ! input
    real(r8_), intent(in) :: value_top      ! input
    real(r8_), intent(in) :: value_min      ! input
    real(r8_), intent(in) :: value_max      ! input
    real(r8_), intent(in) :: dz             ! input
    character(len=*), intent(in) :: txt_val ! input
    logical,   intent(in)        :: warn    ! input
    real(r8_)                    :: shear   ! result

    if (abs(dz) .lt. 1.e-20_r8_) then
       print *,"ERROR in Shear calculation for: ",txt_val
       print *,"ERROR: dz seems almost zero, this is not allowed !!! ",dz
       stop 1
    end if

    shear = (value_top-value_bottom)/dz

    if (warn) then
       if ( (value_max .gt. value_bottom) .and. &
            (value_max .gt. value_top)          ) then
          print *,"WARNING: Shear calculation warning for: ",txt_val
          print *,"WARNING: max. value detected in bin center"
          print *,"WARNING: shear value might be incorrect..."
          print *,"   ===>value_bottom = ",value_bottom
          print *,"   ===>value_top    = ",value_top
          print *,"   ===>value_min    = ",value_min
          print *,"   ===>value_max    = ",value_max
       end if
       
       if ( (value_min .lt. value_bottom) .and. &
            (value_min .lt. value_top)          ) then
          print *,"WARNING: Shear calculation warning for: ",txt_val
          print *,"WARNING: min. value detected in bin center"
          print *,"WARNING: shear value might be incorrect..."
          print *,"   ===>value_bottom = ",value_bottom
          print *,"   ===>value_top    = ",value_top
          print *,"   ===>value_min    = ",value_min
          print *,"   ===>value_max    = ",value_max
       end if
    end if
  end function calc_shear
    !  #]
  !----------------

end program MieCoreScan
