program Test_Mie_Spectral_Shape
  !  #[ documentation
  ! A module to test the MieCore algorithm from the L1B/L2B software
  ! Written by: J. de Kloe
  !
  ! Modifications:
  ! 13-Oct-2008 lots of cleanups, and finally the E2S transmission
  !             seems plausible, although I am still missing a factor of two.
  ! 29-Oct-2008 complete now, upto calculating the expected ACCD signals
  !             for a given input LOS windspeed
  ! 07-Jan-2009 added 10-step integration over each ACCD column
  ! 07-Jan-2009 added use of interpolate function to reduce runtime
  ! 14-Nov-2012 J. de Kloe  remove unused use imports
  !
  !  #]
  !  #[ modules used
  USE numerics, only: r8_
  USE gnuplot_module, only: gp_plot_type, gp_init_plot, &
                            gp_set_plot_property, gp_add_dataset, &
                            gp_create_plot, gp_close_plot, &
                            gp_overplot_line, gp_overplot_arrow, &
                            gp_color_black, gp_color_blue, &!gp_color_magenta, &
                            gp_color_cyan, gp_color_red, gp_color_green, &
                            ! gp_symbol_plus, gp_symbol_box, gp_symbol_dot, &
                            gp_symbol_filledcircle, &
                            DataStyle_Lines, DataStyle_LinesPoints, &
                            gp_add_colored_hor_bar, gp_add_colored_ver_bar,&
                            gp_add_hor_line, gp_add_ver_line, &
                            gp_line_full, gp_line_dotted, gp_line_dashed, &
                            gp_add_histogram, & ! DataStyle_Points, &
                            gp_add_label, gp_justify_left, &
                            !output_type_ps, output_type_eps, &
                            output_type_png
  use profileinterpolate, only: init_profile, delete_profile, interpolate, &
                                profile_type, print_profile, &
                                interp_type_spline !,interp_type_linear
  USE gaussian_module, only: gaussian !, pi
  USE lorentzian_module, only: lorentzian, airy
  !  #]
  !  #[ variables
  implicit none
  real(r8_), dimension(:),   pointer :: f,wavelength,Mie_Signal
  real(r8_), dimension(:),   pointer :: f_i,wavelength_i,Mie_Signal_i
  real(r8_), dimension(:,:), pointer :: Fizeau_transmission
  real(r8_), dimension(:,:), pointer :: Fizeau_transm_E2S
  real(r8_), dimension(:,:), pointer :: Fizeau_transm_E2S_i
  real(r8_), dimension(:,:), pointer :: Fizeau_transm_E2S_center_freq
  real(r8_), dimension(:,:), pointer :: Fizeau_transm_Interp
  real(r8_), dimension(:),   pointer :: Start_Fiz_Freq, End_Fiz_Freq
  real(r8_), dimension(:),   pointer :: Start_Fiz_Wavelength, End_Fiz_Wavelength
  real(r8_), dimension(:),   pointer :: Start_Windspeed, End_Windspeed
  real(r8_), dimension(:,:), pointer :: Detected_Signal
  real(r8_), dimension(:),   pointer :: Detected_ACCD_Signal
  real(r8_) :: Laser_Freq, Start_Freq, End_Freq, Freq_Step
  real(r8_) :: sub_ACCD_freq_step, sub_ACCD_Wavelen_step
  real(r8_) :: min_diff, max_diff, diff
  real(r8_) :: min_diff_i, max_diff_i, diff_i
  real(r8_) :: min_diff_c, max_diff_c, diff_c
  real(r8_) :: Center_Fiz_Freq, Center_Fiz_Wavelength
  real(r8_) :: Fiz_FSR_Wavelength, Fiz_FWHM_Wavelength!,Fiz_USR_Wavelength
  !real(r8_) :: PeakPos_to_LosWind 
  real(r8_) :: Fiz_ColumnWidth_Wavelen
  real(r8_) :: LOS_Doppler_shift
  integer   :: i, j, error_flag, col, extra_steps
  type(gp_plot_type) :: gp
  character(len=256) :: legend
  character(len=256) :: label_text
  character(len=50)  :: col_str
  TYPE(profile_type) :: Fizeau_transm_Col1
  !  #]
  !  #[ physical constants
  real(r8_), parameter :: speed_of_light   = 2.998e8_r8_ ! [m/s]
  !  #]
  !  #[ spectrum simulation properties (steps/boundaries)

  !integer, parameter :: nsteps = 5
  integer, parameter :: nsteps = 1001
  !integer, parameter :: nsteps = 10001
  !integer, parameter :: nsteps = 100001

  ! used by the LIPAS style calculation
  integer, parameter :: n_sub_ACCD_freq_steps = 10
  ! used by the E2S style calculation
  integer, parameter :: n_sub_ACCD_Wavelen_steps = 10

  ! threshold applied when determining the min/max differences
  ! between teh different curves
  real(r8_), parameter :: threshold = 0.0_r8_

  !logical, parameter :: use_LIPAS_settings = .false.
  !logical, parameter :: use_E2S_settings = .not. use_LIPAS_settings

  ! these boundaries are the ones used for the MRC/RRC calibrations
  ! so should be sufficient for our purpose here as well.
  ! see file: lidarInstrumentCalibrationModeParameters.xml
  ! in the current E2S defaults, section <InstrumentResponse> 
  ! tags: <startLaserFreq>=0.5 GHz, <numFreqSteps>=40 and <freqStep>=-25MHz
  real(r8_), parameter :: min_freq_diff = -1.0e9_r8_ ! [Hz] = -0.5 [GHz]
  real(r8_), parameter :: max_freq_diff =  1.0e9_r8_ ! [Hz] =  0.5 [GHz]
  ! alternative to look at the tails
  !real(r8_), parameter :: min_freq_diff = -2.5e9_r8_ ! [Hz] = -2.5 [GHz]
  !real(r8_), parameter :: max_freq_diff =  2.5e9_r8_ ! [Hz] =  2.5 [GHz]

  !  #]
  !  #[ laser properties and atmosphere

  ! see file: LIPAS_InitModule.f, line 368
  ! see: Matra Marconi report, p.12
  real(r8_), parameter :: Laser_Wavelength = 355.e-9_r8_ ! [m] = 355 [nm]
  ! see file: LIPAS_InitModule.f, line 368
  ! see: Matra Marconi report, p.12
  ! see: E2S default file: lidarInstrumentLinkParameters.xml <laserWavelength>

  ! see file: LIPAS_InitModule.f, line 368
  ! see: Matra Marconi report, p.12
  !real(r8_), parameter :: Mie_Line_Width = 25.e6_r8_ ! [Hz] = 25 [MHz] [FWHM]

  real(r8_), parameter :: input_LOS_windspeed = 50._r8_ ! [m/s]

  ! NOTE: this is: 50 [MHz] in the E2S
  real(r8_), parameter :: Mie_Line_Width = 50.e6_r8_ ! [Hz] = 50 [MHz] [FWHM]
  ! see: lidarInstrumentLinkParameters.xml <laserLinewidth>
  ! This is consistent with a width if 0.021 pm (DPM E2S, p.6-9)
  ! (calculated with this statement:)
  ! print *,"Mie_line_Width_freq = ",&
  !     abs(dwl_to_df(Laser_Wavelength,21.e-15_r8_))*&
  !     1.e-6_r8_," [MHz]" ! = 49.957 [MHz]

  !  #]
  !  #[ detector properties

  ! number of usable ACCD columns
  integer, parameter :: Mie_NumAccdColumns = 16

  ! FSR => The free spectral range(FSR) of a diffraction grating is the largest
  !        wavelength range for a given order that does not overlap the same 
  !        range in an adjacent order.
  ! see: http://en.wikipedia.org/wiki/Free_spectral_range

  real(r8_), parameter :: Fiz_FSR_Freq = 2.15e9_r8_ ! [Hz]
  ! = 2150 [MHz] according to lidarInstrumentMieParameters.xml <FSR>
  !              in the current E2S software defaults dir

  ! USR => The useful spectral range (USR) of the FZE is defined as the 
  !        spectral range between the maxima of the transmission spectra 
  !        for the positions on the plates that correspond to the two
  !        outside edges of the ACCD.
  !real(r8_), parameter :: Fiz_USR_Freq = 1.502e9_r8_ ! [Hz]

  ! Ik dacht eerst dat als ik dit getal door 2 deel, het resultaat
  ! veel plausibelere zou zijn, want
  ! dan valt de frequency range van alle 16 kanalen in de range van
  ! -0.5 tot +0.5 GHz die gescand wordt voor de RRC/MRC calibratie !!!
  ! Echter, als ik in de MRC file kijk zijn de gevonden piekposities
  ! inderdaad maar tussen 3.16 en 13.55 en beslaan dus niet de hele range
  ! van de ACCD !!!

  real(r8_), parameter :: Fiz_USR_Freq = 1.502e9_r8_ ! [Hz]
  ! = 1502 [MHz] according to lidarInstrumentMieParameters.xml <USR>
  !             in the current E2S software defaults dir
  ! LIPAS uses: USR=0.53 [pm], this equals 1.26 [GHz]

  ! Fiz_FWHM => full-width at half-maximum of the spectral transmission
  !             function calculated at a single point on the Fizeau 
  real(r8_), parameter :: Fiz_FWHM_Freq = 184.e6_r8_ ! [Hz]
  ! = 184 [MHz] according to lidarInstrumentMieParameters.xml <FWHM>
  !             in the current E2S software defaults dir
  ! NOTE: this is 104 MHz according to Matra Marconi/Lipas
  ! calculated as follows:
  !real(r8_), parameter :: Fiz_FWHM_Freq = 104.67e6_r8_ ! [Hz]
  !Fiz_FWHM_Wavelength = 44.e-15_r8_
  ! [0.044 pm according to Matra Marconi/Lipas]
  !Fiz_FWHM_Freq = abs(dwl_to_df(Laser_Wavelength,Fiz_FWHM_Wavelength))
  ! = 104.67 [MHz]
  !print *,"Fiz_FWHM_Freq = ",Fiz_FWHM_Freq*1.e-6," [MHz]"

  ! Fiz_CenterColumn 
  real(r8_), parameter :: Fiz_CenterColumn = 8.5_r8_ ! [pixel]
  ! defined in file: lidarInstrumentDetectorParameters.xml <fiz355Col>
  !          in the current E2S software defaults dir

  ! assuming there is no void between the different accd columns,
  ! then the freq. width of a single column is:
  real(r8_), parameter :: Fiz_ColumnWidth_Freq = &
                          Fiz_USR_Freq/Mie_NumAccdColumns
  ! see also the E2S matlab code: SLS_FizTransfer.m, lines 34/35

  ! a conversion factor used to calculate windspeed from frequency
  ! (using the doppler effect)
  !real(r8_), parameter :: Response = -10.6e-9_r8_ ! [pixel/Hz]                
  ! source:
  ! response was taken from the <Measurement_Mean_Sensitivity> field from
  ! file: L1bP_Runtime_1.10/working/Test_TN3_1_0001/
  !       AE_OPER_AUX_MRC_1B_20080115T030005_20080115T031818_0001.EEF

  !  #]
  !  #[ graphics settings
  ! use normal postscript output for now
  !integer :: output_type = output_type_ps
  !integer :: output_type = output_type_eps
  integer :: output_type = output_type_png
  character(len=*), parameter :: OutputFilename="MieSpectralShape"
  integer, parameter :: first_accd_col_to_plot = 1
  integer, parameter :: last_accd_col_to_plot  = 16 ! Mie_NumAccdColumns
  logical, parameter :: plot_mie_peak          = .true.
  logical, parameter :: plot_lipas_transm      = .false.
  logical, parameter :: plot_E2S_transmission  = .true.
  logical, parameter :: plot_E2S_transm_cntr_f = .false.
  logical, parameter :: plot_E2S_transm_interp = .false.
  logical, parameter :: plot_column_edges      = .true.
  logical, parameter :: plot_expected_signal   = .true.
  logical, parameter :: plot_accd_bin_signals  = .true.
  !  #]
  !  #[ derived constants

  ! simulated frequency range
  Laser_Freq = wavelen_to_freq(Laser_Wavelength)
  Start_Freq = Laser_Freq + min_freq_diff ! = -0.5 [GHz]
  End_Freq   = Laser_Freq + max_freq_diff ! =  0.5 [GHz]
  Freq_Step  = (End_Freq-Start_Freq)/(nsteps-1)

  Fiz_FSR_Wavelength  = freq_range_to_wavelen_range(Laser_Freq,Fiz_FSR_Freq)
  !Fiz_USR_Wavelength  = freq_range_to_wavelen_range(Laser_Freq,Fiz_USR_Freq)
  Fiz_FWHM_Wavelength = freq_range_to_wavelen_range(Laser_Freq,Fiz_FWHM_Freq)
  !Fiz_Wavelength_FWHM = 44.e-15_r8_ 
  ! [0.044 pm according to Matra Marconi/Lipas]

  Fiz_ColumnWidth_Wavelen = &
       freq_range_to_wavelen_range(Laser_Freq,Fiz_ColumnWidth_Freq)

  ! the interpolation method needs more data because 
  ! I don't want to extrapolate when the profile is shifted
  extra_steps = int(Fiz_USR_Freq/Freq_Step)+1
  print *,"extra_steps = ",extra_steps

  !PeakPos_to_LosWind = Laser_Wavelength/(Response*2._r8_)
  ! so for example the L2B ATBD, sec. 13.4 or L1B DPM, sec. 13.2.1, eq.62
  ! note that there has been some confusion on the sign of this factor,
  ! but the latest version 2.5 of the L1B DPM clearly gives this
  ! factor a positive sign

  ! AtmPeakPos = 8.5_r8_ + windspeed/PeakPos_to_LosWind
  ! so:
  ! windspeed = (AtmPeakPos-8.5_r8_)*PeakPos_to_LosWind

  !print *,"PeakPos_to_LosWind = ",PeakPos_to_LosWind," [m/s/pixel]"
  !print *,"Response*Fiz_ColumnWidth_Freq=",&
  !     Response*Fiz_ColumnWidth_Freq," [pixels]"

  !print *,"detector and simulation properties"
  !print *,"Start_Freq       = ",Start_Freq*1.e-6_r8_," [MHz]"
  !print *,"End_Freq         = ",End_Freq*1.e-6_r8_," [MHz]"
  !print *,"Freq_Step        = ",Freq_Step*1.e-6_r8_," [MHz]"
  !print *,"Wavelength_Step  = ",abs(df_to_dwl(Laser_Freq,Freq_Step))*1.e12," [pm]"
  !print *,"Start_Wavelength = ",f_to_wl(Start_Freq)
  !print *,"End_Wavelength   = ",f_to_wl(End_Freq)

  !print *,"Laser properties"
  !print *,"Mie_Line_Width       = ",Mie_Line_Width*1.e-6_r8_," [MHz] (FWHM)"
  
  !print *,"Detector properties"
  !print *,"Fiz_FSR_Freq        = ",Fiz_FSR_Freq*1.e-6_r8_," [MHz]"
  !print *,"Fiz_FSR_Wavelength  = ",Fiz_FSR_Wavelength*1.e12," [pm]"
  !print *,"Fiz_USR_Freq        = ",Fiz_USR_Freq*1.e-6_r8_," [MHz]"
  !print *,"Fiz_USR_Wavelength  = ",Fiz_USR_Wavelength*1.e12," [pm]"
  !print *,"Fiz_FWHM_Freq       = ",Fiz_FWHM_Freq*1.e-6_r8_," [MHz]"
  !print *,"Fiz_FWHM_Wavelength = ",Fiz_FWHM_Wavelength*1.e12," [pm]"

  print *,"Fiz_ColumnWidth_Freq    = ",Fiz_ColumnWidth_Freq*1.e-6_r8_," [MHz]"
  print *,"Fiz_ColumnWidth_Wavelen = ",Fiz_ColumnWidth_Wavelen*1.e12," [pm]"

!  print *,"test: USR=0.53E-12 [m] = ",abs(dwl_to_df(Laser_Wavelength,0.53E-12_r8_))
!stop 1

  LOS_Doppler_shift = windspeed_to_doppler_df(input_LOS_windspeed,&
                                              Laser_Freq)
  print *,"input_LOS_windspeed = ",input_LOS_windspeed
  print *,"Laser_Freq          = ",Laser_Freq
  print *,"LOS_Doppler_shift   = ",LOS_Doppler_shift

  !  #]
  !  #[ initialisations and calculations

  nullify(f,wavelength,Mie_Signal,&
          f_i,wavelength_i,Mie_Signal_i,&
          Fizeau_transmission,Fizeau_transm_E2S,&
          Fizeau_transm_E2S_i,Fizeau_transm_E2S_center_freq,&
          Fizeau_transm_Interp,&
          Start_Fiz_Freq, End_Fiz_Freq, &
          Start_Fiz_Wavelength, End_Fiz_Wavelength, &
          Start_Windspeed, End_Windspeed, &
          Detected_Signal,Detected_ACCD_Signal)

  min_diff   =  1._r8_
  max_diff   = -1._r8_
  min_diff_i =  1._r8_
  max_diff_i = -1._r8_
  min_diff_c =  1._r8_
  max_diff_c = -1._r8_
  allocate(f(nsteps),&
           wavelength(nsteps),&
           Mie_Signal(nsteps),&
           f_i(nsteps+extra_steps),&
           wavelength_i(nsteps+extra_steps),&
           Mie_Signal_i(nsteps+extra_steps),&
           Fizeau_transmission( Mie_NumAccdColumns,nsteps),&
           Fizeau_transm_E2S(   Mie_NumAccdColumns,nsteps),&
           Fizeau_transm_E2S_i( Mie_NumAccdColumns,nsteps+extra_steps),&
           Fizeau_transm_E2S_center_freq(Mie_NumAccdColumns,nsteps),&
           Fizeau_transm_Interp(Mie_NumAccdColumns,nsteps),&
           Detected_Signal(     Mie_NumAccdColumns,nsteps),&
           Start_Fiz_Freq(      Mie_NumAccdColumns), &
           End_Fiz_Freq(        Mie_NumAccdColumns), &
           Start_Fiz_Wavelength(Mie_NumAccdColumns), &
           End_Fiz_Wavelength(  Mie_NumAccdColumns), &
           Start_Windspeed(     Mie_NumAccdColumns), &
           End_Windspeed(       Mie_NumAccdColumns), &
           Detected_ACCD_Signal(Mie_NumAccdColumns)   )

  ! calculate the atmospheric Mie signal, frequency and wavelength arrays
  DO i=1,nsteps
     f(i)          = Start_Freq + (i-1)*Freq_Step
     wavelength(i) = freq_to_wavelen(f(i))
     Mie_Signal(i) = gaussian(Laser_Freq+LOS_Doppler_shift,&
                              f(i),fwhm=Mie_Line_Width)
  END DO
  ! normalise
  Mie_Signal(:) = Mie_Signal(:)/maxval(Mie_Signal)

  ! the interpolation method needs more data because 
  ! I don't want to extrapolate when the profile is shifted

  ! calculate the atmospheric Mie signal, frequency and wavelength arrays
  ! for the larger array
  DO i=1,nsteps+extra_steps
     f_i(i)          = Start_Freq + (i-1)*Freq_Step - Fiz_USR_Freq
     wavelength_i(i) = freq_to_wavelen(f_i(i))
     Mie_Signal_i(i) = gaussian(Laser_Freq+LOS_Doppler_shift,&
                                f_i(i),fwhm=Mie_Line_Width)
  END DO
  ! normalise
  Mie_Signal_i(:) = Mie_Signal_i(:)/maxval(Mie_Signal_i)

  DO col=1,Mie_NumAccdColumns
     ! determine the center frequency for this column
     Center_Fiz_Freq = Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn) + &
                       Laser_Freq
     ! see: line 55/56 in the E2S file SLS_FizTransfer.m

     ! transmission between these 2 boundaries is averaged in the E2S to 
     ! get a mean transmission value for this column

     Start_Fiz_Freq(col) = &
          Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn-0.5_r8_) + Laser_Freq
     End_Fiz_Freq(col)   = &
          Fiz_ColumnWidth_Freq*(col-Fiz_CenterColumn+0.5_r8_) + Laser_Freq
     
     Center_Fiz_Wavelength = freq_to_wavelen(Center_Fiz_Freq)

     Start_Fiz_Wavelength(col) = freq_to_wavelen(Start_Fiz_Freq(col))
     End_Fiz_Wavelength(  col) = freq_to_wavelen(End_Fiz_Freq(  col))

     ! get the windspeeds corresponding to the freq. on each edge of the 
     ! accd column. 
     Start_Windspeed(col) = doppler_df_to_windspeed(Fiz_ColumnWidth_Freq*&
                               (col-Fiz_CenterColumn-0.5_r8_),Laser_Freq)
     End_Windspeed(col)   = doppler_df_to_windspeed(Fiz_ColumnWidth_Freq*&
                               (col-Fiz_CenterColumn+0.5_r8_),Laser_Freq)

     ! take 10 steps along the width of the ACCD column
     sub_ACCD_freq_step = (End_Fiz_Freq(col)-Start_Fiz_Freq(col))/&
                          (n_sub_ACCD_freq_steps-1)
     sub_ACCD_Wavelen_step = (End_Fiz_Wavelength(col)-Start_Fiz_Wavelength(col))/&
                             (n_sub_ACCD_Wavelen_steps-1)

     ! calculate transmission the LIPAS way
     DO i=1,nsteps
        if (n_sub_ACCD_freq_steps .eq. 1) then
           Fizeau_transmission(col,i) = &
                lorentzian(f(i),Center_Fiz_Freq,Fiz_FWHM_Freq)
         else
           Fizeau_transmission(col,i) = 0._r8_
           DO j=1,n_sub_ACCD_freq_steps
              Fizeau_transmission(col,i) = Fizeau_transmission(col,i) + &
                   lorentzian(f(i),&
                              Start_Fiz_Freq(col)+sub_ACCD_freq_step*(j-1),&
                              Fiz_FWHM_Freq)
           END DO
           Fizeau_transmission(col,i) = &
                Fizeau_transmission(col,i)/n_sub_ACCD_freq_steps
        end if
     END DO
     ! normalise
     Fizeau_transmission(col,:) = Fizeau_transmission(col,:)/&
                                  maxval(Fizeau_transmission(col,:) )

     ! calculate transmission the E2S way
     DO i=1,nsteps
        Fizeau_transm_E2S_center_freq(col,i) = &
                airy(Center_Fiz_Wavelength,&
                     Fiz_FSR_Wavelength,&
                     Fiz_FWHM_Wavelength,&
                     wavelength(i))
        if (n_sub_ACCD_Wavelen_steps .eq. 1) then
           Fizeau_transm_E2S(col,i) = &
                Fizeau_transm_E2S_center_freq(col,i)
        else
           Fizeau_transm_E2S(col,i) = 0._r8_
           DO j=1,n_sub_ACCD_Wavelen_steps
              Fizeau_transm_E2S(col,i) = Fizeau_transm_E2S(col,i) + &
                   airy(Start_Fiz_Wavelength(col)+sub_ACCD_Wavelen_step*(j-1),&
                        Fiz_FSR_Wavelength,&
                        Fiz_FWHM_Wavelength,&
                        wavelength(i))
           END DO
           Fizeau_transm_E2S(col,i) = &
                Fizeau_transm_E2S(col,i)/n_sub_ACCD_Wavelen_steps
        end if
     END DO
     ! normalise
     Fizeau_transm_E2S(col,:) = Fizeau_transm_E2S(col,:)/&
                                maxval(Fizeau_transm_E2S(col,:) )

     ! calculate transmission using the interpolation module
     if (col .eq. 1) then
        ! calculate transmission the E2S way (with extra steps
        DO i=1,nsteps+extra_steps
           if (n_sub_ACCD_Wavelen_steps .eq. 1) then
              Fizeau_transm_E2S_i(col,i)   = &
                   airy(Center_Fiz_Wavelength,&
                        Fiz_FSR_Wavelength,&
                        Fiz_FWHM_Wavelength,&
                        wavelength_i(i))
           else
              Fizeau_transm_E2S_i(col,i) = 0._r8_
              DO j=1,n_sub_ACCD_Wavelen_steps
                 Fizeau_transm_E2S_i(col,i) = Fizeau_transm_E2S_i(col,i) + &
                      airy(Start_Fiz_Wavelength(col)+sub_ACCD_Wavelen_step*(j-1),&
                           Fiz_FSR_Wavelength,&
                           Fiz_FWHM_Wavelength,&
                           wavelength_i(i))
              END DO
              Fizeau_transm_E2S_i(col,i) = &
                   Fizeau_transm_E2S_i(col,i)/n_sub_ACCD_Wavelen_steps
           end if
        END DO

        ! normalise
        Fizeau_transm_E2S_i(col,:) = Fizeau_transm_E2S_i(col,:)/&
                                     maxval(Fizeau_transm_E2S_i(col,:) )

        ! initialise the interpolation structure
        call init_profile(Fizeau_transm_Col1,&
                          wavelength_i,Fizeau_transm_E2S_i(col,:),&
                          nsteps+extra_steps,&
                          "Fizeau_transm_Col1",error_flag,&
!                          interpolation_type=interp_type_linear)
                          interpolation_type=interp_type_spline)
        ! for linear interpolation the maximum difference when taking
        ! 1001 points + 752 extra steps is: 0.0001398
        ! for spline interpolation it is:   0.0000657
        ! so just a factor of 2 more precise

        !call print_profile(Fizeau_transm_Col1)
     end if
     ! use the interpolation structure to get the data
     DO i=1,nsteps
        Fizeau_transm_Interp(col,i) = &
             interpolate(Fizeau_transm_Col1,&
                         wavelength(i)+Fiz_ColumnWidth_Wavelen*(col-1))
     END DO

     ! record the difference between the LIPAS and E2S methods
     DO i=1,nsteps
        if (Fizeau_transm_E2S(col,i) .gt. threshold) then
           diff = abs(Fizeau_transmission(col,i) - Fizeau_transm_E2S(col,i))
           if (diff .lt. min_diff) min_diff = diff
           if (diff .gt. max_diff) max_diff = diff
        end if
     END DO

     ! record the difference between the E2S direct and Interpolated methods
     DO i=1,nsteps
        if (Fizeau_transm_E2S(col,i) .gt. threshold) then
           diff_i = abs(Fizeau_transm_E2S(col,i)-Fizeau_transm_Interp(col,i))
           if (diff_i .lt. min_diff_i) min_diff_i = diff_i
           if (diff_i .gt. max_diff_i) max_diff_i = diff_i
        end if
     END DO

     ! record the difference between the E2S 10 avg and center f only methods
     DO i=1,nsteps
        if (Fizeau_transm_E2S(col,i) .gt. threshold) then
           diff_c = abs(Fizeau_transm_E2S(col,i)-&
                        Fizeau_transm_E2S_center_freq(col,i))
           if (diff_c .lt. min_diff_c) min_diff_c = diff_c
           if (diff_c .gt. max_diff_c) max_diff_c = diff_c
        end if
     END DO

     ! calcultate the detected signal
     DO i=1,nsteps
        Detected_Signal(col,i) = Fizeau_transm_E2S(col,i)*Mie_Signal(i)
     END DO

     Detected_ACCD_Signal(col) = sum(Detected_Signal(col,:))/nsteps
     print *,"Detected_ACCD_Signal(",col,")=",Detected_ACCD_Signal(col)
  END DO

  ! normalise
  Detected_ACCD_Signal(:) = Detected_ACCD_Signal(:)/&
                            maxval(Detected_ACCD_Signal)
  print *,"Detected_ACCD_Signal = ",Detected_ACCD_Signal

  print *,"differences between airy and lorentzian functions:"
  print *,"min_diff = ",min_diff
  print *,"max_diff = ",max_diff
  print *,"differences between airy and interpolated Airy functions:"
  print *,"min_diff_i = ",min_diff_i
  print *,"max_diff_i = ",max_diff_i
  print *,"differences between airy and Airy (center f only) functions:"
  print *,"min_diff_c = ",min_diff_c
  print *,"max_diff_c = ",max_diff_c

  !  #]
  !  #[ create plots

  ! init the plot
  call gp_init_plot(gp,error_flag,output_type=output_type)

  call gp_set_plot_property(gp,error_flag,&
                            title="test for spectral shape and transmission",&
                            xlabel="frequency offset [GHz]",&
                            ylabel="Mie signal [a.u.]",&
                            xrange=(/min_freq_diff,max_freq_diff/)*1.e-9_r8_,&
!                            xrange=(/-0.5_r8_,0.5_r8_/),&
                            yrange=(/-0.1_r8_,1.1_r8_/) )!,&
!                            AspectRatio=1._r8_ )

  if (plot_mie_peak) then
     !  #[ plot Mie peak
     call gp_add_dataset(gp,&
                         (f-Laser_Freq)*1.e-9,&
                         Mie_Signal,&
                         error_flag,&
                         name="Mie Spectral Shape",&
                         linecolor=gp_color_blue,&
                         linestyle=gp_line_full,&
                         datastyle=DataStyle_Lines)
     call gp_add_ver_line(gp,LOS_Doppler_shift*1.e-9,&
                          error_flag,gp_color_blue,gp_line_dotted)
     write(label_text,"('input LOS wind: ',f6.1,' m/s')") input_LOS_windspeed
     call gp_add_label(gp, label_text,&
                       LOS_Doppler_shift*1.e-9_r8_-0.18_r8_,& ! xpos
                       1.05_r8_,& ! ypos
                       error_flag,&
                       justify=gp_justify_left,&
                       textcolor=gp_color_blue)
     !  #]
  end if

  ! plot transmission functions
  if (first_accd_col_to_plot .eq. last_accd_col_to_plot) then
     write(col_str,'(a14,i2,a1)') '(accd column ',&
          first_accd_col_to_plot,')'
  else
     write(col_str,'(a14,i2,a1,i2,a1)') '(accd columns ',&
          first_accd_col_to_plot,'-',last_accd_col_to_plot,')'
  end if
  
  do col=first_accd_col_to_plot,last_accd_col_to_plot

     if (plot_lipas_transm) then
        !  #[ plot LIPAS style result using the Lorentzian function
        legend = ""
        if (col .eq. first_accd_col_to_plot) &
             legend = "Fizeau transmission LIPAS "//trim(col_str)
        call gp_add_dataset(gp,&
                            (f-Laser_Freq)*1.e-9,&
                            Fizeau_transmission(col,:),&
                            error_flag,&
                            name=legend,&
                            linecolor=gp_color_red,&
                            linestyle=gp_line_full,&
                            datastyle=DataStyle_Lines)
        !  #]
     end if

     if (plot_E2S_transmission) then
        !  #[ plot E2S style result using the Airy function
        legend = ""
        if (col .eq. first_accd_col_to_plot) &
             legend = "Fizeau transmission E2S "//trim(col_str)
        call gp_add_dataset(gp,&
                            (f-Laser_Freq)*1.e-9,&
                            Fizeau_transm_E2S(col,:),&
                            error_flag,&
                            name=legend,&
                            linecolor=gp_color_cyan,&
                            linestyle=gp_line_full,&
                            datastyle=DataStyle_Lines)
        !  #]
     end if

     if (plot_E2S_transm_cntr_f) then
        !  #[ plot E2S style result for center freq. only
        legend = ""
        if (col .eq. first_accd_col_to_plot) &
             legend = "Fizeau transm. E2S center freq. "//trim(col_str)
        call gp_add_dataset(gp,&
                            (f-Laser_Freq)*1.e-9,&
                            Fizeau_transm_E2S_center_freq(col,:),&
                            error_flag,&
                            name=legend,&
                            linecolor=gp_color_black,&
                            linestyle=gp_line_full,&
                            datastyle=DataStyle_Lines)
        !  #]
     end if

     if (plot_E2S_transm_interp) then
        !  #[ plot E2S style result using the Interpolated Airy function
        legend = ""
        if (col .eq. 1) legend = "Fizeau Interpolated transmission E2S "//&
                                 trim(col_str)
        call gp_add_dataset(gp,&
                            (f-Laser_Freq)*1.e-9,&
                            Fizeau_transm_Interp(col,:),&
                            error_flag,&
                            name=legend,&
                            linecolor=gp_color_green,&
                            linestyle=gp_line_full,&
                            datastyle=DataStyle_Lines)
        !  #]
     end if

     if (plot_column_edges) then
        !  #[ draw lines and labels at accd column edges
        call gp_add_ver_line(gp,(Start_Fiz_Freq(col)-Laser_Freq)*1.e-9,&
                             error_flag,gp_color_green,gp_line_dotted)
        call gp_add_ver_line(gp,(End_Fiz_Freq(col)-Laser_Freq)*1.e-9,&
                             error_flag,gp_color_green,gp_line_dotted)

        ! add labels to give typical windspeed values at the ACCD column edges
        write(label_text,"(f6.1,' m/s')") Start_Windspeed(col)
        call gp_add_label(gp, label_text,&
             (Start_Fiz_Freq(col)-Laser_Freq)*1.e-9_r8_-0.02_r8_,& ! xpos
             0.4_r8_,& ! ypos
             error_flag,&
             rotate=90._r8_, justify=gp_justify_left,&
             textcolor=gp_color_green)
        if (col .eq. last_accd_col_to_plot) then
           write(label_text,"(f6.1,' m/s')") End_Windspeed(col)
           call gp_add_label(gp, label_text,&
                (End_Fiz_Freq(col)-Laser_Freq)*1.e-9_r8_-0.02_r8_,& ! xpos
                0.4_r8_,& ! ypos
                error_flag,&
                rotate=90._r8_, justify=gp_justify_left,&
                textcolor=gp_color_green)
        end if
        !  #]
     end if

     if (plot_expected_signal) then
        !  #[ plot the signal that would have been detected by each column
        legend = ""
        if (col .eq. first_accd_col_to_plot) &
             legend = "Detected signal "//trim(col_str)
        call gp_add_dataset(gp,&
                            (f-Laser_Freq)*1.e-9,&
                            Detected_Signal(col,:),&
                            error_flag,&
                            name=legend,&
                            linecolor=gp_color_blue,&
                            linestyle=gp_line_dashed,&
                            datastyle=DataStyle_Lines)
        !  #]
     end if
  end do

  if (plot_accd_bin_signals) then
     !  #[ plot the signal that would have been detected by the system
     legend = "Detected ACCD signal"
     call gp_add_dataset(gp,&
                         (Start_Fiz_Freq(:)+0.5_r8_*Fiz_ColumnWidth_Freq &
                                           -Laser_Freq)*1.e-9_r8_,&
                         Detected_ACCD_Signal(:),&
                         error_flag,&
                         name=legend,&
                         linecolor=gp_color_red,&
                         linestyle=gp_line_full,&
                         symbol=gp_symbol_filledcircle,&
                         datastyle=DataStyle_LinesPoints)
     !  #]
  end if

  !  #[ draw some horizontal lines for convenience
  call gp_add_hor_line(gp,0.0_r8_,error_flag,gp_color_green,gp_line_dotted)
  call gp_add_hor_line(gp,0.5_r8_,error_flag,gp_color_green,gp_line_dotted)

!  call gp_add_ver_line(gp,0._r8_,error_flag,gp_color_green,gp_line_dotted)
!  call gp_add_ver_line(gp,-0.5e-9_r8_*Mie_Line_Width,&
!                       error_flag,gp_color_green,gp_line_dotted)
!  call gp_add_ver_line(gp, 0.5e-9_r8_*Mie_Line_Width,&
!                       error_flag,gp_color_green,gp_line_dotted)
!  call gp_add_ver_line(gp,-0.5e-9_r8_*Fiz_FWHM_Freq,&
!                       error_flag,gp_color_green,gp_line_dotted)
!  call gp_add_ver_line(gp, 0.5e-9_r8_*Fiz_FWHM_Freq,&
!                       error_flag,gp_color_green,gp_line_dotted)
  !  #]

  ! create and display the plots
  call gp_create_plot(gp,OutputFilename,error_flag)

  ! close down the plotting system
  call gp_close_plot(gp)
  !  #]
  !  #[ clean up
  deallocate(f,wavelength,Mie_Signal,&
             f_i,wavelength_i,Mie_Signal_i,&
             Fizeau_transmission,Fizeau_transm_E2S,&
             Fizeau_transm_E2S_i,Fizeau_transm_E2S_center_freq,&
             Fizeau_transm_Interp,&
             Start_Fiz_Freq, End_Fiz_Freq,&
             Start_Fiz_Wavelength, End_Fiz_Wavelength,&
             Start_Windspeed, End_Windspeed,&
             Detected_Signal,Detected_ACCD_Signal)
  call delete_profile(Fizeau_transm_Col1)
  !  #]
contains
  !----------------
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
  function freq_to_wavelen(f) result(l)
    !  #[ ! convert freqency to wavelength
    real(r8_), intent(in) :: f ! [Hz]
    real(r8_)             :: l ! [m] result
    l = speed_of_light/f
  end function freq_to_wavelen
    !  #]
  function wavelen_to_freq(l) result(f)
    !  #[ ! convert wavelength to freqency
    real(r8_), intent(in) :: l ! [m]
    real(r8_)             :: f ! [Hz] result
    f = speed_of_light/l
  end function wavelen_to_freq
    !  #]
  function dfreq_to_dwavelen(f,df) result(dl)
    !  #[ ! convert freqency diff to wavelength diff
    !       note that a positive df will result in a negative dl !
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
    real(r8_), intent(in) :: df,f ! input [Hz]
    real(r8_)             :: sp   ! result [m/s]

    sp = -speed_of_light*df/(2._r8_*(f+df))
  end function doppler_df_to_windspeed
    !  #]
  function windspeed_to_doppler_df(sp,f) result(df)
    !  #[
    real(r8_), intent(in) :: sp,f ! input [m/s],[Hz]
    real(r8_)             :: df   ! result [Hz]

    df = -2._r8_*sp*f/(speed_of_light+2._r8_*sp)
  end function windspeed_to_doppler_df
    !  #]
  function doppler_dl_to_windspeed(dl,l) result(sp)
    !  #[
    real(r8_), intent(in) :: dl,l ! input [m]
    real(r8_)             :: sp   ! result [m/s]

    sp = speed_of_light*dl/(2._r8_*l)
  end function doppler_dl_to_windspeed
    !  #]
  function windspeed_to_doppler_dl(sp,l) result(dl)
    !  #[
    real(r8_), intent(in) :: sp,l ! input [m/s],[m]
    real(r8_)             :: dl   ! result [m]

    dl = 2._r8_*sp*l/speed_of_light
  end function windspeed_to_doppler_dl
    !  #]
  !----------------
end program Test_Mie_Spectral_Shape
