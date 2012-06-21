!
Module rtlimb_const
  ! Description:
  ! Definition of all parameters (constants) for RTLIMB
  !
  ! Copyright:
  !    This software is based on software developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0   16/03/2004  Original, adapted from rttov_const for RTMIPAS (N Bormann)
  !

  Use parkind1, Only : jpim,    jprb

  Implicit none

  !1.1 general
  !-----------
  ! Version number of the current code
  Integer(Kind=jpim), Parameter :: version = 1
  Integer(Kind=jpim), Parameter :: release = 1
  Integer(Kind=jpim), Parameter :: minor_version = 1

  Integer(Kind=jpim), Parameter :: version_compatible_min = 1 ! minimum version number 
  Integer(Kind=jpim), Parameter :: version_compatible_max = 2 ! maximum version number 
          ! compatible for coefficients.
          ! coef files with "id_comp_lvl" outside range will be rejected

  Character (len=16), Parameter :: rtlimb_magic_string = '%RTLIMB_COEFF   '
  Real(Kind=jprb),               Parameter :: rtlimb_magic_number = 1.2345E+12_jprb

  Integer(Kind=jpim), Parameter :: default_err_unit = 0  ! standard error unit number
                              ! standard error unit number is 7 for HPUX

!  Real(Kind=jprb),               Parameter :: rmdi = -9999.99_jprb

  !1.2 physical constants
  !----------------------
  ! Molecular weights  (g/mole) are calculated by adding NIST Standard Atomic Weights
  ! Molecular weight of dry air refers to US standard atmosphere 1976
  ! NIST  Standard Atomic Weight are:
  ! H    1.00794   (7) 
  ! C   12.0107    (8)
  ! N   14.0067    (2)
  ! O   15.9994    (3)
  Real(Kind=jprb), Parameter :: mair = 28.9644_jprb
  Real(Kind=jprb), Parameter :: mh2o = 18.01528_jprb
  Real(Kind=jprb), Parameter :: mo3  = 47.9982_jprb
  Real(Kind=jprb), Parameter :: mco2 = 44.0095_jprb
  Real(Kind=jprb), Parameter :: mch4 = 16.04246_jprb
  Real(Kind=jprb), Parameter :: mn2o = 44.0128_jprb
  Real(Kind=jprb), Parameter :: mco  = 28.0101_jprb

  ! Gravity from NIST 9.80665 ms-1 (exact)  
  Real(Kind=jprb), Parameter :: gravity = 9.80665_jprb

  !
  ! Kaye & Laby latest library edition is 16e 1995, and gives 
  ! * standard value  g = 9.80665 ms-1 exactly (p.191)
  ! * earth mean radius r= 6371.00 km (p191) 
  !    [defined as [(r_equator)^2 (r_pole)]^1/3]  
  Real(Kind=jprb), Parameter :: pi      = 3.1415926535_jprb
  Real(Kind=jprb), Parameter :: deg2rad = pi/180.0_jprb
  Real(Kind=jprb), Parameter :: earthradius = 6371.00_jprb

  ! The Cosmic Microwave Background Spectrum from the Full COBE FIRAS Data Set
  ! Fixsen D.J. et all
  ! Astrophysical Journal v.473, p.576 December 1996
  ! CMBR = 2.728 +- 0.004K
  Real(Kind=jprb), Parameter :: tcosmic     = 2.728_jprb

  !1.3 satellite and instrument information
  !----------------------------------------

  !platform id codes
  Integer(Kind=jpim), Parameter :: nplatforms = 20
  Integer(Kind=jpim), Parameter :: &
       platform_id_noaa     = 1, &
       platform_id_dmsp     = 2, &
       platform_id_meteosat = 3, &
       platform_id_goes     = 4, &
       platform_id_gms      = 5, &
       platform_id_fy2      = 6, &
       platform_id_trmm     = 7, &
       platform_id_ers      = 8, &
       platform_id_eos      = 9, &
       platform_id_metop    = 10, &
       platform_id_envisat  = 11, &
       platform_id_msg      = 12, &
       platform_id_fy1      = 13, &
       platform_id_adeos    = 14, &
       platform_id_mtsat    = 15, &
       platform_id_coriolis = 16, &
       platform_id_npoess   = 17, &
       platform_id_gifts    = 18

  !platform names
  Character (len=8), Parameter :: platform_name(nplatforms) = &
       (/ 'noaa    ', 'dmsp    ', 'meteosat', 'goes    ', 'gms     ', &
          'fy2     ', 'trmm    ', 'ers     ', 'eos     ', 'metop   ', &
          'envisat ', 'msg     ', 'fy1     ', 'adeos   ', 'mtsat   ', &
          'coriolis', 'npoess  ', 'gifts   ', 'xxxxxxxx', 'xxxxxxxx'/)

  !instrument id codes
  Integer(Kind=jpim), Parameter :: &
       inst_id_hirs   =  0, &
       inst_id_msu    =  1, &
       inst_id_ssu    =  2, &
       inst_id_amsua  =  3, &
       inst_id_amsub  =  4, &
       inst_id_avhrr  =  5, &
       inst_id_ssmi   =  6, &
       inst_id_vtpr1  =  7, &
       inst_id_vtpr2  =  8, &
       inst_id_tmi    =  9, &
       inst_id_ssmis  = 10, &
       inst_id_airs   = 11, &
       inst_id_hsb    = 12, &
       inst_id_modis  = 13, &
       inst_id_atsr   = 14, &
       inst_id_mhs    = 15, &
       inst_id_iasi   = 16, &
       inst_id_amsr   = 17, &
       inst_id_mtsatim= 18, &
       inst_id_atms   = 19, &
       inst_id_mviri  = 20, &
       inst_id_seviri = 21, &
       inst_id_goesim = 22, &
       inst_id_goessd = 23, &
       inst_id_gmsim  = 24, &
       inst_id_vissr  = 25, &
       inst_id_mvisr  = 26, &
       inst_id_cris   = 27, &
       inst_id_cmis   = 28, &
       inst_id_viirs  = 29, &
       inst_id_windsat= 30, &
       inst_id_gifts  = 31, &
       inst_id_mipas  = 32, &
       inst_id_mls    = 33


  Integer(Kind=jpim), Parameter :: ninst = 35
  ! List of instruments  !!!! HIRS is number 0
  Character (len=8), Dimension(0:ninst-1) :: inst_name  =                &
       & (/ 'hirs    ', 'msu     ', 'ssu     ', 'amsua   ', 'amsub   ',  &
       &    'avhrr   ', 'ssmi    ', 'vtpr1   ', 'vtpr2   ', 'tmi     ',  &
       &    'ssmis   ', 'airs    ', 'hsb     ', 'modis   ', 'atsr    ',  &
       &    'mhs     ', 'iasi    ', 'amsr    ', 'imager  ', 'atms    ',  &
       &    'mviri   ', 'seviri  ', 'imager  ', 'sounder ', 'imager  ',  &
       &    'vissr   ', 'mvisr   ', 'cris    ', 'cmis    ', 'viirs   ',  &
       &    'windsat ', 'gifts   ', 'mipas   ', 'mls     ', 'xxxxxxxx'   /)


  !1.4 Coefficient file Section names
  !----------------------------------
  Integer(Kind=jpim), Parameter :: nsections = 14
  Character(len=21), Parameter :: section_types(nsections) = &
    (/ 'IDENTIFICATION       ', 'LINE-BY-LINE         ', &
       'FAST_MODEL_VARIABLES ', 'FILTER_FUNCTIONS     ', &
       'FUNDAMENTAL_CONSTANTS', 'SSIREM               ', &
       'FASTEM               ', 'REFERENCE_PROFILE    ', &
       'PROFILE_LIMITS       ', 'FAST_COEFFICIENTS    ', &
       'COEF_SUB_FILES       ', 'GAZ_UNITS            ', &
       'TANGENT_LEVELS       ', 'FOV                  '  /)

  !sensors id codes
  Integer(Kind=jpim), Parameter :: nsensors = 3
  Integer(Kind=jpim), Parameter :: &
       sensor_id_ir     = 1, &
       sensor_id_mw     = 2, &
       sensor_id_hi     = 3

  !sensors names
  Character (len=2), Parameter :: sensor_name(nsensors) = &
       (/ 'ir', 'mw', 'hi' /)

  !gas id codes
  Integer(Kind=jpim), Parameter :: ngases_max = 8
  Integer(Kind=jpim), Parameter :: &
       & gas_id_mixed       = 1, &
       & gas_id_watervapour = 2, &
       & gas_id_ozone       = 3, &
       & gas_id_wvcont      = 4, &
       & gas_id_co2         = 5, &
       & gas_id_n2o         = 6, &
       & gas_id_co          = 7, &
       & gas_id_ch4         = 8
 
  !gas names
  Character (len=12), Parameter :: gas_name(ngases_max) = &
       & (/ 'Mixed_gases ', &
       &    'Water_vapour', &
       &    'Ozone       ', &
       &    'WV_Continuum', &
       &    'CO2         ', &
       &    'N2O         ', &
       &    'CO          ', &
       &    'CH4         ' /)

  !gas units 
  Integer(Kind=jpim), Parameter :: ngases_unit = 2
  Integer(Kind=jpim), Parameter :: &
       & gas_unit_specconc  = 1, &
       & gas_unit_ppmv      = 2
  Character (len=12), Parameter :: gas_unit_name(ngases_unit) = &
       & (/ 'spec. concen', &
       &    'ppmv        '  /)


  !1.5 error reporting
  !-------------------
  !error status values
  Integer(Kind=jpim), Parameter :: nerrorstatus = 3
  Integer(Kind=jpim), Parameter :: errorstatus_success = 0
  Integer(Kind=jpim), Parameter :: errorstatus_warning = 1
  Integer(Kind=jpim), Parameter :: errorstatus_fatal   = 2
  Integer(Kind=jpim), Parameter :: errorstatus_info    = 3
  Character(len=*), Parameter :: errorstatus_text(0:nerrorstatus) = &
       (/ 'success', &
       'warning', &
       'fatal  ', &
       'info   '  /)
  Integer(Kind=jpim) :: error_unit   ! logical unit for the error messages
  Logical :: verbose_message(0:nerrorstatus) !verbose flag for each error level
  Logical :: err_init ! true if error module already initialised
  Data err_init/.false./

  !1.6 surface types
  !-----------------
  Integer(Kind=jpim), Parameter :: nsurftype = 2

  !1.8 Hard limits for control of input profile
  !--------------------------------------------
  ! Temperature
  Real(Kind=jprb), Parameter :: tmax   = 400.0_jprb       ! degK
  Real(Kind=jprb), Parameter :: tmin   = 90.0_jprb        ! degK
  ! Water Vapour
  Real(Kind=jprb), Parameter :: qmax   = 0.60E+06_jprb    ! ppmv 0.373 kg/kg
  Real(Kind=jprb), Parameter :: qmin   = 0.00_jprb        ! ppmv 
  ! Ozone
  Real(Kind=jprb), Parameter :: o3max  = 1000.0_jprb      ! ppmv  1.657E-3 kg/kg
  Real(Kind=jprb), Parameter :: o3min  = 0.0_jprb         ! ppmv
  ! CO2
  Real(Kind=jprb), Parameter :: co2max = 1000.0_jprb      ! ppmv  
  Real(Kind=jprb), Parameter :: co2min = 0.0_jprb         ! ppmv
  ! Cloud Liquid Water
  Real(Kind=jprb), Parameter :: clwmax = 1.0_jprb         ! kg/kg  
  Real(Kind=jprb), Parameter :: clwmin = 0.0_jprb         ! kg/kg
  ! Surface Pressure
  Real(Kind=jprb), Parameter :: pmax   = 1200.0_jprb      ! surface pressure hPa
  Real(Kind=jprb), Parameter :: pmin   = 400.0_jprb       ! hPa
  ! Surface Wind
  Real(Kind=jprb), Parameter :: wmax   =  100.0_jprb      ! surface wind speed (m/s)
  ! Zenith Angle
  Real(Kind=jprb), Parameter :: zenmax = 75.0_jprb        ! zenith angle (Deg) = secant 3.86
  ! Cloud Top Pressure
  Real(Kind=jprb), Parameter :: ctpmax = 1100.0_jprb      ! (hPa)
  Real(Kind=jprb), Parameter :: ctpmin =   50.0_jprb      ! (hPa)


  !1.9  Maximum Optical Depth
  !--------------------------
  ! maximum value of optical depth for transmittance calculation
  ! e(-30) -> 10**-14
  ! e(-50) -> 10**-22
  Real(Kind=jprb), Parameter  :: max_optical_depth = 50._jprb 

  !2 RTTOV7 aux parameters
  !-------------------------
  Integer(Kind=jpim), Parameter :: fastem_sp = 5  ! max. number of fastem surface parameters
  Real(Kind=jprb), Parameter    :: pressure_top = 0.004985_jprb ! Pressure of top level for 
                                                ! Line/Line calculations (hPa)
                             ! Note that this is only used for old RTTOV coefs.

  !3.1  Parameters used for height calculations
  !--------------------------------------------
  Real(Kind=jprb), Parameter  :: Epsilon = 0.62198_jprb
  Real(Kind=jprb), Parameter  :: C_virtual = 1.0E-3_jprb*(1.0_jprb/Epsilon - 1.0_jprb)
  Real(Kind=jprb), Parameter  :: R       = 287.05_jprb
  Real(Kind=jprb), Parameter  :: Rog     = R/gravity

  !3.2  Parameters used geoid calculations (rtlimb_g_lat)
  !-----------------------------------------------
  Real(Kind=jprb), Parameter :: flatt = 3.3528107e-3_jprb! Flattening of the Earth - Geodetic Reference System 1980
  Real(Kind=jprb), Parameter :: rearth = 6378.137_jprb   ! radius of the earth (km) - Geodetic Reference System 1980
  Real(Kind=jprb), Parameter :: omega  = 7292115E-11! Geodetic Reference System 1980
  Real(Kind=jprb), Parameter :: grave = 9.7803267715_jprb! Normal gravity at equator (m/s2) - Geodetic Reference System 1980

  !3.2  Parameters used for refractivity calculations
  !--------------------------------------------------
  Real(Kind=jprb), Parameter    :: atmb = 1013.25_jprb    ! Pressure conversion mb --> atm
  Real(Kind=jprb), Parameter    :: tref = 288.16_jprb ! Ref.Temperature for Edlen refrac. calc.
  Real(Kind=jprb), Parameter    :: runi = 8.314510_jprb
  Real(Kind=jprb), Parameter    :: avog = 6.0221367e+23_jprb
  Real(Kind=jprb), Parameter    :: argmin = 9.99999E-37_jprb
  Real(Kind=jprb), Parameter    :: logmin = -87.49823_jprb
  Integer(Kind=jpim), Parameter :: mpath_split = 10 ! Number of sub-paths in raytracing 

  !4. Parameters used for gas recognition
  !--------------------------------------
  Integer(Kind=jpim), Parameter   :: mxgas = 28
  Character(len=6), Dimension(mxgas) :: cgas = (/     &
        'h2o   ','o3    ','co2   ','n2o   ','ch4   ','no2   ','hno3  ',   &
        'n2o5  ','clono2','co    ','no    ','so2   ','nh3   ','hno4  ',   & 
        'clo   ','ocs   ','hocl  ','hcn   ','h2o2  ','c2h2  ','c2h6  ',   &
        'f14   ','ccl4  ','cof2  ','sf6   ','f11   ','f12   ','f22   '/)

  !5. Conversion ppmv <-> mixratio
  !--------------------------------------

  Real(Kind=jprb), Parameter :: q_mixratio_to_ppmv  = 1.60771704e+6_JPRB
  Real(Kind=jprb), Parameter :: q_ppmv_to_mixratio  = 1.0_JPRB/1.60771704e+6_JPRB
  Real(Kind=jprb), Parameter :: o3_mixratio_to_ppmv = 6.03504e+5_JPRB
  Real(Kind=jprb), Parameter :: o3_ppmv_to_mixratio = 1.0_JPRB/6.03504e+5_JPRB

End Module rtlimb_const
