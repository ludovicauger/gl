MODULE TM5_PHOTOLYSIS_NEW

!     Purpose.
!     --------
!       Contains look-up tables for photolysis rates
!
!     Author.
!     -------
!        V. Huijnen (KNMI)
!        based on TM5 routine photolysis_data.F90
!
!     Modifications.
!     --------------
!        Original : 23 July 2012
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
 
IMPLICIT NONE
SAVE


INTEGER(KIND=JPIM), PARAMETER :: NPHOTO = 20

INTEGER(KIND=JPIM), PARAMETER :: jo3d  =  1
INTEGER(KIND=JPIM), PARAMETER :: jno2  =  2
INTEGER(KIND=JPIM), PARAMETER :: jh2o2 =  3
INTEGER(KIND=JPIM), PARAMETER :: jhno3 =  4
INTEGER(KIND=JPIM), PARAMETER :: jhno4 =  5
INTEGER(KIND=JPIM), PARAMETER :: jn2o5 =  6
INTEGER(KIND=JPIM), PARAMETER :: jach2o=  7
INTEGER(KIND=JPIM), PARAMETER :: jbch2o=  8
INTEGER(KIND=JPIM), PARAMETER :: jmepe =  9
INTEGER(KIND=JPIM), PARAMETER :: jano3 = 10
INTEGER(KIND=JPIM), PARAMETER :: jbno3 = 11
INTEGER(KIND=JPIM), PARAMETER :: jpan  = 12
INTEGER(KIND=JPIM), PARAMETER :: jorgn = 13
INTEGER(KIND=JPIM), PARAMETER :: j45   = 14
INTEGER(KIND=JPIM), PARAMETER :: j74   = 15
INTEGER(KIND=JPIM), PARAMETER :: jrooh = 16
INTEGER(KIND=JPIM), PARAMETER :: jo2   = 17
INTEGER(KIND=JPIM), PARAMETER :: jispd  =18
INTEGER(KIND=JPIM), PARAMETER :: ja_acet =19
INTEGER(KIND=JPIM), PARAMETER :: jb_acet =20

CHARACTER(len=8), DIMENSION(NPHOTO), PARAMETER ::  jnam = (/  &
  &   'jo3d    ','jno2    ','jh2o2   ','jhno3   ','jhno4   ', &
  &   'jn2o5   ','jach2o  ','jbch2o  ','jmepe   ','jano3   ', &
  &   'jbno3   ','jpan    ','jorgn   ','j45     ','j74     ', &
  &   'jrooh   ','jo2     ','jispd   ','ja_acet ','jb_acet '/)


INTEGER(KIND=JPIM), PARAMETER  :: NTEMP_MAX = 34    ! Maximal number of temperature intervals for lookup tables
INTEGER(KIND=JPIM), PARAMETER  :: maxwav = 122      ! maximal number of wave length intervals
INTEGER(KIND=JPIM), PARAMETER  :: maxw = 120        !maximal number of wave length intervals for calculations
! purely o2 and o3 absorbing atmosphere
INTEGER(KIND=JPIM), PARAMETER  :: nmom = 16         ! number of moments of phase functions
INTEGER(KIND=JPIM), PARAMETER  :: nbands_trop = 7   !  number of wave length intervals (bands)
INTEGER(KIND=JPIM), PARAMETER  :: ngrid = 2         ! number of spectral grid types normal and high angle
! o2 cross section in band 1
REAL(KIND=JPRB),DIMENSION(16),PARAMETER :: CROSS_O2 = (/ &
    &   7.35E-24, 7.28E-24, 6.98E-24, 6.60E-24, 6.13E-24, 5.74E-24, 5.27E-24,&
    &   4.75E-24, 4.27E-24, 3.78E-24, 3.21E-24, 2.70E-24, 2.23E-24, 1.79E-24,&
    &   1.38E-24, 1.05E-24 /)

! rayleigh scattering cross section [cm^2/part.]
REAL(KIND=JPRB),DIMENSION(maxwav)        ::CS_RAY
!cross sections [cm^2/part.]
REAL(KIND=JPRB),DIMENSION(maxwav,NPHOTO)     ::CS
!  effective scattering cross section [cm^2/p]
!  effective absorption cross section [cm^2/p]
!  effective asymmetry factor
!  extinction coefficient [1/km]
REAL(KIND=JPRB),DIMENSION(maxwav,8,4)      :: SCA,ABS_EFF, GFAC, EXT
!     different aerosol types:                                          
!        1 = rural aerosol                                              
!        2 = maritime aerosol                                           
!        3 = urban aerosol                                              
!        4 = free troposphere aerosol                                   
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: pn_ref = (/ 15000., 4000., 20000., 5000./) 

! The wavelengths < 204 nm are not yet considered for the tropospheric version
! ------------------------------------------------------------------------
! O2 absorption features:
! ------------------------------------------------------------------------
! ( 121.4 - 121.9 nm Lyman-Alpha line         : removed in trop version)
! (  100 - 175   nm  Schumann-Runge continuum : removed in trop version)
! (  175 - 204   nm  Schumann-Runge bands     : removed in trop version)
!    204 - 241   nm  Herzberg continuum       : include scattering effects
!
! ------------------------------------------------------------------------
! O3 absorption features:
! ------------------------------------------------------------------------
!    204 - 240   nm  (no name)                : include scattering effects
!    240 - 310   nm  Hartley band             : include scattering effects
!    310 - 400   nm  Huggins band             : include scattering effects 
!    400 - 850   nm  Chappuis bands           : include scattering effects
!
! ------------------------------------------------------------------------
! Scattering bands: The selection of the bands and their effective
!                   wavelengths are inspired on Landgraf and Crutzen
! ------------------------------------------------------------------------
!     band     spectral range      eff. wavelength    index spectral grid
! ------------------------------------------------------------------------
!     1        204.082 - 240.964 nm    205.128             1
!     2        240.964 - 289.855 nm    287.770            29
!     3        289.855 - 305.500 nm    303.000            33
!     4        305.500 - 313.500 nm    309.000            39
!     5        313.500 - 337.500 nm    320.000            46
!     6        337.500 - 422.500 nm    370.000            56
!     7        422.500 - 735.000 nm    580.000            98
!
! JEW : band 7 has been optimized and truncated down to end of NO3 spectra
! JEW : Removal of bins < 204nm and >640nm reduces the main spectral array by ~25%
! JEW : Band limits for band 7 have subsequently changed

! Effective wavelength for TM5 photolysis calculation
REAL(KIND=JPRB),DIMENSION(7),  PARAMETER     :: WL_EFF = (/ &
      &     205., 288., 303.,309.,320.,370.,580. /)
	 
! Wavelengths at which MACC aerosol input is expected
REAL(KIND=JPRB), DIMENSION(2), PARAMETER   :: WL_AER = (/ &
      &     340., 645. /)


INTEGER(KIND=JPIM),DIMENSION(7),PARAMETER   :: &          
      &     lini  = (/1,  18,  31,  40,  48,  61,  78 /),        &
      &     lfin  = (/17, 30,  39,  47,  60,  77,  122/),        &
      &     lmid  = (/2,  30,  36,  43,  54,  67,  115/)

INTEGER(KIND=JPIM),DIMENSION(7),PARAMETER    :: &          
      &     lini_gridA  = (/1,  18,  31,  40,  48,  63,  90/),   &
      &     lfin_gridA  = (/17, 30,  39,  47,  62,  89,  122/),  &
      &     lmid_gridA  = (/4,  30,  36,  45,  59,  70,  115/)

! maximum zenith angle for photolysis calculations
REAL(KIND=JPRB),PARAMETER      :: sza_limit =  85. !calculations are shut off at sza=85


REAL(KIND=JPRB),DIMENSION(maxwav)    :: wave  !wavelength in the middle of the interval
REAL(KIND=JPRB),DIMENSION(maxwav+54) :: wave_full ! full 8 band grid 
REAL(KIND=JPRB),DIMENSION(maxwav)    :: dwave  !width of the wavelength intervals [cm]
REAL(KIND=JPRB),DIMENSION(maxwav+54) :: dwave_full 
REAL(KIND=JPRB),DIMENSION(maxwav)    :: RD, PHI0  ! METHYLGLYOXAL

!VH REAL(KIND=JPRB),DIMENSION(NTEMP_MAX)        :: temp_ind

! extra-terrestrial flux per wave length bin
REAL(KIND=JPRB),DIMENSION(maxwav)    :: FLUX


!--------------------------------------------------------------         
! Lookup table of temperature dependent cross-section values
!--------------------------------------------------------------         
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_NO2 = 89
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_CO = 89
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_HNO3= 65
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_O3= 65
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_PAN = 65
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_H2O2 = 45
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_N2O5 = 55
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_CH2O = 90
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_NO3 = 62
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_CH3COCHO = 52
INTEGER(KIND=JPIM),PARAMETER               :: NWAV_ACET = 89

REAL(KIND=JPRB),DIMENSION(MAXWAV,NTEMP_MAX)    ::   xs_o3_look
REAL(KIND=JPRB),DIMENSION(NWAV_HNO3,NTEMP_MAX) ::   xs_hno3_look
REAL(KIND=JPRB),DIMENSION(NWAV_O3,NTEMP_MAX)   ::   qy_o3_look 
REAL(KIND=JPRB),DIMENSION(NWAV_PAN,NTEMP_MAX)  ::   xs_pan_look 
REAL(KIND=JPRB),DIMENSION(NWAV_H2O2,NTEMP_MAX) ::   xs_h2o2_look
REAL(KIND=JPRB),DIMENSION(NWAV_N2O5,NTEMP_MAX) ::   xs_n2o5_look
REAL(KIND=JPRB),DIMENSION(NWAV_NO2,NTEMP_MAX)  ::   xs_no2_look,qy_no2_look
REAL(KIND=JPRB),DIMENSION(NWAV_CO,NTEMP_MAX)   ::   qy_co_look
REAL(KIND=JPRB),DIMENSION(NWAV_NO3,NTEMP_MAX)  ::   xs_no3_look
REAL(KIND=JPRB),DIMENSION(NWAV_CH2O,NTEMP_MAX) ::   xs_ch2o_look 
! constants for acetone qy
REAL(KIND=JPRB),DIMENSION(NWAV_ACET,NTEMP_MAX) ::   a1_acet,a2_acet,a3_acet,a4_acet  


!=================================================================================================
!First tropospheric band is temperature independent for H2O2.N2O5,HCHO and NO2 therefore remove from large temp dep. arrays.

  REAL(KIND=JPRB),DIMENSION(17),PARAMETER :: cs_h2o2 = (/  &
         &       4.34E-19,  4.07E-19,  3.85E-19,  3.63E-19,  3.41E-19,  3.18E-19,  2.95E-19, &  
         &       2.72E-19,  2.50E-19,  2.30E-19,  2.10E-19,  1.92E-19,  1.74E-19,  1.57E-19, &  
         &       1.41E-19,  1.26E-19,  1.13E-19/)

  REAL(KIND=JPRB),DIMENSION(17),PARAMETER :: cs_n2o5 =(/ & 
         &       8.049E-18, 7.208E-18, 6.212E-18, 4.853E-18, 3.925E-18, 3.248E-18, 2.619E-18, &
         &       2.087E-18, 1.661E-18, 1.349E-18, 1.131E-18, 9.549E-19, 8.353E-18, 7.427E-19, &
         &       6.762E-19, 6.095E-19, 5.229E-19/) 
  
  REAL(KIND=JPRB),DIMENSION(17),PARAMETER ::  cs_ch2o =(/ &
         &        0.00E+00,  0.00E+00,  0.00E+00, 0.00E+00, 0.00E+00,  0.00E+00,  0.00E+00, &
         &        0.00E+00,  0.00E+00,  0.00E+00, 0.00E+00, 1.844E-22, 3.311E-22, 3.198E-22, &
         &        6.982E-22, 7.341E-22, 1.383E-21/)
           
  REAL(KIND=JPRB),DIMENSION(17),PARAMETER :: cs_o2   =(/ & 
         &       7.35E-24, 7.28E-24, 6.98E-24, 6.60E-24, 6.13E-24, 5.74E-24, 5.27E-24,&
         &       4.75E-24, 4.27E-24, 3.78E-24, 3.21E-24, 2.70E-24, 2.23E-24, 1.79E-24,&
         &       1.38E-24, 1.05E-24, 5.00E-25/)             
              
! Reference : JPL 2006, 4-40  
  REAL(KIND=JPRB),DIMENSION(62),PARAMETER :: cs_hno4 =(/ &
                   &   4.43E-18,  3.64E-18,  3.09E-18,  2.54E-18,  2.13E-18,  1.78E-18,  1.51E-18, &  
                   &   1.30E-18,  1.13E-18,  1.01E-18,  9.07E-19,  8.33E-19,  7.65E-19,  7.06E-19, &  
                   &   6.48E-19,  5.91E-19,  5.36E-19,  4.83E-19,  4.36E-19,  3.93E-19,  3.53E-19, &   
                   &   3.10E-19,  2.69E-19,  2.31E-19,  1.96E-19,  1.61E-19,  1.27E-19,  9.53E-20, &  
                   &   7.01E-20,  4.93E-20,  3.31E-20,  2.14E-20,  1.60E-20,  1.40E-20,  1.30E-20, &  
                   &   1.20E-20,  1.10E-20,  1.00E-20,  9.00E-21,  8.20E-21,  7.40E-21,  6.60E-21, &  
                   &   5.80E-21,  5.00E-21,  4.60E-21,  4.20E-21,  3.80E-21,  3.40E-21,  3.00E-21, &  
                   &   2.80E-21,  2.60E-21,  2.40E-21,  2.20E-21,  2.00E-21,  1.80E-21,  1.50E-21, &  
                   &   1.10E-21,  7.00E-22,  0.00E+00,  0.00E+00,  0.00E+00,  0.00E+00/)
          
          
! Reference : JPL 2003, P.4-23   
   REAL(KIND=JPRB),DIMENSION(89),PARAMETER :: cs_ch3ooh =(/ &
                    &     3.061E-19, 3.061E-19, 3.061E-19, 3.061E-19, 2.961E-19, 2.503E-19, 2.138E-19, & 
                    &     1.764E-19, 1.483E-19, 1.340E-19, 1.194E-19, 1.045E-19, 9.187E-20, 8.221E-20, &
                    &     7.233E-20, 6.221E-20, 5.548E-20, 4.932E-20, 4.301E-20, 3.757E-20, 3.302E-20, & 
                    &     2.835E-20, 2.436E-20, 2.139E-20, 1.833E-20, 1.571E-20, 1.342E-20, 1.107E-20, & 
                    &     9.425E-21, 7.792E-21, 6.348E-21, 5.137E-21, 4.380E-21, 4.100E-21, 3.930E-21, & 
                    &     3.760E-21, 3.590E-21, 3.420E-21, 3.250E-21, 3.080E-21, 2.910E-21, 2.740E-21, &  
                    &     2.570E-21, 2.400E-21, 2.300E-21, 2.200E-21, 2.100E-21, 2.000E-21, 1.900E-21, & 
                    &     1.800E-21, 1.700E-21, 1.600E-21, 1.500E-21, 1.400E-21, 1.339E-21, 1.247E-21, & 
                    &     1.126E-21, 1.003E-21, 7.900E-22, 6.300E-22, 4.700E-22, 3.700E-22, 2.700E-22, & 
                    &     2.150E-22, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00/)
        
! Reference : JPL 2006, P 4-71   
   REAL(KIND=JPRB),DIMENSION(120),PARAMETER :: cs_ch3cocho =(/ &
                    &     2.280E-19, 1.489E-19, 9.624E-20, 6.968E-20, 5.036E-20, 3.627E-20, 2.581E-20, & 
                    &     1.729E-20, 1.440E-20, 1.435E-20, 1.460E-20, 1.521E-20, 1.619E-20, 1.743E-20, & 
                    &     1.908E-20, 2.036E-20, 2.207E-20, 2.312E-20, 2.509E-20, 2.697E-20, 2.807E-20, & 
                    &     3.175E-20, 3.343E-20, 3.580E-20, 4.070E-20, 4.234E-20, 4.473E-20, 4.906E-20, & 
                    &     4.782E-20, 4.712E-20, 4.813E-20, 4.120E-20, 3.760E-20, 3.690E-20, 3.700E-20, & 
                    &     3.740E-20, 3.740E-20, 3.620E-20, 3.380E-20, 3.150E-20, 2.920E-20, 2.710E-20, & 
                    &     2.520E-20, 2.340E-20, 2.180E-20, 2.060E-20, 1.970E-20, 1.900E-20, 1.860E-20, & 
                    &     1.860E-20, 1.870E-20, 1.820E-20, 1.680E-20, 1.500E-20, 1.340E-20, 1.180E-20, & 
                    &     9.670E-21, 8.110E-21, 6.470E-21, 4.950E-21, 3.220E-21, 2.950E-21, 3.850E-21, & 
                    &     5.560E-21, 7.650E-21, 1.080E-20, 1.470E-20, 1.900E-20, 2.420E-20, 3.200E-20, & 
                    &     4.030E-20, 4.670E-20, 5.620E-20, 6.920E-20, 8.520E-20, 9.690E-20, 1.020E-19, & 
                    &     1.030E-19, 1.040E-19, 1.080E-19, 9.940E-20, 9.620E-20, 8.680E-20, 3.690E-20, & 
                    &     9.140E-21, 2.680E-21, 1.080E-21, 6.270E-22, 3.920E-22, 2.430E-22, 1.740E-22, & 
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, &
                    &     0.000E+00/)
                        
! Reference : average 1-C4H9ONO2 & 2-C4H9ONO2 (IUPAC data sheet P18 and P19)
! JEW: The absorption spectrum of 2-C4H9ONO2 is mirrored around the maxiumum.
    REAL(KIND=JPRB),DIMENSION(62),PARAMETER :: cs_orgn =(/ &
 &   5.250E-018, 4.398E-018, 3.609E-018, 2.804E-018, 2.172E-018, 1.595E-018, 1.130E-018, &
        &   7.710E-019, 5.025E-019, 3.714E-019, 2.623E-019, 1.900E-019, 1.342E-019, 9.905E-020, &
        &   7.285E-020, 5.245E-020, 4.052E-020, 3.110E-020, 2.806E-020, 5.649E-020, 5.136E-020, &
        &   4.886E-020, 4.635E-020, 4.358E-020, 3.970E-020, 3.610E-020, 3.247E-020, 2.784E-020, &
        &   2.308E-020, 1.846E-020, 1.401E-020, 9.810E-021, 7.430E-021, 6.550E-021, 6.080E-021, &
        &   5.610E-021, 5.140E-021, 4.670E-021, 4.200E-021, 3.840E-021, 3.480E-021, 3.120E-021, &
        &   2.760E-021, 2.400E-021, 2.170E-021, 1.940E-021, 1.710E-021, 1.480E-021, 1.250E-021, &
        &   1.131E-021, 1.012E-021, 8.930E-022, 7.740E-022, 2.550E-022, 2.350E-022, 2.050E-022, &
        &   1.650E-022, 1.400E-022, 1.050E-022, 8.000E-023, 0.000E+000, 0.000E+000/)
           
! Reference : average CH3CHO & C2H5CHO (JPL and IUPAC data sheet, respectively)
   REAL(KIND=JPRB),DIMENSION(89),PARAMETER :: cs_ald2=(/ &
        &    5.211E-022, 5.133E-022, 5.163E-022, 5.272E-022, 5.526E-022, 5.837E-022, 6.266E-022, &
        &    6.774E-022, 7.498E-022, 8.806E-022, 1.054E-021, 1.387E-021, 1.849E-021, 2.472E-021, &
        &    3.444E-021, 4.679E-021, 6.217E-021, 8.229E-021, 1.074E-020, 1.376E-020, 1.729E-020, &
        &    2.131E-020, 2.584E-020, 3.082E-020, 3.565E-020, 4.055E-020, 4.482E-020, 4.809E-020, &
        &    5.184E-020, 5.155E-020, 5.245E-020, 4.795E-020, 4.640E-020, 4.600E-020, 4.540E-020, &
        &    4.465E-020, 4.330E-020, 4.085E-020, 3.870E-020, 3.730E-020, 3.585E-020, 3.490E-020, &
        &    3.380E-020, 3.265E-020, 3.145E-020, 3.015E-020, 2.895E-020, 2.750E-020, 2.485E-020, &
        &    2.235E-020, 2.125E-020, 1.990E-020, 1.869E-020, 1.777E-020, 1.631E-020, 1.471E-020, &
        &    1.254E-020, 1.014E-020, 6.315E-021, 3.375E-021, 1.525E-021, 2.300E-022, 9.000E-023, &
        &    3.000E-023, 1.500E-023, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &    0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &    0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &    0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000/)
! Reference : average MACR and MVK (IUPAC data sheets)  1st two bins are estimates 
   REAL(KIND=JPRB),DIMENSION(89),PARAMETER :: cs_ispd =(/ &
        &   0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &   0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &   0.000E+000, 0.000E+000, 0.000E+000, 1.700E-021, 1.900E-021, 2.107E-021, 2.157E-021, &
        &   2.403E-021, 2.928E-021, 3.713E-021, 4.854E-021, 6.439E-021, 8.562E-021, 1.147E-020, &
        &   1.496E-020, 1.942E-020, 2.471E-020, 3.088E-020, 3.480E-020, 3.655E-020, 3.825E-020, &
        &   3.980E-020, 4.130E-020, 4.275E-020, 4.425E-020, 4.610E-020, 4.770E-020, 4.920E-020, &
        &   5.055E-020, 5.180E-020, 5.355E-020, 5.540E-020, 5.685E-020, 5.815E-020, 5.920E-020, &
        &   6.075E-020, 6.230E-020, 6.365E-020, 6.455E-020, 6.485E-020, 6.470E-020, 6.558E-020, &
        &   6.788E-020, 6.880E-020, 7.215E-020, 6.510E-020, 6.340E-020, 6.380E-020, 4.680E-020, &
        &   4.145E-020, 4.365E-020, 2.680E-020, 1.650E-020, 1.144E-020, 1.175E-020, 5.440E-021, &
        &   2.455E-021, 1.525E-021, 2.300E-022, 9.000E-023, 0.000E+000, 0.000E+000, 0.000E+000, &
        &   0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, &
        &   0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000, 0.000E+000/)
! Reference : 5 abs. spectra at 5 different temperatures for acetone (235,254,263,280,298)
 REAL(KIND=JPRB),DIMENSION(77),PARAMETER :: cs_ch3coch3_235 =(/ &
      &  9.70251e-23 , 3.76490e-22 , 6.61750e-22 , 9.52983e-22 , 1.25038e-21 , 1.55414e-21, &
      &  1.87041e-21 , 2.25454e-21 , 2.74603e-21 , 3.36752e-21 , 4.25987e-21 , 5.24784e-21, &
      &  6.59273e-21 , 8.22902e-21 , 1.02146e-20 , 1.27406e-20 , 1.56116e-20 , 1.89783e-20, &
      &  2.27764e-20 , 2.69473e-20 , 3.12779e-20 , 3.57155e-20 , 3.97302e-20 , 4.35043e-20, &
      &  4.59068e-20 , 4.79079e-20 , 4.75681e-20 , 4.70878e-20 , 4.38763e-20 , 4.01648e-20, &
      &  3.52070e-20 , 2.90696e-20 , 2.51286e-20 , 2.37049e-20 , 2.28313e-20 , 2.16298e-20, &
      &  2.02491e-20 , 1.91334e-20 , 1.79065e-20 , 1.63806e-20 , 1.50102e-20 , 1.36464e-20, &
      &  1.24754e-20 , 1.12651e-20 , 1.01962e-20 , 9.32153e-21 , 8.61729e-21 , 7.62588e-21, &
      &  6.70855e-21 , 6.03158e-21 , 5.36578e-21 , 4.61181e-21 , 3.94463e-21 , 3.32747e-21, &
      &  2.89473e-21 , 2.13150e-21 , 1.38788e-21 , 8.72061e-22 , 3.54938e-22 , 1.19516e-22, &
      &  5.11294e-18 , 1.59234e-23 , 6.67778e-24 , 6.42624e-24 , 6.17470e-24 , 5.92317e-24, &
      &  5.67163e-24 , 5.42009e-24 , 5.16856e-24 , 4.91702e-24 , 4.66549e-24 , 4.41395e-24, &
      &  4.16241e-24 , 3.91088e-24 , 3.65934e-24 , 3.40780e-24 , 3.15627e-24 /)
 REAL(KIND=JPRB),DIMENSION(77),PARAMETER :: cs_ch3coch3_254 =(/ &
 & 1.49293e-22 , 4.24470e-22 , 7.05352e-22 , 9.92116e-22 , 1.28495e-21 , 1.58405e-21,&
 & 1.89406e-21 , 2.25618e-21 , 2.73123e-21 , 3.32196e-21 , 4.17369e-21 , 5.13643e-21,&
 & 6.44845e-21 , 8.06726e-21 , 1.00232e-20 , 1.25138e-20 , 1.53560e-20 , 1.86888e-20,&
 & 2.24497e-20 , 2.65889e-20 , 3.08955e-20 , 3.53332e-20 , 3.93480e-20 , 4.31742e-20,&
 & 4.56468e-20 , 4.77278e-20 , 4.75874e-20 , 4.72038e-20 , 4.42742e-20 , 4.06815e-20,&
 & 3.58654e-20 , 2.98124e-20 , 2.58910e-20 , 2.44655e-20 , 2.36039e-20 , 2.23997e-20,&
 & 2.09998e-20 , 1.98711e-20 , 1.86307e-20 , 1.70880e-20 , 1.57205e-20 , 1.43683e-20,&
 & 1.32107e-20 , 1.19809e-20 , 1.08670e-20 , 9.93959e-21 , 9.19490e-21 , 8.15257e-21,&
 & 7.19124e-21 , 6.48385e-21 , 5.78612e-21 , 4.99480e-21 , 4.30367e-21 , 3.67038e-21,&
 & 3.23607e-21 , 2.42867e-21 , 1.62819e-21 , 1.05785e-21 , 4.49855e-22 , 1.44764e-22,&
 & 5.40134e-18 , 1.81126e-23 , 6.43886e-24 , 4.91615e-24 , 3.39344e-24 , 1.87073e-24,&
 & 3.48005e-25 ,     0.00000 ,  0.00000 ,  0.00000 ,  0.00000 ,  0.00000,&
 &     0.00000 ,  0.00000 ,  0.00000 ,  0.00000 ,  0.000000/)
 REAL(KIND=JPRB),DIMENSION(77),PARAMETER :: cs_ch3coch3_263 =(/ &
 & 1.48209e-22 , 4.22916e-22 , 7.03320e-22 , 9.89595e-22 , 1.28193e-21 , 1.58052e-21,&
 & 1.88997e-21 , 2.25194e-21 , 2.72669e-21 , 3.31629e-21 , 4.16627e-21 , 5.12767e-21,&
 & 6.43764e-21 , 8.05411e-21 , 1.00055e-20 , 1.24914e-20 , 1.53280e-20 , 1.86553e-20,&
 & 2.24121e-20 , 2.65503e-20 , 3.08598e-20 , 3.53079e-20 , 3.93398e-20 , 4.31992e-20,&
 & 4.57146e-20 , 4.78398e-20 , 4.77751e-20 , 4.74332e-20 , 4.45884e-20 , 4.10263e-20,&
 & 3.62471e-20 , 3.02084e-20 , 2.62929e-20 , 2.48601e-20 , 2.39935e-20 , 2.27755e-20,&
 & 2.13567e-20 , 2.02169e-20 , 1.89688e-20 , 1.74178e-20 , 1.60488e-20 , 1.46948e-20,&
 & 1.35348e-20 , 1.22929e-20 , 1.11625e-20 , 1.02182e-20 , 9.45947e-21 , 8.39368e-21,&
 & 7.40998e-21 , 6.68765e-21 , 5.97675e-21 , 5.17051e-21 , 4.46869e-21 , 3.82592e-21,&
 & 3.38870e-21 , 2.56275e-21 , 1.73941e-21 , 1.14498e-21 , 4.96936e-22 , 1.59551e-22,&
 & 5.82471e-18 , 1.96972e-23 , 6.95960e-24 , 5.29449e-24 , 3.62937e-24 , 1.96426e-24,&
 & 2.99130e-25 ,  0.00000 ,  0.00000 ,  0.00000 ,  0.00000 ,  0.00000,&
 &     0.00000 ,  0.00000 ,  0.00000 ,  0.00000 ,  0.00000/)

 REAL(KIND=JPRB),DIMENSION(77),PARAMETER :: cs_ch3coch3_280 =(/ &
 & 9.22656e-23 , 3.69370e-22 , 6.52221e-22 , 9.40993e-22 , 1.23588e-21 , 1.53707e-21,&
 & 1.85050e-21 , 2.23366e-21 , 2.72349e-21 , 3.33907e-21 , 4.22233e-21 , 5.20334e-21,&
 & 6.53781e-21 , 8.16234e-21 , 1.01252e-20 , 1.26275e-20 , 1.54705e-20 , 1.88099e-20,&
 & 2.25870e-20 , 2.67526e-20 , 3.10970e-20 , 3.55859e-20 , 3.96851e-20 , 4.36236e-20,&
 & 4.62375e-20 , 4.84579e-20 , 4.84939e-20 , 4.82205e-20 , 4.54303e-20 , 4.18715e-20,&
 & 3.70976e-20 , 3.10313e-20 , 2.71203e-20 , 2.56602e-20 , 2.47622e-20 , 2.34922e-20,&
 & 2.20183e-20 , 2.08477e-20 , 1.95824e-20 , 1.80157e-20 , 1.66380e-20 , 1.52654e-20,&
 & 1.40828e-20 , 1.28120e-20 , 1.16617e-20 , 1.07031e-20 , 9.92905e-21 , 8.82134e-21,&
 & 7.79317e-21 , 7.04207e-21 , 6.31094e-21 , 5.48291e-21 , 4.76275e-21 , 4.09866e-21,&
 & 3.65152e-21 , 2.79625e-21 , 1.93922e-21 , 1.30396e-21 , 5.88243e-22 , 1.92731e-22,&
 & 7.20379e-18 , 2.37628e-23 , 9.24467e-24 , 8.27749e-24 , 7.31031e-24 , 6.34313e-24,&
 & 5.37595e-24 , 4.40877e-24 , 3.44159e-24 , 2.47441e-24 , 1.50724e-24 , 5.40057e-25,&
 &     0.00000 ,     0.00000   ,   0.00000   ,   0.00000  ,    0.00000/)

 REAL(KIND=JPRB),DIMENSION(77),PARAMETER :: cs_ch3coch3_298=(/ &
  &    0.00000 , 2.29275e-22 , 5.20278e-22 , 8.17375e-22 , 1.12076e-21 , 1.43063e-21,&
 & 1.75662e-21 , 2.19761e-21 , 2.72920e-21 , 3.41866e-21 , 4.39753e-21 , 5.43592e-21,&
 & 6.84313e-21 , 8.49693e-21 , 1.05049e-20 , 1.30668e-20 , 1.59446e-20 , 1.93340e-20,&
 & 2.31791e-20 , 2.74220e-20 , 3.18517e-20 , 3.64181e-20 , 4.06454e-20 , 4.46925e-20,&
 & 4.74382e-20 , 4.97760e-20 , 4.98454e-20 , 4.96254e-20 , 4.67153e-20 , 4.30684e-20,&
 & 3.81920e-20 , 3.20064e-20 , 2.80883e-20 , 2.65779e-20 , 2.56106e-20 , 2.42437e-20,&
 & 2.26802e-20 , 2.14611e-20 , 2.01741e-20 , 1.85909e-20 , 1.71943e-20 , 1.57770e-20,&
 & 1.45411e-20 , 1.32309e-20 , 1.20784e-20 , 1.11345e-20 , 1.03634e-20 , 9.21638e-21,&
 & 8.13853e-21 , 7.35682e-21 , 6.61260e-21 , 5.77275e-21 , 5.03674e-21 , 4.34488e-21,&
 & 3.88009e-21 , 3.00412e-21 , 2.12819e-21 , 1.45866e-21 , 6.86445e-22 , 2.35749e-22,&
 & 9.59638e-18 , 2.97526e-23 , 1.37829e-23 , 1.51553e-23 , 1.65278e-23 , 1.79002e-23,&
 & 1.92727e-23 , 2.06451e-23 , 2.20175e-23 , 2.33900e-23 , 2.47624e-23 , 2.61348e-23,&
 & 2.75073e-23 , 2.88797e-23 , 3.02521e-23 , 3.16246e-23 , 3.29970e-23/)
 

           
!VH REAL(KIND=JPRB), DIMENSION(77)     :: cs_ch3coch3            
                                 
!==========================================================================================================
! Similar procedure for quantum yields for : HCHO and NO3. A quantum yield of 0.8 is adopted for JN2O5 below 305nm
! as recommended in JPL 2006 - JEW 2009         
  
  REAL(KIND=JPRB),DIMENSION(90),PARAMETER :: qyh_hco  =(/ & 
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,  & 
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,  &
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 3.087E-01, 3.087E-01, 3.030E-01,  &   
       &    3.113E-01, 3.325E-01, 3.649E-01, 4.059E-01, 4.535E-01, 5.061E-01, 5.611E-01,  & 
       &    6.159E-01, 6.662E-01, 7.097E-01, 7.418E-01, 7.550E-01, 7.580E-01, 7.610E-01,  & 
       &    7.620E-01, 7.620E-01, 7.620E-01, 7.600E-01, 7.580E-01, 7.540E-01, 7.490E-01,  & 
       &    7.440E-01, 7.370E-01, 7.290E-01, 7.200E-01, 7.090E-01, 6.980E-01, 6.850E-01,  & 
       &    6.710E-01, 6.560E-01, 6.390E-01, 6.220E-01, 6.030E-01, 5.830E-01, 5.500E-01,  & 
       &    5.020E-01, 4.490E-01, 3.430E-01, 1.650E-01, 0.000E+00, 0.000E+00, 0.000E+00,  &
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,  & 
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,  &
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,  &  
       &    0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00/) !(JPL 2006, p4-47)
           
  REAL(KIND=JPRB),DIMENSION(90),PARAMETER :: qyh2_co  =(/ & 
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,   &   
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,   &
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 4.913E-01, 4.913E-01, 4.970E-01,   & 
      &      4.887E-01, 4.697E-01, 4.546E-01, 4.313E-01, 4.020E-01, 3.682E-01, 3.440E-01,   & 
      &      3.152E-01, 2.922E-01, 2.662E-01, 2.547E-01, 2.450E-01, 2.420E-01, 2.390E-01,   & 
      &      2.380E-01, 2.380E-01, 2.380E-01, 2.400E-01, 2.420E-01, 2.460E-01, 2.510E-01,   & 
      &      2.560E-01, 2.630E-01, 2.710E-01, 2.800E-01, 2.910E-01, 3.020E-01, 3.150E-01,   & 
      &      3.290E-01, 3.440E-01, 3.610E-01, 3.780E-01, 3.970E-01, 4.170E-01, 4.500E-01,   &  
      &      4.980E-01, 5.510E-01, 6.570E-01, 7.350E-01, 6.500E-01, 5.000E-01, 3.800E-01,   & 
      &      2.200E-01, 4.000E-03, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,   &  
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,   & 
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00,   &  
      &      0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00, 0.000E+00/)
                      
  REAL(KIND=JPRB),DIMENSION(62),PARAMETER :: qyno2_o =(/ & 
      &     0.9,    0.9,      0.9,      0.9,   0.9,     0.9,    0.9,         & 
      &     0.9,    0.9,      0.9,      0.9,   0.9,     0.9,    0.9,         &
      &     0.9,    0.9,      0.9,      0.9,   0.9,     0.9,    1.00,        &
      &     1.00,   1.00,     1.00,     1.00,  1.00,    1.00,   1.00,        &
      &     1.00,   1.00,     1.00,     1.00,  1.00,    1.00,   1.00,        & 
      &     1.00,   1.00,     1.00,     1.00,  1.00,    1.00,   1.00,        &
      &     1.00,   1.00,     1.00,     1.00,  1.00,    1.00,   1.00,        &
      &     1.00,   0.83,     0.65,     0.58,  0.51,    0.43,   0.36,        &
      &     0.29,   0.22,     0.14,     0.07,  0.0,     0.0/)
           
  REAL(KIND=JPRB),DIMENSION(62),PARAMETER :: qyno_o2 =(/  &
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     & 
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     &
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     &
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     &
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     & 
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     &
      &      0.0,   0.0,     0.0,      0.0,  0.0,  0.0, 0.0,     &
      &      0.0,   0.18,    0.35,     0.31, 0.27, 0.23,0.19,    &
      &      0.16,  0.12,    0.08,     0.04, 0.0,  0.0/)     

!VH table according to CH3C(O)CH=CH2 quantum yields from IUPAC, for standard (surface)pressure and temperature.
 REAL(KIND=JPRB),DIMENSION(MAXWAV), PARAMETER :: qy_ispd =(/ &
 &     1.00000,      1.00000,      1.00000,      1.00000 ,     1.00000 , &
 &     1.00000,      1.00000,      1.00000,      1.00000 ,     1.00000 , &
 &     1.00000,      1.00000,      1.00000,      1.00000 ,     1.00000 , &
 &     1.00000,      1.00000,      1.00000,      0.899180,     0.757181, &
 &    0.634820,     0.529817,     0.440097,     0.363778 ,    0.299161 , &
 &    0.244715,     0.199072,     0.161010,     0.129443 ,     0.103414, &
 &   0.0820794,    0.0647015,    0.0557613,    0.0527773 ,   0.0499529 , &
 &   0.0472797,    0.0447495,    0.0423547,    0.0400881 ,   0.0379428 , &
 &   0.0359123,    0.0339904,    0.0321715,    0.0304498 ,   0.0288203 , &
 &   0.0272780,    0.0258182,    0.0244366,    0.0231288 ,    0.0218911, &
 &   0.0207196,    0.0196108,    0.0185613,    0.0175680 ,   0.0166279 , &
 &   0.0153111,    0.0137162,    0.0122875,    0.0101359 ,   0.00769892, &
 &  0.00584789,   0.00444189,   0.00337394,   0.00256275 ,  0.00194659 , &
 &  0.00147858,   0.00112308,  0.000853064,  0.000647963 ,  0.000492175, &
 & 0.000373843,  0.000283961,  0.000215689,  0.000163831 , 0.000124442 , &
 & 9.45223e-05,  7.17965e-05,  5.45346e-05,  4.14230e-05 ,  3.14637e-05, &
 & 2.38990e-05,  1.81530e-05,  1.37885e-05,  1.04734e-05 ,  7.95528e-06, &
 & 6.04261e-06,  4.58980e-06,  3.48628e-06,  2.64808e-06 ,  2.01141e-06, &
 & 1.52781e-06,  1.16048e-06,  8.81469e-07,  6.69540e-07 , 5.08564e-07 , &
 & 3.86291e-07,  2.93416e-07,  2.22871e-07,  1.69286e-07,  1.28585e-07 , &
 & 9.76697e-08,  7.41872e-08,  5.63505e-08,  4.28023e-08 , 3.25114e-08 , &
 & 2.46948e-08,  1.87575e-08,  1.42476e-08,  1.08221e-08 ,  8.22017e-09, &
 & 6.24381e-09,  4.74263e-09,  3.60237e-09,  2.73626e-09 , 2.07838e-09 , &
 & 1.57868e-09,  1.19912e-09,  9.10821e-10,  6.91835e-10 ,  5.25497e-10, &
 & 3.99154e-10,  3.03185e-10/)                                                                                 
!======================================================================================================================== 
! A. Slingo's data for cloud particle radiative properties (from 'A GCM 
! Parameterization for the Shortwave Properties of Water Clouds' JAS    
! vol. 46 may 1989 pp 1419-1427)

! A coefficient for extinction optical depth     
! B coefficiant for extinction optical depth     
! C coefficiant for single particle scat albedo     
! D coefficiant for single particle scat albedo     
! E coefficiant for asymmetry parameter      
! F coefficiant for asymmetry parameter      

REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: abar = (/ 2.817e-02, 2.682e-02,2.264e-02,1.281e-02/) 
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: bbar = (/ 1.305    , 1.346    ,1.454    ,1.641    /)
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: cbar = (/-5.62e-08 ,-6.94e-06 ,4.64e-04 ,0.201    /) 
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: dbar = (/ 1.63e-07 , 2.35e-05 ,1.24e-03 ,7.56e-03 /) 
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: ebar = (/ 0.829    , 0.794    ,0.754    ,0.826    /) 
REAL(KIND=JPRB),DIMENSION(4),PARAMETER :: fbar = (/ 2.482e-03, 4.226e-03,6.560e-03,4.353e-03/) 
                                                                        

! constants for scattering parameterization of Fu (1996)
REAL(KIND=JPRB),DIMENSION(7),PARAMETER :: a0 = &
 & (/-.236447E-03,-.236447E-03,-.266955E-03,-.266955E-03,-.266955E-03,-.258858E-03,.982244E-04/)
REAL(KIND=JPRB),DIMENSION(7),PARAMETER :: a1 = &
 & (/.253817E+01 ,.253817E+01 ,.254719E+01 ,.254719E+01 ,.254719E+01 ,.253815E+01,.250875E+01/)


END MODULE TM5_PHOTOLYSIS_NEW
