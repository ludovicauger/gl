! $Source: /data1/rio/LES100706/SOURCES/init_ideal_flux.f90,v $
!-----------------------------------------------------------------
!     ############################################################
      SUBROUTINE INIT_IDEAL_FLUX(HPROGRAM,HINIT,                            &
                                  KI,KSV,KSW,                                &
                                  HSV,PCO2,PRHOA,                            &
                                  PZENITH,PAZIM,PSW_BANDS,PDIR_ALB,PSCA_ALB, &
                                  PEMIS,PTSRAD,                              &
                                  HTEST                                      ) 
!     ############################################################
!
!!****  *INIT_IDEAL_FLUX * - Prescription of the surface fluxes for the temperature, 
!!    vapor, horizontal components of the wind and the scalar variables.   
!!
!!    PURPOSE
!!    -------
!       Give prescribed values of the surface fluxes for the potential 
!     temperature, the vapor, the horizontal components of the wind and the 
!     scalar variables. These fluxes are unsteady when a diurnal cycle 
!     is taken into account.
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!	    J. Cuxart and J. Stein       * I.N.M. and Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    06/01/95 
!!      V. Masson      02/03  split the routine in two (initialization here, and run)
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CSTS,       ONLY : XTT, XLVTT, XDAY
USE MODD_IDEAL_FLUX, ONLY : XSFTH, XSFTQ, XSFTS, XSFCO2, CUSTARTYPE, XUSTAR, &
                             XZ0M, XALB, XEMIS, XTSRAD, XFREQ, NFORC 
USE MODD_READ_NAMELIST, ONLY : LNAM_READ

USE MODI_DIAG_IDEAL_INIT_n
USE MODD_DIAG_IDEAL_n, ONLY : N2M, LSURF_BUDGET, L2M_MIN_ZS, LRAD_BUDGET, LCOEF      , &
                               LSURF_VARS, XDIAG_TSTEP, LSURF_BUDGETC, LRESET_BUDGETC  
USE MODI_READ_IDEAL_CONF_n
USE MODI_READ_DEFAULT_IDEAL_n
USE MODI_PREP_CTRL_IDEAL
USE MODI_DEFAULT_DIAG_IDEAL
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   declarations of arguments
! 
CHARACTER(LEN=6),                 INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),                 INTENT(IN)  :: HINIT     ! choice of fields to initialize
INTEGER,                          INTENT(IN)  :: KI        ! number of points
INTEGER,                          INTENT(IN)  :: KSV       ! number of scalars
INTEGER,                          INTENT(IN)  :: KSW       ! number of short-wave spectral bands
CHARACTER(LEN=6), DIMENSION(KSV), INTENT(IN)  :: HSV       ! name of all scalar variables
REAL,             DIMENSION(KI),  INTENT(IN)  :: PCO2      ! CO2 concentration (kg/m3)
REAL,             DIMENSION(KI),  INTENT(IN)  :: PRHOA     ! air density
REAL,             DIMENSION(KI),  INTENT(IN)  :: PZENITH   ! solar zenithal angle
REAL,             DIMENSION(KI),  INTENT(IN)  :: PAZIM     ! solar azimuthal angle (rad from N, clock)
REAL,             DIMENSION(KSW), INTENT(IN)  :: PSW_BANDS ! middle wavelength of each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL,             DIMENSION(KI),  INTENT(OUT) :: PEMIS     ! emissivity
REAL,             DIMENSION(KI),  INTENT(OUT) :: PTSRAD    ! radiative temperature
!
CHARACTER(LEN=2),                 INTENT(IN)  :: HTEST       ! must be equal to 'OK'
!
!*       0.2   declarations of local variables
!
INTEGER           :: ISV    ! number of scalar variables
INTEGER           :: ILUOUT ! unit of output listing file
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!         Initialisation for IO
!
IF (LHOOK) CALL DR_HOOK('INIT_IDEAL_FLUX',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!----------------------------------------------------------------------------------
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('INIT_IDEAL_FLUX: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF
!
!----------------------------------------------------------------------------------
IF (LNAM_READ) THEN
 !
 !*       0.1    defaults
 !               --------
 !
 CALL DEFAULT_DIAG_IDEAL(N2M,LSURF_BUDGET,LRAD_BUDGET,XDIAG_TSTEP,LSURF_BUDGETC,&
                          LRESET_BUDGETC) 

ENDIF
!----------------------------------------------------------------------------------
!
!*       0.2    configuration
!               -------------
!
CALL READ_DEFAULT_IDEAL_n(HPROGRAM)
CALL READ_IDEAL_CONF_n(HPROGRAM)
!----------------------------------------------------------------------------------
!
!*       0.3    control
!               -------
!
IF (HINIT=='PRE') THEN
   CALL PREP_CTRL_IDEAL(N2M,LSURF_BUDGET,L2M_MIN_ZS,LRAD_BUDGET,LCOEF,LSURF_VARS,&
                         ILUOUT,LSURF_BUDGETC) 
ENDIF
!----------------------------------------------------------------------------------
!
!*       1.     Frequency of forcing (in sec)
!               ----------------------------
!
!* if XFREQ=3600., then 25 values from 00UTC to 24UTC are needed for the surface fluxes
!* if XFREQ=1800., then 49 values from 00UTC to 24UTC are needed for the surface fluxes
!
XFREQ = 1800.
NFORC = NINT(XDAY/XFREQ)
!
!----------------------------------------------------------------------------------
!
!*       1.    HOURLY surface theta flux (NFORC+1 values from 00UTC to 24UTC)
!               -------------------------
!
IF(.NOT. ALLOCATED (XSFTH) )ALLOCATE(XSFTH(0:NFORC))
!
!* unit: W/m2
!
XSFTH(:) = 0.
!
XSFTH( 0) = -10.0     !XSFTH( 0) = 0.0
XSFTH( 1) = -10.0     !XSFTH( 1) = 0.0
XSFTH( 2) = -10.0     !XSFTH( 2) = 0.0
XSFTH( 3) = -10.0     !XSFTH( 3) = 0.0
XSFTH( 4) = -10.0     !XSFTH( 4) = 0.0
XSFTH( 5) = -10.0     !XSFTH( 5) = 0.0
XSFTH( 6) = -10.0     !XSFTH( 6) = 0.0
XSFTH( 7) = -10.0     !XSFTH( 7) = 0.0
XSFTH( 8) = -10.0     !XSFTH( 8) = 0.0
XSFTH( 9) = -10.0     !XSFTH( 9) = 4.19867
XSFTH(10) = -10.0     !XSFTH(10) = 8.397334
XSFTH(11) = -10.0     !XSFTH(11) = 12.3182
XSFTH(12) = -10.0     !XSFTH(12) = 16.239
XSFTH(13) = -10.0     !XSFTH(13) = 28.9178
XSFTH(14) = -10.0     !XSFTH(14) = 41.59667
XSFTH(15) = -10.0     !XSFTH(15) = 79.1467
XSFTH(16) = -10.0     !XSFTH(16) = 116.69666
XSFTH(17) = -10.0     !XSFTH(17) = 158.965
XSFTH(18) = -10.0     !XSFTH(18) = 201.23334
XSFTH(19) = -10.0     !XSFTH(19) = 247.617
XSFTH(20) = -10.0     !XSFTH(20) = 294.
XSFTH(21) = -10.0     !XSFTH(21) = 315.85
XSFTH(22) = -10.0     !XSFTH(22) = 337.7
XSFTH(23) = -30.      !XSFTH(23) = 331.167
XSFTH(24) = -15.0     !XSFTH(24) = 324.63333
XSFTH(25) = 0.        !XSFTH(25) = 320.6
XSFTH(26) = 15.0      !XSFTH(26) = 316.56665
XSFTH(27) = 30.0      !XSFTH(27) = 290.667
XSFTH(28) = 45.0      !XSFTH(28) = 264.76666
XSFTH(29) = 60.0      !XSFTH(29) = 222.383
XSFTH(30) = 75.0      !XSFTH(30) = 180
XSFTH(31) = 90.0      !XSFTH(31) = 141.5
XSFTH(32) = 100.0     !XSFTH(32) = 103.
XSFTH(33) = 110.0     !XSFTH(33) = 86.5
XSFTH(34) = 120.0     !XSFTH(34) = 70.
XSFTH(35) = 130.0     !XSFTH(35) = 50.9283
XSFTH(36) = 140.0     !XSFTH(36) = 31.856665
XSFTH(37) = 140.0     !XSFTH(37) = 25.4283
XSFTH(38) = 140.0     !XSFTH(38) = 19.
XSFTH(39) = 132.0     !XSFTH(39) = 8.
XSFTH(40) = 124.0     !XSFTH(40) = 0.0
XSFTH(41) = 116.0     !XSFTH(41) = 0.0
XSFTH(42) = 108.0     !XSFTH(42) = 0.0
XSFTH(43) = 100.0     !XSFTH(43) = 0.0
XSFTH(44) = 78.0      !XSFTH(44) = 0.0
XSFTH(45) = 56.0      !XSFTH(45) = 0.0
XSFTH(46) = 34.0      !XSFTH(46) = 0.0
XSFTH(47) = 12.0      !XSFTH(47) = 0.0
!
XSFTH(48) = XSFTH(0)
!
!----------------------------------------------------------------------------------
!
!*       2.    HOURLY surface vapor mixing ratio flux (NFORC+1 values from 00UTC to 24UTC)
!              --------------------------------------
!
IF(.NOT. ALLOCATED (XSFTQ) )ALLOCATE(XSFTQ(0:NFORC))
!
!* unit: kg/m2/s
!
XSFTQ(:) = 0.
!
XSFTQ( 0) = 180.000 / XLVTT    !XSFTQ( 0) = 0.000 / XLVTT
XSFTQ( 1) = 135.000 / XLVTT    !XSFTQ( 1) = 0.000 / XLVTT
XSFTQ( 2) = 90.000 / XLVTT     !XSFTQ( 2) = 0.000 / XLVTT
XSFTQ( 3) = 45.000 / XLVTT     !XSFTQ( 3) = 0.000 / XLVTT
XSFTQ( 4) = 0.000 / XLVTT      !XSFTQ( 4) = 0.000 / XLVTT
XSFTQ( 5) = -45. / XLVTT       !XSFTQ( 5) = 0.000 / XLVTT
XSFTQ( 6) = -45. / XLVTT       !XSFTQ( 6) = 0.000 / XLVTT
XSFTQ( 7) = 0.000 / XLVTT      !XSFTQ( 7) = 0.000 / XLVTT
XSFTQ( 8) = 0.000 / XLVTT      !XSFTQ( 8) = 0.000 / XLVTT
XSFTQ( 9) = 0.000 / XLVTT      !XSFTQ( 9) = 0.419867 / XLVTT
XSFTQ(10) = 0.000 / XLVTT      !XSFTQ(10) = 0.839733/ XLVTT
XSFTQ(11) = 0.000 / XLVTT      !XSFTQ(11) = 1.23182 / XLVTT
XSFTQ(12) = 0.000 / XLVTT      !XSFTQ(12) = 1.6239 / XLVTT
XSFTQ(13) = 0.000 / XLVTT      !XSFTQ(13) = 2.89179 / XLVTT
XSFTQ(14) = 0.000 / XLVTT      !XSFTQ(14) = 4.15967/ XLVTT
XSFTQ(15) = 0.000 / XLVTT      !XSFTQ(15) = 7.91469 / XLVTT
XSFTQ(16) = 0.000 / XLVTT      !XSFTQ(16) = 11.6697 / XLVTT
XSFTQ(17) = 0.000 / XLVTT      !XSFTQ(17) = 15.8965 / XLVTT
XSFTQ(18) = 0.000 / XLVTT      !XSFTQ(18) = 20.1233/ XLVTT
XSFTQ(19) = 0.000 / XLVTT      !XSFTQ(19) = 24.7617 / XLVTT
XSFTQ(20) = 0.000 / XLVTT      !XSFTQ(20) = 29.4 / XLVTT
XSFTQ(21) = 0.000 / XLVTT      !XSFTQ(21) = 31.585 / XLVTT
XSFTQ(22) = 0.000 / XLVTT      !XSFTQ(22) = 33.77 / XLVTT
XSFTQ(23) = 5.000 / XLVTT      !XSFTQ(23) = 33.1167 / XLVTT
XSFTQ(24) = 35.625 / XLVTT     !XSFTQ(24) = 32.4633/ XLVTT
XSFTQ(25) = 66.250 / XLVTT     !XSFTQ(25) = 32.06 / XLVTT
XSFTQ(26) = 96.875 / XLVTT     !XSFTQ(26) = 31.6567/ XLVTT
XSFTQ(27) = 127.500 / XLVTT    !XSFTQ(27) = 29.0667 / XLVTT
XSFTQ(28) = 158.125 / XLVTT    !XSFTQ(28) = 26.4767 / XLVTT
XSFTQ(29) = 188.750 / XLVTT    !XSFTQ(29) = 19.928 / XLVTT
XSFTQ(30) = 219.375 / XLVTT    !XSFTQ(30) = 13.3793 / XLVTT
XSFTQ(31) = 250.000 / XLVTT    !XSFTQ(31) = 11.8397 / XLVTT
XSFTQ(32) = 290.000 / XLVTT    !XSFTQ(32) = 10.3/ XLVTT
XSFTQ(33) = 330.000 / XLVTT    !XSFTQ(33) = 8.65 / XLVTT
XSFTQ(34) = 370.000 / XLVTT    !XSFTQ(34) = 7 / XLVTT
XSFTQ(35) = 410.000 / XLVTT    !XSFTQ(35) = 5.09284 / XLVTT
XSFTQ(36) = 450.000 / XLVTT    !XSFTQ(36) = 3.18567 / XLVTT
XSFTQ(37) = 475.000 / XLVTT    !XSFTQ(37) = 2.54284 / XLVTT
XSFTQ(38) = 500.000 / XLVTT    !XSFTQ(38) = 1.9 / XLVTT
XSFTQ(39) = 484.000 / XLVTT    !XSFTQ(39) = 0.8 / XLVTT
XSFTQ(40) = 468.000 / XLVTT    !XSFTQ(40) = 0.000 / XLVTT
XSFTQ(41) = 452.000 / XLVTT    !XSFTQ(41) = 0.000 / XLVTT
XSFTQ(42) = 436.000 / XLVTT    !XSFTQ(42) = 0.000 / XLVTT
XSFTQ(43) = 420.000 / XLVTT    !XSFTQ(43) = 0.000 / XLVTT
XSFTQ(44) = 372.000 / XLVTT    !XSFTQ(44) = 0.000 / XLVTT
XSFTQ(45) = 324.000 / XLVTT    !XSFTQ(45) = 0.000 / XLVTT
XSFTQ(46) = 276.000 / XLVTT    !XSFTQ(46) = 0.000 / XLVTT
XSFTQ(47) = 228.000 / XLVTT    !XSFTQ(47) = 0.000 / XLVTT
!
XSFTQ(48) = XSFTQ(0)
!
!----------------------------------------------------------------------------------
!
!*       3.    HOURLY surface scalar mixing ratio fluxes (NFORC+1 values per scalar from 00UTC to 24UTC)
!              -----------------------------------------
!
ISV = SIZE(HSV)
!
IF(.NOT. ALLOCATED (XSFTS) )ALLOCATE(XSFTS(0:NFORC,ISV))
!
!* unit: kg/m2/s
!
XSFTS = 0.
!
!----------------------------------------------------------------------------------
!
!*       4.    HOURLY surface CO2 flux (NFORC+1 values from 00UTC to 24UTC)
!              -----------------------
!
IF(.NOT. ALLOCATED (XSFCO2) )ALLOCATE(XSFCO2(0:NFORC))
!
!* unit: kg/m2/s
!
XSFCO2 = 0.
!
!----------------------------------------------------------------------------------
!
!*       5.    Type of definition for friction fluxes
!              --------------------------------------
!
!* CUSTARTYPE = 'Z0   '  ! friction is defined using a roughness length formulation
!*            = 'USTAR'  ! friction is prescribed via the friction velocity u*
!
CUSTARTYPE = 'Z0   '
!
!----------------------------------------------------------------------------------
!
!*       6.    Roughness length (used if XUSTARTYPE = 'Z0   ')
!              ----------------
!
XZ0M=0.01              ! unit in meters
!                                 
!----------------------------------------------------------------------------------
!
!*       6.    Friction (used if XUSTARTYPE = 'USTAR')
!              --------
!
IF(.NOT. ALLOCATED (XUSTAR) )ALLOCATE(XUSTAR(0:NFORC))
!
!* unit: m2/s2
!
XUSTAR = 0.
!
!
!----------------------------------------------------------------------------------
!*       1.    HOURLY surface radiative temperature (NFORC+1 values from 00UTC to 24UTC)
!               -------------------------
!
IF(.NOT. ALLOCATED (XTSRAD) )ALLOCATE(XTSRAD(0:NFORC))
!
!* unit: W/m2
!
XTSRAD(:) = XTT
!
!XTSRAD( 0) = 302.3
!XTSRAD( 1) = 302.0
!XTSRAD( 2) = 301.8
!XTSRAD( 3) = 301.6
!XTSRAD( 4) = 301.4
!XTSRAD( 5) = 301.3
!XTSRAD( 6) = 301.0
!XTSRAD( 7) = 300.7
!XTSRAD( 8) = 300.5
!XTSRAD( 9) = 300.4
!XTSRAD(10) = 300.2
!XTSRAD(11) = 300.1
!XTSRAD(12) = 300.4
!XTSRAD(13) = 301.0
!XTSRAD(14) = 301.8
!XTSRAD(15) = 304.2
!XTSRAD(16) = 308.2
!XTSRAD(17) = 311.7
!XTSRAD(18) = 314.4
!XTSRAD(19) = 316.5
!XTSRAD(20) = 318.1
!XTSRAD(21) = 319.8
!XTSRAD(22) = 321.3
!XTSRAD(23) = 322.1
!XTSRAD(24) = 322.4
!XTSRAD(25) = 322.8
!XTSRAD(26) = 322.8
!XTSRAD(27) = 322.9
!XTSRAD(28) = 322.9
!XTSRAD(29) = 322.3
!XTSRAD(30) = 318.2
!XTSRAD(31) = 318.9
!XTSRAD(32) = 315.7
!XTSRAD(33) = 313.2
!XTSRAD(34) = 308.2
!XTSRAD(35) = 307.2
!XTSRAD(36) = 307.2
!XTSRAD(37) = 305.7
!XTSRAD(38) = 305.0
!XTSRAD(39) = 304.8
!XTSRAD(40) = 304.5
!XTSRAD(41) = 304.4
!XTSRAD(42) = 304.4
!XTSRAD(43) = 304.3
!XTSRAD(44) = 304.1
!XTSRAD(45) = 303.7
!XTSRAD(46) = 303.5
!XTSRAD(47) = 303.3
!
!XTSRAD(48) = XTSRAD(0)
!

!
!----------------------------------------------------------------------------------
!
!*       7.    Radiative fields constant and uniform values
!              --------------------------------------------
!
XALB   = 0.  !XALB = 0.3     ! albedo, no unit
XEMIS  = 1.                  ! emissivity, no unit
!                                 
!-------------------------------------------------------------------------------
!
!*       8.    Radiative outputs
!              -----------------
!
PTSRAD   = XTSRAD(0)   !PTSRAD   = XTSRAD(12)
PDIR_ALB = XALB
PSCA_ALB = XALB
PEMIS    = XEMIS
!
!-------------------------------------------------------------------------------
!
!*       9.    Fluxes as diagnostics
!              ---------------------
!
CALL DIAG_IDEAL_INIT_n(KI,KSW)
IF (LHOOK) CALL DR_HOOK('INIT_IDEAL_FLUX',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE INIT_IDEAL_FLUX
