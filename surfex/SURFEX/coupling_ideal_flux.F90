! $Source: /public/mesonh/malardel/EUROCS4_6/LIB4_6/coupling_ideal_flux.f90,v $
!-----------------------------------------------------------------
!     ############################################################
SUBROUTINE COUPLING_IDEAL_FLUX(HPROGRAM, HCOUPLING,                                        &
                PTSTEP, KYEAR, KMONTH, KDAY, PTIME, KI, KSV, KSW, PTSUN, PZENITH, PAZIM,    &
                PZREF, PUREF, PZS, PU, PV, PQA, PTA, PRHOA, PSV, PCO2, HSV,                 &
                PRAIN, PSNOW, PLW, PDIR_SW, PSCA_SW, PSW_BANDS, PPS, PPA,                   &
                PSFTQ, PSFTH, PSFTS, PSFCO2, PSFU, PSFV,                                    &
                PTRAD, PDIR_ALB, PSCA_ALB, PEMIS,                                           &
                PPEW_A_COEF, PPEW_B_COEF,                                                   &
                PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,                         &
                HTEST                                                                       ) 
!     ############################################################
!
!!****  *COUPLING_IDEAL_FLUX * - Computes the surface fluxes for the temperature, 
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
!!         A temporal interpolation is performed to recover the values of the 
!!    fluxes at every instant of the simulation. The different values of the
!!    prescribed fluxes are given at their declarations.
!!         For the wind, z0 can also be prescribed and the flux is determined 
!!    with a neutral drag coefficient.
!!
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!     (from J. Cuxart and J. Stein)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CSTS,       ONLY : XRD, XCPD, XP00, XPI, XLVTT
USE MODD_IDEAL_FLUX, ONLY : XSFTH, XSFTQ, XSFTS, XSFCO2, CUSTARTYPE, XUSTAR, &
                             XZ0M, XALB, XEMIS, XTSRAD, XFREQ 
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_DIAG_IDEAL_n, ONLY : XH, XLE, XRN, XGFLUX
!
USE MODE_SBLS
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   declarations of arguments
! 
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=1),    INTENT(IN)  :: HCOUPLING ! type of coupling
                                              ! 'E' : explicit
                                              ! 'I' : implicit
INTEGER,             INTENT(IN)  :: KYEAR     ! current year (UTC)
INTEGER,             INTENT(IN)  :: KMONTH    ! current month (UTC)
INTEGER,             INTENT(IN)  :: KDAY      ! current day (UTC)
REAL,                INTENT(IN)  :: PTIME     ! current time since midnight (UTC, s)
INTEGER,             INTENT(IN)  :: KI        ! number of points
INTEGER,             INTENT(IN)  :: KSV       ! number of scalars
INTEGER,             INTENT(IN)  :: KSW       ! number of short-wave spectral bands
REAL, DIMENSION(KI), INTENT(IN)  :: PTSUN     ! solar time                    (s from midnight)
REAL,                INTENT(IN)  :: PTSTEP    ! atmospheric time-step                 (s)
REAL, DIMENSION(KI), INTENT(IN)  :: PZREF     ! height of T,q forcing                 (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PUREF     ! height of wind forcing                (m)
!
REAL, DIMENSION(KI), INTENT(IN)  :: PTA       ! air temperature forcing               (K)
REAL, DIMENSION(KI), INTENT(IN)  :: PQA       ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(KI,KSV),INTENT(IN) :: PSV     ! scalar variables
!                                             ! chemistry:   first char. in HSV: '#'  (molecule/m3)
!                                             !
CHARACTER(LEN=6), DIMENSION(KSV),INTENT(IN):: HSV  ! name of all scalar variables
REAL, DIMENSION(KI), INTENT(IN)  :: PU        ! zonal wind                            (m/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PV        ! meridian wind                         (m/s)
REAL, DIMENSION(KI,KSW),INTENT(IN) :: PDIR_SW ! direct  solar radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KI,KSW),INTENT(IN) :: PSCA_SW ! diffuse solar radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KSW),INTENT(IN)  :: PSW_BANDS ! mean wavelength of each shortwave band (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PZENITH   ! zenithal angle       (radian from the vertical)
REAL, DIMENSION(KI), INTENT(IN)  :: PAZIM     ! azimuthal angle      (radian from North, clockwise)
REAL, DIMENSION(KI), INTENT(IN)  :: PLW       ! longwave radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KI), INTENT(IN)  :: PPS       ! pressure at atmospheric model surface (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PPA       ! pressure at forcing level             (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PZS       ! atmospheric model orography           (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PCO2      ! CO2 concentration in the air          (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PSNOW     ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PRAIN     ! liquid precipitation                  (kg/m2/s)
!
!
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTH     ! flux of heat                          (W/m2)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTQ     ! flux of water vapor                   (kg/m2/s)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFU      ! zonal momentum flux                   (Pa)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFV      ! meridian momentum flux                (Pa)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFCO2    ! flux of CO2                           (kg/m2/s)
REAL, DIMENSION(KI,KSV),INTENT(OUT):: PSFTS   ! flux of scalar var.                   (kg/m2/s)
!
REAL, DIMENSION(KI), INTENT(OUT) :: PTRAD     ! radiative temperature                 (K)
REAL, DIMENSION(KI,KSW),INTENT(OUT):: PDIR_ALB! direct albedo for each spectral band  (-)
REAL, DIMENSION(KI,KSW),INTENT(OUT):: PSCA_ALB! diffuse albedo for each spectral band (-)
REAL, DIMENSION(KI), INTENT(OUT) :: PEMIS     ! emissivity                            (-)
!
REAL, DIMENSION(KI), INTENT(IN) :: PPEW_A_COEF! implicit coefficients
REAL, DIMENSION(KI), INTENT(IN) :: PPEW_B_COEF! needed if HCOUPLING='I'
REAL, DIMENSION(KI), INTENT(IN) :: PPET_A_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPEQ_A_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPET_B_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPEQ_B_COEF
CHARACTER(LEN=2),    INTENT(IN) :: HTEST ! must be equal to 'OK'

!
!
!*       0.2   declarations of local variables
!
REAL, DIMENSION(SIZE(PTA))  :: ZZ0     ! roughness length
REAL, DIMENSION(SIZE(PTA))  :: ZLMO    ! Monin-Obuhkov length
REAL, DIMENSION(SIZE(PTA))  :: ZTHA    ! air potential temperature
REAL, DIMENSION(SIZE(PTA))  :: ZRVA    ! water vapor mixing ratio
REAL, DIMENSION(SIZE(PTA))  :: ZUSTAR  ! friction velocity
REAL, DIMENSION(SIZE(PTA))  :: ZWIND   ! wind
REAL, DIMENSION(SIZE(PTA))  :: ZQ0     ! surface temperature flux (mK/s)
REAL, DIMENSION(SIZE(PTA))  :: ZE0     ! surface vapor flux (mkg/kg/s)
REAL, DIMENSION(SIZE(PTA))  :: ZQA     ! specific humidity (kg/kg)
!
REAL                        :: ZA      ! interpolation coefficient
REAL                        :: ZB      ! interpolation coefficient
INTEGER                     :: IHOUR   ! number of hours since midnight
INTEGER                     :: JITER   ! convergence loop counter
INTEGER                     :: JSV     ! loop on scalar variables
!
LOGICAL                     :: GCALL_LMO ! flag in non-neutral case
!
INTEGER                     :: ILUOUT  ! output listing logical unit
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COUPLING_IDEAL_FLUX',0,ZHOOK_HANDLE)
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('COUPLING_IDEAL_FLUX: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF
!----------------------------------------------------------------------------------
!
!*       2.    COMPUTE TIME
!              ------------
!
IHOUR = INT(PTIME/XFREQ)
!
!----------------------------------------------------------------------------------
!
!*       3.    CONS. TEMPERATURE SURFACE FLUX
!              ------------------------------
ZA= ( XSFTH(IHOUR+1)-XSFTH(IHOUR) ) /XFREQ  ! temporal interpolation 
ZB= XSFTH(IHOUR)                                  ! coefficients for 
PSFTH(:)=ZA*(PTIME-IHOUR*XFREQ)+ZB              ! prescribed forcing                     
!
GCALL_LMO = ZA*(PTIME-IHOUR*XFREQ)+ZB/=0.
!----------------------------------------------------------------------------------
!
!*       4.    CONS. MIXING RATIO SURFACE FLUX
!              -------------------------------
ZA= ( XSFTQ(IHOUR+1)-XSFTQ(IHOUR) ) /XFREQ
ZB= XSFTQ(IHOUR)
PSFTQ(:)=ZA*(PTIME-IHOUR*XFREQ)+ZB
!
GCALL_LMO = GCALL_LMO .OR. ZA*(PTIME-IHOUR*XFREQ)+ZB/=0.
!----------------------------------------------------------------------------------
!
!*       5.    WIND SURFACE FLUX
!              -----------------
!
!*       5.1   wind
!
ZWIND(:) = SQRT(PU**2+PV**2)
!
!*       5.2   Compute the surface stresses
!
SELECT CASE (CUSTARTYPE)
!
!
  CASE ('USTAR')
    !  when u* is prescribed
    ZA= ( XUSTAR(IHOUR+1)-XUSTAR(IHOUR) ) /XFREQ
    ZB= XUSTAR(IHOUR)
    ZUSTAR=ZA*(PTIME-(IHOUR-1)*XFREQ)+ZB
! 
!
  CASE ('Z0   ')
    !
    !* spatialized roughness length
    !
    ZZ0(:) = XZ0M
    !
    !* water mixing ratio
    !
    ZRVA(:) = 0.
    ZQA(:)  = PQA(:) / PRHOA(:)
    !
    WHERE (ZQA(:)/=0.) ZRVA(:) = 1./(1./ZQA(:) - 1.)
    !
    !* air potential temperature
    ZTHA(:) = PTA(:) * (XP00/PPA(:))**(XRD/XCPD)
    !
    !* cinematic surface fluxes
    ZQ0(:) = PSFTH(:) / XCPD / PRHOA(:)
    ZE0(:) = PSFTQ(:)        / PRHOA(:)
    !
    !
    !* neutral case, as guess
    ZLMO  (:) = XUNDEF
    ZUSTAR(:) = USTAR(ZWIND(:),PZREF(:),ZZ0(:),ZLMO(:))
    !
    !* iterations in non-neutral case
    IF (GCALL_LMO) THEN
      ZUSTAR(:) = MAX ( ZUSTAR(:), 0.01 )
      DO JITER=1,10
        ZLMO  (:) = LMO  (ZUSTAR(:),ZTHA(:),ZRVA(:),ZQ0(:),ZE0(:))
        ZUSTAR(:) = USTAR(ZWIND(:),PZREF(:),ZZ0(:),ZLMO(:))
      END DO
    END IF
    !
    !
END SELECT
!
PSFU = 0.
PSFV = 0.
WHERE (ZWIND>0.)
  PSFU = - PRHOA * ZUSTAR**2 * PU / ZWIND
  PSFV = - PRHOA * ZUSTAR**2 * PV / ZWIND
END WHERE
!
!-------------------------------------------------------------------------------
!  
!*       6.    SCALAR VARIABLES FLUXES.
!              -----------------------
DO JSV=1,SIZE(PSFTS,2)
  ZA= ( XSFTS(IHOUR+1,JSV)-XSFTS(IHOUR,JSV) ) /XFREQ
  ZB= XSFTS(IHOUR,JSV)
  PSFTS(:,JSV)=ZA*(PTIME-IHOUR*XFREQ)+ZB
END DO
!
!-------------------------------------------------------------------------------
!  
!*       7.    CO2 FLUXES.
!              ----------
ZA= ( XSFCO2(IHOUR+1)-XSFCO2(IHOUR) ) /XFREQ
ZB= XSFCO2(IHOUR)
PSFCO2(:)=ZA*(PTIME-IHOUR*XFREQ)+ZB
!
!
!
!-------------------------------------------------------------------------------
!  
!*       8.    OTHER OUTPUTS (RADIATIVE QUANTITIES) SET TO A CONSTANT VALUE
!              ------------------------------------
!
ZA= ( XTSRAD(IHOUR+1)-XTSRAD(IHOUR) ) /XFREQ  ! temporal interpolation 
ZB= XTSRAD(IHOUR)                                  ! coefficients for 
PTRAD    =ZA*(PTIME-IHOUR*XFREQ)+ZB
PDIR_ALB = XALB
PSCA_ALB = XALB
PEMIS    = XEMIS
!
!-------------------------------------------------------------------------------
!  
!*       9.    turbulent fluxes as diagnostics
!              ------------------------------------
XH  = PSFTH
XLE = XLVTT * PSFTQ
XRN = XH+XLE
XGFLUX = 0.
IF (LHOOK) CALL DR_HOOK('COUPLING_IDEAL_FLUX',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE COUPLING_IDEAL_FLUX
