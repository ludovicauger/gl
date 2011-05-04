!     ######spl
      SUBROUTINE INI_SUN (PGEMU, PGELAM, KYEAR, KMONTH, KDAY, PTIME, &
                          PSOVR, PSINDEL, PCOSDEL, &
                          PZENITH, PCOSZEN, PSINZEN, PAZIMSOL)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################################################
!
!!****  *SUNPOS$n * - routine to compute the position of the sun
!!
!!    PURPOSE
!!    -------
!!      The purpose of this routine is to compute the cosine and sinus of the 
!!    solar zenithal angle (angle defined by the local vertical at the position
!!    XLAT, XLON and the direction of the sun) and the azimuthal solar
!!    angle (angle between an horizontal direction (south or north according
!!    to the terrestrial hemisphere) and the horizontal projection of the
!!    direction of the sun.
!!
!!**  METHOD
!!    ------
!!      The cosine and sinus of the zenithal solar angle  and the azimuthal 
!!    solar angle are computed from the true universal time, valid for the (XLAT,
!!    XLON) location, and from the solar declination angle of the day. There
!!    is a special convention to define the azimuthal solar angle.
!!     
!!    EXTERNAL
!!    --------
!!      NONE
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!      "Radiative Processes in Meteorology and Climatology"  
!!                          (1976)   Paltridge and Platt 
!!
!!    AUTHOR
!!    ------
!!	J.-P. Pinty      * Laboratoire d'Aerologie*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original             16/10/94 
!!      Revised              12/09/95
!!      (J.Stein)            01:04/96  bug correction for ZZEANG     
!!      (K. Suhre)           14/02/97  bug correction for ZLON0     
!!      (V. Masson)          01/03/03  add zenithal angle output
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CSTS,          ONLY : XPI
!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
REAL, DIMENSION(:),           INTENT(IN)   :: PGEMU      ! sin of latitude
REAL, DIMENSION(:),           INTENT(IN)   :: PGELAM     ! longitude
INTEGER,                        INTENT(IN)   :: KYEAR      ! year
INTEGER,                        INTENT(IN)   :: KMONTH     ! month 
INTEGER,                        INTENT(IN)   :: KDAY       ! day
REAL,                           INTENT(IN)   :: PTIME      ! time
!
REAL,                           INTENT(IN)   :: PSOVR      ! true solar time
REAL,                           INTENT(IN)   :: PSINDEL    ! sine of the solar declination angle
REAL,                           INTENT(IN)   :: PCOSDEL    ! cosine of the solar declination angle
!
REAL, DIMENSION(:),           INTENT(OUT)  :: PZENITH    ! Solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PCOSZEN    ! Cosine of the solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PSINZEN    ! Sinus  of the solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PAZIMSOL   ! Solar azimuthal angle
!
!*       0.2   declarations of local variables
!
!
REAL :: ZUT     ! Universal Time
!
REAL, DIMENSION(SIZE(PZENITH,1)) :: ZTUT    ,&! True (absolute)
                                                              ! Universal Time
                           ZSOLANG ,&! Hourly solar angle
                           ZSINAZI ,&! Sine of the solar azimuthal angle
                           ZCOSAZI ,&! Cosine of the solar azimuthal angle
                           ZSINZEN, &!Sine of zenithal angle
                           ZCOSZEN, &!Cosine of zenithal angle
                           ZAZIMSOL  !azimuthal angle
!!
INTEGER, DIMENSION(0:11) :: IBIS, INOBIS ! Cumulative number of days per month
                                         ! for bissextile and regular years
REAL :: ZDATE         ! Julian day of the year
REAL :: ZAD           ! Angular Julian day of the year
REAL :: ZDECSOL       ! Daily solar declination angle 
REAL :: ZA1, ZA2      ! Ancillary variables

REAL :: ZSINDEL
REAL :: ZCOSDEL
REAL :: ZTSIDER

INTEGER :: JI
!-------------------------------------------------------------------------------
!
!*       FOR TESTS
!      ------------
!
!*       1.    COMPUTES THE DAY OF THE YEAR
!              ----------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INI_SUN',0,ZHOOK_HANDLE)
INOBIS(:) = (/0,31,59,90,120,151,181,212,243,273,304,334/)
IBIS(0) = INOBIS(0)
DO JI=1,11
  IBIS(JI) = INOBIS(JI)+1
END DO
IF( MOD(KYEAR,4).EQ.0 ) THEN
  ZDATE = FLOAT(KDAY +   IBIS(KMONTH-1)) - 1
  ZAD = 2.0*XPI*ZDATE/366.0
ELSE
  ZDATE = FLOAT(KDAY + INOBIS(KMONTH-1)) - 1
  ZAD = 2.0*XPI*ZDATE/365.0
END IF
!
!-------------------------------------------------------------------------------
!
!*       2.     COMPUTES THE SOLAR DECLINATION ANGLE
!	        ------------------------------------
!
ZDECSOL = 0.006918-0.399912*COS(ZAD)   +0.070257*SIN(ZAD)    &
         -0.006758*COS(2.*ZAD)+0.000907*SIN(2.*ZAD) &
         -0.002697*COS(3.*ZAD)+0.00148 *SIN(3.*ZAD)
ZSINDEL = SIN(ZDECSOL)
ZCOSDEL = COS(ZDECSOL)

!
!-------------------------------------------------------------------------------
!
!*       3.     COMPUTES THE SIDERAL HOUR CORRECTION
!	        ------------------------------------
!
ZA1 = (1.00554*ZDATE- 6.28306)*(XPI/180.0)
ZA2 = (1.93946*ZDATE+23.35089)*(XPI/180.0)
ZTSIDER = (7.67825*SIN(ZA1)+10.09176*SIN(ZA2)) / 60.0

!
!-------------------------------------------------------------------------------
!
!*       2.    COMPUTES THE TRUE SOLAR TIME
!              ----------------------------
!
ZUT       = MOD( 24.0+MOD(PTIME/3600.,24.0),24.0 )
!
ZTUT(:) = ZUT - ZTSIDER + PGELAM(:)*((180./XPI)/15.0)

!
!
!!!!!!!!!!!!!!!!!!!! FIN TEST!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!-------------------------------------------------------------------------------
!
!*       3.    COMPUTES THE COSINE AND SINUS OF THE ZENITHAL SOLAR ANGLE
!              ---------------------------------------------------------
!
ZSOLANG(:) = (ZTUT(:)-12.0)*15.0*(XPI/180.)          ! hour angle in radians
!
ZCOSZEN(:) = PGEMU(:)*PSINDEL +                     &! Cosine of the zenithal
               SQRT(1.-PGEMU(:)**2)*PCOSDEL*COS(ZSOLANG(:))  ! solar angle
!
ZSINZEN(:)  = SQRT( 1. - ZCOSZEN(:)*ZCOSZEN(:) )
!
!-------------------------------------------------------------------------------
!
!*       4.    ZENITHAL SOLAR ANGLE
!              --------------------
!
PZENITH(:) = ACOS(ZCOSZEN(:))
!
!-------------------------------------------------------------------------------
!
!*       5.    COMPUTE THE AZINUTHAL SOLAR ANGLE (PAZIMSOL)
!              --------------------------------------------
!
WHERE (ZSINZEN(:)/=0.)
  ZSINAZI(:)  = - PCOSDEL * SIN(ZSOLANG(:)) / ZSINZEN(:)
  ZCOSAZI(:)  = (-PGEMU(:)*PCOSDEL*COS(ZSOLANG(:))     & 
                   +SQRT(1.-PGEMU(:)**2)*PSINDEL ) / ZSINZEN(:)
  ZAZIMSOL(:) = XPI - ATAN2(ZSINAZI(:),ZCOSAZI(:))
ELSEWHERE
  ZAZIMSOL(:) = 0.
END WHERE
!
!-------------------------------------------------------------------------------
IF (PRESENT(PCOSZEN )) PCOSZEN =ZCOSZEN
IF (PRESENT(PSINZEN )) PSINZEN =ZSINZEN
IF (PRESENT(PAZIMSOL)) PAZIMSOL=ZAZIMSOL
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INI_SUN',1,ZHOOK_HANDLE)
END SUBROUTINE INI_SUN
