SUBROUTINE GBRAD_REFRAC ( KSTART, KEND, KPROMA, KLEV, &
                        & YD_GBRAD_PHYS, PREFRAC, PDNDZ_MIN )   
     
!**** Computes refractivity profile from T, q and Ps information
!     and minimum refractivity gradient in the lower troposphere.
!

!     P. Lopez   ECMWF    Feb 2008

!     GBRAD_REFRAC is called by GBRAD_SCREEN

!     Modifications:
!
 
!**** MODULES

!* KIND     
USE PARKIND1     , ONLY: JPIM, JPRB
USE YOMHOOK      , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMCST       , ONLY: RD, RG, RETV
USE YOMGBRAD, ONLY: GBRAD_PHYS_TYPE
             
IMPLICIT NONE                         

!**** VARIABLES

!* IN/OUTPUT
INTEGER (KIND=JPIM)   , INTENT (IN)  :: KSTART, KEND, KPROMA, KLEV
TYPE (GBRAD_PHYS_TYPE), INTENT (IN)  :: YD_GBRAD_PHYS (KPROMA)
REAL (KIND=JPRB)      , INTENT (OUT) :: PREFRAC (KPROMA,KLEV)
REAL (KIND=JPRB)      , INTENT (OUT) :: PDNDZ_MIN (KPROMA)

!* LOCAL
REAL (KIND=JPRB), DIMENSION (KPROMA,KLEV) :: ZT, ZQ, ZP, ZLNP
REAL (KIND=JPRB) :: ZZ, ZTV, ZE, ZN, ZN_OLD, ZTV_OLD
REAL (KIND=JPRB) :: ZZ_OLD, ZCONS1, ZLNP_SFC, ZDNDZ_MIN

INTEGER (KIND=JPIM) :: I, JK

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('GBRAD_REFRAC',0,ZHOOK_HANDLE)

! Constants
ZCONS1=RD/RG

DO I = KSTART, KEND

! Transfer arrays
  ZLNP_SFC  = LOG(YD_GBRAD_PHYS (I) % PH (KLEV+1))
  DO JK = 1, KLEV
    ZT(I,JK) = YD_GBRAD_PHYS (I) % T (JK)
    ZQ(I,JK) = YD_GBRAD_PHYS (I) % Q (JK)
  ENDDO

! Compute ln(P) on model's full levels
  DO JK = 1, KLEV
    ZP(I,JK) = YD_GBRAD_PHYS (I) % P (JK)
    ZLNP(I,JK) = LOG(ZP(I,JK))
  ENDDO

! Compute minimum value of refractivity gradient on model full levels
  ZDNDZ_MIN = 1.E+12_JPRB

  DO JK = KLEV, 1, -1
    ZTV = ZT(I,JK) * (1.0_JPRB + RETV * ZQ(I,JK))
    IF (JK == KLEV) THEN
      ZZ = ZCONS1 * ZTV * (ZLNP_SFC - ZLNP(I,JK))
    ELSE
      ZZ = ZZ_OLD + ZCONS1 * 0.5_JPRB * (ZTV + ZTV_OLD) * (ZLNP (I,JK+1) - ZLNP(I,JK))
    ENDIF
    ZE = ZQ(I,JK) * ZP(I,JK) *(RETV + 1.0_JPRB) / (1.0_JPRB + RETV * ZQ(I,JK))
! Refractivity (see e.g. Steiner and Smith, 2002)
    ZN = 0.776_JPRB * ZP(I,JK) / ZT(I,JK) + 3730._JPRB * ZE / ZT(I,JK)**2
! Store refractivity profile
    PREFRAC (I,JK) = ZN
! Minimum refractivity gradient (within 2500 m above ground level)
    IF (JK < KLEV .AND. ZZ <= 2500._JPRB) &
        &  ZDNDZ_MIN = MIN(ZDNDZ_MIN,(ZN - ZN_OLD)/(ZZ - ZZ_OLD))
! Store current values for use at level above
    ZN_OLD = ZN
    ZTV_OLD = ZTV
    ZZ_OLD = ZZ
  ENDDO

! Store minimum gradient below 2500 m
  PDNDZ_MIN(I) = ZDNDZ_MIN

ENDDO 

IF (LHOOK) CALL DR_HOOK ('GBRAD_REFRAC',1,ZHOOK_HANDLE)
END SUBROUTINE GBRAD_REFRAC
