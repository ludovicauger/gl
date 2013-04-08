SUBROUTINE SURF_IDEAL_FLUX(LDAROME,KIDIA, KFDIA, KLON, PZ, PRHOA, PSFORC, &
          &       PTS, PQS, PU, PV, PTHETAS, PSFTH, PSFTQ, PSFU, PSFV)

!     ------------------------------------------------------------------
!           Computes the surface fluxes for the temperature, 
!             vapor and  horizontal components of the wind  
!                         in ideal cases
!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMRIP   , ONLY : RSTATI
USE YOMLSFORC, ONLY : NT_SH_ADV_TIME,NSH_FORC_DEB,NSH_FORC_NUM, &
                    & NT_LH_ADV_TIME,NLH_FORC_DEB,NLH_FORC_NUM,RZ0_FORC  
USE YOMPHYDS , ONLY : NSFORC

USE YOMCST   , ONLY : RG, RD, RV, RPI, RCPD, RLVTT, RALPD, RALPS, RALPW, &
 &          RBETD, RBETS, RBETW, RCPV, RCS, RCW, RETV, RGAMD, RGAMS, RGAMW, &
 &          RLSTT, RTT
USE YOMPHY0   ,ONLY : VKARMN

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFORC(KLON,NSFORC)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRHOA (KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTHETAS(KLON)  ! ThetaV en surface
LOGICAL           ,INTENT(IN)    :: LDAROME

REAL(KIND=JPRB)   ,INTENT(OUT)    :: PSFU(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)    :: PSFV(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)    :: PSFTH(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)    :: PSFTQ(KLON)

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JLON ,JT, IINDA, IINDB, JITER
REAL(KIND=JPRB) :: ZA, ZB, ZEPS, ZINT, ZWIND(KLON), ZZ(KLON), ZZ0(KLON)
REAL(KIND=JPRB) :: ZUSTAR(KLON),ZLMO(KLON),ZRS(KLON),ZQS(KLON),ZQ0(KLON),ZE0(KLON),ZLH(KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE,ZDELTA,ZUNDEF

!     ------------------------------------------------------------------
#include "fcttrm.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


!  Sensible heat  ==> enthalpy flux
    ZDELTA=0
    DO JLON=KIDIA,KFDIA
       PSFTH(JLON) = PSFORC(JLON,NSH_FORC_DEB+NSH_FORC_NUM-1)
       ZLH(JLON)   = FOLH (PTS(JLON),ZDELTA)
    ENDDO

    IINDA = 1
    IINDB = 1
    DO JT=2,NSH_FORC_NUM
!!! Compute tendency for RSTATI (current time) in between 
!!! NT_SH_ADV_TIME(JT-1) and NT_SH_ADV_TIME(JT)

      IF (  NT_SH_ADV_TIME(JT)>=INT(RSTATI)) THEN
      IINDA = NSH_FORC_DEB + JT-2
      IINDB = NSH_FORC_DEB + JT-1
      ZINT=REAL(NT_SH_ADV_TIME(JT),JPRB)-REAL(NT_SH_ADV_TIME(JT-1),JPRB)
       DO JLON=KIDIA,KFDIA
       
          ZA = ( PSFORC(JLON,IINDB)-PSFORC(JLON,IINDA) )/ZINT
          ZB = PSFORC(JLON,IINDA)
          PSFTH(JLON) = ZA*(RSTATI-REAL(NT_SH_ADV_TIME(JT-1),JPRB))+ZB

       ENDDO
      EXIT
      ENDIF
    ENDDO

! Latent heat  ==> q flux
    DO JLON=KIDIA,KFDIA
       PSFTQ(JLON) = PSFORC(JLON,NLH_FORC_DEB+NLH_FORC_NUM-1)
    ENDDO

    IINDA = 1
    IINDB = 1
    DO JT=2,NLH_FORC_NUM
!!! Compute tendency for RSTATI (current time) in between 
!!! NT_LH_ADV_TIME(JT-1) and NT_LH_ADV_TIME(JT)

      IF (  NT_LH_ADV_TIME(JT)>=INT(RSTATI)) THEN
      IINDA = NLH_FORC_DEB + JT-2
      IINDB = NLH_FORC_DEB + JT-1
      ZINT=REAL(NT_LH_ADV_TIME(JT),JPRB)-REAL(NT_LH_ADV_TIME(JT-1),JPRB)
       DO JLON=KIDIA,KFDIA
          ZA = ( PSFORC(JLON,IINDB)-PSFORC(JLON,IINDA) )/ZINT
          ZB = PSFORC(JLON,IINDA)
          PSFTQ(JLON) = ZA*(RSTATI-REAL(NT_LH_ADV_TIME(JT-1),JPRB))+ZB
       ENDDO
      EXIT
      ENDIF
    ENDDO

!  Wind Forcing

ZEPS = (RV-RD)/RD
DO JLON=KIDIA,KFDIA
  ZZ(JLON)    = PZ(JLON)/RG
  ZZ0(JLON)   = RZ0_FORC
  ZWIND(JLON) = SQRT(PU(JLON)*PU(JLON)+PV(JLON)*PV(JLON))
ENDDO  

!* water mixing ratio
!
ZRS(:) = 0._JPRB
ZQS(:)  = PQS(:) 

WHERE (ZQS(:)/=0._JPRB) ZRS(:) = 1._JPRB/(1._JPRB/ZQS(:) - 1._JPRB)

!* cinematic surface fluxes
ZQ0(:) = PSFTH(:) / RCPD / PRHOA(:)
ZE0(:) = PSFTQ(:)        / PRHOA(:) / ZLH(:)

! Connection with meso-nh constants
!remove comments on the following lines (+ use modules) to run 1d model properly

ZUSTAR(:) = 0._JPRB
ZUNDEF = 1.E+20_JPRB
ZLMO(:) = ZUNDEF

ZUSTAR(:) = USTAR(ZWIND(:),ZZ(:),ZZ0(:),ZLMO(:))
ZUSTAR(:) = MAX ( ZUSTAR(:), 0.01_JPRB )

DO JITER=1,10
  ZLMO  (:) = LMO  (ZUSTAR(:),PTHETAS(:),ZRS(:),ZQ0(:),ZE0(:))
  ZUSTAR(:) = USTAR(ZWIND(:),ZZ(:),ZZ0(:),ZLMO(:))
ENDDO

! Some conversion ...

PSFU(:) = 0._JPRB
PSFV(:) = 0._JPRB
IF (LDAROME) THEN
    PSFTH(:) = PSFTH(:) / RCPD / PRHOA(:)
    PSFTQ(:) = PSFTQ(:) / ZLH(:)/ PRHOA(:)
   WHERE (ZWIND>0.)
     PSFU(:) = - PRHOA(:) * ZUSTAR(:)**2 * PU(:) / ZWIND(:)
     PSFV(:) = - PRHOA(:) * ZUSTAR(:)**2 * PV(:) / ZWIND(:)
   ENDWHERE
ELSE
   PSFTH(:) = -PSFTH(:) 
   PSFTQ(:) = -PSFTQ(:) / ZLH(:)
   WHERE (ZWIND>0.)
     PSFU(:) = + PRHOA(:) * ZUSTAR(:)**2 * PU(:) / ZWIND(:)
     PSFV(:) = + PRHOA(:) * ZUSTAR(:)**2 * PV(:) / ZWIND(:)
   ENDWHERE
ENDIF


IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX',1,ZHOOK_HANDLE)

CONTAINS 
!-------------------------------------------------------------------------------

FUNCTION PAULSON_PSIM(PZ_O_LMO)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMCST   , ONLY : RPI
  USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
  
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)    :: PZ_O_LMO
  REAL(KIND=JPRB), DIMENSION(SIZE(PZ_O_LMO,1)) :: PAULSON_PSIM

  REAL(KIND=JPRB), DIMENSION(SIZE(PZ_O_LMO,1)) :: ZX
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:PAULSON_PSIM',0,ZHOOK_HANDLE)
  ZX=1.
  WHERE ( PZ_O_LMO(:) < 0. )
    ZX=(1.-15.*PZ_O_LMO)**(0.25)
    PAULSON_PSIM(:) = LOG( (1.+ZX**2)*(1+ZX)**2/8. ) - 2.*ATAN(ZX) + RPI/2.
  ELSEWHERE
    PAULSON_PSIM(:) = - 4.7 * PZ_O_LMO
  ENDWHERE
  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:PAULSON_PSIM',1,ZHOOK_HANDLE)
END FUNCTION PAULSON_PSIM

!-------------------------------------------------------------------------------

FUNCTION LMO(PUSTAR,PTHETA,PRV,PSFTH,PSFRV)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMCST   , ONLY : RG, RD, RV
  USE YOMPHY0   ,ONLY : VKARMN
  USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
  
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)  :: PUSTAR
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)  :: PTHETA
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)  :: PRV
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)  :: PSFTH
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)  :: PSFRV
  REAL(KIND=JPRB), DIMENSION(SIZE(PUSTAR))   :: LMO

  REAL(KIND=JPRB), DIMENSION(SIZE(PUSTAR))   :: ZTHETAV
  REAL(KIND=JPRB)                            :: ZEPS,ZUNDEF
  REAL(KIND=JPRB) :: ZHOOK_HANDLE


  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:LMO',0,ZHOOK_HANDLE)
  ZEPS   = (RV-RD)/RD
  ZUNDEF = 1.E+20_JPRB

  ZTHETAV(:) = PTHETA(:) * ( 1._JPRB +ZEPS * PRV(:))

  LMO(:) = ZUNDEF
  WHERE ( PSFTH(:)/ZTHETAV(:)+ZEPS*PSFRV(:)/=0._JPRB )                  &
    & LMO(:) = - MAX(PUSTAR(:),1.E-6_JPRB)**3                           &
    &           / ( VKARMN * (  RG / ZTHETAV(:)    * PSFTH(:)           &
    &                         + RG * ZEPS * PSFRV(:) )  ) 

  WHERE(ABS(LMO)>10000._JPRB) LMO=ZUNDEF
  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:LMO',1,ZHOOK_HANDLE)

END FUNCTION LMO

!-------------------------------------------------------------------------------

FUNCTION USTAR(PWIND,PZ,PZ0,PLMO)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMPHY0   ,ONLY : VKARMN
  USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
  
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)               :: PWIND
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)               :: PZ
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)               :: PZ0
  REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)               :: PLMO
  REAL(KIND=JPRB), DIMENSION(SIZE(PZ))                    :: USTAR

  REAL(KIND=JPRB), DIMENSION(SIZE(PZ))                    :: ZZ_O_LMO
  REAL(KIND=JPRB), DIMENSION(SIZE(PZ))                    :: ZZ0_O_LMO
  REAL(KIND=JPRB)                                         :: ZUNDEF
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!* purely unstable case
  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:USTAR',0,ZHOOK_HANDLE)
  
  ZUNDEF = 1.E+20_JPRB
  USTAR (:) = 0.
  ZZ_O_LMO (:) = ZUNDEF
  ZZ0_O_LMO(:) = ZUNDEF
  
!* general case
  WHERE(ABS(PLMO) > 1.E-20 .AND. PLMO/=ZUNDEF)
    ZZ_O_LMO  = PZ(:)  / PLMO(:)
    ZZ0_O_LMO = PZ0(:) / PLMO(:)
    USTAR(:) = PWIND                                        &
            &     * VKARMN / ( LOG(PZ(:)/PZ0(:))            &
            &                  - PAULSON_PSIM(ZZ_O_LMO(:))  &
            &                  + PAULSON_PSIM(ZZ0_O_LMO(:)) ) 
  ENDWHERE

!* purely neutral case
  WHERE(PLMO==ZUNDEF)
    ZZ_O_LMO = 0.
    USTAR(:) = PWIND     &
           &        * VKARMN / LOG(PZ(:)/PZ0(:)) 
  ENDWHERE
  
  IF (LHOOK) CALL DR_HOOK('SURF_IDEAL_FLUX:USTAR',1,ZHOOK_HANDLE)

END FUNCTION USTAR

END SUBROUTINE SURF_IDEAL_FLUX
