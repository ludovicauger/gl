SUBROUTINE SURF_IDEAL_FLUX(LDAROME,KIDIA, KFDIA, KLON, PZ, PRHOA, PSFORC, &
          &       PTS, PQS, PU, PV, PTHETAS, PSFTH, PSFTQ, PSFU, PSFV)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMRIP   , ONLY : RSTATI
USE YOMLSFORC, ONLY : NLH_FORC_DEB, NLH_FORC_NUM, NSH_FORC_DEB, NSH_FORC_NUM,&
 & NT_LH_ADV_TIME, NT_SH_ADV_TIME, RZ0_FORC
USE YOMPHYDS , ONLY : NSFORC

USE YOMCST   , ONLY : RG, RD, RV, RCPD, RLVTT, RALPD, RALPS, RALPW, &
 &          RBETD, RBETS, RBETW, RCPV, RCS, RCW, RETV, RGAMD, RGAMS, RGAMW, &
 &          RLSTT, RTT
!USE MODE_SBLS
!USE MODD_CSTS
!USE MODD_SURF_PAR,  ONLY : XUNDEF

!**** *SURF_IDEAL_FLUX

!     Purpose.
!     --------
!           Computes the surface fluxes for the temperature, 
!           vapor and  horizontal components of the wind  
!           in ideal cases

!**   Interface.
!     ----------
!        *CALL* *SURF_IDEAL_FLUX*

!----------------------------------------------------------------
!        Explicit arguments :     
!        --------------------     

!        Implicit arguments :
!        --------------------

!   References:
!   -----------

!   Author:
!   ------
   
!   Modifications:
!   -------------
!   2011-06: M. Jerczynski - some cleaning to meet norms

!   ------------------------------------------------------------------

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
INTEGER(KIND=JPIM) :: JLON, JT, IINDA, IINDB
REAL(KIND=JPRB) :: ZA, ZB, ZEPS, ZINT, ZWIND(KLON), ZZ(KLON), ZZ0(KLON)
REAL(KIND=JPRB) :: ZUSTAR(KLON),ZLMO(KLON),ZRS(KLON),ZQS(KLON),ZQ0(KLON),ZE0(KLON),ZLH(KLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE,ZDELTA

!     ------------------------------------------------------------------
#include "fcttrm.h"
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

ZRS(:) = 0._JPRB
ZQS(:)  = PQS(:) 

WHERE (ZQS(:)/=0._JPRB) ZRS(:) = 1._JPRB/(1._JPRB/ZQS(:) - 1._JPRB)

!* cinematic surface fluxes
ZQ0(:) = PSFTH(:) / RCPD / PRHOA(:)
ZE0(:) = PSFTQ(:)        / PRHOA(:) / ZLH(:)

! Connection with meso-nh constants
!remove comments on the following lines (+ use modules) to run 1d model properly
ZLMO(:) = 0._JPRB
ZUSTAR(:) = 0._JPRB
!ZLMO(:) = XUNDEF
!XKARMAN = VKARMN
!XPI     = RPI
!XRV     = RV
!XRD     = RD
!XG      = RG

!ZUSTAR(:) = USTAR(ZWIND(:),ZZ(:),ZZ0(:),ZLMO(:))
!ZUSTAR(:) = MAX ( ZUSTAR(:), 0.01_JPRB )
!DO JITER=1,10
!  ZLMO  (:) = LMO  (ZUSTAR(:),PTHETAS(:),ZRS(:),ZQ0(:),ZE0(:))
!  ZUSTAR(:) = USTAR(ZWIND(:),ZZ(:),ZZ0(:),ZLMO(:))
!ENDDO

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
END SUBROUTINE SURF_IDEAL_FLUX
