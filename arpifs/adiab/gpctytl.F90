SUBROUTINE GPCTYTL(YDVFE,KPROMA,KD,KF,KFLEV,YDVAB,YDVETA,&
 & PU,PV,PD,PXYB,PSPL,PSPM,PRPREF,PCTY,&
 & PU5,PV5,PD5,PXYB5,PSPL5,PSPM5,PSDIV5,PRPREF5)  

!**** *GPCTYTL* - Computes vertical velocities, tangent linear

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES,TANGENT LINEAR

!**   Interface.
!     ----------
!        *CALL* *GPCTYTL(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          KPROMA       : horizontal dimensioning
!          KD           : start of work
!          KF           : depth of work
!          KFLEV        : number of layers
!          YDVAB        : contains information about hybrid vertical coordinate
!          YDVETA       : contains information about hybrid vertical coordinate: "eta"
!          PU           : U component of the wind, at full levels
!          PV           : V component of the wind, at full levels
!          PD           : horizontal divergence of the wind, at full levels
!                         (semi-reduced divergence (M**2 D')= grad vec(V))
!          PXYB         : contains pressure depth, "delta", "alpha".
!          PSPL         : zonal component of "grad prehyds"
!          PSPM         : meridian component of "grad prehyds"
!          PRPREF       : inverse of full level pressures.

!        * OUTPUT:
!          PCTY         : contains vertical velocities, vertical integral of divergence.

!        * TRAJECTORY (INPUT): PU5 to PRPREF5


!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD
!      Original : 89-12-12

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (June 2009): proper calculation of PSDVBC for LVERTFE=T and F
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!      K. Yessad (Dec 2011): use YDVAB.
!     ------------------------------------------------------------------

USE YOMVERT   , ONLY : TVFE, TVAB, TVETA
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCVER   , ONLY : LVERTFE
USE INTDYN_MOD, ONLY : YYTCTY, YYTXYB, YYTXYBT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVFE)        ,INTENT(IN)    :: YDVFE
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KD
INTEGER(KIND=JPIM),INTENT(IN)    :: KF
TYPE(TVAB)        ,INTENT(IN)    :: YDVAB
TYPE(TVETA)       ,INTENT(IN)    :: YDVETA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTY(KPROMA,0:KFLEV,YYTCTY%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB5(KPROMA,KFLEV,YYTXYBT%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPM5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDIV5(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPSDIV(KPROMA,KFLEV+1)
REAL(KIND=JPRB) :: ZVP(KPROMA,KFLEV),ZVP5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZT_EVEL(KPROMA,0:KFLEV),ZT_VVEL(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZT_PSDIV(KPROMA,0:KFLEV),ZT_PSDVBC(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZT_DIVDP(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPCTYTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*      0.     Trajectory:
!              -----------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZVP5(JROF,JLEV)= PU5(JROF,JLEV)*PSPL5(JROF)+PV5(JROF,JLEV)*PSPM5(JROF)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*    1. Computes "vec(V) * grad prehyds" at full levels.
!     ---------------------------------------------------------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZVP(JROF,JLEV)= PU(JROF,JLEV)*PSPL5(JROF)+PU5(JROF,JLEV)*PSPL(JROF)&
     & +PV(JROF,JLEV)*PSPM5(JROF)+PV5(JROF,JLEV)*PSPM(JROF)  
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*    2. Sum divergence.
!     ------------------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZT_DIVDP(JROF,JLEV)= PD(JROF,JLEV)*PXYB5(JROF,JLEV,YYTXYBT%M_DELP)&
     & +PD5(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_DELP)&
     & +YDVAB%VDELB(JLEV)*ZVP(JROF,JLEV)  
  ENDDO
ENDDO

ZT_PSDIV(KD:KF,0)=0.0_JPRB

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZSDIV(JROF,JLEV)=ZT_DIVDP(JROF,JLEV)*YDVETA%VFE_RDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDVFE%RINTE,ZSDIV,ZPSDIV,0)
  DO JLEV=1,KFLEV
    ZT_PSDIV(KD:KF,JLEV)=ZPSDIV(KD:KF,JLEV)
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZT_PSDIV(JROF,JLEV)=ZT_PSDIV(JROF,JLEV-1) + ZT_DIVDP(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Valid for LRUBC=F; case LRUBC=T not coded.
IF(LVERTFE) THEN
  ! only bottom value is used in this case.
  ZT_PSDVBC(KD:KF,KFLEV)=ZPSDIV(KD:KF,KFLEV+1)
ELSE
  ZT_PSDVBC(KD:KF,0:KFLEV)=ZT_PSDIV(KD:KF,0:KFLEV)
ENDIF

!     ------------------------------------------------------------------

!*    3. Computes "etadot (d prehyd / d eta)".
!     ----------------------------------------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    IF(LVERTFE) THEN
      ZT_EVEL(JROF,JLEV)=YDVAB%VBF(JLEV)*ZPSDIV(JROF,KFLEV+1)-ZT_PSDIV(JROF,JLEV)  
    ELSE
      ZT_EVEL(JROF,JLEV)=YDVAB%VBH(JLEV)*ZT_PSDIV(JROF,KFLEV)-ZT_PSDIV(JROF,JLEV)   
    ENDIF
  ENDDO
ENDDO
DO JROF=KD,KF
  ZT_EVEL(JROF,0    )=0.0_JPRB
  IF(.NOT.LVERTFE) ZT_EVEL(JROF,KFLEV)=0.0_JPRB
ENDDO
!     ------------------------------------------------------------------

!*    4. Computes "(omega/prehyd)" at full levels.
!     --------------------------------------------
IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZT_VVEL(JROF,JLEV)=(-ZT_PSDIV(JROF,JLEV)&
       & +YDVAB%VBF(JLEV)*ZVP(JROF,JLEV))*PRPREF5(JROF,JLEV)&
       & +(-PSDIV5(JROF,JLEV)+YDVAB%VBF(JLEV)*ZVP5(JROF,JLEV))*PRPREF(JROF,JLEV)  
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZT_VVEL(JROF,JLEV)=+PXYB(JROF,JLEV,YYTXYB%M_RTGR)*ZVP5(JROF,JLEV)&
       & +PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*ZVP(JROF,JLEV)&
       & -PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*PSDIV5(JROF,JLEV-1)*PXYB(JROF,JLEV,YYTXYB%M_LNPR)&
       & -PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*ZT_PSDIV(JROF,JLEV-1)*PXYB5(JROF,JLEV,YYTXYBT%M_LNPR)&
       & -PXYB(JROF,JLEV,YYTXYB%M_RDELP)*PSDIV5(JROF,JLEV-1)*PXYB5(JROF,JLEV,YYTXYBT%M_LNPR)&
       & -PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*YDVAB%VDELB(JLEV)*ZVP(JROF,JLEV)&
       & -PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*PXYB(JROF,JLEV,YYTXYB%M_ALPH)*YDVAB%VDELB(JLEV)*ZVP5(JROF,JLEV)&
       & -PXYB(JROF,JLEV,YYTXYB%M_RDELP)*PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*YDVAB%VDELB(JLEV)*ZVP5(JROF,JLEV)&
       & -PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PD(JROF,JLEV)&
       & -PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PD5(JROF,JLEV)  
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    5. Final memory transfer in PCTY.
!     ---------------------------------

PCTY(KD:KF,0:KFLEV,YYTCTY%M_EVEL)=ZT_EVEL(KD:KF,0:KFLEV)
PCTY(KD:KF,1:KFLEV,YYTCTY%M_VVEL)=ZT_VVEL(KD:KF,1:KFLEV)
PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDIV)=ZT_PSDIV(KD:KF,0:KFLEV)
PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDVBC)=ZT_PSDVBC(KD:KF,0:KFLEV)
PCTY(KD:KF,1:KFLEV,YYTCTY%M_DIVDP)=ZT_DIVDP(KD:KF,1:KFLEV)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPCTYTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPCTYTL

