SUBROUTINE GPCTYAD(KPROMA,KD,KF,KFLEV,YDVERT_GEOM,&
 & PU,PV,PD,PXYB,PSPL,PSPM,PRPREF,PCTY,&
 & PU5,PV5,PD5,PXYB5,PSPL5,PSPM5,PSDIV5,PRPREF5)  

!**** *GPCTYAD* - Computes vertical velocities, adjoint

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES,ADJOINT

!**   Interface.
!     ----------
!        *CALL* *GPCTYAD(...

!        Explicit arguments :
!        --------------------
!          KPROMA       : horizontal dimensioning
!          KD           : start of work
!          KF           : depth of work
!          KFLEV        : number of layers
!          YDVERT_GEOM  : contains vertical geometry information
!          PU           : U component of the wind, at full levels
!          PV           : V component of the wind, at full levels
!          PD           : horizontal divergence of the wind, at full levels
!                         (semi-reduced divergence (M**2 D')= grad vec(V))
!          PXYB         : contains pressure depth, "delta", "alpha".
!          PSPL         : zonal component of "grad prehyds"
!          PSPM         : meridian component of "grad prehyds"
!          PRPREF       : inverse of full level pressures.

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

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCVER   , ONLY : LVERTFE
USE YOMVERT   , ONLY : TVERTICAL_GEOM
USE INTDYN_MOD, ONLY : YYTCTY, YYTXYB, YYTXYBT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KD
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KF
TYPE(TVERTICAL_GEOM),INTENT(IN)    :: YDVERT_GEOM
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PU(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PV(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PD(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSPL(KPROMA)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSPM(KPROMA)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PRPREF(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PCTY(KPROMA,0:KFLEV,YYTCTY%NDIM)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PU5(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PV5(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PD5(KPROMA,KFLEV)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PXYB5(KPROMA,KFLEV,YYTXYBT%NDIM)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSPL5(KPROMA)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSPM5(KPROMA)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSDIV5(KPROMA,0:KFLEV)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRPREF5(KPROMA,KFLEV)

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

#include "verintad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPCTYAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*      0.     Trajectory:
!              -----------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZVP (JROF,JLEV)= 0.0_JPRB
    ZVP5(JROF,JLEV)= PU5(JROF,JLEV)*PSPL5(JROF)+PV5(JROF,JLEV)*PSPM5(JROF)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*    5. Ininal memory transfer from PCTY.
!     ------------------------------------

ZT_EVEL(KD:KF,0:KFLEV)=PCTY(KD:KF,0:KFLEV,YYTCTY%M_EVEL)
ZT_VVEL(KD:KF,1:KFLEV)=PCTY(KD:KF,1:KFLEV,YYTCTY%M_VVEL)
ZT_PSDIV(KD:KF,0:KFLEV)=PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDIV)
ZT_PSDVBC(KD:KF,0:KFLEV)=PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDVBC)
ZT_DIVDP(KD:KF,1:KFLEV)=PCTY(KD:KF,1:KFLEV,YYTCTY%M_DIVDP)

!     ------------------------------------------------------------------

!*    4. Computes "(omega/prehyd)" at full levels.
!     --------------------------------------------

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      PRPREF(JROF,JLEV)=PRPREF(JROF,JLEV)&
       & +(-PSDIV5(JROF,JLEV)+YDVERT_GEOM%YRVAB%VBF(JLEV)*ZVP5(JROF,JLEV))*ZT_VVEL(JROF,JLEV)  
      ZVP(JROF,JLEV)=ZVP(JROF,JLEV)&
       & +YDVERT_GEOM%YRVAB%VBF(JLEV)*PRPREF5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)  
      ZT_PSDIV(JROF,JLEV)=ZT_PSDIV(JROF,JLEV)&
       & -PRPREF5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)  
      ZT_VVEL (JROF,JLEV  )= 0.0_JPRB
    ENDDO
  ENDDO
ELSE
  DO JLEV=KFLEV,1,-1
    DO JROF=KD,KF
      PXYB(JROF,JLEV,YYTXYB%M_ALPH)=PXYB(JROF,JLEV,YYTXYB%M_ALPH)-PD5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)
      PD    (JROF,JLEV  )= PD(JROF,JLEV)-PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*ZT_VVEL(JROF,JLEV)
      PXYB(JROF,JLEV,YYTXYB%M_RDELP)=PXYB(JROF,JLEV,YYTXYB%M_RDELP)-YDVERT_GEOM%YRVAB%VDELB(JLEV)*&
       & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*ZVP5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)  
      PXYB(JROF,JLEV,YYTXYB%M_ALPH)=PXYB(JROF,JLEV,YYTXYB%M_ALPH)-YDVERT_GEOM%YRVAB%VDELB(JLEV)*&
       & PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*ZVP5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)  
      ZVP   (JROF,JLEV  )= ZVP(JROF,JLEV)-YDVERT_GEOM%YRVAB%VDELB(JLEV)*&
       & PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*ZT_VVEL(JROF,JLEV)  
      PXYB(JROF,JLEV,YYTXYB%M_RDELP)=PXYB(JROF,JLEV,YYTXYB%M_RDELP)-PSDIV5(JROF,JLEV-1)*&
       & PXYB5(JROF,JLEV,YYTXYBT%M_LNPR)*ZT_VVEL(JROF,JLEV)  
      ZT_PSDIV (JROF,JLEV-1)= ZT_PSDIV(JROF,JLEV-1)-PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*&
       & PXYB5(JROF,JLEV,YYTXYBT%M_LNPR)*ZT_VVEL(JROF,JLEV)  
      PXYB(JROF,JLEV,YYTXYB%M_LNPR)=PXYB(JROF,JLEV,YYTXYB%M_LNPR)-PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)*&
       & PSDIV5(JROF,JLEV-1)*ZT_VVEL(JROF,JLEV)  
      ZVP   (JROF,JLEV  )= ZVP(JROF,JLEV)+PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*ZT_VVEL(JROF,JLEV)
      PXYB(JROF,JLEV,YYTXYB%M_RTGR)=PXYB(JROF,JLEV,YYTXYB%M_RTGR)+ZVP5(JROF,JLEV)*ZT_VVEL(JROF,JLEV)
      ZT_VVEL (JROF,JLEV  )= 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    3. Computes "etadot (d prehyd / d eta)".
!     ----------------------------------------

DO JROF=KD,KF
  ZT_EVEL(JROF,0    )=0.0_JPRB
  IF(.NOT.LVERTFE) ZT_EVEL(JROF,KFLEV)=0.0_JPRB
ENDDO

IF(LVERTFE) ZPSDIV(KD:KF,:)= 0.0_JPRB
IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZT_PSDIV(JROF,JLEV)= ZT_PSDIV(JROF,JLEV)-ZT_EVEL(JROF,JLEV)
      ZPSDIV(JROF,KFLEV+1)= ZPSDIV(JROF,KFLEV+1)&
       & +YDVERT_GEOM%YRVAB%VBF(JLEV)*ZT_EVEL(JROF,JLEV)  
      ZT_EVEL(JROF,JLEV )= 0.0_JPRB
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,KFLEV-1
    DO JROF=KD,KF
      ZT_PSDIV(JROF,KFLEV)= ZT_PSDIV(JROF,KFLEV)+YDVERT_GEOM%YRVAB%VBH(JLEV)*ZT_EVEL(JROF,JLEV)
      ZT_PSDIV(JROF,JLEV )= ZT_PSDIV(JROF,JLEV)-ZT_EVEL(JROF,JLEV)
      ZT_EVEL(JROF,JLEV )= 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    2. Sum divergence.
!     ------------------

! Valid for LRUBC=F; case LRUBC=T not coded.
IF(LVERTFE) THEN
  ZPSDIV(KD:KF,KFLEV+1)=ZPSDIV(KD:KF,KFLEV+1)+ZT_PSDVBC(KD:KF,KFLEV)
ELSE
  ZT_PSDIV(KD:KF,0:KFLEV)=ZT_PSDIV(KD:KF,0:KFLEV)+ZT_PSDVBC(KD:KF,0:KFLEV)
ENDIF
ZT_PSDVBC(KD:KF,0:KFLEV)=0.0_JPRB

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    ZPSDIV(KD:KF,JLEV)=ZT_PSDIV(KD:KF,JLEV)
    ZT_PSDIV (KD:KF,JLEV)=0.0_JPRB
  ENDDO
  CALL VERINTAD(KPROMA,KD,KF,KFLEV,ZSDIV,ZPSDIV,0,YDVERT_GEOM%YRVFE)
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZT_DIVDP(JROF,JLEV)=ZT_DIVDP(JROF,JLEV)&
       & +ZSDIV(JROF,JLEV)*YDVERT_GEOM%YRVETA%VFE_RDETAH(JLEV)  
    ENDDO
  ENDDO
ELSE
  DO JLEV=KFLEV,1,-1
    DO JROF=KD,KF
      ZT_PSDIV (JROF,JLEV-1)= ZT_PSDIV(JROF,JLEV-1)+ZT_PSDIV (JROF,JLEV)
      ZT_DIVDP(JROF,JLEV  )= ZT_DIVDP(JROF,JLEV)+ZT_PSDIV(JROF,JLEV)
      ZT_PSDIV (JROF,JLEV  )= 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DO JROF=KD,KF
  ZT_PSDIV (JROF,0     )= 0.0_JPRB
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    ZVP  (JROF,JLEV)= ZVP(JROF,JLEV)+YDVERT_GEOM%YRVAB%VDELB(JLEV)*ZT_DIVDP(JROF,JLEV)
    PXYB(JROF,JLEV,YYTXYB%M_DELP)=PXYB(JROF,JLEV,YYTXYB%M_DELP)+PD5(JROF,JLEV)*ZT_DIVDP(JROF,JLEV)
    PD   (JROF,JLEV)= PD(JROF,JLEV)+PXYB5(JROF,JLEV,YYTXYBT%M_DELP)*ZT_DIVDP(JROF,JLEV)
    ZT_DIVDP(JROF,JLEV  )= 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*    1. Computes "vec(V) * grad prehyds" at full levels.
!     ---------------------------------------------------------

DO JLEV=1,KFLEV
  DO JROF=KD,KF
    PSPM(JROF)     = PSPM(JROF)+PV5(JROF,JLEV)*ZVP(JROF,JLEV)
    PV  (JROF,JLEV)= PV(JROF,JLEV)+PSPM5(JROF)*ZVP(JROF,JLEV)
    PSPL(JROF)     = PSPL(JROF)+PU5(JROF,JLEV)*ZVP(JROF,JLEV)
    PU  (JROF,JLEV)= PU(JROF,JLEV)+PSPL5(JROF)*ZVP(JROF,JLEV)
    ZVP (JROF,JLEV)= 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------
  
!*    5f. Final zeroing of PCTY.
!     --------------------------

PCTY(KD:KF,0:KFLEV,YYTCTY%M_EVEL)=0.0_JPRB
PCTY(KD:KF,1:KFLEV,YYTCTY%M_VVEL)=0.0_JPRB
PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDIV)=0.0_JPRB
PCTY(KD:KF,0:KFLEV,YYTCTY%M_PSDVBC)=0.0_JPRB
PCTY(KD:KF,1:KFLEV,YYTCTY%M_DIVDP)=0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPCTYAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPCTYAD

