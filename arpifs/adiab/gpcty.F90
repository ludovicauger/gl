!OCL  NOEVAL
SUBROUTINE GPCTY(YDVFE,KPROMA,KPROMVC,KD,KF,KFLEV,LDVERCOR,LDRUBC,YDVAB,YDVETA,&
 & PU,PV,PD,PEVT,PXYB,PSPL,PSPM,PVCRS,PRPREF,PCTY,LDRWSDLR,PRDLR)  

!**** *GPCTY* - Computes vertical velocities.

!     Purpose.
!     --------

!      Computes the vertical velocities
!       "etadot (d prehyd / d eta)" at half levels
!       "(omega / prehyd)" at full levels

!      ----- The following discretisations are valid for lvertfe=.false. -----

!      Omitting the "delta m=1" flux precipitation terms, which will be later
!      added in routine "cpmvvps", the discretised expression of
!      "etadot (d prehyd / d eta)" on the half level number "lbar" is:

!       etadot (d prehyd / d eta) [lbar] =
!        B[lbar] * ( a**2/rssurf**2 ) * { sum[k=1 to L]
!        (Delta B)[k] * (rs[k]/a) * vec(V)[k] * (grad prehyds) }
!        + B[lbar] * ( a**2/rssurf**2 ) * { sum[k=1 to L]
!        (rs[k]/a) * (Delta prehyd)[k] * (grad vec(V)[k]) }
!        + B[lbar] * ( a**2/rssurf**2 ) * { sum[k=1 to L]
!        vec(V)[k] * (Delta prehyd)[k] * (grad (rs/a))[k] }
!        - ( a**2/rs**2 )[lbar] * { sum[k=1 to l]
!        (Delta B)[k] * (rs[k]/a) * vec(V)[k] * (grad prehyds) }
!        - ( a**2/rs**2 )[lbar] * { sum[k=1 to l]
!        (rs[k]/a) * (Delta prehyd)[k] * (grad vec(V)[k]) }
!        - ( a**2/rs**2 )[lbar] * { sum[k=1 to l]
!        vec(V)[k] * (Delta prehyd)[k] * (grad (rs/a))[k] }
!        + { ( a**2/rs**2 )[lbar] - B[lbar] ( a**2/rssurf**2 ) } *
!        ( rstop**2/a**2 ) (etadot (d prehyd / d eta))[top]

!      where:
!       - "rssurf" is the surface value of "rs".
!       - "rstop" is the value of "rs" at the top of the model.
!       - "vec(V)" is the horizontal wind.
!       - "prehyds" is the surface hydrostatic pressure.
!       - "grad" is the semi-reduced "horizontal gradient" operator:
!         grad X = (rs/a) vnabla X = M vnabla' X

!      Omitting the "delta m=1" flux precipitation terms, which will be later
!      added in routine "cpmvvps", the discretised expression of
!      "(omega / prehyd)" on the full level number "l" is:

!       ( rs**2/a**2 )[l] (omega / prehyd)[l] =
!        (rs/a)[l] vec(V)[l] (grad prehyd / prehyd)[l]
!        - delta[l]/(Delta prehyd)[l] * { sum[k=1 to l-1]
!        (Delta B)[k] * (rs[k]/a) * vec(V)[k] * (grad prehyds) }
!        - delta[l]/(Delta prehyd)[l] * { sum[k=1 to l-1]
!        (rs[k]/a) * (Delta prehyd)[k] * (grad vec(V)[k]) }
!        - delta[l]/(Delta prehyd)[l] * { sum[k=1 to l-1]
!        vec(V)[k] * (Delta prehyd)[k] * (grad (rs/a))[k] }
!        - alpha[l]/(Delta prehyd)[l] * (Delta B)[l] * (rs[l]/a) * vec(V)[l]
!          * (grad prehyds)
!        - alpha[l] * (rs[l]/a) * (grad vec(V)[l])
!        - alpha[l] * vec(V)[l] * (grad (rs/a))[l]
!        + delta[l]/(Delta prehyd)[l]
!          * ( rstop**2/a**2 ) * (etadot (d prehyd / d eta))[top]

!      This routine stores additional quantities:

!      * vertical integral of divergence without the "lrubc" contribution:
!        for the half level number "lbar" its discretised expression is:

!        psdiv[lbar] = sum[k=1 to l]
!        { (Delta B)[k] * (rs[k]/a) * vec(V)[k] * (grad prehyds)
!        + (rs[k]/a) * (Delta prehyd)[k] * (grad vec(V)[k])
!        + vec(V)[k] * (Delta prehyd)[k] * (grad (rs/a))[k] }

!      * vertical integral of divergence with the "lrubc" contribution:
!        for the half level number "lbar" its discretised expression is:

!        psdvbc[lbar] = sum[k=1 to l]
!        { (Delta B)[k] * (rs[k]/a) * vec(V)[k] * (grad prehyds)
!        + (rs[k]/a) * (Delta prehyd)[k] * (grad vec(V)[k])
!        + vec(V)[k] * (Delta prehyd)[k] * (grad (rs/a))[k] }
!        - ( rstop**2/a**2 ) (etadot (d prehyd / d eta))[top]

!      * divergence term
!        "pdivdp=grad( (rs/a) * vec(V) * (Delta prehyd) )"
!        at full levels: for the full level number "l" its discretised expression is: 

!        pdivdp[l] = 
!        (Delta B)[l] * (rs[l]/a) * vec(V)[l] * (grad prehyds)
!        + (rs[l]/a) * (Delta prehyd)[l] * (grad vec(V)[l])
!        + vec(V)[l] * (Delta prehyd)[l] * (grad (rs/a))[l]

!      -----------------------------------------------------------------------

!**   Interface.
!     ----------
!        *CALL* *GPCTY(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          KPROMA       : horizontal dimensioning
!          KPROMVC      : hor. dimension for arrays used only if "lvercor=T".
!          KD           : start of work
!          KF           : depth of work
!          KFLEV        : number of layers
!          LDVERCOR     : .T./.F.: thin layer hypothesis relaxed/applied
!          LDRUBC       : upper boundary condition switch
!          YDVAB        : contains information about hybrid vertical coordinate
!          YDVETA       : contains information about hybrid vertical coordinate: "eta"
!          PU           : U component of the wind, at full levels
!          PV           : V component of the wind, at full levels
!          PD           : horizontal divergence of the wind, at full levels
!                         (semi-reduced divergence (M**2 D')= grad vec(V))
!          PEVT         : "etadot (d prehyd / d eta)" at the top
!          PXYB         : contains pressure depth, "delta", "alpha".
!          PSPL         : zonal component of "grad prehyds"
!          PSPM         : meridian component of "grad prehyds"
!          PVCRS        : array containing quantities for LVERCOR=T (for ex. rs/a).
!          PRPREF       : inverse of full level pressures.

!        * OUTPUT:
!          PCTY         : contains vertical velocities, vertical integral of divergence.

!        * OPTIONAL INPUT:
!          LDRWSDLR     : key for metric terms in Wood and Staniforth DL eqns
!          PRDLR        : array containing "r/a", "a/r", "grad(r/a)".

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-02-04

!     Modifications.
!     --------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   K. Yessad (Jan 2008): complete (LVERCOR,LVERTFE)=(T,T).
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Dec 2011): use YDVAB.
!     ------------------------------------------------------------------

USE YOMVERT   , ONLY : TVFE, TVAB, TVETA
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCVER   , ONLY : LVERTFE, LVFE_INTB
USE PAR_RDLR  , ONLY : JP_ASRF, JP_RSAFL, JP_RSAFM, JP_DIMR
USE INTDYN_MOD, ONLY : YYTVC, YYTCTY, YYTXYB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVFE)        ,INTENT(IN)    :: YDVFE
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KD
INTEGER(KIND=JPIM),INTENT(IN)    :: KF
LOGICAL           ,INTENT(IN)    :: LDVERCOR
LOGICAL           ,INTENT(IN)    :: LDRUBC
TYPE(TVAB)        ,INTENT(IN)    :: YDVAB
TYPE(TVETA)       ,INTENT(IN)    :: YDVETA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVT(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRS(KPROMVC,0:KFLEV,YYTVC%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTY(KPROMA,0:KFLEV,YYTCTY%NDIM)
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LDRWSDLR
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PRDLR(KPROMA,0:KFLEV,JP_DIMR)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPSDIV(KPROMA,KFLEV+1)
REAL(KIND=JPRB) :: ZVP(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZT_EVEL(KPROMA,0:KFLEV),ZT_VVEL(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZT_PSDIV(KPROMA,0:KFLEV),ZT_PSDVBC(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZT_DIVDP(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZIN2(KPROMA,0:KFLEV+1)

INTEGER(KIND=JPIM) :: JROF,JLEV
LOGICAL :: LLRWSDLR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPCTY',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     check for non-supported configurations

IF (LDRUBC.AND.LVERTFE) CALL ABOR1('GPCTY: BAD OPTIONS')

IF (PRESENT(LDRWSDLR)) THEN
  LLRWSDLR=LDRWSDLR
ELSE
  LLRWSDLR=.FALSE.
ENDIF
IF (LLRWSDLR.AND.(.NOT.PRESENT(PRDLR))) THEN
  CALL ABOR1('GPCTY: if LRWSDLR=T, PRDLR should be present')
ENDIF

!     ------------------------------------------------------------------

!*    1. Computes "vec(V) * grad prehyds" at full levels.
!     ---------------------------------------------------

DO JLEV=1,KFLEV
  ZVP(KD:KF,JLEV)=PU(KD:KF,JLEV)*PSPL(KD:KF)+PV(KD:KF,JLEV)*PSPM(KD:KF)
ENDDO

!     ------------------------------------------------------------------

!*    2. Sum divergence.
!     ------------------

DO JLEV=1,KFLEV
  ZT_DIVDP(KD:KF,JLEV)=&
   & PD(KD:KF,JLEV)*PXYB(KD:KF,JLEV,YYTXYB%M_DELP)+YDVAB%VDELB(JLEV)*ZVP(KD:KF,JLEV)  
  IF (LDVERCOR) THEN
    ZT_DIVDP(KD:KF,JLEV)=ZT_DIVDP(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAF)
    ZT_DIVDP(KD:KF,JLEV)=&
     & ZT_DIVDP(KD:KF,JLEV)+PXYB(KD:KF,JLEV,YYTXYB%M_DELP)*&
     & (PU(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAFL)&
     & +PV(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAFM))  
  ENDIF
  IF (LLRWSDLR) THEN
    DO JROF=KD,KF
      ZT_DIVDP(JROF,JLEV)=ZT_DIVDP(JROF,JLEV) &
       & *PRDLR(JROF,JLEV,JP_ASRF)*PRDLR(JROF,JLEV,JP_ASRF)
      ZT_DIVDP(JROF,JLEV)=ZT_DIVDP(JROF,JLEV) &
       & -(PRDLR(JROF,JLEV,JP_ASRF)**3.0_JPRB)*PXYB(JROF,JLEV,YYTXYB%M_DELP)* &
       & (PU(JROF,JLEV)*PRDLR(JROF,JLEV,JP_RSAFL) &
       & +PV(JROF,JLEV)*PRDLR(JROF,JLEV,JP_RSAFM))
    ENDDO
  ENDIF
ENDDO

ZT_PSDIV(KD:KF,0)=0.0_JPRB

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    ZSDIV(KD:KF,JLEV)=ZT_DIVDP(KD:KF,JLEV)*YDVETA%VFE_RDETAH(JLEV)
  ENDDO
  IF( LVFE_INTB )THEN
    ZIN2(KD:KF,0)=0.0_JPRB
    ZIN2(KD:KF,KFLEV+1)=0.0_JPRB
    DO JLEV=1,KFLEV
      ZIN2(KD:KF,JLEV)=ZSDIV(KD:KF,JLEV)
    ENDDO
    CALL VERINT(KPROMA,KD,KF,KFLEV+2,KFLEV+1,YDVFE%RINTBF11,ZIN2,ZPSDIV,0)
  ELSE
    CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDVFE%RINTE,ZSDIV,ZPSDIV,0)
  ENDIF
  DO JLEV=1,KFLEV
    ZT_PSDIV(KD:KF,JLEV)=ZPSDIV(KD:KF,JLEV)
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    ZT_PSDIV(KD:KF,JLEV)=ZT_PSDIV(KD:KF,JLEV-1)+ZT_DIVDP(KD:KF,JLEV)
  ENDDO
ENDIF

IF (LDRUBC) THEN
  IF(LVERTFE) THEN
    ! ky: not validated.
    IF (LDVERCOR) THEN
      ZT_PSDVBC(KD:KF,KFLEV)=ZPSDIV(KD:KF,KFLEV+1)&
       & -PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PEVT(KD:KF)  
    ELSE
      ZT_PSDVBC(KD:KF,KFLEV)=ZPSDIV(KD:KF,KFLEV+1)-PEVT(KD:KF)
    ENDIF
  ELSE
    IF (LDVERCOR) THEN
      DO JLEV=0,KFLEV
        ZT_PSDVBC(KD:KF,JLEV)=ZT_PSDIV(KD:KF,JLEV)&
         & -PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PEVT(KD:KF)  
      ENDDO
    ELSE
      DO JLEV=0,KFLEV
        ZT_PSDVBC(KD:KF,JLEV)=ZT_PSDIV(KD:KF,JLEV)-PEVT(KD:KF)
      ENDDO
    ENDIF
  ENDIF
ELSE
  IF(LVERTFE) THEN
    ZT_PSDVBC(KD:KF,KFLEV)=ZPSDIV(KD:KF,KFLEV+1)
  ELSE
    ZT_PSDVBC(KD:KF,0:KFLEV)=ZT_PSDIV(KD:KF,0:KFLEV)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    3. Computes "etadot (d prehyd / d eta)".
!     ----------------------------------------

! "etadot (d prehyd / d eta)" is computed at full levels if LVERTFE=T,
!  at half levels otherwise.

IF (LDVERCOR) THEN
  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      ZT_EVEL(KD:KF,JLEV)=YDVAB%VBF(JLEV)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH)&
       & *ZPSDIV(KD:KF,KFLEV+1)&
       & -PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSF)*PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSF)*ZT_PSDIV(KD:KF,JLEV)  
    ENDDO
  ELSE
    DO JLEV=1,KFLEV-1
      ZT_EVEL(KD:KF,JLEV)=&
       & YDVAB%VBH(JLEV)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH)&
       & *ZT_PSDIV(KD:KF,KFLEV)&
       & -PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSH)*PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSH)*ZT_PSDIV(KD:KF,JLEV)  
    ENDDO
  ENDIF
ELSE
  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      ZT_EVEL(KD:KF,JLEV)=YDVAB%VBF(JLEV)*ZPSDIV(KD:KF,KFLEV+1)&
       & -ZT_PSDIV(KD:KF,JLEV)  
    ENDDO
  ELSE
    DO JLEV=1,KFLEV-1
      ZT_EVEL(KD:KF,JLEV)=YDVAB%VBH(JLEV)*ZT_PSDIV(KD:KF,KFLEV)-ZT_PSDIV(KD:KF,JLEV)
    ENDDO
  ENDIF
ENDIF

ZT_EVEL(KD:KF,0    )=0.0_JPRB
IF(.NOT.LVERTFE) ZT_EVEL(KD:KF,KFLEV)=0.0_JPRB

IF (LDRUBC) THEN
  IF (LDVERCOR) THEN
    IF (LVERTFE) THEN
      CALL ABOR1(' GPCTY: VFE not coded for LRUBC.')
    ELSE
      DO JLEV=0,KFLEV
        ZT_EVEL(KD:KF,JLEV)=ZT_EVEL(KD:KF,JLEV)&
         & +(PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSH)*PVCRS(KD:KF,JLEV,YYTVC%M_VCASRSH)&
         & -YDVAB%VBH(JLEV)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH)*PVCRS(KD:KF,KFLEV,YYTVC%M_VCASRSH))&
         & *PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PVCRS(KD:KF,0,YYTVC%M_VCRSSAH)*PEVT(KD:KF)  
      ENDDO
    ENDIF
  ELSE
    IF (LVERTFE) THEN
      CALL ABOR1(' GPCTY: VFE not coded for LRUBC.')
    ELSE
      DO JLEV=0,KFLEV
        ZT_EVEL(KD:KF,JLEV)=ZT_EVEL(KD:KF,JLEV)+(1.0_JPRB-YDVAB%VBH(JLEV))*PEVT(KD:KF)
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    4. Computes "(omega/prehyd)" at full levels.
!     --------------------------------------------

! * 4.1: computes "(rs/a)**2 (omega/prehyd)" if "ldvercor=T",
!        "(omega/prehyd)" otherwise.

IF(LVERTFE) THEN

  IF (LDVERCOR) THEN
    DO JLEV=1,KFLEV
      ZT_VVEL(KD:KF,JLEV)=(-ZT_PSDIV(KD:KF,JLEV) &
       & +YDVAB%VBF(JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAF)*ZVP(KD:KF,JLEV))*PRPREF(KD:KF,JLEV)
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      ZT_VVEL(KD:KF,JLEV)=(-ZT_PSDIV(KD:KF,JLEV)+YDVAB%VBF(JLEV)*ZVP(KD:KF,JLEV))&
       & *PRPREF(KD:KF,JLEV)
    ENDDO
  ENDIF

ELSE

  DO JLEV=1,KFLEV
    ZT_VVEL(KD:KF,JLEV)=PXYB(KD:KF,JLEV,YYTXYB%M_RTGR)*ZVP(KD:KF,JLEV)&
     & -PXYB(KD:KF,JLEV,YYTXYB%M_RDELP)*PXYB(KD:KF,JLEV,YYTXYB%M_ALPH)*YDVAB%VDELB(JLEV)*ZVP(KD:KF,JLEV)&
     & -PXYB(KD:KF,JLEV,YYTXYB%M_ALPH)*PD(KD:KF,JLEV)  
  ENDDO
  IF (LDVERCOR) THEN
    DO JLEV=1,KFLEV
      ZT_VVEL(KD:KF,JLEV)=ZT_VVEL(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAF)
      ZT_VVEL(KD:KF,JLEV)=ZT_VVEL(KD:KF,JLEV)&
       & -PXYB(KD:KF,JLEV,YYTXYB%M_ALPH)*(PU(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAFL)&
       & +PV(KD:KF,JLEV)*PVCRS(KD:KF,JLEV,YYTVC%M_VCRSSAFM))  
    ENDDO
  ENDIF
  DO JLEV=1,KFLEV
    ZT_VVEL(KD:KF,JLEV)=ZT_VVEL(KD:KF,JLEV)&
     & -PXYB(KD:KF,JLEV,YYTXYB%M_RDELP)*ZT_PSDVBC(KD:KF,JLEV-1)*PXYB(KD:KF,JLEV,YYTXYB%M_LNPR)  
  ENDDO

ENDIF

! * 4.2: multiply by (a/rs)**2 to recover "(omega/prehyd)" if "ldvercor=T".

IF (LDVERCOR) THEN
  ZT_VVEL(KD:KF,1:KFLEV)=ZT_VVEL(KD:KF,1:KFLEV)&
   & *PVCRS(KD:KF,1:KFLEV,YYTVC%M_VCASRSF)*PVCRS(KD:KF,1:KFLEV,YYTVC%M_VCASRSF)  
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

IF (LHOOK) CALL DR_HOOK('GPCTY',1,ZHOOK_HANDLE)
END SUBROUTINE GPCTY

