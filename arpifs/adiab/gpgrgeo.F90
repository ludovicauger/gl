!OCL  NOEVAL
SUBROUTINE GPGRGEO(YDGEOMETRY,LDNHDYN,KPROMA,KD,KF,KFLEV,&
 & PREHYDSPRE,PT,PR,PRTL,PRTM,&
 & PLNPR,PALPH,PXYBDER,&
 & PQCHAL,PQCHAM,&
 & POROGL,POROGM,&
 & PHIFL,PHIFM,PHIHL,PHIHM,PNH1L,PNH1M)  

!**** *GPGRGEO* - Computes half and full level gradient of geopotential height "gz".

!     Purpose.
!     --------

!      Expression of this term is:

!       grad (gz) = grad Phi_s
!       + vnabla {int[prehyd'=prehyds to prehyd] (-RT/pre) d prehyd'}

!      where: 
!       - "grad" is the semi-reduced horizontal gradient operator.
!         (grad = (rs/a) vnabla = M vnabla').
!       - "Phi_s = g z[surf]" is the surface orography.
!       - "prehyd" is the hydrostatic pressure.
!       - "pre" is the total pressure including non-hydrostatic effects.
!       - "prehyds" is the surface hydrostatic pressure.
!       - "R" is the air constant (including water contribution).
!       - "T" is the temperature.
!       - "rs" is the pseudo-radius (for more details see routine "gpvcrs").

!      Discretisation of the semi-reduced gradient of geopotential height yields:

!      * "grad (gz)" at half level "lbar":

!        (grad (gz))[lbar] = (grad Phi_s)
!        + sum[k=L to l+1] (prehyd/pre)[k] R[k] T[k] (grad (delta))[k]
!        + sum[k=L to l+1] (prehyd/pre)[k] (grad (RT))[k] delta[k]
!        + sum[k=L to l+1] (prehyd/pre)[k] R[k] T[k] delta[k]
!          { (grad(prehyd)/prehyd)[k] - (grad(pre)/pre)[k] }

!        Term "sum[k=L to l+1] (prehyd/pre)[k] R[k] T[k] delta[k]
!          { (grad(prehyd)/prehyd)[k] - (grad(pre)/pre)[k] }"
!        is zero in the hydrostatic model.

!      * "grad (gz)" at full level "l":

!        (grad (gz))[l] = (grad (gz))[lbar]
!        + (prehyd/pre)[l] R[l] T[l] (grad (alpha))[l]
!        + (prehyd/pre)[l] (grad (RT))[l] alpha[l]
!        + (prehyd/pre)[l] R[l] T[l] alpha[l]
!          { (grad(prehyd)/prehyd)[l] - (grad(pre)/pre)[l] }

!        Term "(prehyd/pre)[l] R[l] T[l] alpha[l]
!          { (grad(prehyd)/prehyd)[l] - (grad(pre)/pre)[l] }"
!        is zero in the hydrostatic model.

!      "alpha[l]" and "delta[l]" are computed in routine "gpxyb" and
!      have discretisations depending on the integer variable "NDLNPR".

!      "(grad (alpha))[l]" and "(grad (delta))[l]"
!      are computed in routine "gpgrxyb" and
!      have discretisations depending on the integer variable "NDLNPR".

!      "(grad(prehyd)/prehyd)[l]" is computed in routine "gpxyb" and
!      has discretisations depending on the integer variable "NDLNPR".

!      "(grad(pre)/pre)[l]" is computed in routine "gnhgrpre".
!      It is used only in the NH model.

!**   Interface.
!     ----------
!        *CALL* *GPGRGEO(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDNHDYN      : .F./.T.: hydrostatic/non hydrostatic model.
!           KPROMA       : horizontal dimension
!           KD           : start of work
!           KF           : working length
!           KFLEV        : number of levels
!           PREHYDSPRE   : "prehyd/pre" at full levels. Contains "1" if hydrostatic
!           PR           : "R(air)" at full levels
!           PT           : temperature "T" at full levels
!           PRTL         : zonal component of "grad (RT)" at full levels
!           PRTM         : meridian component of "grad (RT)" at full levels
!           PLNPR        : "delta" at full levels (is equal to
!                          "log(prehyd[lbar]/prehyd[lbar-1])" if "ndlnpr=0")
!           PALPH        : "alpha" at full levels
!           PXYBDER      : contains grad(delta), grad(alpha), grad(alpha + log prehyd)
!           PQCHAL,PQCHAM: zonal and meridian components of
!                          "grad(log(pre/prehyd))=(grad pre)/pre - (grad(prehyd))/prehyd"
!                          at full levels
!           POROGL       : zonal component of "grad(surf orography)"
!           POROGM       : meridian component of "grad(surf orography)"

!         * OUTPUT:
!           PHIFL        : zonal component of "grad (gz)" at full levels
!           PHIFM        : merid component of "grad (gz)" at full levels
!           PHIHL        : zonal component of "grad (gz)" at half levels
!           PHIHM        : merid component of "grad (gz)" at half levels

!         * OUTPUT OPTIONAL:
!           PNH1L        : zonal comp of RT grad(log(prehyd/pre)) at full layers
!           PNH1M        : merid comp of RT grad(log(prehyd/pre)) at full layers

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!      K. YESSAD
!      Original : 00-08-11

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. YESSAD: Mar 2006: Save some quantities in optional arg for TL/AD.
!      K. Yessad (Dec 2008): remove dummy CDLOCK
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE, LVFE_INTB
USE INTDYN_MOD   , ONLY : YYTXYBDER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),    INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREHYDSPRE(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER(KPROMA,KFLEV,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIFL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIFM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHIHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PNH1L(KPROMA,KFLEV)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PNH1M(KPROMA,KFLEV)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZNH1L(KPROMA,KFLEV), ZNH1M(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZIN(KPROMA,0:KFLEV+1)

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRGEO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1. Computation of term:
!        R[l] T[l] {(grad(prehyd)/prehyd)[l] - (grad(pre)/pre)[l]}
!        according to "lnhdyn".

IF (LDNHDYN) THEN

  DO JLEV=1,KFLEV
    ZNH1L(KD:KF,JLEV)=-PR(KD:KF,JLEV)*PT(KD:KF,JLEV)*PQCHAL(KD:KF,JLEV)
    ZNH1M(KD:KF,JLEV)=-PR(KD:KF,JLEV)*PT(KD:KF,JLEV)*PQCHAM(KD:KF,JLEV)
  ENDDO

ELSE

  ZNH1L(KD:KF,1:KFLEV)=0.0_JPRB 
  ZNH1M(KD:KF,1:KFLEV)=0.0_JPRB

ENDIF

IF (PRESENT(PNH1L)) PNH1L(KD:KF,1:KFLEV)=ZNH1L(KD:KF,1:KFLEV)
IF (PRESENT(PNH1M)) PNH1M(KD:KF,1:KFLEV)=ZNH1M(KD:KF,1:KFLEV)

!     ------------------------------------------------------------------

!*    2.1 Calculation of "grad (gz)" at half levels.
!         ("delta" and "grad delta" terms contributions.

DO JROF=KD,KF
  PHIHL(JROF,KFLEV)=POROGL(JROF)
  PHIHM(JROF,KFLEV)=POROGM(JROF)
ENDDO

DO JLEV=KFLEV,1,-1
  DO JROF=KD,KF
    PHIHL(JROF,JLEV-1)= PHIHL(JROF,JLEV)&
     & +PLNPR(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
     & (PRTL(JROF,JLEV)+ZNH1L(JROF,JLEV))&
     & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV)  
    PHIHM(JROF,JLEV-1)= PHIHM(JROF,JLEV)&
     & +PLNPR(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
     & (PRTM(JROF,JLEV)+ZNH1M(JROF,JLEV))&
     & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV)  
  ENDDO
ENDDO

!*    2.2 Calculation of "grad (gz)" at half levels.
!         "alpha" and "grad alpha" terms contributions.

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      ZINL(JROF,JLEV)=(-PLNPR(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
       & (PRTL(JROF,JLEV)+ZNH1L(JROF,JLEV))&
       & -PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV))&
       & *YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)  
      ZINM(JROF,JLEV)=(-PLNPR(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
       & (PRTM(JROF,JLEV)+ZNH1M(JROF,JLEV))&
       & -PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV))&
       & *YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)  
    ENDDO
  ENDDO
  IF ( LVFE_INTB ) THEN
    ZIN(KD:KF,0) = 0.0_JPRB
    ZIN(KD:KF,KFLEV+1) = 0.0_JPRB

    ZIN(KD:KF,1:KFLEV) = ZINL(KD:KF,1:KFLEV)
    CALL VERINT(KPROMA,KD,KF,KFLEV+2,KFLEV+1,YDGEOMETRY%YRVFE%RINTBF11,ZIN,ZGPHL,1)

    ZIN(KD:KF,1:KFLEV) = ZINM(KD:KF,1:KFLEV)
    CALL VERINT(KPROMA,KD,KF,KFLEV+2,KFLEV+1,YDGEOMETRY%YRVFE%RINTBF11,ZIN,ZGPHM,1)
  ELSE
    CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINL,ZGPHL,1)
    CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINM,ZGPHM,1)
  ENDIF
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      PHIFL(JROF,JLEV)=ZGPHL(JROF,JLEV-1)+POROGL(JROF)
      PHIFM(JROF,JLEV)=ZGPHM(JROF,JLEV-1)+POROGM(JROF)
    ENDDO
  ENDDO  
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      PHIFL(JROF,JLEV)= PHIHL(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
       & (PRTL(JROF,JLEV)+ZNH1L(JROF,JLEV))&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHL)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV)  
      PHIFM(JROF,JLEV)= PHIHM(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PREHYDSPRE(JROF,JLEV)*&
       & (PRTM(JROF,JLEV)+ZNH1M(JROF,JLEV))&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHM)*PREHYDSPRE(JROF,JLEV)*PR(JROF,JLEV)*PT(JROF,JLEV)  
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRGEO',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRGEO

