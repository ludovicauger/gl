!OCL  NOEVAL
SUBROUTINE GPGRGEOTL(&
 ! --- INPUT ------------------------------------------
 & YDGEOMETRY,LDNHDYN,KPROMA,KD,KF,KFLEV,&
 !NYC-NH & PREHYDSPRE,&
 & PT,PR,PRTL,PRTM,&
 & PLNPR,PALPH,PXYBDER,&
 !NYC-NH & PQCHAL,PQCHAM,&
 ! --- OUTPUT -----------------------------------------
 & PHIFL,PHIFM,PHIHL,PHIHM,&
 ! --- INPUT-TRAJECTORY -------------------------------
 & PREHYDSPRE5,PT5,PR5,PRT5L,PRT5M,&
 & PLNPR5,PALPH5,PXYBDER5&
 !NYC-NH & PQCHA5L,PQCHA5M,PNH15L,PNH15M &
 & )  

!**** *GPGRGEOTL* - Computes half and full level gradient of geopotential
!                 height "gz". TL code.

!     Purpose.
!     --------

!      See GPGRGEO.

!**   Interface.
!     ----------
!        *CALL* *GPGRGEOTL(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDNHDYN      : .F./.T.: hydrostatic/non hydrostatic model.
!           KPROMA       : horizontal dimension
!           KD           : start of work
!           KF           : working length
!           KFLEV        : number of levels
!           PREHYDSPRE   : "prehyd/pre" at full levels. Contains "0" if hydrostatic (NYC-NH)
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
!                          at full levels (NYC-NH)

!         * OUTPUT:
!           PHIFL        : zonal component of "grad (gz)" at full levels
!           PHIFM        : merid component of "grad (gz)" at full levels
!           PHIHL        : zonal component of "grad (gz)" at half levels
!           PHIHM        : merid component of "grad (gz)" at half levels

!         * INPUT-TRAJECTORY:
!           PREHYDSPRE5,PT5,PR5,PRT5L,PRT5M,
!           PLNPR5,PALPH5,PXYBDER5,
!           PQCHA5L,PQCHA5M,&
!           PNH15L,PNH15M:
!           trajectory version of PREHYDSPRE,PT,PR,PRTL,PRTM,
!           PLNPR,PALPH,PXYBDER,
!           PQCHAL,PQCHAM,&
!           ZNH1L,ZNH1M in GPGRGEO.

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
!        K. YESSAD

!     Modifications.
!     --------------
!        Original : Dec 2005
!     K. Yessad (Dec 2008): remove dummy CDLOCK
!     K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE
USE INTDYN_MOD   , ONLY : YYTXYBDER, YYTXYBDERT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)            ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KFLEV 
LOGICAL                   ,INTENT(IN)    :: LDNHDYN 
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KD 
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KF 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PREHYDSPRE(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PT(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PXYBDER(KPROMA,KFLEV,YYTXYBDER%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(KPROMA,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIFL(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIFM(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)           ,INTENT(OUT)   :: PHIHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PREHYDSPRE5(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PRT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PLNPR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PALPH5(KPROMA,KFLEV) 
REAL(KIND=JPRB)           ,INTENT(IN)    :: PXYBDER5(KPROMA,KFLEV,YYTXYBDERT%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5L(KPROMA,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5M(KPROMA,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15L(KPROMA,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PNH15M(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

!NYC-NH REAL(KIND=JPRB) :: ZNH1L(KPROMA,KFLEV), ZNH1M(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRGEOTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1. Computation of term:
!        R[l] T[l] {(grad(prehyd)/prehyd)[l] - (grad(pre)/pre)[l]}
!        according to "lnhdyn".

IF (LDNHDYN) THEN

  ! Not yet coded (following code to be activated later)
  !NYC-NH DO JLEV=1,KFLEV
  !NYC-NH   ZNH1L(KD:KF,JLEV)=-PR(KD:KF,JLEV)*PT5(KD:KF,JLEV)*PQCHA5L(KD:KF,JLEV) &
  !NYC-NH    & -PR5(KD:KF,JLEV)*PT(KD:KF,JLEV)*PQCHA5L(KD:KF,JLEV) &
  !NYC-NH    & -PR5(KD:KF,JLEV)*PT5(KD:KF,JLEV)*PQCHAL(KD:KF,JLEV)
  !NYC-NH   ZNH1M(KD:KF,JLEV)=-PR(KD:KF,JLEV)*PT5(KD:KF,JLEV)*PQCHA5M(KD:KF,JLEV) &
  !NYC-NH    & -PR5(KD:KF,JLEV)*PT(KD:KF,JLEV)*PQCHA5M(KD:KF,JLEV) &
  !NYC-NH    & -PR5(KD:KF,JLEV)*PT5(KD:KF,JLEV)*PQCHAM(KD:KF,JLEV)
  !NYC-NH ENDDO

ENDIF

!     ------------------------------------------------------------------

!*    2.1 Calculation of "grad (gz)" at half levels.
!         ("delta" and "grad delta" terms contributions.

DO JROF=KD,KF
  PHIHL(JROF,KFLEV)=0._JPRB
  PHIHM(JROF,KFLEV)=0._JPRB
ENDDO

DO JLEV=KFLEV,1,-1
  ! In the hydrostatic model, ZNH1L, ZNH1M, PNH15L, PNH15M and PREHYDSPRE are 0,
  ! so the corresponding contributions are added only in the NH model.
  DO JROF=KD,KF
    PHIHL(JROF,JLEV-1)= PHIHL(JROF,JLEV)&
     & +PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5L(JROF,JLEV)&
     & +PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTL(JROF,JLEV)&
     & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
     & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
     & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)  
    PHIHM(JROF,JLEV-1)= PHIHM(JROF,JLEV)&
     & +PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5M(JROF,JLEV)&
     & +PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTM(JROF,JLEV)&
     & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
     & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
     & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)  
  ENDDO
  IF (LDNHDYN) THEN
    ! Not yet coded (following code to be activated later)
    !NYC-NH DO JROF=KD,KF
    !NYC-NH   PHIHL(JROF,JLEV-1)=PHIHL(JROF,JLEV-1)&
    !NYC-NH    & +PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1L(JROF,JLEV)&
    !NYC-NH    & +PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15L(JROF,JLEV)&
    !NYC-NH    & +(PLNPR5(JROF,JLEV)*(PRT5L(JROF,JLEV)+PNH15L(JROF,JLEV))&
    !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
    !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
    !NYC-NH   PHIHM(JROF,JLEV-1)=PHIHM(JROF,JLEV-1)&
    !NYC-NH    & +PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1M(JROF,JLEV)&
    !NYC-NH    & +PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15M(JROF,JLEV)&
    !NYC-NH    & +(PLNPR5(JROF,JLEV)*(PRT5M(JROF,JLEV)+PNH15M(JROF,JLEV))&
    !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
    !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
    !NYC-NH ENDDO
  ENDIF
ENDDO

!*    2.2 Calculation of "grad (gz)" at half levels.
!         "alpha" and "grad alpha" terms contributions.

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    ! In the hydrostatic model, ZNH1L, ZNH1M, PNH15L, PNH15M and PREHYDSPRE are 0,
    ! so the corresponding contributions are added only in the NH model.
    DO JROF=KD,KF
      ZINL(JROF,JLEV)=(&
       & -PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5L(JROF,JLEV)&
       & -PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTL(JROF,JLEV)&
       & -PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
       & -PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
       & -PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)&
       & )*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)  
      ZINM(JROF,JLEV)=(&
       & -PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5M(JROF,JLEV)&
       & -PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTM(JROF,JLEV)&
       & -PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
       & -PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
       & -PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)&
       & )*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)  
    ENDDO
    IF (LDNHDYN) THEN
      ! Not yet coded (following code to be activated later)
      !NYC-NH DO JROF=KD,KF
      !NYC-NH   ZINL(JROF,JLEV)=ZINL(JROF,JLEV)-YRVETA%VFE_RDETAH(JLEV)*&
      !NYC-NH    & PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1L(JROF,JLEV)&
      !NYC-NH    & -PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15L(JROF,JLEV)&
      !NYC-NH    & -(PLNPR5(JROF,JLEV)*(PRT5L(JROF,JLEV)+PNH15L(JROF,JLEV))&
      !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRL)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
      !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
      !NYC-NH   ZINM(JROF,JLEV)=ZINM(JROF,JLEV)-YRVETA%VFE_RDETAH(JLEV)*&
      !NYC-NH    & PLNPR5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1M(JROF,JLEV)&
      !NYC-NH    & -PLNPR(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15M(JROF,JLEV)&
      !NYC-NH    & -(PLNPR5(JROF,JLEV)*(PRT5M(JROF,JLEV)+PNH15M(JROF,JLEV))&
      !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_LNPRM)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
      !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
      !NYC-NH ENDDO
    ENDIF
  ENDDO
  CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINL,ZGPHL,1)
  CALL VERINT(KPROMA,KD,KF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINM,ZGPHM,1)
  DO JLEV=1,KFLEV
    DO JROF=KD,KF
      PHIFL(JROF,JLEV)=ZGPHL(JROF,JLEV-1)
      PHIFM(JROF,JLEV)=ZGPHM(JROF,JLEV-1)
    ENDDO
  ENDDO  
ELSE
  DO JLEV=1,KFLEV
    ! In the hydrostatic model, ZNH1L, ZNH1M, PNH15L, PNH15M and PREHYDSPRE are 0,
    ! so the corresponding contributions are added only in the NH model.
    DO JROF=KD,KF
      PHIFL(JROF,JLEV)= PHIHL(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5L(JROF,JLEV)&
       & +PALPH5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTL(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHL)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHL)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)  
      PHIFM(JROF,JLEV)= PHIHM(JROF,JLEV)&
       & +PALPH(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRT5M(JROF,JLEV)&
       & +PALPH5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PRTM(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT5(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHM)*PREHYDSPRE5(JROF,JLEV)*PR(JROF,JLEV)*PT5(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHM)*PREHYDSPRE5(JROF,JLEV)*PR5(JROF,JLEV)*PT(JROF,JLEV)  
    ENDDO
    IF (LDNHDYN) THEN
      ! Not yet coded (following code to be activated later)
      !NYC-NH DO JROF=KD,KF
      !NYC-NH   PHIFL(JROF,JLEV)=PHIHL(JROF,JLEV)&
      !NYC-NH    & +PALPH5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1L(JROF,JLEV)&
      !NYC-NH    & +PALPH(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15L(JROF,JLEV)&
      !NYC-NH    & +(PALPH5(JROF,JLEV)*(PRT5L(JROF,JLEV)+PNH15L(JROF,JLEV))&
      !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHL)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
      !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
      !NYC-NH   PHIFM(JROF,JLEV)=PHIHM(JROF,JLEV)&
      !NYC-NH    & +PALPH5(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*ZNH1M(JROF,JLEV)&
      !NYC-NH    & +PALPH(JROF,JLEV)*PREHYDSPRE5(JROF,JLEV)*PNH15M(JROF,JLEV)&
      !NYC-NH    & +(PALPH5(JROF,JLEV)*(PRT5M(JROF,JLEV)+PNH15M(JROF,JLEV))&
      !NYC-NH    & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHM)*PR5(JROF,JLEV)*PT5(JROF,JLEV))&
      !NYC-NH    & *PREHYDSPRE(JROF,JLEV)
      !NYC-NH ENDDO
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRGEOTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRGEOTL
