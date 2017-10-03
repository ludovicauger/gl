!OCL  NOEVAL
SUBROUTINE GNHEE_GRP(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,KST,KEND,&
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER,&
 & PDELNHPRE,PLNNHPREFL,PLNNHPREFM,&
 & PRNHPPI,PQCHAL,PQCHAM,&
 & PHIHL,PHIHM,PHIFL,PHIFM,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PSGRTL,PSGRTM,&
 ! --- OPTIONAL --------------------------------------------------------------
 & LDRWSDLR,PRDLR)

!**** *GNHEE_GRP* - Computation of the pressure gradient force term used in the
!                   RHS of the horizontal wind equation in NHEE model.
!                   This term is computed at full levels.

!     Purpose.
!     --------

!     1/ Thin layer equations:
!        The pressure gradient force term writes:
!        * for NHEE model:
!          - (d pre/d prehyd) grad[gz] - RT grad[pre]/pre

!     2/ Deep layer equations according to (Wood and Staniforth, 2003) for NHEE model (LRWSDLR=T).
!        The pressure gradient force term writes:
!          - (r**2/a**2) (d pre/d presim) grad[Gr] - RT grad[pre]/pre
!        In this case quantities based on hydrostatic pressure now contain
!         quantities based on "presim", with d(presim)/d(prehyd)=(r**2/a**2)*(G/g).

!**   Interface.
!     ----------
!        *CALL* *GNHEE_GRP(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KST         : start of work
!           KEND        : working length
!           PRT         : "R(air)*temperature" at full levels
!           PRTL        : zonal component of "grad (RT)" at full levels
!           PRTM        : meridian component of "grad (RT)" at full levels
!           PREL        : zonal component of "grad (prehyds)"
!           PREM        : meridian component of "grad (prehyds)"
!           PXYB        : contains pressure depth, "delta", "alpha".
!           PXYBDER     : contains grad(delta), grad(alpha), grad(alpha + log prehyd)
!           PDELNHPRE   : [Delta pre] at full levels
!           PLNNHPREFL  : zonal component of "[grad pre]/pre" at full levels
!           PLNNHPREFM  : merid component of "[grad pre]/pre" at full levels
!           PRNHPPI     : (prehyd/pre) at full levels
!           PQCHAL      : zonal comp of "grad (log(pre/prehyd))" at full levels
!           PQCHAM      : merid comp of "grad (log(pre/prehyd))" at full levels
!           PHIHL       : zonal component of "grad[gz]" at half levels
!           PHIHM       : merid component of "grad[gz]" at half levels
!           PHIFL       : zonal component of "grad[gz]" at full levels
!           PHIFM       : merid component of "grad[gz]" at full levels

!         * OUTPUT:
!           PSGRTL      : zonal comp. of pressure (semi-reduced) gradient force
!           PSGRTM      : merid comp. of pressure (semi-reduced) gradient force

!         * OPTIONAL INPUT:
!           LDRWSDLR    : key for metric terms in Wood and Staniforth DL eqns
!           PRDLR       : array containing "r/a", "a/r", "grad(r/a)".


!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See documentation Arpege

!     Author.
!     -------
!      Karim YESSAD.
!      Original : DEC 2004 (in GPGRP); MAR 2017 (in GNHEE_GRP)

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE
USE PAR_RDLR     , ONLY : JP_RSAF, JP_DIMR 
USE INTDYN_MOD   , ONLY : YYTXYB, YYTXYBDER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELNHPRE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LDRWSDLR
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PRDLR(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDPRESDPREHYD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLRWSDLR
REAL(KIND=JPRB) :: ZFAC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHEE_GRP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NPROMA=>YDGEOMETRY%YRDIM%NPROMA)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (PRESENT(LDRWSDLR)) THEN
  LLRWSDLR=LDRWSDLR
ELSE
  LLRWSDLR=.FALSE.
ENDIF
IF (LLRWSDLR.AND.(.NOT.PRESENT(PRDLR))) THEN
  CALL ABOR1('GNHEE_GRP: if LRWSDLR=T, PRDLR should be present')
ENDIF

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE PRESSURE GRADIENT TERM.
!              ------------------------------------------

! * SOME PRE-CALCULATIONS:

! * Calculation of "d pre / d prehyd" at full levels (LRWSDLR=F)
!   or "d pre / d presim" at full levels (LRWSDLR=T):
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZDPRESDPREHYD(JROF,JLEV)=PDELNHPRE(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RDELP)
  ENDDO
ENDDO

! * WE NOW COMPUTE THE PRESSURE GRADIENT TERM:

IF (LVERTFE.AND.(.NOT.LLRWSDLR)) THEN

  ! * The pressure gradient term is directly computed at full levels in
  !   this case and no quantity at half layers is computed.

  ! * First transfer " (d pre/d prehyd) grad[gz] + RT [grad pre]/pre " in (PSGRTL,PSGRTM).
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=ZDPRESDPREHYD(JROF,JLEV)*PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PLNNHPREFL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=ZDPRESDPREHYD(JROF,JLEV)*PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PLNNHPREFM(JROF,JLEV)
    ENDDO
  ENDDO

ELSEIF((.NOT.LVERTFE).AND.(.NOT.LLRWSDLR)) THEN

  ! * The pressure gradient term calculation requires some calculations on half levels.

  !   In the NH model, this term writes:
  !   (delta pre/delta prehyd) grap(Phi) + RT grad(pre) / pre
  !   For its discretisation we prefer to rewrite it as follows:
  !   [ grad(Phi) + (prehyd/pre) RT grad(log(prehyd)) ]
  !   + [ ((delta pre / delta prehyd) - 1) * grad(Phi) ]
  !   + [ RT grad(log(pre/prehyd)) ]
  !   + [ RT (1 - prehyd/pre) grad(log(prehyd)) ]
  !   The three last terms are non-zero only in the NH model.
  !   The first term [ grad(Phi) + (prehyd/pre) RT grad(log(prehyd)) ]
  !   looks like the hydrostatic pressure gradient term, but with an
  !   additional factor "prehyd/pre" and an additional term
  !   containing " (prehyd/pre) * grad(log(pre/prehyd)) ".
  !   This way of writing avoids the quasi cancellation of terms
  !   which have the same magnitude.

  ! * First get "grad[gz]" on half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PHIHL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PHIHM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Calculation of [ grad(Phi) + (prehyd/pre) RT grad(log(prehyd)) ]
  !   at full levels (cf. what is done in GPGRGEO to compute "grad(Phi)"
  !   at full levels, but replacing (alphl,alphm) by (alphpll,alphplm)):

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
       & +PRNHPPI(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTL(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*PRT(JROF,JLEV))
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & +PRNHPPI(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTM(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*PRT(JROF,JLEV))
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
       & -PRNHPPI(JROF,JLEV)*&
       & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT(JROF,JLEV)*PQCHAL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & -PRNHPPI(JROF,JLEV)*&
       & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT(JROF,JLEV)*PQCHAM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Calculation of the additional anhydrostatic contributions at full levels:

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
       & + (ZDPRESDPREHYD(JROF,JLEV)-1.0_JPRB)*PHIFL(JROF,JLEV) &
       & + PRT(JROF,JLEV)*PQCHAL(JROF,JLEV) &
       & + PRT(JROF,JLEV)*(1.0_JPRB-PRNHPPI(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
       & *PREL(JROF)
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & + (ZDPRESDPREHYD(JROF,JLEV)-1.0_JPRB)*PHIFM(JROF,JLEV) &
       & + PRT(JROF,JLEV)*PQCHAM(JROF,JLEV) &
       & + PRT(JROF,JLEV)*(1.0_JPRB-PRNHPPI(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
       & *PREM(JROF)
    ENDDO
  ENDDO

ELSEIF(LLRWSDLR) THEN

  ! * The pressure gradient term calculation requires some
  !   calculations on half levels.
  !   The specific treatment done for the case 
  !   ((.NOT.LVERTFE).AND.(.NOT.LLRWSDLR)), which exhibit hydrostatic
  !   contributions and anhydrostatic departures, is not retained here
  !   because additional metric terms make no longer convenient
  !   this discretisation. The discretisation done here is the
  !   simplest one, close to the one done for VFE+.NOT.LLRWSDLR.

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZFAC=PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF)
      PSGRTL(JROF,JLEV)=ZFAC*ZDPRESDPREHYD(JROF,JLEV)*PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PLNNHPREFL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=ZFAC*ZDPRESDPREHYD(JROF,JLEV)*PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PLNNHPREFM(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHEE_GRP',1,ZHOOK_HANDLE)
END SUBROUTINE GNHEE_GRP
