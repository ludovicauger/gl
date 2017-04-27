!OCL  NOEVAL
SUBROUTINE GPGRP(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY, LDVERCOR,&
 & KPROMA,KPROMVC,KPROMNH,KSTART,KPROF,KFLEV,&
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER,&
 & PDELNHPRE,PLNNHPREFL,PLNNHPREFM,&
 & PRNHPPI,PQCHAL,PQCHAM,&
 & PHIHL,PHIHM,PHIFL,PHIFM,&
 & PVCTSF,PVCMUSF,PVCMUSFL,PVCMUSFM,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PSGRTL,PSGRTM,&
 ! --- OPTIONAL --------------------------------------------------------------
 & LDRWSDLR,PRDLR)

!**** *GPGRP* - Computation of the pressure gradient force term used in the
!               RHS of the horizontal wind equation in both NH and
!               hydrostatic models.
!               This term is computed at full levels.

!     Purpose.
!     --------

!     1/ Thin layer equations:

!        The pressure gradient force term writes:
!        * for hydrostatic model:
!          - grad[gz] - RT grad[log(prehyds)]
!        * for NH model:
!          - (d pre/d prehyd) grad[gz] - RT grad[pre]/pre

!     2/ Deep layer equations according to (White & Bromley, 1995).

!        Some additional terms containing "mu" and "grad[mu]" appear.
!        This option is available in the hydrostatic model only.

!     3/ Deep layer equations according to (Wood and Staniforth, 2003)
!        for NH model (LRWSDLR=T).
!        The pressure gradient force term writes:
!          - (r**2/a**2) (d pre/d presim) grad[Gr] - RT grad[pre]/pre
!        In this case quantities based on hydrostatic pressure now contain
!         quantities based on "presim",
!         with d(presim)/d(prehyd)=(r**2/a**2)*(G/g).

!     4/ This new simplified version of GPGRP treats both NH and hydrostatic
!        models.
         
!**   Interface.
!     ----------
!        *CALL* *GPGRP(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDVERCOR    : .T./.F.: thin layer hypothesis relaxed/applied
!           KPROMA      : horizontal dimension
!           KPROMVC     : hor. dimension for arrays used only if "lvercor=T"
!           KPROMNH     : hor. dimension for arrays used only if "lnhdyn=T"
!           KSTART      : start of work
!           KPROF       : working length
!           KFLEV       : number of levels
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
!           PVCTSF      : reference temperature "Ts" and its derivatives at full levels
!           PVCMUSF     : "mu_s" at full levels
!           PVCMUSFL    : zonal component of "grad mu_s", at full levels
!           PVCMUSFM    : meridian component of "grad mu_s", at full levels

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
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!      Florence Rabier
!      Original : 91-11-01

!     Modifications.
!     --------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   K.Yessad         Dec-2004 Complete rewriting.
!   J. Vivoda and K. Yessad (Oct 2007): VFE in NH model
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   N. Wedi (Nov 2011) : cleaning
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCT0       , ONLY : LNHDYN
USE YOMCST       , ONLY : RD
USE YOMCVER      , ONLY : LVERTFE, LVFE_INTB
USE PAR_RDLR     , ONLY : JP_RSAF, JP_DIMR 
USE INTDYN_MOD   , ONLY : YYTXYB, YYTXYBDER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER(KPROMA,KFLEV,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELNHPRE(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFL(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFM(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSF(KPROMVC,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSF(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFL(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFM(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(KPROMA,KFLEV) 
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LDRWSDLR
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PRDLR(KPROMA,0:KFLEV,JP_DIMR)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGPHL(KPROMA,0:KFLEV),ZGPHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZINL(KPROMA,KFLEV),ZINM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZIN2(KPROMA,0:KFLEV+1)
REAL(KIND=JPRB) :: ZDPRESDPREHYD(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZLNPREFL(KPROMA,KFLEV),ZLNPREFM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZRNHPPI(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF, IFI, IFIL, IFIM
LOGICAL :: LLRWSDLR

REAL(KIND=JPRB) :: ZVCRDMUSTSF, ZVCRDMUSTSFL, ZVCRDMUSTSFM
REAL(KIND=JPRB) :: ZFAC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (PRESENT(LDRWSDLR)) THEN
  LLRWSDLR=LDRWSDLR
ELSE
  LLRWSDLR=.FALSE.
ENDIF
IF (LLRWSDLR.AND.(.NOT.PRESENT(PRDLR))) THEN
  CALL ABOR1('GPGRP: if LRWSDLR=T, PRDLR should be present')
ENDIF

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE PRESSURE GRADIENT TERM.
!              ------------------------------------------

! * SOME PRE-CALCULATIONS:

IFI=1  ! index for field itself
IFIL=2 ! index for zonal derivative
IFIM=3 ! index for meridian derivative

IF (LNHDYN) THEN

  ! * Calculation of "d pre / d prehyd" at full levels (LRWSDLR=F)
  !   or "d pre / d presim" at full levels (LRWSDLR=T):
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZDPRESDPREHYD(JROF,JLEV)=PDELNHPRE(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RDELP)
    ENDDO
  ENDDO

  ! * Calculation of "[grad pre]/pre" at full levels:
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZLNPREFL(JROF,JLEV)=PLNNHPREFL(JROF,JLEV)
      ZLNPREFM(JROF,JLEV)=PLNNHPREFM(JROF,JLEV)
      ZRNHPPI(JROF,JLEV)=PRNHPPI(JROF,JLEV)
    ENDDO
  ENDDO

ELSE
  ! * In this case:
  !   "d pre / d prehyd" is equal to 1.
  !   "[grad pre]/pre" is replaced by "grad (log(prehyd))".
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZDPRESDPREHYD(JROF,JLEV)=1.0_JPRB
      ZLNPREFL(JROF,JLEV)=PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREL(JROF)
      ZLNPREFM(JROF,JLEV)=PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREM(JROF)
      ZRNHPPI(JROF,JLEV)=1.0_JPRB
    ENDDO
  ENDDO
ENDIF

! * WE NOW COMPUTE THE PRESSURE GRADIENT TERM:

IF (LVERTFE.AND.(.NOT.LLRWSDLR)) THEN

  ! * The pressure gradient term is directly computed at full levels in
  !   this case and no quantity at half layers is computed.

  ! * First transfer
  !   " grad[gz] + RT [grad (log(prehyd))] " (hyd)
  !   or
  !   " (d pre/d prehyd) grad[gz] + RT [grad pre]/pre " (NH)
  !   in (PSGRTL,PSGRTM).
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=ZDPRESDPREHYD(JROF,JLEV)*PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREFL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=ZDPRESDPREHYD(JROF,JLEV)*PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREFM(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LDVERCOR.AND.(.NOT.LNHDYN)) THEN
    ! * Compute the increment containing "mu" and "grad mu"
    !   and add it to (PSGRTL,PSGRTM).
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV,IFI)*PVCMUSF(JROF,JLEV)
        ZVCRDMUSTSFL=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFL(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIL))
        ZVCRDMUSTSFM=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFM(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIM))
        ZINL(JROF,JLEV)=(PXYB(JROF,JLEV,YYTXYB%M_LNPR)*ZVCRDMUSTSFL&
         & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*ZVCRDMUSTSF)*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
        ZINM(JROF,JLEV)=(PXYB(JROF,JLEV,YYTXYB%M_LNPR)*ZVCRDMUSTSFM&
         & +PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*ZVCRDMUSTSF)*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
    IF( LVFE_INTB )THEN
      DO JROF=KSTART,KPROF
        ZIN2(JROF,0)=0.0_JPRB
        ZIN2(JROF,1:KFLEV)=ZINL(JROF,1:KFLEV)
        ZIN2(JROF,KFLEV+1)=0.0_JPRB
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV+2,KFLEV+1,YDGEOMETRY%YRVFE%RINTBF11,ZIN2,ZGPHL,1)
      DO JROF=KSTART,KPROF
        ZIN2(JROF,0)=0.0_JPRB
        ZIN2(JROF,1:KFLEV)=ZINM(JROF,1:KFLEV)
        ZIN2(JROF,KFLEV+1)=0.0_JPRB
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV+2,KFLEV+1,YDGEOMETRY%YRVFE%RINTBF11,ZIN2,ZGPHM,1)
    ELSE
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINL,ZGPHL,1)
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,KFLEV+1,YDGEOMETRY%YRVFE%RINTE,ZINM,ZGPHM,1)
    ENDIF
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)+ZGPHL(JROF,JLEV-1)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)+ZGPHM(JROF,JLEV-1)
      ENDDO
    ENDDO

    ! * Add "- mu Rd Ts [grad prehyd] / prehyd" to (PSGRTL,PSGRTM).
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV,IFI)*PVCMUSF(JROF,JLEV)
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV) &
         & -ZVCRDMUSTSF*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREL(JROF)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV) &
         & -ZVCRDMUSTSF*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREM(JROF)
      ENDDO
    ENDDO

  ENDIF

ELSEIF((.NOT.LVERTFE).AND.(.NOT.LLRWSDLR)) THEN

  ! * The pressure gradient term calculation requires some
  !   calculations on half levels.

  ! * In the hydrostatic model, an accurate way to code this
  !   is to exhibit the quantity "grad alpha + log prehyd"
  !   which is simpler to compute than the separate terms
  !   "grad alpha" and "log prehyd"
  !   (some quantities cancel each other).
  !   One starts from half level "grad(Phi)" and write:
  !   [grad(Phi) + RT grad(log(prehyd))]_l
  !   = [grad(Phi)]_lbar
  !   + [alpha]_l [grad(RT)]_l
  !   + [RT]_l [grad(alpha + log(prehyd))]_l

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
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=PHIHL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PHIHM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Calculation of [ grad(Phi) + (prehyd/pre) RT grad(log(prehyd)) ]
  !   at full levels (cf. what is done in GPGRGEO to compute "grad(Phi)"
  !   at full levels, but replacing (alphl,alphm) by (alphpll,alphplm)):

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
       & +ZRNHPPI(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTL(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*PRT(JROF,JLEV))
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & +ZRNHPPI(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTM(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*PRT(JROF,JLEV))
    ENDDO
  ENDDO

  IF (LNHDYN) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
         & -ZRNHPPI(JROF,JLEV)*&
         & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT(JROF,JLEV)*PQCHAL(JROF,JLEV)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
         & -ZRNHPPI(JROF,JLEV)*&
         & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT(JROF,JLEV)*PQCHAM(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! * Calculation of the additional anhydrostatic contributions
  !   at full levels:

  IF (LNHDYN) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
         & + (ZDPRESDPREHYD(JROF,JLEV)-1.0_JPRB)*PHIFL(JROF,JLEV) &
         & + PRT(JROF,JLEV)*PQCHAL(JROF,JLEV) &
         & + PRT(JROF,JLEV)*(1.0_JPRB-ZRNHPPI(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
         & *PREL(JROF)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
         & + (ZDPRESDPREHYD(JROF,JLEV)-1.0_JPRB)*PHIFM(JROF,JLEV) &
         & + PRT(JROF,JLEV)*PQCHAM(JROF,JLEV) &
         & + PRT(JROF,JLEV)*(1.0_JPRB-ZRNHPPI(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
         & *PREM(JROF)
      ENDDO
    ENDDO

  ENDIF

  IF (LDVERCOR.AND.(.NOT.LNHDYN)) THEN

    ! * Get the increments containing "mu" and "grad mu":

    ! * Increment containing "mu" and "grad mu" in the
    !   term containing the total geopotential.
    DO JROF=KSTART,KPROF
      ZGPHL(JROF,KFLEV)=0.0_JPRB
      ZGPHM(JROF,KFLEV)=0.0_JPRB
    ENDDO
    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV,IFI)*PVCMUSF(JROF,JLEV)
        ZVCRDMUSTSFL=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFL(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIL))  
        ZVCRDMUSTSFM=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFM(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIM))  
        ZGPHL(JROF,JLEV-1)=ZGPHL(JROF,JLEV)&
         & +PXYB(JROF,JLEV,YYTXYB%M_LNPR)*ZVCRDMUSTSFL+PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRL)*ZVCRDMUSTSF
        ZGPHM(JROF,JLEV-1)=ZGPHM(JROF,JLEV)&
         & +PXYB(JROF,JLEV,YYTXYB%M_LNPR)*ZVCRDMUSTSFM+PXYBDER(JROF,JLEV,YYTXYBDER%M_LNPRM)*ZVCRDMUSTSF
      ENDDO
    ENDDO

    ! * Add this increment:
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)+ZGPHL(JROF,JLEV)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)+ZGPHM(JROF,JLEV)
      ENDDO
    ENDDO

    ! * Term "-mu Rd Ts [grad (log(prehyd))]" and residual
    !   "mu" and "grad mu" incremental term:
    !   "alpha" and "grad alpha + log prehyd" terms contributions.

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV,IFI)*PVCMUSF(JROF,JLEV)
        ZVCRDMUSTSFL=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFL(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIL))  
        ZVCRDMUSTSFM=RD*(&
         & PVCTSF(JROF,JLEV,IFI)*PVCMUSFM(JROF,JLEV) &
         & +PVCMUSF(JROF,JLEV)*PVCTSF(JROF,JLEV,IFIM))  
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
         & +PXYB(JROF,JLEV,YYTXYB%M_ALPH)*ZVCRDMUSTSFL&
         & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*ZVCRDMUSTSF  
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
         & +PXYB(JROF,JLEV,YYTXYB%M_ALPH)*ZVCRDMUSTSFM&
         & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*ZVCRDMUSTSF  
      ENDDO
    ENDDO

  ENDIF

ELSEIF(LLRWSDLR) THEN

  ! * The pressure gradient term calculation requires some
  !   calculations on half levels.
  !   The specific treatment done for the case 
  !   ((.NOT.LVERTFE).AND.(.NOT.LLRWSDLR)), which exhibit hydrostatic
  !   contributions and anhydrostatic departures, is not retained here
  !   because additional metric terms make no longer convenient
  !   this discretisation. The discretisation done here is the
  !   simplest one, close to the one done for VFE+.NOT.LLRWSDLR.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZFAC=PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF)
      PSGRTL(JROF,JLEV)=ZFAC*ZDPRESDPREHYD(JROF,JLEV)*PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREFL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=ZFAC*ZDPRESDPREHYD(JROF,JLEV)*PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREFM(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRP',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRP
