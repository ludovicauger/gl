!OCL  NOEVAL
SUBROUTINE GPGRPTL( &
 ! --- INPUT -----------------------------------------------------------------
 & LDVERCOR,KPROMA, &
 !NYC-VC & KPROMVC, &
 & KPROMNH,KSTART,KPROF,KFLEV, &
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER, &
 !NYC-NH & PDELNHPRE,PLNNHPREFL,PLNNHPREFM, &
 !NYC-NH & PRNHPPI,PQCHAL,PQCHAM, &
 & PHIHL,PHIHM,PHIFL,PHIFM, &
 !NYC-VC & PVCTSF,PVCMUSF,PVCMUSFL,PVCMUSFM, &
 ! --- OUTPUT ----------------------------------------------------------------
 & PSGRTL,PSGRTM, &
 !NYC-NH & PSGRTSL,PSGRTSM, &
 ! --- INPUT-TRAJECTORY ------------------------------------------------------
 & PRT5,PRT5L,PRT5M,PRE5L,PRE5M,PXYB5,PXYBDER5, &
 !NYC-NH & PDELNHPRE5,PLNNHPREF5L,PLNNHPREF5M,PRNHPPI5,PQCHA5L,PQCHA5M, &
 & PHIF5L,PHIF5M &
 & )  

!**** *GPGRPTL* - Computation of the pressure gradient force term used in the
!               RHS of the horizontal wind equation in both NH and
!               hydrostatic models.
!               This term is computed at full levels.
!               Tangent linear code.

!               The NH code is not yet completed and is currently commented with !NYC-NH.
!               The LVERCOR code is not yet completed and is currently commented with !NYC-VC.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GPGRPTL(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDVERCOR    : .T./.F.: thin layer hypothesis relaxed/applied
!           KPROMA      : horizontal dimension
!           KPROMVC     : hor. dimension for arrays used only if "lvercor=T" (NYC-VC)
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
!           PDELNHPRE   : [Delta pre] at full levels (NYC-NH)
!           PLNNHPREFL  : zonal component of "[grad pre]/pre" at full levels (NYC-NH)
!           PLNNHPREFM  : merid component of "[grad pre]/pre" at full levels (NYC-NH)
!           PRNHPPI     : (prehyd/pre) at full levels (NYC-NH)
!           PQCHAL      : zonal comp of "grad (log(pre/prehyd))" at full levels (NYC-NH)
!           PQCHAM      : merid comp of "grad (log(pre/prehyd))" at full levels (NYC-NH)
!           PHIHL       : zonal component of "grad[gz]" at half levels
!           PHIHM       : merid component of "grad[gz]" at half levels
!           PHIFL       : zonal component of "grad[gz]" at full levels
!           PHIFM       : merid component of "grad[gz]" at full levels
!           PVCTSF      : reference temperature "Ts" and its derivatives at full levels (NYC-VC)
!           PVCMUSF     : "mu_s" at full levels (NYC-VC)
!           PVCMUSFL    : zonal component of "grad mu_s", at full levels (NYC-VC)
!           PVCMUSFM    : meridian component of "grad mu_s", at full levels (NYC-VC)

!         * OUTPUT:
!           PSGRTL      : zonal comp. of pressure (semi-reduced) gradient force
!           PSGRTM      : merid comp. of pressure (semi-reduced) gradient force
!           PSGRTSL     : zonal comp. of surf pressure (semi-reduc) grad force (NYC-NH)
!           PSGRTSM     : merid comp. of surf pressure (semi-reduc) grad force (NYC-NH)

!         * INPUT-TRAJECTORY:
!           P[X]5,P[X]5L,P[X]5M: cf. P[X],P[X]L,P[X]M.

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
!      Modified : 02-07-09 by C. Fischer: remove PSGRT5L, PSGRT5M.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad   Mar-2006 Complete rewriting according to the new GPGRP.
!      K. Yessad (Dec 2008): remove dummy CDLOCK
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMCT0    , ONLY : LNHDYN
USE YOMCVER   , ONLY : LVERTFE
USE INTDYN_MOD, ONLY : YYTXYB   ,YYTXYBT  ,YYTXYBDER,YYTXYBDERT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
!NYC-VC INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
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
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELNHPRE(KPROMNH,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFL(KPROMNH,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREFM(KPROMNH,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI(KPROMNH,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(KPROMNH,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFM(KPROMA,KFLEV) 
!NYC-VC REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSF(KPROMVC,KFLEV,3) 
!NYC-VC REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSF(KPROMVC,KFLEV) 
!NYC-VC REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFL(KPROMVC,KFLEV) 
!NYC-VC REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFM(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(KPROMA,KFLEV) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTSL(KPROMNH) 
!NYC-NH REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTSM(KPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5L(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5M(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5L(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5M(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB5(KPROMA,KFLEV,YYTXYBT%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER5(KPROMA,KFLEV,YYTXYBDERT%NDIM)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELNHPRE5(KPROMNH,KFLEV)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREF5L(KPROMNH,KFLEV)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNNHPREF5M(KPROMNH,KFLEV)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI5(KPROMA,KFLEV)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5L(KPROMNH,KFLEV)
!NYC-NH REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHA5M(KPROMNH,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF5L(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF5M(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!NYC-NH REAL(KIND=JPRB) :: ZDPRESDPREHYD(KPROMNH,KFLEV)
REAL(KIND=JPRB) :: ZLNPREFL(KPROMA,KFLEV),ZLNPREFM(KPROMA,KFLEV)
!NYC-NH REAL(KIND=JPRB) :: ZRNHPPI(KPROMNH,KFLEV)

REAL(KIND=JPRB) :: ZDPRESDPREHYD5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZLNPREF5L(KPROMA,KFLEV),ZLNPREF5M(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZRNHPPI5(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRPTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE PRESSURE GRADIENT TERM.
!              ------------------------------------------

! * SOME PRE-CALCULATIONS:

IF (LNHDYN) THEN
  !!! TL OF LNHDYN NOT YET CODED (following piece of code to be activated later)
  ! * Calculation of "d pre / d prehyd" and "[grad pre]/pre" at full levels:
  !NYC-NH DO JLEV=1,KFLEV
  !NYC-NH   DO JROF=KSTART,KPROF
  !NYC-NH     ZDPRESDPREHYD5(JROF,JLEV)=PDELNHPRE5(JROF,JLEV)*PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)
  !NYC-NH     ZLNPREF5L(JROF,JLEV)=PLNNHPREF5L(JROF,JLEV)
  !NYC-NH     ZLNPREF5M(JROF,JLEV)=PLNNHPREF5M(JROF,JLEV)
  !NYC-NH     ZRNHPPI5(JROF,JLEV)=PRNHPPI5(JROF,JLEV)
  !NYC-NH   ENDDO
  !NYC-NH ENDDO
  !NYC-NH DO JLEV=1,KFLEV
  !NYC-NH   DO JROF=KSTART,KPROF
  !NYC-NH     ZDPRESDPREHYD(JROF,JLEV)=PDELNHPRE5(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RDELP) &
  !NYC-NH      & +PDELNHPRE(JROF,JLEV)*PXYB5(JROF,JLEV,YYTXYBT%M_RDELP)
  !NYC-NH     ZLNPREFL(JROF,JLEV)=PLNNHPREFL(JROF,JLEV)
  !NYC-NH     ZLNPREFM(JROF,JLEV)=PLNNHPREFM(JROF,JLEV)
  !NYC-NH     ZRNHPPI(JROF,JLEV)=PRNHPPI(JROF,JLEV)
  !NYC-NH   ENDDO
  !NYC-NH ENDDO
ELSE
  ! * In this case:
  !   "d pre / d prehyd" is equal to 1.
  !   "[grad pre]/pre" is replaced by "grad (log(prehyd))".
  !   ZDPRESDPREHYD and ZRNHPPI are zero, they are not used
  !   in the hydrostatic code.
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZDPRESDPREHYD5(JROF,JLEV)=1.0_JPRB
      ZLNPREF5L(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PRE5L(JROF)
      ZLNPREF5M(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PRE5M(JROF)
      ZRNHPPI5(JROF,JLEV)=1.0_JPRB
    ENDDO
  ENDDO
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZLNPREFL(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PREL(JROF) &
       & +PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PRE5L(JROF)
      ZLNPREFM(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PREM(JROF) &
       & +PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PRE5M(JROF)
    ENDDO
  ENDDO
ENDIF

! * WE NOW COMPUTE THE PRESSURE GRADIENT TERM:

IF (LVERTFE) THEN

  ! * The pressure gradient term is directly computed at full levels in
  !   this case and no quantity at half layers is computed.

  ! * First transfer
  !   " grad[gz] + RT [grad (log(prehyd))] " (hyd)
  !   or
  !   " (d pre/d prehyd) grad[gz] + RT [grad pre]/pre " (NH)
  !   in (PSGRTL,PSGRTM).
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=ZDPRESDPREHYD5(JROF,JLEV)*PHIFL(JROF,JLEV) &
       & +PRT5(JROF,JLEV)*ZLNPREFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREF5L(JROF,JLEV)
      PSGRTM(JROF,JLEV)=ZDPRESDPREHYD5(JROF,JLEV)*PHIFM(JROF,JLEV) &
       & +PRT5(JROF,JLEV)*ZLNPREFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*ZLNPREF5M(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LNHDYN) THEN
    !!! TL OF LNHDYN NOT YET CODED (following piece of code to be activated later)
    !NYC-NH DO JLEV=1,KFLEV
    !NYC-NH   DO JROF=KSTART,KPROF
    !NYC-NH     PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV) &
    !NYC-NH      & +ZDPRESDPREHYD(JROF,JLEV)*PHIF5L(JROF,JLEV)
    !NYC-NH     PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV) &
    !NYC-NH      & +ZDPRESDPREHYD(JROF,JLEV)*PHIF5M(JROF,JLEV)
    !NYC-NH   ENDDO
    !NYC-NH ENDDO
  ENDIF

  IF (LDVERCOR.AND.(.NOT.LNHDYN)) THEN
    ! Case HYD + LVERCOR=T + LVERTFE=T: TL NOT CODED.
  ENDIF

ELSE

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
       & +ZRNHPPI5(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT5L(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*PRT5(JROF,JLEV)) &
       & +ZRNHPPI5(JROF,JLEV)*&
       & (PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRTL(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLL)*PRT(JROF,JLEV))
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & +ZRNHPPI5(JROF,JLEV)*&
       & (PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT5M(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*PRT5(JROF,JLEV)) &
       & +ZRNHPPI5(JROF,JLEV)*&
       & (PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRTM(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLM)*PRT(JROF,JLEV))
    ENDDO
  ENDDO

  IF (LNHDYN) THEN
    !!! TL OF LNHDYN NOT YET CODED (following piece of code to be activated later)
    !NYC-NH DO JLEV=1,KFLEV
    !NYC-NH   DO JROF=KSTART,KPROF
    !NYC-NH     PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
    !NYC-NH      & +ZRNHPPI(JROF,JLEV)*&
    !NYC-NH      & (PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5L(JROF,JLEV)&
    !NYC-NH      & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLL)*PRT5(JROF,JLEV)) &
    !NYC-NH      & -ZRNHPPI(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5(JROF,JLEV)*PQCHA5L(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT5(JROF,JLEV)*PQCHA5L(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT(JROF,JLEV)*PQCHA5L(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5(JROF,JLEV)*PQCHAL(JROF,JLEV)
    !NYC-NH     PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
    !NYC-NH      & +ZRNHPPI(JROF,JLEV)*&
    !NYC-NH      & (PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5M(JROF,JLEV)&
    !NYC-NH      & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLM)*PRT5(JROF,JLEV)) &
    !NYC-NH      & -ZRNHPPI(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5(JROF,JLEV)*PQCHA5M(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRT5(JROF,JLEV)*PQCHA5M(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT(JROF,JLEV)*PQCHA5M(JROF,JLEV)&
    !NYC-NH      & -ZRNHPPI5(JROF,JLEV)*&
    !NYC-NH      & PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PRT5(JROF,JLEV)*PQCHAM(JROF,JLEV)
    !NYC-NH   ENDDO
    !NYC-NH ENDDO
  ENDIF

  ! * Calculation of the additional anhydrostatic contributions
  !   at full levels:

  IF (LNHDYN) THEN

    !!! TL OF LNHDYN NOT YET CODED (following piece of code to be activated later)
    !NYC-NH DO JLEV=1,KFLEV
    !NYC-NH   DO JROF=KSTART,KPROF
    !NYC-NH     PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
    !NYC-NH      & + ZDPRESDPREHYD(JROF,JLEV)*PHIF5L(JROF,JLEV) &
    !NYC-NH      & + (ZDPRESDPREHYD5(JROF,JLEV)-1.0_JPRB)*PHIFL(JROF,JLEV) &
    !NYC-NH      & + PRT(JROF,JLEV)*PQCHA5L(JROF,JLEV) &
    !NYC-NH      & + PRT5(JROF,JLEV)*PQCHAL(JROF,JLEV) &
    !NYC-NH      & + PRT(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PRE5L(JROF) &
    !NYC-NH      & - PRT5(JROF,JLEV)*ZRNHPPI(JROF,JLEV)*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PRE5L(JROF) &
    !NYC-NH      & + PRT5(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
    !NYC-NH      & *PRE5L(JROF) &
    !NYC-NH      & + PRT5(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PREL(JROF)
    !NYC-NH     PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
    !NYC-NH      & + ZDPRESDPREHYD(JROF,JLEV)*PHIF5M(JROF,JLEV) &
    !NYC-NH      & + (ZDPRESDPREHYD5(JROF,JLEV)-1.0_JPRB)*PHIFM(JROF,JLEV) &
    !NYC-NH      & + PRT(JROF,JLEV)*PQCHA5M(JROF,JLEV) &
    !NYC-NH      & + PRT5(JROF,JLEV)*PQCHAM(JROF,JLEV) &
    !NYC-NH      & + PRT(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PRE5M(JROF)
    !NYC-NH      & - PRT5(JROF,JLEV)*ZRNHPPI(JROF,JLEV)*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PRE5M(JROF)
    !NYC-NH      & + PRT5(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB(JROF,JLEV,YYTXYB%M_RTGR) &
    !NYC-NH      & *PRE5M(JROF)
    !NYC-NH      & + PRT5(JROF,JLEV)*(1.0_JPRB-ZRNHPPI5(JROF,JLEV))*PXYB5(JROF,JLEV,YYTXYBT%M_RTGR) &
    !NYC-NH      & *PREM(JROF)
    !NYC-NH   ENDDO
    !NYC-NH ENDDO

  ENDIF

  IF (LDVERCOR.AND.(.NOT.LNHDYN)) THEN
    ! Case HYD + LVERCOR=T + LVERTFE=F: TL NOT CODED.
  ENDIF

ENDIF

! * In the NH model, PSGRT(L,M) at jlev=KFLEV is copied in PSGRTS(L,M).
IF (LNHDYN) THEN
  !!! TL OF LNHDYN NOT YET CODED (following piece of code to be activated later)
  !NYC-NH DO JROF=KSTART,KPROF
  !NYC-NH   PSGRTSL(JROF)=PSGRTL(JROF,KFLEV)
  !NYC-NH   PSGRTSM(JROF)=PSGRTM(JROF,KFLEV)
  !NYC-NH ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRPTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRPTL
