!OCL  NOEVAL
SUBROUTINE GPGRPAD( &
 ! --- INPUT IN TL -----------------------------------------------------------
 & KPROMA, &
 & KSTART,KPROF,KFLEV, &
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER, &
 & PHIHL,PHIHM,PHIFL,PHIFM, &
 ! --- OUTPUT IN TL ----------------------------------------------------------
 & PSGRTL,PSGRTM, &
 ! --- INPUT-TRAJECTORY ------------------------------------------------------
 & PRT5,PRT5L,PRT5M,PRE5L,PRE5M,PXYB5,PXYBDER5, &
 & PHIF5L,PHIF5M &
 & )  

!**** *GPGRPAD* - Computation of the pressure gradient force term used in the
!                 RHS of the horizontal wind equation (hydrostatic model).
!                 This term is computed at full levels.
!                 Adjoint code.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GPGRPAD(...)

!        Explicit arguments :
!        --------------------
!         * INPUT IN TL:
!           KPROMA      : horizontal dimension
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
!           PHIHL       : zonal component of "grad[gz]" at half levels
!           PHIHM       : merid component of "grad[gz]" at half levels
!           PHIFL       : zonal component of "grad[gz]" at full levels
!           PHIFM       : merid component of "grad[gz]" at full levels

!         * OUTPUT IN TL:
!           PSGRTL      : zonal comp. of pressure gradient force
!           PSGRTM      : merid comp. of pressure gradient force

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
!      K. Yessad (Dec 2008): remove dummy CDLOCK
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!      K. Yessad (Feb 2018): remove deep-layer formulations.
!      K. Yessad (Feb 2018): remove "NYC-NH" commented lines.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMCVER   , ONLY : LVERTFE
USE INTDYN_MOD, ONLY : YYTXYB   ,YYTXYBT  ,YYTXYBDER,YYTXYBDERT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PREM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXYBDER(KPROMA,KFLEV,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIFL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHIFM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5L(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5M(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5L(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5M(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB5(KPROMA,KFLEV,YYTXYBT%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER5(KPROMA,KFLEV,YYTXYBDERT%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF5L(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF5M(KPROMA,KFLEV)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLNPREFL(KPROMA,KFLEV),ZLNPREFM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZLNPREF5L(KPROMA,KFLEV),ZLNPREF5M(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRPAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       2.    INITIAL SET TO ZERO.
!              --------------------

ZLNPREFL(KSTART:KPROF,1:KFLEV)=0.0_JPRB
ZLNPREFM(KSTART:KPROF,1:KFLEV)=0.0_JPRB
ZLNPREF5L(KSTART:KPROF,1:KFLEV)=0.0_JPRB
ZLNPREF5M(KSTART:KPROF,1:KFLEV)=0.0_JPRB

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE PRESSURE GRADIENT TERM.
!              ------------------------------------------

! * SOME TRAJECTORY PRE-CALCULATIONS:

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZLNPREF5L(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PRE5L(JROF)
    ZLNPREF5M(JROF,JLEV)=PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*PRE5M(JROF)
  ENDDO
ENDDO

! * WE NOW COMPUTE THE PRESSURE GRADIENT TERM:

IF (LVERTFE) THEN

  ! * The pressure gradient term is directly computed at full levels in
  !   this case and no quantity at half layers is computed.

  ! * First transfer
  !   " grad[gz] + RT [grad (log(prehyd))] "
  !   in (PSGRTL,PSGRTM).
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ! zonal
      PHIFL(JROF,JLEV)=PHIFL(JROF,JLEV)+PSGRTL(JROF,JLEV)
      ZLNPREFL(JROF,JLEV)=ZLNPREFL(JROF,JLEV)+PRT5(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PRT(JROF,JLEV)=PRT(JROF,JLEV)+ZLNPREF5L(JROF,JLEV)*PSGRTL(JROF,JLEV)
      ! meridian
      PHIFM(JROF,JLEV)=PHIFM(JROF,JLEV)+PSGRTM(JROF,JLEV)
      ZLNPREFM(JROF,JLEV)=ZLNPREFM(JROF,JLEV)+PRT5(JROF,JLEV)*PSGRTM(JROF,JLEV)
      PRT(JROF,JLEV)=PRT(JROF,JLEV)+ZLNPREF5M(JROF,JLEV)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO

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

  ! * Calculation of [ grad(Phi) + (prehyd/pre) RT grad(log(prehyd)) ]
  !   at full levels (cf. what is done in GPGRGEO to compute "grad(Phi)"
  !   at full levels, but replacing (alphl,alphm) by (alphpll,alphplm)):

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ! zonal
      PXYB(JROF,JLEV,YYTXYB%M_ALPH)=PXYB(JROF,JLEV,YYTXYB%M_ALPH)&
       & +PRT5L(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)=PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)&
       & +PRT5(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PRTL(JROF,JLEV)=PRTL(JROF,JLEV)&
       & +PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PSGRTL(JROF,JLEV)
      PRT(JROF,JLEV)=PRT(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLL)*PSGRTL(JROF,JLEV)
      ! meridian
      PXYB(JROF,JLEV,YYTXYB%M_ALPH)=PXYB(JROF,JLEV,YYTXYB%M_ALPH)&
       & +PRT5M(JROF,JLEV)*PSGRTM(JROF,JLEV)
      PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)=PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)&
       & +PRT5(JROF,JLEV)*PSGRTM(JROF,JLEV)
      PRTM(JROF,JLEV)=PRTM(JROF,JLEV)&
       & +PXYB5(JROF,JLEV,YYTXYBT%M_ALPH)*PSGRTM(JROF,JLEV)
      PRT(JROF,JLEV)=PRT(JROF,JLEV)&
       & +PXYBDER5(JROF,JLEV,YYTXYBDERT%M_ALPHPLM)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * First get "grad[gz]" on half levels.
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PHIHL(JROF,JLEV)=PHIHL(JROF,JLEV)+PSGRTL(JROF,JLEV)
      PHIHM(JROF,JLEV)=PHIHM(JROF,JLEV)+PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

! * SOME NON-TRAJECTORY PRE-CALCULATIONS:

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ! zonal
    PREL(JROF)=PREL(JROF)+PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*ZLNPREFL(JROF,JLEV)
    PXYB(JROF,JLEV,YYTXYB%M_RTGR)=PXYB(JROF,JLEV,YYTXYB%M_RTGR)+PRE5L(JROF)*ZLNPREFL(JROF,JLEV)
    ! meridian
    PREM(JROF)=PREM(JROF)+PXYB5(JROF,JLEV,YYTXYBT%M_RTGR)*ZLNPREFM(JROF,JLEV)
    PXYB(JROF,JLEV,YYTXYB%M_RTGR)=PXYB(JROF,JLEV,YYTXYB%M_RTGR)+PRE5M(JROF)*ZLNPREFM(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       0.    FINAL SET TO ZERO.
!              ------------------

PSGRTL(KSTART:KPROF,1:KFLEV)=0.0_JPRB
PSGRTM(KSTART:KPROF,1:KFLEV)=0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRPAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRPAD
