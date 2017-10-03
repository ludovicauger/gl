!OCL  NOEVAL
SUBROUTINE GPGRP(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,LDVERCOR,KST,KEND,&
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER,&
 & PHIHL,PHIHM,PHIFL,PHIFM,&
 & PVCTSF,PVCMUSF,PVCMUSFL,PVCMUSFM,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PSGRTL,PSGRTM)

!**** *GPGRP* - Computation of the pressure gradient force term used in the
!               RHS of the horizontal wind equation in hydrostatic model.
!               This term is computed at full levels.

!     Purpose.
!     --------

!     1/ Thin layer equations:
!        The pressure gradient force term writes:
!          - grad[gz] - RT grad[log(prehyds)]

!     2/ Deep layer equations according to (White & Bromley, 1995).
!        Some additional terms containing "mu" and "grad[mu]" appear.
!        This option is available in the hydrostatic model only.

!**   Interface.
!     ----------
!        *CALL* *GPGRP(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           LDVERCOR    : .T./.F.: thin layer hypothesis relaxed/applied
!           KST         : start of work
!           KEND        : working length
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
!           PVCTSF      : reference temperature "Ts" and its derivatives at full levels
!           PVCMUSF     : "mu_s" at full levels
!           PVCMUSFL    : zonal component of "grad mu_s", at full levels
!           PVCMUSFM    : meridian component of "grad mu_s", at full levels

!         * OUTPUT:
!           PSGRTL      : zonal comp. of pressure (semi-reduced) gradient force
!           PSGRTM      : merid comp. of pressure (semi-reduced) gradient force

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
!   J. Vivoda and K. Yessad (Oct 2007): VFE in NH model
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   N. Wedi (Nov 2011) : cleaning
!   K. Yessad (Mar 2017): move NHEE code in new GNHEE_GRP.
!   J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCST       , ONLY : RD
USE YOMCVER      , ONLY : LVERTFE
USE INTDYN_MOD   , ONLY : YYTXYB, YYTXYBDER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDVERCOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCTSF(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSF(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFL(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCMUSFM(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGPHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGPHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZINL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZINM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG+1)

INTEGER(KIND=JPIM) :: JLEV, JROF, IFI, IFIL, IFIM

REAL(KIND=JPRB) :: ZVCRDMUSTSF, ZVCRDMUSTSFL, ZVCRDMUSTSFM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!!! #include "abor1.intfb.h"
#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NPROMA=>YDGEOMETRY%YRDIM%NPROMA,NPROMVC=>YDGEOMETRY%YRDIM%NPROMVC)


!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE PRESSURE GRADIENT TERM.
!              ------------------------------------------

! * SOME PRE-CALCULATIONS:

IFI=1  ! index for field itself
IFIL=2 ! index for zonal derivative
IFIM=3 ! index for meridian derivative

! * WE NOW COMPUTE THE PRESSURE GRADIENT TERM:

IF (LVERTFE) THEN

  ! * The pressure gradient term is directly computed at full levels in
  !   this case and no quantity at half layers is computed.

  ! * First transfer " grad[gz] + RT [grad (log(prehyd))] " in (PSGRTL,PSGRTM).
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREL(JROF)
      PSGRTM(JROF,JLEV)=PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREM(JROF)
    ENDDO
  ENDDO

  IF (LDVERCOR) THEN
    ! * Compute the increment containing "mu" and "grad mu"
    !   and add it to (PSGRTL,PSGRTM).
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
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

    ZINL(KST:KEND,0)=0.0_JPRB
    ZINL(KST:KEND,NFLEVG+1)=0.0_JPRB
    ZINM(KST:KEND,0)=0.0_JPRB
    ZINM(KST:KEND,NFLEVG+1)=0.0_JPRB
    CALL VERDISINT(YDGEOMETRY%YRVFE,'IBOT','11',NPROMA,KST,KEND,NFLEVG,ZINL,ZGPHL)
    CALL VERDISINT(YDGEOMETRY%YRVFE,'IBOT','11',NPROMA,KST,KEND,NFLEVG,ZINM,ZGPHM)

    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)+ZGPHL(JROF,JLEV-1)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)+ZGPHM(JROF,JLEV-1)
      ENDDO
    ENDDO

    ! * Add "- mu Rd Ts [grad prehyd] / prehyd" to (PSGRTL,PSGRTM).
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZVCRDMUSTSF=RD*PVCTSF(JROF,JLEV,IFI)*PVCMUSF(JROF,JLEV)
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV) &
         & -ZVCRDMUSTSF*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREL(JROF)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV) &
         & -ZVCRDMUSTSF*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREM(JROF)
      ENDDO
    ENDDO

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

  ! * First get "grad[gz]" on half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PHIHL(JROF,JLEV)
      PSGRTM(JROF,JLEV)=PHIHM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Calculation of [ grad(Phi) + RT grad(log(prehyd)) ]
  !   at full levels (cf. what is done in GPGRGEO to compute "grad(Phi)"
  !   at full levels, but replacing (alphl,alphm) by (alphpll,alphplm)):

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)&
       & +(PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTL(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*PRT(JROF,JLEV))
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)&
       & +(PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTM(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*PRT(JROF,JLEV))
    ENDDO
  ENDDO

  IF (LDVERCOR) THEN

    ! * Get the increments containing "mu" and "grad mu":

    ! * Increment containing "mu" and "grad mu" in the
    !   term containing the total geopotential.
    DO JROF=KST,KEND
      ZGPHL(JROF,NFLEVG)=0.0_JPRB
      ZGPHM(JROF,NFLEVG)=0.0_JPRB
    ENDDO
    DO JLEV=NFLEVG,2,-1
      DO JROF=KST,KEND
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
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)+ZGPHL(JROF,JLEV)
        PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)+ZGPHM(JROF,JLEV)
      ENDDO
    ENDDO

    ! * Term "-mu Rd Ts [grad (log(prehyd))]" and residual
    !   "mu" and "grad mu" incremental term:
    !   "alpha" and "grad alpha + log prehyd" terms contributions.

    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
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

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPGRP',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRP
