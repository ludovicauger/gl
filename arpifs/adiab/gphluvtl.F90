SUBROUTINE GPHLUVTL(KPROMA,KSTART,KPROF,PU5,PV5,PWW5,PU,PV,PUVH)

!**** *GPHLUVTL* - wind components calculation in half-levels (tangent linear)

!     Purpose.
!     --------
!           Compute wind components in half-levels
!           in tangent linear model

!**   Interface.
!     ----------
!        *CALL* *GPHLUVTL()

!        Explicit arguments :
!        --------------------

!         See GPHLUV for comments.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store also the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Charron,  CNRM/GMAP - visiteur

! Modifications
! -------------
!   Original : September 1998
!   Modified 02-07-02 by C. Fischer : remove computation of trajectory
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   08-Jun-2004 J. Masek   NH cleaning (LVSLWBC)
!   21-Mar-2006 K. Yessad  debugging, rewrite according to the direct code.
!   07-Mar-2007 K. Yessad  Remove LVERAVE_HLUV.
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
! End Modifications
!---------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE INTDYN_MOD,ONLY : YYTHW

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU5(KPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV5(KPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW5(KPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUVH(KPROMA,0:YRDIMV%NFLEVG,YYTHW%NDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV
REAL(KIND=JPRB) :: ZWW

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUVTL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

!*    1. General case:

DO JLEV=1, NFLEVG - 1
  DO JROF=KSTART,KPROF
    ZWW=PUVH(JROF,JLEV,YYTHW%M_WWI)
    PUVH(JROF,JLEV,YYTHW%M_UH) = PWW5(JROF,JLEV)*PU(JROF,JLEV)+&
     & (1.0_JPRB-PWW5(JROF,JLEV))*PU(JROF,JLEV+1)&
     & +(PU5(JROF,JLEV)-PU5(JROF,JLEV+1))*ZWW
    PUVH(JROF,JLEV,YYTHW%M_VH) = PWW5(JROF,JLEV)*PV(JROF,JLEV)+&
     & (1.0_JPRB-PWW5(JROF,JLEV))*PV(JROF,JLEV+1)&
     & +(PV5(JROF,JLEV)-PV5(JROF,JLEV+1))*ZWW
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*    2. Top.

PUVH(KSTART:KPROF,0,YYTHW%M_UH) = PU(KSTART:KPROF,1)
PUVH(KSTART:KPROF,0,YYTHW%M_VH) = PV(KSTART:KPROF,1)

!     ------------------------------------------------------------------

!*    3. Surface.

PUVH(KSTART:KPROF,NFLEVG,YYTHW%M_UH) = PU(KSTART:KPROF,NFLEVG)
PUVH(KSTART:KPROF,NFLEVG,YYTHW%M_VH) = PV(KSTART:KPROF,NFLEVG)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPHLUVTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPHLUVTL
