SUBROUTINE GPHLUVAD(YDDIMV,KPROMA,KSTART,KPROF,PU5,PV5,PWW5,PU,PV,PUVH)

!**** *GPHLUVAD* - wind components calculation in half-levels (adjoint)

!     Purpose.
!     --------
!           Compute wind components in half-levels
!           in adjoint model

!**   Interface.
!     ----------
!        *CALL* *GPHLUVAD()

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
!   Original : November 1998
!   Modified 02-07-02 by C. Fischer : remove computation of trajectory
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   08-Jun-2004 J. Masek   NH cleaning (LVSLWBC)
!   21-Mar-2006 K. Yessad  debugging, rewrite according to the TL code.
!   07-Mar-2007 K. Yessad  Remove LVERAVE_HLUV.
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE INTDYN_MOD,ONLY : YYTHW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU5(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV5(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW5(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUVH(KPROMA,0:YDDIMV%NFLEVG,YYTHW%NDIM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV
REAL(KIND=JPRB) :: Z13,Z23

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUVAD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!     ------------------------------------------------------------------

Z13=1.0_JPRB/3.0_JPRB
Z23=2.0_JPRB/3.0_JPRB

!     ------------------------------------------------------------------

!*    3. Surface.

DO JROF=KSTART,KPROF
  PV(JROF,NFLEVG)=PV(JROF,NFLEVG)+PUVH(JROF,NFLEVG,YYTHW%M_VH)
  PU(JROF,NFLEVG)=PU(JROF,NFLEVG)+PUVH(JROF,NFLEVG,YYTHW%M_UH)
ENDDO

!     ------------------------------------------------------------------

!*    2. Top.

DO JROF=KSTART,KPROF
  PV(JROF,1)=PV(JROF,1)+PUVH(JROF,0,YYTHW%M_VH)
  PU(JROF,1)=PU(JROF,1)+PUVH(JROF,0,YYTHW%M_UH)
ENDDO

!     ------------------------------------------------------------------

!*    1. General case:

DO JLEV=NFLEVG-1,1,-1
  DO JROF=KSTART,KPROF

    PV(JROF,JLEV)=PV(JROF,JLEV)+PWW5(JROF,JLEV)*PUVH(JROF,JLEV,YYTHW%M_VH)
    PV(JROF,JLEV+1)=PV(JROF,JLEV+1)&
     & +(1.0_JPRB-PWW5(JROF,JLEV))*PUVH(JROF,JLEV,YYTHW%M_VH)
    PUVH(JROF,JLEV,YYTHW%M_WWI)=PUVH(JROF,JLEV,YYTHW%M_WWI)&
     & +(PV5(JROF,JLEV)-PV5(JROF,JLEV+1))*PUVH(JROF,JLEV,YYTHW%M_VH)

    PU(JROF,JLEV)=PU(JROF,JLEV)+PWW5(JROF,JLEV)*PUVH(JROF,JLEV,YYTHW%M_UH)
    PU(JROF,JLEV+1)=PU(JROF,JLEV+1)&
     & +(1.0_JPRB-PWW5(JROF,JLEV))*PUVH(JROF,JLEV,YYTHW%M_UH)
    PUVH(JROF,JLEV,YYTHW%M_WWI)=PUVH(JROF,JLEV,YYTHW%M_WWI)&
     & +(PU5(JROF,JLEV)-PU5(JROF,JLEV+1))*PUVH(JROF,JLEV,YYTHW%M_UH)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*    0. Reset PUVH to zero for UH and VH:

PUVH(KSTART:KPROF,0:NFLEVG,YYTHW%M_VH)=0.0_JPRB
PUVH(KSTART:KPROF,0:NFLEVG,YYTHW%M_UH)=0.0_JPRB

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPHLUVAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPHLUVAD
