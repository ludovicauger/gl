SUBROUTINE GPHLWITL(YDDIMV,KPROMA,KSTART,KPROF,&
 & PLNPR5,PALPH5,PLNPR0,PALPH0,PWW0)

!**** *GPHLWITL* - to half-levels interpolation weights for
!                  tangent linear model

!     Purpose.
!     --------
!           Compute weights for interpolation of winds to
!           half levels (in non-hydrostatic dynamics)

!**   Interface.
!     ----------
!        *CALL* *GPHLWITL()

!        Explicit arguments :
!        --------------------
!         See direct code.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Martin Charron,  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : September 1998
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad      20-Mar-2006 Cleaning + optimisation
!        K. Yessad (Dec 2008): remove dummy CDLOCK
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWW0(KPROMA,YDDIMV%NFLEVG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLWITL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!     ------------------------------------------------------------------

DO JLEV=1, NFLEVG - 1
  DO JROF=KSTART,KPROF
    PWW0(JROF,JLEV)= 1.0_JPRB/(PLNPR5(JROF,JLEV+1)-PALPH5(JROF,JLEV+1)&
     & +PALPH5(JROF,JLEV))**2 * ((PLNPR0(JROF,JLEV+1)-PALPH0 &
     & (JROF,JLEV+1)) *  (PLNPR5(JROF,JLEV+1)-PALPH5(JROF,&
     & JLEV+1)+PALPH5(JROF,JLEV) ) - (PLNPR5(JROF,JLEV+1)-&
     & PALPH5(JROF,JLEV+1)) *  (PLNPR0(JROF,JLEV+1)-PALPH0 &
     & (JROF,JLEV+1)+PALPH0(JROF,JLEV)) )  
  ENDDO
ENDDO

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF
  !* Bottom half level: 
  PWW0(JROF,NFLEVG) = 0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPHLWITL',1,ZHOOK_HANDLE)
END SUBROUTINE GPHLWITL
