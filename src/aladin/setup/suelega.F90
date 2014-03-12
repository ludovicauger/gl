SUBROUTINE SUELEGA

!**** *SUELEGA * - fill YRCSGLEG for LAM models

!     Purpose.
!     --------
!      fill YRCSGLEG for LAM models
!      Normally, YRCSGLEG must not be used if LELAM=T, but currently:
!       * RMU and RSQM2 appear in SLCSET dummy arg interface,
!         but are used under SLCSET for LELAM=F only.
!       * RLATIG is used in SUGRIB for LELAM=T too.
!      YRCSGLEG is filled to avoid problems.

!**   Interface.
!     ----------
!        *CALL* *SUELEGA*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad after some code previously spread among SUEGEO2 and SUECUV.
!        Original: july 2011

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NDGLG
USE YEMDIM   , ONLY : NNOEXTZY
USE YOMLEG   , ONLY : YRCSGLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------ 
IF (LHOOK) CALL DR_HOOK('SUELEGA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------ 

YRCSGLEG%RW(:)=1.0_JPRB/REAL(NDGLG-NNOEXTZY,JPRB) ! from suecuv.F90
YRCSGLEG%RMU(:)=0.0_JPRB                 ! from suegeo2.F90
YRCSGLEG%RSQM2(:)=1.0_JPRB               ! from suecuv.F90
YRCSGLEG%R1MU2(:)=0.0_JPRB
YRCSGLEG%R1MUI(:)=0.0_JPRB
YRCSGLEG%R1MUA(:)=0.0_JPRB
YRCSGLEG%R1QM2(:)=0.0_JPRB
YRCSGLEG%RACTHE(:)=0.0_JPRB
YRCSGLEG%RLATIG(:)=0.0_JPRB              ! from suegeo2.F90

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUELEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SUELEGA
