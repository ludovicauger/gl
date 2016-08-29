SUBROUTINE SUELEGA(YDCSGLEG,YDDIM)

!**** *SUELEGA * - fill YDCSGLEG for LAM models

!     Purpose.
!     --------
!      fill YDCSGLEG for LAM models
!      Normally, YDCSGLEG must not be used if LELAM=T, but currently:
!       * RMU and RSQM2 appear in SLCSET dummy arg interface,
!         but are used under SLCSET for LELAM=F only.
!       * RLATIG is used in SUGRIB for LELAM=T too.
!      YDCSGLEG is filled to avoid problems.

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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLEG   , ONLY : TCSGLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCSGLEG), INTENT(INOUT) :: YDCSGLEG
TYPE(TDIM) , INTENT(INOUT) :: YDDIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------ 

IF (LHOOK) CALL DR_HOOK('SUELEGA',0,ZHOOK_HANDLE)

ASSOCIATE(NDGENG=>YDDIM%NDGENG, NDGLG=>YDDIM%NDGLG, NDGSAG=>YDDIM%NDGSAG)

!     ------------------------------------------------------------------ 

! ky: allocated if LELAM=T too to avoid problems but they should not be used under LELAM=T. 
!     RMU and RSQM2 appear in SLCSET dummy arg interface, but are used under SLCSET for LELAM=F only.
!     RLATIG is used in SUGRIB for LELAM=T too.

ALLOCATE(YDCSGLEG%RW    (NDGLG))
ALLOCATE(YDCSGLEG%RMU   (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MU2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MUI (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MUA (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RSQM2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1QM2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RACTHE(NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RLATIG(NDGSAG:NDGENG))

YDCSGLEG%RW(:)=1.0_JPRB/REAL(NDGLG,JPRB) ! from suecuv.F90
YDCSGLEG%RMU(:)=0.0_JPRB                 ! from suegeo2.F90
YDCSGLEG%RSQM2(:)=1.0_JPRB               ! from suecuv.F90
YDCSGLEG%R1MU2(:)=0.0_JPRB
YDCSGLEG%R1MUI(:)=0.0_JPRB
YDCSGLEG%R1MUA(:)=0.0_JPRB
YDCSGLEG%R1QM2(:)=0.0_JPRB
YDCSGLEG%RACTHE(:)=0.0_JPRB
YDCSGLEG%RLATIG(:)=0.0_JPRB              ! from suegeo2.F90

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SUELEGA
