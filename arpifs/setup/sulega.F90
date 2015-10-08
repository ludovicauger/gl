SUBROUTINE SULEGA(YDDIM)

!**** *SULEGA * - initialize the Legendre polynomials

!     Purpose.
!     --------
!           Initialize COMMON YOMLEG

!**   Interface.
!     ----------
!        *CALL* *SULEGA*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YOMLEG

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15 (originally named SULEG)

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI, RA
USE YOMLEG   , ONLY : YRCSGLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: JGL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "trans_inq.h"  

!     ------------------------------------------------------------------ 
IF (LHOOK) CALL DR_HOOK('SULEGA',0,ZHOOK_HANDLE)
ASSOCIATE(NDGENG=>YDDIM%NDGENG, NDGLG=>YDDIM%NDGLG, NDGSAG=>YDDIM%NDGSAG, &
 & NDGSUR=>YDDIM%NDGSUR, NRESOL=>YDDIM%NRESOL)
!     ------------------------------------------------------------------ 

!*       1.    Allocate space (moved from SUALLO)
!              ----------------------------------

! ky: allocated if LELAM=T too to avoid problems but they should not be used under LELAM=T.
!     RMU and RSQM2 appear in SLCSET dummy arg interface, but are used under SLCSET for LELAM=F only.
!     RLATIG is used in SUGRIB for LELAM=T too.

ALLOCATE(YRCSGLEG%RW    (NDGLG))
ALLOCATE(YRCSGLEG%RMU   (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%R1MU2 (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%R1MUI (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%R1MUA (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%RSQM2 (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%R1QM2 (NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%RACTHE(NDGSAG:NDGENG))
ALLOCATE(YRCSGLEG%RLATIG(NDGSAG:NDGENG))

!*       2.    Gaussian latitudes and weights 
!              ------------------------------ 

CALL TRANS_INQ(KRESOL=NRESOL,PMU=YRCSGLEG%RMU(1:),PGW=YRCSGLEG%RW)

!*       3.    Computes related arrays
!              -----------------------

DO JGL=1,NDGLG
  YRCSGLEG%R1MU2(JGL) = 1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL)
  YRCSGLEG%R1MUI(JGL) = 1.0_JPRB/(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%R1MUA(JGL) = 1.0_JPRB/(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))/RA
  YRCSGLEG%RSQM2(JGL) = SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%R1QM2(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%RACTHE(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))/RA
  YRCSGLEG%RLATIG(JGL) = ASIN(YRCSGLEG%RMU(JGL))
ENDDO

!*       4.    Computes poles values.
!              ---------------------

IF(NDGSUR >= 1)THEN

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    YRCSGLEG%RMU(1-JGL)=YRCSGLEG%RMU(JGL)
    YRCSGLEG%R1MU2(1-JGL)=YRCSGLEG%R1MU2(JGL)
    YRCSGLEG%R1MUI(1-JGL)=YRCSGLEG%R1MUI(JGL)
    YRCSGLEG%R1MUA(1-JGL)=YRCSGLEG%R1MUA(JGL)
    YRCSGLEG%RSQM2(1-JGL)=YRCSGLEG%RSQM2(JGL)
    YRCSGLEG%R1QM2(1-JGL)=YRCSGLEG%R1QM2(JGL)
    YRCSGLEG%RACTHE(1-JGL)=YRCSGLEG%RACTHE(JGL)
    YRCSGLEG%RLATIG(1-JGL)=RPI-YRCSGLEG%RLATIG(JGL)
  ENDDO

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    YRCSGLEG%RMU(NDGLG+JGL)=YRCSGLEG%RMU(NDGLG+1-JGL)
    YRCSGLEG%R1MU2(NDGLG+JGL)=YRCSGLEG%R1MU2(NDGLG+1-JGL)
    YRCSGLEG%R1MUI(NDGLG+JGL)=YRCSGLEG%R1MUI(NDGLG+1-JGL)
    YRCSGLEG%R1MUA(NDGLG+JGL)=YRCSGLEG%R1MUA(NDGLG+1-JGL)
    YRCSGLEG%RSQM2(NDGLG+JGL)=YRCSGLEG%RSQM2(NDGLG+1-JGL)
    YRCSGLEG%R1QM2(NDGLG+JGL)=YRCSGLEG%R1QM2(NDGLG+1-JGL)
    YRCSGLEG%RACTHE(NDGLG+JGL)=YRCSGLEG%RACTHE(NDGLG+1-JGL)
    YRCSGLEG%RLATIG(NDGLG+JGL)=-RPI-YRCSGLEG%RLATIG(NDGLG+1-JGL)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SULEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SULEGA
