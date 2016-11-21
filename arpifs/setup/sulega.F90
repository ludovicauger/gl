SUBROUTINE SULEGA(YDCSGLEG,YDDIM)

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
!     ------------------------------------------------------------------

USE YOMLEG   , ONLY : TCSGLEG
USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI, RA

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCSGLEG), INTENT(INOUT) :: YDCSGLEG
TYPE(TDIM)   , INTENT(IN) :: YDDIM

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

ALLOCATE(YDCSGLEG%RW    (NDGLG))
ALLOCATE(YDCSGLEG%RMU   (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MU2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MUI (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1MUA (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RSQM2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%R1QM2 (NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RACTHE(NDGSAG:NDGENG))
ALLOCATE(YDCSGLEG%RLATIG(NDGSAG:NDGENG))

!*       2.    Gaussian latitudes and weights 
!              ------------------------------ 

CALL TRANS_INQ(KRESOL=NRESOL,PMU=YDCSGLEG%RMU(1:),PGW=YDCSGLEG%RW)

!*       3.    Computes related arrays
!              -----------------------

DO JGL=1,NDGLG
  YDCSGLEG%R1MU2(JGL) = 1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL)
  YDCSGLEG%R1MUI(JGL) = 1.0_JPRB/(1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL))
  YDCSGLEG%R1MUA(JGL) = 1.0_JPRB/(1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL))/RA
  YDCSGLEG%RSQM2(JGL) = SQRT(1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL))
  YDCSGLEG%R1QM2(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL))
  YDCSGLEG%RACTHE(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YDCSGLEG%RMU(JGL)*YDCSGLEG%RMU(JGL))/RA
  YDCSGLEG%RLATIG(JGL) = ASIN(YDCSGLEG%RMU(JGL))
ENDDO

!*       4.    Computes poles values.
!              ---------------------

IF(NDGSUR >= 1)THEN

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    YDCSGLEG%RMU(1-JGL)=YDCSGLEG%RMU(JGL)
    YDCSGLEG%R1MU2(1-JGL)=YDCSGLEG%R1MU2(JGL)
    YDCSGLEG%R1MUI(1-JGL)=YDCSGLEG%R1MUI(JGL)
    YDCSGLEG%R1MUA(1-JGL)=YDCSGLEG%R1MUA(JGL)
    YDCSGLEG%RSQM2(1-JGL)=YDCSGLEG%RSQM2(JGL)
    YDCSGLEG%R1QM2(1-JGL)=YDCSGLEG%R1QM2(JGL)
    YDCSGLEG%RACTHE(1-JGL)=YDCSGLEG%RACTHE(JGL)
    YDCSGLEG%RLATIG(1-JGL)=RPI-YDCSGLEG%RLATIG(JGL)
  ENDDO

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    YDCSGLEG%RMU(NDGLG+JGL)=YDCSGLEG%RMU(NDGLG+1-JGL)
    YDCSGLEG%R1MU2(NDGLG+JGL)=YDCSGLEG%R1MU2(NDGLG+1-JGL)
    YDCSGLEG%R1MUI(NDGLG+JGL)=YDCSGLEG%R1MUI(NDGLG+1-JGL)
    YDCSGLEG%R1MUA(NDGLG+JGL)=YDCSGLEG%R1MUA(NDGLG+1-JGL)
    YDCSGLEG%RSQM2(NDGLG+JGL)=YDCSGLEG%RSQM2(NDGLG+1-JGL)
    YDCSGLEG%R1QM2(NDGLG+JGL)=YDCSGLEG%R1QM2(NDGLG+1-JGL)
    YDCSGLEG%RACTHE(NDGLG+JGL)=YDCSGLEG%RACTHE(NDGLG+1-JGL)
    YDCSGLEG%RLATIG(NDGLG+JGL)=-RPI-YDCSGLEG%RLATIG(NDGLG+1-JGL)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SULEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SULEGA
