SUBROUTINE SULEGA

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI      ,RA
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR
USE YEMDIM   , ONLY : NNOEXTZY
USE YOMLEG   , ONLY : YRCSGLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JGL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE 
#include "trans_inq.h" 
END INTERFACE 

!     ------------------------------------------------------------------ 
IF (LHOOK) CALL DR_HOOK('SULEGA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------ 

!*       1.    Gaussian latitudes and weights 
!              ------------------------------ 

CALL TRANS_INQ(PMU=YRCSGLEG%RMU(1:),PGW=YRCSGLEG%RW)

!*       2.    Computes related arrays
!              -----------------------

DO JGL=1,NDGLG-NNOEXTZY
  YRCSGLEG%R1MU2(JGL) = 1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL)
  YRCSGLEG%R1MUI(JGL) = 1.0_JPRB/(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%R1MUA(JGL) = 1.0_JPRB/(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))/RA
  YRCSGLEG%RSQM2(JGL) = SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%R1QM2(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))
  YRCSGLEG%RACTHE(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - YRCSGLEG%RMU(JGL)*YRCSGLEG%RMU(JGL))/RA
  YRCSGLEG%RLATIG(JGL) = ASIN(YRCSGLEG%RMU(JGL))
ENDDO

!*       3.    Computes poles values.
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
    YRCSGLEG%RMU(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%RMU(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%R1MU2(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%R1MU2(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%R1MUI(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%R1MUI(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%R1MUA(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%R1MUA(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%RSQM2(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%RSQM2(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%R1QM2(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%R1QM2(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%RACTHE(NDGLG-NNOEXTZY+JGL)=YRCSGLEG%RACTHE(NDGLG-NNOEXTZY+1-JGL)
    YRCSGLEG%RLATIG(NDGLG-NNOEXTZY+JGL)=-RPI-YRCSGLEG%RLATIG(NDGLG-NNOEXTZY+1-JGL)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SULEGA
