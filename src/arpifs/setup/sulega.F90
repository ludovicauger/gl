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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI      ,RA
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR
USE YOMLEG   , ONLY : RW       ,RMU      ,R1MU2    ,R1MUI    ,R1MUA    ,&
 & RSQM2    ,R1QM2    ,RACTHE   ,RLATIG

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

CALL TRANS_INQ(PMU=RMU(1:),PGW=RW)

!*       2.    Computes related arrays
!              -----------------------

DO JGL=1,NDGLG
  R1MU2(JGL) = 1.0_JPRB - RMU(JGL)*RMU(JGL)
  R1MUI(JGL) = 1.0_JPRB/(1.0_JPRB - RMU(JGL)*RMU(JGL))
  R1MUA(JGL) = 1.0_JPRB/(1.0_JPRB - RMU(JGL)*RMU(JGL))/RA
  RSQM2(JGL) = SQRT(1.0_JPRB - RMU(JGL)*RMU(JGL))
  R1QM2(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - RMU(JGL)*RMU(JGL))
  RACTHE(JGL) = 1.0_JPRB/SQRT(1.0_JPRB - RMU(JGL)*RMU(JGL))/RA
  RLATIG(JGL) = ASIN(RMU(JGL))
ENDDO

!*       3.    Computes poles values.
!              ---------------------

IF(NDGSUR >= 1)THEN

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    RMU(1-JGL)=RMU(JGL)
    R1MU2(1-JGL)=R1MU2(JGL)
    R1MUI(1-JGL)=R1MUI(JGL)
    R1MUA(1-JGL)=R1MUA(JGL)
    RSQM2(1-JGL)=RSQM2(JGL)
    R1QM2(1-JGL)=R1QM2(JGL)
    RACTHE(1-JGL)=RACTHE(JGL)
    RLATIG(1-JGL)=RPI-RLATIG(JGL)
  ENDDO

!DIR$ IVDEP
!OCL NOVREC
  DO JGL=1,NDGSUR
    RMU(NDGLG+JGL)=RMU(NDGLG+1-JGL)
    R1MU2(NDGLG+JGL)=R1MU2(NDGLG+1-JGL)
    R1MUI(NDGLG+JGL)=R1MUI(NDGLG+1-JGL)
    R1MUA(NDGLG+JGL)=R1MUA(NDGLG+1-JGL)
    RSQM2(NDGLG+JGL)=RSQM2(NDGLG+1-JGL)
    R1QM2(NDGLG+JGL)=R1QM2(NDGLG+1-JGL)
    RACTHE(NDGLG+JGL)=RACTHE(NDGLG+1-JGL)
    RLATIG(NDGLG+JGL)=-RPI-RLATIG(NDGLG+1-JGL)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULEGA',1,ZHOOK_HANDLE)
END SUBROUTINE SULEGA
