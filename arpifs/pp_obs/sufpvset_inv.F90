SUBROUTINE SUFPVSET_INV(KVSETSC,KVSETVD)

!**** *SUFPVSET_INV * - Set up V-set for Full-Pos inverse transforms.

!     Purpose
!     -------
!       To Set up V-set for Full-Pos inverse transforms

!**   Interface.  CALL SUFPVSET_INV(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        KVSETSC : V-set for each scalar field
!        KVSETVD : V-set for each pair of field (Vorticity,Divergence)
!                  (they MUST be on the same V-set)

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*


!     Modifications.
!     --------------
!        Original : 03-02-11 From TRANSINV_FP
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMCT0   , ONLY : NPRTRV
USE YOMFPDIM , ONLY : NFPISCAG ,NFPIVECG

IMPLICIT NONE

INTEGER_M, INTENT(OUT) :: KVSETSC(NFPISCAG), KVSETVD(NFPIVECG)


INTEGER_M :: J, INC, IJ, IPSCA, IPVEC, JLEV

!     ------------------------------------------------------------------

SELECT CASE (NPRTRV)
  CASE (1)
    KVSETSC(:)=1
    KVSETVD(:)=1
  CASE (2:)
    IPSCA=0
    IPVEC=0
    DO J=1,NFPOSDYN
      IJ=NFPTRDYN(J)
      SELECT CASE (QFPTYPE%ISF(IJ))
        CASE (1:)
          DO JLEV=1,QFPTYPE%ILEV(IJ)
            INC=QFPTYPE%ISPD(JLEV,IJ)
            SELECT CASE (QFPTYPE%ILED(IJ))
              CASE (:-1)
!               V (same V-set as U) :
                KVSETVD(IPVEC+1:IPVEC+INC)=QFPTYPE%ISET(JLEV,IJ)
                IPVEC=IPVEC+INC
              CASE (0,2,3)
!               "Scalar"
                KVSETSC(IPSCA+1:IPSCA+INC)=QFPTYPE%ISET(JLEV,IJ)
                IPSCA=IPSCA+INC
            END SELECT
          ENDDO
      END SELECT
    ENDDO
    IF (IPSCA /= NFPISCAG) CALL ABOR1('SUFPVSET_INV : INTERNAL ERROR IPSCA')
    IF (IPVEC /= NFPIVECG) CALL ABOR1('SUFPVSET_INV : INTERNAL ERROR IPVEC')
END SELECT

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE SUFPVSET_INV
