SUBROUTINE SUPERT(KDIR,PERTUR,PVAL)

!**** *SUPERT*  - INITIALIZATION OF A PERTURBATION

!     Purpose.
!     --------
!           INITIALIZATION OF A PERTURBATION

!**   Interface.
!     ----------
!        *CALL* *SUPERT(KDIR,PERTUR,PVAL)

!        Explicit arguments :
!        --------------------
!        KDIR   : 0, DIRECT 1,ADJOINT
!        PERTUR : ARRAY WHICH CONTAIN THE PERTURBATION
!        PVAL   : REAL VALUE

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original  87-10-15
!     J.N.Thepaut  91-09-18 : Physically sound perturbations (501)
!     P.Courtier   91-11-01 : Rewriting
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     E.Holm       98-05-19 : Make perturbations identical for each field
!                             to avoid inconsistency when testing with
!                             varying number of fields in the control variable
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT,NVAFRE ,NVA3D    ,NVA2D
USE YOMDIM   , ONLY : NFLEVL   ,NS3D     ,NS2D


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIR

!     DUMMY REAL SCALARS
REAL_B :: PVAL


INTEGER_M :: J, IOFF, JFIE
REAL_B :: PERTUR(NVADIM)
REAL_B :: ZRAND2(NVAFRE), ZRAND3(NVAFRE*NFLEVL)
!     ------------------------------------------------------------------

!        1. Initialize 3D-perturbation.
!        ------------------------------

CALL RANDOM_NUMBER(ZRAND3)
IOFF=0
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1)THEN
    DO J=1,NVAFRE*NFLEVL
      IF(SCALP(IOFF+J) <= _ZERO_)THEN
        PERTUR(IOFF+J)=_ZERO_
      ELSE
        PERTUR(IOFF+J)=PVAL/SCALPSQRT(IOFF+J)*(_ONE_-_TWO_*ZRAND3(J))
      ENDIF
    ENDDO
    IOFF = IOFF+NVAFRE*NFLEVL
  ENDIF
ENDDO

!        2. Initialize 2D-perturbation.
!        ------------------------------

CALL RANDOM_NUMBER(ZRAND2)
DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1)THEN
    DO J=1,NVAFRE
      IF(SCALP(IOFF+J) <= _ZERO_)THEN
        PERTUR(IOFF+J)=_ZERO_
      ELSE
        PERTUR(IOFF+J)=PVAL/SCALPSQRT(IOFF+J)*(_ONE_-_TWO_*ZRAND2(J))
      ENDIF
    ENDDO
    IOFF = IOFF+NVAFRE
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUPERT
