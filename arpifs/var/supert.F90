SUBROUTINE SUPERT(PERTURB,PVAL)

!**** *SUPERT*  - INITIALIZATION OF A PERTURBATION

!     Purpose.
!     --------
!           INITIALIZATION OF A PERTURBATION

!**   Interface.
!     ----------
!        *CALL* *SUPERT(PERTURB,PVAL)

!        Explicit arguments :
!        --------------------
!        PERTURB : ARRAY WHICH CONTAIN THE PERTURBATION
!        PVAL    : REAL VALUE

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
!     C.Fischer    99-03-04 : Not without relationship to E Holm's comment,
!                             provide scaled perturbations for the mean wind
!                             in Aladin
!     Y.Tremolet   02-11-12 : Use control_vectors.
!     C.Soci       03-05-23 : Provisional switch off of setimzero for LAM
!                             (zeros produce corrupted TL tests in e501)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: LELAM
USE YOMCVA, ONLY: RSCALPSQRT_DV
USE CONTROL_VECTORS
use yomlun, only: nulout

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PERTURB
REAL_B, INTENT(IN) :: PVAL

REAL_B, ALLOCATABLE :: ZRAND(:)

!     ------------------------------------------------------------------

! This part is duplicated on all PEs (but reproducible).
ALLOCATE(ZRAND(perturb%nsizeg))
CALL RANDOM_NUMBER1(ZRAND,perturb%nsizeg)
perturb=ZRAND
DEALLOCATE(ZRAND)

! Back to distributed computations.
perturb%data(:) = pval * (_ONE_-_TWO_*perturb%data(:))
perturb%data(:) = perturb%data(:) * RSCALPSQRT_DV%data(:)

IF (perturb%ltovscv) perturb%data(perturb%bgn_tv:perturb%end_tv) = _ZERO_
IF (.NOT.LELAM) CALL SETIMZERO(perturb)

RETURN
END SUBROUTINE SUPERT
