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
!     M.Fisher     02-09-30 : RANDOM_NUMBERS
!     Y.Tremolet   02-11-12 : Use control_vectors.
!     C.Soci       03-05-23 : Provisional switch off of setimzero for LAM
!                             (zeros produce corrupted TL tests in e501)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: LELAM
USE YOMDIM, ONLY: NFLEVG, NSPEC2G, NS3D, NS2D
USE YOMCVA, ONLY: RSCALPSQRT_DV, NVA3D, NVA2D
USE CONTROL_VECTORS
USE RANDOM_NUMBERS


IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PERTURB
REAL_B, INTENT(IN) :: PVAL

REAL_B, ALLOCATABLE :: ZRAND(:)
REAL_B :: ZRAND2(NSPEC2G), ZRAND3(NSPEC2G*NFLEVG)
INTEGER_M :: ii,jj,jf

!     ------------------------------------------------------------------

! This part is duplicated on all PEs.
ii=0
ALLOCATE(ZRAND(perturb%nsizeg))
CALL INITIALIZE_RANDOM_NUMBERS (1)

! 2D fields first
CALL UNIFORM_DISTRIBUTION(ZRAND2)
DO jf=1,NVA2D
  DO jj=1,NSPEC2G
    ii=ii+1
    ZRAND(ii)=ZRAND2(jj)
  ENDDO
ENDDO

! Then 3D fields
CALL UNIFORM_DISTRIBUTION(ZRAND3)
DO jf=1,NVA3D
  DO jj=1,NSPEC2G*NFLEVG
    ii=ii+1
    ZRAND(ii)=ZRAND3(jj)
  ENDDO
ENDDO

! Remaining part is done at once.
CALL UNIFORM_DISTRIBUTION(ZRAND(ii+1:perturb%nsizeg))
perturb=ZRAND
DEALLOCATE(ZRAND)

! Back to distributed computations.
perturb%data(:) = pval * (_ONE_-_TWO_*perturb%data(:))
perturb%data(:) = perturb%data(:) * RSCALPSQRT_DV%data(:)

IF (perturb%ltovscv) perturb%tovscv(:) = _ZERO_
IF (perturb%npara>0) perturb%params(:) = _ZERO_
IF (.NOT.LELAM) CALL SETIMZERO(perturb)

RETURN
END SUBROUTINE SUPERT
