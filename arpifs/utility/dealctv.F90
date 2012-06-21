SUBROUTINE DEALCTV

!**** *DEALCTV* - ROUTINE TO DEALLOCATE SPACE FOR CONTROL VARIABLE

!     Purpose.
!     --------
!        Deallocate space for arrays depending on the size of the
!        control variable.

!**   Interface.
!     ----------
!        *CALL* *DEALCTV

!        Explicit arguments : None
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCVA
!        COMMON POMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    DEALLOCATE
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original   95-09-28
!     E.Andersson   96-08-01 : Precalculated SQRT(SCALP)
!     R. El Khatib  01-08-07 Pruning options
!     Y.Tremolet    02-08-06  Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVA, ONLY: YVAZX     ,YVAZG     ,&
 & YSCALP, YRSCALP, YSCALPSQRT, YRSCALPSQRT  
USE MODEL_ERROR, ONLY: SPMODERR, ERRMMN2D, ERRMMN3D, GPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEALCTV',0,ZHOOK_HANDLE)
CALL DEALLOCATE_CTLVEC(YVAZX)
CALL DEALLOCATE_CTLVEC(YVAZG)
CALL DEALLOCATE_CTLVEC(YSCALP)
CALL DEALLOCATE_CTLVEC(YRSCALP)
CALL DEALLOCATE_CTLVEC(YSCALPSQRT)
CALL DEALLOCATE_CTLVEC(YRSCALPSQRT)
CALL DEALLOCATE_SPEC(SPMODERR)
IF (ALLOCATED(GPMODERR)) DEALLOCATE(GPMODERR)
IF (ALLOCATED(ERRMMN2D)) DEALLOCATE(ERRMMN2D)
IF (ALLOCATED(ERRMMN3D)) DEALLOCATE(ERRMMN3D)
IF (ALLOCATED(ESTPARAM)) DEALLOCATE(ESTPARAM)
IF (ALLOCATED(EPARAMMN)) DEALLOCATE(EPARAMMN)

IF (LHOOK) CALL DR_HOOK('DEALCTV',1,ZHOOK_HANDLE)
END SUBROUTINE DEALCTV
