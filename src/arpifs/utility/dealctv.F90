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
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     M. Jidane     09-04-2006 : CY31 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA, ONLY: YVAZX     ,YVAZG     ,&
 & YSCALP, YRSCALP, YSCALPSQRT, YRSCALPSQRT  
USE MODEL_ERROR, ONLY: GPFGMODERR, GPMODERR, &
                     & NDIM_MODERR, NGRBMERRSP, NGRBMERRGP
USE YOMJQ, ONLY: ERRMODMN, ERRHCOR
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMSD
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (LHOOK) CALL DR_HOOK('DEALCTV',0,ZHOOK_HANDLE)
CALL DEALLOCATE_CTLVEC(YVAZX)
CALL DEALLOCATE_CTLVEC(YVAZG)
CALL DEALLOCATE_CTLVEC(YSCALP)
CALL DEALLOCATE_CTLVEC(YRSCALP)
CALL DEALLOCATE_CTLVEC(YSCALPSQRT)
CALL DEALLOCATE_CTLVEC(YRSCALPSQRT)
DO jj=1,NDIM_MODERR
  IF (ALLOCATED(GPMODERR)) CALL DEALLOCATE_GRID(GPMODERR(jj))
  IF (ALLOCATED(GPFGMODERR)) CALL DEALLOCATE_GRID(GPFGMODERR(jj))
ENDDO
IF (ALLOCATED(GPMODERR)) DEALLOCATE(GPMODERR)
IF (ALLOCATED(GPFGMODERR)) DEALLOCATE(GPFGMODERR)
IF (ALLOCATED(ESTPARAM)) DEALLOCATE(ESTPARAM)
IF (ALLOCATED(EPARAMSD)) DEALLOCATE(EPARAMSD)
IF (ALLOCATED(NGRBMERRSP)) DEALLOCATE(NGRBMERRSP)
IF (ALLOCATED(NGRBMERRGP)) DEALLOCATE(NGRBMERRGP)
IF (ASSOCIATED(ERRMODMN%V2D)) DEALLOCATE(ERRMODMN%V2D)
IF (ASSOCIATED(ERRMODMN%V3D)) DEALLOCATE(ERRMODMN%V3D)
IF (ASSOCIATED(ERRHCOR%SP2D)) DEALLOCATE(ERRHCOR%SP2D)
IF (ASSOCIATED(ERRHCOR%SP3D)) DEALLOCATE(ERRHCOR%SP3D)

IF (LHOOK) CALL DR_HOOK('DEALCTV',1,ZHOOK_HANDLE)
END SUBROUTINE DEALCTV
