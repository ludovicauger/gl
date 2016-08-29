SUBROUTINE DEALTC

!**** *DEALTC - Desallocations of arrays used for transmission coefficients
!               and spectral transformations of these coefficients.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *DEALTC(...)

!        Explicit arguments : none
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!        none 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : FEB 1999
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Feb 2010): use array RFORADTC
!        K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC
USE MODULE_RADTC_MIX, ONLY : RFORADTC ,RFOAC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALTC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*  1. DEALLOCATIONS.
!   -----------------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT

! * Basis of sinus-cosinus for Fourier transforms.

IF (ALLOCATED(RBASCOTC)) THEN
  DEALLOCATE(RBASCOTC)
  IF(LLP)WRITE(IU,9) 'RBASCOTC  '
ENDIF

IF (ALLOCATED(RBASSITC)) THEN
  DEALLOCATE(RBASSITC)
  IF(LLP)WRITE(IU,9) 'RBASSITC  '
ENDIF

! * Fourier representation of transmission coefficients.

! Radiation transmission coefficients other than Curtis matrix.
IF (ALLOCATED(RFORADTC)) THEN
  DEALLOCATE(RFORADTC)
  IF(LLP)WRITE(IU,9) 'RFORADTC  '
ENDIF

! Curtis matrix for thermal radiation for clear sky.
IF (ALLOCATED(RFOAC)) THEN
  DEALLOCATE(RFOAC)
  IF(LLP)WRITE(IU,9) 'RFOAC     '
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED IN DEALTC ')

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALTC',1,ZHOOK_HANDLE)
END SUBROUTINE DEALTC
