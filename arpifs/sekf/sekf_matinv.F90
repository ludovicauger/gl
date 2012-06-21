SUBROUTINE SEKF_MATINV(P_ZMAT)

USE PARKIND1   , ONLY : JPIM, JPRB
USE YOMLUN     , ONLY : NULOUT
USE YOMHOOK    , ONLY : LHOOK, DR_HOOK

#ifdef DOC

!**** *SEKF_MATINV*  - invert matrices

!     Input parameters.
!     -----------------

!     Purpose.
!     --------
!     (1) Invert matrices. This subroutine is copied from rokfcovar.F90

!**   Interface.
!     ----------
!        *CALL* *SEKF_MATINV(...)

!        Explicit arguments :	   None
!        --------------------

!        Implicit arguments :      None
!        --------------------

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
!        M. Drusch / M. Fisher  *ECMWF*

!     Modifications.
!     --------------
!
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB)     ::  ZHOOK_HANDLE

REAL(KIND=JPRB),INTENT(INOUT) :: P_ZMAT(:,:)
INTEGER(KIND=JPIM) :: IDIM,INFO,ILWORK,INB
INTEGER(KIND=JPIM) :: ILAENV
EXTERNAL           :: ILAENV

INTEGER(KIND=JPIM), ALLOCATABLE :: IPIV(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZWORK(:)

IF (LHOOK) CALL DR_HOOK('SEKF_MATINV',0,ZHOOK_HANDLE)

IDIM = SIZE(P_ZMAT,1)

INB = ILAENV(1, 'DGETRI', ' ', IDIM, -1, -1, -1)

ILWORK = IDIM * INB

ALLOCATE(IPIV(IDIM))
ALLOCATE(ZWORK(ILWORK))

CALL DGETRF(IDIM, IDIM, P_ZMAT, IDIM, IPIV, INFO)

IF (INFO /= 0) THEN
    WRITE (NULOUT,*) 'SEKF_MATINV: DGETRF failed. INFO=',info
    CALL ABOR1 ('DGETRF failed')
ENDIF

CALL DGETRI(IDIM, P_ZMAT, IDIM, IPIV, ZWORK, ILWORK, INFO)

IF (INFO /= 0) THEN
    WRITE (NULOUT,*) 'SEKF_MATINV: DGETRI failed. INFO=',info
    CALL ABOR1 ('DGETRI failed')
ENDIF

IF (ALLOCATED(IPIV)) DEALLOCATE(IPIV)
IF (ALLOCATED(ZWORK)) DEALLOCATE(ZWORK)

IF (LHOOK) CALL DR_HOOK('SEKF_MATINV',1,ZHOOK_HANDLE)

END SUBROUTINE SEKF_MATINV
