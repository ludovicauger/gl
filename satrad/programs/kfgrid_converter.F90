!**** *KFGRID_CONVERTER*
!
!     Purpose.
!     --------
!       This program converts "kfgrid" (Kalman filter grid)
!       from one format to another. The formats of the input
!       and output file are inferred from their extensions.
!
!       Available formats:
!
!         ".dat" - ASCII
!         ".bin" - Fortran unformatted
!
!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*
!
!     Modifications.
!     --------------
!        Original : 07-03-11


PROGRAM KFGRID_CONVERTER

USE MOD_KFGRID
IMPLICIT NONE

TYPE (KFGRID_TYPE)   :: KF
CHARACTER (LEN=1000) :: IN_PATH
CHARACTER (LEN=1000) :: OUT_PATH
INTEGER :: IARGC

IF (IARGC() /= 2) THEN
  PRINT *, 'USAGE: kfgrid_converter InputFile OutputFile'
  STOP 1
ENDIF

CALL GETARG(1,IN_PATH)
CALL GETARG(2,OUT_PATH)

CALL KFGRID_INIT_FROM_FILE(KF, IN_PATH)
IF(ASSOCIATED(KF%X))THEN
  CALL KFGRID_WRITE(KF, OUT_PATH)
  CALL KFGRID_DELETE(KF)
ENDIF

END PROGRAM
