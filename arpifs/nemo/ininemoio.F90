SUBROUTINE ININEMOIO(LDNEMOIOSERVER)
!
!**** *ININEMOIO*  - Initialize NEMO IO server (if present)
!
!     Purpose.
!     --------
!     Get a IFS MPI communicator to use when NEMO IO server is active.
!
!**   Interface.
!     ----------
!       *CALL*  *ININEMOIO*
!
!     Input:
!     -----
!
!     Output:
!     ------
!       MPLUSERCOMM in MPL_MODULE is updated.
!
!     Method:
!     ------
!       NEMOIO usage is controlled by environment variables
!
!     Externals:
!     ---------
!       GETENV - Get enviroment variables
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!       K. Mogensen, ECMWF
!
!     Modifications.
!     --------------
!
!     -----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM 
USE MPL_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE

LOGICAL, INTENT(OUT) :: LDNEMOIOSERVER
CHARACTER(LEN=128) :: CLNEMOIO              ! String to store NEMOIO env.
INTEGER(KIND=JPIM) :: ILOCAL_COMM           ! Local communicator 
LOGICAL :: LLNEMOIO 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef WITH_NEMO

! Get the enviroment variables

IF (LHOOK) CALL DR_HOOK('ININEMOIO',0,ZHOOK_HANDLE)

CALL GETENV('NEMOIOSERVER',CLNEMOIO)

! Set NEMOIO settings depending of the NEMOIO environment variables
SELECT CASE (TRIM(CLNEMOIO))
! If NEMOIO is not set don't use NEMOIO.
CASE ('')
   LLNEMOIO    =.FALSE.
! If NEMOIO is "no" don't use NEMOIO.
CASE ('no')
   LLNEMOIO    =.FALSE.
! If NEMOIO is "yes" use NEMOIO for real.
CASE ('yes') 
   LLNEMOIO    =.TRUE.
CASE DEFAULT
   CALL ABOR1('Invalid value of NEMOIO environment variable in ininemoio.F90')
END SELECT

IF (LLNEMOIO) THEN
  CALL NEMOGCMCOUP_INIT_IOSERVER( ILOCAL_COMM, LDNEMOIOSERVER )
  LMPLUSERCOMM=.TRUE.
  MPLUSERCOMM=ILOCAL_COMM
ELSE
  LDNEMOIOSERVER=.FALSE.
ENDIF

#else

LDNEMOIOSERVER=.FALSE.
IF (LHOOK) CALL DR_HOOK('ININEMOIO',1,ZHOOK_HANDLE)

#endif

END SUBROUTINE ININEMOIO
