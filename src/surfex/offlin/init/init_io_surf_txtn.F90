MODULE MODI_INIT_IO_SURF_TXT_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

INTERFACE 

!######################
SUBROUTINE INIT_IO_SURF_TXT_n(HMASK,HACTION)
!######################
!
IMPLICIT NONE
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION

END SUBROUTINE INIT_IO_SURF_TXT_n

   END INTERFACE

END MODULE MODI_INIT_IO_SURF_TXT_n

!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!     ######################
      SUBROUTINE INIT_IO_SURF_TXT_n(HMASK,HACTION)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *INIT_IO_SURF_TXT_n* Keep in memory the output files
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      P. Le Moigne 04/2004: distinguish in and out file name
!!      P. Le Moigne 04/2006: special HACTION='GTMSK' to initialize
!!                            a mask different of 'FULL ' in order 
!!                            to read dimensions only.
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_IO_SURF_TXT,ONLY:NMASK, NFULL, CMASK
USE MODI_GET_LUOUT
USE MODI_READ_SURF
!
IMPLICIT NONE
!
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION    
!
INTEGER, DIMENSION(:),POINTER  :: IMASK
INTEGER                        :: ILU,IRET, IL, ILUOUT
!------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_TXT_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT('TEXTE ',ILUOUT)

CALL GET_DIM_FULL_n(NFULL)

IL = NFULL

CALL GET_TYPE_DIM_n(HMASK,IL)
ALLOCATE(IMASK(IL))
CALL GET_SURF_MASK_n(HMASK,IL,IMASK,NFULL,ILUOUT)

ALLOCATE(NMASK(SIZE(IMASK)))
NMASK(:)=IMASK(:)
DEALLOCATE(IMASK)
!
CMASK = HMASK
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_TXT_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_IO_SURF_TXT_n
