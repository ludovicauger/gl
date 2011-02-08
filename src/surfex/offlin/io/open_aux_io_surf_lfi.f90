!     #######################################################
      SUBROUTINE OPEN_AUX_IO_SURF_LFI(HFILE,HFILETYPE,HMASK)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *OPEN_AUX_IO_SURF_ASC* - chooses the routine to OPENialize IO
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2006
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_LFI,ONLY:CLUOUT_LFI,NMASK,NFULL,CMASK, NLUOUT
USE MODI_GET_LUOUT
USE MODI_READ_SURF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER, DIMENSION(:),POINTER  :: IMASK
INTEGER                        :: ILU,IRET, IL
INTEGER                        :: INB ! number of articles in the file
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OPEN_AUX_IO_SURF_LFI',0,ZHOOK_HANDLE)
CALL GET_LUOUT('LFI   ',NLUOUT)
!
CALL FMOPEN(HFILE,'OLD',CLUOUT_LFI,0,1,1,INB,IRET)
!
IF (HMASK == 'FULL  ') THEN
  CMASK = HMASK
  CALL READ_SURF('ASCII ','DIM_FULL',ILU,IRET)
  NFULL = ILU
ENDIF
!
!------------------------------------------------------------------------------
!
IL = NFULL
CALL GET_TYPE_DIM_n(HMASK,IL)
ALLOCATE(IMASK(IL))
CALL GET_SURF_MASK_n(HMASK,IL,IMASK,NFULL,NLUOUT)
!
ALLOCATE(NMASK(SIZE(IMASK)))
NMASK(:)=IMASK(:)
DEALLOCATE(IMASK)
!
!------------------------------------------------------------------------------
CMASK = HMASK
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OPEN_AUX_IO_SURF_LFI',1,ZHOOK_HANDLE)
END SUBROUTINE OPEN_AUX_IO_SURF_LFI
