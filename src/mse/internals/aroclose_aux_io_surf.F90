!     #######################################################
      SUBROUTINE AROCLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *CLOSE_AUX_IO_SURF* - chooses the routine to OPENialize IO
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
!!      Y. Seity   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      P.Marguinaud : 11-0Ã9-2012 : Handle LFMREAD case
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO,ONLY:COUT,CMASK,NMASK,LFMREAD
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: IRET ! return code
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROCLOSE_AUX_IO_SURF',0,ZHOOK_HANDLE)

IF (LFMREAD) CALL FMCLOS(HFILE,'DEFAULT',COUT,IRET)

!
CMASK='      '
DEALLOCATE(NMASK)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROCLOSE_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE AROCLOSE_AUX_IO_SURF
