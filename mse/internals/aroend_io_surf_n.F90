!     ######spl
      SUBROUTINE AROEND_IO_SURF_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROEND_IO_SURF_n* - routine to close IO files in MESONH universe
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
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/2003
!!     A.Alias 12/2008  - Call to END_IO_SURF_FA added for FA files
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_END_IO_SURF_FA_n

USE MODD_IO_SURF_ARO, ONLY : CACTION, CFILETYPE, NMASK
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROEND_IO_SURF_N',0,ZHOOK_HANDLE)
CACTION='     '

IF (CFILETYPE == 'FA' ) THEN
   CALL END_IO_SURF_FA_N(HPROGRAM)
ENDIF
DEALLOCATE(NMASK)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROEND_IO_SURF_N',1,ZHOOK_HANDLE)
END SUBROUTINE AROEND_IO_SURF_n
