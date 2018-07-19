!     ################################
MODULE MODI_AROCLOSE_NAMELIST
!     ################################
INTERFACE

SUBROUTINE AROCLOSE_NAMELIST(HPROGRAM,KLUNAM)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist

END SUBROUTINE AROCLOSE_NAMELIST
END INTERFACE
END MODULE MODI_AROCLOSE_NAMELIST

!     #############################################################
SUBROUTINE AROCLOSE_NAMELIST(HPROGRAM,KLUNAM)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROCLOSE_NAMELIST* - closes namelists read by surface in AROME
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
!!      Original    02/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_NAM,      ONLY : CNAM
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KLUNAM   ! logical unit of namelist
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
!------------------------------------------------------------------------------
!
!* closes the namelist
!  -------------------
!
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('AROCLOSE_NAMELIST',0,ZHOOK_HANDLE)
  CLOSE(KLUNAM)
  CNAM = '                            '
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROCLOSE_NAMELIST',1,ZHOOK_HANDLE)
END SUBROUTINE AROCLOSE_NAMELIST
