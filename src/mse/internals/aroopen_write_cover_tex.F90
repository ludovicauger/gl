!     ################################
MODULE MODI_AROOPEN_WRITE_COVER_TEX
!     ################################
INTERFACE
SUBROUTINE AROOPEN_WRITE_COVER_TEX(KTEX)

INTEGER, INTENT(OUT) :: KTEX ! logical unit of Tex file

END SUBROUTINE AROOPEN_WRITE_COVER_TEX
END INTERFACE
END MODULE MODI_AROOPEN_WRITE_COVER_TEX

!     #############################################################
SUBROUTINE AROOPEN_WRITE_COVER_TEX(KTEX)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################################
!
!!****  *AROOPEN_WRITE_COVER_TEX* - opens cover listing file (in MESONH universe)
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
!!      V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003
!-------------------------------------------------------------------------------
!
USE MODD_IO_SURF_ARO, ONLY : NBLOCK, NLUOUT

IMPLICIT NONE

INTEGER, INTENT(OUT) :: KTEX ! logical unit of Tex file

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',0,ZHOOK_HANDLE)

IF (NBLOCK/=1) THEN
  KTEX = 0
  IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',1,ZHOOK_HANDLE)
  RETURN
END IF

KTEX = NLUOUT

IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',1,ZHOOK_HANDLE)

END SUBROUTINE AROOPEN_WRITE_COVER_TEX
