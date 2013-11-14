!     ######spl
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
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO, ONLY : COUT, NBLOCK
!
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(OUT) :: KTEX ! logical unit of Tex file
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP
CHARACTER(LEN=20) :: YTEX           ! name of tex file
!-------------------------------------------------------------------------------
!
!*       1.     Prints of cover parameters in a tex file only for first NPROMA block
!               --------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',0,ZHOOK_HANDLE)
IF (NBLOCK/=1) THEN
  KTEX = 0
  IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',1,ZHOOK_HANDLE)
  RETURN
END IF
!
!-------------------------------------------------------------------------------
!
!*       2.     Prints of cover parameters in a tex file
!               ----------------------------------------
!
YTEX='class_cover_data.tex'
CALL FMATTR(YTEX,COUT,KTEX,IRESP)

OPEN(unit=KTEX,file=YTEX,iostat=IRESP,action='WRITE', &
             form='FORMATTED',position="REWIND")
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROOPEN_WRITE_COVER_TEX',1,ZHOOK_HANDLE)
END SUBROUTINE AROOPEN_WRITE_COVER_TEX
