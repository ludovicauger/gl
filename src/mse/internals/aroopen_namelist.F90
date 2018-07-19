!     ################################
MODULE MODI_AROOPEN_NAMELIST
!     ################################
INTERFACE
SUBROUTINE AROOPEN_NAMELIST(HPROGRAM,KLUNAM,HFILE)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN)  :: HFILE    ! ASCII file to open

END SUBROUTINE AROOPEN_NAMELIST
END INTERFACE
END MODULE MODI_AROOPEN_NAMELIST

!     #############################################################
SUBROUTINE AROOPEN_NAMELIST(HPROGRAM,KLUNAM,HFILE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROOPEN_NAMELIST* - opens namelists files for surface (AROME universe)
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
!!      S. Malardel 09-2008 : add PGD Case
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_NAM,      ONLY : CNAM
USE MODD_IO_SURF_ARO, ONLY : CMODE
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN)  :: HFILE    ! ASCII file to open
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
!
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!
!* open namelist
!  -------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROOPEN_NAMELIST',0,ZHOOK_HANDLE)
IF (LEN_TRIM(HFILE)>0) THEN
  CNAM = HFILE
ELSE IF (CMODE=='PGD   ') THEN
    WRITE(CNAM,FMT='(A7,I1,A20)') 'PRE_PGD',1,'.nam                '
ELSE IF (CMODE=='PRE   ') THEN
    WRITE(CNAM,FMT='(A8,I1,A19)') 'PRE_REAL',1,'.nam               '
ELSE
    WRITE(CNAM,FMT='(A5,I1,A22)') 'EXSEG',1,'.nam                  '
ENDIF
!
KLUNAM=39
OPEN(KLUNAM,FILE=CNAM,IOSTAT=IRESP,ACTION='READ', &
             FORM="FORMATTED",POSITION="REWIND")
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROOPEN_NAMELIST',1,ZHOOK_HANDLE)
END SUBROUTINE AROOPEN_NAMELIST
