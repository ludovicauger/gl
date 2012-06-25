!##################
MODULE MODI_WRITE_SURF
!##################
!
  INTERFACE WRITE_SURF
!
     SUBROUTINE WRITE_SURFX0(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT)
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! calling program
CHARACTER(LEN=*),  INTENT(IN) :: HREC     ! name of the article to be written
REAL,              INTENT(IN) :: PFIELD   ! real scalar to be written
INTEGER,           INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears 
CHARACTER(LEN=100),INTENT(IN) :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFX0
!
     SUBROUTINE WRITE_SURFX1(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT,HDIR)
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
REAL, DIMENSION(:), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
END SUBROUTINE WRITE_SURFX1
!
!
     SUBROUTINE WRITE_SURFX2(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT,HDIR)
CHARACTER(LEN=6),     INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),     INTENT(IN)  :: HREC     ! name of the article to be written
REAL, DIMENSION(:,:), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,              INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),   INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
END SUBROUTINE WRITE_SURFX2
!
!
     SUBROUTINE WRITE_SURFN0(HPROGRAM,HREC,KFIELD,KRESP,HCOMMENT)
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
INTEGER,            INTENT(IN)  :: KFIELD   ! integer to be written
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFN0
!
!
     SUBROUTINE WRITE_SURFN1(HPROGRAM,HREC,KFIELD,KRESP,HCOMMENT,HDIR)
CHARACTER(LEN=6),      INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),      INTENT(IN)  :: HREC     ! name of the article to be written
INTEGER, DIMENSION(:), INTENT(IN)  :: KFIELD   ! integer to be written
INTEGER,               INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),    INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
END SUBROUTINE WRITE_SURFN1

!
     SUBROUTINE WRITE_SURFC0(HPROGRAM,HREC,HFIELD,KRESP,HCOMMENT)
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),    INTENT(IN)  :: HREC     ! name of the article to be written
CHARACTER(LEN=*),    INTENT(IN)  :: HFIELD   ! caracter to be written
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFC0
!
      SUBROUTINE WRITE_SURFL1(HPROGRAM,HREC,OFIELD,KRESP,HCOMMENT,HDIR)
CHARACTER(LEN=6),      INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),      INTENT(IN)  :: HREC     ! name of the article to be written
LOGICAL, DIMENSION(:), INTENT(IN)  :: OFIELD   ! array containing the data field
INTEGER,               INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),    INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
END SUBROUTINE WRITE_SURFL1
!
      SUBROUTINE WRITE_SURFL0(HPROGRAM,HREC,OFIELD,KRESP,HCOMMENT)
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
LOGICAL,            INTENT(IN)  :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFL0
!
!
      SUBROUTINE WRITE_SURFT0(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME),   INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFT0
!
      SUBROUTINE WRITE_SURFT1(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME), DIMENSION(:), INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFT1
!
      SUBROUTINE WRITE_SURFT2(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME), DIMENSION(:,:), INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
END SUBROUTINE WRITE_SURFT2
!
END INTERFACE
!
END MODULE MODI_WRITE_SURF
!
!     #############################################################
      SUBROUTINE WRITE_SURFX0(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEX0* - routine to write a real scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEX0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! calling program
CHARACTER(LEN=*),  INTENT(IN) :: HREC     ! name of the article to be written
REAL,              INTENT(IN) :: PFIELD   ! real scalar to be written
INTEGER,           INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears 
CHARACTER(LEN=100),INTENT(IN) :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX0',0,ZHOOK_HANDLE)
YREC = HREC
!-------------------------------------------------------------------------------
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX0',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFX0_MNH(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFX0_OL(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFX0_ASC(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFX0_TXT(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFX0_BIN(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFX0_ARO(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFX0_FA(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFX0_LFI(YREC,PFIELD,KRESP,HCOMMENT)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX0',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX0
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX1 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
REAL, DIMENSION(:), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER            :: IL
CHARACTER(LEN=1)   :: YDIR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX1',0,ZHOOK_HANDLE)
YREC = HREC
YDIR = 'H'
IF (PRESENT(HDIR)) YDIR = HDIR
IL = SIZE(PFIELD)
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX1',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFX1_MNH(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  IF (YREC=='time') THEN
    CALL WRITE_SURFX1_TIME_OL(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
  ELSE
    CALL WRITE_SURFX1_OL(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
  ENDIF
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFX1_ASC(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFX1_TXT(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFX1_BIN(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFX1_ARO(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFX1_FA(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFX1_LFI(YREC,IL,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX1',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2(HPROGRAM,HREC,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX2 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),     INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),     INTENT(IN)  :: HREC     ! name of the article to be written
REAL, DIMENSION(:,:), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,              INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),   INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER            :: IL1
INTEGER            :: IL2
CHARACTER(LEN=1)   :: YDIR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX2',0,ZHOOK_HANDLE)
YREC = HREC
YDIR = 'H'
IF (PRESENT(HDIR)) YDIR = HDIR
IL1  = SIZE(PFIELD,1)
IL2  = SIZE(PFIELD,2)
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX2',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
!
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFX2_MNH(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFX2_OL(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFX2_ASC(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFX2_TXT(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFX2_BIN(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFX2_ARO(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFX2_FA(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFX2_LFI(YREC,IL1,IL2,PFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFX2',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX2
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0(HPROGRAM,HREC,KFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEN0* - routine to write an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEN0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
INTEGER,            INTENT(IN)  :: KFIELD   ! integer to be written
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN0',0,ZHOOK_HANDLE)
YREC = HREC
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN0',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFN0_MNH(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFN0_OL(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFN0_ASC(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFN0_TXT(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFN0_BIN(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFN0_ARO(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFN0_FA(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFN0_LFI(YREC,KFIELD,KRESP,HCOMMENT)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN0',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN0

!     #############################################################
      SUBROUTINE WRITE_SURFN1(HPROGRAM,HREC,KFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEN0* - routine to write an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEN0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),      INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),      INTENT(IN)  :: HREC     ! name of the article to be written
INTEGER, DIMENSION(:), INTENT(IN)  :: KFIELD   ! integer to be written
INTEGER,               INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),    INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER            :: IL
CHARACTER(LEN=1)   :: YDIR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN1',0,ZHOOK_HANDLE)
YREC = HREC
YDIR = 'H'
IF (PRESENT(HDIR)) YDIR = HDIR
IL = SIZE(KFIELD)
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN1',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------

IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFN1_MNH(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFN1_OL(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFN1_ASC(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFN1_TXT(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFN1_BIN(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFN1_ARO(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFN1_FA(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFN1_LFI(YREC,IL,KFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFN1',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN1

!
!     #############################################################
      SUBROUTINE WRITE_SURFC0(HPROGRAM,HREC,HFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEC0* - routine to write an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEC0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),    INTENT(IN)  :: HREC     ! name of the article to be written
CHARACTER(LEN=*),    INTENT(IN)  :: HFIELD   ! caracter to be written
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
CHARACTER(LEN=40)  :: YFIELD
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFC0',0,ZHOOK_HANDLE)
YREC = HREC
YFIELD = "                                        "
YFIELD(1:LEN(HFIELD)) = HFIELD
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFC0',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFC0_MNH(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFC0_OL(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFC0_ASC(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFC0_TXT(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFC0_BIN(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFC0_ARO(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFC0_FA(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFC0_LFI(YREC,YFIELD,KRESP,HCOMMENT)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFC0',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFC0
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1(HPROGRAM,HREC,OFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEL1* - routine to write a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEL1 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),      INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),      INTENT(IN)  :: HREC     ! name of the article to be written
LOGICAL, DIMENSION(:), INTENT(IN)  :: OFIELD   ! array containing the data field
INTEGER,               INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),    INTENT(IN)  :: HCOMMENT ! Comment string
CHARACTER(LEN=1),OPTIONAL,INTENT(IN)  :: HDIR ! type of field :
!                                             ! 'H' : field with
!                                             !       horizontal spatial dim.
!                                             ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER            :: IL
CHARACTER(LEN=1)   :: YDIR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL1',0,ZHOOK_HANDLE)
YREC = HREC
YDIR = 'H'
IF (PRESENT(HDIR)) YDIR = HDIR
IL   = SIZE(OFIELD)
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL1',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------

IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFL1_MNH(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFL1_OL(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFL1_ASC(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFL1_TXT(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFL1_BIN(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFL1_ARO(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFL1_FA(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFL1_LFI(YREC,IL,OFIELD,KRESP,HCOMMENT,YDIR)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL1',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL1
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0(HPROGRAM,HREC,OFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEL0* - routine to write a logical
!!
!!    PURPOSE
!!    -------
!
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
LOGICAL,            INTENT(IN)  :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL0',0,ZHOOK_HANDLE)
YREC = HREC
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL0',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFL0_MNH(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFL0_OL(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFL0_ASC(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFL0_TXT(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFL0_BIN(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFL0_ARO(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFL0_FA(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFL0_LFI(YREC,OFIELD,KRESP,HCOMMENT)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFL0',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL0
!     #############################################################
      SUBROUTINE WRITE_SURFT0(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITET0* - routine to write a MESO-NH date_time scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITET0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      V. MASSON      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     18/08/97
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME),   INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
REAL    :: ZTIME
INTEGER :: IDAY
INTEGER :: IMONTH
INTEGER :: IYEAR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT0',0,ZHOOK_HANDLE)
YREC = HREC
!
IYEAR  = TFIELD%TDATE%YEAR
IMONTH = TFIELD%TDATE%MONTH
IDAY   = TFIELD%TDATE%DAY
ZTIME  = TFIELD%TIME
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT0',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL WRITE_SURFT0_MNH(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='OFFLIN') THEN
  CALL WRITE_SURFT0_OL(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFT0_ASC(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFT0_TXT(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFT0_BIN(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL WRITE_SURFT0_ARO(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFT0_FA(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL WRITE_SURFT0_LFI(YREC,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT0',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT0
!
!     #############################################################
      SUBROUTINE WRITE_SURFT1(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READT2* - routine to read a MESO-NH date_time array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT1 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     18/08/97
!!      G. TANGUY :  CALL WRITE_SURFT1_MNH                           03/03/09
!! 
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME), DIMENSION(:), INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER :: IL1
REAL , DIMENSION(:), ALLOCATABLE   :: ZTIME
INTEGER, DIMENSION(:), ALLOCATABLE :: IDAY
INTEGER, DIMENSION(:), ALLOCATABLE :: IMONTH
INTEGER, DIMENSION(:), ALLOCATABLE :: IYEAR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT1',0,ZHOOK_HANDLE)
YREC = HREC
!
IL1  = SIZE(TFIELD,1)
!
ALLOCATE(ZTIME (IL1))
ALLOCATE(IDAY  (IL1))
ALLOCATE(IMONTH(IL1))
ALLOCATE(IYEAR (IL1))
!
IYEAR (:) = TFIELD(:)%TDATE%YEAR
IMONTH(:) = TFIELD(:)%TDATE%MONTH
IDAY  (:) = TFIELD(:)%TDATE%DAY
ZTIME (:) = TFIELD(:)%TIME
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT1',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
   !G .TANGUY 03/2009
   !CALL ABOR1_SFX('WRITE_SURFT1: NOT AVAILABLE FOR MESONH')
   CALL WRITE_SURFT1_MNH(YREC,IL1,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
!IF (HPROGRAM=='OFFLIN') THEN
!  CALL ABOR1_SFX('WRITE_SURFT1: NOT AVAILABLE FOR OFFLIN')
!ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFT1_ASC(YREC,IL1,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
!plm IF (HPROGRAM=='TEXTE ') THEN
!plm   CALL WRITE_SURFT1_TXT(YREC,IL1,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
!plm ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL ABOR1_SFX('WRITE_SURFT1: NOT AVAILABLE FOR AROME')
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL ABOR1_SFX('WRITE_SURFT1: NOT AVAILABLE FOR FA')
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL ABOR1_SFX('WRITE_SURFT1: NOT AVAILABLE FOR LFI')
ENDIF
!
DEALLOCATE(ZTIME)
DEALLOCATE(IDAY)
DEALLOCATE(IMONTH)
DEALLOCATE(IYEAR)
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT1',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT1
!
!     #############################################################
      SUBROUTINE WRITE_SURFT2(HPROGRAM,HREC,TFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITET2* - routine to write a MESO-NH date_time array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITET2 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     18/08/97
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODD_TYPE_DATE_SURF
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be written
TYPE (DATE_TIME), DIMENSION(:,:), INTENT(IN)  :: TFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)  :: YREC
INTEGER :: IL1, IL2
REAL , DIMENSION(:,:), ALLOCATABLE   :: ZTIME
INTEGER, DIMENSION(:,:), ALLOCATABLE :: IDAY
INTEGER, DIMENSION(:,:), ALLOCATABLE :: IMONTH
INTEGER, DIMENSION(:,:), ALLOCATABLE :: IYEAR
LOGICAL :: LNOWRITE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT2',0,ZHOOK_HANDLE)
YREC = HREC
!
IL1  = SIZE(TFIELD,1)
IL2  = SIZE(TFIELD,2)
!
ALLOCATE(ZTIME (IL1,IL2))
ALLOCATE(IDAY  (IL1,IL2))
ALLOCATE(IMONTH(IL1,IL2))
ALLOCATE(IYEAR (IL1,IL2))
!
IYEAR (:,:) = TFIELD(:,:)%TDATE%YEAR
IMONTH(:,:) = TFIELD(:,:)%TDATE%MONTH
IDAY  (:,:) = TFIELD(:,:)%TDATE%DAY
ZTIME (:,:) = TFIELD(:,:)%TIME
!
CALL TEST_RECORD_LEN(HPROGRAM,YREC,LNOWRITE)
IF(LNOWRITE.AND. LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT2',1,ZHOOK_HANDLE)
IF(LNOWRITE)RETURN
!
!-------------------------------------------------------------------------------
!
IF (HPROGRAM=='MESONH') THEN
  CALL ABOR1_SFX('WRITE_SURFT2: NOT AVAILABLE FOR MESONH')
ENDIF
!
!IF (HPROGRAM=='OFFLIN') THEN
!  CALL ABOR1_SFX('WRITE_SURFT2: NOT AVAILABLE FOR OFFLIN')
!ENDIF
!
IF (HPROGRAM=='ASCII ') THEN
  CALL WRITE_SURFT2_ASC(YREC,IL1,IL2,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='TEXTE ') THEN
  CALL WRITE_SURFT2_TXT(YREC,IL1,IL2,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='BINARY') THEN
  CALL WRITE_SURFT2_BIN(YREC,IL1,IL2,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='AROME ') THEN
  CALL ABOR1_SFX('WRITE_SURFT2: NOT AVAILABLE FOR AROME')
ENDIF
!
IF (HPROGRAM=='FA    ') THEN
  CALL WRITE_SURFT2_FA(YREC,IL1,IL2,IYEAR,IMONTH,IDAY,ZTIME,KRESP,HCOMMENT)
ENDIF
!
IF (HPROGRAM=='LFI   ') THEN
  CALL ABOR1_SFX('WRITE_SURFT2: NOT AVAILABLE FOR LFI')
ENDIF
!
DEALLOCATE(ZTIME)
DEALLOCATE(IDAY)
DEALLOCATE(IMONTH)
DEALLOCATE(IYEAR)
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:WRITE_SURFT2',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT2
!
!-------------------------------------------------------------------------------
SUBROUTINE TEST_RECORD_LEN(HPROGRAM,HREC,ONOWRITE)
!
USE MODI_GET_LUOUT
USE MODD_DIAG_SURF_ATM_n,  ONLY : LSELECT, CSELECT
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! calling program
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be written
LOGICAL,            INTENT(OUT) :: ONOWRITE ! flag for article to be written
!
INTEGER :: IFIELD,JFIELD
INTEGER :: ILUOUT  ! listing logical unit
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:TEST_RECORD_LEN',0,ZHOOK_HANDLE)
IF (LEN_TRIM(HREC)>12) THEN
  CALL GET_LUOUT(HPROGRAM,ILUOUT)
  WRITE(ILUOUT,*) '----------------------------------------------'
  WRITE(ILUOUT,*) 'Error occured when writing a field            '
  WRITE(ILUOUT,*) 'The name of the field is too long             '
  WRITE(ILUOUT,*) 'The name must not be longer than 12 characters'
  WRITE(ILUOUT,*) 'Please shorten the name of your field         '
  WRITE(ILUOUT,FMT='(A32,A16,A1)') ' The field name currently is : "',HREC,'"'
  WRITE(ILUOUT,*) '----------------------------------------------'
  CALL ABOR1_SFX('TEST_RECORD_LEN: FIELD NAME TOO LONG --> '//HREC)
END IF
!
! if output fields selection is active, test if this field is to be written
IF (LSELECT)  THEN
   IFIELD=COUNT(CSELECT /= '            ')
   ONOWRITE=.TRUE.
   DO JFIELD=1,IFIELD
      IF ( TRIM(CSELECT(JFIELD))==TRIM(HREC) ) THEN
         ONOWRITE=.FALSE.
      ENDIF
   ENDDO
ELSE
   ONOWRITE=.FALSE.
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_SURF:TEST_RECORD_LEN',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE TEST_RECORD_LEN
