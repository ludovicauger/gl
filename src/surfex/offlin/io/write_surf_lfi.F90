!#########################################################################
!#########################################################################
!#########################################################################
MODULE MODI_ERROR_WRITE_SURF_LFI
!
INTERFACE
  SUBROUTINE ERROR_WRITE_SURF_LFI(HREC,KRESP)
  CHARACTER(LEN=*), INTENT(IN) :: HREC
  INTEGER,          INTENT(IN) :: KRESP
  END SUBROUTINE ERROR_WRITE_SURF_LFI
END INTERFACE
!
END MODULE MODI_ERROR_WRITE_SURF_LFI
!#########################################################################
!#########################################################################
!#########################################################################
!
!     #############################################################
      SUBROUTINE WRITE_SURFX0_LFI(HREC,PFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  * - routine to write a real scalar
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI

!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN) :: HREC     ! name of the article to be read
REAL,               INTENT(IN) :: PFIELD   ! the real scalar to be read
INTEGER,            INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN) :: HCOMMENT ! comment string
!
!*      0.2   Declarations of local variables
!
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX0_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX0_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,1,PFIELD,4,100,HCOMMENT,KRESP)
!
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX0_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX0_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_LFI(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to fill a write 1D array for the externalised surface 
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
!!      V. Masson      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      T. Aspelien    Write default undefined value to lfi file      09/2011
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, NMASK, NFULL, &
                                     LMNH_COMPATIBLE 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN) :: KL       ! number of points
REAL, DIMENSION(KL), INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK   ! work array read in the file
REAL                              :: ZUNDEF  ! default value

LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX1_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX1_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HDIR=='H') THEN
  ALLOCATE(ZWORK(NFULL))
  CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:))
  CALL GET_SURF_UNDEF(ZUNDEF)
  !WHERE(ZWORK==ZUNDEF) ZWORK=999.
  IF (.NOT. LMNH_COMPATIBLE) THEN
    CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,NFULL,ZWORK,4,100,HCOMMENT,KRESP)
  ELSE
    CALL WRITE_IN_LFI_X1_FOR_MNH(HREC,NFULL,ZWORK,KRESP,HCOMMENT,HDIR)
  END IF
  DEALLOCATE(ZWORK)
ELSE
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(PFIELD),PFIELD,4,100,HCOMMENT,KRESP)
END IF
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX1_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2_LFI(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to fill a write 2D array for the externalised surface 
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
!!      V. Masson      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      T. Aspelien    Write default undefined value to lfi file      09/2011
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, NMASK, NFULL, &
                                     LMNH_COMPATIBLE 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN) :: KL1      ! number of points
INTEGER,                  INTENT(IN) :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),         INTENT(IN) :: HDIR     ! type of field :
                                                 ! 'H' : field with
                                                 !       horizontal spatial dim.
                                                 ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
! 
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZWORK   ! work array read in the file
REAL                                :: ZUNDEF  ! default value
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX2_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX2_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HDIR=='H') THEN
  ALLOCATE(ZWORK(NFULL,SIZE(PFIELD,2)))
  CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:,:))
  CALL GET_SURF_UNDEF(ZUNDEF)
  !WHERE(ZWORK==ZUNDEF) ZWORK=999.
  IF (.NOT. LMNH_COMPATIBLE) THEN
    CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(ZWORK),ZWORK,4,100,HCOMMENT,KRESP)
  ELSE
    CALL WRITE_IN_LFI_X2_FOR_MNH(HREC,NFULL,KL2,ZWORK,KRESP,HCOMMENT,HDIR)
  END IF
  DEALLOCATE(ZWORK)
ELSE
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(PFIELD),PFIELD,4,100,HCOMMENT,KRESP)
END IF
!  
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFX2_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX2_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0_LFI(HREC,KFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  * - routine to write an integer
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, &
                                     LMNH_COMPATIBLE, NIU, NIB, NIE, NJU, NJB, NJE 
!
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN) :: KFIELD   ! the integer to be read
INTEGER,            INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN) :: HCOMMENT ! comment string
!
!*      0.2   Declarations of local variables
!
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN0_LFI',0,ZHOOK_HANDLE)
KRESP=0
!
IF (LMNH_COMPATIBLE .AND. HREC=='IMAX') THEN
  NIU = KFIELD+2
  NIB = 2
  NIE = KFIELD+1
END IF
IF (LMNH_COMPATIBLE .AND. HREC=='JMAX') THEN
  NJU = KFIELD+2
  NJB = 2
  NJE = KFIELD+1
END IF
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN0_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,1,KFIELD,4,100,HCOMMENT,KRESP)
!
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN0_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN0_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFN1_LFI(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to write an integer array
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, NMASK, NFULL
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN) :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(IN) :: KFIELD   ! the integer to be read
INTEGER,                INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),       INTENT(IN) :: HDIR     ! type of field :
                                               ! 'H' : field with
                                               !       horizontal spatial dim.
                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER, DIMENSION(:), ALLOCATABLE :: IWORK  ! work array read in the file
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN1_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN1_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HDIR=='H') THEN
  ALLOCATE(IWORK(NFULL))
  CALL UNPACK_SAME_RANK(NMASK,KFIELD,IWORK(:))
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,NFULL,IWORK,4,100,HCOMMENT,KRESP)
  DEALLOCATE(IWORK)
ELSE
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(KFIELD),KFIELD,4,100,HCOMMENT,KRESP)
END IF
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFN1_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN1_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFC0_LFI(HREC,HFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  * - routine to write a character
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, LMNH_COMPATIBLE, LCARTESIAN
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(IN)  :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT  ! comment string
!
!*      0.2   Declarations of local variables
!
LOGICAL          :: GKNOWN
LOGICAL          :: GCARTESIAN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFC0_LFI',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFC0_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,1,HFIELD,4,100,HCOMMENT,KRESP)
!
IF (HREC=="GRID_TYPE") LMNH_COMPATIBLE = (HFIELD=="CARTESIAN " .OR. HFIELD=="CONF PROJ ")
IF (HREC=="GRID_TYPE" .AND. LMNH_COMPATIBLE) LCARTESIAN=(HFIELD=="CARTESIAN ")
!
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFC0_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFC0_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1_LFI(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to write a logical array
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN) :: KL       ! number of points
LOGICAL, DIMENSION(KL), INTENT(IN) :: OFIELD   ! array containing the data field
INTEGER,                INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),       INTENT(IN) :: HDIR     ! type of field :
                                               ! 'H' : field with
                                               !       horizontal spatial dim.
                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER :: ILUOUT ! listing logical unit
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL1_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL1_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HDIR=='H') THEN
  CALL GET_LUOUT('LFI   ',ILUOUT)
  WRITE(ILUOUT,*) 'Error: 1D logical vector for writing on an horizontal grid:'
  WRITE(ILUOUT,*) 'this option is not coded in WRITE_SURFL1_LFI'
  CALL ABOR1_SFX('WRITE_SURF_LFI: 1D LOGICAL VECTOR FOR WRITING NOT CODED IN WRITE_SURFL1_LFI')
ELSE
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(OFIELD),OFIELD,4,100,HCOMMENT,KRESP)
END IF
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL1_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL1_LFI
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0_LFI(HREC,OFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  * - routine to write a logical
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
!!      V. Masson      *METEO-FRANCE*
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN) :: HREC     ! name of the article to be read
LOGICAL,            INTENT(IN) :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN) :: HCOMMENT ! comment string
!
!*      0.2   Declarations of local variables
!
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL0_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL0_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,1,OFIELD,4,100,HCOMMENT,KRESP)
!
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFL0_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL0_LFI
!
!     #############################################################
      SUBROUTINE WRITE_SURFT0_LFI(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  * - routine to write a date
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
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KYEAR    ! year
INTEGER,            INTENT(IN)  :: KMONTH   ! month
INTEGER,            INTENT(IN)  :: KDAY     ! day
REAL,               INTENT(IN)  :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! comment string

!*      0.2   Declarations of local variables
!
CHARACTER(LEN=16)     :: YREC     ! Name of the article to be written
INTEGER, DIMENSION(3) :: ITDATE
INTEGER               :: IRET
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFT0_LFI',0,ZHOOK_HANDLE)
KRESP=0
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFT0_LFI',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
ITDATE(1) = KYEAR
ITDATE(2) = KMONTH
ITDATE(3) = KDAY
!
YREC=TRIM(HREC)//'%TDATE'
CALL FMWRIT(CFILEOUT_LFI,YREC,CLUOUT_LFI,3,ITDATE,4,100,HCOMMENT,KRESP)
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
!
YREC=TRIM(HREC)//'%TIME'
CALL FMWRIT(CFILEOUT_LFI,YREC,CLUOUT_LFI,1,PTIME,4,100,HCOMMENT,KRESP)
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_SURFT0_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT0_LFI
!
!
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
SUBROUTINE ERROR_WRITE_SURF_LFI(HREC,KRESP)
!
USE MODD_IO_SURF_LFI, ONLY : NLUOUT
!
CHARACTER(LEN=*), INTENT(IN):: HREC
INTEGER,          INTENT(IN):: KRESP

IF (KRESP==0) RETURN
!
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'WARNING'
WRITE(NLUOUT,*) '-------'
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'error when writing article', HREC
WRITE(NLUOUT,*) 'KRESP = ', KRESP
WRITE(NLUOUT,*) ' '

END SUBROUTINE ERROR_WRITE_SURF_LFI

!
!     #############################################################
      SUBROUTINE WRITE_IN_LFI_X1_FOR_MNH(HREC,KL1,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to fill a write 2D array for the externalised surface 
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
!!      V. Masson      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      T. Aspelien    Write default undefined value to lfi file      09/2011
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, &
                                     NIU, NIB, NIE, NJU, NJB, NJE 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN) :: KL1      ! number of points
REAL, DIMENSION(KL1),     INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),         INTENT(IN) :: HDIR     ! type of field :
                                                 ! 'H' : field with
                                                 !       horizontal spatial dim.
                                                 ! '-' : no horizontal dim.
REAL                                 :: ZUNDEF
!
!*      0.2   Declarations of local variables
! 
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK2D ! work array read in a MNH file
INTEGER :: JI, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_X1_FOR_MNH',0,ZHOOK_HANDLE)
ALLOCATE(ZWORK2D(NIU,NJU))
CALL GET_SURF_UNDEF(ZUNDEF)
ZWORK2D=ZUNDEF
!ZWORK2D(:,:) = 999.
DO JJ=1,NJE-NJB+1
  DO JI=1,NIE-NIB+1
    ZWORK2D(NIB+JI-1,NJB+JJ-1) = PFIELD(JI+(NIE-NIB+1)*(JJ-1))
  END DO
END DO
IF (HREC=='XX' .OR. HREC=='YY' .OR. HREC=='DX' .OR. HREC=='DY') THEN
  CALL WRITE_IN_LFI_XYCOOR_FOR_MNH
ELSE
  CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(ZWORK2D),ZWORK2D,4,100,HCOMMENT,KRESP)
END IF
DEALLOCATE(ZWORK2D)
!  
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_X1_FOR_MNH',1,ZHOOK_HANDLE)
!
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
CONTAINS
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
SUBROUTINE WRITE_IN_LFI_XYCOOR_FOR_MNH
!----------------------------------------------------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK1D! 1D work array read in the file
CHARACTER(LEN=20)   :: YREC
INTEGER             :: ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!----------------------------------------------------------------------------
!
!! writing of a 1D field in the file
  IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',0,ZHOOK_HANDLE)

  IF (HREC=='XX' .OR. HREC=='DX') THEN
    YREC = 'XHAT'
    ILEN = NIU
  ELSEIF (HREC=='YY' .OR. HREC=='DY') THEN
    YREC = 'YHAT'
    ILEN = NJU
  END IF

  SELECT CASE(HREC)
    CASE('DX              ')
      IF (NIB/=NIE .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',1,ZHOOK_HANDLE)
      IF (NIB/=NIE) RETURN
      ALLOCATE(ZWORK1D(NIU))
      ZWORK1D(:) = 0.
      ZWORK1D(1) = - ZWORK2D(NIB,NJB)*0.5  ! 1D case
      ZWORK1D(2) =   ZWORK2D(NIB,NJB)*0.5
      ZWORK1D(3) =   ZWORK2D(NIB,NJB)*1.5
    CASE('XX              ')
      IF (NIB==NIE .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',1,ZHOOK_HANDLE)
      IF (NIB==NIE) RETURN
      ALLOCATE(ZWORK1D(NIU))
      ZWORK1D(:) = 0.
      ZWORK1D(NIB+1:NIE) = 0.5 * ZWORK2D(NIB:NIE-1,NJB) + 0.5 * ZWORK2D(NIB+1:NIE,NJB)
      ZWORK1D(NIB)       = 1.5 * ZWORK2D(NIB      ,NJB) - 0.5 * ZWORK2D(NIB+1    ,NJB)
      ZWORK1D(NIB-1)     = 2.  * ZWORK1D(NIB)   - ZWORK1D(NIB+1)
      ZWORK1D(NIE+1)     = 2.  * ZWORK1D(NIE)   - ZWORK1D(NIE-1)

    CASE('DY              ')
      IF (NJB/=NJE .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',1,ZHOOK_HANDLE)
      IF (NJB/=NJE) RETURN
      ALLOCATE(ZWORK1D(NJU))
      ZWORK1D(:) = 0.
      ZWORK1D(1) = - ZWORK2D(NIB,NJB)*0.5  ! 1D or 2D case
      ZWORK1D(2) =   ZWORK2D(NIB,NJB)*0.5
      ZWORK1D(3) =   ZWORK2D(NIB,NJB)*1.5
    CASE('YY              ')
      IF (NJB==NJE .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',1,ZHOOK_HANDLE)
      IF (NJB==NJE) RETURN
      ALLOCATE(ZWORK1D(NJU))
      ZWORK1D(:) = 0.
      ZWORK1D(NJB+1:NJE) = 0.5 * ZWORK2D(NIB,NJB:NJE-1) + 0.5 * ZWORK2D(NIB,NJB+1:NJE)
      ZWORK1D(NJB)       = 1.5 * ZWORK2D(NIB,NJB      ) - 0.5 * ZWORK2D(NIB,NJB+1    )
      ZWORK1D(NJB-1)     = 2. * ZWORK1D(NJB)   - ZWORK1D(NJB+1)
      ZWORK1D(NJE+1)     = 2. * ZWORK1D(NJE)   - ZWORK1D(NJE-1)

  END SELECT
!
  CALL FMWRIT(CFILEOUT_LFI,YREC,CLUOUT_LFI,ILEN,ZWORK1D,4,100,HCOMMENT,KRESP)
  CALL ERROR_WRITE_SURF_LFI(YREC,KRESP)
!
  DEALLOCATE(ZWORK1D)
  IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_LFI:WRITE_IN_LFI_XYCOOR_FOR_MNH',1,ZHOOK_HANDLE)
!
END SUBROUTINE WRITE_IN_LFI_XYCOOR_FOR_MNH
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_IN_LFI_X1_FOR_MNH
!
!     #############################################################
      SUBROUTINE WRITE_IN_LFI_X2_FOR_MNH(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  * - routine to fill a write 2D array for the externalised surface 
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
!!      V. Masson      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      T. Aspelien    Write default undefined value to lfi file      09/2011
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
USE MODI_ERROR_WRITE_SURF_LFI
!
USE MODD_IO_SURF_LFI,        ONLY : CFILEOUT_LFI, CLUOUT_LFI, &
                                     NIU, NIB, NIE, NJU, NJB, NJE 

!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN) :: KL1      ! number of points
INTEGER,                  INTENT(IN) :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN) :: HCOMMENT ! comment string
CHARACTER(LEN=1),         INTENT(IN) :: HDIR     ! type of field :
                                                 ! 'H' : field with
                                                 !       horizontal spatial dim.
                                                 ! '-' : no horizontal dim.
REAL                                 :: ZUNDEF
!
!*      0.2   Declarations of local variables
! 
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWORK3D ! work array read in a MNH file
INTEGER :: JI, JJ
!-------------------------------------------------------------------------------
!
ALLOCATE(ZWORK3D(NIU,NJU,SIZE(PFIELD,2)))
CALL GET_SURF_UNDEF(ZUNDEF)
ZWORK3D=ZUNDEF
!ZWORK3D(:,:,:) = 999.
DO JJ=1,NJE-NJB+1
  DO JI=1,NIE-NIB+1
    ZWORK3D(NIB+JI-1,NJB+JJ-1,:) = PFIELD(JI+(NIE-NIB+1)*(JJ-1),:)
  END DO
END DO
CALL FMWRIT(CFILEOUT_LFI,HREC,CLUOUT_LFI,SIZE(ZWORK3D),ZWORK3D,4,100,HCOMMENT,KRESP)
DEALLOCATE(ZWORK3D)
!  
CALL ERROR_WRITE_SURF_LFI(HREC,KRESP)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_IN_LFI_X2_FOR_MNH
