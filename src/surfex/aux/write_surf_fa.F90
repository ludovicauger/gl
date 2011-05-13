!#########################################################################
!#########################################################################
!#########################################################################
MODULE MODI_ERROR_WRITE_SURF_FA
!
INTERFACE
!
SUBROUTINE ERROR_WRITE_SURF_FA(HREC,KRESP)
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP
END SUBROUTINE ERROR_WRITE_SURF_FA
!
END INTERFACE
!
END MODULE MODI_ERROR_WRITE_SURF_FA
!#########################################################################
!#########################################################################
!#########################################################################
!
!     #############################################################
      SUBROUTINE WRITE_SURFX0_FA(HREC,PFIELD,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK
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
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX0_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) PFIELD



IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX0_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_FA(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_FA
USE MODI_UNPACK_SAME_RANK
!
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_IO_SURF_FA,  ONLY : NUNIT_FA, NMASK, NFULL, CMASK, &
                              LNOCOMPRESS 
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

LOGICAL          :: GKNOWN
INTEGER          :: KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX1_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX1_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
ALLOCATE(ZWORK(NFULL))
CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:))

IF(LNOCOMPRESS)THEN
   CALL FAVEUR(KRESP,NUNIT_FA,KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
   ! -- Pour ecrire sans compactage
   CALL FAGOTE(KRESP,NUNIT_FA,-1,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
   CALL FAIENC(KRESP,NUNIT_FA,'S1D_',0,HREC,ZWORK,.FALSE.)
   ! On remet la valeur par defaut 
   CALL FAGOTE(KRESP,NUNIT_FA,KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
ELSE
   WHERE(ZWORK==XUNDEF)ZWORK=0.0
   CALL FAIENC(KRESP,NUNIT_FA,'S1D_',0,HREC,ZWORK,.FALSE.)        
ENDIF

DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX1_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
!
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX1_FA',1,ZHOOK_HANDLE)
!  
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2_FA(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_FA
USE MODI_UNPACK_SAME_RANK
!
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_IO_SURF_FA, ONLY : NUNIT_FA, NMASK, NFULL, &
                             CMASK, LNOCOMPRESS 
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
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK   ! work array read in the file
CHARACTER(LEN=4)  :: YSUFFIX
CHARACTER(LEN=2)  :: YPATCH
INTEGER :: JL ! loop counter
LOGICAL          :: GKNOWN
INTEGER :: KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX2_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX2_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
ALLOCATE(ZWORK(NFULL,SIZE(PFIELD,2)))

CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:,:))
!
IF(LNOCOMPRESS)THEN
   CALL FAVEUR(KRESP,NUNIT_FA,KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
   ! -- Pour ecrire sans compactage
   CALL FAGOTE(KRESP,NUNIT_FA,-1,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
   DO JL=1,SIZE(ZWORK,2)
      WRITE(YPATCH,'(I2.2)')JL
      YSUFFIX='S'//YPATCH//'_'
      CALL FAIENC(KRESP,NUNIT_FA,YSUFFIX,0,HREC,ZWORK(:,JL),.FALSE.)
   END DO
   ! On remet la valeur par defaut 
   CALL FAGOTE(KRESP,NUNIT_FA,KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL)
ELSE
   WHERE(ZWORK==XUNDEF)ZWORK=0.0
   DO JL=1,SIZE(ZWORK,2)
      WRITE(YPATCH,'(I2.2)')JL
      YSUFFIX='S'//YPATCH//'_'
      CALL FAIENC(KRESP,NUNIT_FA,YSUFFIX,0,HREC,ZWORK(:,JL),.FALSE.)
   END DO
ENDIF


DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX2_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
!
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFX2_FA',1,ZHOOK_HANDLE)
!  
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX2_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0_FA(HREC,KFIELD,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NMASK, CMASK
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
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN0_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) KFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN0_FA',1,ZHOOK_HANDLE)

!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN0_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFN1_FA(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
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
USE MODI_ERROR_WRITE_SURF_FA
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NMASK, NFULL, CMASK
!
USE MODE_GRIDTYPE_GAUSS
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
REAL,    DIMENSION(:), ALLOCATABLE :: WEIGHT 
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN1_FA',0,ZHOOK_HANDLE)
KRESP = 0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN1_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HREC=="-") THEN
  WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
  WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
  WRITE(NUNIT_TXT,FMT='(100I8)',ERR=100) KFIELD

ELSE
  IF (HDIR=='H') THEN
    ALLOCATE(IWORK(NFULL))
    CALL UNPACK_SAME_RANK(NMASK,KFIELD,IWORK(:))
  ELSE
    ALLOCATE(IWORK(KL))
    IWORK = KFIELD
  END IF

  WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
  WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
  WRITE(NUNIT_TXT,FMT='(100I8)',ERR=100) IWORK
  !
  !  
  DEALLOCATE(IWORK)
ENDIF
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN1_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFN1_FA',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN1_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFC0_FA(HREC,HFIELD,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFC0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFC0_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT='(A40)',ERR=100) HFIELD
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFC0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFC0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFC0_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1_FA(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK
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
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL1_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL1_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) OFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL1_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL1_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL1_FA
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0_FA(HREC,OFIELD,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK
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
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL0_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) OFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFL0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL0_FA
!
!     #############################################################
      SUBROUTINE WRITE_SURFT0_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK, NUNIT_FA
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
INTEGER, DIMENSION(3) :: ITDATE
INTEGER               :: IRET
INTEGER               :: IHOUR, IMIN
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT0_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
IF (HREC=='DTCUR') THEN
  IHOUR = NINT(PTIME)/3600
  IMIN  = NINT(PTIME)/60 - IHOUR * 60
  CALL FANDAR(IRET,NUNIT_FA,(/ KYEAR, KMONTH, KDAY, IHOUR, IMIN, 1, 0, 0, 0, 0, 0 /))
END IF
!
ITDATE(1) = KYEAR
ITDATE(2) = KMONTH
ITDATE(3) = KDAY

WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TDATE'
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) ITDATE(:)

!-------------------------------------------------------------------------------
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TIME'
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) PTIME
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT0_FA
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFT2_FA(HREC,KL1,KL2,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, CMASK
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
INTEGER,                      INTENT(IN) :: KL1      ! number of points
INTEGER,                      INTENT(IN) :: KL2      ! 2nd dimension
INTEGER, DIMENSION(KL1,KL2), INTENT(IN)  :: KYEAR    ! year
INTEGER, DIMENSION(KL1,KL2), INTENT(IN)  :: KMONTH   ! month
INTEGER, DIMENSION(KL1,KL2), INTENT(IN)  :: KDAY     ! day
REAL,    DIMENSION(KL1,KL2), INTENT(IN)  :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! comment string

!*      0.2   Declarations of local variables
!
INTEGER, DIMENSION(3,KL1,KL2) :: ITDATE
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT2_FA',0,ZHOOK_HANDLE)
KRESP=0
!
CALL IO_BUFF_n(HREC,'W',GKNOWN)
IF (GKNOWN .AND. LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT2_FA',1,ZHOOK_HANDLE)
IF (GKNOWN) RETURN
!
ITDATE(1,:,:) = KYEAR  (:,:)
ITDATE(2,:,:) = KMONTH (:,:)
ITDATE(3,:,:) = KDAY   (:,:)

WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TDATE'
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) ITDATE(:,:,:)

!-------------------------------------------------------------------------------
!
WRITE(NUNIT_TXT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TIME'
WRITE(NUNIT_TXT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
WRITE(NUNIT_TXT,FMT=*,ERR=100) PTIME

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT2_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_FA:WRITE_SURFT2_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT2_FA
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
SUBROUTINE ERROR_WRITE_SURF_FA(HREC,KRESP)
!
USE MODD_IO_SURF_FA, ONLY : NLUOUT
!
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP

KRESP = -1
!
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'WARNING'
WRITE(NLUOUT,*) '-------'
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'error when writing article', HREC
WRITE(NLUOUT,*) 'default value may be used, who knows ?'
WRITE(NLUOUT,*) ' '

END SUBROUTINE ERROR_WRITE_SURF_FA
