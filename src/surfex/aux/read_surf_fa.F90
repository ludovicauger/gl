!#########################################################################
!#########################################################################
!#########################################################################
MODULE MODI_ERROR_READ_SURF_FA
!
INTERFACE
!
SUBROUTINE ERROR_READ_SURF_FA(HREC,KRESP)
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP
END SUBROUTINE ERROR_READ_SURF_FA
!
END INTERFACE
!
END MODULE MODI_ERROR_READ_SURF_FA
!#########################################################################
!#########################################################################
!#########################################################################
!
!     #############################################################
      SUBROUTINE READ_SURFX0_FA(HREC,PFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READX0* - routine to read a real scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READX0 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16), INTENT(IN)  :: HREC     ! name of the article to be read
REAL,              INTENT(OUT) :: PFIELD   ! the real scalar to be read
INTEGER,           INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
LOGICAL :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) PFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFX0_FA
!
!     #############################################################
      SUBROUTINE READ_SURFX1_FA(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *READX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX1 is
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
USE MODI_ERROR_READ_SURF_FA
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_FA, NLUOUT, NMASK, NFULL, NFULL_EXT, &
                                    NDGL, NDLON, NDGUX, NDLUX 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN)  :: KL       ! number of points
REAL, DIMENSION(KL), INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),    INTENT(IN)  :: HDIR     ! type of field :
                                             ! 'H' : field with
                                             !       horizontal spatial dim.
                                             ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
LOGICAL                           :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
CHARACTER(LEN=3) :: CDPREF
CHARACTER(LEN=13) :: CDSUFF
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK   ! work array read in the file
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK2
INTEGER ::  I,J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!
 IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX1_FA',0,ZHOOK_HANDLE)
 KRESP=0
!
 ALLOCATE(ZWORK(NFULL))
 ALLOCATE(ZWORK2(NFULL_EXT))
 CDPREF=HREC(1:3)
 CDSUFF=HREC(4:16) 
!
 IF (CDPREF=='CLS' .OR. CDPREF=='SUR' .OR. CDPREF=='PRO' .OR. CDPREF=='ATM') THEN
   CALL FACILE(KRESP,NUNIT_FA,HREC(1:4),0,HREC(5:16),ZWORK2,.FALSE.)
   DO J=1,NDGUX
     DO I=1,NDLUX
       ZWORK((J-1)*NDLUX + I) = ZWORK2((J-1)*NDLON + I)
     ENDDO
   ENDDO
 ELSE
   CALL FACILE(KRESP,NUNIT_FA,'S1D_',0,HREC,ZWORK,.FALSE.)
 ENDIF
!
 HCOMMENT = YCOMMENT
!
 CALL PACK_SAME_RANK(NMASK,ZWORK(:),PFIELD)

!  
 DEALLOCATE(ZWORK)
 DEALLOCATE(ZWORK2)
 IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX1_FA',1,ZHOOK_HANDLE)
 RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX1_FA',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFX1_FA
!
!     #############################################################
      SUBROUTINE READ_SURFX2_FA(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *READX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX2 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_FA, NLUOUT, NMASK, NFULL
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN)  :: KL1      ! number of points
INTEGER,                  INTENT(IN)  :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),         INTENT(IN)  :: HDIR     ! type of field :
                                                  ! 'H' : field with
                                                  !       horizontal spatial dim.
                                                  ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
! 
LOGICAL                           :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK   ! work array read in the file
CHARACTER(LEN=4)  :: YSUFFIX
CHARACTER(LEN=2)  :: YPATCH

INTEGER :: JL ! loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX2_FA',0,ZHOOK_HANDLE)
KRESP=0
!
ALLOCATE(ZWORK(NFULL,SIZE(PFIELD,2)))
DO JL=1,SIZE(ZWORK,2)
  WRITE(YPATCH,'(I2.2)')JL
  YSUFFIX='S'//YPATCH//'_'
  CALL FACILE(KRESP,NUNIT_FA,YSUFFIX,JL,HREC,ZWORK(:,JL),.FALSE.)
END DO
!
HCOMMENT = '   '
!
CALL PACK_SAME_RANK(NMASK,ZWORK(:,:),PFIELD)
!  
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX2_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFX2_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFX2_FA
!
!     #############################################################
      SUBROUTINE READ_SURFN0_FA(HREC,KFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, NMASK, CMASK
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
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
LOGICAL :: GFOUND
CHARACTER(LEN=50):: YCOMMENT

CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)
IF (.NOT. GFOUND) CALL POSNAM(NUNIT_TXT,'FULL  '//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) KFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN0_FA',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFN0_FA
!
!     #############################################################
      SUBROUTINE READ_SURFN1_FA(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, NMASK, NFULL, CMASK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
                                                ! 'H' : field with
                                                !       horizontal spatial dim.
                                                ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
LOGICAL                            :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
INTEGER, DIMENSION(:), ALLOCATABLE :: IWORK  ! work array read in the file
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN1_FA',0,ZHOOK_HANDLE)
KRESP = 0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
IF (HDIR=="-") THEN
  CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)
  READ(NUNIT_TXT,FMT=*)
  READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
  READ(NUNIT_TXT,FMT=*,ERR=100) KFIELD

ELSE
  CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)        

  ALLOCATE(IWORK(NFULL))

  READ(NUNIT_TXT,FMT=*)
  READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
  READ(NUNIT_TXT,FMT=*,ERR=100) IWORK

  !
  CALL PACK_SAME_RANK(NMASK,IWORK(:),KFIELD)
  !  
  DEALLOCATE(IWORK)
ENDIF
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN1_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFN1_FA',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFN1_FA
!
!     #############################################################
      SUBROUTINE READ_SURFC0_FA(HREC,HFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READC0* - routine to read a character
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READC0 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(OUT) :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT  ! comment
!
!*      0.2   Declarations of local variables
!
LOGICAL           :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!----------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFC0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT='(A40)',ERR=100) HFIELD

HCOMMENT = YCOMMENT
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFC0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFC0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFC0_FA
!
!     #############################################################
      SUBROUTINE READ_SURFL1_FA(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *READL1* - routine to read a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READL1 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
LOGICAL, DIMENSION(KL), INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
                                                ! 'H' : field with
                                                !       horizontal spatial dim.
                                                ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
LOGICAL           :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL1_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) OFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL1_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL1_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFL1_FA
!
!
!     #############################################################
      SUBROUTINE READ_SURFL0_FA(HREC,OFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READL0* - routine to read a logical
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
LOGICAL,            INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
LOGICAL           :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) OFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFL0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFL0_FA
!
!     #############################################################
      SUBROUTINE READ_SURFT0_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READT0* - routine to read a date
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT0 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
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
INTEGER,            INTENT(OUT) :: KYEAR    ! year
INTEGER,            INTENT(OUT) :: KMONTH   ! month
INTEGER,            INTENT(OUT) :: KDAY     ! day
REAL,               INTENT(OUT) :: PTIME    ! year
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment

!*      0.2   Declarations of local variables
!
LOGICAL               :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
INTEGER, DIMENSION(3) :: ITDATE
!
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT0_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//TRIM(HREC)//'%TDATE',GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) ITDATE(:)
KYEAR  = ITDATE(1)
KMONTH = ITDATE(2)
KDAY   = ITDATE(3)

!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//TRIM(HREC)//'%TIME',GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) PTIME

!-------------------------------------------------------------------------------
!
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT0_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT0_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_SURFT0_FA
!
!     #############################################################
      SUBROUTINE READ_SURFT2_FA(HREC,KL1,KL2,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READT2* - routine to read a date
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT2 is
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_FA
!
USE MODD_IO_SURF_FA,        ONLY : NUNIT_TXT, NLUOUT, CMASK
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
INTEGER                                  :: KL1, KL2
INTEGER, DIMENSION(KL1,KL2), INTENT(OUT) :: KYEAR    ! year
INTEGER, DIMENSION(KL1,KL2), INTENT(OUT) :: KMONTH   ! month
INTEGER, DIMENSION(KL1,KL2), INTENT(OUT) :: KDAY     ! day
REAL,    DIMENSION(KL1,KL2), INTENT(OUT) :: PTIME    ! year
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment

!*      0.2   Declarations of local variables
!
LOGICAL               :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
INTEGER, DIMENSION(3,KL1,KL2) :: ITDATE
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT2_FA',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!
!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//TRIM(HREC)//'%TDATE',GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) ITDATE(:,:,:)
KYEAR  (:,:) = ITDATE(1,:,:)
KMONTH (:,:) = ITDATE(2,:,:)
KDAY   (:,:) = ITDATE(3,:,:)

!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT_TXT,YMASK//' '//TRIM(HREC)//'%TIME',GFOUND,NLUOUT)

READ(NUNIT_TXT,FMT=*)
READ(NUNIT_TXT,FMT='(A50)') YCOMMENT
READ(NUNIT_TXT,FMT=*,ERR=100) PTIME

!-------------------------------------------------------------------------------
!
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT2_FA',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_FA(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_READ_SURF_FA:READ_SURFT2_FA',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_SURFT2_FA
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
SUBROUTINE ERROR_READ_SURF_FA(HREC,KRESP)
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
WRITE(NLUOUT,*) 'error when reading article', HREC
WRITE(NLUOUT,*) 'default value may be used, who knows ?'
WRITE(NLUOUT,*) ' '

CALL ABOR1_SFX('READ_SURF_FA: ERROR WHEN READING ARTICLE '//HREC)

END SUBROUTINE ERROR_READ_SURF_FA
