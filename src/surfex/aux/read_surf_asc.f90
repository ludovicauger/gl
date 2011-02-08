!#########################################################################
!#########################################################################
!#########################################################################
MODULE MODI_ERROR_READ_SURF_ASC
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
INTERFACE
!
SUBROUTINE ERROR_READ_SURF_ASC(HREC,KRESP)
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP
END SUBROUTINE ERROR_READ_SURF_ASC
!
END INTERFACE
!
END MODULE MODI_ERROR_READ_SURF_ASC
!#########################################################################
!#########################################################################
!#########################################################################
!
!     #############################################################
      SUBROUTINE READ_SURFX0_ASC(HREC,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
USE MODD_SURF_PAR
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
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) PFIELD
IF (PFIELD==999.) PFIELD=XUNDEF

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX0_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFX1_ASC(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODE_POS_SURF
USE MODI_ERROR_READ_SURF_ASC
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, NMASK, NFULL, CMASK
USE MODD_SURF_PAR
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
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK   ! work array read in the file

CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

IF (HDIR=='-') THEN
  ALLOCATE(ZWORK(SIZE(PFIELD)))
ELSE
  ALLOCATE(ZWORK(NFULL))
END IF

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) ZWORK

HCOMMENT = YCOMMENT
!
IF (HDIR=='-') THEN
  PFIELD = ZWORK
ELSE
  CALL PACK_SAME_RANK(NMASK,ZWORK(:),PFIELD)
END IF

WHERE(PFIELD(:)==999.)
   PFIELD(:)=XUNDEF
END WHERE
!  
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX1_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFX2_ASC(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, NMASK, NFULL, CMASK
USE MODD_SURF_PAR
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
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX2_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

IF (HDIR=='-') THEN
  ALLOCATE(ZWORK(SIZE(PFIELD,1),SIZE(PFIELD,2)))
ELSE
  ALLOCATE(ZWORK(NFULL,SIZE(PFIELD,2)))
END IF

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) ZWORK

HCOMMENT = YCOMMENT
!
IF (HDIR=='-') THEN
  PFIELD = ZWORK
ELSE
  CALL PACK_SAME_RANK(NMASK,ZWORK(:,:),PFIELD)
END IF

WHERE(PFIELD(:,:)==999.)
   PFIELD(:,:)=XUNDEF
END WHERE
!  
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('READ_SURFX2_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX2_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX2_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFN0_ASC(HREC,KFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, NMASK, CMASK
USE MODD_SURF_PAR
!
!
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
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)
IF (.NOT. GFOUND) CALL POSNAM(NUNIT,'FULL  '//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) KFIELD
IF (KFIELD==999) KFIELD=NUNDEF

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFN0_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFN1_ASC(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
USE MODI_PACK_SAME_RANK
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, NMASK, NFULL, CMASK
USE MODD_SURF_PAR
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
!---------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ASC',0,ZHOOK_HANDLE)
KRESP = 0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
IF (HDIR=="-") THEN
  CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)
  READ(NUNIT,FMT=*)
  READ(NUNIT,FMT='(A50)') YCOMMENT
  READ(NUNIT,FMT=*,ERR=100) KFIELD

ELSE
  CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)        

  ALLOCATE(IWORK(NFULL))

  READ(NUNIT,FMT=*)
  READ(NUNIT,FMT='(A50)') YCOMMENT
  READ(NUNIT,FMT=*,ERR=100) IWORK

  !
  CALL PACK_SAME_RANK(NMASK,IWORK(:),KFIELD)
  !  
  DEALLOCATE(IWORK)
ENDIF

WHERE(KFIELD(:)==999)
   KFIELD(:)=NUNDEF
END WHERE

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFN1_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFC0_ASC(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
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
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT='(A40)',ERR=100) HFIELD

HCOMMENT = YCOMMENT
!
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFC0_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFL1_ASC(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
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
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) OFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL1_ASC
!
!
!     #############################################################
      SUBROUTINE READ_SURFL0_ASC(HREC,OFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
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
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
CALL POSNAM(NUNIT,YMASK//' '//HREC,GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) OFIELD

HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL0_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFT0_ASC(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
USE MODD_SURF_PAR
!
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
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,YMASK//' '//TRIM(HREC)//'%TDATE',GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) ITDATE(:)

WHERE(ITDATE(:)==999) ITDATE(:)=NUNDEF

KYEAR  = ITDATE(1)
KMONTH = ITDATE(2)
KDAY   = ITDATE(3)

!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,YMASK//' '//TRIM(HREC)//'%TIME',GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) PTIME

IF(PTIME==999.) PTIME=XUNDEF
!-------------------------------------------------------------------------------
!
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFT0_ASC
!
!     #############################################################
      SUBROUTINE READ_SURFT1_ASC(HREC,KL1,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
USE MODD_SURF_PAR
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER                                  :: KL1
INTEGER, DIMENSION(KL1), INTENT(OUT) :: KYEAR    ! year
INTEGER, DIMENSION(KL1), INTENT(OUT) :: KMONTH   ! month
INTEGER, DIMENSION(KL1), INTENT(OUT) :: KDAY     ! day
REAL,    DIMENSION(KL1), INTENT(OUT) :: PTIME    ! year
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment

!*      0.2   Declarations of local variables
!
LOGICAL               :: GFOUND
CHARACTER(LEN=50):: YCOMMENT
INTEGER, DIMENSION(3,KL1) :: ITDATE
CHARACTER(LEN=6) :: YMASK
LOGICAL          :: GKNOWN
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,YMASK//' '//TRIM(HREC)//'%TDATE',GFOUND,NLUOUT)
!-------------------------------------------------------------------------------

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) ITDATE(:,:)

WHERE(ITDATE(:,:)==999) ITDATE(:,:)=NUNDEF

KYEAR  (:) = ITDATE(1,:)
KMONTH (:) = ITDATE(2,:)
KDAY   (:) = ITDATE(3,:)

!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,CMASK//' '//TRIM(HREC)//'%TIME',GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) PTIME

WHERE(PTIME(:)==999.) PTIME(:)=XUNDEF
!-------------------------------------------------------------------------------
!
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFT1_ASC
!
!
!     #############################################################
      SUBROUTINE READ_SURFT2_ASC(HREC,KL1,KL2,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_ERROR_READ_SURF_ASC
!
USE MODD_IO_SURF_ASC,        ONLY : NUNIT, NLUOUT, CMASK
USE MODD_SURF_PAR
!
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
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT2_ASC',0,ZHOOK_HANDLE)
KRESP=0
!
YMASK=CMASK
CALL IO_BUFF_n(HREC,'R',GKNOWN)
IF (GKNOWN) YMASK='FULL  '
!
!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,YMASK//' '//TRIM(HREC)//'%TDATE',GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) ITDATE(:,:,:)

WHERE(ITDATE(1,:,:)==999) ITDATE(1,:,:)=NUNDEF
WHERE(ITDATE(2,:,:)==999) ITDATE(2,:,:)=NUNDEF
WHERE(ITDATE(3,:,:)==999) ITDATE(3,:,:)=NUNDEF

KYEAR  (:,:) = ITDATE(1,:,:)
KMONTH (:,:) = ITDATE(2,:,:)
KDAY   (:,:) = ITDATE(3,:,:)

!-------------------------------------------------------------------------------
!
CALL POSNAM(NUNIT,YMASK//' '//TRIM(HREC)//'%TIME',GFOUND,NLUOUT)

READ(NUNIT,FMT=*)
READ(NUNIT,FMT='(A50)') YCOMMENT
READ(NUNIT,FMT=*,ERR=100) PTIME

WHERE(PTIME(:,:)==999.) PTIME(:,:)=XUNDEF
!-------------------------------------------------------------------------------
!
HCOMMENT = YCOMMENT
IF (LHOOK) CALL DR_HOOK('READ_SURFT2_ASC',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_READ_SURF_ASC(HREC,KRESP)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURFT2_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFT2_ASC
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
SUBROUTINE ERROR_READ_SURF_ASC(HREC,KRESP)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
USE MODD_IO_SURF_ASC, ONLY : NLUOUT
!
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ERROR_READ_SURF_ASC',0,ZHOOK_HANDLE)
KRESP = -1
!
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'WARNING'
WRITE(NLUOUT,*) '-------'
WRITE(NLUOUT,*) ' '
WRITE(NLUOUT,*) 'error when reading article', HREC
WRITE(NLUOUT,*) 'default value may be used, who knows???'
WRITE(NLUOUT,*) ' '

CALL ABOR1_SFX('READ_SURF_ASC: ERROR WHEN READING ARTICLE '//HREC)

IF (LHOOK) CALL DR_HOOK('ERROR_READ_SURF_ASC',1,ZHOOK_HANDLE)
END SUBROUTINE ERROR_READ_SURF_ASC
