!#########################################################################
!#########################################################################
!#########################################################################
MODULE MODI_ERROR_WRITE_SURF_TXT
!
INTERFACE
!
SUBROUTINE ERROR_WRITE_SURF_TXT(HREC,KRESP)
CHARACTER(LEN=*), INTENT(IN) :: HREC
INTEGER,          INTENT(OUT):: KRESP
END SUBROUTINE ERROR_WRITE_SURF_TXT
!
END INTERFACE
!
END MODULE MODI_ERROR_WRITE_SURF_TXT
!#########################################################################
!#########################################################################
!#########################################################################
!
!     #############################################################
      SUBROUTINE WRITE_SURFX0_TXT(HREC,PFIELD,KRESP,HCOMMENT)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      0.2   Declarations of local variables
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX0_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) PFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX0_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX0_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX0_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_TXT(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_TXT,        ONLY : NMASK, NFULL, CMASK
USE MODD_WRITE_TXT,          ONLY : CVAR, NVAR, NIND
USE MODD_SURF_PAR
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
INTEGER                         :: IUNIT    ! Unit number
LOGICAL :: LWFL=.FALSE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX1_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
CALL INIT_WRITE_TXT(HREC,LWFL)
!print*,'X1: HREC = ',HREC,' LWFL = ',LWFL
!
IF (HDIR=='-')THEN
  ALLOCATE(ZWORK(SIZE(PFIELD)))
  ZWORK = PFIELD
ELSE
  ALLOCATE(ZWORK(NFULL))
  CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:))
END IF

IUNIT=NIND

!print*,'HREC = ',HREC,' IUNIT = ',IUNIT

!WHERE(ZWORK(:)==XUNDEF)ZWORK(:)=999.
IF (LWFL) WRITE(IUNIT,FMT='(50D14.6)',ERR=100) ZWORK

DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX1_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
!
DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX1_TXT',1,ZHOOK_HANDLE)
!  
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2_TXT(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
USE MODI_UNPACK_SAME_RANK
!
USE MODD_IO_SURF_TXT,        ONLY : NMASK, NFULL
USE MODD_WRITE_TXT,          ONLY : CVAR, NVAR, NIND
USE MODD_SURF_PAR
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
INTEGER :: IUNIT
LOGICAL :: LWFL=.FALSE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX2_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
CALL INIT_WRITE_TXT(HREC,LWFL)

IF (HDIR=='-') THEN
  ALLOCATE(ZWORK(SIZE(PFIELD,1),SIZE(PFIELD,2)))
  ZWORK=PFIELD
ELSE
  ALLOCATE(ZWORK(NFULL,SIZE(PFIELD,2)))
  CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZWORK(:,:))
END IF

IUNIT=NIND

!WHERE(ZWORK(:,:)==XUNDEF)ZWORK(:,:)=999.
IF (LWFL) WRITE(IUNIT,FMT='(50D14.6)',ERR=100) ZWORK

DEALLOCATE(ZWORK)
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX2_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFX2_TXT',1,ZHOOK_HANDLE)
!
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX2_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0_TXT(HREC,KFIELD,KRESP,HCOMMENT)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, NMASK, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      0.2   Declarations of local variables
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN0_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) KFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN0_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN0_TXT',1,ZHOOK_HANDLE)

!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN0_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFN1_TXT(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
USE MODI_UNPACK_SAME_RANK
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, NMASK, NFULL, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN1_TXT',0,ZHOOK_HANDLE)
KRESP = 0
!
!plm IF (HREC(1:8)=="EMISTIME") THEN
  !plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
  !plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
  !plm WRITE(NUNIT,FMT='(100I8)',ERR=100) KFIELD

!plm ELSE
  !plm ALLOCATE(IWORK(NFULL))

  !plm CALL UNPACK_SAME_RANK(NMASK,KFIELD,IWORK(:))

  !plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
  !plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
  !plm WRITE(NUNIT,FMT='(100I8)',ERR=100) IWORK
  !
  !  
  !plm DEALLOCATE(IWORK)
!plm ENDIF
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN1_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFN1_TXT',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN1_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFC0_TXT(HREC,HFIELD,KRESP,HCOMMENT)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      0.2   Declarations of local variables
!
!----------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFC0_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT='(A40)',ERR=100) HFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFC0_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFC0_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFC0_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1_TXT(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
                                               ! 'H' : field with
                                               !       horizontal spatial dim.
                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL1_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) OFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL1_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL1_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL1_TXT
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0_TXT(HREC,OFIELD,KRESP,HCOMMENT)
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
!!      P. LE MOIGNE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*      0.2   Declarations of local variables
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL0_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//HREC
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) OFIELD

IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL0_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFL0_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL0_TXT
!
!     #############################################################
      SUBROUTINE WRITE_SURFT0_TXT(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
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
!!      original                                                     19/09/06
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT0_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm ITDATE(1) = KYEAR
!plm ITDATE(2) = KMONTH
!plm ITDATE(3) = KDAY

!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TDATE'
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) ITDATE(:)

!-------------------------------------------------------------------------------
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TIME'
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) PTIME

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT0_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT0_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT0_TXT
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFT2_TXT(HREC,KL1,KL2,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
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
USE MODI_ERROR_WRITE_SURF_TXT
!
!USE MODD_IO_SURF_TXT,        ONLY : NUNIT, CMASK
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT2_TXT',0,ZHOOK_HANDLE)
KRESP=0
!
!plm ITDATE(1,:,:) = KYEAR  (:,:)
!plm ITDATE(2,:,:) = KMONTH (:,:)
!plm ITDATE(3,:,:) = KDAY   (:,:)

!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TDATE'
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) ITDATE(:,:,:)

!-------------------------------------------------------------------------------
!
!plm WRITE(NUNIT,FMT=*,ERR=100) '&'//CMASK//' '//TRIM(HREC)//'%TIME'
!plm WRITE(NUNIT,FMT='(A50)',ERR=100) HCOMMENT(1:50)
!plm WRITE(NUNIT,FMT=*,ERR=100) PTIME

!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT2_TXT',1,ZHOOK_HANDLE)
RETURN
100 CALL ERROR_WRITE_SURF_TXT(HREC,KRESP)
      IF (LHOOK) CALL DR_HOOK('MODI_ERROR_WRITE_SURF_TXT:WRITE_SURFT2_TXT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITE_SURFT2_TXT
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
SUBROUTINE ERROR_WRITE_SURF_TXT(HREC,KRESP)
!
!USE MODD_IO_SURF_TXT, ONLY : NLUOUT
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

END SUBROUTINE ERROR_WRITE_SURF_TXT
