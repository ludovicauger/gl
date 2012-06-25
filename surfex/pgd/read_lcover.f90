!     ##########################
      MODULE MODI_READ_LCOVER
!     ##########################
INTERFACE
      SUBROUTINE READ_LCOVER(HPROGRAM,OCOVER)
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
LOGICAL, DIMENSION(JPCOVER)    :: OCOVER   ! list of covers
!
END SUBROUTINE READ_LCOVER
!
END INTERFACE
END MODULE MODI_READ_LCOVER
!
!     ################################
      SUBROUTINE READ_LCOVER(HPROGRAM,OCOVER)
!     ################################
!
!!****  *READ_LCOVER* - routine to read a file for
!!                         physiographic data file of model _n 
!!
!!    PURPOSE
!!    -------
!!       The purpose of this routine is to initialise the list of covers
!!
!!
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
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
!
!
USE MODI_READ_SURF
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
LOGICAL, DIMENSION(JPCOVER)    :: OCOVER   ! list of covers
!
!*       0.2   Declarations of local variables
!              -------------------------------
!

INTEGER           :: IRESP          ! Error code after redding
! 
INTEGER           :: JCOVER         ! Loop control
!
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
INTEGER           :: IVERSION       ! version of surfex file being read
LOGICAL, DIMENSION(:), ALLOCATABLE :: GCOVER ! cover list in the file
!-------------------------------------------------------------------------------
!
!
!* ascendant compatibility
YRECFM='VERSION'
CALL READ_SURF(HPROGRAM,YRECFM,IVERSION,IRESP)
IF (IVERSION<=3) THEN
  ALLOCATE(GCOVER(255))
ELSE
  ALLOCATE(GCOVER(JPCOVER))
END IF
YRECFM='COVER'
CALL READ_SURF(HPROGRAM,YRECFM,GCOVER(:),IRESP,HDIR='-')
!
OCOVER=.FALSE.
OCOVER(:SIZE(GCOVER))=GCOVER(:)
DEALLOCATE(GCOVER)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_LCOVER

