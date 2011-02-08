!     ##########################
      MODULE MODI_READ_COVER_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_COVER_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_COVER_n
!
END INTERFACE
END MODULE MODI_READ_COVER_n
!
!     ################################
      SUBROUTINE READ_COVER_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################################
!
!!****  *READ_COVER_n* - routine to read a file for
!!                         physiographic data file of model _n 
!!
!!    PURPOSE
!!    -------
!!       The purpose of this routine is to initialise the 
!!       physiographic data file.
!!
!!
!!**  METHOD
!!    ------
!!      The data are read in the initial surface file :
!!        - 2D physiographic data fields
!!          
!!      It does not read the grid definition. This should have been
!!      read already.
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
!!      Original    01/2003
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURF_ATM_n,     ONLY : XCOVER, XZS, TTIME, LCOVER, NSIZE_FULL
!
USE MODD_DATA_COVER_PAR, ONLY : NBARE_SOIL, JPCOVER
!
!
!
USE MODI_READ_LCOVER
USE MODI_READ_SURF
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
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
!-------------------------------------------------------------------------------
!
!
!*       2.     Physiographic data fields:
!               -------------------------
!
!*       2.1    Cover classes :
!               -------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_COVER_N',0,ZHOOK_HANDLE)
ALLOCATE(LCOVER(JPCOVER))
CALL READ_LCOVER(HPROGRAM,LCOVER)
!
!
ALLOCATE(XCOVER(NSIZE_FULL,JPCOVER))
!
XCOVER=0.
!
DO JCOVER=1,JPCOVER
  WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
!
  IF (LCOVER(JCOVER)) THEN
      CALL READ_SURF(HPROGRAM,YRECFM,XCOVER(:,JCOVER),IRESP)
   ENDIF
END DO
!
!*       2.2    Orography :
!               ---------
!
!
ALLOCATE(XZS(NSIZE_FULL))
YRECFM='ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XZS(:),IRESP)
!
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_COVER_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_COVER_n

