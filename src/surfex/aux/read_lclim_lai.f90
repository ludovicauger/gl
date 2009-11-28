!     #######################
      SUBROUTINE READ_LCLIM_LAI(HPROGRAM,OCLIM_LAI)
!     #######################
!
USE MODI_READ_SURF
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=6),     INTENT(IN)    :: HPROGRAM  ! program calling surf. schemes
LOGICAL,              INTENT(OUT)   :: OCLIM_LAI ! flag for use of climatologic LAI
!
!
!* local variables
!  ---------------
!
CHARACTER(LEN=16) :: YRECFM     ! Name of the article to be read
INTEGER           :: IRESP      ! reading return code
!
INTEGER           :: IVERSION   ! surface version
INTEGER           :: IBUGFIX    ! surface bugfix
!
!
!------------------------------------------------------------------------------
!
YRECFM='VERSION'
CALL READ_SURF(HPROGRAM,YRECFM,IVERSION,IRESP)
YRECFM='BUG'
CALL READ_SURF(HPROGRAM,YRECFM,IBUGFIX,IRESP)
!
IF (IVERSION<4 .OR. IVERSION==4 .AND. IBUGFIX==2) THEN
  OCLIM_LAI = .FALSE.
ELSE
  YRECFM='LCLIM_LAI'
  CALL READ_SURF(HPROGRAM,YRECFM,OCLIM_LAI,IRESP)
END IF
!
!------------------------------------------------------------------------------
!
END SUBROUTINE READ_LCLIM_LAI
