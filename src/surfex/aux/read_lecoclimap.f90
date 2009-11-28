!     #######################
      SUBROUTINE READ_LECOCLIMAP(HPROGRAM,OECOCLIMAP)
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
LOGICAL,              INTENT(OUT)   :: OECOCLIMAP! flag for ecoclimap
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
IF (IVERSION<1 .OR. IVERSION==1 .AND. IBUGFIX==0) THEN
  OECOCLIMAP = .TRUE.
ELSE
  YRECFM='ECOCLIMAP'
  CALL READ_SURF(HPROGRAM,YRECFM,OECOCLIMAP,IRESP)
END IF
!
!------------------------------------------------------------------------------
!
END SUBROUTINE READ_LECOCLIMAP
