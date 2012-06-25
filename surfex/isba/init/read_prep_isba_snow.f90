!     #############################
      MODULE MODI_READ_PREP_ISBA_SNOW
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_ISBA_SNOW(HPROGRAM,HSNOW)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW    ! snow scheme
!
END SUBROUTINE READ_PREP_ISBA_SNOW
!
END INTERFACE
END MODULE MODI_READ_PREP_ISBA_SNOW
!
!     #######################################################
      SUBROUTINE READ_PREP_ISBA_SNOW(HPROGRAM,HSNOW)
!     #######################################################
!
!!****  *READ_PREP_ISBA_SNOW* - routine to read the configuration for snow
!!                              in ISBA fields preparation
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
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
!!      Original    01/2004 
!!     A. Bogatchev 09/2005 EBA snow option
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_POS_SURF
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW    ! snow scheme

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output file logical unit
INTEGER           :: ILUNAM         ! namelist file logical unit
!-------------------------------------------------------------------------------
CHARACTER(LEN=3)  :: CSNOW          ! snow scheme
NAMELIST/NAM_PREP_ISBA_SNOW/CSNOW
!-------------------------------------------------------------------------------
!
!* default
!  -------
!
CSNOW = 'D95'
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL OPEN_NAMELIST(HPROGRAM,'ISBA  ',ILUNAM)
!
!* reading of namelist
!  -------------------
!
!
CALL POSNAM(ILUNAM,'NAM_PREP_ISBA_SNOW',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_ISBA_SNOW)
!
CALL TEST_NAM_VAR_SURF(ILUOUT,'CSNOW',CSNOW,'D95','3-L','EBA','NON')
!
HSNOW = CSNOW
!-------------------------------------------------------------------------------
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_PREP_ISBA_SNOW
