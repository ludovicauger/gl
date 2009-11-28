!   ############################
    MODULE MODI_PREP_TOWN
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_TOWN(HPROGRAM,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_TOWN
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_TOWN
!     #################################################################################
SUBROUTINE PREP_TOWN(HPROGRAM,HATMFILE,HATMFILETYPE)
!     #################################################################################
!
!!****  *PREP_TOWN* - chooses town scheme to prepare
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!

!
USE MODD_SURF_ATM_n,     ONLY : CTOWN
!
USE MODI_PREP_TEB
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
IF (CTOWN=='TEB   ') THEN
  CALL PREP_TEB(HPROGRAM,HATMFILE,HATMFILETYPE)
END IF
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_TOWN
