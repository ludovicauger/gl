!   #########################
    MODULE MODI_PREP_SNOW_UNIF
!   #########################
!
INTERFACE
!
SUBROUTINE PREP_SNOW_UNIF(KLUOUT,HSURF,PFIELD)
!
!*      0.1    declarations of arguments
!
INTEGER,            INTENT(IN)  :: KLUOUT    ! output listing logical unit
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
REAL, POINTER, DIMENSION(:,:,:) :: PFIELD    ! field to interpolate horizontally
!
END SUBROUTINE PREP_SNOW_UNIF
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_SNOW_UNIF
!     #################################################################################
SUBROUTINE PREP_SNOW_UNIF(KLUOUT,HSURF,PFIELD)
!     #################################################################################
!
!!****  *PREP_SNOW_UNIF* - prepares snow field from prescribed values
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
USE MODD_PREP,           ONLY : CINTERP_TYPE
USE MODD_PREP_SNOW,      ONLY : NGRID_LEVEL
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,            INTENT(IN)  :: KLUOUT    ! output listing logical unit
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
REAL, POINTER, DIMENSION(:,:,:) :: PFIELD    ! field to interpolate horizontally
!
!*      0.2    declarations of local variables
!
!
!-------------------------------------------------------------------------------------
!
!
!*      1.     No snow
!              -------
!
ALLOCATE(PFIELD(1,NGRID_LEVEL,1))
PFIELD(:,:,:) = 0.
!
!*      2.     Interpolation method
!              --------------------
!
CINTERP_TYPE='UNIF  '
!
!-------------------------------------------------------------------------------------
END SUBROUTINE PREP_SNOW_UNIF
