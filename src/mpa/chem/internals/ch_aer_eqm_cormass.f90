!     ######spl
     SUBROUTINE CH_AER_EQM_CORMASS(PSVT) 
!!   ############################################################
!!
!!    PURPOSE
!!    -------
!!    Realise la conservation de la masse 
!!    Filtre les valeurs des moments 0 et 6 inferieures aux valeurs 
!!    minimales (Rg et SIG) introduites en nameliste 
!!
!!    REFERENCE
!!    ---------
!!    none
!!
!!    AUTHOR
!!    ------
!!    Pierre TULET (GMEI)
!!
!!    MODIFICATIONS
!!    -------------
!!    none
!!
!!    EXTERNAL
!!    --------
!!    None
!!
!!
IMPLICIT NONE
REAL,       DIMENSION(:,:,:,:),  INTENT(INOUT)   :: PSVT
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations local variables
!
!-------------------------------------------------------------------------------

!
!*       1.     TRANSFER FROM GAS TO AEROSOL MODULE
!               ------------------------------------
!
  PSVT(:,:,:,:) = MAX(PSVT(:,:,:,:),1.E-80)

!
END SUBROUTINE CH_AER_EQM_CORMASS
