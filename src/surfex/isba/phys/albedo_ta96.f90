!      #########################
MODULE MODI_ALBEDO_TA96
!      #########################
!
INTERFACE ALBEDO_TA96
!
!
      FUNCTION ALBEDO_TA96(PZENITH) RESULT(PDIR_ALB)
!
!
!*      0.1    declarations of arguments
!              -------------------------
!
!
REAL, DIMENSION(:), INTENT(IN)  :: PZENITH     ! zenithal angle (radian)
!
REAL, DIMENSION(SIZE(PZENITH))  :: PDIR_ALB    ! direct albedo on water
!
END FUNCTION ALBEDO_TA96
!
!
END INTERFACE
!
END MODULE MODI_ALBEDO_TA96
!
!     ##################################################################
      FUNCTION ALBEDO_TA96(PZENITH) RESULT(PDIR_ALB)
!     ##################################################################
!
!!****  *ALBEDO_TA96*  
!!
!!    PURPOSE
!!    -------
!       computes the direct albedo over open water
!
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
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
!!	V. Masson           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    19/09/03
!       
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!              -------------------------
!
REAL, DIMENSION(:), INTENT(IN)  :: PZENITH     ! zenithal angle (radian)
!
REAL, DIMENSION(SIZE(PZENITH))  :: PDIR_ALB    ! direct albedo on water
!
!-------------------------------------------------------------------------------
!
PDIR_ALB(:) = 0.037/(1.1*(MAX(COS(PZENITH(:)),0.))**1.4+0.15)
!
!-------------------------------------------------------------------------------
!
END FUNCTION ALBEDO_TA96
