!     #################
      MODULE MODD_CONF1
!     #################
!
!!****  *MODD_CONF1* - declaration of configuration variables
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to declare  the variables
!     which concern the configuration of the model. For exemple, 
!     the  type of moist variables. 
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!      Book2 of documentation of Meso-NH (module MODD_CONFn)
!!      Technical Specifications Report of the Meso-NH (chapters 2 and 3)
!!       
!!    AUTHOR
!!    ------
!!	V. Ducrocq   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/05/94                      
!!      J.-P. Pinty 11/04/96  include the ice concentration
!!      D. Gazen    22/01/01  move NSV to MODD_NSV module
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
LOGICAL,SAVE :: LUSERV  ! Logical to use rv
LOGICAL,SAVE :: LUSERC  ! Logical to use rc
LOGICAL,SAVE :: LUSERR  ! Logical to use rr
LOGICAL,SAVE :: LUSERI  ! Logical to use ri
LOGICAL,SAVE :: LUSERS  ! Logical to use rs
LOGICAL,SAVE :: LUSERG  ! Logical to use rg
LOGICAL,SAVE :: LUSERH  ! Logical to use rh
INTEGER,SAVE :: NRR     ! Total number of water variables
INTEGER,SAVE :: NRRL    ! Number of liquid water variables
INTEGER,SAVE :: NRRI    ! Number of solid water variables
!
LOGICAL,SAVE :: LUSECI  ! Logical to use Ci
!
END MODULE MODD_CONF1

