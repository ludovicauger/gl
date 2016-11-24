SUBROUTINE EVOLVE_SPP( YDSPP )

! Purpose :
! -------
!    Evolve patterns used in the SPP scheme, which represents model uncertainties
!    with stochastically perturbed parameterisations.
! 

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------

! Author :
! ------
!    M. Leutbecher (ECMWF)
!    Original : December 2014

! Modifications :
! -------------
!  
!  
!-----------------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE SPECTRAL_ARP_MOD , ONLY : EVOLVE_ARP
USE SPP_MOD  , ONLY : TSPP_DATA
!     ------------------------------------------------------------------
IMPLICIT NONE

TYPE(TSPP_DATA)  , INTENT(INOUT)  :: YDSPP
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JARP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EVOLVE_SPP',0,ZHOOK_HANDLE)

DO JARP=1,YDSPP%N2D
  CALL EVOLVE_ARP(   YDSPP%SP_ARP(JARP) )  
ENDDO

IF (LHOOK) CALL DR_HOOK('EVOLVE_SPP',1,ZHOOK_HANDLE)

END SUBROUTINE EVOLVE_SPP
