! Library:phys $Id: yhlturb.F90 4917 2007-02-07 13:05:42Z towil $
!
module yhlturb

use parkind1 ,only : jprb

implicit none

!*
!----------------------------------------
!     CONSTANTES PHYSIQUES HIRLAM UTILISE
!     DANS LE TURBULENCE VERTICALE. 
!
!      Variable:    
!      ---------    
!      ct 
!      cq
!      cte
!      cu
!      ctvar
!      cqvar
!      cht1
!      cht2
!      cdis
!
!---------------------------------------
!
real(kind=jprb) ::   ct
real(kind=jprb) ::   cq 
real(kind=jprb) ::   cte
real(kind=jprb) ::   cu
real(kind=jprb) ::   ctvar
real(kind=jprb) ::   cqvar
real(kind=jprb) ::   cht1
real(kind=jprb) ::   cht2
real(kind=jprb) ::   cdis
!
!---------------------------------------
end module yhlturb
