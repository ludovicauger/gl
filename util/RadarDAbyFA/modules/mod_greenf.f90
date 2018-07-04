MODULE mod_greenf 

use mod_kons, only : jprb, jpim

implicit none

! levels
integer(kind=jpim), parameter :: nlevmax=1024

integer(kind=jpim) :: nlev_c, nlev_i
real(kind=jprb)    :: ksi(nlevmax), ksihat, ksi_c(nlevmax), ksi_i(nlevmax)
real(kind=jprb)    :: fistar(nlevmax), pistar_l(nlevmax), mstar(nlevmax)

! scale factors
real(kind=jprb) :: k2, Fk, xfactor, yfactor, tfactor

! obs forcing 
integer(kind=jpim) :: iarrFobs(1:5)
real(kind=jprb) :: w_gw_Fob, w_D_Fob, w_T_Fob, ow_T_Fob, w_pis_Fob, ow_pis_Fob, w_fi_Fob 
real(kind=jprb) :: Spl_Fw(4,nlevmax-1), &
                   Spl_FD(4,nlevmax-1), Sop_Spl_FD(5,nlevmax-1), spl_FV(4,nlevmax-1), &
                   Spl_FT(4,nlevmax-1), Sop_Spl_FT(5,nlevmax-1), &
                   Spl_FFi(4,nlevmax-1), &
                   Fpis

! rhs (spline part)
real(kind=jprb) :: Spl_rhsGW(4,nlevmax-1)

! operator roots and definitions
real(kind=jprb) :: lambda, delta
real(kind=jprb) :: VDAr1, VDAr2, VDArr, VDAri, sumRR, difRR
real(kind=jprb) :: COEF1, COEF2, COEF3, COEF4

! spectral resolutions  
real(kind=jprb) :: mxwn, mywn

! gfsol :
! 1 - gw_spl 
! 2 - dgw_spl
! 3 - d2gw_spl
! 4 - S(gw_spl)
! 5 - gw_exp
! 6 - dgw_exp
! 7 - d2gw_exp
! 8 - S(gw_exp)
 
real(kind=jprb) :: gfsol(8,nlevmax)

! gwsol :        hDSol:     Tsol:     Fisol:    PDsol:
! 1 - gw         hD         Tsol      Fisol     PDsol,  PDsol2 
! 2 - dgw        dhD        dTsol     dFisol
! 3 - d2gw       S(hD)
! 4 - S(gw)

real(kind=jprb) :: gwsol(4,nlevmax), pis_sol, ND, hDsol(3,nlevmax), Tsol(2,nlevmax), Fisol(2,nlevmax), PDsol(nlevmax), PDsol2(nlevmax)

! Jcost calculations
!
real(kind=jprb), allocatable :: jcost(:,:)

END MODULE mod_greenf
