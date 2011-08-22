subroutine vvel(&
  & pvbh   ,&! (I) - vertical function B on half levels
  & pvdelb ,&! (I) - delta(B) across the layers
  & pim_s  ,&! (I) - derivative of surface pressure pi_S
  & pv     ,&! (I) - v wind
  & pvm    ,&! (I) - derivative of v wind (horizontal divergence)
  & pdelp  ,&! (I) - delta(pi) across the layers
  & prdelp ,&! (I) - 1/delta(pi)
  & plnpr  ,&! (I) - delta term (approximation of d(pi)/pi)
  & palph  ,&! (I) - alpha term
  & prtgr  ,&! (I) - conversion term
  & prpref ,&! (I) - 1/pi on full levels
  & pvvel   &! (O) - omega/pi
&)

! -----
! PURPOSE:
!   Diagnostics of term omega/pi (omega = d/dt pi) for 2D vertical 
!   plane ALADIN. Calls gpcty.
!
! EXTERNALS:
!   gpcty  (arp)
!
! ORIGINAL:
!   16-08-2002, J. Masek
!
! MODIFICATIONS:
!   02-01-2006, J. Masek
!     All modules merged into mod_aux.
!
! -----

use glkind, only: jpim,jprb
use mod_aux, only: lrubc, lvercor, ndgl, nflevg

implicit none

! -----
! I/O arguments
! -----

real(kind=jprb), intent(in)  :: pvbh  (0:nflevg)
real(kind=jprb), intent(in)  :: pvdelb(  nflevg)

real(kind=jprb), intent(in)  :: pim_s(ndgl)

real(kind=jprb), intent(in)  :: pv    (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: pvm   (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: pdelp (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: prdelp(ndgl,   nflevg)
real(kind=jprb), intent(in)  :: plnpr (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: palph (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: prtgr (ndgl,   nflevg)
real(kind=jprb), intent(in)  :: prpref(ndgl,   nflevg)

real(kind=jprb), intent(out) :: pvvel (ndgl,   nflevg)

! -----
! local arrays
! -----

real(kind=jprb) :: zevt  (ndgl)
real(kind=jprb) :: zpil_s(ndgl)

real(kind=jprb) :: zu       (ndgl,   nflevg)
real(kind=jprb) :: zvcrssaf (ndgl,   nflevg)
real(kind=jprb) :: zvcrssah (ndgl, 0:nflevg)
real(kind=jprb) :: zvcasrsf (ndgl,   nflevg)
real(kind=jprb) :: zvcasrsh (ndgl, 0:nflevg)
real(kind=jprb) :: zvcrssafl(ndgl,   nflevg)
real(kind=jprb) :: zvcrssafm(ndgl,   nflevg)
real(kind=jprb) :: zevel    (ndgl, 0:nflevg)
real(kind=jprb) :: zsdiv    (ndgl, 0:nflevg)
real(kind=jprb) :: zsdvbc   (ndgl, 0:nflevg)
real(kind=jprb) :: zdivdp   (ndgl,   nflevg)

! =====

zevt  (:) = 0.0_jprb
zpil_s(:) = 0.0_jprb

zu       (:, :) = 0.0_jprb
zvcrssaf (:, :) = 0.0_jprb
zvcrssah (:, :) = 0.0_jprb
zvcasrsf (:, :) = 0.0_jprb
zvcasrsh (:, :) = 0.0_jprb
zvcrssafl(:, :) = 0.0_jprb
zvcrssafm(:, :) = 0.0_jprb

! compute omega/pi (array pvvel)
call gpcty(lvercor, ndgl, ndgl, 1, ndgl, nflevg, pvdelb, pvbh,  &
  &  zu, pv, pvm, zevt, lrubc,  &
  &  pdelp, prdelp, plnpr, palph, prtgr, zpil_s, pim_s,  &
  &  zvcrssaf, zvcrssah, zvcasrsf, zvcasrsh, zvcrssafl, zvcrssafm,  &
  &  zevel, pvvel, zsdiv, zsdvbc, zdivdp, prpref, 'GPCTY')

return
end subroutine vvel

