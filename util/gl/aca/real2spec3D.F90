!-------------------------------------------------------------------
subroutine real(kind=jprb)2spec3D(kx,ky,ksp,truncx,truncy,ispecini,ispecfin,p2d,p1d)

!   Purpose: does an Aladin gridpoint-to-spectral transform
!            see the doc in subroutine esperee

!   Remarks: esperee use glkind, only: jpim,jprb
!   Remarks: esperee uses index tables from Aladin file header, here we
!            get them from etrans_inq.

!   Interface: p1d,ksp: output spectral array, as written in the Aladin file, and
!         its dimension
!              p2d,kx,ky: input gridpoint array, including extension
!         (=biperiodicization) non-physical zone, and its dimensions along
!         x (E-W) and y (N-S) directions.

!   Externals:
!         module parkind1             (it provides KIND values jpim/jprb)
!         setup_trans0 esetup_trans edir_trans etrans_inq: routines from the
!            TAL package AND their matching interface blocks

!   Remarks:
!         In the Aladin spectral ordering, m is the zonal (i.e. x) wavenumber,
!       n is the meridian (i.e. y) wavenumber. Spectral values are grouped
!       per blocks of 4 real(kind=jprb) values, (cn,sn,cm,sm) where cx/sx are
!       respectively the cosine and sine coeffs in the FFT.
!         The truncation of m for each n is defined internally to the transform
!       by subroutine ELLIPS (that provides an isotropic spectral resolution)

!         The gridpoint values are ordered starting from the SW corner.


use glkind, only: jpim,jprb
use yomhook, only : lhook
implicit none
integer(kind=jpim), intent(in) :: ksp,kx,ky,truncx,truncy
real(kind=jprb), intent(out) :: p1d(ksp)
real(kind=jprb), intent(in) :: p2d(kx,ky)
integer(kind=jpim) dimx,dimy
integer(kind=jpim) ispecini(0:truncy),ispecfin(0:truncy)
integer(kind=jpim) nspec,ngptot,jj,ii,jn,jm
integer(kind=jpim),allocatable :: kloen(:),kesm0(:)
real(kind=jprb),allocatable,save :: zspbuf(:,:),zgpbuf(:,:,:)
!
interface
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "edir_trans.h"
#include "etrans_inq.h"
end interface
!


dimx=kx
dimy=ky
print*,'dimx=',dimx,'  dimy=',dimy,'  ksp=',ksp
print*,'truncx=',truncx,'  truncy=',truncy
print*,'ispecini=',ispecini
print*,'ispecfin=',ispecfin

  call etrans_inq(kgptot=ngptot,kspec=nspec)

! Allocate work arrays
if(.not.allocated(zgpbuf))then
  allocate(zgpbuf(ngptot,1,1))
else
  if(size(zgpbuf)<ngptot) call abor1('ereespe error: too small gpbuf array')
endif
if(.not.allocated(zspbuf)) then
  allocate(zspbuf(1,nspec))
else
  if(size(zspbuf)>ksp) call abor1('ereespe error: too small output spectral array')
endif

! Pack gridpoint array, one row after the other
zspbuf=0._jprb
do jj=1,dimy
  zgpbuf(dimx*(jj-1)+1:dimx*(jj-1)+dimx,1,1)=p2d(:,dimy-jj+1)
enddo
print*,'ereespe: calling TAL spectral transform'
zspbuf(:,:)=0._jprb
call edir_trans(pspscalar=zspbuf(:,:),pgp=zgpbuf(:,:,:))
print*,'ereespe: spectral values=',zspbuf
!stop
! reorder Aladin :  file ordering = coeffs per blocks of m, 4 real(kind=jprb)s per coeff
!           Aladin array ordering = coeffs per blocks of n, 4 real(kind=jprb)s per coeff
ii=1
p1d=0._jprb
do jm=0,truncx*4+4,4
  do jn=0,truncy
  if (ispecini(jn)+jm+3<=ispecfin(jn)) then
    p1d(ispecini(jn)+jm:ispecini(jn)+jm+3) = zspbuf(1,ii:ii+3)
    ii=ii+4
  endif
 enddo
enddo

if(ii/=nspec+1) call abor1('ereespe internal error on spectral reordering')

return
end

