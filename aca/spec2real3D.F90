subroutine spec2real(kind=jprb)3D(kx,ky,ksp,truncx,truncy,ispecini,ispecfin,p2d,p1d)

!   Purpose: does an Aladin spectral-to-gridpoint transform
!           This routine is a simple wrapper for the TAL Arpege/IFS
!         Aladin transform package, hiding complications related to argument
!         kinds and explicit interfaces.
!           The Aladin spectral-to-gridpoint transform is essentially a
!         double-FFT transform, plus the Aladin elliptical truncation and
!         specific ordering of spectral and gridpoint arrays (which is
!         what we need to read/write Aladin files). Also, the TAL transforms
!         supports vectorization, MPI and OpenMP distribution.

!   Author: FBouttier CNRM oct 2001

!   Method: following the Mats Hamrud doc of the TFL package, and Gabor Radnoti
!         doc of the TAL adaptation:
!           We set up one single transform configuration on one processor.
!           Routine etrans_inq provides the allocation information for gridpoint
!         and spectral arrays.
!           Some spectral array reordering is necessary because glkind, only: jpim,jprb
!           Some spectral array reordering is necessary because the TAL internal
!         order is not the one use din Aladin files. We use the Aladin file
!         index arrays here, but we could also get the information from
!         etrans_inq.
!           Gridpoint arrays are given as packed in a 1-D array, which we
!         convert to a 2-D array.

!   Interface: p1d,ksp: input spectral array, as read in the Aladin file, and
!         its dimension
!              p2d,kx,ky: output gridpoint array, including extension
!         (=biperiodicization) non-physical zone, and its dimensions along 
!         x (E-W) and y (N-S) directions.

!   Externals: 
!         module parkind1 (it provides KIND values jpim/jprb)
!         setup_trans0 esetup_trans einv_trans etrans_inq: routines from the
!            TAL package AND their matching interface blocks

!   Remarks:
!         In the Aladin spectral ordering, m is the zonal (i.e. x) wavenumber,
!       n is the meridian (i.e. y) wavenumber. Spectral values are grouped
!       per blocks of 4 real(kind=jprb) values, (cn,sn,cm,sm) where cx/sx are
!       respectively the cosine and sine coeffs in the FFT.
!         The truncation of m for each n is defined internally to the transform
!       by subroutine ELLIPS (that provides an isotropic spectral resolution)

!         The gridpoint values are ordered starting from the SW corner, so the
!       rows must be swapped for GRIB encoding (unlike Meso-NH).
!         To exclude the extension zone from the gridpoint array, use
!       p2d(1:kx-extx,1:ky-exty)


use glkind, only: jpim,jprb
use yomhook, only : lhook

implicit none
integer(kind=jpim), intent(in) :: ksp,kx,ky,truncx,truncy
real(kind=jprb), intent(inout) :: p1d(ksp)
real(kind=jprb), intent(out) :: p2d(kx,ky)
integer(kind=jpim) dimx,dimy
integer(kind=jpim) ispecini(0:truncy),ispecfin(0:truncy)
integer(kind=jpim) nspec,ngptot,jj,ii,jn,jm
integer(kind=jpim),allocatable :: kloen(:)
real(kind=jprb),allocatable :: zspbuf(:,:),zgpbuf(:,:,:)
integer(kind=jpim),allocatable :: kesm0(:)  ! optional
logical lfirstime
!
interface
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "einv_trans.h"
#include "edir_trans.h"
#include "etrans_inq.h"
end interface
!
dimx=kx
dimy=ky
!
print*,'dimx=',dimx,'  dimy=',dimy,'  ksp=',ksp
print*,'truncx=',truncx,'  truncy=',truncy
print*,'ispecini=',ispecini
print*,'ispecfin=',ispecfin
!
  call etrans_inq(kgptot=ngptot,kspec=nspec)
print*,'nspec=',nspec,'     ngptot=',ngptot
if(allocated(zspbuf)) deallocate(zspbuf) ; allocate(zspbuf(1,nspec))
if(nspec>ksp) call abor1('esperee error: too small input spectral array')

! reorder Aladin :  file ordering = coeffs per blocks of m, 4 real(kind=jprb)s per coeff
!           Aladin array ordering = coeffs per blocks of n, 4 real(kind=jprb)s per coeff
zspbuf(1,1:nspec)=p1d(1:nspec)
ii=1
do jm=0,truncx*4+4,4
  do jn=0,truncy
  if (ispecini(jn)+jm+3<=ispecfin(jn)) then
    zspbuf(1,ii:ii+3)=p1d(ispecini(jn)+jm:ispecini(jn)+jm+3)
    ii=ii+4
  endif
 enddo
enddo
if(ii/=nspec+1) call abor1('esperee internal error on spectral reordering')

if(allocated(zgpbuf)) deallocate(zgpbuf) ; allocate(zgpbuf(ngptot,1,1))
print*,'esperee: calling TAL spectral transform'
call einv_trans(pspscalar=zspbuf(:,:),pgp=zgpbuf(:,:,:))

! Load gridpoint array, one row per latitude row
do jj=1,dimy
  p2d(:,dimy-jj+1)=zgpbuf(dimx*(jj-1)+1:dimx*(jj-1)+dimx,1,1)
enddo

return
end
