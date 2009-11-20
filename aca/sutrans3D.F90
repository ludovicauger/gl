!-------------------------------------------------------------------
subroutine sutrans3D(dimx,dimy,ndgux,truncx,truncy,ispecini,ispecfin,nspec)

!   Purpose: 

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

integer(kind=jpim) dimx,dimy,ndgux,truncx,truncy
integer(kind=jpim) ispecini(0:truncy),ispecfin(0:truncy)
integer(kind=jpim) nspec,ngptot,jj,ii,jn,jm
integer(kind=jpim),allocatable :: kloen(:),kesm0(:)

!
interface
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "edir_trans.h"
#include "etrans_inq.h"
end interface
!
lhook=.false.

! Setup Aladin spectral transform 

  print*,'ereespe: setting up spectral transform...'
  call setup_trans0(kprintlev=0,ldmpoff=.true.)

  ! Define grid shape
  if (.not.allocated(kloen)) allocate(kloen(2*dimy))
  kloen(:)=dimx
  call esetup_trans(kmsmax=truncx,ksmax=truncy,kdgux=ndgux,kdgl=dimy,kloen=kloen)
  print*,'ereespe: esetup_trans done'

  ! Load spectral array index table
  allocate(kesm0(0:truncy))
  call etrans_inq(kgptot=ngptot,kspec=nspec,kesm0=kesm0)
  print*,'ereespe:ngptot=',ngptot,' nspec=',nspec,' dimx*dimy=',dimx*dimy

  ispecini(:)=kesm0(:)
  ispecfin(0:truncy-1)=kesm0(1:truncy)-1
  ispecfin(truncy)=nspec
  do jn=0,truncy
    if((jn<10).or.(jn>truncy-10)) print*,'ereespe setup: jn,ispecini,ispecfin,diff=', &
                             jn,ispecini(jn),ispecfin(jn),ispecfin(jn)-ispecini(jn)+1
  enddo

return
end

