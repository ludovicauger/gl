subroutine biper(pgp,dimx,dimy,extx,exty)

! Purpose: biperiodicize an Aladin field
! Author: FBouttier CNRM June 2002
! Method: cosine interpolation (not the kosher Aladin way)
! Interface: see arguments below
! Externals: none

USE glkind, ONLY: jpim,jprb
USE constants, only : pi
implicit none
integer(kind=jpim), intent(in) :: dimx,dimy,extx,exty  ! internal domain size and extension size
real(kind=jprb), intent(inout) :: pgp(dimx,dimy)  ! 2-D field to process
! local variables
integer(kind=jpim) jx,jy,nx,ny

nx=dimx-extx ; ny=dimy-exty

!print*,'biper: biperiodicizing field',dimx,extx,dimy,exty
if (extx>0) then
  do jy=1,ny
    do jx=nx+1,dimx
      pgp(jx,jy)= pgp(nx,jy)+ &
!        real(jx-nx)/real(extx)*  &                            ! linear extension
       ( 1._jprb - cos( pi*real(jx-nx)/real(extx) ) )/2._jprb * &     ! cosine extension
       ( pgp(1,jy)-pgp(nx,jy))
    enddo
  enddo
endif

if (exty>0) then
  do jx=1,dimx
    do jy=ny+1,dimy
      pgp(jx,jy)=  pgp(jx,ny) + &
!        real(jy-ny)/real(exty)*      &                     ! linear extension
       ( 1._jprb - cos( pi*real(jy-ny)/real(exty) ) )/2._jprb * &     ! cosine extension
       (pgp(jx,1)-pgp(jx,ny))
    enddo
  enddo
endif

return
end
