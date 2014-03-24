subroutine bilinear(f,s,wx,wy,g)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

!     bilinear performs a bi-linear interpolation 
!     on input function f(1..2,1..2)
!     with mask function s(1..2,1..2) acting as a conditioner
!     the weights are stored in wx(1..2) and wy(1..2)

!     output is returned in g (yet a scalar)

implicit none
!                        ! input arguments
!                          ---------------
!     only array indices 1..2 are used; 0..3 declared for compatibility with bicubic
real(kind=jprb) :: f(0:3,0:3)    ! input function f
real(kind=jprb) :: s(0:3,0:3)    ! mask function s
real(kind=jprb) :: wx(0:3)       ! weights along x-direction
real(kind=jprb) :: wy(0:3)       ! weights along y-direction

!                        ! output arguments
!                          ----------------
real(kind=jprb) :: g             ! result of interpolation

!     local variables

real(kind=jprb) :: ssum,snorm
integer(kind=jpim) :: jx,jy
real(kind=jprb) :: zrx1,zrx2,zwx12
real(kind=jprb) :: zry1,zry2,zwy12
real(kind=jprb) :: rcrit,rdif

data rcrit/0.01/

!     the values wx and wy represent the (normalized) distances
!     of the target point to the input grid lines
!     input grid must be regular, but not necessarily equidistant
!     it is assumed that the target point is always in the inner square

!     reset weights to minimum values of 1 %

!     x-direction

zwx12=wx(1)+wx(2)
zrx1=wx(1)/zwx12
zrx2=wx(2)/zwx12
if (zrx1 < rcrit) then
  	rdif = (rcrit-zrx1)*zwx12
  	wx(1) = wx(1)+rdif
  	wx(2) = wx(2)-rdif
else if (zrx2 < rcrit) then
  	rdif = (rcrit-zrx2)*zwx12
  	wx(1) = wx(1)-rdif
  	wx(2) = wx(2)+rdif
endif

!     y-direction

zwy12=wy(1)+wy(2)
zry1=wy(1)/zwy12
zry2=wy(2)/zwy12
if (zry1 < rcrit) then
  	rdif = (rcrit-zry1)*zwy12
  	wy(1) = wy(1)+rdif
  	wy(2) = wy(2)-rdif
else if (zry2 < rcrit) then
  	rdif = (rcrit-zry2)*zwy12
  	wy(1) = wy(1)-rdif
  	wy(2) = wy(2)+rdif
endif

!     -----------------------------------------------------------
!     now weight-values are far enough from zero and
!     bilinear interpolation can safely be done 

ssum  = 0.
snorm = 0.
do jy=1,2
  	do jx=1,2
  	  ssum  = ssum  + s(jx,jy)*f(jx,jy)/(wx(jx)*wy(jy))
  	  snorm = snorm + s(jx,jy)         /(wx(jx)*wy(jy))
  	enddo
enddo

g = ssum/snorm

return
end subroutine bilinear
