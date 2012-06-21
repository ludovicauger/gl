subroutine dysave (n,y,s,ys,m,nys,jmin,jmax,ybar,sbar,select,&
                   &iiter,ol,jol,eps,size,mode,plev,io)

#include "tsmbkind.h"
#include "hugekind.h"

use yom_distributed_vectors


IMPLICIT NONE
INTEGER_M :: n,m,select,nys,jmin,jmax,iiter,jol(m),mode,plev,io
REAL_B :: ol(m),eps,size
REAL_H :: ys

type (distributed_vector) :: y, s
type (distributed_vector),dimension(m) :: ybar, sbar


!----

!     Save a pair (y,s)/sqrt(ys) in YBAR and SBAR and update the
!     Oren-Luenberger factor OLFACT.

!     Input:

!       ys: Euclidean scalar product (y,s). Must be positive.
!       nys: number of (y,s) pairs having been received. Must be
!         initialized to 0 before calling dysave for the first time.
!       select monitors the selection of the pairs (y,s) to build the
!         l-BFGS preconditioning matrix, with the following meanings:
!         =0: no particular selection, FIFO policy
!         =1: mexican selection (the pairs are distributed uniformely
!             on the iteration counter iiter for a particular CG run,
!             at each new run the previous pairs are discarded and a
!             new l-bfgs matrix is build from scratch)
!         =2: selection by the Rayleigh quotient; the aim is to obtain
!             uniformely distributed OL factors in the logarithmic
!             scale
!       iiter: integer giving the index of the current inner iteration
!         when dysave is called.
!       jol(m): jol(i) is the index of the pair (y,s) with the i-th
!         smallest OL factor.
!       eps = epsilon for detecting negative curvature directions,
!         whose square root is used for selecting good pairs.
!       size: scalar preconditioner.

!     Output:

!       mode: output mode
!         =-1: the (y,s) pair is not selected
!         =0 : good call,
!         =1 : the number m of pairs that can be stored in (ybar,sbar)
!              is <= 0.
!         =2 : ys <= 0.
!         =3 : unknown value of select

!----

! --- local variables

INTEGER_M :: i,i2,j,jcour,odiff
REAL_B :: rmin,r,olmed,oldq,newq,ol0,ol1,ol2,ol3,olx,olvar,olvar1,olvar2,expo
REAL_H :: olf

! --- check the input

if (m <= 0) then
  mode=1
  if (plev >= 1) write (io,900) m
  return
endif
900 format (/" dysave-ERROR: non positive number of updates m = ",i5)

if (ys <= _ZERO_) then
  mode=2
  if (plev >= 1) write (io,901) ys
  901 format (/" dysave-ERROR: non positive scalar product",&
   &" (y,s) = ",1pd12.5)
  return
endif

! --- initialization

mode=0
rmin=1.e-20_JPRB

! --- Oren-Luenberger factor

!     call dpseuclid (n,y,y,olf)
!     olf=ys/olf

!     for a quadratic function, I prefer

call dpseuclid (n,s,s,olf)
olf=olf/ys
!>          print *,"olf=",olf
if (plev >= 5) write (io,902) olf
902 format (/4x,"dysave: inverse Oren-Luenberger factor: ",&
        &"|s|^2/(y,s) = ",1pe10.3)

! --- select the pair to discard if any and update the pointers

!     --- is this a good pair to save ?

if (select >= 0.and. olf < sqrt(eps)) then
  mode=-1
  return
endif

!     --- accept any pair, discard the oldest one

if (select == 0) then
  if (nys == 0) then
    jmin=1
    jmax=0
  endif
  nys=nys+1
  jmax=jmax+1
  if (jmax > m) jmax=jmax-m
  if (nys > m) then
    jmin=jmin+1
    if (jmin > m) jmin=jmin-m
  endif
  jcour=jmax
  ol(jcour)=olf

!     --- mexican selection

elseif (select == 1) then
  if (iiter == 1) nys=0
  if (nys == 0) then
    jmin=1
    jmax=0
    do i=1,m
      jol(i)=0
    enddo
  endif
  nys=nys+1
  if (nys <= m) then
    jmax=jmax+1
    jol(jmax)=iiter
    jcour=jmax
  elseif (m == 2) then
    jol(2)=iiter
    jcour=2
  elseif (m > 2) then

!         --- reject current pair if iiter is too close to jol(m-1)
!             jol gives the iteration number of the selected pairs
!             they are supposed to be in order of iteration
!             here jmin=1 and jmax=m (always)

    odiff=jol(m)-jol(m-1)
    if (iiter-jol(m)  <  odiff) then
      mode=-1
      return
    endif

!         --- select the pair jcour to discard

    do j=1,m-1
      jcour=j+1
      if (jol(jcour)-jol(j)  ==  odiff) goto 10
    enddo
    10 continue

!         --- shift the other (ybar,sbar) and jol
!>>>>>>>>>>>> playing with pointers instead of with the actual pairs
!             would yield a saving in time (TO DO if the selection is
!             efficient)

    do j=jcour+1,m
      jol(j-1)=jol(j)
      ybar(j-1)%local(:) = ybar(j)%local(:)
      sbar(j-1)%local(:) = sbar(j)%local(:)
    enddo
    jol(m)=iiter
    jcour=m
  endif
  ol(jcour)=olf
!         print *,"jol=",(jol(i),i=1,m)

!     --- selection by the Rayleigh quotient

elseif (select == 2) then

!>>>>>>>> the following should be changed in the futur so that a
!         matrix build in a previous CG run could be updated (TO DO)

  if (iiter == 1) nys=0
  if (nys == 0) then
    jmin=1
    jmax=0
    do i=1,m
      jol(i)=0
    enddo
  endif

!         --- it remains to set nys, jmax, jcour, ol(), and jol()

  if (m == 1) then
    nys=1
    jmax=1
    jcour=1
    ol(1)=olf
    jol(1)=1
  elseif (nys < m) then

!             --- select the current pair, since there is enough space
!                 to save it

    jmax=jmax+1
    jcour=jmax
    ol(jcour)=olf

!             --- it remains to set jol(); for this, sort the saved
!                 pairs according to their OL factor

    if (nys == 0) then
      jol(1)=1
    else

!                 --- find the smallest index i2 such that
!                     ol(jol(i2)) >= olf, this is the position of the
!                     current OLF

      i2=1
      101 continue
      if (ol(jol(i2)) >= olf) goto 102
      i2=i2+1
      if (i2 <= nys) goto 101
      102 continue

!                 --- shift jol(i), for i>=i2

      if (i2 <= nys) then
        do i=nys,i2,-1
          jol(i+1)=jol(i)
        enddo
      endif
      jol(i2)=jcour
    endif
    nys=nys+1

  else

!             --- here, if the current (y,s) is selected, an older one
!                 must be discarded;

!                 here, nys>=m (updated at the end of the ELSE), jmax=m
!                 (no longer udated); it remains to set jcour (inside
!                 the long if-then-else below and ol(jcour)=olf (at the
!                 end of the ELSE);

!                 start by finding the smallest index i2 such that
!                 ol(jol(i2)) >= olf, this is the position of the
!                 current OLF

    i2=1
    103 continue
    if (ol(jol(i2)) >= olf) goto 104
    i2=i2+1
    if (i2 <= m) goto 103
    104 continue
    if (i2 == 1) then

!                 --- olf is smaller than all the other OL factors
!                     ==> save the (y,s) pair

      jcour=jol(1)
    elseif (i2 > m) then

!                 --- olf is greater than all the other OL factors
!                     ==> save the (y,s) pair

      jcour=jol(m)
    elseif (m == 2) then

!                 --- reject the (y,s) pair, since when m=2, we want to
!                     save the pairs with the extreme OL factors

      mode=-1
      return
    elseif (i2 == 2) then

!                 --- check whether to replace the pair jol(2), by
!                     looking at jol(1), jol(2), and jol(3)

      olmed=sqrt(ol(jol(1))*ol(jol(3)))
      oldq=ol(jol(2))/olmed
      if (oldq < 1.e0_JPRB) oldq=1.e0_JPRB/oldq
      newq=olf/olmed
      if (newq < 1.e0_JPRB) newq=1.e0_JPRB/newq
      if (newq >= oldq) then
        mode=-1
        return
      endif
      jcour=jol(2)
    elseif (i2 == m) then

!                 --- check whether to replace the pair jol(m-1), by
!                     looking at jol(m-2), jol(m-1), and jol(m)

      olmed=sqrt(ol(jol(m-2))*ol(jol(m)))
      oldq=ol(jol(m-1))/olmed
      if (oldq < 1.e0_JPRB) oldq=1.e0_JPRB/oldq
      newq=olf/olmed
      if (newq < 1.e0_JPRB) newq=1.e0_JPRB/newq
      if (newq >= oldq) then
        mode=-1
        return
      endif
      jcour=jol(m-1)
    else

!                 --- here m>=4;
!                     check whether to replace the pair jol(i2-1) or
!                     jol(i2), by looking at jol(i2-2), jol(i2-1),
!                     jol(i2), and jol(i2+1)

      ol0=log(ol(jol(i2-2)))
      ol1=log(ol(jol(i2-1)))
      ol2=log(ol(jol(i2)))
      ol3=log(ol(jol(i2+1)))
      olx=log(olf)
      olvar =max(ol1-ol0,ol2-ol1,ol3-ol2)
      olvar1=max(olx-ol0,ol2-olx,ol3-ol2)
      olvar2=max(ol1-ol0,olx-ol1,ol3-olx)
      if (olvar <= min(olvar1,olvar2)) then
        mode=-1
        return
      elseif (olvar1 < olvar2) then
        jcour=jol(i2-1)
      else
        jcour=jol(i2)
      endif
    endif

!             --- save the pair

    nys=nys+1
    ol(jcour)=olf
  endif
!>          print *," "
!>          print *,(ol(i),i=1,min(nys,m))
!>          print *,"jol=",(jol(i),i=1,min(nys,m))
!>          write(6,999) (ol(jol(i)),i=1,min(nys,m))
!>  999     format (1pe12.6,2x,50(e12.6,2x))
else

!     --- unknown value of select

  mode=3
  if (plev >= 1) write (io,903) select
  903 format (/" dysave-ERROR: unknown selection procedure,"" select = ",i5)
  return
endif

! --- store ybar et sbar

r=sqrt(1.e0_JPRB/ys)
ybar(jcour)%local(:) = r*y%local(:)
sbar(jcour)%local(:) = r*s%local(:)

! --- save the OL factor

!     --- the simplest strategy is to take the OL factor at the
!         first CG iteration (the function is supposed to be
!         quadratic)

if (nys == 1) size=olf

!     --- another strategy is to take the geometric means of the
!         previous OL factors (taking the d'OL factor, the closest
!         in the logarithmic scale to this geometric means give
!         approximately the same results)

olmed=1.e0_JPRB
expo=1.e0_JPRB/real(min(nys,m),JPRB)
do j=1,min(nys,m)
  olmed=olmed*(ol(j)**expo)
enddo
size = olmed
!      print *,"ol=",(ol(j),j=1,min(nys,m))
!      print *,"olmed=",olmed

1000 return
end
