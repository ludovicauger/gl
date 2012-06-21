subroutine gasdev (pvec,klen)

!**** *GASDEV*   -  Gaussian Random Number Generator.

!     PURPOSE.
!     --------

!        To generate a vector of independent, normally distributed
!        random numbers, each with zero mean and unit variance.

!     INTERFACE.
!     ----------

!       *CALL* *GASDEV* (PVEC,KLEN)

!       INPUT:   KLEN  -  Number of random numbers required.
!       OUTPUT:  PVEC  -  Vector of random numbers.

!     METHOD.
!     -------

!       The routine is a vectorized version of the routine 'gasdev'
!       from the book Numerical Recipies (2nd edition, 1992, Press et
!       al., Pub: CUP). It uses the Box-Muller method. See Numerical
!       Recipies for a derivation.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!       Numerical Recipies, 2nd Edition, 1992, Press et al., pp 279-280

!     AUTHOR.
!     -------

!     Mike Fisher *ECMWF*

!     MODIFICATIONS.
!     --------------

!     Original:   94:12:13
!     Mike Fisher 96:08:01 - Improved vectorization on the Fujitsu
!     Mike Fisher 97:07:25 - Avoid failure if random_number returns zero

!-----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: klen

REAL_B :: pvec(klen),zv(klen+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: j

!     LOCAL REAL SCALARS
REAL_B :: zfac, ztwopi


!--- generate random points in the square 0<x<=1, 0<y<=1

call random_number1(zv,klen+1)
zv(:) = _ONE_ - zv(:)

!--- generate gaussian deviates using Box-Muller method

ztwopi = 8.0_JPRB*atan(_ONE_)

do j=1,klen-1,2
  zfac = sqrt(-_TWO_*log(zv(j)))
  pvec(j  ) = zfac*cos(ztwopi*zv(j+1))
  pvec(j+1) = zfac*sin(ztwopi*zv(j+1))
enddo

!--- generate last point if klen is odd

if (mod(klen,2) /= 0) then
  zfac = sqrt(-_TWO_*log(zv(klen)))
  pvec(klen) = zfac*cos(ztwopi*zv(klen+1))
endif

return
end



