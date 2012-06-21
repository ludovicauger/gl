subroutine setran

!*** *SETRAN* - Sets the seed for the random number generator

!   Purpose.
!   --------

!      To set the seed for the random number generator.

!   Interface.
!   ----------

!      CALL SETRAN

!   Externals.
!   ----------
!      RANSET

!   Method.
!   -------

!      The seed is set to a function of the initial time of the run.
!      For dates chosen at random, the seeds are approximately
!      uniformly distributed between 1 and HUGE(0). A highly nonlinear
!      function is used to reduce the possibility of correlations
!      between random sequences generated for different initial dates.

!   Reference.
!   ----------
!      None yet!

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original      01/02/94
!      M. Fisher     20/09/95  -  reduce chance of the same seed being
!                                 repeated.
!      M. Fisher     15/01/96  -  fortran 90

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE

INTEGER_M, DIMENSION(:), ALLOCATABLE :: iseed
REAL_B,    DIMENSION(100) :: zran

!     LOCAL INTEGER SCALARS
INTEGER_M :: idigits, iradix, is, isize, j, jdigit

!     LOCAL REAL SCALARS
REAL_B :: RDAY, zirr1, zirr2, zs, zt, ztim

#include "fcttim.h"

iradix  = RADIX(ztim)
idigits = DIGITS(ztim)
zirr1 = _HALF_*(sqrt(5._JPRB)-_ONE_)
zirr2 = _ONE_/(8._JPRB*atan(_ONE_))

!--- determine how many integers are required for the seed

call RANDOM_SEED (SIZE = isize)
ALLOCATE (iseed(isize))

!--- generate a unique number from the date

ztim = RJUDAT(NCCAA(NINDAT),NMM(NINDAT),NDD(NINDAT))&
      &-1720994.5_JPRB + real(NSSSSS,JPRB)/86400._JPRB

!--- multiply by an irrational number to randmoise the bits and scale
!--- to between 0 and 1.

ztim = FRACTION(zirr1*ztim)

!--- loop over the number of seeds

do j=1,isize

!--- reverse the bits and scale to between 0 and HUGE

  zs = _ZERO_
  zt = ztim
  do jdigit=1,idigits
    zt = zt*iradix
    is = int(zt)
    zt = zt-is
    zs = (zs+is)/iradix
  enddo

  iseed(j) = 1 + 2*int( (HUGE(iseed(1))/2)*zs )

!--- multiply by a different irrational number to avoid simply rotating
!--- the seeds

  ztim = FRACTION (zirr2*ztim)
enddo

!--- set the seeds

call RANDOM_SEED (PUT = iseed)

write (NULOUT,*) 'Random number seed(s) set to ',iseed
DEALLOCATE (iseed)

!--- exercise the generator to remove any trace of correlation

call RANDOM_NUMBER (zran)

return
end
