subroutine setran (KCONSEED)

!*** *SETRAN* - Sets the seed for the random number generator

!   Purpose.
!   --------

!      To set the seed for the random number generator.

!   Interface.
!   ----------

!      CALL SETRAN(KCONSEED)

!      INPUT: KCONSEED - integer to control the seeding

!   Externals.
!   ----------
!      RANSET

!   Method.
!   -------

!      The seed is set to a function of the initial time of the run,
!      and of an input integer KCONSEED.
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
!      R. Buizza     15/12/98  -  add input integer KCONSEED
!      Jan Haseler   10/04/02  -  fix for too large numbers on p690

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMRIP   , ONLY : NINDAT   ,NSSSSS


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KCONSEED
INTEGER_M, DIMENSION(:), ALLOCATABLE :: iseed
REAL_B,    DIMENSION(100) :: zran

!     LOCAL INTEGER SCALARS
INTEGER_M :: idigits, iradix, is, isize, j, jdigit, iscale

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

!--- generate a unique number from the date and the input KCONSEED

ztim = RJUDAT(NCCAA(NINDAT),NMM(NINDAT),NDD(NINDAT))&
      &-1720994.5_JPRB + real(NSSSSS,JPRB)/86400._JPRB &
      &-2581470.3_JPRB*KCONSEED

!--- multiply by an irrational number to randomize the bits and scale
!--- to between 0 and 1.

ztim = FRACTION(zirr1*ABS(ztim))

!--- loop over the number of seeds

do j=1,isize

!--- reverse the bits and scale to between 0 and HUGE

!--- On the p690, RANDOM_NUMBER fails if iseed(1) is greater than
!--- 1073217535 * 2

  zs = _ZERO_
  zt = ztim
  do jdigit=1,idigits
    zt = zt*iradix
    is = int(zt)
    zt = zt-is
    zs = (zs+is)/iradix
  enddo

  iscale=MIN( HUGE(iseed(1))/2, 1073217535 )
  iseed(j) = 1 + 2*int( iscale*zs )

!--- multiply by a different irrational number to avoid simply rotating
!--- the seeds

  ztim = FRACTION (zirr2*ztim)
enddo

!--- set the seeds

call RANDOM_SEED (PUT = iseed)

DEALLOCATE (iseed)

!--- exercise the generator to remove any trace of correlation

call RANDOM_NUMBER1 (zran,SIZE(zran))

return
end
