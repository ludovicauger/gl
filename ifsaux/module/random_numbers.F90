MODULE random_numbers

!**** *RANDOM_NUMBERS*  - Portable Random Number Generator

!     Purpose.
!     --------
!           Generate machine-independent pseudo-random numbers

!**   Interface.
!     ----------
!        CALL initialize_random_numbers (iseed)
!        CALL uniform_distribution      (zx)
!        CALL gaussian_distribution     (zx)

!        Explicit arguments :
!        --------------------
!        iseed : integer seed in the range [0,HUGE(iseed)]
!        px    : array to receive random numbers in the range
!                In the case of uniform_distribution, px has values in the range [0.0,1.0)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        Based loosly on ZUFALL (Petersen, 1994).

!        The main difference between this generator and ZUFALL is that integer arithmetic
!        is used. This ensures portability to vector machines that implement different
!        real arithmetic. In particular, vector machines often implement non-IEEE
!        arithmetic for their vector pipes. This routine will give identical results for
!        any integer type with at least 32 bits.

!        The generator is a lagged-Fibonacci generator: x(i) = x(i-p) + x(i-q) mod 2**m.
!        Lagged-Fibonacci generators have very long repeat periods: (2**q -1) * 2**(m-1)
!        (i.e about 2.85E191 for q=607, m=30). They pass most tests for randomness.

!        p and q must be chosen carefully. Values from the following table are OK.
!        Larger values give better random numbers, but smaller values are more
!        cache-friendly.

!          q         p
!        9689      4187
!        4423      2098
!        2281      1029
!        1279       418
!         607       273
!         521       168
!         250       103
!         127        63
!          97        33
!          55        24
!          43        22
!          31        13
!          24        10

!        The initial q values of x are set using a simple linear congruential generator.
!        Mascagni et al (1995) show how to choose different sets of initial values that
!        are guaranteed to be drawn from different maximal-length cycles. I have not
!        implemented this. Thus, it is possible that different seeds will produce
!        sequences drawn from the same cycles. However, given the enormous length of
!        the maximal-length cycles, the chances that two sequences generated using 
!        different seeds will overlap is vanishingly small.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Petersen W.P., 1994, Lagged Fibonacci Series Random Number Generator
!                             for the NEC SX-3. International Journal of High Speed Computing
!                             Vol. 6, No. 3, pp387-398.
!        Mascagni M., Cuccaro S.A., Pryor D.V., Robinson M.L., 1995,
!                             A Fast, High Quality and Reproducible Parallel Lagged-Fibonacci
!                             Pseudorandom Number Generator. Journal of Computational Physics
!                             Vol 119. pp211-219.

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2002-09-25
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

PRIVATE
PUBLIC initialize_random_numbers, uniform_distribution, gaussian_distribution

INTEGER(KIND=JPIM), PARAMETER      :: jpp=273, jpq=607
INTEGER(KIND=JPIM), PARAMETER      :: jpmm=30
INTEGER(KIND=JPIM), PARAMETER      :: jpm=2**jpmm
INTEGER(KIND=JPIM), PARAMETER      :: jpnumsplit=(jpq-2)/(jpp-1)
INTEGER(KIND=JPIM), PARAMETER      :: jplensplit=(jpq-jpp+jpnumsplit-1)/jpnumsplit
INTEGER(KIND=JPIM)                 :: iused
INTEGER(KIND=JPIM), DIMENSION(jpq) :: ix
LOGICAL                   :: l_initialized
REAL(KIND=JPRB)                    :: zrm

DATA l_initialized /.false./

CONTAINS

SUBROUTINE initialize_random_numbers (iseed)

!-------------------------------------------------------------------------------
! Initialize fibgen
!-------------------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: jpa=16807, jpb=2147483647, jpc=127773, jpr=2836, jpmask=123459876
INTEGER(KIND=JPIM), INTENT(IN) :: iseed
INTEGER(KIND=JPIM) :: idum,jk,jj
REAL(KIND=JPRB), DIMENSION(9999) :: zwarmup

!-------------------------------------------------------------------------------
! Initialize the buffer using a linear congruential generator
! (RAN0 from Numerical Recipies).
!-------------------------------------------------------------------------------

idum = ABS(IEOR(iseed,jpmask))
if (idum==0) idum=jpmask

DO jj=1,jpq
  jk=idum/jpc
  idum=jpa*(idum-jk*jpc)-jpr*jk
  if (idum<0) idum=idum+jpb
  ix(jj)=IBITS(idum,0,jpmm)
ENDDO

!-------------------------------------------------------------------------------
! A maximal-length sequence is guaranteed provided at least one element of ix
! is odd.
!-------------------------------------------------------------------------------

ix(1) = IBSET(ix(1),0)

!-------------------------------------------------------------------------------
! Initialize some constants
!-------------------------------------------------------------------------------

l_initialized=.true.
iused=jpq
zrm=1.0_JPRB/REAL(jpm,JPRB)

!-------------------------------------------------------------------------------
! Check the calculation of jpnumsplit and jplensplit.
!-------------------------------------------------------------------------------

IF (jpp+jpnumsplit*jplensplit < jpq) THEN
  CALL abor1 ('initialize_random_numbers: upper limit of last loop < jpq')
ENDIF

IF (jplensplit >=jpp) THEN
  CALL abor1 ('initialize_random_numbers: loop length > jpp')
ENDIF

IF (jpnumsplit>1) THEN
  IF ((jpq-jpp+jpnumsplit-2)/(jpnumsplit-1) < jpp) THEN
    CALL abor1 ('initialize_random_numbers: jpnumsplit is bigger than necessary')
  ENDIF
ENDIF

!-------------------------------------------------------------------------------
! Warm up the generator.
!-------------------------------------------------------------------------------

CALL uniform_distribution (zwarmup)

RETURN
END SUBROUTINE initialize_random_numbers

SUBROUTINE uniform_distribution (px)

!--------------------------------------------------------------------------------
! Generate uniformly distributed random numbers in the range 0.0<= px < 1.0
!--------------------------------------------------------------------------------

REAL(KIND=JPRB), DIMENSION(:), INTENT(OUT)  :: px
INTEGER(KIND=JPIM) :: jj, jk, in, ifilled

IF (.NOT.l_initialized) THEN
  CALL abor1 ('uniform_distribution called before initialize_random_numbers')
ENDIF

!--------------------------------------------------------------------------------
! Copy numbers that were generated during the last call, but not used.
!--------------------------------------------------------------------------------

in=SIZE(px)
ifilled=0

DO jj=iused+1,MIN(jpq,in+iused)
  px(jj-iused) = ix(jj)*zrm
  ifilled=ifilled+1
ENDDO

iused=iused+ifilled

IF (ifilled==in) RETURN

!--------------------------------------------------------------------------------
! Generate batches of jpq numbers until px has been filled
!--------------------------------------------------------------------------------

DO WHILE (ifilled<in)

!--------------------------------------------------------------------------------
! Generate jpq numbers in vectorizable loops. The first loop is length jpp. The
! remaining jpq-jpp elements are calculated in loops of length shorter than jpp.
!--------------------------------------------------------------------------------

!OCL NOVREC
  DO jj=1,jpp
    ix(jj) = ix(jj) + ix(jj-jpp+jpq)
    if (ix(jj)>=jpm) ix(jj) = ix(jj)-jpm
  ENDDO

  DO jk=1,jpnumsplit
!OCL NOVREC
    DO jj=1+jpp+(jk-1)*jplensplit,MIN(jpq,jpp+jk*jplensplit)
      ix(jj) = ix(jj) + ix(jj-jpp)
      if (ix(jj)>=jpm) ix(jj) = ix(jj)-jpm
    ENDDO
  ENDDO

  iused = MIN(jpq,in-ifilled)
  px(ifilled+1:ifilled+iused) = ix(1:iused)*zrm
  ifilled = ifilled+iused
ENDDO

RETURN
END SUBROUTINE uniform_distribution

SUBROUTINE gaussian_distribution (px)

!--------------------------------------------------------------------------------
! Generate normally-distributed random numbers using the Box-Muller method.
!
! NB: this routine does not use buffering. This means that the following calls:
!     call gaussian_distribution (zx(1:k))
!     call gaussian_distribution (zx(k+1:n))
! will produce different numbers for elements k+1 onwards than the single call:
!     call gaussian_distribution (zx(1:n))
!--------------------------------------------------------------------------------

REAL(KIND=JPRB), INTENT(OUT) :: px(:)
INTEGER(KIND=JPIM) :: ilen, j
REAL(KIND=JPRB) :: zfac, ztwopi
REAL(KIND=JPRB) :: zx(SIZE(px)+1)

!--------------------------------------------------------------------------------
! Generate uniform random points in the range [0,1)
!--------------------------------------------------------------------------------

CALL uniform_distribution (zx)

!--------------------------------------------------------------------------------
! Generate gaussian deviates using Box-Muller method
!--------------------------------------------------------------------------------

ztwopi = 8.0_JPRB*ATAN(1.0_JPRB)
ilen=SIZE(px)

DO j=1,ilen-1,2
  zfac = SQRT(-2.0_JPRB*LOG(1.0_JPRB-zx(j)))
  px(j  ) = zfac*COS(ztwopi*zx(j+1))
  px(j+1) = zfac*SIN(ztwopi*zx(j+1))
ENDDO

!--------------------------------------------------------------------------------
! Generate the last point if ilen is odd
!--------------------------------------------------------------------------------

IF (MOD(ilen,2) /= 0) THEN
  zfac = SQRT(-2.0_JPRB*LOG(1.0_JPRB-zx(ilen)))
  px(ilen) = zfac*COS(ztwopi*zx(ilen+1))
ENDIF

RETURN
END SUBROUTINE gaussian_distribution

END MODULE random_numbers
