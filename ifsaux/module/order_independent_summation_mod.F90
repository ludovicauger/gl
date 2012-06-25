MODULE ORDER_INDEPENDENT_SUMMATION_MOD

!**** ORDER_INDEPENDENT_SUMMATION_MOD

!     Purpose.
!     --------
!     Functions to perform global (over all processors) and 
!     local (per-processor) order-independent accurate summation
!     and order-independent inner products.

!**   Interface.
!     ----------

!        result = ORDER_INDEP_GLOBAL_SUM (P1)
!        result = ORDER_INDEP_LOCAL_SUM (P1)
!        result = ORDER_INDEP_DOT_PRODUCT (P1,P2,PW)

!        Input required arguments :
!        -------------------------
!           P1       -  A 1d array of KIND=JPRB reals
!           P2       -  A 1d array of KIND=JPRB reals. Same length as P1.

!        Input optional arguments :
!        -------------------------
!           PW       -  A 1d array of KIND=JPRB reals. Same length as P1.
!                       If specified. ORDER_INDEP_DOT_PRODUCT returns
!                       a weighted inner product. PW defines the weights.
!                       If not specified, ORDER_INDEP_DOT_PRODUCT returns
!                       an unweighted dot product of P and P2.
!
!           KNG (global sum only) - Global length of input array.
!
!           LD_ABORT_IFNOT_REPROD - Abort if results are not guaranteed
!                                   to be bit-reproducible. (Default=T)
!
!           LD_OPENMP             - .TRUE. => use openMP (Default is
!                                   .TRUE. for global sum, .FALSE. for
!                                   local sum.)

!        Output required arguments :
!        -------------------------
!           none

!     Author.
!     -------
!        Mike Fisher  ECMWF

!     Modifications.
!     --------------
!        Original: 2006-20-22

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE COMPENSATED_SUMMATION_MOD, ONLY : COMPENSATED_SUM, COMPENSATED_SUM_OMP, &
                                & COMPENSATED_DOT_PRODUCT, &
                                & COMPENSATED_DOT_PRODUCT_OMP
USE MPL_MODULE, ONLY : MPL_ALLREDUCE, MPL_ALLGATHERV, MPL_MYRANK, MPL_NPROC, &
                     & MPL_MESSAGE
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

SAVE
PRIVATE
PUBLIC ORDER_INDEP_GLOBAL_SUM, &
     & ORDER_INDEP_LOCAL_SUM,  &
     & ORDER_INDEP_DOT_PRODUCT

INTERFACE ORDER_INDEP_GLOBAL_SUM
  MODULE PROCEDURE ORDER_INDEP_GLOBAL_SUM
END INTERFACE

INTERFACE ORDER_INDEP_DOT_PRODUCT
  MODULE PROCEDURE ORDER_INDEP_DOT_PRODUCT
END INTERFACE

INTERFACE ORDER_INDEP_LOCAL_SUM
  MODULE PROCEDURE ORDER_INDEP_LOCAL_SUM
END INTERFACE

CONTAINS

FUNCTION ORDER_INDEP_LOCAL_SUM (PIN,LD_ABORT_IFNOT_REPROD,LD_OPENMP)

!-----------------------------------------------------------------
!  Returns an accurate local (i.e. on a single processor) sum of
!  the elements of PIN. The sum is bit-reproducible for any
!  ordering of the elements of PIN.
!
!  NB: PIN is unmodified on return
!
! Algorithm:
! ----------
!
!  The algorithm is based on Ogita et al. (2005) SIAM J. Sci. Computing,
!  Vol.26, No.6, pp1955-1988. This is based in turn on an algorithm
!  by Knuth (1969, seminumerical algorithms).
!
!  This version iterates the compensated sum algorithm until the
!  result is guaranteed to be within 4*eps of the true sum. It
!  then rounds the result to the nearest floating-point number
!  whose last three bits are zero, thereby guaranteeing an
!  order-independent result.
!
!  Author: Mike Fisher ECMWF 2006/02/08
!
!-----------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ORDER_INDEP_LOCAL_SUM
REAL(KIND=JPRB), INTENT(IN) :: PIN(:)
LOGICAL,OPTIONAL,INTENT(IN) :: LD_ABORT_IFNOT_REPROD, LD_OPENMP

INTEGER(KIND=JPIM) :: IN
REAL(KIND=JPRB) :: ZCORR,ZERR,ZOLDERR,ZBETA,ZRES
REAL(KIND=JPRB), ALLOCATABLE :: ZP(:)
LOGICAL :: LLABORT, LL_OPENMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), SAVE :: INMSG=0

INTEGER(KIND=JPIM), EXTERNAL :: N_PRECISION

IF (LHOOK) CALL DR_HOOK ('ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_LOCAL_SUM', &
                      &  0,ZHOOK_HANDLE)

IF (PRESENT(LD_ABORT_IFNOT_REPROD)) THEN
  LLABORT = LD_ABORT_IFNOT_REPROD
ELSE
  LLABORT = .TRUE.
ENDIF

IF (PRESENT(LD_OPENMP)) THEN
  LL_OPENMP = LD_OPENMP
ELSE
  LL_OPENMP = .FALSE.
ENDIF

IN = SIZE(PIN)

IF (REAL(2*IN,JPRB)*EPSILON(ZRES) >= 1.0) THEN
  CALL MPL_MESSAGE (CDMESSAGE='n is too large to guarantee error bounds', &
                    & CDSTRING='ORDER_INDEP_LOCAL_SUM',LDABORT=.TRUE.)
ENDIF

TEST_ARRAY_LENGTH: IF (IN>0) THEN
  ZOLDERR = HUGE(ZERR)

!--- Copy the input array. This avoids some tricky indexing, at the
!--- expense of some inefficency.

  ALLOCATE (ZP(IN))
  ZP(:) = PIN(:)

  K_LOOP: DO

!--- transform local arrays

    IF (LL_OPENMP) THEN
      CALL COMPENSATED_SUM_OMP (ZP,IN,ZCORR,ZERR)
    ELSE
      CALL COMPENSATED_SUM (ZP,IN,ZCORR,ZERR)
    ENDIF

!--- Calculate final result

    ZRES = ZP(IN) + ZCORR

!--- Calculate error bound. This is corollary 4.7 from Ogita et al. (2005)

    ZBETA = ZERR*(REAL(2*IN,JPRB)*EPSILON(ZRES)) &
         & /(1.0_JPRB - REAL(2*IN,JPRB)*EPSILON(ZRES))

    ZERR = EPSILON(ZRES)*ABS(ZRES) &
       & +(ZBETA + ( 2.0_JPRB*EPSILON(ZRES)*EPSILON(ZRES)*ABS(ZRES) &
       &            +3.0_JPRB*TINY(ZRES)))

!--- exit if the error is small enough

    IF (ZERR<4.0_JPRB*SPACING(ZRES)) EXIT K_LOOP

!--- Take appropriate action if ZRES cannot be sufficiently refined.

    IF (ZERR >= ZOLDERR) then
      INMSG=INMSG+1

      IF (INMSG<=100) THEN
        CALL MPL_MESSAGE ( &
            & CDMESSAGE= 'ORDER_INDEP_LOCAL_SUM: FALIED TO REFINE SUM', &
            & CDSTRING='ORDER_INDEP_LOCAL_SUM')
        CALL MPL_MESSAGE ( &
            & CDMESSAGE='WARNING: POSSIBLITY OF NON-REPRODUCIBLE RESULTS',&
            & CDSTRING='ORDER_INDEP_LOCAL_SUM')
      ENDIF

      IF (INMSG==100) THEN
        CALL MPL_MESSAGE ( &
            & CDMESSAGE='ORDER_INDEP_LOCAL_SUM: INMSG>100. OUTPUT SUPPRESSED',&
            & CDSTRING='ORDER_INDEP_LOCAL_SUM')
      ENDIF

      IF (LLABORT) THEN
        CALL MPL_MESSAGE (CDMESSAGE= &
                        & 'ABORT BECAUSE LD_ABORT_IFNOT_REPROD WAS SET', &
                        & CDSTRING='ORDER_INDEP_LOCAL_SUM',LDABORT=.TRUE.)
      ENDIF
    ENDIF

    ZOLDERR = ZERR

  ENDDO K_LOOP

!--- At this stage, we have guaranteed that ZRES is less than 4*EPS
!--- away from the exact sum. There are only eight floating point
!--- numbers in this range. So, if we find the nearest number that
!--- has its last three bits zero, then we have a reproducible result.

  ORDER_INDEP_LOCAL_SUM = ROUND (ZRES)

  DEALLOCATE (ZP)
ELSE TEST_ARRAY_LENGTH

  ORDER_INDEP_LOCAL_SUM = 0.0_JPRB

ENDIF TEST_ARRAY_LENGTH

IF (LHOOK) CALL DR_HOOK ('ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_LOCAL_SUM', &
                      &  1,ZHOOK_HANDLE)

END FUNCTION ORDER_INDEP_LOCAL_SUM

FUNCTION ORDER_INDEP_GLOBAL_SUM (PIN,KNG,LD_ABORT_IFNOT_REPROD, LD_OPENMP)

!-----------------------------------------------------------------
!
!  Returns an accurate global sum of the elements of PIN. The
!  sum is bit-reproducible for any distribution of PIN over
!  threads and tasks, and is independent of the ordering of the
!  elements of PIN.
!
!  NB: PIN is unmodified on return
!
! Arguments:
! ----------
!
! Required:
!
!   PIN                  - INTENT(IN) - The array to be summed.
!
!
! Optional:
!
!   KNG                  - INTENT(IN) - Global length of array.
!                 
!   LD_ABORT_IFNOT_REPRO - INTENT(IN) - Defines behaviour in case
!                                       a reproducible result cannot
!                                       be guaranteed.
!
!   LD_OPENMP            - INTENT(IN) - Use OpenMP parallelization.
!              
!
! Algorithm:
! ----------
!
!  The algorithm is based on Ogita et al. (2005) SIAM J. Sci. Computing,
!  Vol.26, No.6, pp1955-1988. This is based in turn on an algorithm
!  by Knuth (1969, seminumerical algorithms).
!
!  This version adds a second layer of parallelism on top of that
!  provided by COMPENSATED_SUM_OMP. It iterates the compensated 
!  summation until the result is guaranteed to be within 4*eps
!  of the true sum. It then rounds the result to the nearest
!  floating-point number whose last three bits are zero, thereby
!  guaranteeing an order-independent result.
!
!  Author: Mike Fisher ECMWF 2006/02/08
!
!-----------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ORDER_INDEP_GLOBAL_SUM

REAL(KIND=JPRB),             INTENT(IN) :: PIN(:)
INTEGER(KIND=JPIM),OPTIONAL, INTENT(IN) :: KNG
LOGICAL,           OPTIONAL, INTENT(IN) :: LD_ABORT_IFNOT_REPROD, LD_OPENMP

INTEGER(KIND=JPIM) :: J,IN,ING,INPROC
REAL(KIND=JPRB) :: ZCORR,ZERR,ZOLDERR,ZBUFFL(3),ZBETA,ZRES
REAL(KIND=JPRB), ALLOCATABLE :: ZPSUMS(:),ZPERRS(:),ZPCORS(:), &
                              & ZBUFFG(:),ZP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRECVCOUNTS(:)
LOGICAL :: LLABORT, LL_OPENMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), SAVE :: INMSG=0

INTEGER(KIND=JPIM), EXTERNAL :: N_PRECISION

IF (LHOOK) CALL DR_HOOK ('ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_GLOBAL_SUM', &
                      &  0,ZHOOK_HANDLE)

INPROC = MPL_NPROC()

IF (PRESENT(LD_ABORT_IFNOT_REPROD)) THEN
  LLABORT = LD_ABORT_IFNOT_REPROD
ELSE
  LLABORT = .TRUE.
ENDIF

IF (PRESENT(LD_OPENMP)) THEN
  LL_OPENMP = LD_OPENMP
ELSE
  LL_OPENMP = .TRUE.
ENDIF

IN = SIZE(PIN)

!--- global length of vector (needed for error bound calculation)

IF (.NOT.PRESENT(KNG)) THEN
  ING = IN
  IF (INPROC>1) THEN
    CALL MPL_ALLREDUCE (ING,'SUM',CDSTRING='ORDER_INDEP_GLOBAL_SUM')
  ENDIF
ELSE
  ING = KNG
  IF (KNG<IN) THEN
    CALL MPL_MESSAGE (CDMESSAGE='Specified KNG < SIZE(PIN)', &
                    & CDSTRING='ORDER_INDEP_GLOBAL_SUM',LDABORT=.TRUE.)
  ENDIF
ENDIF

IF (REAL(2*ING,JPRB)*EPSILON(ZRES) >= 1.0) THEN
  CALL MPL_MESSAGE (CDMESSAGE='n is too large to guarantee error bounds', &
                  & CDSTRING='ORDER_INDEP_GLOBAL_SUM',LDABORT=.TRUE.)
ENDIF

ALLOCATE (ZP(MAX(IN,1_JPIM)))
ALLOCATE (ZBUFFG(INPROC*SIZE(ZBUFFL)))
ALLOCATE (ZPSUMS(INPROC))
ALLOCATE (ZPERRS(INPROC))
ALLOCATE (ZPCORS(INPROC))

ZOLDERR = HUGE(ZERR)

!--- Copy the input array. This avoids some tricky indexing, at the
!--- expense of some inefficency.

IF (IN>0) THEN
  ZP(:) = PIN(:)
ELSE
  ZP(1) = 0.0_JPRB
ENDIF

K_LOOP: DO

!--- transform local arrays

  IF (IN>0) THEN
    IF (LL_OPENMP) THEN
      CALL COMPENSATED_SUM_OMP (ZP,IN,ZCORR,ZERR)
    ELSE
      CALL COMPENSATED_SUM (ZP,IN,ZCORR,ZERR)
    ENDIF
  ENDIF

!--- gather partial sums and error bounds to all processors

  ZBUFFL(1) = ZP(MAX(IN,1_JPIM))

  IF (IN>0) THEN
    ZBUFFL(2) = ZERR
    ZBUFFL(3) = ZCORR
  ELSE
    ZBUFFL(2) = 0.0_JPRB
    ZBUFFL(3) = 0.0_JPRB
  ENDIF

  IF (INPROC>1) then
!-- could use MPL_ALLGATHER here, if it existed!
    ALLOCATE (IRECVCOUNTS(INPROC))

    IRECVCOUNTS(:) = SIZE(ZBUFFL)

    CALL MPL_ALLGATHERV (ZBUFFL,ZBUFFG,IRECVCOUNTS, &
                       & CDSTRING='ORDER_INDEP_GLOBAL_SUM')
    DEALLOCATE (IRECVCOUNTS)

    DO J=1,INPROC
      ZPSUMS(J) = ZBUFFG(1+(J-1)*SIZE(ZBUFFL))
      ZPERRS(J) = ZBUFFG(2+(J-1)*SIZE(ZBUFFL))
      ZPCORS(J) = ZBUFFG(3+(J-1)*SIZE(ZBUFFL))
    ENDDO
  ELSE
    ZPSUMS(1) = ZBUFFL(1)
    ZPERRS(1) = ZBUFFL(2)
    ZPCORS(1) = ZBUFFL(3)
  ENDIF

!--- transform partial sums

  CALL COMPENSATED_SUM (ZPSUMS,INPROC,ZCORR,ZERR)
  ZERR  = ZERR  + SUM(ZPERRS)
  ZCORR = ZCORR + SUM(ZPCORS)

!--- Calculate final result

  ZRES = ZPSUMS(INPROC) + ZCORR

!--- Calculate error bound. This is corollary 4.7 from Ogita et al. (2005)

  ZBETA = ZERR*(REAL(2*ING,JPRB)*EPSILON(ZRES)) &
       & /(1.0_JPRB - REAL(2*ING,JPRB)*EPSILON(ZRES))

  ZERR = EPSILON(ZRES)*ABS(ZRES) &
     & +(ZBETA + ( 2.0_JPRB*EPSILON(ZRES)*EPSILON(ZRES)*ABS(ZRES) &
     &            +3.0_JPRB*TINY(ZRES)))

!--- update the last element of the local array

  ZP(MAX(IN,1_JPIM)) = ZPSUMS(MPL_MYRANK())

!--- exit if the global error is small enough

  IF (ZERR<4.0_JPRB*SPACING(ZRES)) EXIT K_LOOP

!--- Take appropriate action if ZRES cannot be sufficiently refined.

  IF (ZERR >= ZOLDERR) then
    INMSG=INMSG+1

    IF (INMSG<=100) THEN
      CALL MPL_MESSAGE ( &
          & CDMESSAGE= 'ORDER_INDEP_GLOBAL_SUM: FALIED TO REFINE SUM', &
          & CDSTRING='ORDER_INDEP_GLOBAL_SUM')
      CALL MPL_MESSAGE ( &
          & CDMESSAGE='WARNING: POSSIBLITY OF NON-REPRODUCIBLE RESULTS',&
          & CDSTRING='ORDER_INDEP_GLOBAL_SUM')
    ENDIF

    IF (INMSG==100) THEN
      CALL MPL_MESSAGE ( &
          & CDMESSAGE='ORDER_INDEP_GLOBAL_SUM: INMSG>100. OUTPUT SUPPRESSED',&
          & CDSTRING='ORDER_INDEP_GLOBAL_SUM')
    ENDIF

    IF (LLABORT) THEN
      CALL MPL_MESSAGE (CDMESSAGE= &
                      & 'ABORT BECAUSE LD_ABORT_IFNOT_REPROD WAS SET', &
                      & CDSTRING='ORDER_INDEP_GLOBAL_SUM',LDABORT=.TRUE.)
    ENDIF
  ENDIF

  ZOLDERR = ZERR

ENDDO K_LOOP

!--- At this stage, we have guaranteed that ZRES less than 4*EPS
!--- away from the exact sum. There are only four floating point
!--- numbers in this range. So, if we find the nearest number that
!--- has its last three bits zero, then we have a reproducible result.

ORDER_INDEP_GLOBAL_SUM = ROUND (ZRES)

DEALLOCATE (ZPCORS)
DEALLOCATE (ZPERRS)
DEALLOCATE (ZPSUMS)
DEALLOCATE (ZBUFFG)
DEALLOCATE (ZP)

IF (LHOOK) CALL DR_HOOK ('ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_GLOBAL_SUM', &
                      &  1,ZHOOK_HANDLE)

END FUNCTION ORDER_INDEP_GLOBAL_SUM

FUNCTION ORDER_INDEP_DOT_PRODUCT (P1,P2,PW,KNG,LD_ABORT_IFNOT_REPROD, &
                                & LD_OPENMP)

!-----------------------------------------------------------------
!
!  Returns an accurate global sum of the elements of P1*P2, or
!  P1*P2*PW. The result is identical to the result that would be
!  obtained by the following:
!
!  IF (PRESENT(PW)) THEN
!    PTEMP(:) = P1(:)*P2(:)*PW(:)
!  ELSE
!    PTEMP(:) = P1(:)*P2(:)
!  ENDIF
!  CALL ORDER_INDEP_GLOBAL_SUM (PTEMP,KNG,LD_ABORT_IFNOT_REPROD, &
!                              & LD_OPENMP)
!
!   This routine is provided only because the above is not very
!   cache-friendly.
!
!  NB: P1, P2 and PW are unmodified on return
!
! Arguments:
! ----------
!
! Required:
!
!   P1,P2                - INTENT(IN) - Arrays whose inner product is
!                                       to be calculated
!
!
! Optional:
!
!   PW                   - INTENT(IN) - Weight array defining the
!                                       metric for the inner product.
!
!   KNG                  - INTENT(IN) - Global length of array.
!                 
!   LD_ABORT_IFNOT_REPRO - INTENT(IN) - Defines behaviour in case
!                                       a reproducible result cannot
!                                       be guaranteed.
!
!   LD_OPENMP            - INTENT(IN) - Use OpenMP parallelization.
!              
!
! Algorithm:
! ----------
!
!  The algorithm is based on Ogita et al. (2005) SIAM J. Sci. Computing,
!  Vol.26, No.6, pp1955-1988. This is based in turn on an algorithm
!  by Knuth (1969, seminumerical algorithms).
!
!  This version adds a second layer of parallelism on top of that
!  provided by COMPENSATED_SUM_OMP. It iterates the compensated 
!  summation until the result is guaranteed to be within 4*eps
!  of the true sum. It then rounds the result to the nearest
!  floating-point number whose last three bits are zero, thereby
!  guaranteeing an order-independent result.
!
!  Author: Mike Fisher ECMWF 2006/02/08
!
!-----------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ORDER_INDEP_DOT_PRODUCT

REAL(KIND=JPRB),             INTENT(IN) :: P1(:), P2(:)
REAL(KIND=JPRB),   OPTIONAL, INTENT(IN) :: PW(:)
INTEGER(KIND=JPIM),OPTIONAL, INTENT(IN) :: KNG
LOGICAL,           OPTIONAL, INTENT(IN) :: LD_ABORT_IFNOT_REPROD, LD_OPENMP

INTEGER(KIND=JPIM) :: J,IN,ING,INPROC
REAL(KIND=JPRB) :: ZCORR,ZERR,ZOLDERR,ZBUFFL(3),ZBETA,ZRES
REAL(KIND=JPRB), ALLOCATABLE :: ZPSUMS(:),ZPERRS(:),ZPCORS(:), &
                              & ZBUFFG(:),ZP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRECVCOUNTS(:)
LOGICAL :: LLABORT, LL_OPENMP, LL_FIRST_ITER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), SAVE :: INMSG=0

INTEGER(KIND=JPIM), EXTERNAL :: N_PRECISION

IF (LHOOK) CALL DR_HOOK ( &
              &'ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_DOT_PRODUCT', &
              &  0,ZHOOK_HANDLE)

INPROC = MPL_NPROC()

IF (PRESENT(LD_ABORT_IFNOT_REPROD)) THEN
  LLABORT = LD_ABORT_IFNOT_REPROD
ELSE
  LLABORT = .TRUE.
ENDIF

IF (PRESENT(LD_OPENMP)) THEN
  LL_OPENMP = LD_OPENMP
ELSE
  LL_OPENMP = .TRUE.
ENDIF

IN = SIZE(P1)

IF (SIZE(P2)/=IN) THEN
  CALL MPL_MESSAGE (CDMESSAGE='SIZE(P2)/=SIZE(P1)', &
                  & CDSTRING='ORDER_INDEP_DOT_PRODUCT',LDABORT=.TRUE.)
ENDIF

IF (PRESENT(PW)) THEN
  IF (SIZE(PW)/=IN) THEN
    CALL MPL_MESSAGE (CDMESSAGE='SIZE(PW)/=SIZE(P1)', &
                    & CDSTRING='ORDER_INDEP_DOT_PRODUCT',LDABORT=.TRUE.)
  ENDIF
ENDIF

!--- global length of vector (needed for error bound calculation)

IF (.NOT.PRESENT(KNG)) THEN
  ING = IN
  IF (INPROC>1) THEN
    CALL MPL_ALLREDUCE (ING,'SUM',CDSTRING='ORDER_INDEP_DOT_PRODUCT')
  ENDIF
ELSE
  ING = KNG
  IF (KNG<IN) THEN
    CALL MPL_MESSAGE (CDMESSAGE='Specified KNG < SIZE(PIN)', &
                    & CDSTRING='ORDER_INDEP_DOT_PRODUCT',LDABORT=.TRUE.)
  ENDIF
ENDIF

IF (REAL(2*ING,JPRB)*EPSILON(ZRES) >= 1.0) THEN
  CALL MPL_MESSAGE (CDMESSAGE='n is too large to guarantee error bounds', &
                  & CDSTRING='ORDER_INDEP_DOT_PRODUCT',LDABORT=.TRUE.)
ENDIF

ALLOCATE (ZP(MAX(IN,1_JPIM)))
ALLOCATE (ZBUFFG(INPROC*SIZE(ZBUFFL)))
ALLOCATE (ZPSUMS(INPROC))
ALLOCATE (ZPERRS(INPROC))
ALLOCATE (ZPCORS(INPROC))

ZOLDERR = HUGE(ZERR)

!--- Copy the input array. This avoids some tricky indexing, at the
!--- expense of some inefficency.

IF (IN==0) THEN
  ZP(1) = 0.0_JPRB
ENDIF

LL_FIRST_ITER = .TRUE.

K_LOOP: DO

!--- transform local arrays

  IF (IN>0) THEN
    IF (LL_FIRST_ITER) THEN
      IF (PRESENT(PW)) THEN
        IF (LL_OPENMP) THEN
          CALL COMPENSATED_DOT_PRODUCT_OMP (P1,P2,PW,ZP,IN,ZCORR,ZERR)
        ELSE
          CALL COMPENSATED_DOT_PRODUCT     (P1,P2,PW,ZP,IN,ZCORR,ZERR)
        ENDIF
      ELSE
        IF (LL_OPENMP) THEN
          CALL COMPENSATED_DOT_PRODUCT_OMP (P1=P1,P2=P2,POUT=ZP, &
                                          & KN=IN,PCORR=ZCORR,PERR=ZERR)
        ELSE
          CALL COMPENSATED_DOT_PRODUCT     (P1=P1,P2=P2,POUT=ZP, &
                                          & KN=IN,PCORR=ZCORR,PERR=ZERR)
        ENDIF
      ENDIF
    ELSE
      IF (LL_OPENMP) THEN
        CALL COMPENSATED_SUM_OMP (ZP,IN,ZCORR,ZERR)
      ELSE
        CALL COMPENSATED_SUM     (ZP,IN,ZCORR,ZERR)
      ENDIF
    ENDIF
  ENDIF

!--- gather partial sums and error bounds to all processors

  ZBUFFL(1) = ZP(MAX(IN,1_JPIM))

  IF (IN>0) THEN
    ZBUFFL(2) = ZERR
    ZBUFFL(3) = ZCORR
  ELSE
    ZBUFFL(2) = 0.0_JPRB
    ZBUFFL(3) = 0.0_JPRB
  ENDIF

  IF (INPROC>1) then
!-- could use MPL_ALLGATHER here, if it existed!
    ALLOCATE (IRECVCOUNTS(INPROC))

    IRECVCOUNTS(:) = SIZE(ZBUFFL)

    CALL MPL_ALLGATHERV (ZBUFFL,ZBUFFG,IRECVCOUNTS, &
                       & CDSTRING='ORDER_INDEP_DOT_PRODUCT')
    DEALLOCATE (IRECVCOUNTS)

    DO J=1,INPROC
      ZPSUMS(J) = ZBUFFG(1+(J-1)*SIZE(ZBUFFL))
      ZPERRS(J) = ZBUFFG(2+(J-1)*SIZE(ZBUFFL))
      ZPCORS(J) = ZBUFFG(3+(J-1)*SIZE(ZBUFFL))
    ENDDO
  ELSE
    ZPSUMS(1) = ZBUFFL(1)
    ZPERRS(1) = ZBUFFL(2)
    ZPCORS(1) = ZBUFFL(3)
  ENDIF

!--- transform partial sums

  CALL COMPENSATED_SUM (ZPSUMS,INPROC,ZCORR,ZERR)
  ZERR  = ZERR  + SUM(ZPERRS)
  ZCORR = ZCORR + SUM(ZPCORS)

!--- Calculate final result

  ZRES = ZPSUMS(INPROC) + ZCORR

!--- Calculate error bound. This is corollary 4.7 from Ogita et al. (2005)

  ZBETA = ZERR*(REAL(2*ING,JPRB)*EPSILON(ZRES)) &
       & /(1.0_JPRB - REAL(2*ING,JPRB)*EPSILON(ZRES))

  ZERR = EPSILON(ZRES)*ABS(ZRES) &
     & +(ZBETA + ( 2.0_JPRB*EPSILON(ZRES)*EPSILON(ZRES)*ABS(ZRES) &
     &            +3.0_JPRB*TINY(ZRES)))

!--- update the last element of the local array

  ZP(MAX(IN,1_JPIM)) = ZPSUMS(MPL_MYRANK())

!--- exit if the global error is small enough

  IF (ZERR<4.0_JPRB*SPACING(ZRES)) EXIT K_LOOP

!--- Take appropriate action if ZRES cannot be sufficiently refined.

  IF (ZERR >= ZOLDERR) then
    INMSG=INMSG+1

    IF (INMSG<=100) THEN
      CALL MPL_MESSAGE ( &
          & CDMESSAGE= 'ORDER_INDEP_DOT_PRODUCT: FALIED TO REFINE SUM', &
          & CDSTRING='ORDER_INDEP_DOT_PRODUCT')
      CALL MPL_MESSAGE ( &
          & CDMESSAGE='WARNING: POSSIBLITY OF NON-REPRODUCIBLE RESULTS',&
          & CDSTRING='ORDER_INDEP_DOT_PRODUCT')
    ENDIF

    IF (INMSG==100) THEN
      CALL MPL_MESSAGE ( &
       & CDMESSAGE='ORDER_INDEP_DOT_PRODUCT: INMSG>100. OUTPUT SUPPRESSED',&
       & CDSTRING='ORDER_INDEP_DOT_PRODUCT')
    ENDIF

    IF (LLABORT) THEN
      CALL MPL_MESSAGE (CDMESSAGE= &
                      & 'ABORT BECAUSE LD_ABORT_IFNOT_REPROD WAS SET', &
                      & CDSTRING='ORDER_INDEP_DOT_PRODUCT',LDABORT=.TRUE.)
    ENDIF
  ENDIF

  ZOLDERR = ZERR

  LL_FIRST_ITER = .FALSE.
ENDDO K_LOOP

!--- At this stage, we have guaranteed that ZRES less than 4*EPS
!--- away from the exact sum. There are only four floating point
!--- numbers in this range. So, if we find the nearest number that
!--- has its last three bits zero, then we have a reproducible result.

ORDER_INDEP_DOT_PRODUCT = ROUND (ZRES)

DEALLOCATE (ZPCORS)
DEALLOCATE (ZPERRS)
DEALLOCATE (ZPSUMS)
DEALLOCATE (ZBUFFG)
DEALLOCATE (ZP)

IF (LHOOK) CALL DR_HOOK ( &
         &'ORDER_INDEPENDENT_SUMMATION_MOD:ORDER_INDEP_DOT_PRODUCT', &
         &  1,ZHOOK_HANDLE)

END FUNCTION ORDER_INDEP_DOT_PRODUCT

FUNCTION ROUND (PRES)

!-----------------------------------------------------------------
!
!  Returns the value of PRES rounded to the nearest floating-point
!  number that has its last three bits zero

!  The code to do this in Fortran is not nice, because Fortran
!  does not proved access to the binary representation for REALs.
!  Perhaps we should code it in c?

!  This works on big-endian and little-endian machines.
 
!  Author: Mike Fisher ECMWF 2006/02/08
!
!-----------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN) :: PRES
REAL(KIND=JPRB) :: ROUND

INTEGER(KIND=JPIM) :: II(2),IEQUIV(8),INTS_PER_REAL,J,I_LOW_WORD
REAL(KIND=JPRB)    :: ZZ(2),ZUP,ZDOWN

INTEGER(KIND=JPIM), EXTERNAL :: N_PRECISION


II(:)=1
ZZ(:)=1.0_JPRB
INTS_PER_REAL=N_PRECISION(ZZ)/N_PRECISION(II)

IF (INTS_PER_REAL>SIZE(IEQUIV)) THEN
  CALL MPL_MESSAGE (CDMESSAGE='INTS_PER_REAL>SIZE(IEQUIV)', &
                    & CDSTRING='ORDER_INDEP_GLOBAL_SUM',LDABORT=.TRUE.)
ENDIF

!--- Test whether big-endian or little-endian

ZUP = -1.0_JPRB
IEQUIV(1:INTS_PER_REAL) = TRANSFER(ZUP,IEQUIV(1:INTS_PER_REAL))

IF (IEQUIV(1)==0) THEN
  I_LOW_WORD = 1                ! Little-endian
ELSE
  I_LOW_WORD = INTS_PER_REAL    ! Big-endian
ENDIF

!--- Find the nearest number with all 3 lowest-order bits zeroed

IEQUIV(1:INTS_PER_REAL) = TRANSFER(PRES,IEQUIV(1:INTS_PER_REAL))
ZUP    = PRES
ZDOWN  = PRES

IF (IBITS(IEQUIV(I_LOW_WORD),0,3)/=0) THEN
  DO J=1,4
    ZUP=NEAREST(ZUP,1.0_JPRB)
    IEQUIV(1:INTS_PER_REAL) = TRANSFER(ZUP,IEQUIV(1:INTS_PER_REAL))
    IF (IBITS(IEQUIV(I_LOW_WORD),0,3)==0) EXIT

    ZDOWN=NEAREST(ZDOWN,-1.0_JPRB)
    IEQUIV(1:INTS_PER_REAL) = TRANSFER(ZDOWN,IEQUIV(1:INTS_PER_REAL))
    IF (IBITS(IEQUIV(I_LOW_WORD),0,3)==0) EXIT
  ENDDO

  IF (IBITS(IEQUIV(I_LOW_WORD),0,3)/=0) THEN
    CALL MPL_MESSAGE (CDMESSAGE='THIS IS NOT POSSIBLE', &
                    & CDSTRING='ORDER_INDEP_GLOBAL_SUM',LDABORT=.TRUE.)
  ENDIF
ENDIF

ROUND = TRANSFER(IEQUIV(1:INTS_PER_REAL),PRES)

END FUNCTION ROUND

END MODULE ORDER_INDEPENDENT_SUMMATION_MOD
