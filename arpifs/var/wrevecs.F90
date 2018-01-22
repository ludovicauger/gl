SUBROUTINE WREVECS (KNITS,KMAXIT,PEVALS,PBNDS,PBLIM,PMINEVAL,&
 & PV,YD_PLANCV,KNGOOD,PTHETA)  

!-----------------------------------------------------------------------
!   WREVECS - Called from CONGRAD. Computes and saves eigenvectors.

!   Purpose.
!   --------

!   Interface.
!   ----------
!      CALL WREVECS (...)

!      Explicit arguments: 

!      Inputs: knits   -- Number of Lanczos vectors.
!              kmaxit  -- First dimension of 'pv'.
!              pevals  -- Approximate eigenvalues (Ritz values).
!              pbnds   -- Error bounds on eigenvectors.
!              pblim   -- Error bound below which eigenvector is 'good'.
!              pmineval-- Lower bound for acceptable eigenvalues
!              pv      -- Eigenvector matrix of tridiagonal problem.
!              yd_plancv  -- Lanczos vectors
!      Outputs: kngood -- Number of eigenvectors writen.
!               ptheta -- Eigenvalues .

!      Implicit output: eigenvalues and eigenvectors are saved in YOMVCGL
!   Externals.   
!   ----------

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!    Mike Fisher  *ECMWF*  20/5/94

!   Modifications.
!   --------------
!    Y.Tremolet 02-08-06: Use control_vectors.
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!    J.Hague       24-Feb-2004 CY29R1 Tuning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMVCGL  , ONLY : YVCGLEV   ,RCGLEV   ,NVCGLEV
USE CONTROL_VECTORS_MOD, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, &
                          & DOT_PRODUCT, ASSIGNMENT(=)
USE OML_MOD, ONLY : OML_MAX_THREADS, OML_MY_THREAD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNITS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXIT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVALS(KNITS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBNDS(KNITS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBLIM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMINEVAL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KMAXIT+1,KNITS) 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PLANCV(KMAXIT+1) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNGOOD 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTHETA(KMAXIT) 
REAL(KIND=JPRB) :: Z_DLA

INTEGER(KIND=JPIM) :: I, IJ, JK, JM, JJ, ISIZE, IBLOCK, IBEG, IEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--- Count and collect converged eigenvalues

IF (LHOOK) CALL DR_HOOK('WREVECS',0,ZHOOK_HANDLE)
KNGOOD = 0
DO JK=KNITS,1,-1
  IF (PBNDS(JK) <= PBLIM .AND. PEVALS(JK) > PMINEVAL) THEN
    KNGOOD=KNGOOD+1
    PTHETA(KNGOOD) = PEVALS(JK)
  ENDIF
ENDDO

WRITE (NULOUT,'(/)')
WRITE (NULOUT,*)'Calculating eigenvectors for the following eigenvalues:'
WRITE (NULOUT,*) PTHETA(1:KNGOOD)
WRITE (NULOUT,'(/)')

IF (ALLOCATED(RCGLEV)) DEALLOCATE(RCGLEV)
ALLOCATE (RCGLEV(KNGOOD))
WRITE(NULOUT,9990) 'RCGLEV   ',SIZE(RCGLEV),SHAPE(RCGLEV)

RCGLEV(:) = PTHETA(1:KNGOOD)

NVCGLEV = KNGOOD

IF (ALLOCATED(YVCGLEV)) THEN
  DO I=1,SIZE(YVCGLEV)
    CALL DEALLOCATE_CTLVEC(YVCGLEV(I))
  ENDDO
  DEALLOCATE(YVCGLEV)
ENDIF

ALLOCATE (YVCGLEV(KNGOOD))
DO I=1,KNGOOD
  CALL ALLOCATE_CTLVEC(YVCGLEV(I))
ENDDO

!--- Calculate converged eigenvectors

IJ=0
DO JM=KNITS,1,-1

  IF (PBNDS(JM) <= PBLIM .AND. PEVALS(JM) > PMINEVAL) THEN
    IJ = IJ+1
    CALL GSTATS(1239,0)
    YVCGLEV(IJ) = 0.0_JPRB
    ISIZE=SIZE(YVCGLEV(IJ)%DATA)
    IBLOCK=(ISIZE-1)/OML_MAX_THREADS()+1
    IF(ISIZE > 0)THEN
!$OMP PARALLEL PRIVATE(ibeg,iend,jk)
      IBEG=(OML_MY_THREAD()-1)*IBLOCK+1
      IEND=MIN(ISIZE,OML_MY_THREAD()*IBLOCK)
      DO JK=1,KNITS-1,2
        YVCGLEV(IJ)%DATA(IBEG:IEND) = YVCGLEV(IJ)%DATA(IBEG:IEND) &
           & + YD_PLANCV(JK  )%DATA(IBEG:IEND) * PV(JK  ,JM) &
           & + YD_PLANCV(JK+1)%DATA(IBEG:IEND) * PV(JK+1,JM)
      ENDDO
      IF(MOD(KNITS,2) /= 0) THEN
        YVCGLEV(IJ)%DATA(IBEG:IEND) = YVCGLEV(IJ)%DATA(IBEG:IEND) &
           & + YD_PLANCV(KNITS)%DATA(IBEG:IEND) * PV(KNITS,JM) 
      ENDIF
!$OMP END PARALLEL
    ENDIF
    CALL GSTATS(1239,1)

    DO JK=1,IJ-1
      Z_DLA=DOT_PRODUCT (YVCGLEV(JK),YVCGLEV(IJ))
      CALL GSTATS(1239,0)
      IF(ISIZE > 0)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
        DO JJ = 1,ISIZE
          YVCGLEV(IJ)%DATA(JJ) = YVCGLEV(IJ)%DATA(JJ) - Z_DLA*YVCGLEV(JK)%DATA(JJ)
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
      CALL GSTATS(1239,1)
    ENDDO

    Z_DLA=DOT_PRODUCT (YVCGLEV(IJ),YVCGLEV(IJ))
    CALL GSTATS(1239,0)
    IF(ISIZE > 0)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jj)
      DO JJ = 1,ISIZE
        YVCGLEV(IJ)%DATA(JJ) = YVCGLEV(IJ)%DATA(JJ) / SQRT(Z_DLA)
      ENDDO
!$OMP END PARALLEL DO
    ENDIF
    CALL GSTATS(1239,1)
  ENDIF
ENDDO

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
IF (LHOOK) CALL DR_HOOK('WREVECS',1,ZHOOK_HANDLE)
END SUBROUTINE WREVECS
