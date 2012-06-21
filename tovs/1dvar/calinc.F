      SUBROUTINE CALINC(C,CREL,XKT,ETB,KCHAN,NCHAN,LNPF,
     *                  DRAD,PROFB,PROFN,DPROF,IFAIL)

! ROUTINE.
! --------
!     CALINC 

! PURPOSE.
! --------
!     ROUTINE CALLED BY VARAN TO CALCULATE PROFILE ADJUSTMENTS
!     FOR A GIVEN VECTOR OF RADIANCE (TB) DEPARTURES USING NEWTONIAN
!     ITERATION TO MINIMIZE A COST FUNCTION (ROGERS 76 FORMULATION)
!     ALSO CHECKS THE RADIANCE DEPARTURES ARE NOT MORE THAN 
!     4 TIMES (XK.C.XK(TR)+E).


! DX = (XB-X(N)).I'+[C.XK(TR).(XK.C.XK(TR)+E)-1].[YM-Y(X(N))-XK.(XB-X(N)] 

!    where I' -  diagonal matrix with I'(J,J) = CREL(J,J)/C(J,J)

! INTERFACE.
! ----------
!     CALL CALINC(C,CREL,XKT,ETB,KCHAN,NCHAN,LNPF,DRAD,PROFB,
!    *            PROFN,DPROF,IFAIL)


! INPUT.
! ------
!   C     -  background error covariance           
!   CREL  -  damped background error covariance
!   XKT    - transpose of Jacobian matrix
!   ETB   -  brightness temperature error covariance matrix   
!   KCHAN -  indices of adjusting TOVS channels
!   NCHAN -  number of adjusting channels
!   LNPF  -  length of profile vector
!   DRAD  -  vector of brightness temperature departures 
!   PROFB -  background profile vector
!   PROFN -  current profile vector


! OUTPUT.
! -------
!   DPROF  - vector of profile adjustments PROF(n+1) = PROF(n) + DPROF
!   IFAIL  - radiance departure to large if not zero


! EXTERNALS.
! ----------
!    SPOTRF - LAPACK Choleski Factorization Routine
!    F07FEF - NAG Matrix Inversion Routine
!    DMINV  - Local Inversion Routine (if no NAG available)                

! AUTHOR.
! -------
! Tony McNally (July 95)
! Modified to include first guess check R. Saunders (Nov 96)
! Converted to F90 B. Harris (Jun 97)

! Declarations
! ------------
#include "param_1dvar.h"
!  Dummy Variables

      INTEGER, INTENT(IN)  :: NCHAN, LNPF
      INTEGER, INTENT(IN)  :: KCHAN(NCHAN)
      REAL,    INTENT(IN)  :: C(LNPF,LNPF), CREL(LNPF,LNPF)
      REAL,    INTENT(IN)  :: XKT(LNPF,NCHAN), ETB(NCHAN,NCHAN)
      REAL,    INTENT(IN)  :: DRAD(NCHAN), PROFB(LNPF), PROFN(LNPF)
      REAL,    INTENT(OUT) :: DPROF(LNPF)
      INTEGER, INTENT(OUT) :: IFAIL

!  Local Variables

      REAL    :: W1(LNPF,NCHAN), W2(NCHAN,NCHAN)
!     INTEGER :: WK1(NCHAN), WK2(NCHAN)
!     REAL    :: WK3(NCHAN), DET
      REAL    :: DPFN(LNPF), DRAD1(NCHAN)
      REAL    :: XK(NCHAN,LNPF)
      DOUBLE PRECISION :: DL_DOUBLE
      REAL    :: Z_REAL

      INTEGER :: I, ICHAN, INFO

! Start of Routine
! ----------------

      DPFN = 0.0

!  Compute W2 = XK.C.XK(TR) + E

      XK = TRANSPOSE(XKT)            ! Re-transpose input Jacobian
      W1 = MATMUL(CREL,XKT)          ! Form W1 = C.XK(TR)
      W2 = MATMUL(XK,W1) + ETB       ! Form W2 = XK.C.XK(TR) + E

!  Check radiance departure is not greater than 4x(XK.C.XK(TR)+E)

      DO ICHAN=1, NCHAN
        IF (DRAD(ICHAN)*DRAD(ICHAN) > 16.0*W2(ICHAN,ICHAN)) THEN
          IFAIL = 500 + KCHAN(ICHAN)
        ENDIF
      ENDDO

!  Form DRAD1 = YM - Y(X(N)) - XK.(XB-X(N))

      DO I=1, LNPF-8              ! Avoids zero problems for fixed parameters
        DPFN(I) = PROFB(I) - PROFN(I)
        IF (I >= LNPF-7) DPFN(I) = DPFN(I)*CREL(I,I)/C(I,I)
      END DO   
      DRAD1 = DRAD - MATMUL(XK,DPFN) 

!  Invert matrix W2 and multiply by DRAD1 (uncomment if NAG not available)

!     CALL DMINV(W2,NCHAN,DET,WK1,WK2,WK3)! Form inverse W2 = [XK.C.XK(TR)+E]-1
!     DRAD1 = MATMUL(W2,DRAD1)    ! Form DRAD1 -> W2^(-1)*DRAD1

!  Alternatively solve W2*X=DRAD1 -> X=W2^(-1)*DRAD1, X -> DRAD1

      INFO = 0
      IF (KIND(DL_DOUBLE) == KIND(Z_REAL)) THEN
        CALL DPOTRF('L',NCHAN,W2,NCHAN,INFO)
      ELSE
        CALL SPOTRF('L',NCHAN,W2,NCHAN,INFO)
      ENDIF

      IF (INFO /= 0) STOP 'CALINC: CHOLESKI ERROR'

      IF (KIND(DL_DOUBLE) == KIND(Z_REAL)) THEN
        CALL DPOTRS('L',NCHAN,1,W2,NCHAN,DRAD1,NCHAN,INFO)
      ELSE
        CALL SPOTRS('L',NCHAN,1,W2,NCHAN,DRAD1,NCHAN,INFO)
      ENDIF

      IF (INFO /= 0) STOP 'CALINC: INVERSION ERROR'

!  Form DPROF = (X-XB)I' + W1 . W2^(-1) . (YM-Y(X(N))-XK.(XB-X(N) )

      DPROF = DPFN +  MATMUL(W1,DRAD1)

! End of Routine
! --------------

      RETURN
      END SUBROUTINE CALINC
