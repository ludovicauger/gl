SUBROUTINE EIGENMD(PMATRIX,PMODES,PEIGENV,KDIM)

!**** *EIGENMD*   - Computes eigenvalues and eigenvectors

!     Purpose.
!     --------

!     Method.
!     -------
!           Computes eigenvalues and eigenvectors of a square matrix
!           PMATRIX of dimension KDIM. The eigenvalues and eigenvectors
!           are ordered. The eigenvectors are normalized and their sign's are
!           fixed so as to ensure reproducibility of the final matrix of
!           normal modes. A matrix of normal modes PMODES is constructed.

!**   Interface.
!     ----------
!        *CALL* *EIGENMD(PMATRIX,PMODES,KDIM)*

!        Explicit arguments :
!        --------------------
!           Input:
!                   PMATRIX  -  Square matrix of dimension KDIM
!                   KDIM     -  Dimension of square matrix PMATRIX
!           Output:
!                   PMODES   -  Matrix of normalized eigenvectors of the
!                               matrix PMATRIX
!                   PEIGENV  -  Vector of eigenvalues of the matrix PMATRIX

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     EIGSOL - An interface to RG (an eigenvalue/vector solver in EISPACK)
!     SCORDO - sort eigenvalues/vectors
!     MINV   - sort eigenvalues/vectors

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        None
!        2000-09-13 M.Fisher: don't square-root the eigenvalues
!     ------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISAMAX



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



INTEGER_M :: IWO(KDIM)

REAL_B :: PMATRIX(KDIM,KDIM)
REAL_B :: PMODES (KDIM,KDIM)
REAL_B :: PEIGENV(KDIM)
REAL_B :: ZA(KDIM,KDIM),  ZFR(KDIM), ZFI(KDIM)
REAL_B :: ZMO(KDIM,KDIM), ZWO(KDIM), ZWORK(2*KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IER, ISIGN, J, JI, JJ, JL1, JL2

!     LOCAL REAL SCALARS
REAL_B :: ZSUM, ZSUMI, ZTES

!     ------------------------------------------------------------------

!*       1.   SOLVE EIGEN PROBLEM
!             -------------------
DO JL1=1,KDIM
  DO JL2=1,KDIM
    ZA(JL1,JL2) = PMATRIX(JL1,JL2)
  ENDDO
ENDDO

CALL EIGSOL(KDIM,KDIM,ZA,ZFR,ZFI,1,ZMO,IWO,ZWO,IER)
IF(IER /= 0)THEN
  CALL ABOR1('ABORT IN EIGENMD AFTER CALL TO RG')
ENDIF

!     ------------------------------------------------------------------

!*       2.   ORDER THE MODES
!             ---------------
CALL SCORDO(KDIM,ZFR,ZFI,ZMO,ZA)
DO JL1=1,KDIM
  DO JL2=1,KDIM
    PMODES(JL1,KDIM+1-JL2) = ZMO(JL1,JL2)
  ENDDO
ENDDO
DO JL1=1,KDIM
  PEIGENV(KDIM+1-JL1) = ZFR(JL1)
ENDDO
ZTES = ZFI(ISAMAX(KDIM,ZFI,1))

!     ------------------------------------------------------------------

!*       3.   NORMALIZE THE MODES
!             -------------------
DO J=1,KDIM
  ZSUM = _ZERO_
  DO JJ=1,KDIM
    ZSUM = ZSUM + PMODES(JJ,J)*PMODES(JJ,J)
  ENDDO
  ZSUMI = _ONE_/SQRT(ZSUM)
  DO JJ=1,KDIM
    PMODES(JJ,J) = PMODES(JJ,J)*ZSUMI
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       4.   CHECK THE SIGNS OF THE MODES
!             ----------------------------
DO J=1,KDIM
  ISIGN = +1
  IF (PMODES(KDIM,J) < _ZERO_) ISIGN = -ISIGN
  IF (ISIGN == -1) THEN
    DO JI=1,KDIM
      PMODES(JI,J) = - PMODES(JI,J)
    ENDDO
  ENDIF
ENDDO
DO JL1=1,KDIM
  DO JL2=1,KDIM
    ZMO(JL1,JL2) = PMODES(JL1,JL2)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       5.   PRINT OUT INFORMATION ON THE MODES
!             ----------------------------------
!        WRITE(*,510) (J,PEIGENV(J),J=1,KDIM)
! 510     FORMAT('1SQRT OF EIGENVALUES ',/,('0',20X,I4,G13.5))
!         ZCOND = (PEIGENV(1)/PEIGENV(KDIM))**2
!        WRITE(*,'('' CONDITION NUMBER = '',G20.5)') ZCOND
!        WRITE(*,'('' As a rule of thumb, one can expect the '',
!    1      ''computer to lose '',I10,'' decimal places to'',/,
!    2      '' roundoff errors in Gaussian elimination '',
!    3      ''calculations.'')') NINT(LOG10(ZCOND))
!        WRITE(*,520) ZTES
! 520     FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
!         IF (ZTES.NE.0) THEN
!          WRITE(*,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
!          WRITE(*,FMT='(14(1X,E8.2))')(ZFI(KDIM+1-J),J=1,KDIM)
!         ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EIGENMD



