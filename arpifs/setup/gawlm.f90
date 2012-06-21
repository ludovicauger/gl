      SUBROUTINE GAWLM(PL,DDL,PW,PEPS,KN,KQUAD,KITER,PMOD)

!**** *GAWLM* - Multi tasking interface to GAWL

!     Purpose.
!     --------
!        Multi tasking interface to GAWL

!**   Interface.
!     ----------
!        *CALL* *GAWLM()

!        Explicit arguments :
!        --------------------

! PL(KN)    Gaussian latitude
! DDL(KN)   Gaussian latitude in double precision
! PW        Gaussian weight
! PEPS      0 of the machine
! KN        Truncation
! KQUAD     Quadrature
! KITER(KN) Number of iterations
! PMOD(KN)  Last modification

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   GAWL  - Computes Gaussian latitudes and weights
!     ----------   INCINT - increment integer under lock

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-19
!        Ryad El Khatib    : 94-04-20 Remove unused comdecks pardim and yomdim
!     ------------------------------------------------------------------

      USE YOMMUL   , ONLY : M

      IMPLICIT LOGICAL(L)
      REAL PL(KN),PW(KN),PMOD(KN)
      INTEGER KITER(KN)
      DOUBLEPRECISION DDL(KN)
!     ------------------------------------------------------------------

!*       1.    LOOP OVER rows of latitude.
!              ---------------------------

      INS2=KN/2+MOD(KN,2)
 100  CONTINUE
      IGL=INCINT(M,1)
      IF(IGL.LE.INS2) THEN
        CALL GAWL(PL(IGL),DDL(IGL),PW(IGL)
     &   ,PEPS,KN,KQUAD,KITER(IGL),PMOD(IGL))
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GAWLM
