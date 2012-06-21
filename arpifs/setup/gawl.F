      SUBROUTINE GAWL(PL,DDL,PW,PEPS,KN,KQUAD,KITER,PMOD)

!**** *GAWL * - Routine to perform the Newton loop

!     Purpose.
!     --------
!           Find 0 of Legendre polynomial with Newton loop
!**   Interface.
!     ----------
!        *CALL* *GAWL(PL,DDL,PW,PEPS,KN,KQUAD,KITER,PMOD)

!        Explicit arguments :
!        --------------------
! PL     Gaussian latitude
! DDL    Gaussian latitude in double precision
! PW     Gaussian weight
! PEPS   0 of the machine
! KN     Truncation
! KQUAD  Quadrature
! KITER  Number of iterations
! PMOD   Last modification

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        Newton Loop.

!     Externals.
!     ----------
!        CPLEDN

!     Reference.
!     ----------

!     ARPEGE Documentation vol.2, ch3.

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-18
!     ------------------------------------------------------------------
      DOUBLEPRECISION DDL,DLX,DLXN

      INTEGER, PARAMETER :: JPKD=KIND(DLX)
!     ------------------------------------------------------------------

!*       1. Initialization.
!           ---------------

      ITEMAX=20
      ZX=PL
      DLX=REAL(ZX,JPKD)
      IDBLE=1
      IFLAG=0

!     ------------------------------------------------------------------

!*       2. Newton iteration.
!           -----------------

      DO JTER=1,ITEMAX+1
        KITER=JTER
        CALL CPLEDN(KN,IDBLE,ZX,DLX,IFLAG,KQUAD,ZW,ZXN,DLXN,PMOD)
        ZX=ZXN
        DLX=DLXN

        IF(IFLAG.EQ.1) GOTO 213
        IF(IDBLE.EQ.1.AND.ABS(PMOD).LE.PEPS*1000.) IFLAG=1
        IF(ABS(PMOD).LE.PEPS*1000.) IDBLE=1

      ENDDO
 213  CONTINUE
      PL=ZXN
      DDL=DLXN
      PW=ZW

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GAWL


