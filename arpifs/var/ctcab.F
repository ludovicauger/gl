      SUBROUTINE CTCAB (KDPROB,PU,PV)

!***  *CTCAB* change back to initial basis

!**   Purpose.
!     --------
!            go from the orthonormal basis (with respect to the inner product)
!            to the initial basis.

!**   Interface.
!     *CALL* *CTCAB(KDPROB,PU,PV)* (from Q3DD2)

!        Explicit arguments :
!        --------------------
!        KDPROB : dimension of the problem
!        PU     : in initial basis
!        PV     : in final basis

!        Implicit arguments :
!        --------------------
!        SCALP  : from YOMCVA

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-09-19
!     E.ANdersson   96-08-01 : Pre-calculated SQRT(SCALP)
!     ------------------------------------------------------------------

      USE YOMCVA   , ONLY : SCALP    ,SCALPSQRT

      IMPLICIT LOGICAL(L)

      REAL PU(KDPROB),PV(KDPROB)

!     --------------------------------------------------

!*    1.  CHANGE BASIS (WITH SPECIAL TREATMENT FOR SCALP=0.)
!     ------------------------------------------------------

      DO J=1,KDPROB
        IF(SCALP(J).EQ.0.) THEN
          PV(J)=0.
        ELSE
          PV(J)=PU(J)/SCALPSQRT(J)
        ENDIF
      ENDDO

!     --------------------------------------------------

      RETURN
      END SUBROUTINE CTCAB
