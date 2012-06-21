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
!        E.ANdersson : 96-08-01 - Pre-calculated SQRT(SCALP)
!        M.Hamrud    : 98-01-10 - Minimisation parallelized
!     ------------------------------------------------------------------

      USE YOMCVA   , ONLY : SCALPSQRT_DV
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)

      TYPE (DISTRIBUTED_VECTOR) PU,PV

!     --------------------------------------------------

!*    1.  CHANGE BASIS (WITH SPECIAL TREATMENT FOR SCALP=0.)
!     ------------------------------------------------------

!OCL NOALIAS
      DO J=PV%LOCAL_START,PV%LOCAL_END
        IF(SCALPSQRT_DV%LOCAL(J).EQ.0.) THEN
          PV%LOCAL(J)=0.
        ELSE
          PV%LOCAL(J)=PU%LOCAL(J)/SCALPSQRT_DV%LOCAL(J)
        ENDIF
      ENDDO

!     --------------------------------------------------

      RETURN
      END SUBROUTINE CTCAB
