      SUBROUTINE SUPERT(KDIR,PERTUR,PVAL)

!**** *SUPERT*  - INITIALIZATION OF A PERTURBATION

!     Purpose.
!     --------
!           INITIALIZATION OF A PERTURBATION

!**   Interface.
!     ----------
!        *CALL* *SUPERT(KDIR,PERTUR,PVAL)

!        Explicit arguments :
!        --------------------
!        KDIR   : 0, DIRECT 1,ADJOINT
!        PERTUR : ARRAY WHICH CONTAIN THE PERTURBATION
!        PVAL   : REAL VALUE

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original  87-10-15
!     J.N.Thepaut  91-09-18 : Physically sound perturbations (501)
!     P.Courtier   91-11-01 : Rewriting
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     ------------------------------------------------------------------

      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT

      IMPLICIT LOGICAL(L)
      REAL PERTUR(NVADIM)
      REAL ZRAND(NVADIM)
!     ------------------------------------------------------------------

!        1. Initialize perturbation.
!        ---------------------------

      CALL RANDOM_NUMBER(ZRAND)
      DO J=1,NVADIM
        IF(SCALP(J).LE.0.)THEN
          PERTUR(J)=0.
        ELSE
          PERTUR(J)=PVAL/SCALPSQRT(J)*(1.-2.*ZRAND(J))
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPERT
