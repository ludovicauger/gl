      SUBROUTINE CUN1

!**** *CUN1*  - Controls the job to compute unstable modes at level 1

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Compute unstable modes

!**   Interface.
!     ----------
!        *CALL* *CUN1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     CUN2   - level 2 control routine for unstable modes
!     ----------     SU1YOM - initialize level 1 commons

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Joseph Tribbia                     *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-15
!        Modified by Roberto Buizza 92-02-25
!     ------------------------------------------------------------------

      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

      CALL SU1YOM
      N1POS=0
      N1GDI=0
      N1SDI=1
!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------

      CALL CUN2
!      ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CUN1
