      SUBROUTINE ADD5TO3Q

!**** *ADD5TO3Q* - ROUTINE TO ADD SP3 AND SP5 Q SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *ADD5TO3Q*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        W. HECKLEY  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-21
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 


      USE YOMSP    , ONLY : SPQ      ,SP5Q

      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------

!*    1.    ADD SP5Q to SPQ.
!           ----------------

      SPQ(:,:) = SPQ(:,:) + SP5Q(:,:)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ADD5TO3Q
