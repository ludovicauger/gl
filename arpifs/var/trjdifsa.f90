SUBROUTINE TRJDIFSA

!**** *TRJDIFSA* - CALCULATE DIFFERENCE FIELDS IN SPECTRAL SPACE

!     Purpose.
!     --------
!*          DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP5) AND
!*          THE FIRST GUESS (CURRENTLY IN SP), STORING THE RESULTS IN SP.

!**   Interface.
!     ----------
!        *CALL* *TRJDIFSA*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        W. HECKLEY  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-01-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-02-20 L. Isaksen - Adapted for Message Passing
!        Modified : 98-07-06 E.Andersson- TOVS control variable


#include "tsmbkind.h"

IMPLICIT NONE


!     ------------------------------------------------------------------

!*    1.    DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE FIRST GUESS (CURRENTLY IN SP7), STORING THE RESULTS IN SP3.
!           ----------------------------------------------------------

!     -- THE ADJOINT IN THIS CASE IS THE IDENTITY OPERATOR ----

!     2-D FIELDS
!     DO 120 JVAR=1,NS2D
!     DO 120 JNM=1,NSPEC2
!     SPA2(JNM,JVAR) = SPA2(JNM,JVAR)
!120  CONTINUE

!     3-D FIELDS
!     DO 110 JVAR=1,NS3D
!     DO 110 JLEV=1,NFLEVL
!     DO 110 JNM=1,NSPEC2
!     SPA3(JLEV,JNM,JVAR) = SPA3(JLEV,JNM,JVAR)
!110  CONTINUE

!     IF(LTOVSCV) TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVBG(:,:)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TRJDIFSA
