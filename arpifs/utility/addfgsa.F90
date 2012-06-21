SUBROUTINE ADDFGSA

!**** *ADDFGSA* - Routine to ADD FIRST GUESS IN SPECTRAL SPACE
!****             TO CONTENT OF SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ADDFGSA*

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
!        Original : 91-02-20
!        Modified 95-06-06 L.Isaksen  : Reordering of spectral arrays
!        Modified 98-07-06 E.Andersson: TOVS control variable
!        Modified 99-07-27 A.Horanyi  : Aladin mean wind


#include "tsmbkind.h"

IMPLICIT NONE


!     ------------------------------------------------------------------

!*    1.    ADD THE FIRST GUESS TO THE SP3 ARRAYS
!           -------------------------------------

!     2-D FIELDS
!     DO 120 JVAR=1,NS2D
!     DO 120 JNM=1,NSPEC2
!        SPA2(JNM,JVAR) = SPA2(JNM,JVAR)
!120  CONTINUE

!     3-D FIELDS
!     DO 110 JVAR=1,NS3D
!     DO 110 JLEV=1,NFLEVG
!     DO 110 JNM=1,NSPEC2
!     SPA3(JLEV,JNM,JVAR) = SPA3(JLEV,JNM,JVAR)
!110  CONTINUE

!     IF(LTOVSCV) TOVSCVX(:,:)=TOVSCVX(:,:)

!     1-D FIELDS
!     DO 100 JVAR=1,2
!     DO 100 JLEV=1,NFLEVG
!       SPA1(JLEV,JVAR) = SPA1(JLEV,JVAR)
!100  CONTINUE

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ADDFGSA
