SUBROUTINE TJQUD (PX1,PY1,PX2,PY2,PX3,PY3,PXM,PYM,PENT,PEPS)

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PENT
REAL_B :: PEPS
REAL_B :: PX1
REAL_B :: PX2
REAL_B :: PX3
REAL_B :: PXM
REAL_B :: PY1
REAL_B :: PY2
REAL_B :: PY3
REAL_B :: PYM


!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZC, ZDELTA


#ifdef DOC

!**** *TJQUD*  - POST-PROCESSING FOR AERONAUTICS

!     PURPOSE.
!     --------
!        To post-process jet and ICAO tropopause
!     THIS SUBROUTINE COMPUTES THE PARAMETERS A,B,C OF A QUADRATIC FUNCTION
!     Y=APX2+BX+C FITTING EXACTLY THE  POINTS (PX1,PY1)(PX2,PY2)(PX3,PY3)
!     THIS IS A  3 EQUATION SYSTEM WITH  A 3 UNKNOWNS
!     IN ORDER TO ENSURE TO HAVE A CRAMER SYSTEM
!     THE DETERMINANT OF THE SYSTEM HAS TO BE  NONZERO
!     LET  PX1 PX2 AND PX3 BE DIFFERENT
!     IF THIS CONDITION IS FULFILLED, THERE EXISTS AN UNIQUE SOLUTION

!     THEN WE DETERMINE  THE COORDINATES OF THE POINT WHERE  ??????
!     Y'(X)=PENT----> PXM,PYM
!     IF THE POINTS ARE  ON A STRIGHT LINE WE CHOOSE THE POINT PX2,PY2

!     BEEING MOST OF THE TIME IN THE CASE OF AN INTERPOLATION BETWEEN
!     THE MODEL LEVELS, MAKE THE CALCULATION BUY TAKING X= NIVEAU
!     THIS ENSURES THE EXISTENCE OF THE SOLUTION

!**   INTERFACE.
!     ----------
!       *CALL* *TJQUD*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------

!               OUTPUT :
!               ------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        F. Autones and V. Martin *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-03-01
!        Modified : 93-01-01 J.-Marie Carriere
!        Modified : 94-11-01 X. RAGOT, R. El Khatib (adaptation to ARPEGE/IFS)
!     ------------------------------------------------------------------
#endif


ZDELTA=(PX2-PX3)*(PX1-PX2)*(PX1-PX3)


ZA=(PY1*(PX2-PX3)-PX1*(PY2-PY3)+PY2*PX3-PY3*PX2)/ZDELTA
ZB=(PX1**2*(PY2-PY3)-PY1*(PX2**2-PX3**2)+PY3*PX2**2-PY2*PX3**2)/ZDELTA
ZC=(PX1**2*(PX2*PY3-PX3*PY2)-PX1*(PY3*PX2**2-PY2*PX3**2)+&
   &PY1*(PX3*PX2**2-PX2*PX3**2))/ZDELTA

IF (ABS(ZA) < PEPS) THEN
  PXM=PX2
  PYM=PY2
ELSE
  PXM=(PENT-ZB)/(2*ZA)
  PYM=ZA*PXM**2+ZB*PXM+ZC
ENDIF

RETURN
END SUBROUTINE TJQUD



