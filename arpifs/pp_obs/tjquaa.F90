SUBROUTINE TJQUAA (PAB,PZTOR,K,POI,PCF,PVAR,PEPS)

#ifdef DOC

!**** *TJQUAA*  - POST-PROCESSING FOR AERONAUTICS

!     PURPOSE.
!     --------
!        To post-process jet and ICAO tropopause
!         SUBROUTINE PERFORMING THE LEAST SQUARE ADJUSTMENT
!         OF A QUADRATIC FUNCTION
!         FOR L POINTS DEFINED BY THE VECTOR PAB(K) OF THE ABCISSAS
!         ET LE VECTOR PZTOR(K) DES ORDINATES.
!         WE CAN INTRODUCE A WEIGHTING DEPENDING ON THE POINTS
!         THANKS TO THE VECTOR POI(K).
!         PCF(3) GIVES THE THREE COEFFICIENTS OF THE QUADRATIC FUNCTION:
!         Y=C(3)*X**2+PCF(2)*X+PCF(1)
!         PVAR EST LE REMAINING PART OF THE SUMMATION OF THE SQUARES
!         OBTAINED WITH THE SOLUTIONS

!**   INTERFACE.
!     ----------
!       *CALL* *TJQUAA*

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



#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: K

!     DUMMY REAL SCALARS
REAL_B :: PAB
REAL_B :: PCF
REAL_B :: PEPS
REAL_B :: POI
REAL_B :: PVAR
REAL_B :: PZTOR

DIMENSION PAB(K),PZTOR(K),POI(K),PCF(3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZC, ZDELTA, ZQ1, ZQ11, ZQ12, ZQ2, ZQ22, ZQ23, ZQ3, ZQ33


ZQ1=_ZERO_
ZQ2=_ZERO_
ZQ3=_ZERO_
ZQ11=_ZERO_
ZQ22=_ZERO_
ZQ33=_ZERO_
ZQ23=_ZERO_
ZQ12=_ZERO_

DO J=1,K

  ZQ11=POI(J)*PAB(J)**4+ZQ11
  ZQ12=POI(J)*PAB(J)**3+ZQ12
  ZQ22=POI(J)*PAB(J)**2+ZQ22
  ZQ23=POI(J)*PAB(J)+ZQ23
  ZQ33=POI(J)+ZQ33
  ZQ1=POI(J)*PZTOR(J)*PAB(J)**2+ZQ1
  ZQ2=POI(J)*PZTOR(J)*PAB(J)+ZQ2
  ZQ3=POI(J)*PZTOR(J)+ZQ3
ENDDO

ZDELTA=ZQ11*(ZQ22*ZQ33-ZQ23**2)-ZQ12*(ZQ12*ZQ33-&
       &ZQ23*ZQ22)+ZQ22*(ZQ12*ZQ23-ZQ22**2)

IF(ABS(ZDELTA) >= PEPS) THEN

  ZA=ZQ1*(ZQ22*ZQ33-ZQ23**2)-ZQ12*(ZQ2*ZQ33-ZQ23*ZQ3)+&
   &ZQ22*(ZQ2*ZQ23-ZQ3*ZQ22)
  PCF(3)=ZA/ZDELTA
  ZB=ZQ11*(ZQ2*ZQ33-ZQ23*ZQ3)-ZQ1*(ZQ12*ZQ33-ZQ23*ZQ22)&
   &+ZQ22*(ZQ12*ZQ3-ZQ2*ZQ22)
  PCF(2)=ZB/ZDELTA
  ZC=ZQ11*(ZQ22*ZQ3-ZQ2*ZQ23)-ZQ12*(ZQ12*ZQ3-ZQ22*ZQ2)+&
   &ZQ1*(ZQ12*ZQ23-ZQ22**2)
  PCF(1)=ZC/ZDELTA

ELSE
  PCF(1)=_ZERO_
  PCF(2)=_ZERO_
  PCF(3)=_ZERO_
ENDIF

PVAR=0

DO J=1,K

  PVAR=PVAR+POI(J)*(PCF(1)+PCF(2)*PAB(J)+PCF(3)*PAB(J)**2-PZTOR(J))**2

ENDDO

RETURN

END SUBROUTINE TJQUAA

!***********************************************************************






