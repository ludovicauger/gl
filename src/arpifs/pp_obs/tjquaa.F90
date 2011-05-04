SUBROUTINE TJQUAA (PAB,PZTOR,K,POI,PCF,PVAR,PEPS)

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
!      F. Autones and V. Martin *METEO-FRANCE*
!      ORIGINAL : 89-03-01

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAB(K) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZTOR(K) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POI(K) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCF(3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVAR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEPS 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: J

REAL(KIND=JPRB) :: ZA, ZB, ZC, ZDELTA, ZQ1, ZQ11, ZQ12, ZQ2, ZQ22, ZQ23, ZQ3, ZQ33
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TJQUAA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ZQ1=0.0_JPRB
ZQ2=0.0_JPRB
ZQ3=0.0_JPRB
ZQ11=0.0_JPRB
ZQ22=0.0_JPRB
ZQ33=0.0_JPRB
ZQ23=0.0_JPRB
ZQ12=0.0_JPRB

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
 & ZQ23*ZQ22)+ZQ22*(ZQ12*ZQ23-ZQ22**2)  

IF(ABS(ZDELTA) >= PEPS) THEN

  ZA=ZQ1*(ZQ22*ZQ33-ZQ23**2)-ZQ12*(ZQ2*ZQ33-ZQ23*ZQ3)+&
   & ZQ22*(ZQ2*ZQ23-ZQ3*ZQ22)  
  PCF(3)=ZA/ZDELTA
  ZB=ZQ11*(ZQ2*ZQ33-ZQ23*ZQ3)-ZQ1*(ZQ12*ZQ33-ZQ23*ZQ22)&
   & +ZQ22*(ZQ12*ZQ3-ZQ2*ZQ22)  
  PCF(2)=ZB/ZDELTA
  ZC=ZQ11*(ZQ22*ZQ3-ZQ2*ZQ23)-ZQ12*(ZQ12*ZQ3-ZQ22*ZQ2)+&
   & ZQ1*(ZQ12*ZQ23-ZQ22**2)  
  PCF(1)=ZC/ZDELTA

ELSE
  PCF(1)=0.0_JPRB
  PCF(2)=0.0_JPRB
  PCF(3)=0.0_JPRB
ENDIF

PVAR=0

DO J=1,K

  PVAR=PVAR+POI(J)*(PCF(1)+PCF(2)*PAB(J)+PCF(3)*PAB(J)**2-PZTOR(J))**2

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TJQUAA',1,ZHOOK_HANDLE)
END SUBROUTINE TJQUAA
