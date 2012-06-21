SUBROUTINE SUPOL(KNSMAX,P_DDMU,P_DDPOL,P_DDA,P_DDB,P_DDC,P_DDD,P_DDE,P_DDF,P_DDG,P_DDH,P_DDI)

!**** *SUPOL * - Routine to compute the Legendre polynomials

!     Purpose.
!     --------
!           For a given value of mu, computes the Legendre
!           polynomials.

!**   Interface.
!     ----------
!        *CALL* *SUPOL(KNSMAX,DDMU,DDPOL,DDA,DDB,DDC,DDD,DDE
!        ,DDF,DDG,DDH,DDI)

!        Explicit arguments :
!        --------------------
!              KNSMAX   :  Truncation  (triangular)
!              DDMU     :  Abscissa at which the polynomials are computed (mu)
!              DDPOL    :  Polynomials (the first index is m and the second n)

!        Implicit arguments :   None
!        --------------------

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
!        Original : 87-10-15
!        K. YESSAD (MAY 1998): modification to avoid underflow.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDMU 
REAL(KIND=JPRH)   ,INTENT(OUT)   :: P_DDPOL(0:KNSMAX,0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDA(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDB(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDC(0:KNSMAX,0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDD(0:KNSMAX,0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDE(0:KNSMAX,0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDF(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDG(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDH(0:KNSMAX) 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDI(0:KNSMAX) 
REAL(KIND=JPRH) :: Z_DLX,Z_DLSITA,Z_DL1SITA,Z_DLKM2,Z_DLKM1,Z_DLK,Z_DL1,Z_DLS
INTEGER(KIND=JPIM) :: JM, JN

REAL(KIND=JPRB) :: Z
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcdble.h"
!     ------------------------------------------------------------------

!*       1. First two columns.
!           ------------------

IF (LHOOK) CALL DR_HOOK('SUPOL',0,ZHOOK_HANDLE)
Z_DLX=P_DDMU
Z_DLSITA=SQRT(1.0_JPRB-Z_DLX*Z_DLX)

! IF WE ARE LESS THAN 1Meter FROM THE POLE,
IF(ABS(REAL(Z_DLSITA,KIND(Z))) <= SQRT(EPSILON(Z)))THEN
  Z_DLX=1._JPRB
  Z_DLSITA=0._JPRB
  Z_DL1SITA=0._JPRB
ELSE
  Z_DL1SITA=1.0_JPRB/Z_DLSITA
ENDIF
Z_DLKM2=1._JPRB
Z_DLKM1=Z_DLX
P_DDPOL(0,0)=Z_DLKM2
P_DDPOL(0,1)=Z_DLKM1*P_DDA(1)
P_DDPOL(1,1)=Z_DLSITA*P_DDB(1)
DO JN=2,KNSMAX
  Z_DLK=P_DDF(JN)*Z_DLX*Z_DLKM1-P_DDG(JN)*Z_DLKM2
  Z_DL1=P_DDI(JN)*(Z_DLKM1-Z_DLX*Z_DLK)*Z_DL1SITA
  P_DDPOL(0,JN)=Z_DLK*P_DDA(JN)
  P_DDPOL(1,JN)=Z_DL1*P_DDB(JN)
  Z_DLKM2=Z_DLKM1
  Z_DLKM1=Z_DLK
ENDDO

!     ------------------------------------------------------------------

!*       2. Diagonal (the terms 0,0 and 1,1 have already been computed)
!           -----------------------------------------------------------

Z_DLS=Z_DL1SITA*TINY(Z_DLS)

!OCL SCALAR
DO JN=2,KNSMAX
  P_DDPOL(JN,JN)=P_DDPOL(JN-1,JN-1)*Z_DLSITA*P_DDH(JN)
  IF ( ABS(P_DDPOL(JN,JN))  <  Z_DLS ) P_DDPOL(JN,JN)=0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

!*       3. General recurrence.
!           -------------------

DO JN=3,KNSMAX
!DIR$ IVDEP
!OCL NOVREC
  DO JM=2,JN-1
    P_DDPOL(JM,JN)=P_DDC(JN,JM)*P_DDPOL(JM-2,JN-2)&
     & -P_DDD(JN,JM)*P_DDPOL(JM-2,JN-1)*Z_DLX &
     & +P_DDE(JN,JM)*P_DDPOL(JM  ,JN-1)*Z_DLX  
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPOL',1,ZHOOK_HANDLE)
END SUBROUTINE SUPOL

