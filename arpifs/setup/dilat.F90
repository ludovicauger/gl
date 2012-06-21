SUBROUTINE DILAT(KM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,&
 & KDGNH,PNM,PMAPP,PRPNM)  

#ifdef DOC

!**** *DILAT* - Computes dilatation matrix.

!      Purpose.
!      --------
!               Computes dilatation matrix for schmidt transform.

!**    Interface.
!      ----------
!         *CALL *DILAT(KM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,
!                KDGNH,PNM,PMAPP,PRPNM)

!      Explicit Arguments :
!      --------------------
!           INPUT:
!            KM      - Zonal wave number
!            KNSMAX  - Larger truncation
!            KNSMIN  - smaller truncation
!            KULDILA - Logical unit for dilatation matrix
!            KULCONT - Logical unit for contraction matrix
!            KULOUT  - Logical unit for prints
!            KDGNH   - number of points on an hemisphere
!            PNM     - Legendre polynomials small truncation
!            PMAPP   - Mapping factor
!            PRPNM   - Legendre polynomials large truncation

!      Implicit arguments :
!      --------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ----------
!         Calls MXMAOP, LFIECR.
!         Is called by SUDIL.

!      Author.
!      -------
!         Michel Rochas, DMN.

!      Modifications.
!      --------------
!         Original : 91-01-28.
!         =07-08-91= Philippe Courtier. Changes Leg. polynomials mapping
!         K. YESSAD: 93-05-11 : cleaning, comments put into English.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGNH 
INTEGER(KIND=JPIM)               :: KULDILA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KULCONT ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNM(2*KDGNH,KNSMIN-KM+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMAPP(2*KDGNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPNM(KDGNH,KNSMAX-KM+1) 
!     INPUT:
REAL(KIND=JPRB) :: ZP(KNSMAX-KM+1)
REAL(KIND=JPRB) :: ZPNMN(  KDGNH,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZPNMS(  KDGNH,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZNOR  (KNSMAX-KM+1,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZSUD  (KNSMAX-KM+1,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZALPHA(KNSMAX-KM+1,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZBETA (KNSMAX-KM+1,KNSMIN-KM+1)
REAL(KIND=JPRB) :: ZRESUL(KNSMIN-KM+1,KNSMIN-KM+1)
CHARACTER (LEN = 16) ::  CLDILA

INTEGER(KIND=JPIM) :: IGLS, IR, IR2, IREP, JGL, JN, JN1, JN2, JS

REAL(KIND=JPRB) :: ZMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mxmaop.intfb.h"

!     ------------------------------------------------------------------

!*        0. Array ZP.
!            ---------
IF (LHOOK) CALL DR_HOOK('DILAT',0,ZHOOK_HANDLE)
DO JS=1,KNSMAX-KM+1
  ZP(JS)=REAL(2*MOD(JS+KNSMAX-KM,2)-1,JPRB)
ENDDO

!     ------------------------------------------------------------------

!*        1. Matrix BETA.
!            ------------

!*    1.1 Prepare Legendre polynomials small truncation.

DO JN=KM,KNSMIN
  IR=KNSMIN-JN+1
  DO JGL=1,KDGNH
    IGLS=2*KDGNH-JGL+1
    ZPNMN(JGL,IR)=PNM(JGL,IR)
    ZPNMS(JGL,IR)=PNM(IGLS,IR)
  ENDDO
ENDDO

!*    1.2 Computes matrix ZNOR and ZSUD.

CALL MXMAOP(PRPNM,KDGNH,1,ZPNMN,1,KDGNH,ZNOR ,1,KNSMAX-KM+1,&
 & KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)  
CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,&
 & KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)  

!*    1.3 Computes matrix ZBETA.

DO JN=KM,KNSMIN
  IR=KNSMIN-JN+1
  IR2=JN+1-KM
  DO JS=1,KNSMAX-KM+1
    ZBETA(KNSMAX+2-KM-JS,IR2)=ZNOR(JS,IR)+ZP(JS)*ZSUD(JS,IR)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*        2. Matrix ALPHA.
!            -------------

!*    2.1 Prepare Legendre polynomials small truncation.

DO JN=KM,KNSMIN
  IR=KNSMIN-JN+1
  DO JGL=1,KDGNH
    IGLS=2*KDGNH-JGL+1
    ZPNMN(JGL,IR)=PNM(JGL,IR)*PMAPP(JGL)
    ZPNMS(JGL,IR)=PNM(IGLS,IR)*PMAPP(IGLS)
  ENDDO
ENDDO

!*    2.2 Computes matrix ZNOR and ZSUD.

CALL MXMAOP(PRPNM,KDGNH,1,ZPNMN,1,KDGNH,ZNOR ,1,KNSMAX-KM+1,&
 & KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)  
CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,&
 & KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)  

!*    2.3 Computes matrix ZALPHA.

DO JN=KM,KNSMIN
  IR=KNSMIN-JN+1
  IR2=JN+1-KM
  DO JS=1,KNSMAX-KM+1
    ZALPHA(KNSMAX+2-KM-JS,IR2)=ZNOR(JS,IR)+ZP(JS)*ZSUD(JS,IR)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*        3. Test quality of matrix alpha and beta.
!            --------------------------------------

CALL MXMAOP(ZBETA,KNSMAX-KM+1,1 ,ZALPHA,1,KNSMAX-KM+1,&
 & ZRESUL,1,KNSMIN-KM+1,&
 & KNSMIN-KM+1,KNSMAX-KM+1,KNSMIN-KM+1)  
ZMAX=0.0_JPRB
DO JN1=1,KNSMIN-KM+1
  ZRESUL(JN1,JN1)=ZRESUL(JN1,JN1)-1.0_JPRB
  DO JN2=1,KNSMIN-KM+1
    ZMAX=MAX(ZMAX,ABS(ZRESUL(JN1,JN2)))
  ENDDO
ENDDO
WRITE(KULOUT,'(A,I4,A,E10.3)')&
 & ' ZONAL WAVE NUMBER ',KM,' DEVIATION FROM IDENTITY MATRIX ',ZMAX  
!     ------------------------------------------------------------------

!*        4. Writes matrix on LFI files.
!            ---------------------------

WRITE (CLDILA,'(A,I5.4)') 'WNUM',KM
IREP=0
CALL LFIECR(IREP,KULDILA,CLDILA,ZBETA,(KNSMIN+1-KM)*(KNSMAX+1-KM))
CALL LFIECR(IREP,KULCONT,CLDILA,ZALPHA,(KNSMIN+1-KM)*(KNSMAX+1-KM))

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DILAT',1,ZHOOK_HANDLE)
END SUBROUTINE DILAT

