SUBROUTINE DILAT(KM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,&
           &KDGNH,PNM,PMAPP,PRPNM)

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

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGNH
INTEGER_M :: KM
INTEGER_M :: KNSMAX
INTEGER_M :: KNSMIN
INTEGER_M :: KULCONT
INTEGER_M :: KULDILA
INTEGER_M :: KULOUT



!     INPUT:
REAL_B :: PNM  (2*KDGNH,KNSMIN-KM+1)
REAL_B :: PRPNM(  KDGNH,KNSMAX-KM+1)
REAL_B :: ZP(KNSMAX-KM+1)
REAL_B :: ZPNMN(  KDGNH,KNSMIN-KM+1)
REAL_B :: ZPNMS(  KDGNH,KNSMIN-KM+1)
REAL_B :: PMAPP(2*KDGNH)
!     LOCAL:
REAL_B :: ZNOR  (KNSMAX-KM+1,KNSMIN-KM+1)
REAL_B :: ZSUD  (KNSMAX-KM+1,KNSMIN-KM+1)
REAL_B :: ZALPHA(KNSMAX-KM+1,KNSMIN-KM+1)
REAL_B :: ZBETA (KNSMAX-KM+1,KNSMIN-KM+1)
REAL_B :: ZRESUL(KNSMIN-KM+1,KNSMIN-KM+1)
CHARACTER*16 CLDILA

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, IR, IR2, IREP, JGL, JN, JN1, JN2, JS

!     LOCAL REAL SCALARS
REAL_B :: ZMAX

!     ------------------------------------------------------------------

!*        0. Array ZP.
!            ---------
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
   &KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)
CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,&
   &KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)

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
   &KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)
CALL MXMAOP(PRPNM,KDGNH,1,ZPNMS,1,KDGNH,ZSUD ,1,KNSMAX-KM+1,&
   &KNSMAX-KM+1,KDGNH,KNSMIN-KM+1)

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

CALL MXMAOP(ZBETA,KNSMAX-KM+1,1 ,ZALPHA,1,KNSMAX-KM+1 &
  &,ZRESUL,1,KNSMIN-KM+1,&
   &KNSMIN-KM+1,KNSMAX-KM+1,KNSMIN-KM+1)
ZMAX=_ZERO_
DO JN1=1,KNSMIN-KM+1
  ZRESUL(JN1,JN1)=ZRESUL(JN1,JN1)-_ONE_
  DO JN2=1,KNSMIN-KM+1
    ZMAX=MAX(ZMAX,ABS(ZRESUL(JN1,JN2)))
  ENDDO
ENDDO
WRITE(KULOUT,'(A,I4,A,E10.3)')&
  &' ZONAL WAVE NUMBER ',KM,' DEVIATION FROM IDENTITY MATRIX ',ZMAX
!     ------------------------------------------------------------------

!*        4. Writes matrix on LFI files.
!            ---------------------------

WRITE (CLDILA,'(A,I5.4)') 'WNUM',KM
IREP=0
CALL LFIECR(IREP,KULDILA,CLDILA,ZBETA,(KNSMIN+1-KM)*(KNSMAX+1-KM))
CALL LFIECR(IREP,KULCONT,CLDILA,ZALPHA,(KNSMIN+1-KM)*(KNSMAX+1-KM))

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE DILAT



