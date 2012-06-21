SUBROUTINE GTOPT(KLAT,KLON,PREL,P1,P2,P3)

!     PURPOSE
!     -------
!     This routine calculates the three components of topographic gradient
!     correlation tensor(TGCT)-part one

!     ---------

!     CALL GTOPT(KLAT,KLON,PREL,P1,P2,P3
!        KLAT-number of latitudes
!        KLON-number of longitudes
!        PREL-input field-hight of orography
!        P1,P2,P3-output field-the three components of symmetric tensor

!     METHOD
!     ------

!     The derivatives are calculated using the values from two neighbouring
!     points : LAT+1 and LAT-1 for Y-derivatives, LON+N and LON-N for
!     X-derivatives (N is such that the step is isotropic)

!     EXTERNALS
!     ---------

!     NONE

!     AUTHORS
!     -------

!     E. Cordoneanu and M. Deque 92-02-15

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI      ,RA

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KLON,KLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P1(KLON,KLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P2(KLON,KLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P3(KLON,KLAT) 
INTEGER(KIND=JPIM) :: IIM, IIP, IX, IXL, IXM, IXP, JI, JJ

REAL(KIND=JPRB) :: ZC, ZSIN, ZX, ZY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ---------------------------------------------------------------------------
!*
!     1. PROCESSING
!        ----------

IF (LHOOK) CALL DR_HOOK('GTOPT',0,ZHOOK_HANDLE)
ZC=RPI/REAL(KLAT,JPRB)
ZY=RA*ZC*2.0_JPRB
DO JJ=2,KLAT-1
  ZSIN=SIN((JJ-0.5_JPRB)*ZC)
  IX=INT(1.0_JPRB/ZSIN)
  IX=MIN(KLON/4,IX)
  ZX=RA*ZSIN*ZC*2*IX
  IIP=IX-1
  IIM=KLON-IX-1
  DO JI=1,KLON
    IXP=1+MOD(JI+IIP,KLON)
    IXM=1+MOD(JI+IIM,KLON)
    P1(JI,JJ)=(PREL(IXP,JJ)-PREL(IXM,JJ))/ZX
    P2(JI,JJ)=(PREL(JI,JJ-1)-PREL(JI,JJ+1))/ZY
    P3(JI,JJ)=P1(JI,JJ)*P2(JI,JJ)
    P1(JI,JJ)=P1(JI,JJ)**2
    P2(JI,JJ)=P2(JI,JJ)**2
  ENDDO
ENDDO

!     First and last latitude circles

ZSIN=SIN(0.5_JPRB*ZC)
IX=INT(1.0_JPRB/ZSIN)
IX=MIN(KLON/4,IX)
ZX=RA*ZSIN*ZC*2*IX
IIP=IX-1
IIM=KLON-IX-1
DO JI=1,KLON
  IXP=1+MOD(JI+IIP,KLON)
  IXM=1+MOD(JI+IIM,KLON)
  IXL=1+MOD(JI+KLON/2-1,KLON)
  P1(JI,1)=(PREL(IXP,1)-PREL(IXM,1))/ZX
  P2(JI,1)=(PREL(IXL,1)-PREL(JI,2))/ZY
  P3(JI,1)=P1(JI,1)*P2(JI,1)
  P1(JI,1)=P1(JI,1)**2
  P2(JI,1)=P2(JI,1)**2
  P1(JI,KLAT)=(PREL(IXP,KLAT)-PREL(IXM,KLAT))/ZX
  P2(JI,KLAT)=(PREL(JI,KLAT-1)-PREL(IXL,KLAT))/ZY
  P3(JI,KLAT)=P1(JI,KLAT)*P2(JI,KLAT)
  P1(JI,KLAT)=P1(JI,KLAT)**2
  P2(JI,KLAT)=P2(JI,KLAT)**2
ENDDO

IF (LHOOK) CALL DR_HOOK('GTOPT',1,ZHOOK_HANDLE)
END SUBROUTINE GTOPT
