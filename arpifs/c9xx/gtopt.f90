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


#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI      ,RA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT
INTEGER_M :: KLON

REAL_B :: PREL(KLON,KLAT),P1(KLON,KLAT),P2(KLON,KLAT),P3(KLON,KLAT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IIM, IIP, IX, IXL, IXM, IXP, JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZC, ZSIN, ZX, ZY



!    ---------------------------------------------------------------------------
!*
!     1. PROCESSING
!        ----------


ZC=RPI/REAL(KLAT,JPRB)
ZY=RA*ZC*_TWO_
DO JJ=2,KLAT-1
  ZSIN=SIN((JJ-_HALF_)*ZC)
  IX=INT(_ONE_/ZSIN)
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

ZSIN=SIN(_HALF_*ZC)
IX=INT(_ONE_/ZSIN)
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

RETURN
END SUBROUTINE GTOPT
