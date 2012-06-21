SUBROUTINE RH2Q(PRH,PRHERR,PT,PTERR,PP,PPERR,PQ,PQERRFRH,PQERRFP,PQERRFT  )

!**** RH2Q - CONVERT RH TO Q

!     Purpose.
!     -------

!        CONVERT RELATIVE HUMIDITY TO SPECIFIC HUMIDITY

!**   Interface.
!     ---------

!         CALL RH2Q(PRH,PRHERR,PT,PTERR,PP,PPERR,
!                   PQ,PQERRFRH,PQERRFP,PQERRFT  )
!     WHERE: PRH     = RH 
!            PRHERR  = RH ERROR
!            PT      = T
!            PTERR   = T ERROR
!            PP      = P
!            PPERR   = P ERROR
!            PQ      = Q
!            PQERRFRH= Q ERROR (RH FUNCTION)
!            PQERRFP = Q ERROR (P FUNCTION)
!            PQERRFT = Q ERROR (T FUNCTION)

!**   METHOD
!     ------

!        Q IS CALCULATED:

!            Q = RH*Qs      

!     AND ITS ERROR:

!            QERR = Qs*RHERR + Qs*(1./Qs**2)*QsERR

!     Qs IS DEFINED:

!            Qs    = Rd/Rv*Es(T)/P / (1-(Rv/Rd-1)*Rd/Rv*Es(T)/P)

!            Es(T) = 610.78*exp(a*(T-T0)/(T-b)) 

!            T0    = 273.16

!                   | 17.269  if T.GE.T0
!            a     =|
!                   | 21.875  if T.LT.T0

!                   | 35.86   if T.GE.T0   
!            b     =|
!                   |  7.66   if T.LT.T0

!            Rv    = 461.51

!            Rd    = 287.05 


!     Author: D. VASILJEVIC
!     Date  : 94-02-16


!--------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMMKCMA , ONLY : LQERRFRH ,LQERRFT  ,LQERRFP
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &RRD      ,RRV      ,RMDI     ,EPSMAC

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PP
REAL_B :: PPERR
REAL_B :: PQ
REAL_B :: PQERRFP
REAL_B :: PQERRFRH
REAL_B :: PQERRFT
REAL_B :: PRH
REAL_B :: PRHERR
REAL_B :: PT
REAL_B :: PTERR


!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZDENOM, ZDENOM2,&
          &ZEPESRP, ZEPS, ZQERRFTI, ZQERRFTL, ZQS, ZRETV

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM




#include "stmfun.h"
!*

!        1.       INITIATE
!                 --------

!*
!-----------------------------------------------------------------------

!        2.       CONVERT RH TO Q
!                 ---------------


!*          2.1    CALCULATE eps*Es(T)/p  AND qs

ZEPS=RRD/RRV
ZRETV=_ONE_/ZEPS-_ONE_
ZEPESRP=FOEEWM(PT)/PP
ZEPESRP=MIN(_HALF_,ZEPESRP)
ZQS=ZEPESRP/(_ONE_-ZRETV*ZEPESRP)
ZDENOM=( _ONE_ - PRH*ZRETV*ZEPESRP )

!*          2.3    CALCULATE Q

PQ     =  PRH * ZEPESRP / ZDENOM
!*
!-----------------------------------------------------------------------

!        3.        Q ERROR (DEPENDS ON RH, P AND T ERRORS)
!                  ---------------------------------------


!*          3.1    Q ERROR DEPENDENT ON RH ERROR

IF(LQERRFRH)   THEN
  PQERRFRH = PRHERR*ZEPESRP/ZDENOM**2
ELSE
  PQERRFRH = RMDI
ENDIF

!*          3.2    Qs ERROR (VIA WHICH Q ERROR IS A FUNCTION
!                  OF P AND T ERRORS)

IF(.NOT.LQERRFP.AND..NOT.LQERRFT)        THEN
  PQERRFP = RMDI
  PQERRFT = RMDI
ELSE
  ZDENOM2 =ZDENOM * ZDENOM

!*          3.2.1  P DEPENDECY

  IF(LQERRFP)                    THEN
    PQERRFP =-(ZEPESRP*(ZDENOM/PP+ ZRETV*ZEPESRP/PP)/&
     &ZDENOM**2                                     ) *&
     &PPERR 
    PQERRFP = PRH * PQERRFP
  ELSE
    PQERRFP = RMDI
  ENDIF

!*          3.2.2  T DEPENDECY

  IF(LQERRFT)                    THEN
    ZQERRFTL = (ZEPESRP*R3LES*(RTT-R4LES)/(PT-R4LES)**2*&
     &(ZDENOM+PRH*ZEPESRP*ZRETV)    /&
     &ZDENOM**2                               ) *&
     &PTERR
    ZQERRFTI = (ZEPESRP*R3IES*(RTT-R4IES)/(PT-R4IES)**2*&
     &(ZDENOM+PRH*ZEPESRP*ZRETV)    /&
     &ZDENOM**2                               ) *&
     &PTERR
    PQERRFT = PRH * ( ZQERRFTL*FOEALFA(PT)+ZQERRFTI*(_ONE_-FOEALFA(PT)) )
  ELSE
    PQERRFT = RMDI
  ENDIF
ENDIF
!*
!-----------------------------------------------------------------------

!        4.        RETURN
!                  ------

RETURN
END SUBROUTINE RH2Q
