SUBROUTINE SATURTL (KIDIA , KFDIA , KLON  , KTDIA , KLEV,&
                    &PAPRSF5, PT5    , PQSAT5, &
                    &PAPRSF , PT     , PQSAT   )

!***

! **   *SATURTL* -  COMPUTES SPECIFIC HUMIDITY AT SATURATION
!                    (Tangent linear)


!       J.F. MAHFOUF       E.C.M.W.F.     16/05/96


!       PURPOSE.
!       --------

!       SPECIFIC HUMIDITY AT SATURATION IS USED BY THE
!       DIAGNOSTIC CLOUD SCHEME TO COMPUTE RELATIVE HUMIDITY
!       AND LIQUID WATER CONTENT 

!       INTERFACE
!       ---------

!       THIS ROUTINE IS CALLED FROM *CALLPARTL*.


!       PARAMETER     DESCRIPTION                                 UNITS
!       ---------     -----------                                 -----
!       INPUT PARAMETERS (INTEGER):

!      *KIDIA*        START POINT
!      *KFDIA*        END POINT
!      *KLON*         NUMBER OF GRID POINTS PER PACKET
!      *KTDIA*        START OF THE VERTICAL LOOP
!      *KLEV*         NUMBER OF LEVELS


!       INPUT PARAMETERS (REAL):

!      *PAPRSF5*       PRESSURE ON FULL LEVELS                (Trajectory)
!      *PT5*           TEMPERATURE AT T-DT                    (Trajectory)
!      *PAPRSF*        PRESSURE ON FULL LEVELS                      PA
!      *PT*            TEMPERATURE AT T-DT                          K


!       OUTPUT PARAMETER (REAL):

!      *PQSAT5*        SATURATION SPECIFIC HUMIDITY            (Trajectory) 
!      *PQSAT*         SATURATION SPECIFIC HUMIDITY                 KG/KG

!-------------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : R        ,RETV     ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE   ,RTICECU   ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOEPHLI  , ONLY : RLPTRC   ,RLPAL1   ,RLPAL2


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA




REAL_B :: PAPRSF5(KLON,KLEV), PT5(KLON,KLEV) , PQSAT5(KLON,KLEV)
REAL_B :: PAPRSF (KLON,KLEV), PT (KLON,KLEV) , PQSAT (KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: Z3ES, Z4ES, ZCOR, ZCOR5, ZFOEEW,&
          &ZFOEEW5, ZQMAX, ZQS, ZQS5, ZTARG, ZTARG5


!DIR$ VFUNCTION EXPHF

#include "fcttre.h"

!----------------------------------------------------------------------

!*    1.           DEFINE CONSTANTS
!                  ----------------

ZQMAX=_HALF_

!*
!----------------------------------------------------------------------

!*    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!                  --------------------------------------

DO JK=KTDIA,KLEV
  DO JL=KIDIA, KFDIA
    ZTARG  = PT (JL,JK)
    ZTARG5 = PT5(JL,JK)
    IF (ZTARG5 > RTT) THEN
      Z3ES=R3LES
      Z4ES=R4LES
    ELSE
      Z3ES=R3IES
      Z4ES=R4IES
    ENDIF
    ZFOEEW5 = R2ES*EXP(Z3ES*(ZTARG5-RTT)/(ZTARG5-Z4ES))
    ZFOEEW  = Z3ES*(RTT-Z4ES)*ZTARG*ZFOEEW5/(ZTARG5-Z4ES)**2
    ZQS     = ZFOEEW /PAPRSF5(JL,JK) - PAPRSF(JL,JK)*&
     &ZFOEEW5/PAPRSF5(JL,JK)**2
    ZQS5    = ZFOEEW5/PAPRSF5(JL,JK)
    IF (ZQS5 > ZQMAX) THEN
      ZQS =_ZERO_
      ZQS5=ZQMAX
    ENDIF
    ZCOR  = RETV*ZQS/(_ONE_-RETV*ZQS5)**2
    ZCOR5 = _ONE_/(_ONE_-RETV*ZQS5)
    PQSAT (JL,JK)=ZQS *ZCOR5  + ZQS5*ZCOR
    PQSAT5(JL,JK)=ZQS5*ZCOR5
  ENDDO
ENDDO

RETURN
END SUBROUTINE SATURTL
