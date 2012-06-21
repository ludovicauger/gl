      SUBROUTINE SATURTL (KIDIA , KFDIA , KLON  , KTDIA , KLEV,
     &                    PAPRSF5, PT5    , PQSAT5, 
     &                    PAPRSF , PT     , PQSAT   )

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


      USE YOMCST   , ONLY : R        ,RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEPHLI  , ONLY : RLPTRC   ,RLPAL1   ,RLPAL2

      IMPLICIT LOGICAL (L)


      REAL PAPRSF5(KLON,KLEV), PT5(KLON,KLEV) , PQSAT5(KLON,KLEV)
      REAL PAPRSF (KLON,KLEV), PT (KLON,KLEV) , PQSAT (KLON,KLEV)

!DIR$ VFUNCTION EXPHF

#include "fcttre.h"

!----------------------------------------------------------------------

!*    1.           DEFINE CONSTANTS
!                  ----------------

      ZQMAX=0.5

!*
!----------------------------------------------------------------------

!*    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!                  --------------------------------------

      DO JK=KTDIA,KLEV
        DO JL=KIDIA, KFDIA
          ZTARG  = PT (JL,JK)
          ZTARG5 = PT5(JL,JK)
          ZOEALFA  = 0.5*RLPAL1*ZTARG/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
          ZOEALFA5 = 0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)
          ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
          ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
          ZFOEEWL=R3LES*(RTT-R4LES)*ZTARG*ZFOEEWL5/(ZTARG5-R4LES)**2
          ZFOEEWI=R3IES*(RTT-R4IES)*ZTARG*ZFOEEWI5/(ZTARG5-R4IES)**2
          ZQS      = (ZOEALFA5*ZFOEEWL+(1.-ZOEALFA5)*ZFOEEWI)/
     &     PAPRSF5(JL,JK) +
     &     (ZOEALFA*(ZFOEEWL5-ZFOEEWI5))/
     &     PAPRSF5(JL,JK) -
     &     (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)*
     &     PAPRSF(JL,JK)/PAPRSF5(JL,JK)**2
          ZQS5     = (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)/
     &     PAPRSF5(JL,JK) 
          Z1S =RLPAL2*ZQS/COSH(RLPAL2*(ZQS5-ZQMAX))**2
          Z1S5=TANH(RLPAL2*(ZQS5-ZQMAX))
          ZQS =0.5*(ZQS*(1.-Z1S5) + Z1S*(ZQMAX-ZQS5))
          ZQS5=0.5*((1.-Z1S5)*ZQS5+(1.+Z1S5)*ZQMAX) 
          ZCOR  = RETV*ZQS/(1.-RETV*ZQS5)**2
          ZCOR5 = 1./(1.-RETV*ZQS5)
          PQSAT (JL,JK)=ZQS *ZCOR5 + ZQS5*ZCOR
          PQSAT5(JL,JK)=ZQS5*ZCOR5
        ENDDO
      ENDDO       

      RETURN
      END SUBROUTINE SATURTL
