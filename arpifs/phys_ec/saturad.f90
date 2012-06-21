      SUBROUTINE SATURAD (KIDIA , KFDIA , KLON  , KTDIA , KLEV,
     &                    PAPRSF5, PT5    , PQSAT5, 
     &                    PAPRSF , PT     , PQSAT   )

!***

! **   *SATURAD* -  COMPUTES SPECIFIC HUMIDITY AT SATURATION
!                    (Adjoint)


!       J.F. MAHFOUF       E.C.M.W.F.     16/05/96


!       PURPOSE.
!       --------

!       SPECIFIC HUMIDITY AT SATURATION IS USED BY THE
!       DIAGNOSTIC CLOUD SCHEME TO COMPUTE RELATIVE HUMIDITY
!       AND LIQUID WATER CONTENT 

!       INTERFACE
!       ---------

!       THIS ROUTINE IS CALLED FROM *CALLPARAD*.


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
!-----------------------------------------------------------------------

!               ------  TRAJECTORY COMPUTATIONS  ------

!-----------------------------------------------------------------------

!*    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!                  --------------------------------------

      DO JK=KTDIA,KLEV
        DO JL=KIDIA, KFDIA
          ZTARG5 = PT5(JL,JK)
          IF (ZTARG5.GT.RTT) THEN
            Z3ES=R3LES
            Z4ES=R4LES
          ELSE
            Z3ES=R3IES
            Z4ES=R4IES
          ENDIF      
          ZFOEEW5 = R2ES*EXP(Z3ES*(ZTARG5-RTT)/(ZTARG5-Z4ES))
          ZQS5    = ZFOEEW5/PAPRSF5(JL,JK) 
          ZQS55   = ZQS5
          IF (ZQS5.GT.ZQMAX) THEN
            ZQS5=ZQMAX
          ENDIF    
          ZCOR5 = 1./(1.-RETV*ZQS5)
          PQSAT5(JL,JK)=ZQS5*ZCOR5

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*                          INITIALIZATIONS
!                          -----------------


          ZQS    = 0.
          ZCOR   = 0.
          ZFOEEW = 0.
          ZTARG  = 0.


!*    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!                  --------------------------------------


          ZQS  = ZQS + ZCOR5*PQSAT (JL,JK)
          ZCOR = ZCOR + ZQS5*PQSAT (JL,JK)
          PQSAT(JL,JK) = 0.
          ZQS  = ZQS + ZCOR*RETV/(1.-RETV*ZQS5)**2
          IF (ZQS55.GT.ZQMAX) THEN
            ZQS = 0.
          ENDIF 
          ZFOEEW = ZFOEEW + ZQS/PAPRSF5(JL,JK)
          PAPRSF(JL,JK) = PAPRSF(JL,JK) - ZQS*   
     &                    ZFOEEW5/PAPRSF5(JL,JK)**2
          ZTARG = ZTARG + ZFOEEW*Z3ES*(RTT-Z4ES)*ZFOEEW5/
     &           (ZTARG5-Z4ES)**2
          PT (JL,JK) = PT (JL,JK) + ZTARG
        ENDDO
      ENDDO       
                     
      RETURN
      END SUBROUTINE SATURAD
