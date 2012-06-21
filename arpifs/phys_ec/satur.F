      SUBROUTINE SATUR ( KIDIA , KFDIA , KLON  , KTDIA , KLEV
     &                 , PAPRSF, PT    , PQSAT , KFLAG)

!***

! **   *SATUR* -  COMPUTES SPECIFIC HUMIDITY AT SATURATION


!       J.F. MAHFOUF       E.C.M.W.F.     15/05/96


!       PURPOSE.
!       --------

!       SPECIFIC HUMIDITY AT SATURATION IS USED BY THE
!       DIAGNOSTIC CLOUD SCHEME TO COMPUTE RELATIVE HUMIDITY
!       AND LIQUID WATER CONTENT  

!       INTERFACE
!       ---------

!       THIS ROUTINE IS CALLED FROM *CALLPAR*.


!       PARAMETER     DESCRIPTION                                 UNITS
!       ---------     -----------                                 -----
!       INPUT PARAMETERS (INTEGER):

!      *KIDIA*        START POINT
!      *KFDIA*        END POINT
!      *KLON*         NUMBER OF GRID POINTS PER PACKET
!      *KTDIA*        START OF THE VERTICAL LOOP
!      *KLEV*         NUMBER OF LEVELS


!       INPUT PARAMETERS (REAL):

!      *PAPRSF*        PRESSURE ON FULL LEVELS                      PA
!      *PT*            TEMPERATURE AT T-DT                          K

!       INPUT PARAMETERS (INTEGER):

!      *KFLAG*         FLAG TO DETECT CALL FROM

!                      CONVECTION  KFLAG=1
!                      OTHER       KFLAG=2

!       OUTPUT PARAMETER (REAL):

!      *PQSAT*         SATURATION SPECIFIC HUMIDITY                 KG/KG

!-------------------------------------------------------------------------


      USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1   ,RLPAL2

      IMPLICIT LOGICAL (L)


      REAL PAPRSF(KLON,KLEV), PT(KLON,KLEV) , PQSAT(KLON,KLEV)

!DIR$ VFUNCTION EXPHF

#include "fcttre.h"

!----------------------------------------------------------------------

!*    1.           DEFINE CONSTANTS
!                  ----------------

      ZQMAX=0.5

!     *
!----------------------------------------------------------------------

!     *    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!     --------------------------------------

      DO JK=KTDIA,KLEV
        DO JL=KIDIA, KFDIA

          IF (LPHYLIN) THEN
            ZTARG = PT(JL,JK)
            ZOEALFA = 0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZFOEEWL = R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
            ZFOEEWI = R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
            ZQS     =(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)/
     &       PAPRSF(JL,JK) 
            Z1S=TANH(RLPAL2*(ZQS-ZQMAX))
            ZQS=0.5*((1.-Z1S)*ZQS+(1.+Z1S)*ZQMAX) 
          ELSE
            IF(KFLAG.EQ.1) THEN
              ZEW  = FOEEWMCU(PT(JL,JK))
            ELSE
              ZEW  = FOEEWM(PT(JL,JK))
            ENDIF
            ZQS  = ZEW/PAPRSF(JL,JK)
            ZQS  = MIN(ZQMAX,ZQS)
          ENDIF

          ZCOR = 1./(1.-RETV*ZQS)
          PQSAT(JL,JK)=ZQS*ZCOR
        ENDDO
      ENDDO       

      RETURN
      END SUBROUTINE SATUR
