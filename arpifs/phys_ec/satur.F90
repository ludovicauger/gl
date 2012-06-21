SUBROUTINE SATUR ( KIDIA , KFDIA , KLON  , KTDIA , KLEV &
                 &, PAPRSF, PT    , PQSAT , KFLAG)

!***

! **   *SATUR* -  COMPUTES SPECIFIC HUMIDITY AT SATURATION


!       J.F. MAHFOUF       E.C.M.W.F.     15/05/96
!
!       Modified J. HAGUE          13/01/03 MASS Vector Functions       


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

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA
USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1   ,RLPAL2
USE YOMPLDSW , ONLY : LOPT_RS6K
USE YOMJFH   , ONLY : N_VMASS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLAG
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA


REAL_B :: PAPRSF(KLON,KLEV), PT(KLON,KLEV) , PQSAT(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL, L, JLEN

!     LOCAL REAL SCALARS
REAL_B :: Z3ES, Z4ES, ZCOR, ZEW, ZFOEEW, ZQMAX, ZQS, ZTARG
REAL_B :: EXPARG1(KIDIA:KFDIA+N_VMASS)
REAL_B :: EXPARG2(KIDIA:KFDIA+N_VMASS)
REAL_B :: EXPOUT1(KIDIA:KFDIA+N_VMASS)
REAL_B :: EXPOUT2(KIDIA:KFDIA+N_VMASS)


!DIR$ VFUNCTION EXPHF

#include "fcttre.h"

!----------------------------------------------------------------------

!*    1.           DEFINE CONSTANTS
!                  ----------------

ZQMAX=_HALF_

!     *
!----------------------------------------------------------------------

!     *    2.           CALCULATE SATURATION SPECIFIC HUMIDITY
!                       --------------------------------------

IF (LPHYLIN) THEN
  DO JK=KTDIA,KLEV
    DO JL=KIDIA, KFDIA
        ZTARG = PT(JL,JK)
        IF (ZTARG > RTT) THEN
          Z3ES=R3LES
          Z4ES=R4LES
        ELSE
          Z3ES=R3IES
          Z4ES=R4IES
        ENDIF
        ZFOEEW = R2ES*EXP(Z3ES*(ZTARG-RTT)/(ZTARG-Z4ES))
        ZQS    = ZFOEEW/PAPRSF(JL,JK)
        IF (ZQS > ZQMAX) THEN
          ZQS=ZQMAX
        ENDIF
      ZCOR = _ONE_/(_ONE_-RETV*ZQS)
      PQSAT(JL,JK)=ZQS*ZCOR
    ENDDO
  ENDDO
ELSE

  IF(N_VMASS <= 0) THEN ! Not using Vector MASS

    DO JK=KTDIA,KLEV
      DO JL=KIDIA, KFDIA
        IF(KFLAG == 1) THEN
          ZEW  = FOEEWMCU(PT(JL,JK))
        ELSE
          ZEW  = FOEEWM(PT(JL,JK))
        ENDIF
          ZQS  = ZEW/PAPRSF(JL,JK)
          ZQS  = MIN(ZQMAX,ZQS)
          ZCOR = _ONE_/(_ONE_-RETV*ZQS)
          PQSAT(JL,JK)=ZQS*ZCOR
      ENDDO
    ENDDO

  ELSE ! Using Vector MASS

    JLEN=KFDIA-KIDIA+N_VMASS-MOD(KFDIA-KIDIA,N_VMASS)

    IF(KFDIA-KIDIA+1.NE.JLEN) THEN
      EXPARG1(KFDIA+1:KIDIA+JLEN-1)=_ONE_     
      EXPARG2(KFDIA+1:KIDIA+JLEN-1)=_ONE_     
    ENDIF

    DO JK=KTDIA,KLEV
      DO JL=KIDIA, KFDIA
        EXPARG1(JL)=FOELES_V(PT(JL,JK))
        EXPARG2(JL)=FOEIES_V(PT(JL,JK))
      ENDDO
      CALL VEXP(EXPOUT1,EXPARG1,JLEN)
      CALL VEXP(EXPOUT2,EXPARG2,JLEN)
      DO JL=KIDIA, KFDIA
        IF(KFLAG == 1) THEN
          ZEW  = FOEEWMCU_V( PT(JL,JK),EXPOUT1(JL),EXPOUT2(JL) )
        ELSE
          ZEW  = FOEEWM_V  ( PT(JL,JK),EXPOUT1(JL),EXPOUT2(JL) )
        ENDIF
!       ZQS  = ZEW/PAPRSF(JL,JK)
!       ZQS  = MIN(ZQMAX,ZQS)
!!      ZCOR = _ONE_/(_ONE_-RETV*ZQS)
!       PQSAT(JL,JK)=ZQS/(_ONE_-RETV*ZQS)
        ZQS  = MIN(ZQMAX*PAPRSF(JL,JK),ZEW)
        PQSAT(JL,JK)=ZQS/(PAPRSF(JL,JK)-RETV*ZQS)
      ENDDO
    ENDDO
  
  ENDIF

ENDIF

RETURN
END SUBROUTINE SATUR
