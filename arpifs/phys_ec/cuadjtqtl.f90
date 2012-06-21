      SUBROUTINE CUADJTQTL
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PSP5,    PT5,     PQ5,
     &     PSP ,    PT,       PQ,       LDFLAG,   KCALL)


!          J.F. MAHFOUF         E.C.M.W.F.     24/11/95

!          adapted from 

!          M.TIEDTKE            E.C.M.W.F.     12/89

!          MODIFICATIONS
!          -------------
!          D.SALMOND         CRAY(UK))      12/8/91
!          J.J. MORCRETTE    ECMWF          92-09-18   Update to Cy44

!          PURPOSE.
!          --------
!          TO PRODUCE T,Q AND L VALUES FOR CLOUD ASCENT
!          (Tangent linear version)

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM SUBROUTINES:
!              *CONDTL*     (T AND Q AT CONDENSATION LEVEL)
!          INPUT ARE UNADJUSTED T AND Q VALUES,
!          IT RETURNS ADJUSTED VALUES OF T AND Q

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KK*           LEVEL
!    *KCALL*        DEFINES CALCULATION AS
!                      KCALL=0  ENV. T AND QS IN*CUINI*
!                      KCALL=1  CONDENSATION IN UPDRAFTS  (E.G. CUBASE, CUASC)
!                      KCALL=2  EVAPORATION IN DOWNDRAFTS (E.G. CUDLFS,CUDDRAF)

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND-SEA MASK (.TRUE. FOR LAND POINTS)

!     INPUT PARAMETERS (REAL):

!    *PSP5*        PRESSURE                                    (Trajectory)
!    *PSP*         PRESSURE                                        PA

!     UPDATED PARAMETERS (REAL):

!    *PT5*          TEMPERATURE                                (Trajectory) 
!    *PQ5*          SPECIFIC HUMIDITY                          (Trajectory) 
!    *PT*           TEMPERATURE                                     K
!    *PQ*           SPECIFIC HUMIDITY                             KG/KG

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEPHLI  , ONLY : RLPTRC   ,RLPAL1   ,RLPAL2

      IMPLICIT LOGICAL (L)


      REAL     PT5 (KLON,KLEV),          PQ5(KLON,KLEV),
     &         PSP5(KLON)
      REAL     PT(KLON,KLEV),            PQ(KLON,KLEV),
     &         PSP(KLON)
      LOGICAL  LDFLAG(KLON)

      REAL     ZQP5(KLON),            ZQP(KLON)
      REAL     ZCOND5(KLON),          ZCOND(KLON)

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           DEFINE CONSTANTS
!                  ----------------


      ZQMAX=0.5

!----------------------------------------------------------------------

!     2.           CALCULATE CONDENSATION AND ADJUST T AND Q ACCORDINGLY
!                  -----------------------------------------------------


      IF(KCALL.EQ.1) THEN

        ISUM = 0.
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          IF (LDFLAG(JL)) THEN         

            ZQP(JL)  = -PSP(JL)/PSP5(JL)**2
            ZQP5(JL) = 1./PSP5(JL)

            ZTARG1   = PT(JL,KK)
            ZTARG15  = PT5(JL,KK)
            ZOEALFA1 =0.5*RLPAL1*ZTARG1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
            ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

            ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
            ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
            ZFOEEWL1=R3LES*(RTT-R4LES)*ZTARG1*ZFOEEWL15/(ZTARG15-
     &       R4LES)**2
            ZFOEEWI1=R3IES*(RTT-R4IES)*ZTARG1*ZFOEEWI15/(ZTARG15-
     &       R4IES)**2
            ZQSAT1A =ZQP(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15) +
     &       ZQP5(JL)*
     &       (ZOEALFA1 *ZFOEEWL15-    ZOEALFA1  *ZFOEEWI15 +     
     &       ZOEALFA15*ZFOEEWL1 +(1.-ZOEALFA15)*
     &  ZFOEEWI1)                       
            ZQSAT1A5=ZQP5(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

            Z1S1     = RLPAL2*ZQSAT1A/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
            Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
            ZQSAT1B  = 0.5*((1.-Z1S15)*ZQSAT1A-Z1S1*ZQSAT1A5+Z1S1*ZQMAX)
            ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
            ZCOR1    = (RETV*ZQSAT1B)/(1.-RETV*ZQSAT1B5)**2
            ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
            ZQSAT1C  = ZCOR1*ZQSAT1B5+ZCOR15*ZQSAT1B
            ZQSAT1C5 = ZQSAT1B5*ZCOR15
            Z2S1     = ZOEALFA1*R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &       ZOEALFA1*R5ALSCP*(1./(ZTARG15-R4IES)**2)-
     &       2.*ZTARG1*
     &       (ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
            Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
            ZCOND (JL) = ((PQ(JL,KK)-ZQSAT1C)*(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)-
     &       (PQ5(JL,KK)-ZQSAT1C5)*
     &       (ZQSAT1C*ZCOR15*Z2S15+ZQSAT1C5*ZCOR1*Z2S15+
     &       ZQSAT1C5*ZCOR15*Z2S1))/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2   
            ZCOND5(JL) = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)
            IF (ZCOND5(JL).LT.0.) THEN
              ZCOND (JL) = 0.
              ZCOND5(JL) = 0.
            ENDIF   

            PT (JL,KK) = PT(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND (JL) +
     &       (ZOEALFA1 *RALVDCP-    ZOEALFA1  *RALSDCP)*
     &       ZCOND5(JL)
            PT5(JL,KK) =  PT5(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND5(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF (ZCOND5(JL).NE.0.0) ISUM = ISUM + 1

          ELSE

            ZCOND (JL) = 0.
            ZCOND5(JL) = 0.

          ENDIF
        ENDDO

        IF (ISUM.EQ.0) GO TO 230  

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF (LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN
            ZTARG   = PT(JL,KK)
            ZTARG5  = PT5(JL,KK)
            ZOEALFA =0.5*RLPAL1*ZTARG/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

            ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
            ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
            ZFOEEWL=R3LES*(RTT-R4LES)*ZTARG*ZFOEEWL5/(ZTARG5-R4LES)**2
            ZFOEEWI=R3IES*(RTT-R4IES)*ZTARG*ZFOEEWI5/(ZTARG5-R4IES)**2
            ZQSATA=ZQP(JL)*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5) +
     &       ZQP5(JL)*
     &       (ZOEALFA *ZFOEEWL5-      ZOEALFA*ZFOEEWI5  +     
     &       ZOEALFA5*ZFOEEWL +(1.-ZOEALFA5)*
     &  ZFOEEWI)                       
            ZQSATA5=ZQP5(JL)*(ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

            Z1S     = RLPAL2*ZQSATA/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
            Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
            ZQSATB  = 0.5*((1.-Z1S5)*ZQSATA-Z1S*ZQSATA5+Z1S*ZQMAX)
            ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
            ZCOR    = (RETV*ZQSATB)/(1.-RETV*ZQSATB5)**2
            ZCOR5   = 1./(1.-RETV  *ZQSATB5)
            ZQSATC  = ZCOR*ZQSATB5+ZCOR5*ZQSATB
            ZQSATC5 = ZQSATB5*ZCOR5
            Z2S     = ZOEALFA*R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &       ZOEALFA*R5ALSCP*(1./(ZTARG5-R4IES)**2)-
     &       2.*ZTARG*
     &       (   ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
            Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
            ZCOND1  = ((PQ(JL,KK)-ZQSATC)*(1.+ZQSATC5*ZCOR5*Z2S5)-
     &       (PQ5(JL,KK)-ZQSATC5)*
     &       (ZQSATC *ZCOR5*Z2S5+ZQSATC5*ZCOR*Z2S5+
     &       ZQSATC5*ZCOR5*Z2S))/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2    
            ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)

            PT(JL,KK) =PT(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND1 +
     &       (ZOEALFA *RALVDCP-    ZOEALFA  *RALSDCP)*ZCOND15
            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
            PQ (JL,KK)=PQ (JL,KK)-ZCOND1
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15
          ENDIF
        ENDDO

  230   CONTINUE

      ENDIF

      IF(KCALL.EQ.2) THEN

        ISUM = 0.
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          IF (LDFLAG(JL)) THEN         

            ZQP(JL)  = -PSP(JL)/PSP5(JL)**2
            ZQP5(JL) = 1./PSP5(JL)

            ZTARG1   = PT(JL,KK)
            ZTARG15  = PT5(JL,KK)
            ZOEALFA1 =0.5*RLPAL1*ZTARG1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
            ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

            ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
            ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
            ZFOEEWL1=R3LES*(RTT-R4LES)*ZTARG1*ZFOEEWL15/(ZTARG15-
     &       R4LES)**2
            ZFOEEWI1=R3IES*(RTT-R4IES)*ZTARG1*ZFOEEWI15/(ZTARG15-
     &       R4IES)**2
            ZQSAT1A =ZQP(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15) +
     &       ZQP5(JL)*
     &       (ZOEALFA1 *ZFOEEWL15-    ZOEALFA1  *ZFOEEWI15 +     
     &       ZOEALFA15*ZFOEEWL1 +(1.-ZOEALFA15)*
     &  ZFOEEWI1)                       
            ZQSAT1A5=ZQP5(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

            Z1S1     = RLPAL2*ZQSAT1A/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
            Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
            ZQSAT1B  = 0.5*((1.-Z1S15)*ZQSAT1A-Z1S1*ZQSAT1A5+Z1S1*ZQMAX)
            ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
            ZCOR1    = (RETV*ZQSAT1B)/(1.-RETV*ZQSAT1B5)**2
            ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
            ZQSAT1C  = ZCOR1*ZQSAT1B5+ZCOR15*ZQSAT1B
            ZQSAT1C5 = ZQSAT1B5*ZCOR15
            Z2S1     = ZOEALFA1*R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &       ZOEALFA1*R5ALSCP*(1./(ZTARG15-R4IES)**2)-
     &       2.*ZTARG1*
     &       (ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
            Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
            ZCOND (JL) = ((PQ(JL,KK)-ZQSAT1C)*(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)-
     &       (PQ5(JL,KK)-ZQSAT1C5)*
     &       (ZQSAT1C*ZCOR15*Z2S15+ZQSAT1C5*ZCOR1*Z2S15+
     &       ZQSAT1C5*ZCOR15*Z2S1))/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2   
            ZCOND5(JL) = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)
            IF (ZCOND5(JL).GT.0.) THEN
              ZCOND (JL) = 0.
              ZCOND5(JL) = 0.
            ENDIF   

            PT (JL,KK) = PT(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND (JL) +
     &       (ZOEALFA1 *RALVDCP-    ZOEALFA1  *RALSDCP)*
     &       ZCOND5(JL)
            PT5(JL,KK) =  PT5(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND5(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF (ZCOND5(JL).NE.0.0) ISUM = ISUM + 1

          ELSE

            ZCOND (JL) = 0.
            ZCOND5(JL) = 0.

          ENDIF
        ENDDO

        IF (ISUM.EQ.0) GO TO 330  

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF (LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN
            ZTARG   = PT(JL,KK)
            ZTARG5  = PT5(JL,KK)
            ZOEALFA =0.5*RLPAL1*ZTARG/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

            ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
            ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
            ZFOEEWL=R3LES*(RTT-R4LES)*ZTARG*ZFOEEWL5/(ZTARG5-R4LES)**2
            ZFOEEWI=R3IES*(RTT-R4IES)*ZTARG*ZFOEEWI5/(ZTARG5-R4IES)**2
            ZQSATA=ZQP(JL)*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5) +
     &       ZQP5(JL)*
     &       (ZOEALFA *ZFOEEWL5-      ZOEALFA*ZFOEEWI5  +     
     &       ZOEALFA5*ZFOEEWL +(1.-ZOEALFA5)*
     &  ZFOEEWI)                       
            ZQSATA5=ZQP5(JL)*(ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

            Z1S     = RLPAL2*ZQSATA/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
            Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
            ZQSATB  = 0.5*((1.-Z1S5)*ZQSATA-Z1S*ZQSATA5+Z1S*ZQMAX)
            ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
            ZCOR    = (RETV*ZQSATB)/(1.-RETV*ZQSATB5)**2
            ZCOR5   = 1./(1.-RETV  *ZQSATB5)
            ZQSATC  = ZCOR*ZQSATB5+ZCOR5*ZQSATB
            ZQSATC5 = ZQSATB5*ZCOR5
            Z2S     = ZOEALFA*R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &       ZOEALFA*R5ALSCP*(1./(ZTARG5-R4IES)**2)-
     &       2.*ZTARG*
     &       (   ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
            Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
            ZCOND1  = ((PQ(JL,KK)-ZQSATC)*(1.+ZQSATC5*ZCOR5*Z2S5)-
     &       (PQ5(JL,KK)-ZQSATC5)*
     &       (ZQSATC *ZCOR5*Z2S5+ZQSATC5*ZCOR*Z2S5+
     &       ZQSATC5*ZCOR5*Z2S))/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2    
            ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)

            PT(JL,KK) =PT(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND1 +
     &       (ZOEALFA *RALVDCP-    ZOEALFA  *RALSDCP)*ZCOND15
            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
            PQ (JL,KK)=PQ (JL,KK)-ZCOND1
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15
          ENDIF
        ENDDO

  330   CONTINUE

      ENDIF

      IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          ZQP(JL)  = -PSP(JL)/PSP5(JL)**2
          ZQP5(JL) = 1./PSP5(JL)

          ZTARG1   = PT(JL,KK)
          ZTARG15  = PT5(JL,KK)
          ZOEALFA1 =0.5*RLPAL1*ZTARG1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
          ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

          ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
          ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
          ZFOEEWL1=R3LES*(RTT-R4LES)*ZTARG1*ZFOEEWL15/(ZTARG15-R4LES)**2
          ZFOEEWI1=R3IES*(RTT-R4IES)*ZTARG1*ZFOEEWI15/(ZTARG15-R4IES)**2
          ZQSAT1A =ZQP(JL)*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15) +
     &     ZQP5(JL)*
     &     (ZOEALFA1 *ZFOEEWL15-    ZOEALFA1  *ZFOEEWI15 +     
     &     ZOEALFA15*ZFOEEWL1 +(1.-ZOEALFA15)*
     &  ZFOEEWI1)                       
          ZQSAT1A5=ZQP5(JL)*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

          Z1S1     = RLPAL2*ZQSAT1A/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
          Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
          ZQSAT1B  = 0.5*((1.-Z1S15)*ZQSAT1A-Z1S1*ZQSAT1A5+Z1S1*ZQMAX)
          ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
          ZCOR1    = (RETV*ZQSAT1B)/(1.-RETV*ZQSAT1B5)**2
          ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
          ZQSAT1C  = ZCOR1*ZQSAT1B5+ZCOR15*ZQSAT1B
          ZQSAT1C5 = ZQSAT1B5*ZCOR15
          Z2S1     = ZOEALFA1*R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &     ZOEALFA1*R5ALSCP*(1./(ZTARG15-R4IES)**2)-
     &     2.*ZTARG1*
     &     (ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
          Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
          ZCOND11  = ((PQ(JL,KK)-ZQSAT1C)*(1.+ZQSAT1C5*ZCOR15*Z2S15)-
     &     (PQ5(JL,KK)-ZQSAT1C5)*
     &     (ZQSAT1C*ZCOR15*Z2S15+ZQSAT1C5*ZCOR1*Z2S15+
     &     ZQSAT1C5*ZCOR15*Z2S1))/
     &     (1.+ZQSAT1C5*ZCOR15*Z2S15)**2   
          ZCOND115 = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*Z2S15)

          PT(JL,KK) =PT(JL,KK)+
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*ZCOND11 +
     &     (ZOEALFA1 *RALVDCP-    ZOEALFA1  *RALSDCP)*ZCOND115
          PT5(JL,KK)=PT5(JL,KK)+
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*ZCOND115
          PQ (JL,KK)=PQ (JL,KK)-ZCOND11
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND115
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          ZTARG   = PT(JL,KK)
          ZTARG5  = PT5(JL,KK)
          ZOEALFA =0.5*RLPAL1*ZTARG/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
          ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

          ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
          ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
          ZFOEEWL=R3LES*(RTT-R4LES)*ZTARG*ZFOEEWL5/(ZTARG5-R4LES)**2
          ZFOEEWI=R3IES*(RTT-R4IES)*ZTARG*ZFOEEWI5/(ZTARG5-R4IES)**2
          ZQSATA=ZQP(JL)*
     &     (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5) +
     &     ZQP5(JL)*
     &     (ZOEALFA *ZFOEEWL5-      ZOEALFA*ZFOEEWI5  +     
     &     ZOEALFA5*ZFOEEWL +(1.-ZOEALFA5)*
     &  ZFOEEWI)                       
          ZQSATA5=ZQP5(JL)*(ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

          Z1S     = RLPAL2*ZQSATA/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
          Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
          ZQSATB  = 0.5*((1.-Z1S5)*ZQSATA-Z1S*ZQSATA5+Z1S*ZQMAX)
          ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
          ZCOR    = (RETV*ZQSATB)/(1.-RETV*ZQSATB5)**2
          ZCOR5   = 1./(1.-RETV  *ZQSATB5)
          ZQSATC  = ZCOR*ZQSATB5+ZCOR5*ZQSATB
          ZQSATC5 = ZQSATB5*ZCOR5
          Z2S     = ZOEALFA*R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &     ZOEALFA*R5ALSCP*(1./(ZTARG5-R4IES)**2)-
     &     2.*ZTARG*
     &     (   ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
          Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
          ZCOND1  = ((PQ(JL,KK)-ZQSATC)*(1.+ZQSATC5*ZCOR5*Z2S5)-
     &     (PQ5(JL,KK)-ZQSATC5)*
     &     (ZQSATC *ZCOR5*Z2S5+ZQSATC5*ZCOR*Z2S5+
     &     ZQSATC5*ZCOR5*Z2S))/
     &     (1.+ZQSATC5*ZCOR5*Z2S5)**2    
          ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)

          PT(JL,KK) =PT(JL,KK)+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND1 +
     &     (ZOEALFA *RALVDCP-    ZOEALFA  *RALSDCP)*ZCOND15
          PT5(JL,KK)=PT5(JL,KK)+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
          PQ (JL,KK)=PQ (JL,KK)-ZCOND1
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15
        ENDDO

      ENDIF

      IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          ZQP(JL)  = -PSP(JL)/PSP5(JL)**2
          ZQP5(JL) = 1./PSP5(JL)

          ZTARG1   = PT(JL,KK)
          ZTARG15  = PT5(JL,KK)
          ZOEALFA1 =0.5*RLPAL1*ZTARG1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
          ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

          ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
          ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
          ZFOEEWL1=R3LES*(RTT-R4LES)*ZTARG1*ZFOEEWL15/(ZTARG15-R4LES)**2
          ZFOEEWI1=R3IES*(RTT-R4IES)*ZTARG1*ZFOEEWI15/(ZTARG15-R4IES)**2
          ZQSAT1A =ZQP(JL)*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15) +
     &     ZQP5(JL)*
     &     (ZOEALFA1 *ZFOEEWL15-    ZOEALFA1  *ZFOEEWI15 +     
     &     ZOEALFA15*ZFOEEWL1 +(1.-ZOEALFA15)*
     &  ZFOEEWI1)                       
          ZQSAT1A5=ZQP5(JL)*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

          Z1S1     = RLPAL2*ZQSAT1A/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
          Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
          ZQSAT1B  = 0.5*((1.-Z1S15)*ZQSAT1A-Z1S1*ZQSAT1A5+Z1S1*ZQMAX)
          ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
          ZCOR1    = (RETV*ZQSAT1B)/(1.-RETV*ZQSAT1B5)**2
          ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
          ZQSAT1C  = ZCOR1*ZQSAT1B5+ZCOR15*ZQSAT1B
          ZQSAT1C5 = ZQSAT1B5*ZCOR15
          Z2S1     = ZOEALFA1*R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &     ZOEALFA1*R5ALSCP*(1./(ZTARG15-R4IES)**2)-
     &     2.*ZTARG1*
     &     (ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
          Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
          ZCOND (JL) = ((PQ(JL,KK)-ZQSAT1C)*(1.+ZQSAT1C5*ZCOR15*Z2S15)-
     &     (PQ5(JL,KK)-ZQSAT1C5)*
     &     (ZQSAT1C*ZCOR15*Z2S15+ZQSAT1C5*ZCOR1*Z2S15+
     &     ZQSAT1C5*ZCOR15*Z2S1))/
     &     (1.+ZQSAT1C5*ZCOR15*Z2S15)**2   
          ZCOND5(JL) = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*Z2S15)

          PT (JL,KK) = PT (JL,KK) +
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &     ZCOND (JL) +
     &     (ZOEALFA1 *RALVDCP-    ZOEALFA1  *RALSDCP)*
     &     ZCOND5(JL)
          PT5(JL,KK) = PT5(JL,KK) +
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &     ZCOND5(JL)
          PQ (JL,KK) = PQ (JL,KK)-ZCOND (JL)
          PQ5(JL,KK) = PQ5(JL,KK)-ZCOND5(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          ZTARG   = PT(JL,KK)
          ZTARG5  = PT5(JL,KK)
          ZOEALFA =0.5*RLPAL1*ZTARG/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
          ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

          ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
          ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
          ZFOEEWL=R3LES*(RTT-R4LES)*ZTARG*ZFOEEWL5/(ZTARG5-R4LES)**2
          ZFOEEWI=R3IES*(RTT-R4IES)*ZTARG*ZFOEEWI5/(ZTARG5-R4IES)**2
          ZQSATA=ZQP(JL)*
     &     (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5) +
     &     ZQP5(JL)*
     &     (ZOEALFA *ZFOEEWL5-      ZOEALFA*ZFOEEWI5  +     
     &     ZOEALFA5*ZFOEEWL +(1.-ZOEALFA5)*
     &  ZFOEEWI)                       
          ZQSATA5=ZQP5(JL)*(ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

          Z1S     = RLPAL2*ZQSATA/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
          Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
          ZQSATB  = 0.5*((1.-Z1S5)*ZQSATA-Z1S*ZQSATA5+Z1S*ZQMAX)
          ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
          ZCOR    = (RETV*ZQSATB)/(1.-RETV*ZQSATB5)**2
          ZCOR5   = 1./(1.-RETV  *ZQSATB5)
          ZQSATC  = ZCOR*ZQSATB5+ZCOR5*ZQSATB
          ZQSATC5 = ZQSATB5*ZCOR5
          Z2S     = ZOEALFA*R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &     ZOEALFA*R5ALSCP*(1./(ZTARG5-R4IES)**2)-
     &     2.*ZTARG*
     &     (   ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
          Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
          ZCOND1  = ((PQ(JL,KK)-ZQSATC)*(1.+ZQSATC5*ZCOR5*Z2S5)-
     &     (PQ5(JL,KK)-ZQSATC5)*
     &     (ZQSATC *ZCOR5*Z2S5+ZQSATC5*ZCOR*Z2S5+
     &     ZQSATC5*ZCOR5*Z2S))/
     &     (1.+ZQSATC5*ZCOR5*Z2S5)**2    
          ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)

          PT(JL,KK) =PT(JL,KK)+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND1 +
     &     (ZOEALFA *RALVDCP-    ZOEALFA  *RALSDCP)*ZCOND15
          PT5(JL,KK)=PT5(JL,KK)+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
          PQ(JL,KK) =PQ (JL,KK)-ZCOND1
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUADJTQTL
