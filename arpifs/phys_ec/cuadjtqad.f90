      SUBROUTINE CUADJTQAD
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
!          (Adjoint version)

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM SUBROUTINES:
!              *CONDAD*     (T AND Q AT CONDENSATION LEVEL)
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
      LOGICAL  LDFLAG(KLON) , LLTEST1(KLON) , LLTEST2(KLON)

      REAL     ZQP5(KLON),            ZQP(KLON)
      REAL     ZCOND5(KLON),          ZCOND(KLON)

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           DEFINE CONSTANTS
!                  ----------------


      ZQMAX=0.5

!----------------------------------------------------------------------

!*              ------  TRAJECTORY COMPUTATIONS  ------

!----------------------------------------------------------------------

      IF(KCALL.EQ.1) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          IF (LDFLAG(JL)) THEN

            ZQP5(JL)=1./PSP5(JL)

            ZTARG15  = PT5(JL,KK)
            ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

            ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
            ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
            ZQSAT1A5 =ZQP5(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

            Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
            ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
            ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
            ZQSAT1C5 = ZQSAT1B5*ZCOR15
            Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
            ZCOND5 (JL) = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)
            LLTEST1 (JL) = ZCOND5 (JL).LT.0.
            IF (ZCOND5 (JL).LT.0.) THEN
              ZCOND5 (JL) = 0.
            ENDIF   
            ZPQ115   = PQ5(JL,KK)

            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND5 (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5 (JL)

          ELSE

            ZCOND5 (JL) = 0.
         
          ENDIF                                                     

          LLTEST2(JL)=LDFLAG(JL).AND.ZCOND5(JL).NE.0.

          IF (LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN

            ZTARG5  = PT5(JL,KK)
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

            ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
            ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
            ZQSATA5 =ZQP5(JL)*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

            Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
            ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
            ZCOR5   = 1./(1.-RETV  *ZQSATB5)
            ZQSATC5 = ZQSATB5*ZCOR5
            Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
            ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)
            ZPQ15   = PQ5(JL,KK)

            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15 

          ENDIF

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!    3.       INITIALIZATION
!             --------------

          ZCOND(JL) =0.
          ZCOND1    =0.
          ZOEALFA   =0.
          Z2S       =0.
          ZCOR      =0.
          ZTARG     =0.
          ZQSATA    =0.
          ZQSATB    =0.
          ZQSATC    =0.
          Z1S       =0.
          ZQP(JL)   =0.
          ZFOEEWI   =0.
          ZFOEEWL   =0.


!    4.1     FIRST  STEP
!            -----------

          IF (LLTEST2(JL)) THEN

            ZCOND1 = ZCOND1-PQ(JL,KK)

            ZCOND1 = ZCOND1 +
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*PT(JL,KK)
            ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND15*PT(JL,KK)

            PQ(JL,KK)= PQ(JL,KK)+ZCOND1/(1.+ZQSATC5*ZCOR5*Z2S5)
            ZQSATC   = ZQSATC-ZCOND1*
     &       ((1.+ZQSATC5*ZCOR5*Z2S5)+
     &       (ZPQ15-ZQSATC5)*ZCOR5*Z2S5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            Z2S      = Z2S-ZCOND1*ZQSATC5*ZCOR5*(ZPQ15-ZQSATC5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            ZCOR     = ZCOR-ZCOND1*ZQSATC5*Z2S5*(ZPQ15-ZQSATC5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            ZCOND1   = 0.

            ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &       R5ALSCP*(1./(ZTARG5-R4IES)**2))
            ZTARG    = ZTARG  -Z2S*
     &       2.*(ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
            Z2S    = 0.

            ZCOR   = ZCOR   + ZQSATC*ZQSATB5
            ZQSATB = ZQSATB + ZQSATC*ZCOR5
            ZQSATC = 0.
            ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSATB5)**2
            ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S5)
!        Z1S    = Z1S    - ZQSATB*(ZQSATA5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
            ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSATA5-0.5)))-
     &       ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &       ZQSATA5)*0.5+
     &       ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &       ZQMAX*0.5)
            ZQSATB = 0.    
            ZQP(JL)= ZQP(JL) + ZQSATA*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)
            ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL5-ZFOEEWI5)
            ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA5       
            ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA5)
            ZQSATA = 0.
            ZTARG  = ZTARG   + ZFOEEWL*
     &       R3LES*(RTT-R4LES)*ZFOEEWL5/(ZTARG5-R4LES)**2 
            ZFOEEWL= 0.      
            ZTARG  = ZTARG   + ZFOEEWI*
     &       R3IES*(RTT-R4IES)*ZFOEEWI5/(ZTARG5-R4IES)**2
            ZFOEEWI= 0
            ZTARG  = ZTARG   + ZOEALFA*
     &       0.5*RLPAL1/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
            ZOEALFA = 0.
            PT(JL,KK)=PT(JL,KK)+ZTARG
            ZTARG = 0.

          ENDIF         

!    4.2     SECOND STEP
!            -----------

          IF (LDFLAG(JL)) THEN

            ZCOND(JL)=ZCOND(JL)-PQ(JL,KK)

            ZCOND(JL) =ZCOND(JL)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*PT(JL,KK)
            ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND5(JL)*PT(JL,KK)

            IF (LLTEST1(JL)) THEN
              ZCOND (JL) = 0.
            ENDIF            

            PQ(JL,KK)= PQ(JL,KK)+ZCOND(JL)/(1.+ZQSAT1C5*ZCOR15*Z2S15)
            ZQSATC   = ZQSATC-ZCOND(JL)*
     &       ((1.+ZQSAT1C5*ZCOR15*Z2S15)+
     &       (ZPQ115-ZQSAT1C5)*ZCOR15*Z2S15)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            Z2S      = Z2S-ZCOND(JL)*ZQSAT1C5*ZCOR15*(ZPQ115-ZQSAT1C5)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            ZCOR     = ZCOR-ZCOND(JL)*ZQSAT1C5*Z2S15*(ZPQ115-ZQSAT1C5)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            ZCOND(JL)   = 0.

            ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &       R5ALSCP*(1./(ZTARG15-R4IES)**2))
            ZTARG    = ZTARG  -Z2S*
     &       2.*(ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
            Z2S    = 0.

            ZCOR   = ZCOR   + ZQSATC*ZQSAT1B5
            ZQSATB = ZQSATB + ZQSATC*ZCOR15
            ZQSATC = 0.
            ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSAT1B5)**2
            ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S15)
!        Z1S    = Z1S    - ZQSATB*(ZQSAT1A5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
            ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSAT1A5-0.5)))-
     &       ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &       ZQSAT1A5) *0.5+
     &       ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &       ZQMAX*0.5)
            ZQSATB = 0.
            ZQP(JL)= ZQP(JL) + ZQSATA*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)
            ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL15-ZFOEEWI15)
            ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA15       
            ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA15)
            ZQSATA = 0.
            ZTARG  = ZTARG   + ZFOEEWL*
     &       R3LES*(RTT-R4LES)*ZFOEEWL15/(ZTARG15-R4LES)**2       
            ZFOEEWL= 0.
            ZTARG  = ZTARG   + ZFOEEWI*
     &       R3IES*(RTT-R4IES)*ZFOEEWI15/(ZTARG15-R4IES)**2
            ZFOEEWI= 0. 
            ZTARG  = ZTARG   + ZOEALFA*
     &       0.5*RLPAL1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
            ZOEALFA=0.
            PT(JL,KK)=PT(JL,KK)+ZTARG
            ZTARG = 0.

            PSP(JL) = PSP(JL)-ZQP(JL)/PSP5(JL)**2
            ZQP(JL) = 0.

          ELSE

            ZCOND(JL) =0.

          ENDIF                        
        ENDDO
      ENDIF

!----------------------------------------------------------------------

!*              ------  TRAJECTORY COMPUTATIONS  ------

!----------------------------------------------------------------------


      IF(KCALL.EQ.0.OR.KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          ZQP5(JL)=1./PSP5(JL)

          ZTARG15  = PT5(JL,KK)
          ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

          ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
          ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
          ZQSAT1A5 =ZQP5(JL)*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

          Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
          ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
          ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
          ZQSAT1C5 = ZQSAT1B5*ZCOR15
          Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
          ZCOND115 = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*Z2S15)
          ZPQ115   = PQ5(JL,KK)

          PT5(JL,KK)=PT5(JL,KK)+
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &     ZCOND115
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND115

          ZTARG5  = PT5(JL,KK)
          ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

          ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
          ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
          ZQSATA5 =ZQP5(JL)*
     &     (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

          Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
          ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
          ZCOR5   = 1./(1.-RETV  *ZQSATB5)
          ZQSATC5 = ZQSATB5*ZCOR5
          Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
          ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)
          ZPQ15   = PQ5(JL,KK)

          PT5(JL,KK)=PT5(JL,KK)+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!    3.       INITIALIZATION
!             --------------

          ZCOND1 =0.
          ZOEALFA=0.
          Z2S    =0.
          ZCOR   =0.
          ZTARG  =0.
          ZQSATA =0.
          ZQSATB =0.
          ZQSATC =0.
          Z1S    =0.
          ZQP(JL)=0.
          ZFOEEWI=0.
          ZFOEEWL=0.


!    4.1     FIRST  STEP
!            -----------

          ZCOND1=ZCOND1-PQ(JL,KK)

          ZCOND1 =ZCOND1+
     &     (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*PT(JL,KK)
          ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND15*PT(JL,KK)

          PQ(JL,KK)= PQ(JL,KK)+ZCOND1/(1.+ZQSATC5*ZCOR5*Z2S5)
          ZQSATC   = ZQSATC-ZCOND1*
     &     ((1.+ZQSATC5*ZCOR5*Z2S5)+
     &     (ZPQ15-ZQSATC5)*ZCOR5*Z2S5)/
     &     (1.+ZQSATC5*ZCOR5*Z2S5)**2
          Z2S      = Z2S-ZCOND1*ZQSATC5*ZCOR5*(ZPQ15-ZQSATC5)/
     &     (1.+ZQSATC5*ZCOR5*Z2S5)**2
          ZCOR     = ZCOR-ZCOND1*ZQSATC5*Z2S5*(ZPQ15-ZQSATC5)/
     &     (1.+ZQSATC5*ZCOR5*Z2S5)**2
          ZCOND1   = 0.

          ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &     R5ALSCP*(1./(ZTARG5-R4IES)**2))
          ZTARG    = ZTARG  -Z2S*
     &     2.*(ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &     (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
          Z2S    = 0.

          ZCOR   = ZCOR   + ZQSATC*ZQSATB5
          ZQSATB = ZQSATB + ZQSATC*ZCOR5
          ZQSATC = 0.
          ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSATB5)**2
          ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S5)
!        Z1S    = Z1S    - ZQSATB*(ZQSATA5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
          ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSATA5-0.5)))-
     &     ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &     ZQSATA5)*0.5+
     &     ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &     ZQMAX*0.5)
          ZQSATB = 0.    
          ZQP(JL)= ZQP(JL) + ZQSATA*
     &     (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)
          ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL5-ZFOEEWI5)
          ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA5       
          ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA5)
          ZQSATA = 0.
          ZTARG  = ZTARG   + ZFOEEWL*
     &     R3LES*(RTT-R4LES)*ZFOEEWL5/(ZTARG5-R4LES)**2 
          ZFOEEWL= 0.      
          ZTARG  = ZTARG   + ZFOEEWI*
     &     R3IES*(RTT-R4IES)*ZFOEEWI5/(ZTARG5-R4IES)**2
          ZFOEEWI= 0
          ZTARG  = ZTARG   + ZOEALFA*
     &     0.5*RLPAL1/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
          ZOEALFA = 0.
          PT(JL,KK)=PT(JL,KK)+ZTARG
          ZTARG = 0.

!    4.2     SECOND STEP
!            -----------

          ZCOND1=ZCOND1-PQ(JL,KK)

          ZCOND1 =ZCOND1+
     &     (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*PT(JL,KK)
          ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND115*PT(JL,KK)

          PQ(JL,KK)= PQ(JL,KK)+ZCOND1/(1.+ZQSAT1C5*ZCOR15*Z2S15)
          ZQSATC   = ZQSATC-ZCOND1*
     &     ((1.+ZQSAT1C5*ZCOR15*Z2S15)+
     &     (ZPQ115-ZQSAT1C5)*ZCOR15*Z2S15)/
     &     (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
          Z2S      = Z2S-ZCOND1*ZQSAT1C5*ZCOR15*(ZPQ115-ZQSAT1C5)/
     &     (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
          ZCOR     = ZCOR-ZCOND1*ZQSAT1C5*Z2S15*(ZPQ115-ZQSAT1C5)/
     &     (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
          ZCOND1   = 0.

          ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &     R5ALSCP*(1./(ZTARG15-R4IES)**2))
          ZTARG    = ZTARG  -Z2S*
     &     2.*(ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &     (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
          Z2S    = 0.

          ZCOR   = ZCOR   + ZQSATC*ZQSAT1B5
          ZQSATB = ZQSATB + ZQSATC*ZCOR15
          ZQSATC = 0.
          ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSAT1B5)**2
          ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S15)
!        Z1S    = Z1S    - ZQSATB*(ZQSAT1A5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
          ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSAT1A5-0.5)))-
     &     ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &     ZQSAT1A5) *0.5+
     &     ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &     ZQMAX*0.5)
          ZQSATB = 0.
          ZQP(JL)= ZQP(JL) + ZQSATA*
     &     (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)
          ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL15-ZFOEEWI15)
          ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA15       
          ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA15)
          ZQSATA = 0.
          ZTARG  = ZTARG   + ZFOEEWL*
     &     R3LES*(RTT-R4LES)*ZFOEEWL15/(ZTARG15-R4LES)**2       
          ZFOEEWL= 0.
          ZTARG  = ZTARG   + ZFOEEWI*
     &     R3IES*(RTT-R4IES)*ZFOEEWI15/(ZTARG15-R4IES)**2
          ZFOEEWI= 0. 
          ZTARG  = ZTARG   + ZOEALFA*
     &     0.5*RLPAL1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
          ZOEALFA=0.
          PT(JL,KK)=PT(JL,KK)+ZTARG
          ZTARG = 0.

          PSP(JL) = PSP(JL)-ZQP(JL)/PSP5(JL)**2
          ZQP(JL) = 0.
        ENDDO
      ENDIF
!----------------------------------------------------------------------

!*              ------  TRAJECTORY COMPUTATIONS  ------

!----------------------------------------------------------------------

      IF(KCALL.EQ.2) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA

          IF (LDFLAG(JL)) THEN

            ZQP5(JL)=1./PSP5(JL)

            ZTARG15  = PT5(JL,KK)
            ZOEALFA15=0.5*(TANH(RLPAL1*(ZTARG15-RLPTRC))+1.)

            ZFOEEWL15=R2ES*EXP(R3LES*(ZTARG15-RTT)/(ZTARG15-R4LES))
            ZFOEEWI15=R2ES*EXP(R3IES*(ZTARG15-RTT)/(ZTARG15-R4IES)) 
            ZQSAT1A5 =ZQP5(JL)*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)

            Z1S15    = TANH(RLPAL2*(ZQSAT1A5-ZQMAX))
            ZQSAT1B5 = 0.5*((1.-Z1S15)*ZQSAT1A5+(1.+Z1S15)*ZQMAX) 
            ZCOR15   = 1./(1.-RETV  *ZQSAT1B5)
            ZQSAT1C5 = ZQSAT1B5*ZCOR15
            Z2S15    =     ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**2)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**2)
            ZCOND5 (JL) = (PQ5(JL,KK)-ZQSAT1C5)/(1.+ZQSAT1C5*ZCOR15*
     &       Z2S15)
            LLTEST1 (JL) = ZCOND5 (JL).GT.0.
            IF (ZCOND5 (JL).GT.0.) THEN
              ZCOND5 (JL) = 0.
            ENDIF   
            ZPQ115   = PQ5(JL,KK)

            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*
     &       ZCOND5 (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5 (JL)

          ELSE

            ZCOND5 (JL) = 0.
         
          ENDIF                                                     

          LLTEST2(JL)=LDFLAG(JL).AND.ZCOND5(JL).NE.0.

          IF (LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN

            ZTARG5  = PT5(JL,KK)
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)

            ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
            ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
            ZQSATA5 =ZQP5(JL)*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)

            Z1S5    = TANH(RLPAL2*(ZQSATA5-ZQMAX))
            ZQSATB5 = 0.5*((1.-Z1S5)*ZQSATA5+(1.+Z1S5)*ZQMAX) 
            ZCOR5   = 1./(1.-RETV  *ZQSATB5)
            ZQSATC5 = ZQSATB5*ZCOR5
            Z2S5    =     ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**2)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**2)
            ZCOND15 = (PQ5(JL,KK)-ZQSATC5)/(1.+ZQSATC5*ZCOR5*Z2S5)
            ZPQ15   = PQ5(JL,KK)

            PT5(JL,KK)=PT5(JL,KK)+
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*ZCOND15
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15 

          ENDIF

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!    3.       INITIALIZATION
!             --------------

          ZCOND(JL) =0.
          ZCOND1    =0.
          ZOEALFA   =0.
          Z2S       =0.
          ZCOR      =0.
          ZTARG     =0.
          ZQSATA    =0.
          ZQSATB    =0.
          ZQSATC    =0.
          Z1S       =0.
          ZQP(JL)   =0.
          ZFOEEWI   =0.
          ZFOEEWL   =0.


!    4.1     FIRST  STEP
!            -----------

          IF (LLTEST2(JL)) THEN

            ZCOND1 = ZCOND1-PQ(JL,KK)

            ZCOND1 = ZCOND1 +
     &       (ZOEALFA5*RALVDCP+(1.-ZOEALFA5)*RALSDCP)*PT(JL,KK)
            ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND15*PT(JL,KK)

            PQ(JL,KK)= PQ(JL,KK)+ZCOND1/(1.+ZQSATC5*ZCOR5*Z2S5)
            ZQSATC   = ZQSATC-ZCOND1*
     &       ((1.+ZQSATC5*ZCOR5*Z2S5)+
     &       (ZPQ15-ZQSATC5)*ZCOR5*Z2S5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            Z2S      = Z2S-ZCOND1*ZQSATC5*ZCOR5*(ZPQ15-ZQSATC5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            ZCOR     = ZCOR-ZCOND1*ZQSATC5*Z2S5*(ZPQ15-ZQSATC5)/
     &       (1.+ZQSATC5*ZCOR5*Z2S5)**2
            ZCOND1   = 0.

            ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG5-R4LES)**2)-
     &       R5ALSCP*(1./(ZTARG5-R4IES)**2))
            ZTARG    = ZTARG  -Z2S*
     &       2.*(ZOEALFA5 *R5ALVCP*(1./(ZTARG5-R4LES)**3)+
     &       (1.-ZOEALFA5)*R5ALSCP*(1./(ZTARG5-R4IES)**3))
            Z2S    = 0.

            ZCOR   = ZCOR   + ZQSATC*ZQSATB5
            ZQSATB = ZQSATB + ZQSATC*ZCOR5
            ZQSATC = 0.
            ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSATB5)**2
            ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S5)
!        Z1S    = Z1S    - ZQSATB*(ZQSATA5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSATA5-ZQMAX))**2
            ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSATA5-0.5)))-
     &       ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &       ZQSATA5)*0.5+
     &       ((1./COSH(RLPAL2*(ZQSATA5-ZQMAX))**2)*RLPAL2)*
     &       ZQMAX*0.5)
            ZQSATB = 0.    
            ZQP(JL)= ZQP(JL) + ZQSATA*
     &       (ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5)
            ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL5-ZFOEEWI5)
            ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA5       
            ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA5)
            ZQSATA = 0.
            ZTARG  = ZTARG   + ZFOEEWL*
     &       R3LES*(RTT-R4LES)*ZFOEEWL5/(ZTARG5-R4LES)**2 
            ZFOEEWL= 0.      
            ZTARG  = ZTARG   + ZFOEEWI*
     &       R3IES*(RTT-R4IES)*ZFOEEWI5/(ZTARG5-R4IES)**2
            ZFOEEWI= 0
            ZTARG  = ZTARG   + ZOEALFA*
     &       0.5*RLPAL1/COSH(RLPAL1*(ZTARG5-RLPTRC))**2
            ZOEALFA = 0.
            PT(JL,KK)=PT(JL,KK)+ZTARG
            ZTARG = 0.

          ENDIF         

!    4.2     SECOND STEP
!            -----------

          IF (LDFLAG(JL)) THEN

            ZCOND(JL)=ZCOND(JL)-PQ(JL,KK)

            ZCOND(JL) =ZCOND(JL)+
     &       (ZOEALFA15*RALVDCP+(1.-ZOEALFA15)*RALSDCP)*PT(JL,KK)
            ZOEALFA=ZOEALFA + (RALVDCP-RALSDCP)*ZCOND5(JL)*PT(JL,KK)

            IF (LLTEST1(JL)) THEN
              ZCOND (JL) = 0.
            ENDIF            

            PQ(JL,KK)= PQ(JL,KK)+ZCOND(JL)/(1.+ZQSAT1C5*ZCOR15*Z2S15)
            ZQSATC   = ZQSATC-ZCOND(JL)*
     &       ((1.+ZQSAT1C5*ZCOR15*Z2S15)+
     &       (ZPQ115-ZQSAT1C5)*ZCOR15*Z2S15)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            Z2S      = Z2S-ZCOND(JL)*ZQSAT1C5*ZCOR15*(ZPQ115-ZQSAT1C5)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            ZCOR     = ZCOR-ZCOND(JL)*ZQSAT1C5*Z2S15*(ZPQ115-ZQSAT1C5)/
     &       (1.+ZQSAT1C5*ZCOR15*Z2S15)**2
            ZCOND(JL)   = 0.

            ZOEALFA  = ZOEALFA+Z2S*(R5ALVCP*(1./(ZTARG15-R4LES)**2)-
     &       R5ALSCP*(1./(ZTARG15-R4IES)**2))
            ZTARG    = ZTARG  -Z2S*
     &       2.*(ZOEALFA15 *R5ALVCP*(1./(ZTARG15-R4LES)**3)+
     &       (1.-ZOEALFA15)*R5ALSCP*(1./(ZTARG15-R4IES)**3))
            Z2S    = 0.

            ZCOR   = ZCOR   + ZQSATC*ZQSAT1B5
            ZQSATB = ZQSATB + ZQSATC*ZCOR15
            ZQSATC = 0.
            ZQSATB = ZQSATB + ZCOR*RETV/(1.-RETV*ZQSAT1B5)**2
            ZCOR   = 0.
!        ZQSATA = ZQSATA + ZQSATB*0.5*(1.-Z1S15)
!        Z1S    = Z1S    - ZQSATB*(ZQSAT1A5-ZQMAX)
!        ZQSATA = ZQSATA+Z1S*RLPAL2/COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2
            ZQSATA = ZQSATA + ZQSATB*(((1.-TANH(RLPAL2*(ZQSAT1A5-0.5)))-
     &       ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &       ZQSAT1A5) *0.5+
     &       ((1./COSH(RLPAL2*(ZQSAT1A5-ZQMAX))**2)*RLPAL2)*
     &       ZQMAX*0.5)
            ZQSATB = 0.
            ZQP(JL)= ZQP(JL) + ZQSATA*
     &       (ZOEALFA15*ZFOEEWL15+(1.-ZOEALFA15)*ZFOEEWI15)
            ZOEALFA= ZOEALFA + ZQSATA*ZQP5(JL)*(ZFOEEWL15-ZFOEEWI15)
            ZFOEEWL= ZFOEEWL + ZQSATA*ZQP5(JL)*    ZOEALFA15       
            ZFOEEWI= ZFOEEWI + ZQSATA*ZQP5(JL)*(1.-ZOEALFA15)
            ZQSATA = 0.
            ZTARG  = ZTARG   + ZFOEEWL*
     &       R3LES*(RTT-R4LES)*ZFOEEWL15/(ZTARG15-R4LES)**2       
            ZFOEEWL= 0.
            ZTARG  = ZTARG   + ZFOEEWI*
     &       R3IES*(RTT-R4IES)*ZFOEEWI15/(ZTARG15-R4IES)**2
            ZFOEEWI= 0. 
            ZTARG  = ZTARG   + ZOEALFA*
     &       0.5*RLPAL1/COSH(RLPAL1*(ZTARG15-RLPTRC))**2
            ZOEALFA=0.
            PT(JL,KK)=PT(JL,KK)+ZTARG
            ZTARG = 0.

            PSP(JL) = PSP(JL)-ZQP(JL)/PSP5(JL)**2
            ZQP(JL) = 0.

          ELSE

            ZCOND(JL) =0.

          ENDIF                        
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE CUADJTQAD
