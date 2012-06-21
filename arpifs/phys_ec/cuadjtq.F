      SUBROUTINE CUADJTQ
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PSP,      PT,       PQ,       LDFLAG,   KCALL)


!          M.TIEDTKE         E.C.M.W.F.     12/89

!          MODIFICATIONS
!          -------------
!          D.SALMOND         CRAY(UK))      12/8/91
!          J.J. MORCRETTE    ECMWF          92-09-18   Update to Cy44
!          J.F. MAHFOUF      ECMWF          96-06-11   Smoothing option

!          PURPOSE.
!          --------
!          TO PRODUCE T,Q AND L VALUES FOR CLOUD ASCENT

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM SUBROUTINES:
!              *COND*     (T AND Q AT CONDENSATION LEVEL)
!              *CUBASE*   (T AND Q AT CONDENSATION LEVEL)
!              *CUASC*    (T AND Q AT CLOUD LEVELS)
!              *CUINI*    (ENVIRONMENTAL T AND QS VALUES AT HALF LEVELS)
!              *CUSTRAT*  (T AND Q AT CONDENSATION LEVEL)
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

!    *PSP*          PRESSURE                                        PA

!     UPDATED PARAMETERS (REAL):

!    *PT*           TEMPERATURE                                     K
!    *PQ*           SPECIFIC HUMIDITY                             KG/KG


!          EXTERNALS   
!          ---------
!          3 LOOKUP TABLES ( TLUCUA, TLUCUB, TLUCUC )
!          FOR CONDENSATION CALCULATIONS.
!          THE TABLES ARE INITIALISED IN *SUPHEC*.

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1   ,RLPAL2

      IMPLICIT LOGICAL (L)


      REAL     PT(KLON,KLEV),          PQ(KLON,KLEV),
     &         PSP(KLON)
      LOGICAL  LDFLAG(KLON)

      REAL     ZCOND(KLON),            ZQP(KLON)

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           DEFINE CONSTANTS
!                  ----------------


      ZQMAX=0.5

!*********************************************
      IF (.NOT.LPHYLIN) THEN
!*********************************************                 


!     2.           CALCULATE CONDENSATION AND ADJUST T AND Q ACCORDINGLY
!                  -----------------------------------------------------

        IF (KCALL.EQ.1 ) THEN

          ISUM=0
!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL)) THEN
              ZQP(JL)=1./PSP(JL)
!lucup      IT=PT(JL,KK)*1000.
!lucup      ZQSAT=TLUCUA(IT)*ZQP(JL)

              ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

              ZQSAT=MIN(0.5,ZQSAT)
              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR
!lucup      ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
              ZCOND(JL)=(PQ(JL,KK)-ZQSAT)
     &         /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
              ZCOND(JL)=MAX(ZCOND(JL),0.)
!lucup      PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND(JL)
              PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND(JL)
              PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
              IF(ZCOND(JL).NE.0.0) ISUM=ISUM+1
            ELSE
              ZCOND(JL)=0.0
            ENDIF
          ENDDO

          IF(ISUM.EQ.0) GO TO 230

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL).AND.ZCOND(JL).NE.0.) THEN
!lucup      IT=PT(JL,KK)*1000.
!lucup      ZQSAT=TLUCUA(IT)*ZQP(JL)

              ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

              ZQSAT=MIN(0.5,ZQSAT)
              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR
!lucup      ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
              ZCOND1=(PQ(JL,KK)-ZQSAT)
     &         /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup      PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND1
              PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND1
              PQ(JL,KK)=PQ(JL,KK)-ZCOND1
            ENDIF
          ENDDO

  230     CONTINUE

        ENDIF

        IF(KCALL.EQ.2) THEN

          ISUM=0
!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL)) THEN
              ZQP(JL)=1./PSP(JL)
!lucup      IT=PT(JL,KK)*1000.
!lucup      ZQSAT=TLUCUA(IT)*ZQP(JL)

              ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

              ZQSAT=MIN(0.5,ZQSAT)
              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR
!lucup      ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
              ZCOND(JL)=(PQ(JL,KK)-ZQSAT)
     &         /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
              ZCOND(JL)=MIN(ZCOND(JL),0.)
!lucup      PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND(JL)
              PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND(JL)
              PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
              IF(ZCOND(JL).NE.0.0) ISUM=ISUM+1
            ELSE
              ZCOND(JL)=0.0
            ENDIF
          ENDDO

          IF(ISUM.EQ.0) GO TO 330

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL).AND.ZCOND(JL).NE.0.) THEN
!lucup      IT=PT(JL,KK)*1000.
!lucup      ZQSAT=TLUCUA(IT)*ZQP(JL)

              ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

              ZQSAT=MIN(0.5,ZQSAT)
              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR
!lucup      ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
              ZCOND1=(PQ(JL,KK)-ZQSAT)
     &         /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup      PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND1
              PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND1
              PQ(JL,KK)=PQ(JL,KK)-ZCOND1
            ENDIF
          ENDDO

  330     CONTINUE

        ENDIF

        IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            ZQP(JL)=1./PSP(JL)
!lucup   IT=PT(JL,KK)*1000.
!lucup   ZQSAT=TLUCUA(IT)*ZQP(JL)

            ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

            ZQSAT=MIN(0.5,ZQSAT)
            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR
!lucup   ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
            ZCOND1=(PQ(JL,KK)-ZQSAT)
     &       /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup   PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND1
            PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND1
            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
!lucup   IT=PT(JL,KK)*1000.
!lucup   ZQSAT=TLUCUA(IT)*ZQP(JL)

            ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

            ZQSAT=MIN(0.5,ZQSAT)
            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR
!lucup   ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
            ZCOND1=(PQ(JL,KK)-ZQSAT)
     &       /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup   PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND1
            PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND1
            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO


        ENDIF

        IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            ZQP(JL)=1./PSP(JL)
!lucup   IT=PT(JL,KK)*1000.
!lucup   ZQSAT=TLUCUA(IT)*ZQP(JL)

            ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

            ZQSAT=MIN(0.5,ZQSAT)
            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR
!lucup   ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
            ZCOND(JL)=(PQ(JL,KK)-ZQSAT)
     &       /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup   PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND(JL)
            PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND(JL)
            PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
          ENDDO

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
!lucup   IT=PT(JL,KK)*1000.
!lucup   ZQSAT=TLUCUA(IT)*ZQP(JL)

            ZQSAT=FOEEWM(PT(JL,KK))*ZQP(JL)

            ZQSAT=MIN(0.5,ZQSAT)
            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR
!lucup   ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*TLUCUB(IT))
            ZCOND1=(PQ(JL,KK)-ZQSAT)
     &       /(1.+ZQSAT*ZCOR*FOEDEM(PT(JL,KK)))
!lucup   PT(JL,KK)=PT(JL,KK)+TLUCUC(IT)*ZCOND1
            PT(JL,KK)=PT(JL,KK)+FOELDCPM(PT(JL,KK))*ZCOND1
            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO

        ENDIF

!*********************************************
      ELSE
!*********************************************                 


!     2.           CALCULATE CONDENSATION AND ADJUST T AND Q ACCORDINGLY
!                  -----------------------------------------------------

        IF (KCALL.EQ.1 ) THEN

          ISUM=0
!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL)) THEN
              ZQP(JL)=1./PSP(JL)
              ZTARG=PT(JL,KK)
              ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
              ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
              ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
              ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
              Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
              ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR

              Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &         (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
              ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

              ZCOND(JL)=MAX(ZCOND(JL),0.)

              PT(JL,KK)=PT(JL,KK)+
     &         (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND(JL)

              PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
              IF(ZCOND(JL).NE.0.0) ISUM=ISUM+1
            ELSE
              ZCOND(JL)=0.0
            ENDIF
          ENDDO

          IF(ISUM.EQ.0) GO TO 231

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL).AND.ZCOND(JL).NE.0.) THEN

              ZTARG=PT(JL,KK)
              ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
              ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
              ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
              ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
              Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
              ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR

              Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &         (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
              ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

              PT(JL,KK)=PT(JL,KK)+
     &         (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND1

              PQ(JL,KK)=PQ(JL,KK)-ZCOND1
            ENDIF
          ENDDO

  231     CONTINUE

        ENDIF

        IF(KCALL.EQ.2) THEN

          ISUM=0
!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL)) THEN
              ZQP(JL)=1./PSP(JL)

              ZTARG=PT(JL,KK)
              ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
              ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
              ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
              ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
              Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
              ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR

              Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &         (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
              ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

              ZCOND(JL)=MIN(ZCOND(JL),0.)

              PT(JL,KK)=PT(JL,KK)+
     &         (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND(JL)

              PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
              IF(ZCOND(JL).NE.0.0) ISUM=ISUM+1
            ELSE
              ZCOND(JL)=0.0
            ENDIF
          ENDDO

          IF(ISUM.EQ.0) GO TO 331

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LDFLAG(JL).AND.ZCOND(JL).NE.0.) THEN

              ZTARG=PT(JL,KK)
              ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
              ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
              ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
              ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
              Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
              ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

              ZCOR=1./(1.-RETV  *ZQSAT)
              ZQSAT=ZQSAT*ZCOR

              Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &         (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
              ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

              PT(JL,KK)=PT(JL,KK)+
     &         (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND1

              PQ(JL,KK)=PQ(JL,KK)-ZCOND1
            ENDIF
          ENDDO

  331     CONTINUE

        ENDIF

        IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            ZQP(JL)=1./PSP(JL)

            ZTARG=PT(JL,KK)
            ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
            ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
            ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
            Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
            ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR

            Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &       (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
            ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

            PT(JL,KK)=PT(JL,KK)+
     &       (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND1

            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA

            ZTARG=PT(JL,KK)
            ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
            ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
            ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
            Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
            ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR

            Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &       (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
            ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

            PT(JL,KK)=PT(JL,KK)+
     &       (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND1

            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO


        ENDIF

        IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            ZQP(JL)=1./PSP(JL)

            ZTARG=PT(JL,KK)
            ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
            ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
            ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
            Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
            ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR

            Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &       (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
            ZCOND(JL)=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

            PT(JL,KK)=PT(JL,KK)+
     &       (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND(JL)

            PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
          ENDDO

!DIR$    IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA

            ZTARG=PT(JL,KK)
            ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
            ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
            ZQSAT=ZQP(JL)*(ZOEALFA*ZFOEEWL+(1.-ZOEALFA)*ZFOEEWI)
            Z1S=TANH(RLPAL2*(ZQSAT-ZQMAX))
            ZQSAT=0.5*((1.-Z1S)*ZQSAT+(1.+Z1S)*ZQMAX) 

            ZQSAT=MIN(ZQMAX,ZQSAT)
            ZCOR=1./(1.-RETV  *ZQSAT)
            ZQSAT=ZQSAT*ZCOR

            Z2S=    ZOEALFA *R5ALVCP*(1./(ZTARG-R4LES)**2)+
     &       (1.-ZOEALFA)*R5ALSCP*(1./(ZTARG-R4IES)**2)
            ZCOND1=(PQ(JL,KK)-ZQSAT)/(1.+ZQSAT*ZCOR*Z2S)

            PT(JL,KK)=PT(JL,KK)+
     &       (ZOEALFA*RALVDCP+(1.-ZOEALFA)*RALSDCP)*ZCOND1

            PQ(JL,KK)=PQ(JL,KK)-ZCOND1
          ENDDO

        ENDIF

!*********************************************
      ENDIF
!*********************************************                 

      RETURN
      END SUBROUTINE CUADJTQ
