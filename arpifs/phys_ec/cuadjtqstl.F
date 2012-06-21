      SUBROUTINE CUADJTQSTL
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PSP5,     PT5,      PQ5,
     &     PSP,      PT,       PQ,       LDFLAG,   KCALL)

!**   *CUADJTQSTL* - SIMPLIFIED VERSION OF MOIST ADJUSTMENT
!                    (Tangent-linear)

!     J.F. MAHFOUF      ECMWF         

!     PURPOSE.
!     --------
!     TO PRODUCE T,Q AND L VALUES FOR CLOUD ASCENT

!     INTERFACE
!     ---------
!     THIS ROUTINE IS CALLED FROM SUBROUTINES:

!       *CONDTL*     
!       *CUBMADJTL*  
!       *CUBMDTL*    

!     INPUT ARE UNADJUSTED T AND Q VALUES,
!     IT RETURNS ADJUSTED VALUES OF T AND Q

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

!    *PSP5*         PRESSURE                                    (Trajectory)
!    *PSP*          PRESSURE                                        PA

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

      IMPLICIT LOGICAL (L)


      REAL     PT5(KLON,KLEV),         PQ5(KLON,KLEV),
     &         PSP5(KLON)

      REAL     PT(KLON,KLEV),          PQ(KLON,KLEV),
     &         PSP(KLON)
      LOGICAL  LDFLAG(KLON)

      REAL     ZCOND5(KLON),           ZQP5(KLON)

      REAL     ZCOND(KLON),            ZQP(KLON)

      REAL     Z3ES(KLON),             Z4ES(KLON),
     &         Z5ALCP(KLON),           ZALDCP(KLON)

      REAL     ZTARG5(KLON),           ZFOEEW5(KLON),
     &         ZQSAT5(KLON),           ZCOR5(KLON),
     &         Z2S5(KLON),             ZCOND15(KLON)

      REAL     ZTARG(KLON),            ZFOEEW(KLON),
     &         ZQSAT(KLON),            ZCOR(KLON),
     &         Z2S(KLON),              ZCOND1(KLON)

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           DEFINE CONSTANTS
!                  ----------------


      ZQMAX=0.5


!     2.           CALCULATE CONDENSATION AND ADJUST T AND Q ACCORDINGLY
!                  -----------------------------------------------------


!*    ICE-WATER THERMODYNAMICAL FUNCTIONS

      DO JL=KIDIA,KFDIA
        IF (PT5(JL,KK).GT.RTT) THEN
          Z3ES(JL)=R3LES
          Z4ES(JL)=R4LES
          Z5ALCP(JL)=R5ALVCP
          ZALDCP(JL)=RALVDCP
        ELSE
          Z3ES(JL)=R3IES
          Z4ES(JL)=R4IES
          Z5ALCP(JL)=R5ALSCP
          ZALDCP(JL)=RALSDCP
        ENDIF      
      ENDDO   

      IF (KCALL.EQ.1 ) THEN

        ISUM=0
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZQP (JL)=-PSP(JL)/PSP5(JL)**2
            ZQP5(JL)=1./PSP5(JL)
            ZTARG (JL)=PT (JL,KK)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT (JL)=0.
              ZQSAT5(JL)=ZQMAX
            ENDIF    
            ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
            ZCOR5(JL)=1./(1.-RETV*ZQSAT5(JL))
            ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            Z2S (JL)=-2.*ZTARG(JL)*
     &                   Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            ZCOND (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &                 (PQ5(JL,KK)-ZQSAT5(JL))*
     &                 (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &                  ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &                  ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            IF (ZCOND5(JL).LT.0.) THEN
              ZCOND (JL)=0.
              ZCOND5(JL)=0.
            ENDIF
            PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND (JL)
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF(ZCOND5(JL).NE.0.0) ISUM=ISUM+1
          ELSE
            ZCOND (JL)=0.0
            ZCOND5(JL)=0.0
          ENDIF
        ENDDO

        IF(ISUM.EQ.0) GO TO 231

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN
            ZTARG (JL)=PT (JL,KK)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT (JL)=0.
              ZQSAT5(JL)=ZQMAX
            ENDIF    
            ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
            ZCOR5(JL)=1./(1.-RETV*ZQSAT5(JL))
            ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            Z2S (JL)=-2.*ZTARG(JL)*
     &                   Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S5(JL)=Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            ZCOND1 (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &                  (PQ5(JL,KK)-ZQSAT5(JL))*
     &                  (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &                   ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &                   ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND1 (JL)
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND1 (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
          ENDIF
        ENDDO

  231   CONTINUE

      ENDIF

      IF(KCALL.EQ.2) THEN

        ISUM=0
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZQP (JL)=-PSP(JL)/PSP5(JL)**2
            ZQP5(JL)=1./PSP5(JL)
            ZTARG (JL)=PT (JL,KK)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT (JL)=0.
              ZQSAT5(JL)=ZQMAX
            ENDIF 
            ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
            ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
            ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            Z2S (JL)=-2.*ZTARG(JL)*
     &                   Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S5(JL)=Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            ZCOND (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &                 (PQ5(JL,KK)-ZQSAT5(JL))*
     &                 (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &                  ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &                  ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            IF (ZCOND5(JL).GT.0.) THEN
              ZCOND (JL)=0.
              ZCOND5(JL)=0.
            ENDIF
            PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND (JL)
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF(ZCOND5(JL).NE.0.0) ISUM=ISUM+1
          ELSE
            ZCOND (JL)=0.0
            ZCOND5(JL)=0.0
          ENDIF
        ENDDO

        IF(ISUM.EQ.0) GO TO 331

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL).AND.ZCOND(JL).NE.0.) THEN
            ZTARG (JL)=PT (JL,KK)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT (JL)=0.
              ZQSAT5(JL)=ZQMAX
            ENDIF 
            ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
            ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
            ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            Z2S (JL)=-2.*ZTARG(JL)*
     &                   Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            ZCOND1 (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &                  (PQ5(JL,KK)-ZQSAT5(JL))*
     &                  (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &                   ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &                   ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND1 (JL)
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
            PQ (JL,KK)=PQ (JL,KK)-ZCOND1 (JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
          ENDIF
        ENDDO

  331   CONTINUE

      ENDIF

      IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP (JL)=-PSP(JL)/PSP5(JL)**2
          ZQP5(JL)=1./PSP5(JL)
          ZTARG (JL)=PT (JL,KK)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT (JL)=0.
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          Z2S (JL)=-2.*ZTARG(JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          ZCOND1 (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &     (PQ5(JL,KK)-ZQSAT5(JL))*
     &     (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND1 (JL)
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ (JL,KK)=PQ (JL,KK)-ZCOND1 (JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG (JL)=PT (JL,KK)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT (JL)=0.
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          Z2S (JL)=-2.*ZTARG(JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          ZCOND1 (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &     (PQ5(JL,KK)-ZQSAT5(JL))*
     &     (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND1 (JL)
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ (JL,KK)=PQ (JL,KK)-ZCOND1 (JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO


      ENDIF

      IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP (JL)=-PSP(JL)/PSP5(JL)**2
          ZQP5(JL)=1./PSP5(JL)
          ZTARG (JL)=PT (JL,KK)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT (JL)=0.
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          Z2S (JL)=-2.*ZTARG(JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          ZCOND (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &     (PQ5(JL,KK)-ZQSAT5(JL))*
     &     (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/ 
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND (JL)
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
          PQ (JL,KK)=PQ (JL,KK)-ZCOND (JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG (JL)=PT (JL,KK)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          ZFOEEW (JL)=Z3ES(JL)*(RTT-Z4ES(JL))*ZTARG(JL)*ZFOEEW5(JL)/
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZQSAT (JL)=ZQP5(JL)*ZFOEEW (JL) + ZQP (JL)*ZFOEEW5(JL)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT (JL)=0.
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR (JL)=(RETV*ZQSAT(JL))/(1.-RETV*ZQSAT5(JL))**2
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          ZQSAT (JL)=ZQSAT5(JL)*ZCOR (JL) + ZQSAT (JL)*ZCOR5(JL)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          Z2S (JL)=-2.*ZTARG(JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          ZCOND1 (JL)=(PQ (JL,KK)-ZQSAT (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL)) -
     &     (PQ5(JL,KK)-ZQSAT5(JL))*
     &     (ZQSAT (JL)*ZCOR5(JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR (JL)*Z2S5(JL)   +
     &     ZQSAT5(JL)*ZCOR5(JL)*Z2S (JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT (JL,KK)=PT (JL,KK)+ZALDCP(JL)*ZCOND1 (JL)
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ (JL,KK)=PQ (JL,KK)-ZCOND1 (JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUADJTQSTL
