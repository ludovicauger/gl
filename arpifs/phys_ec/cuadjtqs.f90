      SUBROUTINE CUADJTQS
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PSP,      PT,       PQ,       LDFLAG,   KCALL)

!**   *CUADJTQS* - SIMPLIFIED VERSION OF MOIST ADJUSTMENT

!     J.F. MAHFOUF      ECMWF         

!     PURPOSE.
!     --------
!     TO PRODUCE T,Q AND L VALUES FOR CLOUD ASCENT

!     INTERFACE
!     ---------
!     THIS ROUTINE IS CALLED FROM SUBROUTINES:

!       *COND*       
!       *CUBMADJ*    
!       *CUBMD*      
!       *CONDAD*     
!       *CUBMADJAD*  
!       *CUBMDAD*    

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

!    *PSP*          PRESSURE                                        PA

!     UPDATED PARAMETERS (REAL):

!    *PT*           TEMPERATURE                                     K
!    *PQ*           SPECIFIC HUMIDITY                             KG/KG


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      IMPLICIT LOGICAL (L)


      REAL     PT(KLON,KLEV),          PQ(KLON,KLEV),
     &         PSP(KLON)
      LOGICAL  LDFLAG(KLON)

      REAL     ZCOND(KLON),            ZQP(KLON)

      REAL     Z3ES(KLON),             Z4ES(KLON),
     &         Z5ALCP(KLON),           ZALDCP(KLON)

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
        IF (PT(JL,KK).GT.RTT) THEN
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
            ZQP(JL)=1./PSP(JL)
            ZTARG(JL)=PT(JL,KK)
            ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &                (ZTARG(JL)-Z4ES(JL)))
            ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
            IF (ZQSAT(JL).GT.ZQMAX) THEN
              ZQSAT(JL)=ZQMAX
            ENDIF    
            ZCOR(JL)=1./(1.-RETV*ZQSAT(JL))
            ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
            Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
            ZCOND(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &                (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
            ZCOND(JL)=MAX(ZCOND(JL),0.)
            PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND(JL)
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
            ZTARG(JL)=PT(JL,KK)
            ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &                (ZTARG(JL)-Z4ES(JL)))
            ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
            IF (ZQSAT(JL).GT.ZQMAX) THEN
              ZQSAT(JL)=ZQMAX
            ENDIF    
            ZCOR(JL)=1./(1.-RETV*ZQSAT(JL))
            ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
            Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
            ZCOND1(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &                 (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
            PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND1(JL)
            PQ(JL,KK)=PQ(JL,KK)-ZCOND1(JL)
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
            ZQP(JL)=1./PSP(JL)
            ZTARG(JL)=PT(JL,KK)
            ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &                (ZTARG(JL)-Z4ES(JL)))
            ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
            IF (ZQSAT(JL).GT.ZQMAX) THEN
              ZQSAT(JL)=ZQMAX
            ENDIF 
            ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
            ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
            Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
            ZCOND(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &                 (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
            ZCOND(JL)=MIN(ZCOND(JL),0.)
            PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND(JL)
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
            ZTARG(JL)=PT(JL,KK)
            ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &                (ZTARG(JL)-Z4ES(JL)))
            ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
            IF (ZQSAT(JL).GT.ZQMAX) THEN
              ZQSAT(JL)=ZQMAX
            ENDIF 
            ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
            ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
            Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
            ZCOND1(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &                 (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
            PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND1(JL)
            PQ(JL,KK)=PQ(JL,KK)-ZCOND1(JL)
          ENDIF
        ENDDO

  331   CONTINUE

      ENDIF

      IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP(JL)=1./PSP(JL)
          ZTARG(JL)=PT(JL,KK)
          ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &     (ZTARG(JL)-Z4ES(JL)))
          ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
          IF (ZQSAT(JL).GT.ZQMAX) THEN
            ZQSAT(JL)=ZQMAX
          ENDIF 
          ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
          ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
          Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
          ZCOND1(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &     (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
          PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND1(JL)
          PQ(JL,KK)=PQ(JL,KK)-ZCOND1(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG(JL)=PT(JL,KK)
          ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &     (ZTARG(JL)-Z4ES(JL)))
          ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
          IF (ZQSAT(JL).GT.ZQMAX) THEN
            ZQSAT(JL)=ZQMAX
          ENDIF 
          ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
          ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
          Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
          ZCOND1(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &     (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
          PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND1(JL)
          PQ(JL,KK)=PQ(JL,KK)-ZCOND1(JL)
        ENDDO


      ENDIF

      IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP(JL)=1./PSP(JL)
          ZTARG(JL)=PT(JL,KK)
          ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &     (ZTARG(JL)-Z4ES(JL)))
          ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
          IF (ZQSAT(JL).GT.ZQMAX) THEN
            ZQSAT(JL)=ZQMAX
          ENDIF 
          ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
          ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
          Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
          ZCOND(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &     (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
          PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND(JL)
          PQ(JL,KK)=PQ(JL,KK)-ZCOND(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG(JL)=PT(JL,KK)
          ZFOEEW(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG(JL)-RTT)/
     &     (ZTARG(JL)-Z4ES(JL)))
          ZQSAT(JL)=ZQP(JL)*ZFOEEW(JL)
          IF (ZQSAT(JL).GT.ZQMAX) THEN
            ZQSAT(JL)=ZQMAX
          ENDIF 
          ZCOR(JL)=1./(1.-RETV  *ZQSAT(JL))
          ZQSAT(JL)=ZQSAT(JL)*ZCOR(JL)
          Z2S(JL)=Z5ALCP(JL)/(ZTARG(JL)-Z4ES(JL))**2
          ZCOND1(JL)=(PQ(JL,KK)-ZQSAT(JL))/
     &     (1.+ZQSAT(JL)*ZCOR(JL)*Z2S(JL))
          PT(JL,KK)=PT(JL,KK)+ZALDCP(JL)*ZCOND1(JL)
          PQ(JL,KK)=PQ(JL,KK)-ZCOND1(JL)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUADJTQS
