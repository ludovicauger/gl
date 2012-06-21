      SUBROUTINE CLOUD ( KIDIA  , KFDIA , KLON   , KTDIA  , KLEV
     &                 , KBASECM, KTOPCM
     &                 , PAPM1  , PARPRCM
     &                 , PQM1   , PQS   , PTM1   , PVERVEL
     &                 , PCC    , PCH   , PCL    , PCM
     &                 , PCLC   , PCT   , PQIWP  , PQLWP )

!**** *CLOUD*  - COMPUTES CLOUD COVER AND LIQUID WATER PATH

!     PURPOSE.
!     --------
!         THIS ROUTINE COMPUTES CLOUD AMOUNTS WHICH ARE REQUIRED BY THE
!     RADIATION SCHEME FOR COMPUTATION OF THE FLUXES.FOUR SPECIFIC CLOUD
!     TYPES ARE ALLOWED FOR.
!        (1) CONVECTIVE CLOUD(CC).CLOUD AMOUNTS ARE DERIVED FROM
!            TIME AVERAGED PRECIPITATION RATES FROM *CUM* SCHEME.
!            AN EMPIRICAL SCALING BASED ON CLOUD DATA FROM GATE
!            IS USED TO CONVERT THEM TO CLOUD AMOUNTS.
!            BASE AND TOP LEVELS ARE ALSO PASSED.
!            THE CONVECTIVE CLOUD COVER IS RESTRICTED TO A MAXIMUM OF
!            80%.
!                WHEN CC EXISTS IN A LAYER THE RELATIVE HUMIDITY OF THE
!            ENVIRONMENT IS ADJUSTED ASSUMING THAT THE AIR IN
!            THE CLOUDY PART IS SATURATED.THIS ADJUSTED RELATIVE
!            HUMIDITY IS USED IN THE CALCULATION OF LAYER CLOUD AMOUNTS.

!        (2) HIGH CLOUD(CH).WHEN STRONG DEEP CONVECTION EXISTS (CC>40%
!            AND CC TOP ABOVE 400MB)THEN HIGH (ANVIL CIRRUS) CLOUD
!            COVER IS A LINEAR FUNCTION OF CC.OTHERWISE CH IS COMPUTED
!            AS A FUNCTION OF RELATIVE HUMIDITY.

!        (3) MIDDLE CLOUD(CM).AMOUNTS OF MIDDLE LEVEL CLOUD ARE
!            COMPUTED FROM A FUNCTION OF RELATIVE HUMIDITY AND
!            VERTICAL VELLCITY.

!        (4) LOW CLOUD(CL).THREE PARAMETERS ARE USED FOR THE
!            CALCULATION OF LOW CLOUD AMMOUNTS.
!            (A) STABILITY.THE VERTICAL GRADIENT OF POTENTIAL
!                TEMPERATURE IS USED TO PREDICT SUBTROPICAL COASTAL
!                STRATUS/SRATOCUMULUS,EXTRATROPICAL ANTICYCLONIC STRATUS
!                AND SUMMERTIME ARCTIC STRATUS.CLOUD COVER IS ALSO
!                DEPENDENT ON THE RELATIVE HUMIDITY AT THE BASE OF THE
!                INVERSION.
!            (B) RELATIVE HUMIDITY AND VERTICAL VELLCITY ARE USED TO
!                PREDICT FRONTAL STRATUS ASSOCIATED WITH RISING AIR.

!**   INTERFACE.
!     ----------
!              *CLOUD* IS CALLED FROM *CALLPAR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KBASECM*      CONVECTIVE CLOUD BASE
!    *KTOPCM*       CONVECTIVE CLOUD TOP

!    INPUT PARAMETERS (REAL):

!    *PQM1*         SPECIFIC HUMIDITY AT T-1                     KG/KG
!    *PQS*          SATURATION SPECIFIC HUMIDITY                 KG/KG
!    *PTM1*         TEMPERATURE AT T-1                             K
!    *PAPM1*        PRESSURE AT FULL LEVELS AT T-1                PA    [#]
!    *PVERVEL*      VERTICAL VELOCITY                            PA/S  
!    *PARPRCM*      CONVECTIVE PRECIPITATION                      MM

!    OUTPUT PARAMETERS (REAL):

!    *PCLC*         CLOUD COVER OF INDIVIDUAL LAYER
!    *PCT*          TOTAL CLOUD COVER
!    *PQIWP*        ICE WATER CONTENT                             KG/KG
!    *PQLWP*        LIQUID WATER CONTENT                          KG/KG
!    *PCC*          TOTAL CONVECTIVE CLOUD COVER                        [#]
!    *PCH*          CLOUD COVER AT HIGH LEVELS                          [#]
!    *PCL*          CLOUD COVER AT LOW LEVELS                           [#]
!    *PCM*          CLOUD COVER AT MEDIUM LEVELS                        [#]


!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     JULIA M. SLINGO  E.C.M.W.F.    85/01/10

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  E.C.M.W.F.    89/07/14       ADAPTATION TO I.F.S.
!     J.-J. MORCRETTE  E.C.M.W.F.    91/02/09
!       - TO TEST MIDDLE CLOUD FOR SUBSIDENCE
!     J.-J. MORCRETTE  E.C.M.W.F.    91/03/15
!       - TO ALLOW STRATIFORM CLOUDS IN ANY NUMBER OF LAYERS
!       - TO ASSIGN DIFFERENT L.W.C. TO STRATIFORM AND CONVECTIVE CLOUDS
!       - TO COMPUTE TOTAL CLOUDINESS ASSUMING MAXIMUM-RANDOM OVERLAP
!     92-09-17 : Update to Cy44       J.-J. MORCRETTE
!     94-09-29 : separate LWP and IWP  J.-J. MORCRETTE
!     96-06-18 : simplifications for TL/AD versions J.F. MAHFOUF
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R        ,RD       ,RCPD     ,RLVTT    ,
     &            RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOECLD   , ONLY : CETA     ,RANVA    ,RANVB    ,RANVH    ,
     &            RCCA     ,RCCB     ,RCCC     ,RCFCT    ,RCLWMR   ,
     &            RCSCAL   ,RETAHB   ,RETAMB   ,RLOIA    ,RLOIB    ,
     &            RLOIC    ,RLOID    ,RLONIA   ,RLONIB   ,RRHH     ,
     &            RRHL     ,RGAMMAS  ,REPSCR   ,REPSEC   ,LOMEGA
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      INTEGER KBASECM(KLON),KTOPCM(KLON)

      REAL PAPM1(KLON,KLEV)   , PARPRCM(KLON)
     &  ,  PQM1(KLON,KLEV)
     &  ,  PQS(KLON,KLEV)     , PTM1(KLON,KLEV)  , PVERVEL(KLON,KLEV)

      REAL PCLC(KLON,KLEV)    , PCT(KLON)        
     &  ,  PQIWP(KLON,KLEV)   , PQLWP(KLON,KLEV) , PCC(KLON)
     &  ,  PCH(KLON)          , PCL(KLON)        , PCM(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      INTEGER INVB(KLON)

      LOGICAL LLCC(KLON), LLHH(KLON), LLLL(KLON), LLMM(KLON)
     &  ,     LLO1(KLON), LLO2(KLON), LLO3(KLON)

      REAL ZCC(KLON)
     &  ,  ZDTHMIN(KLON) , ZFICE(KLON)
     &  ,  ZRH(KLON,KLEV), ZTHETA(KLON,KLEV),ZWCRIT(KLEV)
     &  ,  ZANVC(KLON)

!     ------------------------------------------------------------------
#include "fcttre.h"
!     ------------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES
!                 -----------------------


!     ------------------------------------------------------------------

!*         1.1    COMPUTE RELATIVE HUMIDITY WITHOUT VERTICAL SMOOTING
!                 ---------------------------------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZRH(JL,JK)=PQM1(JL,JK)/PQS(JL,JK)
          ZRH(JL,JK)=MIN(1.,MAX(0.,ZRH(JL,JK)))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         1.2    COMPUTE ETA AT FULL LEVELS
!                 --------------------------


      DO JK=1,KLEV
        LLM     =CETA(JK).GT.RETAHB.AND.CETA(JK).LE.RETAMB
        ZFACTW = MAX( 0.0 , MIN (1.0
     &   , (CETA(JK)-RETAHB)/(RETAMB-RETAHB)  )  )
        IF (LLM     .AND..NOT.LOMEGA) ZFACTW=0.
        ZWCRIT(JK)=ZFACTW*RLONIA
      ENDDO

!     ------------------------------------------------------------------

!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PCLC(JL,JK)=0.0
          PQIWP(JL,JK)=0.0
          PQLWP(JL,JK)=0.0
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZCC(JL)=0.0
        PCT(JL)=0.0
        ZDTHMIN(JL)=0.0
        INVB(JL)=1
        LLCC(JL)=.FALSE.
        LLHH(JL)=.FALSE.
        LLLL(JL)=.FALSE.
        LLMM(JL)=.FALSE.
      ENDDO

!     ------------------------------------------------------------------

!*         1.4    CALCULATE POTENTIAL TEMPERATURES
!                 --------------------------------


      ILEV2=KLEV/2
      ZRDCPD=RD/RCPD
      DO JK=KLEV,ILEV2,-1
        DO JL=KIDIA,KFDIA
          ZTHETA(JL,JK)=PTM1(JL,JK)*(1.0E5/PAPM1(JL,JK))**ZRDCPD
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------


      DO JL=KIDIA,KFDIA
        IF(PARPRCM(JL).GT.0.) THEN
          ZCC(JL)= RCCA * LOG(MAX(REPSCR ,PARPRCM(JL)*RCSCAL))-RCCB
          ZCC(JL)= MIN(RCCC ,MAX(0.0,ZCC(JL)))
        ENDIF
        ZCANV=RANVA*(ZCC(JL)-RANVB)
        IANV=KTOPCM(JL)
        IF(ZCC(JL).GE.RANVH.AND.CETA(KTOPCM(JL)).LE.RETAHB) THEN
          PCLC(JL,IANV)= MAX(ZCC(JL)*RCFCT,ZCANV)
        ELSE
          PCLC(JL,IANV)=       ZCC(JL)*RCFCT
        ENDIF
        PQLWP(JL,IANV)=RGAMMAS*PQS(JL,IANV)*PCLC(JL,IANV)
        ZRH(JL,IANV)=ZRH(JL,IANV)-PCLC(JL,IANV)
      ENDDO

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZZRH=ZRH(JL,JK)-ZCC(JL)*RCFCT
          ZQLAY=RCLWMR       *ZCC(JL)*RCFCT
          IF(JK.GT.KTOPCM(JL).AND.JK.LE.KBASECM(JL)) THEN
            ZRH  (JL,JK)=ZZRH
            PCLC (JL,JK)=ZCC(JL)*RCFCT
            PQLWP(JL,JK)=ZQLAY
          ENDIF
          ZRH(JL,JK)=MIN(1.,MAX(0.,ZRH(JL,JK)))
        ENDDO
      ENDDO

!*         2.2    CHECK FOR PRESENCE OF LOW-LEVEL INVERSION
!                 -----------------------------------------

      ILEV2P1=ILEV2+1
      DO JK=KLEV-3,ILEV2P1,-1
        DO JL=KIDIA,KFDIA
          ZDTHDP=(ZTHETA(JL,JK)-ZTHETA(JL,JK-1))* RLOIA /(PAPM1(JL,JK)
     &     -PAPM1(JL,JK-1))
          IF(ZDTHDP.LT.ZDTHMIN(JL)) THEN
            ZDTHMIN(JL)=ZDTHDP
            INVB   (JL)=JK
          ENDIF
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!*        3. COMPUTE LAYER CLOUD AMOUNTS
!            ---------------------------



      DO JK=2,KLEV-1

        ZCRH = MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*
     &   (RETAMB-CETA(JK))/(RETAMB-RETAHB)),RRHH)

        DO JL=KIDIA,KFDIA
          ZQLAY=RGAMMAS*PQS(JL,JK)
          Z1S = (ZRH(JL,JK)-ZCRH)/(1.-ZCRH)
          IF (Z1S.LT.0.) THEN
            Z1S = 0.
          ENDIF
          ZCLOUD=Z1S*Z1S 

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

          IF(CETA(JK).GT.RETAHB)THEN
            IF(PVERVEL(JL,JK).GE.0.0)THEN
              ZCLOUD=0.0
            ELSEIF(PVERVEL(JL,JK).GE.ZWCRIT(JK))THEN
              ZCLOUD=ZCLOUD*PVERVEL(JL,JK)* RLONIB
            ENDIF
          ENDIF
          PCLC(JL,JK) =PCLC(JL,JK)+ZCLOUD
          PQLWP(JL,JK)=PQLWP(JL,JK)+ZCLOUD*ZQLAY
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3.5 COMPUTE LOW CLOUD ASSOCIATED WITH INVERSIONS
!            --------------------------------------------



      IF (.NOT.LPHYLIN) THEN
        DO JL=KIDIA,KFDIA
          ZCLL1= RLOIB * ZDTHMIN(JL) + RLOIC
          ZCLL1=MIN(1.0,MAX(0.0,ZCLL1))
          IB=INVB(JL)
          ZQLAY=RGAMMAS*PQS(JL,IB)
          ZRHB=ZRH(JL,IB)
          ZCRH=MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*(RETAMB-CETA(IB))/
     &     (RETAMB-RETAHB)),RRHH)
          IF(ZCLL1.GT.0.0.AND.ZRHB.LT.ZCRH)THEN
            ZCLL=ZCLL1*(1.-(ZCRH-ZRHB)*RLOID)
          ELSE
            ZCLL=ZCLL1   
          ENDIF
          ZCLL=MIN(1.0,MAX(0.0,ZCLL))
          LLLL(JL)=ZCLL.GT.PCLC(JL,IB)
          IF(LLLL(JL)) THEN
            PCLC(JL,IB) = ZCLL
            PQLWP(JL,IB)= ZCLL*ZQLAY
          ENDIF
        ENDDO

        DO JK=KLEV,ILEV2P1,-1
          DO JL=KIDIA,KFDIA
            IF (LLLL(JL).AND.JK.GT.INVB(JL)) THEN
              PCLC(JL,JK)=0.0
              PQLWP(JL,JK)=0.0
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------


      DO JL=KIDIA,KFDIA
        PCLC(JL,1)=MIN(1.0,MAX(0.0,PCLC(JL,1)))
        PCC(JL)=ZCC(JL)*RCFCT
        PCT(JL)=1.0-PCLC(JL,1)
        PCH(JL)=1.0-PCLC(JL,1)
        IF(CETA(KTOPCM(JL)).LE.RETAHB.AND.CETA(KBASECM(JL)).GT.RETAHB)
     &   THEN
          PCM(JL)=1.-PCC(JL)
        ELSE
          PCM(JL)=1.
        ENDIF
        IF(CETA(KTOPCM(JL)).LE.RETAMB.AND.CETA(KBASECM(JL)).GT.RETAMB)
     &   THEN
          PCL(JL)=1.-PCC(JL)
        ELSE
          PCL(JL)=1.
        ENDIF
        IF (LPHYLIN) THEN
          ZOEALFA = 0.5*(TANH(RLPAL1*(PTM1(JL,1)-RLPTRC))+1.)
          ZFICE(JL)=1.-ZOEALFA
        ELSE
          ZFICE(JL)=1.-FOEALFA(PTM1(JL,1))
        ENDIF
        PQIWP(JL, 1)=PQLWP(JL, 1)*ZFICE(JL)
        PQLWP(JL, 1)=PQLWP(JL, 1)*(1.-ZFICE(JL))
      ENDDO

      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          PCLC(JL,JK)=MIN(1.0,MAX(0.0,PCLC(JL,JK)))
          PCT(JL)=PCT(JL)*(1.0-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))
     &     /(1.0-MIN(PCLC(JL,JK-1),1.-REPSEC))
          IF(CETA(JK).LE.RETAHB)THEN
            PCH(JL)=PCH(JL)*(1.0-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))
     &       /(1.0-MIN(PCLC(JL,JK-1),1.-REPSEC))
          ELSEIF(CETA(JK).LE.RETAMB)THEN
            PCM(JL)=PCM(JL)*(1.0-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))
     &       /(1.0-MIN(PCLC(JL,JK-1),1.-REPSEC))
          ELSE
            PCL(JL)=PCL(JL)*(1.0-MAX(PCLC(JL,JK),PCLC(JL,JK-1)))
     &       /(1.0-MIN(PCLC(JL,JK-1),1.-REPSEC))
          ENDIF
          IF (LPHYLIN) THEN
            ZOEALFA = 0.5*(TANH(RLPAL1*(PTM1(JL,JK)-RLPTRC))+1.)
            ZFICE(JL)=1.-ZOEALFA
          ELSE
            ZFICE(JL)=1.-FOEALFA(PTM1(JL,JK))
          ENDIF   
          PQIWP(JL,JK)=PQLWP(JL,JK)*ZFICE(JL)
          PQLWP(JL,JK)=PQLWP(JL,JK)*(1.-ZFICE(JL))
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PCT(JL)=1.-PCT(JL)
        PCH(JL)=1.-PCH(JL)
        PCM(JL)=1.-PCM(JL)
        PCL(JL)=1.-PCL(JL)
      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CLOUD
