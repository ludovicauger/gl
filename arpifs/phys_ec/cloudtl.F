#ifdef VPP
@FORTRAN OPT(E)
#endif
      SUBROUTINE CLOUDTL ( KIDIA    , KFDIA , KLON   , KTDIA  , KLEV
     &                 ,   KBASECM  , KTOPCM
     &                 ,   PQM15    , PQS5  , PTM15  , PARPRCM5 
     &                 ,   PVERVEL5
     &                 ,   PCLC5    , PCT5  , PQIWP5 , PQLWP5 
     &                 ,   PQM1     , PQS   , PTM1   , PARPRCM 
     &                 ,   PVERVEL
     &                 ,   PCLC     , PCT   , PQIWP  , PQLWP )

!**** *CLOUDTL*  -  COMPUTES CLOUD COVER AND LIQUID WATER PATH
!                   (Tangent linear)

!     PURPOSE.
!     --------

!             THIS ROUTINE COMPUTES CLOUD AMOUNTS REQUIRED BY THE
!     RADIATION SCHEME FOR COMPUTATION OF THE FLUXES. 

!     CLOUDS ARE ESTIMATED FROM RELATIVE HUMIDITY AND  
!     CONVECTIVE RAINFALL


!**   INTERFACE.
!     ----------
!              *CLOUDTL* IS CALLED FROM *CALLPARTL*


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

!    *PQM15*        SPECIFIC HUMIDITY AT T-1                  (Trajectory)
!    *PQS5*         SATURATION SPECIFIC HUMIDITY              (Trajectory)
!    *PTM15*        TEMPERATURE AT T-1                        (Trajectory)
!    *PARPRCM5*     CONVECTIVE PRECIPITATION                  (Trajectory) 
!    *PVERVEL5*     VERTICAL VELOCITY                         (Trajectory)
!    *PQM1*         SPECIFIC HUMIDITY AT T-1                     KG/KG
!    *PQS*          SATURATION SPECIFIC HUMIDITY                 KG/KG
!    *PTM1*         TEMPERATURE AT T-1                             K
!    *PARPRCM*      CONVECTIVE PRECIPITATION                      MM
!    *PVERVEL*      VERTICAL VELOCITY                             PA

!    OUTPUT PARAMETERS (REAL):

!    *PCLC5*        CLOUD COVER OF INDIVIDUAL LAYER           (Trajectory)
!    *PCT5*         TOTAL CLOUD COVER                         (Trajectory)
!    *PQIWP5*       ICE WATER CONTENT                         (Trajectory)   
!    *PQLWP5*       LIQUID WATER CONTENT                      (Trajectory)   
!    *PCLC*         CLOUD COVER OF INDIVIDUAL LAYER
!    *PCT*          TOTAL CLOUD COVER
!    *PQIWP*        ICE WATER CONTENT                             KG/KG
!    *PQLWP*        LIQUID WATER CONTENT                          KG/KG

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
!     J.F. MAHFOUF                E.C.M.W.F.    96/05/17

!     MODIFICATIONS.
!     --------------
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R        ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOECLD   , ONLY : CETA     ,RANVA    ,RANVB    ,RANVH    ,
     &            RCCA     ,RCCB     ,RCCC     ,RCFCT    ,RCLWMR   ,
     &            RCSCAL   ,RETAHB   ,RETAMB   ,RLONIA   ,RLONIB   ,
     &            RRHH     ,RRHL     ,RGAMMAS  ,REPSCR   ,REPSEC   ,
     &            LOMEGA
      USE YOEPHLI  , ONLY : RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      INTEGER KBASECM(KLON),KTOPCM(KLON)

      REAL PQM15(KLON,KLEV)   , PQS5(KLON,KLEV)    , PTM15(KLON,
     &  KLEV),   
     &     PARPRCM5(KLON)     , PVERVEL5(KLON,KLEV)

      REAL PCLC5(KLON,KLEV)   , PCT5(KLON)        
     &  ,  PQIWP5(KLON,KLEV)  , PQLWP5(KLON,KLEV)  

      REAL PQM1(KLON,KLEV)    , PQS(KLON,KLEV)     , PTM1(KLON,KLEV),   
     &     PARPRCM(KLON)      , PVERVEL(KLON,KLEV)

      REAL PCLC(KLON,KLEV)    , PCT(KLON)         
     &  ,  PQIWP(KLON,KLEV)   , PQLWP(KLON,KLEV)  

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZFICE5(KLON) ,  ZRH5(KLON,KLEV) , ZCC5(KLON)
      REAL ZFICE(KLON)  ,  ZRH(KLON,KLEV)  , ZCC (KLON)
      REAL ZWCRIT(KLEV)

!     ------------------------------------------------------------------
#include "fcttre.h"
!     ------------------------------------------------------------------

!*         1.0    SET-UP CONSTANTS
!                 ----------------


!     ------------------------------------------------------------------

!*         1.1    COMPUTE RELATIVE HUMIDITY 
!                 -------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZRH(JL,JK)=(PQM1(JL,JK)*PQS5(JL,JK) - PQM15(JL,JK)*PQS(JL,
     &     JK))/
     &     PQS5(JL,JK)**2
          ZRH5(JL,JK)=PQM15(JL,JK)/PQS5(JL,JK)
          IF (ZRH5(JL,JK).LT.0.) THEN
            ZRH (JL,JK)=0.
            ZRH5(JL,JK)=0.
          ELSEIF (ZRH5(JL,JK).GT.1.) THEN
            ZRH (JL,JK)=0.
            ZRH5(JL,JK)=1.
          ENDIF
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
          PCLC  (JL,JK)=0.0
          PQIWP (JL,JK)=0.0
          PQLWP (JL,JK)=0.0
          PCLC5 (JL,JK)=0.0
          PQIWP5(JL,JK)=0.0
          PQLWP5(JL,JK)=0.0
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZCC    (JL)=0.0
        ZCC5   (JL)=0.0
        PCT    (JL)=0.0
        PCT5   (JL)=0.0
      ENDDO

!    ------------------------------------------------------------------

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------


      DO JL=KIDIA,KFDIA
        IF(PARPRCM5(JL).GT.0.) THEN
          IF (PARPRCM5(JL)*RCSCAL.GT.REPSCR) THEN
            Z2S  = PARPRCM (JL)*RCSCAL
            Z2S5 = PARPRCM5(JL)*RCSCAL
          ELSE
            Z2S  = 0.0
            Z2S5 = REPSCR
          ENDIF     
          ZCC (JL)= RCCA * Z2S/Z2S5
          ZCC5(JL)= RCCA * LOG(Z2S5)-RCCB
          IF (ZCC5(JL).GT.RCCC) THEN
            ZCC  (JL) = 0.
            ZCC5 (JL) = RCCC
          ELSEIF (ZCC5(JL).LT.0.) THEN
            ZCC  (JL) = 0.
            ZCC5 (JL) = 0.
          ENDIF   
        ENDIF
        ZCANV =RANVA* ZCC (JL)
        ZCANV5=RANVA*(ZCC5(JL)-RANVB)
        IANV=KTOPCM(JL)
        IF(ZCC5(JL).GE.RANVH.AND.CETA(KTOPCM(JL)).LE.RETAHB) THEN
          IF (ZCC5(JL)*RCFCT.GT.ZCANV5) THEN
            PCLC (JL,IANV) = ZCC (JL)*RCFCT
            PCLC5(JL,IANV) = ZCC5(JL)*RCFCT
          ELSE
            PCLC (JL,IANV) = ZCANV
            PCLC5(JL,IANV) = ZCANV5
          ENDIF   
        ELSE
          PCLC (JL,IANV) = ZCC (JL)*RCFCT
          PCLC5(JL,IANV )= ZCC5(JL)*RCFCT
        ENDIF
        PQLWP (JL,IANV)=RGAMMAS*PQS (JL,IANV)*PCLC5(JL,IANV) +
     &   RGAMMAS*PQS5(JL,IANV)*PCLC (JL,IANV)
        PQLWP5(JL,IANV)=RGAMMAS*PQS5(JL,IANV)*PCLC5(JL,IANV)
        ZRH (JL,IANV)=ZRH (JL,IANV)-PCLC (JL,IANV)
        ZRH5(JL,IANV)=ZRH5(JL,IANV)-PCLC5(JL,IANV)
      ENDDO

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZZRH =ZRH (JL,JK)-ZCC (JL)*RCFCT
          ZZRH5=ZRH5(JL,JK)-ZCC5(JL)*RCFCT
          ZQLAY =RCLWMR       *ZCC (JL)*RCFCT
          ZQLAY5=RCLWMR       *ZCC5(JL)*RCFCT
          IF(JK.GT.KTOPCM(JL).AND.JK.LE.KBASECM(JL)) THEN
            ZRH   (JL,JK)=ZZRH
            ZRH5  (JL,JK)=ZZRH5
            PCLC  (JL,JK)=ZCC (JL)*RCFCT
            PCLC5 (JL,JK)=ZCC5(JL)*RCFCT
            PQLWP (JL,JK)=ZQLAY
            PQLWP5(JL,JK)=ZQLAY5
          ENDIF
          IF (ZRH5(JL,JK).LT.0.) THEN
            ZRH (JL,JK)=0.
            ZRH5(JL,JK)=0.
          ELSEIF (ZRH5(JL,JK).GT.1.) THEN
            ZRH (JL,JK)=0.
            ZRH5(JL,JK)=1.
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
          ZQLAY =RGAMMAS*PQS (JL,JK)
          ZQLAY5=RGAMMAS*PQS5(JL,JK)
          Z1S =   ZRH (JL,JK)      /(1.-ZCRH)
          Z1S5 = (ZRH5(JL,JK)-ZCRH)/(1.-ZCRH)
          IF (Z1S5.LT.0.) THEN
            Z1S  = 0.
            Z1S5 = 0.
          ENDIF
          ZCLOUD =2.*Z1S*Z1S5 
          ZCLOUD5=Z1S5*Z1S5 

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

          IF(CETA(JK).GT.RETAHB)THEN
            IF(PVERVEL5(JL,JK).GE.0.0)THEN
              ZCLOUD =0.0
              ZCLOUD5=0.0
            ELSEIF(PVERVEL5(JL,JK).GE.ZWCRIT(JK))THEN
              ZCLOUD =ZCLOUD *PVERVEL5(JL,JK)* RLONIB +
     &         ZCLOUD5*PVERVEL (JL,JK)* RLONIB
              ZCLOUD5=ZCLOUD5*PVERVEL5(JL,JK)* RLONIB
            ENDIF
          ENDIF

          PCLC (JL,JK) = PCLC (JL,JK) + ZCLOUD
          PCLC5(JL,JK) = PCLC5(JL,JK) + ZCLOUD5
          PQLWP (JL,JK) = PQLWP (JL,JK) + ZCLOUD5*ZQLAY + ZCLOUD*ZQLAY5
          PQLWP5(JL,JK) = PQLWP5(JL,JK) + ZCLOUD5*ZQLAY5
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------


      DO JL=KIDIA,KFDIA
        IF (PCLC5(JL,1).LT.0.) THEN
          PCLC (JL,1)=0.
          PCLC5(JL,1)=0.
        ELSEIF (PCLC5(JL,1).GT.1.) THEN
          PCLC (JL,1)=0.
          PCLC5(JL,1)=1.
        ENDIF
        PCT (JL)=   -PCLC (JL,1)
        PCT5(JL)=1.0-PCLC5(JL,1)
        ZOEALFA  = 0.5*RLPAL1*PTM1(JL,1)/
     &   COSH(RLPAL1*(PTM1(JL,1)-RLPTRC))**2
        ZOEALFA5 = 0.5*(TANH(RLPAL1*(PTM15(JL,1)-RLPTRC))+1.)
        ZFICE (JL)=  -ZOEALFA
        ZFICE5(JL)=1.-ZOEALFA5
        PQIWP (JL, 1)=PQLWP5(JL, 1)*ZFICE(JL) + PQLWP(JL, 1)*ZFICE5(JL)
        PQIWP5(JL, 1)=PQLWP5(JL, 1)*ZFICE5(JL)
        PQLWP (JL, 1)=PQLWP (JL, 1)*(1.-ZFICE5(JL)) - 
     &   PQLWP5(JL, 1)*    ZFICE (JL)
        PQLWP5(JL, 1)=PQLWP5(JL, 1)*(1.-ZFICE5(JL))
      ENDDO

      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          IF (PCLC5(JL,JK).LT.0.) THEN
            PCLC (JL,JK)=0.
            PCLC5(JL,JK)=0.
          ELSEIF (PCLC5(JL,JK).GT.1.) THEN
            PCLC (JL,JK)=0.
            PCLC5(JL,JK)=1.
          ENDIF
          ZZEPSEC=1.-REPSEC

          IF (PCLC5(JL,JK).GT.PCLC5(JL,JK-1)) THEN
            Z1ST  = PCLC (JL,JK)
            Z1ST5 = PCLC5(JL,JK)
          ELSE
            Z1ST  = PCLC (JL,JK-1)
            Z1ST5 = PCLC5(JL,JK-1)
          ENDIF
          IF (PCLC5(JL,JK-1).GT.ZZEPSEC) THEN
            Z2ST  = 0.
            Z2ST5 = ZZEPSEC
          ELSE
            Z2ST  = PCLC (JL,JK-1)
            Z2ST5 = PCLC5(JL,JK-1)
          ENDIF
          PCT(JL)=PCT (JL)*(1.0-Z1ST5)/(1.0-Z2ST5) -
     &     PCT5(JL)*Z1ST/(1.0-Z2ST5) +
     &     PCT5(JL)*Z2ST*(1.0-Z1ST5)/(1.0-Z2ST5)**2
          PCT5(JL)=PCT5(JL)*(1.0-Z1ST5)/(1.0-Z2ST5)
          ZOEALFA  = 0.5*RLPAL1*PTM1(JL,JK)/
     &     COSH(RLPAL1*(PTM15(JL,JK)-RLPTRC))**2
          ZOEALFA5 = 0.5*(TANH(RLPAL1*(PTM15(JL,JK)-RLPTRC))+1.)
          ZFICE (JL)=  -ZOEALFA
          ZFICE5(JL)=1.-ZOEALFA5
          PQIWP (JL,JK)=PQLWP5(JL,JK)*ZFICE (JL) + PQLWP(JL,JK)*
     &     ZFICE5(JL)
          PQIWP5(JL,JK)=PQLWP5(JL,JK)*ZFICE5(JL)
          PQLWP (JL,JK)=PQLWP (JL,JK)*(1.-ZFICE5(JL)) - 
     &     PQLWP5(JL,JK)*    ZFICE (JL)
          PQLWP5(JL,JK)=PQLWP5(JL,JK)*(1.-ZFICE5(JL))
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PCT(JL)=   -PCT (JL)
        PCT5(JL)=1.-PCT5(JL)
      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CLOUDTL
