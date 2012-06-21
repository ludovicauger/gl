      SUBROUTINE CLOUDAD ( KIDIA    , KFDIA , KLON   , KTDIA  , KLEV
     &                 ,   KBASECM  , KTOPCM
     &                 ,   PQM15    , PQS5  , PTM15  , PARPRCM5  
     &                 ,   PVERVEL5 
     &                 ,   PCLC5    , PCT5  , PQIWP5 , PQLWP5 
     &                 ,   PQM1     , PQS   , PTM1   , PARPRCM 
     &                 ,   PVERVEL
     &                 ,   PCLC     , PCT   , PQIWP  , PQLWP )
!C
!**** *CLOUDAD*  -  COMPUTES CLOUD COVER AND LIQUID WATER PATH
!                   (Adjoint)

!     PURPOSE.
!     --------

!             THIS ROUTINE COMPUTES CLOUD AMOUNTS REQUIRED BY THE
!     RADIATION SCHEME FOR COMPUTATION OF THE FLUXES. 

!     CLOUDS ARE ESTIMATED FROM RELATIVE HUMIDITY AND  
!     CONVECTIVE RAINFALL


!**   INTERFACE.
!     ----------
!              *CLOUDAD* IS CALLED FROM *CALLPARAD*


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

      REAL PQM15(KLON,KLEV)   , PQS5(KLON,KLEV)     , PTM15(KLON,
     &  KLEV),   
     &     PARPRCM5(KLON)     , PVERVEL5(KLON,KLEV)

      REAL PCLC5(KLON,KLEV)   , PCT5(KLON)       
     &  ,  PQIWP5(KLON,KLEV)  , PQLWP5(KLON,KLEV)  

      REAL PQM1(KLON,KLEV)    , PQS(KLON,KLEV)      , PTM1(KLON,
     &  KLEV),   
     &     PARPRCM(KLON)      , PVERVEL(KLON,KLEV)

      REAL PCLC(KLON,KLEV)    , PCT(KLON)         
     &  ,  PQIWP(KLON,KLEV)   , PQLWP(KLON,KLEV)  

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZFICE5(KLON) ,  ZRH5(KLON,KLEV) , ZCC5(KLON)
      REAL ZFICE(KLON)  ,  ZRH(KLON,KLEV)  , ZCC (KLON)
      REAL ZWCRIT(KLON)


!*             EXTRA LOCAL ARRAYS FOR TRAJECTORY.
!              ----------------------------------

      REAL ZQLAY55(KLON,KLEV)    ,  ZCLOUD55(KLON,KLEV)
      REAL ZCLOUD55A(KLON,KLEV)  
      REAL Z1ST55 (KLON,KLEV)    ,  Z2ST55  (KLON,KLEV)
      REAL ZCT55  (KLON,KLEV)    ,  ZFICE55 (KLON,KLEV)
      REAL ZQLWP55(KLON,KLEV)    ,  Z1S55   (KLON,KLEV)
      REAL Z2S55  (KLON)
      REAL ZCLC55 (KLON)         ,  ZCANV55 (KLON)
      LOGICAL LLTEST1(KLON,KLEV) , LLTEST2(KLON,KLEV)
      LOGICAL LLTEST3(KLON,KLEV) , LLTEST4(KLON,KLEV)
      LOGICAL LLTEST5(KLON,KLEV) , LLTEST6(KLON)
      LOGICAL LLTEST7(KLON)      , LLTEST8(KLON,KLEV)
      LOGICAL LLTEST9(KLON,KLEV)
#include "fcttre.h"
      
      
      

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*         1.0    SET-UP CONSTANTS
!                 ----------------


!*
!-----------------------------------------------------------------------

!               ------  TRAJECTORY COMPUTATIONS  ------

!-----------------------------------------------------------------------

!*         1.1    COMPUTE RELATIVE HUMIDITY 
!                 -------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZRH5(JL,JK)=PQM15(JL,JK)/PQS5(JL,JK)
          LLTEST1(JL,JK) = ZRH5(JL,JK).LT.0.
          LLTEST2(JL,JK) = ZRH5(JL,JK).GT.1.
          IF (ZRH5(JL,JK).LT.0.) THEN
            ZRH5(JL,JK)=0.
          ELSEIF (ZRH5(JL,JK).GT.1.) THEN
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
!C
!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PCLC5 (JL,JK)=0.0
          PQIWP5(JL,JK)=0.0
          PQLWP5(JL,JK)=0.0
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZCC5   (JL)=0.0
        PCT5   (JL)=0.0
      ENDDO

!    ------------------------------------------------------------------

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------


      DO JL=KIDIA,KFDIA
        IF(PARPRCM5(JL).GT.0.) THEN
          IF (PARPRCM5(JL)*RCSCAL.GT.REPSCR) THEN
            Z2S5 = PARPRCM5(JL)*RCSCAL
          ELSE
            Z2S5 = REPSCR
          ENDIF
          Z2S55(JL) =  Z2S5    
          ZCC5(JL)= RCCA * LOG(Z2S5)-RCCB
          LLTEST6(JL) = ZCC5(JL).GT.RCCC
          LLTEST7(JL) = ZCC5(JL).LT.0.
          IF (ZCC5(JL).GT.RCCC) THEN
            ZCC5 (JL) = RCCC
          ELSEIF (ZCC5(JL).LT.0.) THEN
            ZCC5 (JL) = 0.
          ENDIF   
        ENDIF
        ZCANV5=RANVA*(ZCC5(JL)-RANVB)
        ZCANV55(JL) = ZCANV5
        IANV=KTOPCM(JL)
        IF(ZCC5(JL).GE.RANVH.AND.CETA(KTOPCM(JL)).LE.RETAHB) THEN
          IF (ZCC5(JL)*RCFCT.GT.ZCANV5) THEN
            PCLC5(JL,IANV) = ZCC5(JL)*RCFCT
          ELSE
            PCLC5(JL,IANV) = ZCANV5
          ENDIF   
        ELSE
          PCLC5(JL,IANV) = ZCC5(JL)*RCFCT
        ENDIF
        ZCLC55(JL) = PCLC5(JL,IANV)
        PQLWP5(JL,IANV)=RGAMMAS*PQS5(JL,IANV)*PCLC5(JL,IANV)
        ZRH5(JL,IANV)=ZRH5(JL,IANV)-PCLC5(JL,IANV)
      ENDDO

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZZRH5=ZRH5(JL,JK)-ZCC5(JL)*RCFCT
          ZQLAY5=RCLWMR       *ZCC5(JL)*RCFCT
          IF(JK.GT.KTOPCM(JL).AND.JK.LE.KBASECM(JL)) THEN
            ZRH5  (JL,JK)=ZZRH5
            PCLC5 (JL,JK)=ZCC5(JL)*RCFCT
            PQLWP5(JL,JK)=ZQLAY5
          ENDIF
          LLTEST8(JL,JK)=ZRH5(JL,JK).LT.0.
          LLTEST9(JL,JK)=ZRH5(JL,JK).GT.1.
          IF (ZRH5(JL,JK).LT.0.) THEN
            ZRH5(JL,JK)=0.
          ELSEIF (ZRH5(JL,JK).GT.1.) THEN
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
          ZQLAY5=RGAMMAS*PQS5(JL,JK)
          ZQLAY55(JL,JK) = ZQLAY5
          Z1S5 = (ZRH5(JL,JK)-ZCRH)/(1.-ZCRH)
          LLTEST3(JL,JK) = Z1S5.LT.0.
          IF (Z1S5.LT.0.) THEN
            Z1S5 = 0.
          ENDIF
          Z1S55(JL,JK) = Z1S5
          ZCLOUD5=Z1S5*Z1S5 
          ZCLOUD55A(JL,JK) = ZCLOUD5

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

          IF(CETA(JK).GT.RETAHB)THEN
            IF(PVERVEL5(JL,JK).GE.0.0)THEN
              ZCLOUD5=0.0
            ELSEIF(PVERVEL5(JL,JK).GE.ZWCRIT(JK))THEN
              ZCLOUD5=ZCLOUD5*PVERVEL5(JL,JK)* RLONIB
            ENDIF
          ENDIF

          ZCLOUD55(JL,JK) = ZCLOUD5      

          PCLC5(JL,JK) = PCLC5(JL,JK) + ZCLOUD5
          PQLWP5(JL,JK) = PQLWP5(JL,JK) + ZCLOUD5*ZQLAY5
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------


      DO JL=KIDIA,KFDIA
        LLTEST4(JL,1) = PCLC5(JL,1).LT.0.
        LLTEST5(JL,1) = PCLC5(JL,1).GT.1.
        IF (PCLC5(JL,1).LT.0.) THEN
          PCLC5(JL,1)=0.
        ELSEIF (PCLC5(JL,1).GT.1.) THEN
          PCLC5(JL,1)=1.
        ENDIF
        PCT5(JL)=1.0-PCLC5(JL,1)
        ZOEALFA5 = 0.5*(TANH(RLPAL1*(PTM15(JL,1)-RLPTRC))+1.)
        ZFICE5(JL)=1.-ZOEALFA5
        ZFICE55(JL,1) = ZFICE5(JL)
        PQIWP5(JL, 1) = PQLWP5(JL, 1)*ZFICE5(JL)
        ZQLWP55(JL, 1) = PQLWP5(JL, 1)
        PQLWP5(JL, 1) = PQLWP5(JL, 1)*(1.-ZFICE5(JL))
      ENDDO

      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          LLTEST4(JL,JK) = PCLC5(JL,JK).LT.0.
          LLTEST5(JL,JK) = PCLC5(JL,JK).GT.1.
          IF (PCLC5(JL,JK).LT.0.) THEN
            PCLC5(JL,JK)=0.
          ELSEIF (PCLC5(JL,JK).GT.1.) THEN
            PCLC5(JL,JK)=1.
          ENDIF
          ZZEPSEC=1.-REPSEC

          IF (PCLC5(JL,JK).GT.PCLC5(JL,JK-1)) THEN
            Z1ST5 = PCLC5(JL,JK)
          ELSE
            Z1ST5 = PCLC5(JL,JK-1)
          ENDIF
          Z1ST55(JL,JK) = Z1ST5
          IF (PCLC5(JL,JK-1).GT.ZZEPSEC) THEN
            Z2ST5 = ZZEPSEC
          ELSE
            Z2ST5 = PCLC5(JL,JK-1)
          ENDIF
          Z2ST55(JL,JK) = Z2ST5
          ZCT55(JL,JK) = PCT5(JL)
          PCT5(JL) = PCT5(JL)*(1.0-Z1ST5)/(1.0-Z2ST5)
          ZOEALFA5 = 0.5*(TANH(RLPAL1*(PTM15(JL,JK)-RLPTRC))+1.)
          ZFICE5(JL) = 1.-ZOEALFA5
          ZFICE55(JL,JK) = ZFICE5(JL)
          PQIWP5(JL,JK) = PQLWP5(JL,JK)*ZFICE5(JL)
          ZQLWP55(JL,JK) = PQLWP5(JL,JK)
          PQLWP5(JL,JK) = PQLWP5(JL,JK)*(1.-ZFICE5(JL))
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PCT5(JL) = 1.-PCT5(JL)
      ENDDO


!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*                          INITIALIZATIONS
!                          -----------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZRH(JL,JK) = 0.
        ENDDO
      ENDDO
      DO JL = KIDIA,KFDIA      
        ZFICE (JL) = 0.
        ZCC   (JL) = 0.
      ENDDO

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------


      DO JL=KIDIA,KFDIA
        PCT(JL)=   -PCT (JL)
      ENDDO

      DO JK=KLEV,2,-1
        DO JL=KIDIA,KFDIA

          ZOEALFA = 0.
          Z2ST    = 0.
          Z1ST    = 0.

          ZFICE (JL) = ZFICE (JL) - PQLWP (JL,JK)*ZQLWP55(JL,JK)
          PQLWP (JL,JK) = PQLWP (JL,JK)*(1.-ZFICE55(JL,JK))
          ZFICE (JL) = ZFICE (JL) + PQIWP (JL,JK)*ZQLWP55(JL,JK)
          PQLWP (JL,JK) = PQLWP (JL,JK) + PQIWP (JL,JK)*ZFICE55(JL,JK)
          PQIWP (JL,JK) = 0.
          ZOEALFA = ZOEALFA - ZFICE (JL)
          ZFICE (JL) = 0.
          PTM1(JL,JK) = PTM1(JL,JK) + 0.5*RLPAL1*ZOEALFA/
     &     COSH(RLPAL1*(PTM15(JL,JK)-RLPTRC))**2
          Z2ST = Z2ST + PCT(JL)*ZCT55(JL,JK)*
     &     (1.0-Z1ST55(JL,JK))/(1.0-Z2ST55(JL,JK))**2
          Z1ST = Z1ST - PCT(JL)*ZCT55(JL,JK)/(1.0-Z2ST55(JL,JK))
          PCT(JL)=PCT (JL)*(1.0-Z1ST55(JL,JK))/(1.0-Z2ST55(JL,JK))
          IF (PCLC5(JL,JK-1).LE.ZZEPSEC) THEN
            PCLC (JL,JK-1) = PCLC (JL,JK-1) + Z2ST
          ENDIF
          IF (PCLC5(JL,JK).GT.PCLC5(JL,JK-1)) THEN
            PCLC (JL,JK) = PCLC (JL,JK) + Z1ST
          ELSE
            PCLC (JL,JK-1) = PCLC (JL,JK-1) + Z1ST
          ENDIF
          IF (LLTEST4(JL,JK)) THEN
            PCLC (JL,JK)=0.
          ELSEIF (LLTEST5(JL,JK)) THEN
            PCLC (JL,JK)=0.
          ENDIF
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA

        ZOEALFA = 0.

        ZFICE (JL) = ZFICE (JL) - PQLWP (JL,1)*ZQLWP55(JL,1)
        PQLWP (JL,1) = PQLWP (JL,1)*(1.-ZFICE55(JL,1))
        ZFICE (JL) = ZFICE (JL) + PQIWP (JL,1)*ZQLWP55(JL,1)
        PQLWP (JL,1) = PQLWP (JL,1) + PQIWP (JL,1)*ZFICE55(JL,1)
        PQIWP (JL,1) = 0.
        ZOEALFA = ZOEALFA - ZFICE (JL)
        ZFICE (JL) = 0.
        PTM1(JL,1) = PTM1(JL,1) + 0.5*RLPAL1*ZOEALFA/
     &   COSH(RLPAL1*(PTM15(JL,1)-RLPTRC))**2
        PCLC(JL,1) = PCLC(JL,1) - PCT(JL)
        PCT(JL) = 0.
        IF (LLTEST4(JL,1)) THEN
          PCLC(JL,1)=0.
        ELSEIF (LLTEST5(JL,1)) THEN
          PCLC(JL,1)=0.
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*        3. COMPUTE LAYER CLOUD AMOUNTS
!            ---------------------------

      DO JK=KLEV-1,2,-1

        ZCRH = MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*
     &   (RETAMB-CETA(JK))/(RETAMB-RETAHB)),RRHH)

        DO JL=KIDIA,KFDIA

          ZQLAY   = 0.
          ZCLOUD  = 0.
          Z1S     = 0.

          ZQLAY = ZQLAY + PQLWP (JL,JK)*ZCLOUD55(JL,JK)
          ZCLOUD = ZCLOUD + PQLWP (JL,JK)*ZQLAY55(JL,JK)
          ZCLOUD = ZCLOUD + PCLC (JL,JK)

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

          IF(CETA(JK).GT.RETAHB)THEN
            IF(PVERVEL5(JL,JK).GE.0.0)THEN
              ZCLOUD = 0.0
            ELSEIF(PVERVEL5(JL,JK).GE.ZWCRIT(JK))THEN
              PVERVEL (JL,JK) = PVERVEL (JL,JK) +
     &         ZCLOUD55A(JL,JK)*ZCLOUD*RLONIB
              ZCLOUD = ZCLOUD*PVERVEL5(JL,JK)*RLONIB
            ENDIF
          ENDIF

          Z1S = Z1S + ZCLOUD*2.*Z1S55(JL,JK)
          IF (LLTEST3(JL,JK)) THEN
            Z1S  = 0.
          ENDIF
          ZRH (JL,JK) = ZRH (JL,JK) + Z1S/(1.-ZCRH)
          PQS (JL,JK) = PQS (JL,JK) + ZQLAY*RGAMMAS
        ENDDO
      ENDDO

!    ------------------------------------------------------------------

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

      DO JK=KLEV,1,-1
        DO JL=KIDIA,KFDIA

          ZQLAY   = 0.
          ZZRH    = 0.

          IF (LLTEST8(JL,JK)) THEN
            ZRH (JL,JK)=0.
          ELSEIF (LLTEST9(JL,JK)) THEN
            ZRH (JL,JK)=0.
          ENDIF
          IF(JK.GT.KTOPCM(JL).AND.JK.LE.KBASECM(JL)) THEN
            ZQLAY = ZQLAY +  PQLWP (JL,JK)
            PQLWP (JL,JK) = 0.
            ZCC (JL) = ZCC (JL) + PCLC  (JL,JK)*RCFCT
            PCLC  (JL,JK)=0.
            ZZRH = ZZRH + ZRH   (JL,JK)
            ZRH   (JL,JK)=0.
          ENDIF
          ZCC (JL) = ZCC (JL) + RCLWMR*ZQLAY*RCFCT
          ZCC (JL) = ZCC (JL) - ZZRH*RCFCT
          ZRH (JL,JK) = ZRH (JL,JK) + ZZRH
        ENDDO
      ENDDO


!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------


      DO JL=KIDIA,KFDIA

        ZCANV   = 0.
        Z2S     = 0.

        IANV=KTOPCM(JL)
        PCLC (JL,IANV) = PCLC (JL,IANV) - ZRH (JL,IANV)
        PQS (JL,IANV) = PQS (JL,IANV) + RGAMMAS*PQLWP (JL,IANV)*
     &   ZCLC55(JL)
        PCLC (JL,IANV) = PCLC (JL,IANV) + RGAMMAS*PQLWP (JL,IANV)*
     &   PQS5(JL,IANV)
        PQLWP (JL,IANV) = 0.
        IF(ZCC5(JL).GE.RANVH.AND.CETA(KTOPCM(JL)).LE.RETAHB) THEN
          IF (ZCC5(JL)*RCFCT.GT.ZCANV55(JL)) THEN
            ZCC (JL) = ZCC (JL) + PCLC (JL,IANV)*RCFCT
            PCLC(JL,IANV) = 0.
          ELSE
            ZCANV = ZCANV + PCLC (JL,IANV)
            PCLC(JL,IANV) = 0.
          ENDIF   
        ELSE
          ZCC (JL) = ZCC (JL) + PCLC (JL,IANV)*RCFCT
          PCLC(JL,IANV) = 0.
        ENDIF
        ZCC (JL) = ZCC (JL) + RANVA*ZCANV
        IF(PARPRCM5(JL).GT.0.) THEN
          IF (LLTEST6(JL)) THEN
            ZCC  (JL) = 0.
          ELSEIF (LLTEST7(JL)) THEN
            ZCC  (JL) = 0.
          ENDIF   
          Z2S = Z2S + RCCA *ZCC (JL)/Z2S55(JL)
          ZCC (JL) = 0.
          IF (PARPRCM5(JL)*RCSCAL.GT.REPSCR) THEN
            PARPRCM (JL) = PARPRCM (JL) + Z2S*RCSCAL
          ENDIF     
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PCLC  (JL,JK)=0.0
          PQIWP (JL,JK)=0.0
          PQLWP (JL,JK)=0.0
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZCC    (JL)=0.0
        PCT    (JL)=0.0
      ENDDO


!     ------------------------------------------------------------------

!*         1.2    COMPUTE RELATIVE HUMIDITY 
!                 -------------------------

      DO JK=KLEV,1,-1
        DO JL=KIDIA,KFDIA
          IF (LLTEST1(JL,JK)) THEN
            ZRH (JL,JK)=0.
          ELSEIF (LLTEST2(JL,JK)) THEN
            ZRH (JL,JK)=0.
          ENDIF
          PQM1(JL,JK) = PQM1(JL,JK) + ZRH(JL,JK)/PQS5(JL,JK)
          PQS(JL,JK) = PQS(JL,JK) - ZRH(JL,JK)*PQM15(JL,JK)/PQS5(JL,
     &     JK)**2
          ZRH(JL,JK) = 0.
        ENDDO
      ENDDO
      RETURN
      END SUBROUTINE CLOUDAD
