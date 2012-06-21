      SUBROUTINE COND
     &          ( KIDIA , KFDIA , KLON,  KTDIA, KLEV,  LDZERO
     &          , PTSPHY
     &          , PTM1  , PQM1,   PAPHP1, PAPP1 
     &          , PTENT,  PTENQ
     &          , PFHPSL, PFHPSN, PFPLSL, PFPLSN                      )

!**** *COND* - COMPUTES LARGE-SCALE WATER PHASE CHANGES.


!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE TWO
!     PROGNOSTIC VARIABLES T AND Q DUE TO THE WATER PHASE CHANGES:
!     CONDENSATION (ASSUMED TO BE TOTAL FOR ANY SUPERSATURATION) AS SNOW
!     OR LIQUID WATER DEPENDING ON TEMPERATURE, EVAPORATION OF FALLING
!     PRECIPITATIONS IN UNSATURATED LAYERS AND MELTING OF
!     THE FALLING SNOW. THE WHOLE COMPUTATION IS AN INSTANTANEOUS
!     ADAPTATION PROCESS ON THE T+1 VALUES. RAIN AND SNOWFALL SURFACE
!     FLUXES, LATER TO BE USED FOR SOIL PROCESS ARE STORED.

!**   INTERFACE.
!     ----------

!          *COND* IS CALLED FROM *CALLPAR*.
!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!     T AND Q AT T+1 AND P ON LEVEL BOUNDARIES AT T+1 FROM WHICH THE P
!     FOR THE PROGNOSTIC LEVELS (NECESSARY FOR THE SATURATION MIXING
!     RATIO COMPUTATIONS) HAVE BEEN COMPUTED ASSUMING A 0.5/0.5 LINEAR
!     INTERPOLATION. IT RETURNS ITS OUTPUT TO THE SAME SPACE: TENDENCIES
!     OF T AND Q AND PRECIPITATION FLUXES FOR RAIN AND SNOW.

!     METHOD.
!     -------

!          THE ATMOSPHERIC COLUMN IS SCANNED FROM TOP TO BOTTOM
!     OBVIOUSLY. THE POSSIBLE MELTING OF INCOMING SNOW IN THE LAYER
!     IS ENVISAGED FIRST (NO ACTION IN THE UPMOST LAYER) AND OCCURS
!     AS SOON AS THE TEMPERATURE IS LARGER THAN 2 CELSIUS. THE
!     MELTING IS LIMITED BY THE SNOW AMOUNT EVIDENTLY AND THE
!     INDUCED COOLING WHICH SHOULD MAINTAIN THE TEMPERATURE ABOVE
!     THE 2 CELSIUS THRESHOLD BUT IRRESPECTIVELY OF ANY SATURATION
!     CRITERIA AT THIS STAGE.
!         THEN WITH REFERENCE TO THE NEW TEMPERATURE
!     AFTER MELTING A TEST OF THE
!     RELATIVE HUMIDITY IS FIRST PERFORMED. IF THERE IS SUPERSATURATION
!     TEMPERATURE AND RELATIVE HUMIDITY ARE MODIFIED TO BRING THE LAYER
!     BACK TO A STATE OF QUASI EXACT SATURATION (ESTIMATED FROM A FIRST
!     ORDER *TAYLOR DEVELOPMENT OF QS(T) FROM THE INITIAL TEMPERATURE).
!     THE AMOUNT OF PRECIPITATIONS OBTAINED IS ASSIGNED TO THE SNOW OR
!     RAIN FLUX DEPENDING ON THE LOCAL TEMPERATURE RELATIVE TO THE
!     FREEZING POINT OF WATER. IF THERE IS UNDERSATURATION THE
!     REMAINING PRECIPITATION (SNOW + RAIN) EVAPORATES
!     ACROSS THE LAYER:THE RATE IS SUCH AS TO EFFECTIVELY MOISTEN THE
!     SUB CLOUD-LAYERS.
!          AT THE END THE SURFACE VALUES FOR RAIN AND SNOW FALL ARE
!     PREPARED.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!     INPUT PARAMETERS (LOGICAL)

!    *LDZERO*       TRUE IF NO UPDATING OF TENDENCIES

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                      S
!    *PTM1*         TEMPERATURE (T-1)                              K
!    *PQM1*         SPECIFIC HUMIDITY (T-1)                      KG/KG
!    *PAPHP1*         PROVISIONAL PRESSURE ON HALF LEVELS         PA
!    *PAPP1*          PROVISIONAL PRESSURE ON FULL LEVELS         PA

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                          K/S
!    *PTENQ*        MOISTURE TENDENCY                            KG/(KG S)

!    OUTPUT PARAMETERS (REAL):

!    *PFHPSL*       ENTHALPY FLUX DUE TO LARGE SCALE RAIN         J/(M2*S)
!    *PFHPSN*       ENTHALPY FLUX DUE TO LARGE SCALE SNOW         J/(M2*S)
!    *PFPLSL*       LARGE SCALE RAIN FLUX                        KG/(M2*S)
!    *PFPLSN*       LARGE SCALE SNOW FLUX                        KG/(M2*S)

!     EXTERNALS.
!     ----------

!          *CUADJTQ*   ADJUST T AND Q DUE TO CONDENSATION

!     REFERENCE.
!     ----------

!          SEE LARGE SCALE PHASE CHANGES' PART OF THE MODEL'S
!     DOCUMENTATION FOR DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     MODIFICATIONS
!     -------------
!        92-09-17 : Update to Cy44      J.-J. MORCRETTE
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,R        ,RCPD     ,RCPV     ,
     &            RLVTT    ,RLSTT    ,RLMLT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOECND   , ONLY : REPFLM
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1   ,RLPEVAP

      IMPLICIT LOGICAL (L)



      LOGICAL LL, LLFLAG(KLON)

      REAL PTM1(KLON,KLEV),            PQM1(KLON,KLEV)
     &  ,  PTENT(KLON,KLEV),           PTENQ(KLON,KLEV)
     &  ,  PAPHP1(KLON,KLEV+1),        PAPP1(KLON,KLEV)

      REAL PFHPSL(KLON,KLEV+1),        PFHPSN(KLON,KLEV+1)
      REAL PFPLSL(KLON,KLEV+1),        PFPLSN(KLON,KLEV+1)

      REAL ZRFL(KLON),                 ZSFL(KLON),
     &     ZTP1(KLON),                 ZQP1(KLON),
     &     ZLVDCP(KLON),               ZLSDCP(KLON),
     &     ZDP(KLON),                  ZDR(KLON),
     &     ZQS(KLON),                  ZLFDCP(KLON),
     &     ZRFLN(KLON),                ZSFLN(KLON),
     &     ZFLN(KLON),                 
     &     ZDTDT(KLON),                ZDQDT(KLON)
      REAL ZPP(KLON)     , ZQOLD(KLON)
      REAL ZTT(KLON,KLEV), ZQQ(KLON,KLEV)

#include "fcttre.h"
!     ------------------------------------------------------------------

!*    Computational constants
!     -----------------------

      ZTMST=PTSPHY
      ZCONS1 =RCPV-RCPD
      ZCONS2 =1./(ZTMST*RG)
      ZMELTP2=RTT+2.

!     Fraction of rainfall evaporation in subsaturated layers
!     -------------------------------------------------------

      IF (LPHYLIN) THEN
        ZCEVAP=RLPEVAP
      ELSE
        ZCEVAP=0.95
      ENDIF      


!     ------------------------------------------------------------------

!*         2.     TOP BOUNDARY CONDITION AND START OF VERTICAL LOOP.
!                 --- -------- --------- --- ----- -- -------- -----


!*         2.1     SET TO ZERO PRECIPITATION FLUXES AT THE TOP.

      DO JL=KIDIA,KFDIA
        ZRFL(JL)=0.
        ZSFL(JL)=0.
        PFPLSL(JL,1)=0.
        PFPLSN(JL,1)=0.
      ENDDO

!*         2.2     VERTICAL LOOP.


      DO JK=1,KLEV

!     ------------------------------------------------------------------

!*         3.     COMPUTATION OF THE CONDENSATION RATES.
!                 ----------- -- --- ------------ ------


!*         3.1     T AND Q PROVISIONAL VALUES AT T+1 AND EFFECTIVES L/CP
!*                 FOR VAPORIZATION AND SUBLIMATION.

        DO JL=KIDIA,KFDIA
          ZDP(JL)=PAPHP1(JL,JK+1)-PAPHP1(JL,JK)
          ZTP1(JL)=PTM1(JL,JK)+ZTMST*PTENT(JL,JK)
          ZQP1(JL)=PQM1(JL,JK)+ZTMST*PTENQ(JL,JK)
          ZZZ=1./(RCPD+ZCONS1*ZQP1(JL))
          ZLFDCP(JL)=RLMLT*ZZZ
          ZLVDCP(JL)=RLVTT*ZZZ
          ZLSDCP(JL)=RLSTT*ZZZ
          ZPP(JL)=PAPP1(JL,JK)
          ZTT(JL,JK)=ZTP1(JL)
          ZQQ(JL,JK)=ZQP1(JL)
          ZQOLD(JL)=ZQP1(JL)
          LLFLAG(JL)=.TRUE.
        ENDDO

!*         3.2    MELTING OF INCOMING SNOW


        DO JL=KIDIA,KFDIA
          IF (ZSFL(JL).NE.0.) THEN
            ZCONS=ZCONS2*ZDP(JL)/ZLFDCP(JL)
            ZSNMLT=MIN(ZSFL(JL),ZCONS*MAX(0.,(ZTP1(JL)-ZMELTP2)))
            ZRFLN(JL)=ZRFL(JL)+ZSNMLT
            ZSFLN(JL)=ZSFL(JL)-ZSNMLT
            ZTP1(JL)=ZTP1(JL)-ZSNMLT/ZCONS
          ELSE   
            ZRFLN(JL)=ZRFL(JL)
            ZSFLN(JL)=ZSFL(JL)
          ENDIF   
        ENDDO

!*              3.3    NEW PRECIPITATION FLUXES AFTER CONDENSATION
!*                     AND TOTAL FLUXES


        IK=JK
        ICALL=0
        IF (LPHYLIN) THEN
          CALL CUADJTQS ( KIDIA, KFDIA, KLON, KTDIA, KLEV, IK
     &     , ZPP  , ZTT  , ZQQ , LLFLAG, ICALL  )
        ELSE
          CALL CUADJTQ  ( KIDIA, KFDIA, KLON, KTDIA, KLEV, IK
     &     , ZPP  , ZTT  , ZQQ , LLFLAG, ICALL  )
        ENDIF


        DO JL=KIDIA,KFDIA
          ZDR(JL)=ZCONS2*ZDP(JL)*(ZQOLD(JL)-ZQQ(JL,JK))
          IF (LPHYLIN) THEN
            ZALFAW=0.5*(1.+TANH(RLPAL1*(ZTP1(JL)-RLPTRC)))
          ELSE
            ZALFAW=FOEALFA(ZTP1(JL))
          ENDIF      
          ZRN=    ZALFAW *MAX(0.,ZDR(JL))
          ZSN=(1.-ZALFAW)*MAX(0.,ZDR(JL))

!          NEW PRECIPITATION FLUXES

          ZRFLN(JL)=ZRFLN(JL)+ZRN
          ZSFLN(JL)=ZSFLN(JL)+ZSN

!          TOTAL FLUXES

          ZFLN(JL)=ZRFLN(JL)+ZSFLN(JL)

        ENDDO

!*         3.4     AT TOP LAYER OR IF THERE ARE NO PRECIPITATION AVOID
!*                 EVAPORATION COMPUTATION


!     ------------------------------------------------------------------

!*         4.     COMPUTATION OF EVAPORATION
!*                ----------- -- -----------


        DO JL=KIDIA,KFDIA
          IF (JK.GT.1.AND.ZFLN(JL).NE.0.) THEN
            ZFLN(JL)=MAX(0.,ZFLN(JL)+MIN(0.,ZDR(JL)*ZCEVAP))
            Z4S=MAX(ZRFLN(JL)+ZSFLN(JL),REPFLM)
            ZRFLN(JL)=ZRFLN(JL)*ZFLN(JL)/Z4S
            ZSFLN(JL)=ZSFLN(JL)*ZFLN(JL)/Z4S
          ENDIF   
        ENDDO

!     ------------------------------------------------------------------

!*         6.     INCREMENTATION OF T AND Q TENDENCIES AND FLUXES' SWAP.
!                 -------------- -- - --- - ---------- --- ------- -----



!*         6.2     MODIFICATION OF THE T AND Q TENDENCIES.

        DO JL=KIDIA,KFDIA
          IF(.NOT.LDZERO) THEN
            ZDQDT(JL)=-((ZRFLN(JL)-ZRFL(JL))+(ZSFLN(JL)-ZSFL(JL)))
     &       *(RG/ZDP(JL))
            PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT(JL)
            ZDTDT(JL)=(ZLVDCP(JL)*(ZRFLN(JL)-ZRFL(JL))+ZLSDCP(JL)
     &       *(ZSFLN(JL)-ZSFL(JL)))*(RG/ZDP(JL))
            PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT(JL)
          ENDIF   
          PFPLSL(JL,JK+1)=ZRFLN(JL)
          PFPLSN(JL,JK+1)=ZSFLN(JL)
        ENDDO

!*         6.4     SWAP OF THE FLUXES AND END OF THE VERTICAL LOOP.

        DO JL=KIDIA,KFDIA
          ZRFL(JL)=ZRFLN(JL)
          ZSFL(JL)=ZSFLN(JL)
        ENDDO


      ENDDO


!     ------------------------------------------------------------------

!*         7.     ENTHALPY FLUXES DUE TO PRECIPITATION
!                 ------------------------------------


      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PFHPSL(JL,JK)=-PFPLSL(JL,JK)*RLVTT
          PFHPSN(JL,JK)=-PFPLSN(JL,JK)*RLSTT
        ENDDO
      ENDDO

!     ------------------------------------------------------------------



      RETURN
      END SUBROUTINE COND
