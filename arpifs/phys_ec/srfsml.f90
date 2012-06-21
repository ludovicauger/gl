      SUBROUTINE SRFSML(
     &  KIDIA,KFDIA,KLON,
     &  PTMST,
     &  PCVSNOW,PVGRAT,PWLMX,
     &  PTS,PTD,PSN,PWL,PWS,
     &  PROS,PMELT,
     &  LDLAND)

!**** *SRFSML* -  COMPUTES CHANGES DUE TO SNOW MELTING.

!     P.VITERBO      E.C.M.W.F.     16/01/89
!     P.VITERBO      E.C.M.W.F.     16/03/93

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE CHANGES IN SURFACE AND DEEP
!     TEMPERATURE, SNOW DEPTH, SKIN RESERVOIR CONTENT, SURFACE SOIL
!     MOISTURE AND RUN-OFF DUE TO SNOW MELTING.

!**   INTERFACE.
!     ----------

!          *SRFSML* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PCVSNOW*    FRACTION OF THE VEGETATION COVERED BY SNOW
!    *PVGRAT*     VEGETATION RATIO
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CAPACITY                M


!     INPUT/OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PTS*        TEMPERATURE OF THE SURFACE LAYER               K
!    *PTD*        TEMPERATURE OF THE DEEP LAYER                  K
!    *PWL*        SKIN RESERVOIR WATER CONTENT                   M
!    *PWS*        SURFACE LAYER SOIL MOISTURE                    M
!    *PSN*        SNOW (EQUIVALENT WATER DEPTH)                  M

!     INPUT/OUTPUT PARAMETERS:

!    *PROS*       RUN-OFF FOR THE SURFACE LAYER                  M
!    *PMELT*      WATER FLUX CORRESPONDING TO SURFACE SNOW MELT M/S


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : R        ,RLMLT    ,RTT
      USE YOETHF   , ONLY : RHOH2O
      USE YOESOIL  , ONLY : RRCSOIL  ,RWB      ,RCWPSIS  ,RWCONS   ,
     &            RWSAT    ,RWCAP    ,RGH2O    ,RTF1     ,RTF2     ,
     &            RTF3     ,RTF4     ,RDAT     ,RDAW
      USE YOEVEG   , ONLY : RVINTER


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      REAL PCVSNOW(KLON)  ,PVGRAT(KLON)   ,PWLMX(KLON)
      REAL PTS(KLON)      ,PTD(KLON)      ,PSN(KLON)      ,
     &     PWL(KLON)      ,PWS(KLON)
      REAL PROS(KLON)     ,PMELT(KLON)
      LOGICAL LDLAND(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

      REAL ZSNNEG(KLON)
      REAL ZCVSO(KLON) ,     ZSNMEL(KLON),       ZTSE(KLON)
      REAL ZRCGS(KLON)
      LOGICAL LLMELT(KLON)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

      ZD1=RDAT(1)
      ZD2=RDAT(2)
      ZDSAT=-(RWB*RWCONS*RCWPSIS/(RWSAT/RDAW(1)))
      ZWSAT=RWSAT
      ZSNOWI=1./ZD1
      ZGH2O=RGH2O
      ZGICE=0.5*ZGH2O
      ZVINTER=RVINTER

!*    SECURITY PARAMETERS
!     -------- ----------

      ZEPSCVS=1.E-20


!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZTMST=PTMST

      ZCONS9=ZD1/(RLMLT*RHOH2O)
      ZCONS10=1./ZCONS9
      ZCONS11=ZD1/ZD2

!     ------------------------------------------------------------------

!*         2.     SNOW MELT AND CORRECTIONS (INCLUDING RUN OFF).
!                 ---- ---- --- ----------- ---------- --- -----


!*          2.1 NEGATIVE VALUES CORRECTION TO SNOW DEPTH.

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZSNNEG(JL)=MIN(PSN(JL),0.)
          PSN(JL)=PSN(JL)-ZSNNEG(JL)
        ELSE
          ZSNNEG(JL)=0.
        ENDIF
      ENDDO

!*          2.2 EQUILIBRIUM TEMPERATURE AND SNOW DEPTH CHANGES.


      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          LLMELT(JL)=PTS(JL).GT.RTT.AND.PSN(JL).GT.0.

!     THERMAL PROPERTIES OF NON-SNOW COVERED PART OF THE SOIL

          ZRCGS(JL)=RRCSOIL
          ZWA=PVGRAT(JL)*RWCAP/RDAW(1)

!     NOTE: ZDFDT STANDS FOR D/DT OF THE FUNCTION F(T) IN THE
!           ROUTINE SRFENE

          IF(PTS(JL).LT.RTF1.AND.PTS(JL).GT.RTF2) THEN
            ZDFDT=-0.5*RTF4*COS(RTF4*(PTS(JL)-RTF3))
          ELSE
            ZDFDT=0.
          ENDIF 
          ZRCGS(JL)=ZRCGS(JL)-RLMLT*RHOH2O*ZWA*ZDFDT

!     COMPUTE SNOW COVER BEFORE MELTING

          ZCVSCOR=PVGRAT(JL)*PCVSNOW(JL)+(1.-PVGRAT(JL))
          ZCVSO(JL)=MIN(PSN(JL)*ZSNOWI,1.)*ZCVSCOR
        ELSE
          LLMELT(JL)=.FALSE.
          ZRCGS(JL)=RRCSOIL
          ZCVSO(JL)=0.
        ENDIF
      ENDDO

      DO JL=KIDIA,KFDIA
        ZSNMEL(JL)=0.
        IF (LDLAND(JL).AND.LLMELT(JL)) THEN

!     COMPUTE EQUILIBRIUM TEMPERATURE

          ZTSE(JL)=PTS(JL)+ZCVSO(JL)*
     &             (PTD(JL)-PTS(JL)+(PTS(JL)-RTT)*ZGICE/ZRCGS(JL))

!     COMPUTE SNOW MELTING

          IF (ZTSE(JL).GT.RTT) THEN
            ZSNMEL(JL)=MIN(PSN(JL),
     &                  ZRCGS(JL)*ZCONS9*ZCVSO(JL)*(ZTSE(JL)-RTT))
            PSN(JL)=PSN(JL)-ZSNMEL(JL)
          ENDIF
        ENDIF
      ENDDO

!*          2.3 TEMPERATURE CHANGES.

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZTS=PTS(JL)
          ZTD=PTD(JL)
          ZCVRC=ZCVSO(JL)*ZGICE+(1.-ZCVSO(JL))*ZRCGS(JL)
          IF (LLMELT(JL)) THEN
            IF(ZTSE(JL).GT.RTT) THEN
              ZCVSCOR=PVGRAT(JL)*PCVSNOW(JL)+(1.-PVGRAT(JL))
              ZCVSN=MIN(PSN(JL)*ZSNOWI,1.)*ZCVSCOR
              ZDCVS=ZCVSO(JL)-ZCVSN
              ZCVRC=ZCVSN*ZGICE+(1.-ZCVSN)*ZRCGS(JL)
              PTS(JL)=((ZCVSN*ZGICE+ZDCVS*ZRCGS(JL))*RTT+
     &              (1.-ZCVSO(JL))*ZRCGS(JL)*ZTSE(JL))/ZCVRC
              PTD(JL)=PTD(JL)+ZCONS11*ZCVSN*(RTT-PTD(JL))
            ELSE
              PTS(JL)=(ZCVSO(JL)*ZGICE*RTT+
     &                 (1.-ZCVSO(JL))*ZRCGS(JL)*PTS(JL))/ZCVRC
              ZDTD=ZGICE/ZRCGS(JL)*(ZTS-RTT)
              PTD(JL)=PTD(JL)+ZCONS11*ZCVSO(JL)*ZDTD
            ENDIF
          ELSE
            PTS(JL)=PTS(JL)-ZSNNEG(JL)*ZCONS10/ZRCGS(JL)
          ENDIF
        ENDIF
      ENDDO

!*          2.4 SOIL MOISTURE CHANGES.

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          IF(LLMELT(JL)) THEN

!          ALLOW FOR SOME WATER TO REMAIN ON THE GROUND OR ON THE LEAVES

            PWL(JL)=PWL(JL)+ZVINTER*ZSNMEL(JL)
            ZSNMLT=(1.-ZVINTER)*ZSNMEL(JL)+MAX(0.,PWL(JL)-PWLMX(JL))
            PWL(JL)=MIN(PWLMX(JL),PWL(JL))

!          ACCOUNT FOR SURFACE RUNOFF DUE TO LIMITATION OF INFILTRATION

            ZINFMAX=(ZDSAT*(ZWSAT-PWS(JL))/
     &              (0.5*RDAW(1)**2)+RWCONS)*ZTMST
            ZROG=MAX(0.,ZSNMLT-MAX(0.,ZINFMAX))

            PROS(JL)=PROS(JL)+ZROG
            PWS(JL)=PWS(JL)+ZSNMLT-ZROG
          ELSE
            PWS(JL)=PWS(JL)+ZSNNEG(JL)
          ENDIF
        ENDIF
        PMELT(JL)=(ZSNNEG(JL)+ZSNMEL(JL))/PTMST
      ENDDO

      RETURN
      END SUBROUTINE SRFSML
