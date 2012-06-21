      SUBROUTINE VDFTSKTL(KIDIA,KFDIA,KLON
     &           ,LDLAND ,PTMST
     &           ,PCVS5  ,PSSRFL5,PSLRFL5,PEMIS  ,PTSKM1M5,PCFH5
     &           ,PCSAT5 ,PQS5   ,PCAIR5 ,PQM15  ,PCFQ5  ,PDQS5
     &           ,PTSM1M5,PCPTS5
     &           ,PAS5   ,PAQ5   ,PBS5   ,PBQ5
     &           ,PTDIF5 ,PQDIF5 ,PTSK5  ,PQSP15 ,PCPTSP15
     &           ,PCVS   ,PSSRFL ,PSLRFL ,        PTSKM1M,PCFH
     &           ,PCSAT  ,PQS    ,PCAIR  ,PQM1   ,PCFQ   ,PDQS
     &           ,PTSM1M ,PCPTS
     &           ,PAS    ,PAQ    ,PBS    ,PBQ
     &           ,PTDIF  ,PQDIF  ,PTSK   ,PQSP1  ,PCPTSP1)
!     ------------------------------------------------------------------

!**   *VDFTSKTL* - SOLVES THE INSTANTANEOUS SKIN TEMPERATURE BALANCE
!                   (Tangent linear)

!     J.F. MAHFOUF and P. VITERBO          E.C.M.W.F.    26/11/96


!     DERIVED FROM VDFTSK BY
!     P. VITERBO       E.C.M.W.F.         15-11-96


!     PURPOSE
!     -------

!     SOLVES THE SKIN TEMPERATURE EQUATION.

!     INTERFACE
!     ---------

!     *VDFTSKTL* IS CALLED BY *VDFDIFHTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (LOGICAL):

!     *LDLAND*       LAND-SEA MASK


!     INPUT PARAMETERS (REAL):

!     *PCVS5*         SNOW COVER FRACTION                    (Trajectory)
!     *PSSRFL5*       NET SOLAR RADIATION AT THE SURFACE     (Trajectory)
!     *PSLRFL5*       NET THERMAL RADIATION AT THE SURFACE   (Trajectory)
!     *PEMIS*         MODEL SURFACE LONGWAVE EMISSIVITY      (Trajectory)
!     *PTSKM1M5*      SKIN TEMPERATURE AT T-1                (Trajectory)
!     *PCFH5*         PROP. TO EXCH. COEFF. FOR HEAT (C-STAR IN DOC.)
!                     (SURFACE LAYER ONLY)                   (Trajectory)
!     *PCFQ5*         IDEM FOR MOISTURE (SURFACE LAYER ONLY) (Trajectory)
!     *PCSAT5*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION            (Trajectory)
!     *PQS5*          SATURATION Q AT SURFACE                (Trajectory)
!     *PCAIR5*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                                                            (Trajectory)
!     *PQM15*         SPECIFIC HUMIDITY    AT T-1
!                     (SURFACE LAYER ONLY)                   (Trajectory)
!     *PDQS5*         D/DT (PQS)                             (Trajectory)
!     *PTSM1M5*       TOP SOIL LAYER TEMPERATURE             (Trajectory)
!     *PCPTS5*        DRY STATIC ENRGY AT SURFACE            (Trajectory)
!     *PAS5*          COEFFICIENT IN SNLEV=PAS*SSK+PBS       (Trajectory)
!     *PBS5*          COEFFICIENT IN SNLEV=PAS*SSK+PBS       (Trajectory)
!     *PAQ5*          COEFFICIENT IN QNLEV=PAQ*QSK+PBQ       (Trajectory)
!     *PBQ5*          COEFFICIENT IN QNLEV=PAQ*QSK+PBQ       (Trajectory)


!     *PTMST*        PHYSICS TIME STEP
!     *PCVS*         SNOW COVER FRACTION
!     *PSSRFL*       NET SOLAR RADIATION AT THE SURFACE
!     *PSLRFL*       NET THERMAL RADIATION AT THE SURFACE
!     *PEMIS*        MODEL SURFACE LONGWAVE EMISSIVITY
!     *PTSKM1M*      SKIN TEMPERATURE AT T-1
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT (C-STAR IN DOC.)
!                     (SURFACE LAYER ONLY)
!     *PCFQ*         IDEM FOR MOISTURE (SURFACE LAYER ONLY)
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PQS*          SATURATION Q AT SURFACE
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!     *PQM1*         SPECIFIC HUMIDITY    AT T-1
!                     (SURFACE LAYER ONLY)
!     *PDQS*         D/DT (PQS)
!     *PTSM1M*       TOP SOIL LAYER TEMPERATURE
!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PAS*          COEFFICIENT IN SNLEV=PAS*SSK+PBS
!     *PBS*          COEFFICIENT IN SNLEV=PAS*SSK+PBS
!     *PAQ*          COEFFICIENT IN QNLEV=PAQ*QSK+PBQ
!     *PBQ*          COEFFICIENT IN QNLEV=PAQ*QSK+PBQ

!     OUTPUT PARAMETERS (REAL):

!     *PTDIF5*        S-DOUBLE-TILDE DEVIDED BY ALFA
!                     (SURFACE LAYER ONLY)                  (Trajectory)
!     *PQDIF5*        Q-DOUBLE-TILDE DEVIDED BY ALFA
!                     (SURFACE LAYER ONLY)                  (Trajectory)
!     *PTSK5*         SKIN TEMPERATURE AT T+1               (Trajectory)
!     *PCPTSP15*      DRY STATIC ENERGY AT SURFACE AT T+1   (Trajectory)
!     *PQSP15*        SATURATION Q AT SURFACE AT T+1        (Trajectory)

!     *PTDIF*        S-DOUBLE-TILDE DEVIDED BY ALFA
!                     (SURFACE LAYER ONLY)
!     *PQDIF*        Q-DOUBLE-TILDE DEVIDED BY ALFA
!                     (SURFACE LAYER ONLY)
!     *PTSK*         SKIN TEMPERATURE AT T+1
!     *PCPTSP1*      DRY STATIC ENERGY AT SURFACE AT T+1
!     *PQSP1*        SATURATION Q AT SURFACE AT T+1


!     METHOD
!     ------

!     THE LINEARIZED EQUATION FOR THE SKIN TEMPERATURE (3.68) IS SOLVED.
!     SEE SECTION 3.8 OF THE DOCUMENTATION.



!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS  ,RLAMSK   ,LELWDD
      USE YOMCST   , ONLY : RG       ,RSIGMA   ,RCPD     ,RLVTT    ,
     &            RLSTT
      USE YOETHF   , ONLY : RVTMP2

      IMPLICIT LOGICAL (L)

      LOGICAL LDLAND(KLON)
      REAL    PCVS5(KLON)      ,PSSRFL5(KLON)   ,PSLRFL5(KLON)
     &       ,                  PTSKM1M5(KLON)  ,PCFH5 (KLON)
     &       ,PCSAT5 (KLON)    ,PQS5  (KLON)    ,PCAIR5 (KLON)
     &       ,PQM15(KLON)      ,PCFQ5(KLON)     ,PDQS5(KLON)
     &       ,PTSM1M5(KLON)    ,PCPTS5(KLON)    ,PAS5(KLON)
     &       ,PAQ5(KLON)       ,PBS5(KLON)      ,PBQ5(KLON)
     &       ,PTDIF5(KLON)     ,PQDIF5(KLON)    ,PTSK5(KLON)
     &       ,PQSP15(KLON)     ,PCPTSP15(KLON)
      REAL    PCVS(KLON)       ,PSSRFL(KLON)    ,PSLRFL(KLON)
     &       ,PEMIS(KLON)      ,PTSKM1M(KLON)   ,PCFH (KLON)
     &       ,PCSAT (KLON)     ,PQS  (KLON)     ,PCAIR (KLON)
     &       ,PQM1(KLON)       ,PCFQ(KLON)      ,PDQS(KLON)
     &       ,PTSM1M(KLON)     ,PCPTS(KLON)     ,PAS(KLON)
     &       ,PAQ(KLON)        ,PBS(KLON)       ,PBQ(KLON)
     &       ,PTDIF(KLON)      ,PQDIF(KLON)     ,PTSK(KLON)
     &       ,PQSP1(KLON)      ,PCPTSP1(KLON)


      ZTPFAC2=1./RVDIFTS
      ZTPFAC3=1-ZTPFAC2
      ZCONS16=1./(RG*PTMST*RVDIFTS)
      ZLARGE=1.E10
      ZCONS20=ZLARGE/RLAMSK

!*         1     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                BALANCE OVER LAND

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN

!        ONE OVER WEIGHTED AVERAGE OF 1./CLAMSK OVER SNOW FREE FRACTION
!        AND 0 OVER SNOW

          ZLAMSK = -ZLARGE*PCVS(JL)*(1.-ZCONS20)/
     &              (ZCONS20*(1.-PCVS5(JL))+PCVS5(JL))**2
          ZLAMSK5=ZLARGE/( (1.-PCVS5(JL))*ZCONS20+PCVS5(JL) )
          ZQ0 =PSSRFL(JL) +PSLRFL(JL)
          ZQ05=PSSRFL5(JL)+PSLRFL5(JL)
          IF (LELWDD) THEN
            ZDQ0 =12.*PEMIS(JL)*RSIGMA*PTSKM1M5(JL)**2*PTSKM1M(JL)
            ZDQ05= 4.*PEMIS(JL)*RSIGMA*PTSKM1M5(JL)**3
          ELSE
            ZDQ0 =4.*(PSLRFL (JL)*PTSKM1M5(JL)-
     &                PSLRFL5(JL)*PTSKM1M (JL))/PTSKM1M5(JL)**2
            ZDQ05=4.*(PSLRFL5(JL)/PTSKM1M5(JL))
          ENDIF
          ZALVS =RLSTT*PCVS(JL) -RLVTT*PCVS(JL)
          ZALVS5=RLSTT*PCVS5(JL)+RLVTT*(1.-PCVS5(JL))
          ZQS =PCSAT(JL)*PQS5(JL)+PCSAT5(JL)*PQS(JL)
     &        -PCAIR(JL)*PQM15(JL)+(1.-PCAIR5(JL))*PQM1(JL)
          ZQS5=PCSAT5(JL)*PQS5(JL)+(1.-PCAIR5(JL))*PQM15(JL)
          ZCP =RCPD*RVTMP2*ZQS
          ZCP5=RCPD*(1.+RVTMP2*ZQS5)
          ZCPAS =ZCONS16*(PAS(JL)*ZCP5+(PAS5(JL)-1.)*ZCP)
          ZCPAS5=ZCONS16*(PAS5(JL)-1.)*ZCP5
          ZQST1 =ZCONS16*((PCAIR(JL)*PAQ5(JL)+PCAIR5(JL)*PAQ(JL)
     &          -PCSAT(JL))*PDQS5(JL)+
     &          (PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*PDQS(JL))
          ZQST15=ZCONS16*(PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*PDQS5(JL)
          ZL =ZALVS -RCPD*RVTMP2*PTSKM1M(JL)
          ZL5=ZALVS5-RCPD*RVTMP2*PTSKM1M5(JL)
          ZHU1 =PCFH(JL)*ZCPAS5+PCFH5(JL)*ZCPAS+
     &          PCFQ(JL)*ZQST15*ZL5+PCFQ5(JL)*ZQST1*ZL5+
     &          PCFQ5(JL)*ZQST15*ZL+ZDQ0-ZLAMSK
          ZHU15=PCFH5(JL)*ZCPAS5+PCFQ5(JL)*ZQST15*ZL5+ZDQ05-ZLAMSK5
          ZFAC =ZCONS16*((PCAIR(JL)*PAQ5(JL)+PCAIR5(JL)*PAQ(JL)
     &         -PCSAT(JL))*(PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))+
     &         (PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*
     &         (PQS(JL)-PDQS(JL)*PTSKM1M5(JL)-PDQS5(JL)*PTSKM1M(JL))+
     &         PCAIR(JL)*PBQ5(JL)+PCAIR5(JL)*PBQ(JL))
          ZFAC5=ZCONS16*((PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*
     &         (PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))+PCAIR5(JL)*PBQ5(JL))
          ZHU2 =PCFH(JL)*ZCONS16*PBS5(JL)+PCFH5(JL)*ZCONS16*PBS(JL)+
     &         PCFQ(JL)*ZFAC5*ZL5+PCFQ5(JL)*ZFAC*ZL5+PCFQ5(JL)*ZFAC5*ZL+
     &         ZQ0-ZDQ0*PTSKM1M5(JL)-ZDQ05*PTSKM1M(JL)+
     &         ZLAMSK*PTSM1M5(JL)+ZLAMSK5*PTSM1M(JL)
          ZHU25=PCFH5(JL)*ZCONS16*PBS5(JL)+PCFQ5(JL)*ZFAC5*ZL5
     &         +ZQ05-ZDQ05*PTSKM1M5(JL)+ZLAMSK5*PTSM1M5(JL)

!        EXTRAPOLATED TO ALFA*DT

          ZTSK = (-ZHU2*ZHU15+ZHU25*ZHU1)/ZHU15**2
          ZTSK5=-ZHU25/ZHU15
          IF (ZTSK5-PTSKM1M5(JL) .GT. 10.) THEN
            ZTSK =PTSKM1M(JL)
            ZTSK5=PTSKM1M5(JL)+10.
          ENDIF
          ZCPTSP1 =RCPD*(ZTSK*(1.+RVTMP2*ZQS5)+ZTSK5*RVTMP2*ZQS)
          ZCPTSP15=RCPD*ZTSK5*(1.+RVTMP2*ZQS5)
          ZQSP1 =PQS(JL)+PDQS(JL)*(ZTSK5-PTSKM1M5(JL))+
     &          PDQS5(JL)*(ZTSK-PTSKM1M(JL))
          ZQSP15=PQS5(JL)+PDQS5(JL)*(ZTSK5-PTSKM1M5(JL))
          PTDIF(JL) =(PAS(JL)*ZCPTSP15+PAS5(JL)*ZCPTSP1+PBS(JL))*ZTPFAC2
          PTDIF5(JL)=(PAS5(JL)*ZCPTSP15+PBS5(JL))*ZTPFAC2
          PQDIF(JL) =(PAQ(JL)*ZQSP15  +PAQ5(JL)*ZQSP1  +PBQ(JL))*ZTPFAC2
          PQDIF5(JL)=(PAQ5(JL)*ZQSP15  +PBQ5(JL))*ZTPFAC2

!        AT T+1

          PTSK(JL)    =ZTPFAC2*ZTSK  +ZTPFAC3*PTSKM1M(JL)
          PTSK5(JL)   =ZTPFAC2*ZTSK5 +ZTPFAC3*PTSKM1M5(JL)
          PQSP1(JL)   =ZTPFAC2*ZQSP1 +ZTPFAC3*PQS(JL)
          PQSP15(JL)  =ZTPFAC2*ZQSP15+ZTPFAC3*PQS5(JL)
          PCPTSP1 (JL)=ZTPFAC2*ZCPTSP1 +ZTPFAC3*PCPTS(JL)
          PCPTSP15(JL)=ZTPFAC2*ZCPTSP15+ZTPFAC3*PCPTS5(JL)
        ELSE
          PTDIF(JL) =(PAS (JL)*PCPTS5(JL)+PAS5(JL)*PCPTS(JL)+PBS(JL))
     &              *ZTPFAC2
          PTDIF5(JL)=(PAS5(JL)*PCPTS5(JL)+PBS5(JL))*ZTPFAC2
          PQDIF(JL) =(PAQ (JL)*PQS5(JL)  +PAQ5(JL)*PQS(JL)+PBQ(JL))
     &              *ZTPFAC2
          PQDIF5(JL)=(PAQ5(JL)*PQS5(JL)  +PBQ5(JL))*ZTPFAC2
          PTSK (JL)=PTSKM1M (JL)
          PTSK5(JL)=PTSKM1M5(JL)
          PQSP1(JL) =PQS(JL)
          PQSP15(JL)=PQS5(JL)
          PCPTSP1 (JL)=PCPTS (JL)
          PCPTSP15(JL)=PCPTS5(JL)
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE VDFTSKTL
