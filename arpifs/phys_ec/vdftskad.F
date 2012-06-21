      SUBROUTINE VDFTSKAD(KIDIA,KFDIA,KLON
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

!**   *VDFTSKAD* - SOLVES THE INSTANTANEOUS SKIN TEMPERATURE BALANCE
!                   (Adjoint)

!     J.F. MAHFOUF and P. VITERBO          E.C.M.W.F.    28/11/96


!     DERIVED FROM VDFTSK BY
!     P. VITERBO       E.C.M.W.F.         15-11-96


!     PURPOSE
!     -------

!     SOLVES THE SKIN TEMPERATURE EQUATION.

!     INTERFACE
!     ---------

!     *VDFTSKAD* IS CALLED BY *VDFDIFHAD*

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
!--------------------------------------------------------------------------

!*              -------  TRAJECTORY COMPUTATIONS --------

!--------------------------------------------------------------------------      

!*         1.1     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                BALANCE OVER LAND

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN

!        ONE OVER WEIGHTED AVERAGE OF 1./CLAMSK OVER SNOW FREE FRACTION
!        AND 0 OVER SNOW

          ZLAMSK5=ZLARGE/( (1.-PCVS5(JL))*ZCONS20+PCVS5(JL) )
          ZQ05=PSSRFL5(JL)+PSLRFL5(JL)
          IF (LELWDD) THEN
            ZDQ05= 4.*PEMIS(JL)*RSIGMA*PTSKM1M5(JL)**3
          ELSE
            ZDQ05=4.*(PSLRFL5(JL)/PTSKM1M5(JL))
          ENDIF
          ZALVS5=RLSTT*PCVS5(JL)+RLVTT*(1.-PCVS5(JL))
          ZQS5=PCSAT5(JL)*PQS5(JL)+(1.-PCAIR5(JL))*PQM15(JL)
          ZCP5=RCPD*(1.+RVTMP2*ZQS5)
          ZCPAS5=ZCONS16*(PAS5(JL)-1.)*ZCP5
          ZQST15=ZCONS16*(PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*PDQS5(JL)
          ZL5=ZALVS5-RCPD*RVTMP2*PTSKM1M5(JL)
          ZHU15=PCFH5(JL)*ZCPAS5+PCFQ5(JL)*ZQST15*ZL5+ZDQ05-ZLAMSK5
          ZFAC5=ZCONS16*((PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*
     &         (PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))+PCAIR5(JL)*PBQ5(JL))
          ZHU25=PCFH5(JL)*ZCONS16*PBS5(JL)+PCFQ5(JL)*ZFAC5*ZL5
     &         +ZQ05-ZDQ05*PTSKM1M5(JL)+ZLAMSK5*PTSM1M5(JL)

!        EXTRAPOLATED TO ALFA*DT

          ZTSK5=-ZHU25/ZHU15
          ZTSK55=ZTSK5
          IF (ZTSK5-PTSKM1M5(JL) .GT. 10.) THEN
            ZTSK5=PTSKM1M5(JL)+10.
          ENDIF
          ZCPTSP15=RCPD*ZTSK5*(1.+RVTMP2*ZQS5)
          ZQSP15=PQS5(JL)+PDQS5(JL)*(ZTSK5-PTSKM1M5(JL))
          PTDIF5(JL)=(PAS5(JL)*ZCPTSP15+PBS5(JL))*ZTPFAC2
          PQDIF5(JL)=(PAQ5(JL)*ZQSP15  +PBQ5(JL))*ZTPFAC2

!        AT T+1

          PTSK5(JL)   =ZTPFAC2*ZTSK5 +ZTPFAC3*PTSKM1M5(JL)
          PQSP15(JL)  =ZTPFAC2*ZQSP15+ZTPFAC3*PQS5(JL)
          PCPTSP15(JL)=ZTPFAC2*ZCPTSP15+ZTPFAC3*PCPTS5(JL)
        ELSE
          PTDIF5(JL)=(PAS5(JL)*PCPTS5(JL)+PBS5(JL))*ZTPFAC2
          PQDIF5(JL)=(PAQ5(JL)*PQS5(JL)  +PBQ5(JL))*ZTPFAC2
          PTSK5(JL)=PTSKM1M5(JL)
          PQSP15(JL)=PQS5(JL)
          PCPTSP15(JL)=PCPTS5(JL)
        ENDIF
!---------------------------------------------------------------------------

!*                  ------- ADJOINT COMPUTATIONS -------

!---------------------------------------------------------------------------

!*         1.2     INITIALISATIONS

        ZCPTSP1=0.
        ZQSP1=0.
        ZTSK=0.
        ZQS=0.
        ZHU2=0.
        ZHU1=0.
        ZFAC=0.
        ZL=0.
        ZLAMSK=0.
        ZQ0=0.
        ZDQ0=0.
        ZCPAS=0.
        ZQST1=0.
        ZCP=0.
        ZALVS=0.


!*         1     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                BALANCE OVER LAND

        IF (LDLAND(JL)) THEN

!        AT T+1

          ZCPTSP1=ZCPTSP1+ZTPFAC2*PCPTSP1(JL)
          PCPTS(JL)=PCPTS(JL)+ZTPFAC3*PCPTSP1(JL)
          PCPTSP1(JL)=0.
          ZQSP1=ZQSP1+ZTPFAC2*PQSP1(JL)
          PQS(JL)=PQS(JL)+ZTPFAC3*PQSP1(JL)
          PQSP1(JL)=0.
          ZTSK=ZTSK+ZTPFAC2*PTSK(JL)
          PTSKM1M(JL)=PTSKM1M(JL)+ZTPFAC3*PTSK(JL)
          PTSK(JL)=0.

!        EXTRAPOLATED TO ALFA*DT

          PAQ(JL)=PAQ(JL)+ZQSP15*ZTPFAC2*PQDIF(JL)
          ZQSP1=ZQSP1+PAQ5(JL)*ZTPFAC2*PQDIF(JL)
          PBQ(JL)=PBQ(JL)+ZTPFAC2*PQDIF(JL)
          PQDIF(JL)=0.
          PAS(JL)=PAS(JL)+ZCPTSP15*ZTPFAC2*PTDIF(JL)
          ZCPTSP1=ZCPTSP1+PAS5(JL)*ZTPFAC2*PTDIF(JL)
          PBS(JL)=PBS(JL)+ZTPFAC2*PTDIF(JL)
          PTDIF(JL)=0.
          PQS(JL)=PQS(JL)+ZQSP1
          PDQS(JL)=PDQS(JL)+(ZTSK5-PTSKM1M5(JL))*ZQSP1
          ZTSK=ZTSK+PDQS5(JL)*ZQSP1
          PTSKM1M(JL)=PTSKM1M(JL)-PDQS5(JL)*ZQSP1
          ZTSK=ZTSK+RCPD*(1.+RVTMP2*ZQS5)*ZCPTSP1
          ZQS=ZQS+RCPD*ZTSK5*RVTMP2*ZCPTSP1
          IF (ZTSK55-PTSKM1M5(JL) .GT. 10.) THEN
            PTSKM1M(JL)=PTSKM1M(JL)+ZTSK
            ZTSK=0.
          ENDIF
          ZHU2=ZHU2-ZTSK/ZHU15
          ZHU1=ZHU1+(ZHU25/ZHU15**2)*ZTSK

!        ONE OVER WEIGHTED AVERAGE OF 1./CLAMSK OVER SNOW FREE FRACTION
!        AND 0 OVER SNOW

          PCFH(JL)=PCFH(JL)+ZCONS16*PBS5(JL)*ZHU2
          PBS(JL)=PBS(JL)+PCFH5(JL)*ZCONS16*ZHU2
          PCFQ(JL)=PCFQ(JL)+ZFAC5*ZL5*ZHU2
          ZFAC=ZFAC+PCFQ5(JL)*ZL5*ZHU2
          ZL=ZL+PCFQ5(JL)*ZFAC5*ZHU2
          ZQ0=ZQ0+ZHU2
          ZDQ0=ZDQ0-PTSKM1M5(JL)*ZHU2
          PTSKM1M(JL)=PTSKM1M(JL)-ZDQ05*ZHU2
          ZLAMSK=ZLAMSK+PTSM1M5(JL)*ZHU2
          PTSM1M(JL)=PTSM1M(JL)+ZLAMSK5*ZHU2
          PCAIR(JL)=PCAIR(JL)+ZCONS16*PAQ5(JL)*
     &              (PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))*ZFAC
          PAQ(JL)=PAQ(JL)+ZCONS16*PCAIR5(JL)*
     &           (PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))*ZFAC
          PCSAT(JL)=PCSAT(JL)-ZCONS16*
     &             (PQS5(JL)-PDQS5(JL)*PTSKM1M5(JL))*ZFAC
          PQS(JL)=PQS(JL)+ZCONS16*(PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*ZFAC
          PDQS(JL)=PDQS(JL)-ZCONS16*(PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*
     &            PTSKM1M5(JL)*ZFAC
          PTSKM1M(JL)=PTSKM1M(JL)-ZCONS16*
     &               (PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*PDQS5(JL)*ZFAC
          PCAIR(JL)=PCAIR(JL)+ZCONS16*PBQ5(JL)*ZFAC
          PBQ(JL)=PBQ(JL)+ZCONS16*PCAIR5(JL)*ZFAC
          PCFH(JL)=PCFH(JL)+ZCPAS5*ZHU1
          ZCPAS=ZCPAS+PCFH5(JL)*ZHU1
          PCFQ(JL)=PCFQ(JL)+ZQST15*ZL5*ZHU1
          ZQST1=ZQST1+PCFQ5(JL)*ZL5*ZHU1
          ZL=ZL+PCFQ5(JL)*ZQST15*ZHU1
          ZDQ0=ZDQ0+ZHU1
          ZLAMSK=ZLAMSK-ZHU1
          ZALVS=ZALVS+ZL
          PTSKM1M(JL)=PTSKM1M(JL)-RCPD*RVTMP2*ZL
          PCAIR(JL)=PCAIR(JL)+ZCONS16*PAQ5(JL)*PDQS5(JL)*ZQST1
          PAQ(JL)=PAQ(JL)+ZCONS16*PCAIR5(JL)*PDQS5(JL)*ZQST1
          PCSAT(JL)=PCSAT(JL)-ZCONS16*PDQS5(JL)*ZQST1
          PDQS(JL)=PDQS(JL)+ZCONS16*(PCAIR5(JL)*PAQ5(JL)-PCSAT5(JL))*
     &            ZQST1
          PAS(JL)=PAS(JL)+ZCONS16*ZCP5*ZCPAS
          ZCP=ZCP+ZCONS16*(PAS5(JL)-1.)*ZCPAS
          ZQS =ZQS+RCPD*RVTMP2*ZCP
          PCSAT(JL)=PCSAT(JL)+PQS5(JL)*ZQS
          PQS(JL)=PQS(JL)+PCSAT5(JL)*ZQS
          PCAIR(JL)=PCAIR(JL)-PQM15(JL)*ZQS
          PQM1(JL)=PQM1(JL)+(1.-PCAIR5(JL))*ZQS
          PCVS(JL)=PCVS(JL)+(RLSTT-RLVTT)*ZALVS
          IF (LELWDD) THEN
            PTSKM1M(JL)=PTSKM1M(JL)+12.*PEMIS(JL)*RSIGMA*PTSKM1M5(JL)**2
     &                 *ZDQ0
          ELSE
            PSLRFL(JL)=PSLRFL(JL)+(4./PTSKM1M5(JL))*ZDQ0
            PTSKM1M(JL)=PTSKM1M(JL)-4.*(PSLRFL5(JL)/PTSKM1M5(JL)**2)
     &                 *ZDQ0
          ENDIF
          PSSRFL(JL)=PSSRFL(JL)+ZQ0
          PSLRFL(JL)=PSLRFL(JL)+ZQ0
          PCVS(JL)=PCVS(JL)-(ZLARGE*(1.-ZCONS20)/(ZCONS20*
     &            (1.-PCVS5(JL))+PCVS5(JL))**2)*ZLAMSK
        ELSE
          PCPTS (JL)=PCPTS (JL)+PCPTSP1 (JL)
          PCPTSP1 (JL)=0.
          PQS(JL) =PQS(JL)+PQSP1(JL)
          PQSP1 (JL)=0.
          PTSKM1M (JL)=PTSKM1M (JL)+PTSK (JL)
          PTSK (JL)=0.
          PAQ(JL)=PAQ(JL)+PQS5(JL)*ZTPFAC2*PQDIF(JL)
          PQS(JL)=PQS(JL)+PAQ5(JL)*ZTPFAC2*PQDIF(JL)
          PBQ(JL)=PBQ(JL)+ZTPFAC2*PQDIF(JL)
          PQDIF(JL)=0.
          PAS(JL)=PAS(JL)+PCPTS5(JL)*ZTPFAC2*PTDIF(JL)
          PCPTS(JL)=PCPTS(JL)+PAS5(JL)*ZTPFAC2*PTDIF(JL)
          PBS(JL)=PBS(JL)+ZTPFAC2*PTDIF(JL)
          PTDIF(JL)=0.
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE VDFTSKAD
