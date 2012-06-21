!OPTIONS XOPT(HSFUN)
      SUBROUTINE RADACT ( KIDIA , KFDIA , KLON , KTDIA , KLEV
     &                  , KRINT , KDLON , KSHIFT, KCF
     &                  , PAPRS , PSIN  , PCLON, PSLON , PTH
     &                  , PAER  , POZON                         )

!***********************************************************************
! CAUTION: THIS ROUTINE WORKS ONLY ON A NON-ROTATED, UNSTRETCHED GRID
!***********************************************************************

!**** *RADACT  - COMPUTES DISTRIBUTION OF AEROSOLS AND OZONE

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *RADACT* FROM *RADINT*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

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
!     J.-J. MORCRETTE  E.C.M.W.F.    91/03/15

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  E.C.M.W.F.    93/03/15   OPERATIONAL CLIMATOLOGY
!-----------------------------------------------------------------------

      USE YOEAERD  , ONLY : CVDAES   ,CVDAEL   ,CVDAEU   ,CVDAED   ,
     &            RCAEOPS  ,RCAEOPL  ,RCAEOPU  ,RCAEOPD  ,RCTRBGA  ,
     &            RCVOBGA  ,RCSTBGA  ,RCTRPT   ,RAESC    ,RAESS    ,
     &            RAELC    ,RAELS    ,RAEUC    ,RAEUS    ,RAEDC    ,
     &            RAEDS
      USE YOEOZOC  , ONLY : COZQC    ,COZQS    ,COZHC    ,COZHS

      IMPLICIT LOGICAL (L)


!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      REAL PAPRS(KLON,KLEV+1),PSIN(KLON),PCLON(KLON),PSLON(KLON)
     &  ,  PTH  (KDLON+2,KLEV+1)

      REAL PAER(KDLON,KLEV,5),POZON(KDLON,KLEV)
!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZALP(66)
      REAL ZFOZQ(11),ZFOZH(11),ZFAES(21),ZFAEL(21)
     &  ,  ZFAEU(21),ZFAED(21)

      REAL ZDPN (KDLON) ,ZDPO (KDLON) ,ZQOFN(KDLON) ,ZQOFO(KDLON)
      REAL ZOZH (KDLON) ,ZOZQ (KDLON)
      REAL ZAEQSN(KDLON),ZAEQSO(KDLON),ZAEQLN(KDLON),ZAEQLO(KDLON)
      REAL ZAEQUN(KDLON),ZAEQUO(KDLON),ZAEQDN(KDLON),ZAEQDO(KDLON)
      REAL ZAETRN(KDLON),ZAETRO(KDLON)
      REAL ZAES  (KDLON),ZAEL  (KDLON),ZAEU  (KDLON),ZAED  (KDLON)
      REAL ZGRTH (KDLON)

!     ------------------------------------------------------------------

!*         1.     OZONE/AEROSOL PARAMETERS COMPUTATIONS
!                 -------------------------------------


      ZSIN=PSIN(KIDIA)

!*       1.1     CALL TO LEGTRI.

!***
      CALL LEGTRI (ZSIN,6,66,ZALP)
!***

!*       1.2     *LEGENDRE TRANSFORM FOR OZONE.

      DO JMM=1,11
        ZFOZQ(JMM)=0.
        ZFOZH(JMM)=0.
      ENDDO
      IMM=0
      IMNC=0
      IMNS=0
      DO JMM=1,6
        IMM=IMM+1
        DO JNN=JMM,6
          IMNC=IMNC+1
          ZFOZQ(IMM)=ZFOZQ(IMM)+ZALP(IMNC)*COZQC(IMNC)
          ZFOZH(IMM)=ZFOZH(IMM)+ZALP(IMNC)*COZHC(IMNC)
        ENDDO
        IF(JMM.NE.1) THEN
          IMM=IMM+1
          DO JNN=JMM,6
            IMNS=IMNS+1
            ZFOZQ(IMM)=ZFOZQ(IMM)+ZALP(IMNS+6)*COZQS(IMNS)
            ZFOZH(IMM)=ZFOZH(IMM)+ZALP(IMNS+6)*COZHS(IMNS)
          ENDDO
        ENDIF
      ENDDO

!***
!       1.3     CALL TO LEGTRI


!***
      CALL LEGTRI (ZSIN,11,66,ZALP)
!***

!         1.4     *LEGENDRE TRANSFORM FOR AEROSOLS

      DO JMM=1,21
        ZFAES(JMM) = 0.
        ZFAEL(JMM) = 0.
        ZFAEU(JMM) = 0.
        ZFAED(JMM) = 0.
      ENDDO
      IMM  = 0
      IMNC = 0
      IMNS = 0
      DO JMM=1,11
        IMM  = IMM+1
        DO JNN=JMM,11
          IMNC = IMNC+1
          ZFAES(IMM) = ZFAES(IMM)+ZALP(IMNC)*RAESC(IMNC)
          ZFAEL(IMM) = ZFAEL(IMM)+ZALP(IMNC)*RAELC(IMNC)
          ZFAEU(IMM) = ZFAEU(IMM)+ZALP(IMNC)*RAEUC(IMNC)
          ZFAED(IMM) = ZFAED(IMM)+ZALP(IMNC)*RAEDC(IMNC)
        ENDDO
        IF(JMM.NE.1) THEN
          IMM  = IMM+1
          DO JNN=JMM,11
            IMNS = IMNS+1
            ZFAES(IMM) = ZFAES(IMM)+ZALP(IMNS+11)*RAESS(IMNS)
            ZFAEL(IMM) = ZFAEL(IMM)+ZALP(IMNS+11)*RAELS(IMNS)
            ZFAEU(IMM) = ZFAEU(IMM)+ZALP(IMNS+11)*RAEUS(IMNS)
            ZFAED(IMM) = ZFAED(IMM)+ZALP(IMNS+11)*RAEDS(IMNS)
          ENDDO
        ENDIF
      ENDDO

!     -----------------------------------------------------------------

!*       1.5     FOURIER TRANSFORM FOR OZONE.

      IL=KSHIFT
      DO JL=KIDIA,KFDIA,KRINT
        IL=IL+1
        ZCOS1=PCLON(JL)
        ZSIN1=PSLON(JL)
        ZCOS2=ZCOS1*ZCOS1-ZSIN1*ZSIN1
        ZSIN2=ZSIN1*ZCOS1+ZCOS1*ZSIN1
        ZCOS3=ZCOS2*ZCOS1-ZSIN2*ZSIN1
        ZSIN3=ZSIN2*ZCOS1+ZCOS2*ZSIN1
        ZCOS4=ZCOS3*ZCOS1-ZSIN3*ZSIN1
        ZSIN4=ZSIN3*ZCOS1+ZCOS3*ZSIN1
        ZCOS5=ZCOS4*ZCOS1-ZSIN4*ZSIN1
        ZSIN5=ZSIN4*ZCOS1+ZCOS4*ZSIN1
        ZOZQ(IL)=
     &       ZFOZQ(1)+2.*(ZFOZQ(2)*ZCOS1+ZFOZQ(3)*ZSIN1+ZFOZQ(4)*ZCOS2
     &       +ZFOZQ(5)*ZSIN2+ZFOZQ(6)*ZCOS3+ZFOZQ(7)*ZSIN3+ZFOZQ(8)
     &       *ZCOS4+ZFOZQ(9)*ZSIN4+ZFOZQ(10)*ZCOS5+ZFOZQ(11)*ZSIN5)
        ZOZH(IL)=
     &       ZFOZH(1)+2.*(ZFOZH(2)*ZCOS1+ZFOZH(3)*ZSIN1+ZFOZH(4)*ZCOS2
     &       +ZFOZH(5)*ZSIN2+ZFOZH(6)*ZCOS3+ZFOZH(7)*ZSIN3+ZFOZH(8)
     &       *ZCOS4+ZFOZH(9)*ZSIN4+ZFOZH(10)*ZCOS5+ZFOZH(11)*ZSIN5)
        ZOZH(IL)=SQRT(ZOZH(IL))**3
      ENDDO


!       1.6     *FOURIER TRANSFORM FOR AEROSOLS

      IL = KSHIFT
      DO JL=KIDIA,KFDIA,KRINT
        IL = IL+1
        ZCOS1    = PCLON(JL)
        ZSIN1    = PSLON(JL)
        ZCOS2    = ZCOS1*ZCOS1-ZSIN1*ZSIN1
        ZSIN2    = ZSIN1*ZCOS1+ZCOS1*ZSIN1
        ZCOS3    = ZCOS2*ZCOS1-ZSIN2*ZSIN1
        ZSIN3    = ZSIN2*ZCOS1+ZCOS2*ZSIN1
        ZCOS4    = ZCOS3*ZCOS1-ZSIN3*ZSIN1
        ZSIN4    = ZSIN3*ZCOS1+ZCOS3*ZSIN1
        ZCOS5    = ZCOS4*ZCOS1-ZSIN4*ZSIN1
        ZSIN5    = ZSIN4*ZCOS1+ZCOS4*ZSIN1
        ZCOS6    = ZCOS5*ZCOS1-ZSIN5*ZSIN1
        ZSIN6    = ZSIN5*ZCOS1+ZCOS5*ZSIN1
        ZCOS7    = ZCOS6*ZCOS1-ZSIN6*ZSIN1
        ZSIN7    = ZSIN6*ZCOS1+ZCOS6*ZSIN1
        ZCOS8    = ZCOS7*ZCOS1-ZSIN7*ZSIN1
        ZSIN8    = ZSIN7*ZCOS1+ZCOS7*ZSIN1
        ZCOS9    = ZCOS8*ZCOS1-ZSIN8*ZSIN1
        ZSIN9    = ZSIN8*ZCOS1+ZCOS8*ZSIN1
        ZCOS10   = ZCOS9*ZCOS1-ZSIN9*ZSIN1
        ZSIN10   = ZSIN9*ZCOS1+ZCOS9*ZSIN1
        ZAES(IL) = ZFAES(1) + 2.*
     &       ( ZFAES(2)*ZCOS1  + ZFAES(3)*ZSIN1  + ZFAES(4)*ZCOS2
     &       + ZFAES(5)*ZSIN2  + ZFAES(6)*ZCOS3  + ZFAES(7)*ZSIN3
     &       + ZFAES(8)*ZCOS4  + ZFAES(9)*ZSIN4  + ZFAES(10)*ZCOS5
     &       + ZFAES(11)*ZSIN5 + ZFAES(12)*ZCOS6 + ZFAES(13)*ZSIN6
     &       + ZFAES(14)*ZCOS7 + ZFAES(15)*ZSIN7 + ZFAES(16)*ZCOS8
     &       + ZFAES(17)*ZSIN8 + ZFAES(18)*ZCOS9 + ZFAES(19)*ZSIN9
     &       + ZFAES(20)*ZCOS10+ ZFAES(21)*ZSIN10                 )
        ZAEL(IL) = ZFAEL(1) + 2.*
     &       ( ZFAEL(2)*ZCOS1  + ZFAEL(3)*ZSIN1  + ZFAEL(4)*ZCOS2
     &       + ZFAEL(5)*ZSIN2  + ZFAEL(6)*ZCOS3  + ZFAEL(7)*ZSIN3
     &       + ZFAEL(8)*ZCOS4  + ZFAEL(9)*ZSIN4  + ZFAEL(10)*ZCOS5
     &       + ZFAEL(11)*ZSIN5 + ZFAEL(12)*ZCOS6 + ZFAEL(13)*ZSIN6
     &       + ZFAEL(14)*ZCOS7 + ZFAEL(15)*ZSIN7 + ZFAEL(16)*ZCOS8
     &       + ZFAEL(17)*ZSIN8 + ZFAEL(18)*ZCOS9 + ZFAEL(19)*ZSIN9
     &       + ZFAEL(20)*ZCOS10+ ZFAEL(21)*ZSIN10                 )
        ZAEU(IL) = ZFAEU(1) + 2.*
     &       ( ZFAEU(2)*ZCOS1  + ZFAEU(3)*ZSIN1  + ZFAEU(4)*ZCOS2
     &       + ZFAEU(5)*ZSIN2  + ZFAEU(6)*ZCOS3  + ZFAEU(7)*ZSIN3
     &       + ZFAEU(8)*ZCOS4  + ZFAEU(9)*ZSIN4  + ZFAEU(10)*ZCOS5
     &       + ZFAEU(11)*ZSIN5 + ZFAEU(12)*ZCOS6 + ZFAEU(13)*ZSIN6
     &       + ZFAEU(14)*ZCOS7 + ZFAEU(15)*ZSIN7 + ZFAEU(16)*ZCOS8
     &       + ZFAEU(17)*ZSIN8 + ZFAEU(18)*ZCOS9 + ZFAEU(19)*ZSIN9
     &       + ZFAEU(20)*ZCOS10+ ZFAEU(21)*ZSIN10                 )
        ZAED(IL) = ZFAED(1) + 2.*
     &       ( ZFAED(2)*ZCOS1  + ZFAED(3)*ZSIN1  + ZFAED(4)*ZCOS2
     &       + ZFAED(5)*ZSIN2  + ZFAED(6)*ZCOS3  + ZFAED(7)*ZSIN3
     &       + ZFAED(8)*ZCOS4  + ZFAED(9)*ZSIN4  + ZFAED(10)*ZCOS5
     &       + ZFAED(11)*ZSIN5 + ZFAED(12)*ZCOS6 + ZFAED(13)*ZSIN6
     &       + ZFAED(14)*ZCOS7 + ZFAED(15)*ZSIN7 + ZFAED(16)*ZCOS8
     &       + ZFAED(17)*ZSIN8 + ZFAED(18)*ZCOS9 + ZFAED(19)*ZSIN9
     &       + ZFAED(20)*ZCOS10+ ZFAED(21)*ZSIN10                 )
      ENDDO




!*         2.      VERTICAL DISTRIBUTION
!*                 ---------------------


      IL=KSHIFT
      DO JL=KIDIA,KFDIA,KRINT
        IL=IL+1
        ZDPO(IL)=PAPRS (JL,1)
        ZCPHO3=PAPRS (JL,1)**3
        ZSDPO3=SQRT  (ZCPHO3)
        ZAEQSO(IL)=RCAEOPS*ZAES(IL)*CVDAES(1)
        ZAEQLO(IL)=RCAEOPL*ZAEL(IL)*CVDAEL(1)
        ZAEQUO(IL)=RCAEOPU*ZAEU(IL)*CVDAEU(1)
        ZAEQDO(IL)=RCAEOPD*ZAED(IL)*CVDAED(1)
        ZAETRO(IL)=1.
        ZQOFO(IL)=ZOZQ(IL)*ZSDPO3 / (ZSDPO3 + ZOZH(IL))
      ENDDO
      DO JK=1,KLEV
        IL=KSHIFT
        IF (KCF.EQ.0) THEN
          DO JL=KIDIA,KFDIA,KRINT
            IL=IL+1
            ZGRTH(IL)= PTH(JL,JK)/PTH(JL,JK+1)
          ENDDO
        ELSEIF (KCF.EQ.1) THEN
          DO JL=KIDIA,KFDIA,KRINT
            IL=IL+1
            ZGRTH(IL)= PTH(IL,JK)/PTH(IL,JK+1)
          ENDDO
        ENDIF
        
        IL=KSHIFT
        DO JL=KIDIA,KFDIA,KRINT
          IL=IL+1
!          IF (KCF.EQ.0) THEN
!            ZGRTH= PTH(JL,JK)/PTH(JL,JK+1)
!          ELSEIF (KCF.EQ.1) THEN
!            ZGRTH= PTH(IL,JK)/PTH(IL,JK+1)
!          ENDIF
          ZDPN(IL)=PAPRS (JL,JK+1)
          ZCPHN3=PAPRS (JL,JK+1)**3
          ZSDPN3=SQRT  (ZCPHN3)
          ZAEQSN(IL)=RCAEOPS*ZAES(IL)*CVDAES(JK+1)
          ZAEQLN(IL)=RCAEOPL*ZAEL(IL)*CVDAEL(JK+1)
          ZAEQUN(IL)=RCAEOPU*ZAEU(IL)*CVDAEU(JK+1)
          ZAEQDN(IL)=RCAEOPD*ZAED(IL)*CVDAED(JK+1)
!         ZAETRN(IL)=
!                ZAETRO(IL)*(MIN(1.,PTH(JL,JK)/PTH(JL,JK+1)))**RCTRPT

          IF (0.5*(PAPRS(JL,JK)+PAPRS(JL,JK+1)).LT.999.) THEN
! for models with top above 10hPa
            ZAETRN(IL)=1.
            ZAETRO(IL)=1.
          ELSE   
            ZAETRN(IL)=
     &           ZAETRO(IL)*(MIN(1.,     ZGRTH(IL)         ))**RCTRPT
          ENDIF
          
          ZAETR=SQRT  (ZAETRN(IL)*ZAETRO(IL))
          ZQOFN(IL)=ZOZQ(IL)*ZSDPN3/(ZSDPN3+ZOZH(IL))
          ZDPNMO    =ZDPN(IL)-ZDPO(IL)
          PAER(IL,JK,1)=(1.-ZAETR)*(RCTRBGA*ZDPNMO
     &              + ZAEQLN(IL)-ZAEQLO(IL) + ZAEQDN(IL)-ZAEQDO(IL))
          PAER(IL,JK,2)=(1.-ZAETR)*(ZAEQSN(IL)-ZAEQSO(IL))
          PAER(IL,JK,3)=(1.-ZAETR)*(ZAEQUN(IL)-ZAEQUO(IL))
          PAER(IL,JK,4)= ZAETR * RCVOBGA*ZDPNMO
          PAER(IL,JK,5)= ZAETR * RCSTBGA*ZDPNMO
!         AADS(IL,JK)=MAX(RCAEADM, (RCAEADK(1)*PAER(IL,JK,1)
!           + RCAEADK(2)*PAER(IL,JK,2)+RCAEADK(3)*PAER(IL,JK,3))/ZDPNMO)
          POZON(IL,JK)=ZQOFN(IL)-ZQOFO(IL)
!**** **************************************************
!**** **************************************************
        ENDDO
        IL=KSHIFT
        DO JL=KIDIA,KFDIA,KRINT
          IL=IL+1
          ZDPO(IL)=ZDPN(IL)
          ZQOFO(IL)=ZQOFN(IL)
          ZAEQSO(IL)=ZAEQSN(IL)
          ZAEQLO(IL)=ZAEQLN(IL)
          ZAEQUO(IL)=ZAEQUN(IL)
          ZAEQDO(IL)=ZAEQDN(IL)
          ZAETRO(IL)=ZAETRN(IL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADACT
