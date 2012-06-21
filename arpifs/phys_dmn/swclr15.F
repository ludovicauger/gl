      SUBROUTINE SWCLR15 ( KIDIA , KFDIA , KLON , KLEV, KAER, KNU
     &  , PAER  , PALBP , PDSIG , PRAYL , PSEC
     &  , PCGAZ , PPIZAZ, PRAY1 , PRAY2 , PREFZ , PRJ  
     &  , PRK   , PRMU0 , PTAUAZ, PTRA1 , PTRA2                   )

!**** *SWCLR15* - CLEAR-SKY COLUMN COMPUTATIONS
!****             FROZEN VERSION (CYCLE 15) OF SWCLR

!     PURPOSE.
!     --------
!           COMPUTES THE REFLECTIVITY AND TRANSMISSIVITY IN CASE OF
!     CLEAR-SKY COLUMN

!**   INTERFACE.
!     ----------

!          *SWCLR15* IS CALLED EITHER FROM *SW1S15*
!                                  OR FROM *SW2S15*

!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 94-11-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------


      USE YOMAER15 , ONLY : TAUA15   ,RPIZA15  ,RCGA15
      USE YOMRAD15 , ONLY : NOVLP15
      USE YOMRDU15 , ONLY : REPSCT15 ,REPSEC15

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAER(KLON,KLEV,5), PALBP(KLON,2)
     &  ,  PDSIG(KLON,KLEV)
     &  ,  PRAYL(KLON)
     &  ,  PSEC(KLON)

      REAL
     &     PCGAZ(KLON,KLEV)     
     &  ,  PPIZAZ(KLON,KLEV)
     &  ,  PRAY1(KLON,KLEV+1)  , PRAY2(KLON,KLEV+1)
     &  ,  PREFZ(KLON,2,KLEV+1), PRJ(KLON,6,KLEV+1)
     &  ,  PRK(KLON,6,KLEV+1)  , PRMU0(KLON,KLEV+1)
     &  ,  PTAUAZ(KLON,KLEV)
     &  ,  PTRA1(KLON,KLEV+1)  , PTRA2(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZC0I(KLON,KLEV+1)       
     &  ,  ZCLE0(KLON,KLEV) , ZCLEAR(KLON)
     &  ,  ZGG(KLON)  , ZREF(KLON)
     &  ,  ZRE1(KLON) , ZRE2(KLON)
     &  ,  ZRMUZ(KLON), ZRNEB(KLON)
     &  ,  ZR21(KLON) , ZR22(KLON)
     &  ,  ZR23(KLON) , ZSS0(KLON) , ZSCAT(KLON)
     &  ,  ZTO1(KLON) , ZTR(KLON,2,KLEV+1)
     &  ,  ZTR1(KLON) , ZTR2(KLON)
     &  ,  ZW(KLON)

!     ------------------------------------------------------------------

!*         1.    OPTICAL PARAMETERS FOR AEROSOLS AND RAYLEIGH
!                --------------------------------------------


      DO JK = 1 , KLEV+1
        DO JA = 1 , 6
          DO JL = KIDIA,KFDIA
            PRJ(JL,JA,JK) = 0.
            PRK(JL,JA,JK) = 0.
          ENDDO
        ENDDO
      ENDDO

      DO JK = 1 , KLEV
        IKL=KLEV+1-JK
        DO JL = KIDIA,KFDIA
          PCGAZ(JL,JK) = 0.
          PPIZAZ(JL,JK) =  0.
          PTAUAZ(JL,JK) = 0.
        ENDDO
        DO JAE=1,5
          DO JL = KIDIA,KFDIA
            PTAUAZ(JL,JK)=PTAUAZ(JL,JK)
     &       +PAER(JL,IKL,JAE)*TAUA15(KNU,JAE)
            PPIZAZ(JL,JK)=PPIZAZ(JL,JK)+PAER(JL,IKL,JAE)
     &       * TAUA15(KNU,JAE)*RPIZA15(KNU,JAE)
            PCGAZ(JL,JK) =  PCGAZ(JL,JK) +PAER(JL,IKL,JAE)
     &       * TAUA15(KNU,JAE)*RPIZA15(KNU,JAE)*RCGA15(KNU,JAE)
          ENDDO
        ENDDO

        DO JL = KIDIA,KFDIA
          IF (KAER.NE.0) THEN
            PCGAZ(JL,JK)=PCGAZ(JL,JK)/PPIZAZ(JL,JK)
            PPIZAZ(JL,JK)=PPIZAZ(JL,JK)/PTAUAZ(JL,JK)
            ZTRAY = PRAYL(JL) * PDSIG(JL,JK)
            ZRATIO = ZTRAY / (ZTRAY + PTAUAZ(JL,JK))
            ZGAR = PCGAZ(JL,JK)
            ZFF = ZGAR * ZGAR
            PTAUAZ(JL,JK)=ZTRAY+PTAUAZ(JL,JK)*(1.-PPIZAZ(JL,JK)*ZFF)
            PCGAZ(JL,JK) = ZGAR * (1. - ZRATIO) / (1. + ZGAR)
            PPIZAZ(JL,JK) =ZRATIO+(1.-ZRATIO)*PPIZAZ(JL,JK)*(1.-ZFF)
     &       / (1. - PPIZAZ(JL,JK) * ZFF)
          ELSE
            ZTRAY = PRAYL(JL) * PDSIG(JL,JK)
            PTAUAZ(JL,JK) = ZTRAY
            PCGAZ(JL,JK) = 0.
            PPIZAZ(JL,JK) = 1.-REPSCT15
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         2.    TOTAL EFFECTIVE CLOUDINESS ABOVE A GIVEN LEVEL
!                ----------------------------------------------


      DO JL = KIDIA,KFDIA
        ZR23(JL) = 0.
        ZC0I(JL,KLEV+1) = 0.
        ZCLEAR(JL) = 1.
        ZSCAT(JL) = 0.
      ENDDO

      JK = 1
      JKL = KLEV+1 - JK
      JKLP1 = JKL + 1
      DO JL = KIDIA,KFDIA
        ZFACOA = 1. - PPIZAZ(JL,JKL)*PCGAZ(JL,JKL)*PCGAZ(JL,JKL)
        ZCORAE = ZFACOA * PTAUAZ(JL,JKL) * PSEC(JL)
        ZR21(JL) = EXP(-ZCORAE   )
        ZSS0(JL) = 1.-ZR21(JL)
        ZCLE0(JL,JKL) = ZSS0(JL)

        IF (NOVLP15.EQ.1) THEN
!* maximum-random      
          ZCLEAR(JL) = ZCLEAR(JL)
     &     *(1.0-MAX(ZSS0(JL),ZSCAT(JL)))
     &     /(1.0-MIN(ZSCAT(JL),1.-REPSEC15))
          ZC0I(JL,JKL) = 1.0 - ZCLEAR(JL)
          ZSCAT(JL) = ZSS0(JL)
        ELSEIF (NOVLP15.EQ.2) THEN
!* maximum
          ZSCAT(JL) = MAX( ZSS0(JL) , ZSCAT(JL) )
          ZC0I(JL,JKL) = ZSCAT(JL)
        ELSEIF (NOVLP15.EQ.3) THEN
!* random
          ZCLEAR(JL)=ZCLEAR(JL)*(1.0-ZSS0(JL))
          ZSCAT(JL) = 1.0 - ZCLEAR(JL)
          ZC0I(JL,JKL) = ZSCAT(JL)
        ENDIF                  
      ENDDO

      DO JK = 2 , KLEV
        JKL = KLEV+1 - JK
        JKLP1 = JKL + 1
        DO JL = KIDIA,KFDIA
          ZFACOA = 1. - PPIZAZ(JL,JKL)*PCGAZ(JL,JKL)*PCGAZ(JL,JKL)
          ZCORAE = ZFACOA * PTAUAZ(JL,JKL) * PSEC(JL)
          ZR21(JL) = EXP(-ZCORAE   )
          ZSS0(JL) = 1.-ZR21(JL)
          ZCLE0(JL,JKL) = ZSS0(JL)

          IF (NOVLP15.EQ.1) THEN
!* maximum-random      
            ZCLEAR(JL) = ZCLEAR(JL)
     &       *(1.0-MAX(ZSS0(JL),ZSCAT(JL)))
     &       /(1.0-MIN(ZSCAT(JL),1.-REPSEC15))
            ZC0I(JL,JKL) = 1.0 - ZCLEAR(JL)
            ZSCAT(JL) = ZSS0(JL)
          ELSEIF (NOVLP15.EQ.2) THEN
!* maximum
            ZSCAT(JL) = MAX( ZSS0(JL) , ZSCAT(JL) )
            ZC0I(JL,JKL) = ZSCAT(JL)
          ELSEIF (NOVLP15.EQ.3) THEN
!* random
            ZCLEAR(JL)=ZCLEAR(JL)*(1.0-ZSS0(JL))
            ZSCAT(JL) = 1.0 - ZCLEAR(JL)
            ZC0I(JL,JKL) = ZSCAT(JL)
          ENDIF                  
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         3.    REFLECTIVITY/TRANSMISSIVITY FOR PURE SCATTERING
!                -----------------------------------------------


      DO JL = KIDIA,KFDIA
        PRAY1(JL,KLEV+1) = 0.
        PRAY2(JL,KLEV+1) = 0.
        PREFZ(JL,2,1) = PALBP(JL,KNU)
        PREFZ(JL,1,1) = PALBP(JL,KNU)
        PTRA1(JL,KLEV+1) = 1.
        PTRA2(JL,KLEV+1) = 1.
      ENDDO

      DO JK = 2 , KLEV+1
        JKM1 = JK-1
        DO JL = KIDIA,KFDIA


!     ------------------------------------------------------------------

!*         3.1  EQUIVALENT ZENITH ANGLE
!               -----------------------


          ZMUE = (1.-ZC0I(JL,JK)) * PSEC(JL)
     &     + ZC0I(JL,JK) * 1.66
          PRMU0(JL,JK) = 1./ZMUE


!     ------------------------------------------------------------------

!*         3.2  REFLECT./TRANSMISSIVITY DUE TO RAYLEIGH AND AEROSOLS
!               ----------------------------------------------------


          ZGAP = PCGAZ(JL,JKM1)
          ZBMU0 = 0.5 - 0.75 * ZGAP / ZMUE
          ZWW = PPIZAZ(JL,JKM1)
          ZTO = PTAUAZ(JL,JKM1)
          ZDEN = 1. + (1. - ZWW + ZBMU0 * ZWW) * ZTO * ZMUE
     &     + (1-ZWW) * (1. - ZWW +2.*ZBMU0*ZWW)*ZTO*ZTO*ZMUE*ZMUE
          PRAY1(JL,JKM1) = ZBMU0 * ZWW * ZTO * ZMUE / ZDEN
          PTRA1(JL,JKM1) = 1. / ZDEN

          ZMU1 = 0.5
          ZBMU1 = 0.5 - 0.75 * ZGAP * ZMU1
          ZDEN1= 1. + (1. - ZWW + ZBMU1 * ZWW) * ZTO / ZMU1
     &     + (1-ZWW) * (1. - ZWW +2.*ZBMU1*ZWW)*ZTO*ZTO/ZMU1/ZMU1
          PRAY2(JL,JKM1) = ZBMU1 * ZWW * ZTO / ZMU1 / ZDEN1
          PTRA2(JL,JKM1) = 1. / ZDEN1



          PREFZ(JL,1,JK) = (PRAY1(JL,JKM1)
     &     + PREFZ(JL,1,JKM1) * PTRA1(JL,JKM1)
     &     * PTRA2(JL,JKM1)
     &     / (1.-PRAY2(JL,JKM1)*PREFZ(JL,1,JKM1)))

          ZTR(JL,1,JKM1) = (PTRA1(JL,JKM1)
     &     / (1.-PRAY2(JL,JKM1)*PREFZ(JL,1,JKM1)))

          PREFZ(JL,2,JK) = (PRAY1(JL,JKM1)
     &     + PREFZ(JL,2,JKM1) * PTRA1(JL,JKM1)
     &     * PTRA2(JL,JKM1) )

          ZTR(JL,2,JKM1) = PTRA1(JL,JKM1) 

        ENDDO
      ENDDO
      DO JL = KIDIA,KFDIA
        ZMUE = (1.-ZC0I(JL,1))*PSEC(JL)+ZC0I(JL,1)*1.66
        PRMU0(JL,1)=1./ZMUE
      ENDDO


!     ------------------------------------------------------------------

!*         3.5    REFLECT./TRANSMISSIVITY BETWEEN SURFACE AND LEVEL
!                 -------------------------------------------------


      IF (KNU.EQ.1) THEN
        JAJ = 2
        DO JL = KIDIA,KFDIA
          PRJ(JL,JAJ,KLEV+1) = 1.
          PRK(JL,JAJ,KLEV+1) = PREFZ(JL, 1,KLEV+1)
        ENDDO

        DO JK = 1 , KLEV
          JKL = KLEV+1 - JK
          JKLP1 = JKL + 1
          DO JL = KIDIA,KFDIA
            ZRE11= PRJ(JL,JAJ,JKLP1) * ZTR(JL,  1,JKL)
            PRJ(JL,JAJ,JKL) = ZRE11
            PRK(JL,JAJ,JKL) = ZRE11 * PREFZ(JL,  1,JKL)
          ENDDO
        ENDDO

      ELSE

        DO JAJ = 1 , 2
          DO JL = KIDIA,KFDIA
            PRJ(JL,JAJ,KLEV+1) = 1.
            PRK(JL,JAJ,KLEV+1) = PREFZ(JL,JAJ,KLEV+1)
          ENDDO

          DO JK = 1 , KLEV
            JKL = KLEV+1 - JK
            JKLP1 = JKL + 1
            DO JL = KIDIA,KFDIA
              ZRE11= PRJ(JL,JAJ,JKLP1) * ZTR(JL,JAJ,JKL)
              PRJ(JL,JAJ,JKL) = ZRE11
              PRK(JL,JAJ,JKL) = ZRE11 * PREFZ(JL,JAJ,JKL)
            ENDDO
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
 899  FORMAT(1X,' SWR LOOP ',I4,' EXECUTED')
 9401 FORMAT (1X,I3,8E12.5)
 9402 FORMAT (1X,I3,4E15.6)
 9403 FORMAT (1X,I3,4E16.8)
      END SUBROUTINE SWCLR15
