      SUBROUTINE SWR 
     & ( KIDIA , KFDIA , KLON , KLEV  , KNU
     & , PALBD , PCG   , PCLD , POMEGA, PSEC , PTAU
     & , PCGAZ , PPIZAZ, PRAY1, PRAY2 , PREFZ, PRJ  , PRK , PRMUE
     & , PTAUAZ, PTRA1 , PTRA2
     & )

!**** *SWR* - CONTINUUM SCATTERING COMPUTATIONS

!     PURPOSE.
!     --------
!           COMPUTES THE REFLECTIVITY AND TRANSMISSIVITY IN CASE OF
!     CONTINUUM SCATTERING

!**   INTERFACE.
!     ----------

!          *SWR* IS CALLED EITHER FROM *SW1S*
!                              OR FROM *SWNI*

!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!          1. COMPUTES CONTINUUM FLUXES CORRESPONDING TO AEROSOL
!     OR/AND RAYLEIGH SCATTERING (NO MOLECULAR GAS ABSORPTION)

!     EXTERNALS.
!     ----------

!          *SWDE*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14
!        Ph. DANDIN Meteo-France 05-96 : Effect of cloud layer

!     ------------------------------------------------------------------


      USE YOERAD   , ONLY : NOVLP    ,NSW
      USE YOECLD   , ONLY : REPSEC

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PALBD(KLON,NSW)      , PCG(KLON,NSW,KLEV)
     &  ,  PCLD(KLON,KLEV)
     &  ,  POMEGA(KLON,NSW,KLEV)
     &  ,  PSEC(KLON)           , PTAU(KLON,NSW,KLEV)

      REAL PRAY1(KLON,KLEV+1)   , PRAY2(KLON,KLEV+1)
     &  ,  PREFZ(KLON,2,KLEV+1) , PRJ(KLON,6,KLEV+1)
     &  ,  PRK(KLON,6,KLEV+1)   , PRMUE(KLON,KLEV+1)
     &  ,  PCGAZ(KLON,KLEV)     , PPIZAZ(KLON,KLEV)
     &  ,  PTAUAZ(KLON,KLEV)
     &  ,  PTRA1(KLON,KLEV+1)   , PTRA2(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZC1I(KLON,KLEV+1)    , ZCLEQ(KLON,KLEV)
     &  ,  ZCLEAR(KLON)         , ZCLOUD(KLON) 
     &  ,  ZGG(KLON)            , ZREF(KLON)
     &  ,  ZRE1(KLON)           , ZRE2(KLON)
     &  ,  ZRMUZ(KLON)          , ZRNEB(KLON)
     &  ,  ZR21(KLON)           , ZR22(KLON)
     &  ,  ZR23(KLON)           , ZSS1(KLON)
     &  ,  ZTO1(KLON)           , ZTR(KLON,2,KLEV+1)
     &  ,  ZTR1(KLON)           , ZTR2(KLON)
     &  ,  ZW(KLON)


!     ------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


      DO JK = 1 , KLEV+1
        DO JA = 1 , 6
          DO JL = KIDIA,KFDIA
            PRJ(JL,JA,JK) = 0.
            PRK(JL,JA,JK) = 0.
          ENDDO
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!*         2.    TOTAL EFFECTIVE CLOUDINESS ABOVE A GIVEN LEVEL
!                ----------------------------------------------


      DO JL = KIDIA,KFDIA
        ZR23(JL) = 0.
        ZC1I(JL,KLEV+1) = 0.
        ZCLEAR(JL) = 1.
        ZCLOUD(JL) = 0.
      ENDDO

      JK = 1
      IKL = KLEV+1 - JK
      IKLP1 = IKL + 1
      DO JL = KIDIA,KFDIA
        ZFACOA = 1. - PPIZAZ(JL,IKL)*PCGAZ(JL,IKL)*PCGAZ(JL,IKL)
        ZFACOC = 1. - POMEGA(JL,KNU,IKL) * PCG(JL,KNU,IKL)
     &   * PCG(JL,KNU,IKL)
        ZCORAE = ZFACOA * PTAUAZ(JL,IKL) * PSEC(JL)
        ZCORCD = ZFACOC * PTAU(JL,KNU,IKL) * PSEC(JL)
        ZR21(JL) = EXP(-ZCORAE   )
        ZR22(JL) = EXP(-ZCORCD   )
        ZSS1(JL) = PCLD(JL,IKL)*(1.0-ZR21(JL)*ZR22(JL))
     &   + (1.0-PCLD(JL,IKL))*(1.0-ZR21(JL))
        ZCLEQ(JL,IKL) = ZSS1(JL)

        IF (NOVLP.EQ.1) THEN
!* maximum-random      
          ZCLEAR(JL) = ZCLEAR(JL)
     &     *(1.0-MAX(ZSS1(JL),ZCLOUD(JL)))
     &     /(1.0-MIN(ZCLOUD(JL),1.-REPSEC))
          ZC1I(JL,IKL) = 1.0 - ZCLEAR(JL)
          ZCLOUD(JL) = ZSS1(JL)
        ELSEIF (NOVLP.EQ.2) THEN
!* maximum
          ZCLOUD(JL) = MAX( ZSS1(JL) , ZCLOUD(JL) )
          ZC1I(JL,IKL) = ZCLOUD(JL)
        ELSEIF (NOVLP.EQ.3) THEN
!* random
          ZCLEAR(JL) = ZCLEAR(JL)*(1.0 - ZSS1(JL))
          ZCLOUD(JL) = 1.0 - ZCLEAR(JL)
          ZC1I(JL,IKL) = ZCLOUD(JL)
        ENDIF                  
      ENDDO

      DO JK = 2 , KLEV
        IKL = KLEV+1 - JK
        IKLP1 = IKL + 1
        DO JL = KIDIA,KFDIA
          ZFACOA = 1. - PPIZAZ(JL,IKL)*PCGAZ(JL,IKL)*PCGAZ(JL,IKL)
          ZFACOC = 1. - POMEGA(JL,KNU,IKL) * PCG(JL,KNU,IKL)
     &     * PCG(JL,KNU,IKL)
          ZCORAE = ZFACOA * PTAUAZ(JL,IKL) * PSEC(JL)
          ZCORCD = ZFACOC * PTAU(JL,KNU,IKL) * PSEC(JL)
          ZR21(JL) = EXP(-ZCORAE   )
          ZR22(JL) = EXP(-ZCORCD   )
          ZSS1(JL) = PCLD(JL,IKL)*(1.0-ZR21(JL)*ZR22(JL))
     &     + (1.0-PCLD(JL,IKL))*(1.0-ZR21(JL))
          ZCLEQ(JL,IKL) = ZSS1(JL)

          IF (NOVLP.EQ.1) THEN
!* maximum-random      
            ZCLEAR(JL) = ZCLEAR(JL)
     &       *(1.0-MAX(ZSS1(JL),ZCLOUD(JL)))
     &       /(1.0-MIN(ZCLOUD(JL),1.-REPSEC))
            ZC1I(JL,IKL) = 1.0 - ZCLEAR(JL)
            ZCLOUD(JL) = ZSS1(JL)
          ELSEIF (NOVLP.EQ.2) THEN
!* maximum
            ZCLOUD(JL) = MAX( ZSS1(JL) , ZCLOUD(JL) )
            ZC1I(JL,IKL) = ZCLOUD(JL)
          ELSEIF (NOVLP.EQ.3) THEN
!* random
            ZCLEAR(JL) = ZCLEAR(JL)*(1.0 - ZSS1(JL))
            ZCLOUD(JL) = 1.0 - ZCLEAR(JL)
            ZC1I(JL,IKL) = ZCLOUD(JL)
          ENDIF                  
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         3.    REFLECTIVITY/TRANSMISSIVITY FOR PURE SCATTERING
!                -----------------------------------------------


      DO JL = KIDIA,KFDIA
        PRAY1(JL,KLEV+1) = 0.
        PRAY2(JL,KLEV+1) = 0.
        PREFZ(JL,2,1) = PALBD(JL,KNU)
        PREFZ(JL,1,1) = PALBD(JL,KNU)
        PTRA1(JL,KLEV+1) = 1.
        PTRA2(JL,KLEV+1) = 1.
      ENDDO

      DO JK = 2 , KLEV+1
        JKM1 = JK-1
        DO JL = KIDIA,KFDIA
          ZRNEB(JL)= PCLD(JL,JKM1)
          ZRE1(JL)=0.
          ZTR1(JL)=0.
          ZRE2(JL)=0.
          ZTR2(JL)=0.


!     ------------------------------------------------------------------

!*         3.1  EQUIVALENT ZENITH ANGLE
!               -----------------------


          ZMUE = (1.-ZC1I(JL,JK)) * PSEC(JL)
     &     + ZC1I(JL,JK) * 1.66
          PRMUE(JL,JK) = 1./ZMUE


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


!     ------------------------------------------------------------------

!*         3.3  EFFECT OF CLOUD LAYER
!               ---------------------


          ZW(JL) = POMEGA(JL,KNU,JKM1)
          ZTO1(JL) = PTAU(JL,KNU,JKM1)/ZW(JL)
     &     + PTAUAZ(JL,JKM1)/PPIZAZ(JL,JKM1)
          ZR21(JL) = PTAU(JL,KNU,JKM1) + PTAUAZ(JL,JKM1)
          ZR22(JL) = PTAU(JL,KNU,JKM1) / ZR21(JL)
          ZGG(JL) = ZR22(JL) * PCG(JL,KNU,JKM1)
     &     + (1. - ZR22(JL)) * PCGAZ(JL,JKM1)
          IF (ZW(JL).EQ.1. .AND. PPIZAZ(JL,JKM1).EQ.1.) THEN
            ZW(JL)=1.
          ELSE   
            ZW(JL) = ZR21(JL) / ZTO1(JL)
          ENDIF   
          ZREF(JL) = PREFZ(JL,1,JKM1)
          ZRMUZ(JL) = PRMUE(JL,JK)
        ENDDO

        CALL SWDE ( KIDIA, KFDIA , KLON
     &   , ZGG  , ZREF  , ZRMUZ , ZTO1 , ZW
     &   , ZRE1 , ZRE2  , ZTR1  , ZTR2      )

        DO JL = KIDIA,KFDIA

          PREFZ(JL,1,JK) = (1.-ZRNEB(JL)) * (PRAY1(JL,JKM1)
     &     + PREFZ(JL,1,JKM1) * PTRA1(JL,JKM1)
     &     * PTRA2(JL,JKM1)
     &     / (1.-PRAY2(JL,JKM1)*PREFZ(JL,1,JKM1)))
     &     + ZRNEB(JL) * ZRE2(JL)

          ZTR(JL,1,JKM1) = ZRNEB(JL) * ZTR2(JL) + (PTRA1(JL,JKM1)
     &     / (1.-PRAY2(JL,JKM1)*PREFZ(JL,1,JKM1)))
     &     * (1.-ZRNEB(JL))

          PREFZ(JL,2,JK) = (1.-ZRNEB(JL)) * (PRAY1(JL,JKM1)
     &     + PREFZ(JL,2,JKM1) * PTRA1(JL,JKM1)
     &     * PTRA2(JL,JKM1) )
     &     + ZRNEB(JL) * ZRE1(JL)

          ZTR(JL,2,JKM1) = ZRNEB(JL) * ZTR1(JL)
     &     + PTRA1(JL,JKM1) * (1.-ZRNEB(JL))

        ENDDO
      ENDDO
      DO JL = KIDIA,KFDIA
        ZMUE = (1.-ZC1I(JL,1))*PSEC(JL)+ZC1I(JL,1)*1.66
        PRMUE(JL,1)=1./ZMUE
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
          IKL = KLEV+1 - JK
          IKLP1 = IKL + 1
          DO JL = KIDIA,KFDIA
            ZRE11= PRJ(JL,JAJ,IKLP1) * ZTR(JL,  1,IKL)
            PRJ(JL,JAJ,IKL) = ZRE11
            PRK(JL,JAJ,IKL) = ZRE11 * PREFZ(JL,  1,IKL)
          ENDDO
        ENDDO

      ELSE

        DO JAJ = 1 , 2
          DO JL = KIDIA,KFDIA
            PRJ(JL,JAJ,KLEV+1) = 1.
            PRK(JL,JAJ,KLEV+1) = PREFZ(JL,JAJ,KLEV+1)
          ENDDO

          DO JK = 1 , KLEV
            IKL = KLEV+1 - JK
            IKLP1 = IKL + 1
            DO JL = KIDIA,KFDIA
              ZRE11= PRJ(JL,JAJ,IKLP1) * ZTR(JL,JAJ,IKL)
              PRJ(JL,JAJ,IKL) = ZRE11
              PRK(JL,JAJ,IKL) = ZRE11 * PREFZ(JL,JAJ,IKL)
            ENDDO
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWR
