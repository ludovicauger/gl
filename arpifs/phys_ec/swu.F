!OPTIONS XOPT(HSFUN)
      SUBROUTINE SWU   
     &  ( KIDIA, KFDIA , KLON  , KLEV
     &  , PSCT , PCARDI, PCLDSW, PPMB , PPSOL, PRMU0, PTAVE, PWV
     &  , PAKI , PCLD  , PCLEAR, PDSIG, PFACT, PRMU , PSEC , PUD
     &  )

!**** *SWU* - SHORTWAVE RADIATION, ABSORBER AMOUNTS

!     PURPOSE.
!     --------
!           COMPUTES THE ABSORBER AMOUNTS USED IN SHORTWAVE RADIATION
!     CALCULATIONS

!**   INTERFACE.
!     ----------
!          *SWU* IS CALLED BY *SW*


!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!          1. COMPUTES ABSORBER AMOUNTS WITH TEMPERATURE AND PRESSURE
!     SCALING.

!     EXTERNALS.
!     ----------

!          *SWTT*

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
!     ------------------------------------------------------------------


      USE YOECLD   , ONLY : REPSEC
      USE YOERAD   , ONLY : NOVLP    ,NSW
      USE YOERDU   , ONLY : REPSCQ
      USE YOESW    , ONLY : RPDH1    ,RPDU1    ,RPNH     ,RPNU     ,
     &            RTDH2O   ,RTDUMG   ,RTH2O    ,RTUMG

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PCLDSW(KLON,KLEV), PPMB(KLON,KLEV+1), PPSOL(KLON)
     &  ,  PRMU0(KLON)      , PTAVE(KLON,KLEV) , PWV(KLON,KLEV)

      REAL PAKI(KLON,2,NSW)
     &  ,  PCLD(KLON,KLEV)  , PCLEAR(KLON)
     &  ,  PDSIG(KLON,KLEV) , PFACT(KLON)      , PRMU(KLON)
     &  ,  PSEC(KLON)       , PUD(KLON,5,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      INTEGER IIND(2)
      REAL ZC1J(KLON,KLEV+1),ZCLEAR(KLON),ZCLOUD(KLON)
     &  ,  ZN175(KLON), ZN190(KLON), ZO175(KLON)
     &  ,  ZO190(KLON), ZSIGN(KLON)
     &  ,  ZR(KLON,2) , ZSIGO(KLON), ZUD(KLON,2)

!     ------------------------------------------------------------------

!*         1.     COMPUTES AMOUNTS OF ABSORBERS
!                 -----------------------------


      IIND(1)=1
      IIND(2)=2


!*         1.1    INITIALIZES QUANTITIES
!                 ----------------------


      DO JL = KIDIA,KFDIA
        PUD(JL,1,KLEV+1)=0.
        PUD(JL,2,KLEV+1)=0.
        PUD(JL,3,KLEV+1)=0.
        PUD(JL,4,KLEV+1)=0.
        PUD(JL,5,KLEV+1)=0.
        PFACT(JL)= PRMU0(JL) * PSCT
!- already accounted for in RADINT      
!      PRMU(JL)=SQRT(1224.* PRMU0(JL) * PRMU0(JL) + 1.) / 35.
        PRMU(JL)=PRMU0(JL)
        PSEC(JL)=1./PRMU(JL)
        ZC1J(JL,KLEV+1)=0.
      ENDDO

!*          1.3    AMOUNTS OF ABSORBERS
!                  --------------------


      DO JL= KIDIA,KFDIA
        ZUD(JL,1) = 0.
        ZUD(JL,2) = 0.
        ZO175(JL) = PPSOL(JL)** RPDU1
        ZO190(JL) = PPSOL(JL)** RPDH1
        ZSIGO(JL) = PPSOL(JL)
        ZCLEAR(JL)=1.
        ZCLOUD(JL)=0.
      ENDDO

      DO JK = 1 , KLEV
        JKP1 = JK + 1
        JKL = KLEV+1 - JK
        JKLP1 = JKL+1
        DO JL = KIDIA,KFDIA
          ZRTH=(RTH2O/PTAVE(JL,JK))**RTDH2O
          ZRTU=(RTUMG/PTAVE(JL,JK))**RTDUMG
          ZWH2O = MAX (PWV(JL,JKL) , REPSCQ )
          ZSIGN(JL) = 100. * PPMB(JL,JKP1)
          PDSIG(JL,JK) = (ZSIGO(JL) - ZSIGN(JL))/PPSOL(JL)
          ZN175(JL) = ZSIGN(JL) ** RPDU1
          ZN190(JL) = ZSIGN(JL) ** RPDH1
          ZDSCO2 = ZO175(JL) - ZN175(JL)
          ZDSH2O = ZO190(JL) - ZN190(JL)
          PUD(JL,1,JK) = RPNH * ZDSH2O * ZWH2O  * ZRTH
          PUD(JL,2,JK) = RPNU * ZDSCO2 * PCARDI * ZRTU
          ZFPPW=1.6078*ZWH2O/(1.+0.608*ZWH2O)
          PUD(JL,4,JK)=PUD(JL,1,JK)*ZFPPW
          PUD(JL,5,JK)=PUD(JL,1,JK)*(1.-ZFPPW)
          ZUD(JL,1) = ZUD(JL,1) + PUD(JL,1,JK)
          ZUD(JL,2) = ZUD(JL,2) + PUD(JL,2,JK)
          ZSIGO(JL) = ZSIGN(JL)
          ZO175(JL) = ZN175(JL)
          ZO190(JL) = ZN190(JL)

          IF (NOVLP.EQ.1) THEN
            ZCLEAR(JL)=ZCLEAR(JL)
     &       *(1.-MAX(PCLDSW(JL,JKL),ZCLOUD(JL)))
     &       /(1.-MIN(ZCLOUD(JL),1.-REPSEC))
            ZC1J(JL,JKL)= 1.0 - ZCLEAR(JL)    
            ZCLOUD(JL) = PCLDSW(JL,JKL)
          ELSEIF (NOVLP.EQ.2) THEN
            ZCLOUD(JL) = MAX(PCLDSW(JL,JKL),ZCLOUD(JL))
            ZC1J(JL,JKL) = ZCLOUD(JL)
          ELSEIF (NOVLP.EQ.3) THEN
            ZCLEAR(JL) = ZCLEAR(JL)*(1.-PCLDSW(JL,JKL))
            ZCLOUD(JL) = 1.0 - ZCLEAR(JL)
            ZC1J(JL,JKL) = ZCLOUD(JL)
          ENDIF   
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        PCLEAR(JL)=1.-ZC1J(JL,1)
      ENDDO
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          IF (PCLEAR(JL).LT.1.) THEN
            PCLD(JL,JK)=PCLDSW(JL,JK)/(1.-PCLEAR(JL))
          ELSE
            PCLD(JL,JK)=0.
          ENDIF
        ENDDO
      ENDDO


!*         1.4    COMPUTES CLEAR-SKY GREY ABSORPTION COEFFICIENTS
!                 -----------------------------------------------


      DO JA = 1,2
        DO JL = KIDIA,KFDIA
          ZUD(JL,JA) = ZUD(JL,JA) * PSEC(JL)
        ENDDO
      ENDDO

      DO JNU= 2,NSW

        CALL SWTT1 ( KIDIA,KFDIA,KLON, JNU, 2, IIND
     &   , ZUD
     &   , ZR                            )

        DO JA = 1,2
          DO JL = KIDIA,KFDIA
            PAKI(JL,JA,JNU) = -LOG( ZR(JL,JA) ) / ZUD(JL,JA)
          ENDDO
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SWU
