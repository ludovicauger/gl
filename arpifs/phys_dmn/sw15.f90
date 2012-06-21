      SUBROUTINE SW15 ( KIDIA,KFDIA,KLON,KTDIA,KLEV
     &              , KAER
     &              , PSCT , PCARDI, PPSOL , PALBD, PALBP , PWV, PQS
     &              , PRMU0, PCG   , PCLDSW, PDP  , POMEGA, POZ, PPMB
     &              , PTAU , PTAVE , PAER
     &              , PHEAT, PFDOWN, PFUP  
     &              , PCHEAT, PCDOWN, PCUP  
     &              , PFDNN, PFDNV , PFUPN, PFUPV 
     &              , PFDNNC,PFDNVC, PFUPNC,PFUPVC )

!**** *SW* - COMPUTES THE SHORTWAVE RADIATION FLUXES.
!****        FROZEN VERSION (CYCLE 15) OF SW

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SHORTWAVE RADIATION FLUXES IN TWO
!     SPECTRAL INTERVALS FOLLOWING FOUQUART AND BONNEL (1980).

!**   INTERFACE.
!     ----------

!          *SW* IS CALLED FROM *RADLSW*


!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!          1. COMPUTES ABSORBER AMOUNTS                 (SWU)
!          2. COMPUTES FLUXES IN 1ST SPECTRAL INTERVAL  (SW1S)
!          3. COMPUTES FLUXES IN 2ND SPECTRAL INTERVAL  (SW2S)

!     EXTERNALS.
!     ----------

!          *SWU*, *SW1S*, *SW2S*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 89-07-14 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------


      USE YOMRDU15 , ONLY : RCDAY15

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PPSOL(KLON), PAER(KLON,KLEV,5),PRMU0(KLON)
     &  ,  PWV(KLON,KLEV),PQS(KLON,KLEV)

      REAL PALBD(KLON,2)     , PALBP(KLON,2)
     &  ,  PCG(KLON,2,KLEV) , PCLDSW(KLON,KLEV)
     &  ,  PDP(KLON,KLEV)   , POMEGA(KLON,2,KLEV), POZ(KLON,KLEV)
     &  ,  PPMB(KLON,KLEV+1), PTAU(KLON,2,KLEV), PTAVE(KLON,KLEV)

      REAL PCHEAT(KLON,KLEV),PCDOWN(KLON,KLEV+1),PCUP(KLON,KLEV+1)
      REAL PHEAT(KLON,KLEV),PFDOWN(KLON,KLEV+1),PFUP(KLON,KLEV+1)
     &  ,  PFUPV(KLON) ,PFUPN(KLON) ,PFDNV(KLON) ,PFDNN(KLON)
     &  ,  PFUPVC(KLON),PFUPNC(KLON),PFDNVC(KLON),PFDNNC(KLON)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZAKI(KLON,2)     
     &  ,  ZCLD(KLON,KLEV) , ZCLEAR(KLON) 
     &  ,  ZDSIG(KLON,KLEV), ZFACT(KLON)
     &  ,  ZFD(KLON,KLEV+1), ZFDOWN(KLON,KLEV+1)
     &  ,  ZFDC(KLON,KLEV+1), ZFDOWNC(KLON,KLEV+1)
     &  ,  ZFU(KLON,KLEV+1) , ZFUP(KLON,KLEV+1)
     &  ,  ZFUC(KLON,KLEV+1), ZFUPC(KLON,KLEV+1)
     &  ,  ZRMU(KLON), ZSEC(KLON)
     &  ,  ZUD(KLON,5,KLEV+1)

!     ------------------------------------------------------------------

!*         1.     ABSORBER AMOUNTS AND OTHER USEFUL QUANTITIES
!                 --------------------------------------------


      CALL SWU15 ( KIDIA,KFDIA ,KLON ,KLEV,KAER
     &         , PSCT ,PCARDI,PCLDSW,POZ  ,PPMB ,PPSOL
     &         , PRMU0,PTAVE ,PWV
     &         , ZAKI ,ZCLD  ,ZCLEAR,ZDSIG,ZFACT,ZRMU,ZSEC,ZUD )


!     ------------------------------------------------------------------

!*         2.     FIRST SPECTRAL INTERVAL (0.25-0.68 MICRON)
!                 ----------------------- ------------------


      INU = 1

      CALL SW1S15 ( KIDIA , KFDIA, KLON, KLEV, KAER  , INU
     &  ,  PAER , PALBD , PALBP, PCG  , ZCLD , ZCLEAR, PCLDSW
     &  ,  ZDSIG, POMEGA, POZ  , ZRMU , ZSEC , PTAU  , ZUD  
     &  ,  ZFD  , ZFU   , ZFDC , ZFUC                         )


!     ------------------------------------------------------------------

!*         3.     SECOND SPECTRAL INTERVAL (0.68-4.00 MICRON)
!                 -------------------------------------------


      INU = 2

      CALL SW2S15 ( KIDIA, KFDIA, KLON, KLEV, KAER, INU
     &  ,  PAER  ,ZAKI , PALBD, PALBP, PCG  , ZCLD, ZCLEAR, PCLDSW
     &  ,  ZDSIG ,POMEGA,POZ  , ZRMU , ZSEC , PTAU, ZUD      
     &  ,  PWV   ,PQS
     &  ,  ZFDOWN,ZFUP  ,ZFDOWNC,ZFUPC                            )


!     ------------------------------------------------------------------

!*         4.     FILL THE DIAGNOSTIC ARRAYS
!                 --------------------------


      DO JL = KIDIA,KFDIA
        PFDNN(JL)=ZFDOWN(JL,1)*ZFACT(JL)
        PFDNV(JL)=ZFD(JL,1)*ZFACT(JL)
        PFUPN(JL)=ZFUP(JL,KLEV+1)*ZFACT(JL)
        PFUPV(JL)=ZFU(JL,KLEV+1)*ZFACT(JL)

        PFDNNC(JL)=ZFDOWNC(JL,1)*ZFACT(JL)
        PFDNVC(JL)=ZFDC(JL,1)*ZFACT(JL)
        PFUPNC(JL)=ZFUPC(JL,KLEV+1)*ZFACT(JL)
        PFUPVC(JL)=ZFUC(JL,KLEV+1)*ZFACT(JL)
      ENDDO

      DO JK = 1 , KLEV+1
        DO JL = KIDIA,KFDIA
          PFUP(JL,JK)   = (ZFUP(JL,JK)   + ZFU(JL,JK)) * ZFACT(JL)
          PFDOWN(JL,JK) = (ZFDOWN(JL,JK) + ZFD(JL,JK)) * ZFACT(JL)
          PCUP(JL,JK)   = (ZFUPC(JL,JK)   + ZFUC(JL,JK)) * ZFACT(JL)
          PCDOWN(JL,JK) = (ZFDOWNC(JL,JK) + ZFDC(JL,JK)) * ZFACT(JL)
        ENDDO
      ENDDO

      DO JKL = 1 , KLEV
        JK = KLEV+1 - JKL
        DO JL = KIDIA,KFDIA
          ZDFNET = PFUP(JL,JK+1) - PFDOWN(JL,JK+1)
     &     -PFUP(JL,JK  ) + PFDOWN(JL,JK  )
          PHEAT(JL,JK) = RCDAY15 * ZDFNET / PDP(JL,JKL)
          ZDFNET = PCUP(JL,JK+1) - PCDOWN(JL,JK+1)
     &     -PCUP(JL,JK  ) + PCDOWN(JL,JK  )
          PCHEAT(JL,JK) = RCDAY15 * ZDFNET / PDP(JL,JKL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------


      RETURN
      END SUBROUTINE SW15
