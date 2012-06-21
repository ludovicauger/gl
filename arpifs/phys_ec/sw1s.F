      SUBROUTINE SW1S
     & ( KIDIA , KFDIA , KLON , KLEV , KAER , KNU
     & , PAER  , PALBD , PALBP, PCG  , PCLD , PCLEAR
     & , PDSIG , POMEGA, POZ  , PRMU , PSEC , PTAU  , PUD  
     & , PFD   , PFU   , PCD  , PCU                             )

!**** *SW1S* - SHORTWAVE RADIATION, FIRST SPECTRAL INTERVAL

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SHORTWAVE RADIATION FLUXES IN TWO
!     SPECTRAL INTERVALS FOLLOWING FOUQUART AND BONNEL (1980).

!**   INTERFACE.
!     ----------

!          *SW1S* IS CALLED FROM *SW*.


!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!          1. COMPUTES QUANTITIES FOR THE CLEAR-SKY FRACTION OF THE
!     COLUMN
!          2. COMPUTES UPWARD AND DOWNWARD FLUXES CORRESPONDING TO
!     CONTINUUM SCATTERING
!          3. MULTIPLY BY OZONE TRANSMISSION FUNCTION

!     EXTERNALS.
!     ----------

!          *SWCLR*, *SWR*, *SWTT*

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
!        94-11-15   J.-J. MORCRETTE    DIRECT/DIFFUSE ALBEDO
!        96-01-15   J.-J. MORCRETTE    SW in nsw SPECTRAL INTERVALS 
!     ------------------------------------------------------------------


      USE YOESW    , ONLY : RRAY     ,RSUN
      USE YOERAD   , ONLY : NSW

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAER(KLON,KLEV,5)
     &  ,  PALBD(KLON,NSW)      , PALBP(KLON,NSW)
     &  ,  PCG(KLON,NSW,KLEV)   , PCLD(KLON,KLEV) 
     &  ,  PCLEAR(KLON)
     &  ,  PDSIG(KLON,KLEV)
     &  ,  POMEGA(KLON,NSW,KLEV), POZ(KLON,KLEV)
     &  ,  PRMU(KLON)           , PSEC(KLON)
     &  ,  PTAU(KLON,NSW,KLEV)  , PUD(KLON,5,KLEV+1)

      REAL PFD(KLON,KLEV+1)     , PFU(KLON,KLEV+1)
     &  ,  PCD(KLON,KLEV+1)     , PCU(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      INTEGER IIND(6)

      REAL ZCGAZ(KLON,KLEV) 
     &  ,  ZDIFF(KLON)        , ZDIRF(KLON)        
     &  ,  ZPIZAZ(KLON,KLEV)
     &  ,  ZRAYL(KLON), ZRAY1(KLON,KLEV+1), ZRAY2(KLON,KLEV+1)
     &  ,  ZREFZ(KLON,2,KLEV+1)
     &  ,  ZRJ(KLON,6,KLEV+1), ZRJ0(KLON,6,KLEV+1)
     &  ,  ZRK(KLON,6,KLEV+1), ZRK0(KLON,6,KLEV+1)
     &  ,  ZRMUE(KLON,KLEV+1), ZRMU0(KLON,KLEV+1)
     &  ,  ZR(KLON,6)
     &  ,  ZTAUAZ(KLON,KLEV)
     &  ,  ZTRA1(KLON,KLEV+1), ZTRA2(KLON,KLEV+1)
     &  ,  ZW(KLON,6)

!     ------------------------------------------------------------------

!*         1.     FIRST SPECTRAL INTERVAL (0.25-0.68 MICRON)
!                 ----------------------- ------------------



!*         1.1    OPTICAL THICKNESS FOR RAYLEIGH SCATTERING
!                 -----------------------------------------


      DO JL = KIDIA,KFDIA
        ZRAYL(JL) =  RRAY(KNU,1) + PRMU(JL) * (RRAY(KNU,2) + PRMU(JL)
     &   * (RRAY(KNU,3) + PRMU(JL) * (RRAY(KNU,4) + PRMU(JL)
     &   * (RRAY(KNU,5) + PRMU(JL) *  RRAY(KNU,6)       ))))
      ENDDO


!     ------------------------------------------------------------------

!*         2.    CONTINUUM SCATTERING CALCULATIONS
!                ---------------------------------


!*         2.1   CLEAR-SKY FRACTION OF THE COLUMN
!                --------------------------------


      CALL SWCLR 
     &  ( KIDIA  , KFDIA , KLON  , KLEV , KAER , KNU
     &  , PAER   , PALBP , PDSIG , ZRAYL, PSEC
     &  , ZCGAZ  , ZPIZAZ, ZRAY1 , ZRAY2, ZREFZ, ZRJ0
     &  , ZRK0   , ZRMU0 , ZTAUAZ, ZTRA1, ZTRA2             )


!*         2.2   CLOUDY FRACTION OF THE COLUMN
!                -----------------------------


      CALL SWR 
     &  ( KIDIA ,KFDIA ,KLON  ,KLEV  , KNU
     &  , PALBD ,PCG   ,PCLD  ,POMEGA, PSEC , PTAU
     &  , ZCGAZ ,ZPIZAZ,ZRAY1 ,ZRAY2 , ZREFZ, ZRJ  ,ZRK , ZRMUE
     &  , ZTAUAZ,ZTRA1 ,ZTRA2                                  )


!     ------------------------------------------------------------------

!*         3.    OZONE ABSORPTION
!                ----------------


      IIND(1)=1
      IIND(2)=2
      IIND(3)=3
      IIND(4)=1
      IIND(5)=2
      IIND(6)=3


!*         3.1   DOWNWARD FLUXES
!                ---------------


      JAJ = 2

      DO JL = KIDIA,KFDIA
        ZW(JL,1)=0.
        ZW(JL,2)=0.
        ZW(JL,3)=0.
        ZW(JL,4)=0.
        ZW(JL,5)=0.
        ZW(JL,6)=0.
        PFD(JL,KLEV+1)=((1.-PCLEAR(JL))*ZRJ(JL,JAJ,KLEV+1)
     &   + PCLEAR(JL) *ZRJ0(JL,JAJ,KLEV+1)) * RSUN(KNU)
        PCD(JL,KLEV+1)= ZRJ0(JL,JAJ,KLEV+1) * RSUN(KNU)
      ENDDO
      DO JK = 1 , KLEV
        IKL = KLEV+1-JK
        DO JL = KIDIA,KFDIA
          ZW(JL,1)=ZW(JL,1)+PUD(JL,1,IKL)/ZRMUE(JL,IKL)
          ZW(JL,2)=ZW(JL,2)+PUD(JL,2,IKL)/ZRMUE(JL,IKL)
          ZW(JL,3)=ZW(JL,3)+POZ(JL,  IKL)/ZRMUE(JL,IKL)
          ZW(JL,4)=ZW(JL,4)+PUD(JL,1,IKL)/ZRMU0(JL,IKL)
          ZW(JL,5)=ZW(JL,5)+PUD(JL,2,IKL)/ZRMU0(JL,IKL)
          ZW(JL,6)=ZW(JL,6)+POZ(JL,  IKL)/ZRMU0(JL,IKL)
        ENDDO

        CALL SWTT1 ( KIDIA, KFDIA, KLON, KNU, 6
     &   , IIND 
     &   , ZW  
     &   , ZR                          )

        DO JL = KIDIA,KFDIA
          ZDIFF(JL) = ZR(JL,1)*ZR(JL,2)*ZR(JL,3)*ZRJ(JL,JAJ,IKL)
          ZDIRF(JL) = ZR(JL,4)*ZR(JL,5)*ZR(JL,6)*ZRJ0(JL,JAJ,IKL)
          PFD(JL,IKL) = ((1.-PCLEAR(JL)) * ZDIFF(JL)
     &     +PCLEAR(JL)  * ZDIRF(JL)) * RSUN(KNU)
          PCD(JL,IKL) = ZDIRF(JL) * RSUN(KNU)
        ENDDO
      ENDDO


!*         3.2   UPWARD FLUXES
!                -------------


      DO JL = KIDIA,KFDIA
        PFU(JL,1) = ((1.-PCLEAR(JL))*ZDIFF(JL)*PALBD(JL,KNU)
     &   + PCLEAR(JL) *ZDIRF(JL)*PALBP(JL,KNU))
     &   * RSUN(KNU)
        PCU(JL,1) = ZDIRF(JL) * PALBP(JL,KNU) * RSUN(KNU)
      ENDDO

      DO JK = 2 , KLEV+1
        IKM1=JK-1
        DO JL = KIDIA,KFDIA
          ZW(JL,1)=ZW(JL,1)+PUD(JL,1,IKM1)*1.66
          ZW(JL,2)=ZW(JL,2)+PUD(JL,2,IKM1)*1.66
          ZW(JL,3)=ZW(JL,3)+POZ(JL,  IKM1)*1.66
          ZW(JL,4)=ZW(JL,4)+PUD(JL,1,IKM1)*1.66
          ZW(JL,5)=ZW(JL,5)+PUD(JL,2,IKM1)*1.66
          ZW(JL,6)=ZW(JL,6)+POZ(JL,  IKM1)*1.66
        ENDDO

        CALL SWTT1 ( KIDIA, KFDIA, KLON, KNU, 6
     &   , IIND
     &   , ZW  
     &   , ZR                          )

        DO JL = KIDIA,KFDIA
          ZDIFF(JL) = ZR(JL,1)*ZR(JL,2)*ZR(JL,3)*ZRK(JL,JAJ,JK)
          ZDIRF(JL) = ZR(JL,4)*ZR(JL,5)*ZR(JL,6)*ZRK0(JL,JAJ,JK)
          PFU(JL,JK) = ((1.-PCLEAR(JL)) * ZDIFF(JL)
     &     +PCLEAR(JL)  * ZDIRF(JL)) * RSUN(KNU)
          PCU(JL,JK) = ZDIRF(JL) * RSUN(KNU)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SW1S
