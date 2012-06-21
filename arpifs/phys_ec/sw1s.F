      SUBROUTINE SW1S    ( KIDIA, KFDIA, KLON, KLEV , KAER , KNU
     &  ,  PAER  , PALBD , PALBP, PCG  , PCLD , PCLEAR, PCLDSW
     &  ,  PDSIG , POMEGA, POZ  , PRMU , PSEC , PTAU  , PUD  
     &  ,  PFD   , PFU   , PFDC , PFUC                            )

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

!          1. COMPUTES UPWARD AND DOWNWARD FLUXES CORRESPONDING TO
!     CONTINUUM SCATTERING
!          2. MULTIPLY BY OZONE TRANSMISSION FUNCTION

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
!     ------------------------------------------------------------------


      USE YOESW    , ONLY : RRAY     ,RSUN

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAER(KLON,KLEV,5), PALBD(KLON,2)     , PALBP(KLON,2)
     &  ,  PCG(KLON,2,KLEV)  
     &  ,  PCLD(KLON,KLEV)  , PCLDSW(KLON,KLEV), PCLEAR(KLON)
     &  ,  PDSIG(KLON,KLEV)
     &  ,  POMEGA(KLON,2,KLEV), POZ(KLON,KLEV)
     &  ,  PRMU(KLON)        , PSEC(KLON)
     &  ,  PTAU(KLON,2,KLEV), PUD(KLON,5,KLEV+1)

      REAL PFD(KLON,KLEV+1),PFU(KLON,KLEV+1)
      REAL PFDC(KLON,KLEV+1),PFUC(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      INTEGER IIND(4)

      REAL ZCGAZ(KLON,KLEV) 
     &  ,  ZDIFF(KLON)        , ZDIRF(KLON)        
     &  ,  ZPIZAZ(KLON,KLEV)
     &  ,  ZRAYL(KLON), ZRAY1(KLON,KLEV+1), ZRAY2(KLON,KLEV+1)
     &  ,  ZREFZ(KLON,2,KLEV+1)
     &  ,  ZRJ(KLON,6,KLEV+1), ZRJ0(KLON,6,KLEV+1)
     &  ,  ZRK(KLON,6,KLEV+1), ZRK0(KLON,6,KLEV+1)
     &  ,  ZRMUE(KLON,KLEV+1), ZRMU0(KLON,KLEV+1)
     &  ,  ZR(KLON,4)
     &  ,  ZTAUAZ(KLON,KLEV)
     &  ,  ZTRA1(KLON,KLEV+1), ZTRA2(KLON,KLEV+1)
     &  ,  ZW(KLON,4)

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


      CALL SWCLR ( KIDIA , KFDIA , KLON, KLEV, KAER , KNU
     &  , PAER   , PALBP , PDSIG , ZRAYL, PSEC
     &  , ZCGAZ  , ZPIZAZ, ZRAY1 , ZRAY2, ZREFZ, ZRJ0
     &  , ZRK0   , ZRMU0 , ZTAUAZ, ZTRA1, ZTRA2             )


!*         2.2   CLOUDY FRACTION OF THE COLUMN
!                -----------------------------


      CALL SWR ( KIDIA ,KFDIA ,KLON ,KLEV ,KAER ,KNU
     &  , PALBD ,PCG   ,PCLD  ,PDSIG ,POMEGA,PSEC ,PTAU
     &  , ZCGAZ ,ZPIZAZ,ZRAY1 ,ZRAY2 ,ZREFZ ,ZRJ  ,ZRK,ZRMUE
     &  , ZTAUAZ,ZTRA1 ,ZTRA2                                  )


!     ------------------------------------------------------------------

!*         3.    OZONE ABSORPTION
!                ----------------


      IIND(1)=1
      IIND(2)=3
      IIND(3)=1
      IIND(4)=3


!*         3.1   DOWNWARD FLUXES
!                ---------------


      JAJ = 2

      DO JL = KIDIA,KFDIA
        ZW(JL,1)=0.
        ZW(JL,2)=0.
        ZW(JL,3)=0.
        ZW(JL,4)=0.
        PFD(JL,KLEV+1)=((1.-PCLEAR(JL))*ZRJ(JL,JAJ,KLEV+1)
     &   + PCLEAR(JL) *ZRJ0(JL,JAJ,KLEV+1)) * RSUN(KNU)
        PFDC(JL,KLEV+1) = ZRJ0(JL,JAJ,KLEV+1) * RSUN(KNU)
      ENDDO
      DO JK = 1 , KLEV
        IKL = KLEV+1-JK
        DO JL = KIDIA,KFDIA
          ZW(JL,1)=ZW(JL,1)+PUD(JL,1,IKL)/ZRMUE(JL,IKL)
          ZW(JL,2)=ZW(JL,2)+POZ(JL,  IKL)/ZRMUE(JL,IKL)
          ZW(JL,3)=ZW(JL,3)+PUD(JL,1,IKL)/ZRMU0(JL,IKL)
          ZW(JL,4)=ZW(JL,4)+POZ(JL,  IKL)/ZRMU0(JL,IKL)
        ENDDO

        CALL SWTT1 ( KIDIA, KFDIA, KLON, KNU, 4
     &   , IIND 
     &   , ZW  
     &   , ZR                          )

        DO JL = KIDIA,KFDIA
          ZDIFF(JL) = ZR(JL,1)*ZR(JL,2)*ZRJ(JL,JAJ,IKL)
          ZDIRF(JL) = ZR(JL,3)*ZR(JL,4)*ZRJ0(JL,JAJ,IKL)
          PFD(JL,IKL) = ((1.-PCLEAR(JL)) * ZDIFF(JL)
     &     +PCLEAR(JL)  * ZDIRF(JL)) * RSUN(KNU)
          PFDC(JL,IKL) = ZDIRF(JL) * RSUN(KNU)
        ENDDO
      ENDDO


!*         3.2   UPWARD FLUXES
!                -------------


      DO JL = KIDIA,KFDIA
        PFU(JL,1) = ((1.-PCLEAR(JL))*ZDIFF(JL)*PALBD(JL,KNU)
     &   + PCLEAR(JL) *ZDIRF(JL)*PALBP(JL,KNU))
     &   * RSUN(KNU)
        PFUC(JL,1) = ZDIRF(JL) * PALBP(JL,KNU) * RSUN(KNU)
      ENDDO

      DO JK = 2 , KLEV+1
        IKM1=JK-1
        DO JL = KIDIA,KFDIA
          ZW(JL,1)=ZW(JL,1)+PUD(JL,1,IKM1)*1.66
          ZW(JL,2)=ZW(JL,2)+POZ(JL,  IKM1)*1.66
          ZW(JL,3)=ZW(JL,3)+PUD(JL,1,IKM1)*1.66
          ZW(JL,4)=ZW(JL,4)+POZ(JL,  IKM1)*1.66
        ENDDO

        CALL SWTT1 ( KIDIA, KFDIA, KLON, KNU, 4
     &   , IIND
     &   , ZW  
     &   , ZR                          )

        DO JL = KIDIA,KFDIA
          ZDIFF(JL) = ZR(JL,1)*ZR(JL,2)*ZRK(JL,JAJ,JK)
          ZDIRF(JL) = ZR(JL,3)*ZR(JL,4)*ZRK0(JL,JAJ,JK)
          PFU(JL,JK) = ((1.-PCLEAR(JL)) * ZDIFF(JL)
     &     +PCLEAR(JL)  * ZDIRF(JL)) * RSUN(KNU)
          PFUC(JL,JK) = ZDIRF(JL) * RSUN(KNU)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SW1S
