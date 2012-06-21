SUBROUTINE SW1SAD &
 &( KIDIA  , KFDIA  , KLON  , KLEV  , KAER  , KNU &

 &, PAER5  , PALBD5 , PALBP5, PCG5  , PCLD5 , PCLEAR5 &
 &, PDSIG5 , POMEGA5, POZ5  , PRMU5 , PSEC5 , PTAU5  , PUD5 &

 &, PFD5   , PFU5   , PCD5  , PCU5 &

 &, PAER  , PALBD , PALBP, PCG  , PCLD , PCLEAR &
 &, PDSIG , POMEGA, POZ  , PRMU , PSEC , PTAU  , PUD  &

 &, PFD   , PFU   , PCD  , PCU &
 &)

!**** *SW1SAD* - SHORTWAVE RADIATION, FIRST SPECTRAL INTERVAL
!                -> ADJOINT <-

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SHORTWAVE RADIATION FLUXES IN TWO
!     SPECTRAL INTERVALS FOLLOWING FOUQUART AND BONNEL (1980).

!**   INTERFACE.
!     ----------

!          *SW1SAD* IS CALLED FROM *SWAD*.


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

!          *SWCLR*  , *SWR*  , *SWTT*, *SWUVO3*,
!          *SWCLRAD*, *SWRAD*, *SWTTAD*, *SWUVOAD3*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-10-21
!        Modified : 99-05-17 M.Janiskova - code correction
!                 2000-02-24 M.Janiskova - adopted for revised aerosols
!                                          as in sw1s
!                 2002-05-07 M.Janiskova - adopted for 6 spectral intervals
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOESW    , ONLY : RRAY     ,RSUN
USE YOERAD   , ONLY : NSW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAER
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNU



!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: PAER5(KLON,6,KLEV)&
  &,  PALBD5(KLON,NSW)      , PALBP5(KLON,NSW)&
  &,  PCG5(KLON,NSW,KLEV)   , PCLD5(KLON,KLEV) &
  &,  PCLEAR5(KLON)&
  &,  PDSIG5(KLON,KLEV)&
  &,  POMEGA5(KLON,NSW,KLEV), POZ5(KLON,KLEV)&
  &,  PRMU5(KLON)           , PSEC5(KLON)&
  &,  PTAU5(KLON,NSW,KLEV)  , PUD5(KLON,5,KLEV+1)

REAL_B :: PFD5(KLON,KLEV+1) , PFU5(KLON,KLEV+1)&
  &,  PCD5(KLON,KLEV+1)     , PCU5(KLON,KLEV+1)

REAL_B :: PAER(KLON,6,KLEV)&
  &,  PALBD(KLON,NSW)       , PALBP(KLON,NSW)&
  &,  PCG(KLON,NSW,KLEV)    , PCLD(KLON,KLEV) &
  &,  PCLEAR(KLON)&
  &,  PDSIG(KLON,KLEV)&
  &,  POMEGA(KLON,NSW,KLEV) , POZ(KLON,KLEV)&
  &,  PRMU(KLON)            , PSEC(KLON)&
  &,  PTAU(KLON,NSW,KLEV)   , PUD(KLON,5,KLEV+1)

REAL_B :: PFD(KLON,KLEV+1)  , PFU(KLON,KLEV+1)&
  &,  PCD(KLON,KLEV+1)      , PCU(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

INTEGER_M :: IIND(6)

REAL_B :: ZCGAZ5(KLON,KLEV)&
  &,  ZDIFF5(KLON)         , ZDIRF5(KLON)        &
  &,  ZPIZAZ5(KLON,KLEV)&
  &,  ZRAYL5(KLON)&
  &,  ZRAY15(KLON,KLEV+1)  , ZRAY015(KLON,KLEV+1)&
  &,  ZRAY25(KLON,KLEV+1)  , ZRAY025(KLON,KLEV+1)&
  &,  ZREFZ5(KLON,2,KLEV+1), ZREFZ05(KLON,2,KLEV+1)&
  &,  ZRJ5(KLON,6,KLEV+1)  , ZRJ05(KLON,6,KLEV+1)&
  &,  ZRK5(KLON,6,KLEV+1)  , ZRK05(KLON,6,KLEV+1)&
  &,  ZRMUE5(KLON,KLEV+1)  , ZRMU05(KLON,KLEV+1)&
  &,  ZR5(KLON,6)&
  &,  ZTAUAZ5(KLON,KLEV)&
  &,  ZTRA15(KLON,KLEV+1)  , ZTRA015(KLON,KLEV+1)&
  &,  ZTRA25(KLON,KLEV+1)  , ZTRA025(KLON,KLEV+1)&
  &,  ZTRCLD5(KLON)        , ZTRCLR5(KLON)&
  &,  ZW5(KLON,6), ZO5(KLON,2), ZT5(KLON,2)

REAL_B ::&
  &   ZDW5(KLON,6,KLEV+1)  , ZDR5(KLON,6,KLEV+1) &
  &,  ZUW5(KLON,6,KLEV+1)  , ZUR5(KLON,6,KLEV+1) &
  &,  ZDO5(KLON,2,KLEV+1)  , ZDT5(KLON,2,KLEV+1) &
  &,  ZUO5(KLON,2,KLEV+1)  , ZUT5(KLON,2,KLEV+1) &
  &,  ZDDIFF5(KLON,KLEV+1) , ZDDIRF5(KLON,KLEV+1)&
  &,  ZUDIFF5(KLON,KLEV+1) , ZUDIRF5(KLON,KLEV+1)

REAL_B :: ZCGAZ(KLON,KLEV)&
  &,  ZDIFF(KLON)          , ZDIRF(KLON)        &
  &,  ZPIZAZ(KLON,KLEV)&
  &,  ZRAYL(KLON)&
  &,  ZRAY1(KLON,KLEV+1)   , ZRAY01(KLON,KLEV+1)&
  &,  ZRAY2(KLON,KLEV+1)   , ZRAY02(KLON,KLEV+1)&
  &,  ZREFZ(KLON,2,KLEV+1) , ZREFZ0(KLON,2,KLEV+1)&
  &,  ZRJ(KLON,6,KLEV+1)   , ZRJ0(KLON,6,KLEV+1)&
  &,  ZRK(KLON,6,KLEV+1)   , ZRK0(KLON,6,KLEV+1)&
  &,  ZRMUE(KLON,KLEV+1)   , ZRMU0(KLON,KLEV+1)&
  &,  ZR(KLON,6)&
  &,  ZTAUAZ(KLON,KLEV)&
  &,  ZTRA1(KLON,KLEV+1)   , ZTRA01(KLON,KLEV+1)&
  &,  ZTRA2(KLON,KLEV+1)   , ZTRA02(KLON,KLEV+1)&
  &,  ZW(KLON,6), ZO(KLON,2), ZT(KLON,2)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, IKM1, JAJ, JK, JL


!     ------------------------------------------------------------------

!*         1.     FIRST SPECTRAL INTERVAL (0.25-0.68 MICRON)
!                 ----------------------- ------------------

! 100 CONTINUE


!*         1.1    OPTICAL THICKNESS FOR RAYLEIGH SCATTERING
!                 -----------------------------------------

! 110 CONTINUE

DO JL = KIDIA,KFDIA
  ZRAYL5(JL) =  RRAY(KNU,1) + PRMU5(JL) * (RRAY(KNU,2) + PRMU5(JL)&
   &* (RRAY(KNU,3) + PRMU5(JL) * (RRAY(KNU,4) + PRMU5(JL)&
   &* (RRAY(KNU,5) + PRMU5(JL) *  RRAY(KNU,6)        ))))
ENDDO


!     ------------------------------------------------------------------

!*         2.    CONTINUUM SCATTERING CALCULATIONS
!                ---------------------------------

! 200 CONTINUE

!*         2.1   CLEAR-SKY FRACTION OF THE COLUMN
!                --------------------------------

! 210 CONTINUE


CALL SWCLR &
 &( KIDIA , KFDIA  , KLON   , KLEV   , KAER   , KNU &

 &, PAER5 , PALBP5 , PDSIG5 , ZRAYL5 , PSEC5 &

 &, ZCGAZ5, ZPIZAZ5, ZRAY015, ZRAY025, ZREFZ05, ZRJ05 &
 &, ZRK05 , ZRMU05 , ZTAUAZ5, ZTRA015, ZTRA025, ZTRCLR5 &
 &)


!*         2.2   CLOUDY FRACTION OF THE COLUMN
!                -----------------------------

! 220 CONTINUE

CALL SWR &
 &( KIDIA  ,KFDIA  ,KLON   ,KLEV   , KNU &

 &, PALBD5 ,PCG5   ,PCLD5  ,POMEGA5, PSEC5 ,PTAU5 &

 &, ZCGAZ5 ,ZPIZAZ5,ZRAY15 ,ZRAY25 ,ZREFZ5 , ZRJ5  ,ZRK5 , ZRMUE5 &
 &, ZTAUAZ5,ZTRA15 ,ZTRA25 ,ZTRCLD5 &
 &)


!     ------------------------------------------------------------------

!*         3.    OZONE ABSORPTION
!                ----------------

! 300 CONTINUE

IF (NSW <= 4) THEN

!*         3.1   TWO OR FOUR SPECTRAL INTERVALS
!                ------------------------------

  IIND(1)=1
  IIND(2)=2
  IIND(3)=3
  IIND(4)=1
  IIND(5)=2
  IIND(6)=3


!*         3.1.1  DOWNWARD FLUXES
!                 ---------------

! 310 CONTINUE

  JAJ = 2

  DO JL = KIDIA,KFDIA
    ZW5(JL,1)=_ZERO_
    ZW5(JL,2)=_ZERO_
    ZW5(JL,3)=_ZERO_
    ZW5(JL,4)=_ZERO_
    ZW5(JL,5)=_ZERO_
    ZW5(JL,6)=_ZERO_
    PFD5(JL,KLEV+1)=((_ONE_-PCLEAR5(JL))*ZRJ5(JL,JAJ,KLEV+1)&
     &+ PCLEAR5(JL) *ZRJ05(JL,JAJ,KLEV+1)) * RSUN(KNU)
    PCD5(JL,KLEV+1)= ZRJ05(JL,JAJ,KLEV+1) * RSUN(KNU)
  ENDDO
  DO JK = 1 , KLEV
    IKL = KLEV+1-JK
    DO JL = KIDIA,KFDIA
      ZW5(JL,1)=ZW5(JL,1)+PUD5(JL,1,IKL)/ZRMUE5(JL,IKL)
      ZW5(JL,2)=ZW5(JL,2)+PUD5(JL,2,IKL)/ZRMUE5(JL,IKL)
      ZW5(JL,3)=ZW5(JL,3)+POZ5(JL,  IKL)/ZRMUE5(JL,IKL)
      ZW5(JL,4)=ZW5(JL,4)+PUD5(JL,1,IKL)/ZRMU05(JL,IKL)
      ZW5(JL,5)=ZW5(JL,5)+PUD5(JL,2,IKL)/ZRMU05(JL,IKL)
      ZW5(JL,6)=ZW5(JL,6)+POZ5(JL,  IKL)/ZRMU05(JL,IKL)
!-xtradj      
      ZDW5(JL,1,IKL) = ZW5(JL,1)
      ZDW5(JL,2,IKL) = ZW5(JL,2)
      ZDW5(JL,3,IKL) = ZW5(JL,3)
      ZDW5(JL,4,IKL) = ZW5(JL,4)
      ZDW5(JL,5,IKL) = ZW5(JL,5)
      ZDW5(JL,6,IKL) = ZW5(JL,6)
!-xtradj      
    ENDDO

    CALL SWTT1( KIDIA, KFDIA, KLON, KNU, 6, IIND , ZW5  , ZR5 )

    DO JL = KIDIA,KFDIA
      ZDIFF5(JL) = ZR5(JL,1)*ZR5(JL,2)*ZR5(JL,3)*ZRJ5(JL,JAJ,IKL)
      ZDIRF5(JL) = ZR5(JL,4)*ZR5(JL,5)*ZR5(JL,6)*ZRJ05(JL,JAJ,IKL)
!-xtradj      
      ZDDIFF5(JL,IKL) = ZDIFF5(JL)
      ZDDIRF5(JL,IKL) = ZDIRF5(JL)
      ZDR5(JL,1,IKL)  = ZR5(JL,1)
      ZDR5(JL,2,IKL)  = ZR5(JL,2)
      ZDR5(JL,3,IKL)  = ZR5(JL,3)
      ZDR5(JL,4,IKL)  = ZR5(JL,4)
      ZDR5(JL,5,IKL)  = ZR5(JL,5)
      ZDR5(JL,6,IKL)  = ZR5(JL,6)
!-xtradj      
      PFD5(JL,IKL) = ((_ONE_-PCLEAR5(JL)) * ZDIFF5(JL)&
       &+PCLEAR5(JL)  * ZDIRF5(JL)) * RSUN(KNU)
      PCD5(JL,IKL) = ZDIRF5(JL) * RSUN(KNU)
    ENDDO
  ENDDO


!*         3.2.1  UPWARD FLUXES
!                 -------------

! 320 CONTINUE

  DO JL = KIDIA,KFDIA
    PFU5(JL,1) = ((_ONE_-PCLEAR5(JL))*ZDIFF5(JL)*PALBD5(JL,KNU)&
     &+ PCLEAR5(JL) *ZDIRF5(JL)*PALBP5(JL,KNU))&
     &* RSUN(KNU)
    PCU5(JL,1) = ZDIRF5(JL) * PALBP5(JL,KNU) * RSUN(KNU)
  ENDDO

  DO JK = 2 , KLEV+1
    IKM1=JK-1
    DO JL = KIDIA,KFDIA
      ZW5(JL,1)=ZW5(JL,1)+PUD5(JL,1,IKM1)*1.66_JPRB
      ZW5(JL,2)=ZW5(JL,2)+PUD5(JL,2,IKM1)*1.66_JPRB
      ZW5(JL,3)=ZW5(JL,3)+POZ5(JL,  IKM1)*1.66_JPRB
      ZW5(JL,4)=ZW5(JL,4)+PUD5(JL,1,IKM1)*1.66_JPRB
      ZW5(JL,5)=ZW5(JL,5)+PUD5(JL,2,IKM1)*1.66_JPRB
      ZW5(JL,6)=ZW5(JL,6)+POZ5(JL,  IKM1)*1.66_JPRB
!-xtradj      
      ZUW5(JL,1,IKM1) = ZW5(JL,1)
      ZUW5(JL,2,IKM1) = ZW5(JL,2)
      ZUW5(JL,3,IKM1) = ZW5(JL,3)
      ZUW5(JL,4,IKM1) = ZW5(JL,4)
      ZUW5(JL,5,IKM1) = ZW5(JL,5)
      ZUW5(JL,6,IKM1) = ZW5(JL,6)
!-xtradj      
    ENDDO

    CALL SWTT1( KIDIA, KFDIA, KLON, KNU, 6, IIND, ZW5, ZR5)

    DO JL = KIDIA,KFDIA
      ZDIFF5(JL) = ZR5(JL,1)*ZR5(JL,2)*ZR5(JL,3)*ZRK5(JL,JAJ,JK)
      ZDIRF5(JL) = ZR5(JL,4)*ZR5(JL,5)*ZR5(JL,6)*ZRK05(JL,JAJ,JK)
!-xtradj      
      ZUDIFF5(JL,IKM1) = ZDIFF5(JL)
      ZUDIRF5(JL,IKM1) = ZDIRF5(JL)
      ZUR5(JL,1,IKM1)  = ZR5(JL,1)
      ZUR5(JL,2,IKM1)  = ZR5(JL,2)
      ZUR5(JL,3,IKM1)  = ZR5(JL,3)
      ZUR5(JL,4,IKM1)  = ZR5(JL,4)
      ZUR5(JL,5,IKM1)  = ZR5(JL,5)
      ZUR5(JL,6,IKM1)  = ZR5(JL,6)
!-xtradj      
      PFU5(JL,JK) = ((_ONE_-PCLEAR5(JL)) * ZDIFF5(JL)&
       &+PCLEAR5(JL)  * ZDIRF5(JL)) * RSUN(KNU)
      PCU5(JL,JK) = ZDIRF5(JL) * RSUN(KNU)
    ENDDO
  ENDDO
  
ELSE IF (NSW == 6) THEN

!*         3.2   SIX SPECTRAL INTERVALS
!                ----------------------

  IIND(1)=1
  IIND(2)=2
  IIND(3)=1
  IIND(4)=2

!*         3.2.1  DOWNWARD FLUXES
!                 ---------------

  JAJ = 2

  DO JL = KIDIA,KFDIA
    ZW5(JL,1)=_ZERO_
    ZW5(JL,2)=_ZERO_
    ZW5(JL,3)=_ZERO_
    ZW5(JL,4)=_ZERO_
    ZO5(JL,1)=_ZERO_
    ZO5(JL,2)=_ZERO_
    PFD5(JL,KLEV+1)=((_ONE_-PCLEAR5(JL))*ZRJ5(JL,JAJ,KLEV+1)&
     &+ PCLEAR5(JL) *ZRJ05(JL,JAJ,KLEV+1)) * RSUN(KNU)
    PCD5(JL,KLEV+1)= ZRJ05(JL,JAJ,KLEV+1) * RSUN(KNU)
  ENDDO

  DO JK = 1 , KLEV
    IKL = KLEV+1-JK
    DO JL = KIDIA,KFDIA
      ZW5(JL,1)=ZW5(JL,1)+PUD5(JL,1,IKL)/ZRMUE5(JL,IKL)
      ZW5(JL,2)=ZW5(JL,2)+PUD5(JL,2,IKL)/ZRMUE5(JL,IKL)
      ZW5(JL,3)=ZW5(JL,3)+PUD5(JL,1,IKL)/ZRMU05(JL,IKL)
      ZW5(JL,4)=ZW5(JL,4)+PUD5(JL,2,IKL)/ZRMU05(JL,IKL)
      
      ZO5(JL,1)=ZO5(JL,1)+POZ5(JL,  IKL)/ZRMUE5(JL,IKL)
      ZO5(JL,2)=ZO5(JL,2)+POZ5(JL,  IKL)/ZRMU05(JL,IKL)
!-xtradj
      ZDW5(JL,1,IKL) = ZW5(JL,1)
      ZDW5(JL,2,IKL) = ZW5(JL,2)
      ZDW5(JL,3,IKL) = ZW5(JL,3)
      ZDW5(JL,4,IKL) = ZW5(JL,4)
      ZDO5(JL,1,IKL) = ZO5(JL,1)
      ZDO5(JL,2,IKL) = ZO5(JL,2)
!-xtradj
    ENDDO

    CALL SWTT1( KIDIA, KFDIA, KLON, KNU, 4, IIND ,ZW5  ,ZR5 )
    
    CALL SWUVO3 ( KIDIA, KFDIA, KLON, KNU, 2, ZO5, ZT5 )
    
    DO JL = KIDIA,KFDIA
      ZDIFF5(JL) = ZR5(JL,1)*ZR5(JL,2)*ZT5(JL,1)*ZRJ5(JL,JAJ,IKL)
      ZDIRF5(JL) = ZR5(JL,3)*ZR5(JL,4)*ZT5(JL,2)*ZRJ05(JL,JAJ,IKL)
!-xtradj
      ZDDIFF5(JL,IKL) = ZDIFF5(JL)
      ZDDIRF5(JL,IKL) = ZDIRF5(JL)
      ZDR5(JL,1,IKL)  = ZR5(JL,1)
      ZDR5(JL,2,IKL)  = ZR5(JL,2)
      ZDR5(JL,3,IKL)  = ZR5(JL,3)
      ZDR5(JL,4,IKL)  = ZR5(JL,4)
      ZDT5(JL,1,IKL)  = ZT5(JL,1)
      ZDT5(JL,2,IKL)  = ZT5(JL,2)
!-xtradj
      PFD5(JL,IKL) = ((_ONE_-PCLEAR5(JL)) * ZDIFF5(JL)&
       &+PCLEAR5(JL)  * ZDIRF5(JL)) * RSUN(KNU)
      PCD5(JL,IKL) = ZDIRF5(JL) * RSUN(KNU)
    ENDDO
  ENDDO

!*         3.2.2  UPWARD FLUXES
!                 -------------

  DO JL = KIDIA,KFDIA
    PFU5(JL,1) = ((_ONE_-PCLEAR5(JL))*ZDIFF5(JL)*PALBD5(JL,KNU)&
     &+ PCLEAR5(JL) *ZDIRF5(JL)*PALBP5(JL,KNU))&
     &* RSUN(KNU)
    PCU5(JL,1) = ZDIRF5(JL) * PALBP5(JL,KNU) * RSUN(KNU)
  ENDDO

  DO JK = 2 , KLEV+1
    IKM1=JK-1
    DO JL = KIDIA,KFDIA
      ZW5(JL,1)=ZW5(JL,1)+PUD5(JL,1,IKM1)*1.66_JPRB
      ZW5(JL,2)=ZW5(JL,2)+PUD5(JL,2,IKM1)*1.66_JPRB
      ZW5(JL,3)=ZW5(JL,3)+PUD5(JL,1,IKM1)*1.66_JPRB
      ZW5(JL,4)=ZW5(JL,4)+PUD5(JL,2,IKM1)*1.66_JPRB
      ZO5(JL,1)=ZO5(JL,1)+POZ5(JL,  IKM1)*1.66_JPRB
      ZO5(JL,2)=ZO5(JL,2)+POZ5(JL,  IKM1)*1.66_JPRB
!-xtradj
      ZUW5(JL,1,IKM1) = ZW5(JL,1)
      ZUW5(JL,2,IKM1) = ZW5(JL,2)
      ZUW5(JL,3,IKM1) = ZW5(JL,3)
      ZUW5(JL,4,IKM1) = ZW5(JL,4)
      ZUO5(JL,1,IKM1) = ZO5(JL,1)
      ZUO5(JL,2,IKM1) = ZO5(JL,2)
!-xtradj
    ENDDO

    CALL SWTT1( KIDIA, KFDIA, KLON, KNU, 4, IIND, ZW5, ZR5)
    
    CALL SWUVO3 ( KIDIA, KFDIA, KLON, KNU, 2, ZO5, ZT5)

    DO JL = KIDIA,KFDIA
      ZDIFF5(JL) = ZR5(JL,1)*ZR5(JL,2)*ZT5(JL,1)*ZRK5(JL,JAJ,JK)
      ZDIRF5(JL) = ZR5(JL,3)*ZR5(JL,4)*ZT5(JL,2)*ZRK05(JL,JAJ,JK)
!-xtradj
      ZUDIFF5(JL,IKM1) = ZDIFF5(JL)
      ZUDIRF5(JL,IKM1) = ZDIRF5(JL)
      ZUR5(JL,1,IKM1)  = ZR5(JL,1)
      ZUR5(JL,2,IKM1)  = ZR5(JL,2)
      ZUR5(JL,3,IKM1)  = ZR5(JL,3)
      ZUR5(JL,4,IKM1)  = ZR5(JL,4)
      ZUT5(JL,1,IKM1)  = ZT5(JL,1)
      ZUT5(JL,2,IKM1)  = ZT5(JL,2)
!-xtradj
      PFU5(JL,JK) = ((_ONE_-PCLEAR5(JL)) * ZDIFF5(JL)&
       &+PCLEAR5(JL)  * ZDIRF5(JL)) * RSUN(KNU)
      PCU5(JL,JK) = ZDIRF5(JL) * RSUN(KNU)
    ENDDO
  ENDDO

ENDIF

!     ==================================================================

!          10.     ADJOINT CALCULATIONS
!                  --------------------

!1000 CONTINUE

ZRAYL(:)    = _ZERO_
ZDIRF(:)    = _ZERO_
ZDIFF(:)    = _ZERO_

ZR(:,:)     = _ZERO_
ZW(:,:)     = _ZERO_
ZT(:,:)     = _ZERO_
ZO(:,:)     = _ZERO_
ZRMU0(:,:)  = _ZERO_
ZRMUE(:,:)  = _ZERO_
ZCGAZ(:,:)  = _ZERO_
ZPIZAZ(:,:) = _ZERO_
ZRAY1(:,:)  = _ZERO_
ZRAY2(:,:)  = _ZERO_
ZTAUAZ(:,:) = _ZERO_
ZTRA1(:,:)  = _ZERO_
ZTRA2(:,:)  = _ZERO_
ZRAY01(:,:) = _ZERO_
ZRAY02(:,:) = _ZERO_
ZTRA01(:,:) = _ZERO_
ZTRA02(:,:) = _ZERO_

ZRJ(:,:,:)  = _ZERO_
ZRJ0(:,:,:) = _ZERO_
ZRK(:,:,:)  = _ZERO_
ZRK0(:,:,:) = _ZERO_
ZREFZ(:,:,:)= _ZERO_
ZREFZ0(:,:,:)= _ZERO_

JAJ = 2

IF (NSW <= 4) THEN

!*         3.1   TWO OR FOUR SPECTRAL INTERVALS
!                ------------------------------

  IIND(1)=1
  IIND(2)=2
  IIND(3)=3
  IIND(4)=1
  IIND(5)=2
  IIND(6)=3

  DO JK=KLEV+1,2,-1
    IKM1 = JK-1

    DO JL=KIDIA,KFDIA
      ZDIRF(JL)  = ZDIRF(JL) + PCU(JL,JK) * RSUN(KNU)
      PCU(JL,JK) = _ZERO_
 
      PCLEAR(JL) = PCLEAR(JL) - PFU(JL,JK) *ZUDIFF5(JL,IKM1)*RSUN(KNU)
      ZDIFF(JL)  = ZDIFF(JL) + PFU(JL,JK) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
      PCLEAR(JL) = PCLEAR(JL) + PFU(JL,JK) *ZUDIRF5(JL,IKM1)*RSUN(KNU)
      ZDIRF(JL)  = ZDIRF(JL) + PFU(JL,JK) *PCLEAR5(JL)*RSUN(KNU)
      PFU(JL,JK) = _ZERO_

      ZR(JL,4)   = ZR(JL,4)&
       &+ ZDIRF(JL) *ZUR5(JL,5,IKM1)*ZUR5(JL,6,IKM1)*ZRK05(JL,JAJ,JK)
      ZR(JL,5)   = ZR(JL,5)&
       &+ ZDIRF(JL) *ZUR5(JL,4,IKM1)*ZUR5(JL,6,IKM1)*ZRK05(JL,JAJ,JK)
      ZR(JL,6)   = ZR(JL,6)&
       &+ ZDIRF(JL) *ZUR5(JL,4,IKM1)*ZUR5(JL,5,IKM1)*ZRK05(JL,JAJ,JK)
      ZRK0(JL,JAJ,JK) =  ZRK0(JL,JAJ,JK)&
       &+ ZDIRF(JL) *ZUR5(JL,4,IKM1)*ZUR5(JL,5,IKM1)*ZUR5(JL,6,IKM1)
      ZDIRF(JL)  = _ZERO_

      ZR(JL,1)   = ZR(JL,1)&
       &+ ZDIFF(JL) *ZUR5(JL,2,IKM1)*ZUR5(JL,3,IKM1)*ZRK5(JL,JAJ,JK)
      ZR(JL,2)   = ZR(JL,2)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUR5(JL,3,IKM1)*ZRK5(JL,JAJ,JK)
      ZR(JL,3)   = ZR(JL,3)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUR5(JL,2,IKM1)*ZRK5(JL,JAJ,JK)
      ZRK(JL,JAJ,JK) = ZRK(JL,JAJ,JK)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUR5(JL,2,IKM1)*ZUR5(JL,3,IKM1)
      ZDIFF(JL)  = _ZERO_

      ZW5(JL,1) = ZUW5(JL,1,IKM1)
      ZW5(JL,2) = ZUW5(JL,2,IKM1)
      ZW5(JL,3) = ZUW5(JL,3,IKM1)
      ZW5(JL,4) = ZUW5(JL,4,IKM1)
      ZW5(JL,5) = ZUW5(JL,5,IKM1)
      ZW5(JL,6) = ZUW5(JL,6,IKM1) 
    ENDDO

    CALL SWTT1AD( KIDIA, KFDIA, KLON, KNU, 6, IIND, ZW5, ZR5, ZW, ZR)

    DO JL=KIDIA,KFDIA
      POZ(JL,IKM1) = POZ(JL,IKM1) + ZW(JL,6)*1.66_JPRB

      PUD(JL,2,IKM1) = PUD(JL,2,IKM1) + ZW(JL,5)*1.66_JPRB

      PUD(JL,1,IKM1) = PUD(JL,1,IKM1) + ZW(JL,4)*1.66_JPRB

      POZ(JL,IKM1) = POZ(JL,IKM1) + ZW(JL,3)*1.66_JPRB

      PUD(JL,2,IKM1) = PUD(JL,2,IKM1) + ZW(JL,2)*1.66_JPRB

      PUD(JL,1,IKM1) = PUD(JL,1,IKM1) + ZW(JL,1)*1.66_JPRB
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    ZDIRF(JL) = ZDIRF(JL) + PCU(JL,1) *PALBP5(JL,KNU)*RSUN(KNU)
    PALBP(JL,KNU) = PALBP(JL,KNU) + PCU(JL,1) *ZDDIRF5(JL,1)*RSUN(KNU)
    PCU(JL,1) = _ZERO_

    PCLEAR(JL) = PCLEAR(JL) - PFU(JL,1) *ZDDIFF5(JL,1)*PALBD5(JL,KNU)&
     & *RSUN(KNU)
    ZDIFF(JL) =  ZDIFF(JL)&
     &+ PFU(JL,1) *(_ONE_-PCLEAR5(JL))*PALBD5(JL,KNU)*RSUN(KNU)
    PALBD(JL,KNU) = PALBD(JL,KNU)&
     &+ PFU(JL,1) *(_ONE_-PCLEAR5(JL))*ZDDIFF5(JL,1)*RSUN(KNU)
    PCLEAR(JL) = PCLEAR(JL)+ PFU(JL,1) *ZDDIRF5(JL,1)*PALBP5(JL,KNU)&
     & *RSUN(KNU)
    ZDIRF(JL) = ZDIRF(JL)+ PFU(JL,1) *PCLEAR5(JL)*PALBP5(JL,KNU)&
     & *RSUN(KNU)
    PALBP(JL,KNU) = PALBP(JL,KNU)&
     &+ PFU(JL,1) *PCLEAR5(JL)*ZDDIRF5(JL,1)*RSUN(KNU)
    PFU(JL,1) = _ZERO_
   ENDDO

!1320 CONTINUE

  DO JK=KLEV,1,-1
    IKL=KLEV+1-JK

    DO JL=KIDIA,KFDIA

      ZDIRF(JL) = ZDIRF(JL) + PCD(JL,IKL) *RSUN(KNU)
      PCD(JL,IKL) = _ZERO_

      PCLEAR(JL) = PCLEAR(JL) - PFD(JL,IKL) *ZDDIFF5(JL,IKL)*RSUN(KNU)
      ZDIFF(JL) = ZDIFF(JL)+ PFD(JL,IKL) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
      PCLEAR(JL) = PCLEAR(JL)+ PFD(JL,IKL) *ZDDIRF5(JL,IKL)*RSUN(KNU)
      ZDIRF(JL) = ZDIRF(JL)+ PFD(JL,IKL) * PCLEAR5(JL)*RSUN(KNU)
      PFD(JL,IKL) = _ZERO_

      ZR(JL,4)   = ZR(JL,4)&
       &+ ZDIRF(JL) *ZDR5(JL,5,IKL)*ZDR5(JL,6,IKL)*ZRJ05(JL,JAJ,IKL)
      ZR(JL,5)   = ZR(JL,5)&
       &+ ZDIRF(JL) *ZDR5(JL,4,IKL)*ZDR5(JL,6,IKL)*ZRJ05(JL,JAJ,IKL)
      ZR(JL,6)   = ZR(JL,6)&
       &+ ZDIRF(JL) *ZDR5(JL,4,IKL)*ZDR5(JL,5,IKL)*ZRJ05(JL,JAJ,IKL)
      ZRJ0(JL,JAJ,IKL) =  ZRJ0(JL,JAJ,IKL)&
       &+ ZDIRF(JL) *ZDR5(JL,4,IKL)*ZDR5(JL,5,IKL)*ZDR5(JL,6,IKL)
      ZDIRF(JL)  = _ZERO_

      ZR(JL,1)   = ZR(JL,1)&
       &+ ZDIFF(JL) *ZDR5(JL,2,IKL)*ZDR5(JL,3,IKL)*ZRJ5(JL,JAJ,IKL)
      ZR(JL,2)   = ZR(JL,2)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDR5(JL,3,IKL)*ZRJ5(JL,JAJ,IKL)
      ZR(JL,3)   = ZR(JL,3)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDR5(JL,2,IKL)*ZRJ5(JL,JAJ,IKL)
      ZRJ(JL,JAJ,IKL) = ZRJ(JL,JAJ,IKL)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDR5(JL,2,IKL)*ZDR5(JL,3,IKL)
      ZDIFF(JL)  = _ZERO_

      ZW5(JL,1) = ZDW5(JL,1,IKL)
      ZW5(JL,2) = ZDW5(JL,2,IKL)
      ZW5(JL,3) = ZDW5(JL,3,IKL)
      ZW5(JL,4) = ZDW5(JL,4,IKL)
      ZW5(JL,5) = ZDW5(JL,5,IKL)
      ZW5(JL,6) = ZDW5(JL,6,IKL)
    ENDDO

    CALL SWTT1AD( KIDIA, KFDIA, KLON, KNU, 6, IIND, ZW5, ZR5, ZW, ZR)

    DO JL=KIDIA,KFDIA
      POZ(JL,IKL) = POZ(JL,IKL) + ZW(JL,6) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZW(JL,6) *POZ5(JL,IKL)/(ZRMU05(JL,IKL)**2)

      PUD(JL,2,IKL) = PUD(JL,2,IKL) + ZW(JL,5) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZW(JL,5) *PUD5(JL,2,IKL)/(ZRMU05(JL,IKL)**2)

      PUD(JL,1,IKL) = PUD(JL,1,IKL) + ZW(JL,4) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZW(JL,4) *PUD5(JL,1,IKL)/(ZRMU05(JL,IKL)**2)

      POZ(JL,IKL) = POZ(JL,IKL) + ZW(JL,3) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZW(JL,3) *POZ5(JL,IKL)/(ZRMUE5(JL,IKL)**2)

      PUD(JL,2,IKL) = PUD(JL,2,IKL) + ZW(JL,2) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZW(JL,2) *PUD5(JL,2,IKL)/(ZRMUE5(JL,IKL)**2)

      PUD(JL,1,IKL) = PUD(JL,1,IKL) + ZW(JL,1) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZW(JL,1) *PUD5(JL,1,IKL)/(ZRMUE5(JL,IKL)**2)
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    ZRJ0(JL,JAJ,KLEV+1) = ZRJ0(JL,JAJ,KLEV+1) + PCD(JL,KLEV+1)*RSUN(KNU)
    PCD(JL,KLEV+1) = _ZERO_

    PCLEAR(JL) = PCLEAR(JL)- PFD(JL,KLEV+1) *ZRJ5(JL,JAJ,KLEV+1)*RSUN(KNU)
    ZRJ(JL,JAJ,KLEV+1) = ZRJ(JL,JAJ,KLEV+1)&
     &+ PFD(JL,KLEV+1) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
    PCLEAR(JL) = PCLEAR(JL)+ PFD(JL,KLEV+1) *ZRJ05(JL,JAJ,KLEV+1)&
     & *RSUN(KNU)
    ZRJ0(JL,JAJ,KLEV+1) = ZRJ0(JL,JAJ,KLEV+1)&
     &+ PFD(JL,KLEV+1) *PCLEAR5(JL)*RSUN(KNU)
    PFD(JL,KLEV+1) = _ZERO_

    ZW(JL,6) = _ZERO_
    ZW(JL,5) = _ZERO_
    ZW(JL,4) = _ZERO_
    ZW(JL,3) = _ZERO_
    ZW(JL,2) = _ZERO_
    ZW(JL,1) = _ZERO_
  ENDDO

!1310 CONTINUE

!1300 CONTINUE

ELSE IF (NSW == 6) THEN

!*         3.2   SIX SPECTRAL INTERVALS
!                ----------------------

  IIND(1)=1
  IIND(2)=2
  IIND(3)=1
  IIND(4)=2

  DO JK=KLEV+1,2,-1
    IKM1 = JK-1

    DO JL=KIDIA,KFDIA
      ZDIRF(JL)  = ZDIRF(JL) + PCU(JL,JK) * RSUN(KNU)
      PCU(JL,JK) = _ZERO_

      PCLEAR(JL) = PCLEAR(JL) - PFU(JL,JK) *ZUDIFF5(JL,IKM1)*RSUN(KNU)
      ZDIFF(JL)  = ZDIFF(JL) + PFU(JL,JK) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
      PCLEAR(JL) = PCLEAR(JL) + PFU(JL,JK) *ZUDIRF5(JL,IKM1)*RSUN(KNU)
      ZDIRF(JL)  = ZDIRF(JL) + PFU(JL,JK) *PCLEAR5(JL)*RSUN(KNU)
      PFU(JL,JK) = _ZERO_

      ZR(JL,3)   = ZR(JL,3)&
       &+ ZDIRF(JL) *ZUR5(JL,4,IKM1)*ZUT5(JL,2,IKM1)*ZRK05(JL,JAJ,JK)
      ZR(JL,4)   = ZR(JL,4)&
       &+ ZDIRF(JL) *ZUR5(JL,3,IKM1)*ZUT5(JL,2,IKM1)*ZRK05(JL,JAJ,JK)
      ZT(JL,2)   = ZT(JL,2)&
       &+ ZDIRF(JL) *ZUR5(JL,3,IKM1)*ZUR5(JL,4,IKM1)*ZRK05(JL,JAJ,JK)
      ZRK0(JL,JAJ,JK) =  ZRK0(JL,JAJ,JK)&
       &+ ZDIRF(JL) *ZUR5(JL,3,IKM1)*ZUR5(JL,4,IKM1)*ZUT5(JL,2,IKM1)
      ZDIRF(JL)  = _ZERO_

      ZR(JL,1)   = ZR(JL,1)&
       &+ ZDIFF(JL) *ZUR5(JL,2,IKM1)*ZUT5(JL,1,IKM1)*ZRK5(JL,JAJ,JK)
      ZR(JL,2)   = ZR(JL,2)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUT5(JL,1,IKM1)*ZRK5(JL,JAJ,JK)
      ZT(JL,1)   = ZT(JL,1)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUR5(JL,2,IKM1)*ZRK5(JL,JAJ,JK)
      ZRK(JL,JAJ,JK) = ZRK(JL,JAJ,JK)&
       &+ ZDIFF(JL) *ZUR5(JL,1,IKM1)*ZUR5(JL,2,IKM1)*ZUT5(JL,1,IKM1)
      ZDIFF(JL)  = _ZERO_

      ZW5(JL,1) = ZUW5(JL,1,IKM1)
      ZW5(JL,2) = ZUW5(JL,2,IKM1)
      ZW5(JL,3) = ZUW5(JL,3,IKM1)
      ZW5(JL,4) = ZUW5(JL,4,IKM1)
      ZO5(JL,1) = ZUO5(JL,1,IKM1)
      ZO5(JL,2) = ZUO5(JL,2,IKM1)
    ENDDO

    CALL SWUVO3AD ( KIDIA, KFDIA, KLON, KNU, 2, ZO5, ZT5, ZO, ZT)
    
    CALL SWTT1AD( KIDIA, KFDIA, KLON, KNU, 4, IIND, ZW5, ZR5, ZW, ZR)

    DO JL=KIDIA,KFDIA
      POZ(JL,IKM1) = POZ(JL,IKM1) + ZO(JL,2)*1.66_JPRB

      POZ(JL,IKM1) = POZ(JL,IKM1) + ZO(JL,1)*1.66_JPRB

      PUD(JL,2,IKM1) = PUD(JL,2,IKM1) + ZW(JL,4)*1.66_JPRB

      PUD(JL,1,IKM1) = PUD(JL,1,IKM1) + ZW(JL,3)*1.66_JPRB

      PUD(JL,2,IKM1) = PUD(JL,2,IKM1) + ZW(JL,2)*1.66_JPRB

      PUD(JL,1,IKM1) = PUD(JL,1,IKM1) + ZW(JL,1)*1.66_JPRB
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    ZDIRF(JL) = ZDIRF(JL) + PCU(JL,1) *PALBP5(JL,KNU)*RSUN(KNU)
    PALBP(JL,KNU) = PALBP(JL,KNU) + PCU(JL,1) *ZDDIRF5(JL,1)*RSUN(KNU)
    PCU(JL,1) = _ZERO_

    PCLEAR(JL) = PCLEAR(JL) - PFU(JL,1) *ZDDIFF5(JL,1)*PALBD5(JL,KNU)&
     & *RSUN(KNU)
    ZDIFF(JL) =  ZDIFF(JL)&
     &+ PFU(JL,1) *(_ONE_-PCLEAR5(JL))*PALBD5(JL,KNU)*RSUN(KNU)
    PALBD(JL,KNU) = PALBD(JL,KNU)&
     &+ PFU(JL,1) *(_ONE_-PCLEAR5(JL))*ZDDIFF5(JL,1)*RSUN(KNU)
    PCLEAR(JL) = PCLEAR(JL)+ PFU(JL,1) *ZDDIRF5(JL,1)*PALBP5(JL,KNU)&
     & *RSUN(KNU)
    ZDIRF(JL) = ZDIRF(JL)+ PFU(JL,1) *PCLEAR5(JL)*PALBP5(JL,KNU)&
     & *RSUN(KNU)
    PALBP(JL,KNU) = PALBP(JL,KNU)&
     &+ PFU(JL,1) *PCLEAR5(JL)*ZDDIRF5(JL,1)*RSUN(KNU)
    PFU(JL,1) = _ZERO_
   ENDDO

  DO JK=KLEV,1,-1
    IKL=KLEV+1-JK

    DO JL=KIDIA,KFDIA

      ZDIRF(JL) = ZDIRF(JL) + PCD(JL,IKL) *RSUN(KNU)
      PCD(JL,IKL) = _ZERO_

      PCLEAR(JL) = PCLEAR(JL) - PFD(JL,IKL) *ZDDIFF5(JL,IKL)*RSUN(KNU)
      ZDIFF(JL) = ZDIFF(JL)+ PFD(JL,IKL) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
      PCLEAR(JL) = PCLEAR(JL)+ PFD(JL,IKL) *ZDDIRF5(JL,IKL)*RSUN(KNU)
      ZDIRF(JL) = ZDIRF(JL)+ PFD(JL,IKL) * PCLEAR5(JL)*RSUN(KNU)
      PFD(JL,IKL) = _ZERO_

      ZR(JL,3)   = ZR(JL,3)&
       &+ ZDIRF(JL) *ZDR5(JL,4,IKL)*ZDT5(JL,2,IKL)*ZRJ05(JL,JAJ,IKL)
      ZR(JL,4)   = ZR(JL,4)&
       &+ ZDIRF(JL) *ZDR5(JL,3,IKL)*ZDT5(JL,2,IKL)*ZRJ05(JL,JAJ,IKL)
      ZT(JL,2)   = ZT(JL,2)&
       &+ ZDIRF(JL) *ZDR5(JL,3,IKL)*ZDR5(JL,4,IKL)*ZRJ05(JL,JAJ,IKL)
      ZRJ0(JL,JAJ,IKL) =  ZRJ0(JL,JAJ,IKL)&
       &+ ZDIRF(JL) *ZDR5(JL,3,IKL)*ZDR5(JL,4,IKL)*ZDT5(JL,2,IKL)
      ZDIRF(JL)  = _ZERO_

      ZR(JL,1)   = ZR(JL,1)&
       &+ ZDIFF(JL) *ZDR5(JL,2,IKL)*ZDT5(JL,1,IKL)*ZRJ5(JL,JAJ,IKL)
      ZR(JL,2)   = ZR(JL,2)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDT5(JL,1,IKL)*ZRJ5(JL,JAJ,IKL)
      ZT(JL,1)   = ZT(JL,1)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDR5(JL,2,IKL)*ZRJ5(JL,JAJ,IKL)
      ZRJ(JL,JAJ,IKL) = ZRJ(JL,JAJ,IKL)&
       &+ ZDIFF(JL) *ZDR5(JL,1,IKL)*ZDR5(JL,2,IKL)*ZDT5(JL,1,IKL)
      ZDIFF(JL)  = _ZERO_

      ZW5(JL,1) = ZDW5(JL,1,IKL)
      ZW5(JL,2) = ZDW5(JL,2,IKL)
      ZW5(JL,3) = ZDW5(JL,3,IKL)
      ZW5(JL,4) = ZDW5(JL,4,IKL)
      ZO5(JL,1) = ZDO5(JL,1,IKL)
      ZO5(JL,2) = ZDO5(JL,2,IKL)
    ENDDO

    CALL SWUVO3AD ( KIDIA, KFDIA, KLON, KNU, 2, ZO5, ZT5, ZO, ZT )
    
    CALL SWTT1AD ( KIDIA, KFDIA, KLON, KNU, 4, IIND, ZW5, ZR5, ZW, ZR )

    DO JL=KIDIA,KFDIA
      POZ(JL,IKL) = POZ(JL,IKL) + ZO(JL,2) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZO(JL,2) *POZ5(JL,IKL)/(ZRMU05(JL,IKL)**2)

      POZ(JL,IKL) = POZ(JL,IKL) + ZO(JL,1) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZO(JL,1) *POZ5(JL,IKL)/(ZRMUE5(JL,IKL)**2)

      PUD(JL,2,IKL) = PUD(JL,2,IKL) + ZW(JL,4) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZW(JL,4) *PUD5(JL,2,IKL)/(ZRMU05(JL,IKL)**2)

      PUD(JL,1,IKL) = PUD(JL,1,IKL) + ZW(JL,3) /ZRMU05(JL,IKL)
      ZRMU0(JL,IKL) = ZRMU0(JL,IKL)&
       &- ZW(JL,3) *PUD5(JL,1,IKL)/(ZRMU05(JL,IKL)**2)

      PUD(JL,2,IKL) = PUD(JL,2,IKL) + ZW(JL,2) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZW(JL,2) *PUD5(JL,2,IKL)/(ZRMUE5(JL,IKL)**2)

      PUD(JL,1,IKL) = PUD(JL,1,IKL) + ZW(JL,1) /ZRMUE5(JL,IKL)
      ZRMUE(JL,IKL) = ZRMUE(JL,IKL)&
       &- ZW(JL,1) *PUD5(JL,1,IKL)/(ZRMUE5(JL,IKL)**2)
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    ZRJ0(JL,JAJ,KLEV+1) = ZRJ0(JL,JAJ,KLEV+1) + PCD(JL,KLEV+1)*RSUN(KNU)
    PCD(JL,KLEV+1) = _ZERO_

    PCLEAR(JL) = PCLEAR(JL)- PFD(JL,KLEV+1) *ZRJ5(JL,JAJ,KLEV+1)*RSUN(KNU)
    ZRJ(JL,JAJ,KLEV+1) = ZRJ(JL,JAJ,KLEV+1)&
     &+ PFD(JL,KLEV+1) *(_ONE_-PCLEAR5(JL))*RSUN(KNU)
    PCLEAR(JL) = PCLEAR(JL)+ PFD(JL,KLEV+1) *ZRJ05(JL,JAJ,KLEV+1)&
     & *RSUN(KNU)
    ZRJ0(JL,JAJ,KLEV+1) = ZRJ0(JL,JAJ,KLEV+1)&
     &+ PFD(JL,KLEV+1) *PCLEAR5(JL)*RSUN(KNU)
    PFD(JL,KLEV+1) = _ZERO_

    ZO(JL,2) = _ZERO_
    ZO(JL,1) = _ZERO_
    ZW(JL,4) = _ZERO_
    ZW(JL,3) = _ZERO_
    ZW(JL,2) = _ZERO_
    ZW(JL,1) = _ZERO_
  ENDDO

ENDIF

!     ------------------------------------------------------------------            


CALL SWRAD &
 &( KIDIA  ,KFDIA  ,KLON   ,KLEV   , KNU &

 &, PALBD5 ,PCG5   ,PCLD5  ,POMEGA5, PSEC5 ,PTAU5 &

 &, ZCGAZ5 ,ZPIZAZ5,ZRAY15 ,ZRAY25 ,ZREFZ5 , ZRJ5  ,ZRK5 , ZRMUE5 &
 &, ZTAUAZ5,ZTRA15 ,ZTRA25 &

 &, PALBD  ,PCG    ,PCLD   ,POMEGA , PSEC  ,PTAU &

 &, ZCGAZ  ,ZPIZAZ ,ZRAY1  ,ZRAY2  ,ZREFZ  , ZRJ   ,ZRK  , ZRMUE &
 &, ZTAUAZ ,ZTRA1  ,ZTRA2  &
 &)

!1220 CONTINUE     


!     ------------------------------------------------------------------            


CALL SWCLRAD &
 &( KIDIA , KFDIA  , KLON   , KLEV   , KAER   , KNU &

 &, PAER5 , PALBP5 , PDSIG5 , ZRAYL5 , PSEC5 &

 &, ZCGAZ5, ZPIZAZ5, ZRAY015, ZRAY025, ZREFZ05, ZRJ05 &
 &, ZRK05 , ZRMU05 , ZTAUAZ5, ZTRA015, ZTRA025 &

 &, PAER  , PALBP  , PDSIG  , ZRAYL  , PSEC &

 &, ZCGAZ , ZPIZAZ , ZRAY01 , ZRAY02 , ZREFZ0 , ZRJ0 &
 &, ZRK0  , ZRMU0  , ZTAUAZ , ZTRA01 , ZTRA02 &
 &)

!1210 CONTINUE

!1200 CONTINUE     

!     ------------------------------------------------------------------

DO JL=KIDIA,KFDIA
  PRMU(JL) = PRMU(JL) + ZRAYL(JL)      *(1*RRAY(KNU,2) + PRMU5(JL)&
   &* (2*RRAY(KNU,3) + PRMU5(JL)*(3*RRAY(KNU,4) + PRMU5(JL) &
   &* (4*RRAY(KNU,5) + PRMU5(JL)* 5*RRAY(KNU,6)        ))))
ENDDO

!1110 CONTINUE

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SW1SAD
