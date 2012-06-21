SUBROUTINE SWTL &
  &( KIDIA , KFDIA  , KLON   , KTDIA , KLEV  , KAER &
!- trajectory inputs
  &, PSCT5 , PCARDI5, PPSOL5 , PALBD5, PALBP5 , PWV5, PQS5 &
  &, PRMU05, PCG5   , PCLDSW5, PDP5  , POMEGA5, POZ5, PPMB5 &
  &, PTAU5 , PTAVE5 , PAER5 &
!- trajectory outputs
  &, PFDOWN5, PFUP5  &
  &, PCDOWN5, PCUP5  &
  &, PFDNN5, PFDNV5 , PFUPN5 , PFUPV5 &
  &, PCDNN5, PCDNV5 , PCUPN5 , PCUPV5  &
!- perturbation inputs      
  &, PSCT  , PCARDI , PPSOL  , PALBD , PALBP  , PWV , PQS &
  &, PRMU0 , PCG    , PCLDSW , PDP   , POMEGA , POZ , PPMB &
  &, PTAU  , PTAVE  , PAER &
!- perturbation outputs
  &, PFDOWN , PFUP  &
  &, PCDOWN , PCUP  &
  &, PFDNN , PFDNV  , PFUPN  , PFUPV &
  &, PCDNN , PCDNV  , PCUPN  , PCUPV &
  &)

!**** *SWTL* - COMPUTES THE SHORTWAVE RADIATION FLUXES.
!              -> TANGENT LINEAR <-

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SHORTWAVE RADIATION FLUXES IN TWO
!     SPECTRAL INTERVALS FOLLOWING FOUQUART AND BONNEL (1980).

!**   INTERFACE.
!     ----------

!          *SWTL* IS CALLED FROM *RADLSWTL*


!        IMPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===
!     ==== OUTPUTS ===

!     METHOD.
!     -------

!          1. COMPUTES ABSORBER AMOUNTS                 (SWU)
!          2. COMPUTES FLUXES IN U.V./VISIBLE  SPECTRAL INTERVAL (SW1S)
!          3. COMPUTES FLUXES IN NEAR-INFRARED SPECTRAL INTERVAL (SWNI)

!     EXTERNALS.
!     ----------

!          *SWUTL*, *SW1STL*, *SWNITL*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE ECMWF RESEARCH DEPARTMENT
!        DOCUMENTATION, AND FOUQUART AND BONNEL (1980)

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-09-26
!        Modified : 2000-02-24 - M.Janiskova (adopted for revised
!                                             aerosols as in sw)
!                   2002-05-07 - M.Janiskova (adopted for 6 spectral 
!                                             intervals)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOERAD   , ONLY : NSW
USE YOERDU   , ONLY : RCDAY


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAER
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PCARDI
REAL_B :: PCARDI5
REAL_B :: PSCT
REAL_B :: PSCT5




!     ------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!- Inputs Trajectory

REAL_B :: PPSOL5(KLON), PAER5(KLON,6,KLEV),PRMU05(KLON)&
  &,  PWV5(KLON,KLEV),PQS5(KLON,KLEV)

REAL_B :: PALBD5(KLON,NSW)      , PALBP5(KLON,NSW)&
  &,  PCG5(KLON,NSW,KLEV)   , PCLDSW5(KLON,KLEV)&
  &,  PDP5(KLON,KLEV)  &
  &,  POMEGA5(KLON,NSW,KLEV), POZ5(KLON,KLEV)&
  &,  PPMB5(KLON,KLEV+1)&
  &,  PTAU5(KLON,NSW,KLEV)  , PTAVE5(KLON,KLEV)

!- Outputs Trajectory

REAL_B :: PFDOWN5(KLON,KLEV+1) , PFUP5(KLON,KLEV+1)&
  &,  PFUPV5(KLON), PFUPN5(KLON), PFDNV5(KLON), PFDNN5(KLON)&
  &,  PCDOWN5(KLON,KLEV+1) , PCUP5(KLON,KLEV+1)&
  &,  PCUPV5(KLON), PCUPN5(KLON), PCDNV5(KLON), PCDNN5(KLON)

!- Inputs Perturbations

REAL_B :: PPSOL(KLON), PAER(KLON,6,KLEV),PRMU0(KLON)&
  &,  PWV(KLON,KLEV),PQS(KLON,KLEV)

REAL_B :: PALBD(KLON,NSW)      , PALBP(KLON,NSW)&
  &,  PCG(KLON,NSW,KLEV)   , PCLDSW(KLON,KLEV)&
  &,  PDP(KLON,KLEV)  &
  &,  POMEGA(KLON,NSW,KLEV), POZ(KLON,KLEV)&
  &,  PPMB(KLON,KLEV+1)&
  &,  PTAU(KLON,NSW,KLEV)  , PTAVE(KLON,KLEV)

!- Outputs Perturbations

REAL_B :: PFDOWN(KLON,KLEV+1), PFUP(KLON,KLEV+1)&
  &,  PFUPV(KLON), PFUPN(KLON), PFDNV(KLON), PFDNN(KLON)&
  &,  PCDOWN(KLON,KLEV+1), PCUP(KLON,KLEV+1)&
  &,  PCUPV(KLON), PCUPN(KLON), PCDNV(KLON), PCDNN(KLON)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

!- Trajectory

REAL_B :: ZAKI5(KLON,2,NSW)&
  &,  ZCLD5(KLON,KLEV)    , ZCLEAR5(KLON) &
  &,  ZDSIG5(KLON,KLEV)   , ZFACT5(KLON)&
  &,  ZFD5(KLON,KLEV+1)   , ZCD5(KLON,KLEV+1)&
  &,  ZCDOWN5(KLON,KLEV+1), ZCDNIR5(KLON,KLEV+1), ZCDUVS5(KLON,KLEV+1)& 
  &,  ZFDOWN5(KLON,KLEV+1), ZFDNIR5(KLON,KLEV+1), ZFDUVS5(KLON,KLEV+1)&
  &,  ZFU5(KLON,KLEV+1)   , ZCU5(KLON,KLEV+1)&
  &,  ZCUP5(KLON,KLEV+1)  , ZCUNIR5(KLON,KLEV+1), ZCUUVS5(KLON,KLEV+1)&
  &,  ZFUP5(KLON,KLEV+1)  , ZFUNIR5(KLON,KLEV+1), ZFUUVS5(KLON,KLEV+1)&
  &,  ZRMU5(KLON)         , ZSEC5(KLON)         &
  &,  ZUD5(KLON,5,KLEV+1)

!- Perturbations

REAL_B :: ZAKI(KLON,2,NSW)&
  &,  ZCLD(KLON,KLEV)    , ZCLEAR(KLON) &
  &,  ZDSIG(KLON,KLEV)   , ZFACT(KLON)&
  &,  ZFD(KLON,KLEV+1)   , ZCD(KLON,KLEV+1)&
  &,  ZCDOWN(KLON,KLEV+1), ZCDNIR(KLON,KLEV+1), ZCDUVS(KLON,KLEV+1)&
  &,  ZFDOWN(KLON,KLEV+1), ZFDNIR(KLON,KLEV+1), ZFDUVS(KLON,KLEV+1)&
  &,  ZFU(KLON,KLEV+1)   , ZCU(KLON,KLEV+1)&
  &,  ZCUP(KLON,KLEV+1)  , ZCUNIR(KLON,KLEV+1), ZCUUVS(KLON,KLEV+1)&
  &,  ZFUP(KLON,KLEV+1)  , ZFUNIR(KLON,KLEV+1), ZFUUVS(KLON,KLEV+1)&
  &,  ZRMU(KLON)         , ZSEC(KLON)         &
  &,  ZUD(KLON,5,KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INU, JK, JKL, JL, JNU, INUVS, INUIR

!     ------------------------------------------------------------------

!*         1.     ABSORBER AMOUNTS AND OTHER USEFUL QUANTITIES
!                 --------------------------------------------

! 100 CONTINUE

CALL SWUTL &
 &( KIDIA , KFDIA  , KLON   , KLEV &

 &, PSCT5 , PCARDI5, PCLDSW5, PPMB5 , PPSOL5 &
 &, PRMU05, PTAVE5 , PWV5 &

 &, ZAKI5 , ZCLD5  , ZCLEAR5, ZDSIG5, ZFACT5, ZRMU5 , ZSEC5, ZUD5 &

 &, PSCT  , PCARDI , PCLDSW , PPMB  , PPSOL &
 &, PRMU0 , PTAVE  , PWV &

 &, ZAKI  , ZCLD   , ZCLEAR , ZDSIG , ZFACT , ZRMU  , ZSEC , ZUD &
 &)



!     ------------------------------------------------------------------

!*         2.     INTERVAL (0.25-0.68 MICRON): U.V. AND VISIBLE
!                 ---------------------------------------------

! 200 CONTINUE

IF (NSW.LE.4) THEN
  INUVS=1
  INUIR=2
ELSE IF (NSW.EQ.6) THEN
  INUVS=1
  INUIR=4
END IF

DO JK = 1 , KLEV+1
  DO JL = KIDIA,KFDIA
    ZFD(JL,JK) = _ZERO_
    ZFU(JL,JK) = _ZERO_
    ZCD(JL,JK) = _ZERO_
    ZCU(JL,JK) = _ZERO_
    
    ZFD5(JL,JK) = _ZERO_
    ZFU5(JL,JK) = _ZERO_
    ZCD5(JL,JK) = _ZERO_
    ZCU5(JL,JK) = _ZERO_
  ENDDO
ENDDO

DO JNU = INUVS , INUIR-1

  CALL SW1STL &
   &( KIDIA , KFDIA  , KLON  , KLEV  , KAER  , JNU    &

   &, PAER5 , PALBD5 , PALBP5, PCG5  , ZCLD5 , ZCLEAR5 &
   &, ZDSIG5, POMEGA5, POZ5  , ZRMU5 , ZSEC5 , PTAU5  , ZUD5  &

   &, ZFDUVS5, ZFUUVS5, ZCDUVS5, ZCUUVS5 &

   &, PAER  , PALBD  , PALBP , PCG   , ZCLD  , ZCLEAR &
   &, ZDSIG , POMEGA , POZ   , ZRMU  , ZSEC  , PTAU   , ZUD  &

   &, ZFDUVS, ZFUUVS , ZCDUVS, ZCUUVS &
   &)

  DO JK = 1 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZFD(JL,JK) = ZFD(JL,JK)+ZFDUVS(JL,JK)
      ZFD5(JL,JK)= ZFD5(JL,JK)+ZFDUVS5(JL,JK)
      ZFU(JL,JK) = ZFU(JL,JK)+ZFUUVS(JL,JK)
      ZFU5(JL,JK)= ZFU5(JL,JK)+ZFUUVS5(JL,JK)
      ZCD(JL,JK) = ZCD(JL,JK)+ZCDUVS(JL,JK)
      ZCD5(JL,JK)= ZCD5(JL,JK)+ZCDUVS5(JL,JK)
      ZCU(JL,JK) = ZCU(JL,JK)+ZCUUVS(JL,JK)
      ZCU5(JL,JK)= ZCU5(JL,JK)+ZCUUVS5(JL,JK)
    ENDDO
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*         3.     INTERVAL (0.68-4.00 MICRON): NEAR-INFRARED
!                 ------------------------------------------

! 300 CONTINUE


DO JK = 1 , KLEV+1
  DO JL = KIDIA,KFDIA
    ZFDOWN (JL,JK)=_ZERO_
    ZFUP   (JL,JK)=_ZERO_
    ZCDOWN (JL,JK)=_ZERO_
    ZCUP   (JL,JK)=_ZERO_

    ZFDOWN5(JL,JK)=_ZERO_
    ZFUP5  (JL,JK)=_ZERO_
    ZCDOWN5(JL,JK)=_ZERO_
    ZCUP5  (JL,JK)=_ZERO_
  ENDDO
ENDDO

DO JNU = INUIR , NSW

  CALL SWNITL &
   &( KIDIA  , KFDIA , KLON   , KLEV   , KAER  , JNU &

   &, PAER5  , ZAKI5 , PALBD5 , PALBP5 &
   &, PCG5   , ZCLD5 , ZCLEAR5 &
   &, ZDSIG5 ,POMEGA5, POZ5   , ZRMU5  , ZSEC5 , PTAU5, ZUD5      &
   &, PWV5   , PQS5 &
   &, ZFDNIR5,ZFUNIR5, ZCDNIR5, ZCUNIR5 &

   &, PAER   , ZAKI  , PALBD  , PALBP  &
   &, PCG    , ZCLD  , ZCLEAR &
   &, ZDSIG  , POMEGA, POZ    , ZRMU   , ZSEC  , PTAU , ZUD      &
   &, PWV    , PQS &
   &, ZFDNIR , ZFUNIR, ZCDNIR , ZCUNIR &
   &)

  DO JK = 1 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZFDOWN (JL,JK)=ZFDOWN (JL,JK)+ZFDNIR (JL,JK)
      ZFUP   (JL,JK)=ZFUP   (JL,JK)+ZFUNIR (JL,JK)
      ZCDOWN (JL,JK)=ZCDOWN (JL,JK)+ZCDNIR (JL,JK)
      ZCUP   (JL,JK)=ZCUP   (JL,JK)+ZCUNIR (JL,JK)

      ZFDOWN5(JL,JK)=ZFDOWN5(JL,JK)+ZFDNIR5(JL,JK)
      ZFUP5  (JL,JK)=ZFUP5  (JL,JK)+ZFUNIR5(JL,JK)
      ZCDOWN5(JL,JK)=ZCDOWN5(JL,JK)+ZCDNIR5(JL,JK)
      ZCUP5  (JL,JK)=ZCUP5  (JL,JK)+ZCUNIR5(JL,JK)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         4.     FILL THE DIAGNOSTIC ARRAYS
!                 --------------------------

! 400 CONTINUE

DO JL = KIDIA,KFDIA
  PFDNN(JL)=ZFDOWN5(JL,1)*ZFACT (JL)+ZFDOWN (JL,1)*ZFACT5(JL)
  PFDNV(JL)=ZFD5(JL,1)*ZFACT (JL)+ZFD (JL,1)*ZFACT5(JL)
  PFUPN(JL)=ZFUP5(JL,KLEV+1)*ZFACT (JL)+ZFUP (JL,KLEV+1)*ZFACT5(JL)
  PFUPV(JL)=ZFU5(JL,KLEV+1)*ZFACT (JL)+ZFU (JL,KLEV+1)*ZFACT5(JL)

  PCDNN(JL)=ZCDOWN5(JL,1)*ZFACT (JL)+ZCDOWN (JL,1)*ZFACT5(JL)
  PCDNV(JL)=ZCD5(JL,1)*ZFACT (JL)+ZCD (JL,1)*ZFACT5(JL)
  PCUPN(JL)=ZCUP5(JL,KLEV+1)*ZFACT (JL)+ZCUP (JL,KLEV+1)*ZFACT5(JL)
  PCUPV(JL)=ZCU5(JL,KLEV+1)*ZFACT (JL)+ZCU (JL,KLEV+1)*ZFACT5(JL)

  PFDNN5(JL)=ZFDOWN5(JL,1)*ZFACT5(JL)
  PFDNV5(JL)=ZFD5   (JL,1)*ZFACT5(JL)
  PFUPN5(JL)=ZFUP5(JL,KLEV+1)*ZFACT5(JL)
  PFUPV5(JL)=ZFU5 (JL,KLEV+1)*ZFACT5(JL)

  PCDNN5(JL)=ZCDOWN5(JL,1)*ZFACT5(JL)
  PCDNV5(JL)=ZCD5   (JL,1)*ZFACT5(JL)
  PCUPN5(JL)=ZCUP5(JL,KLEV+1)*ZFACT5(JL)
  PCUPV5(JL)=ZCU5 (JL,KLEV+1)*ZFACT5(JL)
ENDDO

DO JK = 1 , KLEV+1
  DO JL = KIDIA,KFDIA
    PFUP (JL,JK)  = (ZFUP (JL,JK)   + ZFU (JL,JK)) * ZFACT5(JL)&
     &+ (ZFUP5(JL,JK)   + ZFU5(JL,JK)) * ZFACT (JL)
    PFDOWN (JL,JK)= (ZFDOWN (JL,JK) + ZFD (JL,JK)) * ZFACT5(JL)&
     &+ (ZFDOWN5(JL,JK) + ZFD5(JL,JK)) * ZFACT (JL)
    PCUP(JL,JK)   = (ZCUP (JL,JK)   + ZCU (JL,JK)) * ZFACT5(JL)&
     &+ (ZCUP5(JL,JK)   + ZCU5(JL,JK)) * ZFACT (JL)
    PCDOWN (JL,JK)= (ZCDOWN (JL,JK) + ZCD (JL,JK)) * ZFACT5(JL)&
     &+ (ZCDOWN5(JL,JK) + ZCD5(JL,JK)) * ZFACT (JL)

    PFUP5(JL,JK)   = (ZFUP5(JL,JK)   + ZFU5(JL,JK)) * ZFACT5(JL)
    PFDOWN5(JL,JK) = (ZFDOWN5(JL,JK) + ZFD5(JL,JK)) * ZFACT5(JL)
    PCUP5(JL,JK)   = (ZCUP5(JL,JK)   + ZCU5(JL,JK)) * ZFACT5(JL)
    PCDOWN5(JL,JK) = (ZCDOWN5(JL,JK) + ZCD5(JL,JK)) * ZFACT5(JL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------


RETURN
END SUBROUTINE SWTL
