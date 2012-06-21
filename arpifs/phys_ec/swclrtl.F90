SUBROUTINE SWCLRTL &
 &( KIDIA  , KFDIA  , KLON   , KLEV   , KAER   , KNU &

 &, PAER5  , PALBP5 , PDSIG5 , PRAYL5 , PSEC5 &

 &, PCGAZ5 , PPIZAZ5, PRAY15 , PRAY25 , PREFZ5 , PRJ05  &
 &, PRK05  , PRMU05 , PTAUAZ5, PTRA15 , PTRA25 &

 &, PAER   , PALBP  , PDSIG  , PRAYL  , PSEC &

 &, PCGAZ  , PPIZAZ , PRAY1  , PRAY2  , PREFZ  , PRJ0  &
 &, PRK0   , PRMU0  , PTAUAZ , PTRA1  , PTRA2 &
 &)

!**** *SWCLRTL* - CLEAR-SKY COLUMN COMPUTATIONS
!                 -> TANGENT LINEAR <-  

!     PURPOSE.
!     --------
!           COMPUTES THE REFLECTIVITY AND TRANSMISSIVITY IN CASE OF
!     CLEAR-SKY COLUMN

!**   INTERFACE.
!     ----------

!          *SWCLRTL* IS CALLED EITHER FROM *SW1STL*, *SWNITL*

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
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-09-26
!        Modified : 99-05-17 M.Janiskova - correction of dimension
!                                          for prj0 and prk0
!                 2000-02-24 M.Janiskova - adopted for revised aerosols
!                                          as in swclr
!                 2002-05-06 M.Janiskova - adopted for 6 spectral intervals

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOESW    , ONLY : RTAUA    ,RPIZA    ,RCGA
USE YOERAD   , ONLY : NOVLP    ,NSW
USE YOERDI   , ONLY : REPCLC
USE YOERDU   , ONLY : REPSCT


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

REAL_B :: PAER5(KLON,6,KLEV), PALBP5(KLON,NSW)&
  &,  PDSIG5(KLON,KLEV)&
  &,  PRAYL5(KLON)&
  &,  PSEC5(KLON)

REAL_B ::&
     &PCGAZ5(KLON,KLEV)     &
  &,  PPIZAZ5(KLON,KLEV)&
  &,  PRAY15(KLON,KLEV+1)  , PRAY25(KLON,KLEV+1)&
  &,  PREFZ5(KLON,2,KLEV+1), PRJ05(KLON,6,KLEV+1)&
  &,  PRK05(KLON,6,KLEV+1) , PRMU05(KLON,KLEV+1)&
  &,  PTAUAZ5(KLON,KLEV)&
  &,  PTRA15(KLON,KLEV+1)  , PTRA25(KLON,KLEV+1)

REAL_B :: PAER(KLON,6,KLEV), PALBP(KLON,NSW)&
  &,  PDSIG(KLON,KLEV)&
  &,  PRAYL(KLON)&
  &,  PSEC(KLON)

REAL_B ::&
     &PCGAZ(KLON,KLEV)     &
  &,  PPIZAZ(KLON,KLEV)&
  &,  PRAY1(KLON,KLEV+1)  , PRAY2(KLON,KLEV+1)&
  &,  PREFZ(KLON,2,KLEV+1), PRJ0(KLON,6,KLEV+1)&
  &,  PRK0(KLON,6,KLEV+1) , PRMU0(KLON,KLEV+1)&
  &,  PTAUAZ(KLON,KLEV)&
  &,  PTRA1(KLON,KLEV+1)  , PTRA2(KLON,KLEV+1)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZC0I5(KLON,KLEV+1)&
  &,  ZCLE05(KLON,KLEV), ZCLEAR5(KLON) &
  &,  ZR215(KLON) , ZR225(KLON)&
  &,  ZR235(KLON) , ZSS05(KLON) , ZSCAT5(KLON)&
  &,  ZTR5(KLON,2,KLEV+1)

REAL_B :: ZC0I(KLON,KLEV+1)&
  &,  ZCLE0(KLON,KLEV), ZCLEAR(KLON) &
  &,  ZR21(KLON) , ZR22(KLON)&
  &,  ZR23(KLON) , ZSS0(KLON) , ZSCAT(KLON)&
  &,  ZTR(KLON,2,KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, IKLP1, IKM1, JA, JAE, JAJ, JK, JL, INU1

!     LOCAL REAL SCALARS
REAL_B :: ZBMU0, ZBMU05, ZBMU1, ZBMU15, ZCORAE, ZCORAE5,&
          &ZDEN, ZDEN0, ZDEN05, ZDEN1, ZDEN15, ZDEN5, &
          &ZFACOA, ZFACOA5, ZFF, ZFF5, ZGAP, ZGAP5, &
          &ZGAR, ZGAR5, ZMU0, ZMU05, ZMU1, ZMU15, ZMUE, &
          &ZMUE5, ZNUM, ZNUM5, ZRATIO, ZRATIO5, ZRE11, &
          &ZRE115, ZTO, ZTO5, ZTRAY, ZTRAY5, ZWW, ZWW5


!     ------------------------------------------------------------------

!*         1.    OPTICAL PARAMETERS FOR AEROSOLS AND RAYLEIGH
!                --------------------------------------------

! 100 CONTINUE

DO JK = 1 , KLEV+1
  DO JA = 1 , 6
    DO JL = KIDIA,KFDIA
      PRJ0 (JL,JA,JK) = _ZERO_
      PRJ05(JL,JA,JK) = _ZERO_
      PRK0 (JL,JA,JK) = _ZERO_
      PRK05(JL,JA,JK) = _ZERO_
    ENDDO
  ENDDO
ENDDO

! ------   NB: 'PAER' AEROSOLS ARE ENTERED FROM TOP TO BOTTOM

DO JK = 1 , KLEV
  IKL=KLEV+1-JK
  DO JL = KIDIA,KFDIA
    PCGAZ  (JL,JK) = _ZERO_
    PCGAZ5 (JL,JK) = _ZERO_
    PPIZAZ (JL,JK) = _ZERO_
    PPIZAZ5(JL,JK) = _ZERO_
    PTAUAZ (JL,JK) = _ZERO_
    PTAUAZ5(JL,JK) = _ZERO_
  ENDDO
  DO JAE=1,6
    DO JL = KIDIA,KFDIA
      PTAUAZ (JL,JK)=PTAUAZ (JL,JK)+PAER (JL,JAE,IKL)*RTAUA(KNU,JAE)
      PTAUAZ5(JL,JK)=PTAUAZ5(JL,JK)+PAER5(JL,JAE,IKL)*RTAUA(KNU,JAE)
      PPIZAZ (JL,JK)=PPIZAZ (JL,JK)+PAER (JL,JAE,IKL)&
       &* RTAUA(KNU,JAE)*RPIZA(KNU,JAE)
      PPIZAZ5(JL,JK)=PPIZAZ5(JL,JK)+PAER5(JL,JAE,IKL)&
       &* RTAUA(KNU,JAE)*RPIZA(KNU,JAE)
      PCGAZ (JL,JK) =  PCGAZ (JL,JK) +PAER (JL,JAE,IKL)&
       &* RTAUA(KNU,JAE)*RPIZA(KNU,JAE)*RCGA(KNU,JAE)
      PCGAZ5(JL,JK) =  PCGAZ5(JL,JK) +PAER5(JL,JAE,IKL)&
       &* RTAUA(KNU,JAE)*RPIZA(KNU,JAE)*RCGA(KNU,JAE)
    ENDDO
  ENDDO

  DO JL = KIDIA,KFDIA
    IF (KAER /= 0) THEN
      PCGAZ (JL,JK)=PCGAZ (JL,JK)/PPIZAZ5(JL,JK)&
       &-PCGAZ5(JL,JK)*PPIZAZ (JL,JK)/(PPIZAZ5(JL,JK)**2)
      PCGAZ5(JL,JK)=PCGAZ5(JL,JK)/PPIZAZ5(JL,JK)
      PPIZAZ (JL,JK)=PPIZAZ (JL,JK)/PTAUAZ5(JL,JK)&
       &-PPIZAZ5(JL,JK)*PTAUAZ(JL,JK)/(PTAUAZ5(JL,JK)**2)
      PPIZAZ5(JL,JK)=PPIZAZ5(JL,JK)/PTAUAZ5(JL,JK)
      ZTRAY  = PRAYL (JL) * PDSIG5(JL,JK)+ PRAYL5(JL) * PDSIG (JL,JK)
      ZTRAY5 = PRAYL5(JL) * PDSIG5(JL,JK)
      ZRATIO = ZTRAY / (ZTRAY5 + PTAUAZ5(JL,JK))&
       &- ZTRAY5* (ZTRAY  + PTAUAZ (JL,JK))&
       &/((ZTRAY5 + PTAUAZ5(JL,JK))**2)
      ZRATIO5= ZTRAY5 / (ZTRAY5 + PTAUAZ5(JL,JK))
      ZGAR  = PCGAZ (JL,JK)
      ZGAR5 = PCGAZ5(JL,JK)
      ZFF  = 2 * ZGAR * ZGAR5
      ZFF5 = ZGAR5 * ZGAR5
      PTAUAZ (JL,JK)=ZTRAY +PTAUAZ (JL,JK)*(_ONE_-PPIZAZ5(JL,JK)*&
       &ZFF5)&
       &+PTAUAZ5(JL,JK)&
       &*(  -PPIZAZ (JL,JK)*ZFF5-PPIZAZ5(JL,JK)*ZFF )
      PTAUAZ5(JL,JK)=ZTRAY5+PTAUAZ5(JL,JK)*(_ONE_-PPIZAZ5(JL,JK)*ZFF5)
      PCGAZ (JL,JK) = ZGAR *(_ONE_ - ZRATIO5) / (_ONE_ + ZGAR5)&
       &+ ZGAR5*(   - ZRATIO ) / (_ONE_ + ZGAR5)&
       &- ZGAR5*(_ONE_ - ZRATIO5) *ZGAR / ((_ONE_ + ZGAR5)**2)
      PCGAZ5(JL,JK) = ZGAR5*(_ONE_ - ZRATIO5) / (_ONE_ + ZGAR5)
      PPIZAZ (JL,JK) =ZRATIO &
       &+ ( (  -ZRATIO )*PPIZAZ5(JL,JK)*(_ONE_-ZFF5)&
       &+(_ONE_-ZRATIO5)*PPIZAZ (JL,JK)*(_ONE_-ZFF5)&
       &+(_ONE_-ZRATIO5)*PPIZAZ5(JL,JK)*(  -ZFF ) )&
       &/  (_ONE_ - PPIZAZ5(JL,JK) * ZFF5)&
       &-(_ONE_-ZRATIO5)*PPIZAZ5(JL,JK)*(_ONE_-ZFF5)&
       &*( - PPIZAZ (JL,JK) * ZFF5 &
       &- PPIZAZ5(JL,JK) * ZFF  )&
       &/ ((_ONE_ - PPIZAZ5(JL,JK) * ZFF5)**2)
      PPIZAZ5(JL,JK)= ZRATIO5 &
       &+ (_ONE_-ZRATIO5)*PPIZAZ5(JL,JK)*(_ONE_-ZFF5)&
       &/ (_ONE_ - PPIZAZ5(JL,JK) * ZFF5)
    ELSE
      ZTRAY  = PRAYL (JL) * PDSIG5(JL,JK)+ PRAYL5(JL) * PDSIG (JL,JK)
      ZTRAY5 = PRAYL5(JL) * PDSIG5(JL,JK)
      PTAUAZ (JL,JK) = ZTRAY
      PTAUAZ5(JL,JK) = ZTRAY5
      PCGAZ  (JL,JK) = _ZERO_
      PCGAZ5 (JL,JK) = _ZERO_
      PPIZAZ (JL,JK) = _ZERO_
      PPIZAZ5(JL,JK) = _ONE_-REPSCT
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         2.    TOTAL EFFECTIVE CLOUDINESS ABOVE A GIVEN LEVEL
!                ----------------------------------------------

! 200 CONTINUE

DO JL = KIDIA,KFDIA
  ZR23 (JL)       = _ZERO_
  ZR235(JL)       = _ZERO_
  ZC0I (JL,KLEV+1)= _ZERO_
  ZC0I5(JL,KLEV+1)= _ZERO_
  ZCLEAR (JL)     = _ZERO_
  ZCLEAR5(JL)     = _ONE_
  ZSCAT (JL)      = _ZERO_
  ZSCAT5(JL)      = _ZERO_
ENDDO

DO JK = 1 , KLEV
  IKL = KLEV+1 - JK
  IKLP1 = IKL + 1
  DO JL = KIDIA,KFDIA
    ZFACOA =     - PPIZAZ (JL,IKL)*  PCGAZ5(JL,IKL)**2 &
     &- PPIZAZ5(JL,IKL)*2*PCGAZ (JL,IKL)*PCGAZ5(JL,IKL)
    ZFACOA5 = _ONE_ - PPIZAZ5(JL,IKL)*  PCGAZ5(JL,IKL)**2
    ZCORAE  = ZFACOA  * PTAUAZ5(JL,IKL) * PSEC5(JL)&
     &+ ZFACOA5 * PTAUAZ (JL,IKL) * PSEC5(JL)&
     &+ ZFACOA5 * PTAUAZ5(JL,IKL) * PSEC (JL)
    ZCORAE5 = ZFACOA5 * PTAUAZ5(JL,IKL) * PSEC5(JL)
    ZR215(JL) = EXP(-ZCORAE5 )
    ZR21 (JL) = -ZCORAE * ZR215(JL)
    ZSS0 (JL) =   -ZR21 (JL)
    ZSS05(JL) = _ONE_-ZR215(JL)
    ZCLE0 (JL,IKL) = ZSS0 (JL)
    ZCLE05(JL,IKL) = ZSS05(JL)
    IF (NOVLP == 1 .OR. NOVLP == 4) THEN
!* maximum-random      
      IF (ZSS05(JL) >= ZSCAT5(JL)) THEN
        ZNUM = ZSS0 (JL)
        ZNUM5= ZSS05(JL)
      ELSE
        ZNUM  = ZSCAT (JL)
        ZNUM5 = ZSCAT5(JL)
      ENDIF
      IF (ZSCAT5(JL) <= _ONE_-REPCLC) THEN
        ZDEN  = ZSCAT (JL)
        ZDEN5 = ZSCAT5(JL)
      ELSE
        ZDEN  = _ZERO_
        ZDEN5 = _ONE_-REPCLC
      ENDIF
      ZCLEAR(JL) = ZCLEAR (JL) * (_ONE_-ZNUM5) / (_ONE_-ZDEN5)&
       &+ ZCLEAR5(JL) * (  -ZNUM ) / (_ONE_-ZDEN5)&
       &- ZCLEAR5(JL) * (_ONE_-ZNUM5) * (  -ZDEN )/((_ONE_-ZDEN5)**2)
      ZCLEAR5(JL)= ZCLEAR5(JL) * (_ONE_-ZNUM5) / (_ONE_-ZDEN5)
      ZC0I (JL,IKL) =     - ZCLEAR (JL)
      ZC0I5(JL,IKL) = _ONE_ - ZCLEAR5(JL)
      ZSCAT (JL) = ZSS0 (JL)
      ZSCAT5(JL) = ZSS05(JL)
    ELSEIF (NOVLP == 2) THEN
!* maximum
      IF (ZSS05(JL) >= ZSCAT5(JL)) THEN
        ZSCAT (JL) = ZSS0 (JL)
        ZSCAT5(JL) = ZSS05(JL)
      ENDIF
      ZC0I (JL,IKL) = ZSCAT (JL)
      ZC0I5(JL,IKL) = ZSCAT5(JL)
    ELSEIF (NOVLP == 3) THEN
!* random
      ZCLEAR (JL)=ZCLEAR (JL)*(_ONE_-ZSS05(JL))+ZCLEAR5(JL)*(   -ZSS0 (JL))
      ZCLEAR5(JL)=ZCLEAR5(JL)*(_ONE_-ZSS05(JL))
      ZSCAT (JL) =     - ZCLEAR (JL)
      ZSCAT5(JL) = _ONE_ - ZCLEAR5(JL)
      ZC0I (JL,IKL) = ZSCAT (JL)
      ZC0I5(JL,IKL) = ZSCAT5(JL)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         3.    REFLECTIVITY/TRANSMISSIVITY FOR PURE SCATTERING
!                -----------------------------------------------

! 300 CONTINUE

DO JL = KIDIA,KFDIA
  PRAY1 (JL,KLEV+1) = _ZERO_
  PRAY15(JL,KLEV+1) = _ZERO_
  PRAY2 (JL,KLEV+1) = _ZERO_
  PRAY25(JL,KLEV+1) = _ZERO_
  PREFZ (JL,2,1) = PALBP (JL,KNU)
  PREFZ5(JL,2,1) = PALBP5(JL,KNU)
  PREFZ (JL,1,1) = PALBP (JL,KNU)
  PREFZ5(JL,1,1) = PALBP5(JL,KNU)
  PTRA1 (JL,KLEV+1) = _ZERO_
  PTRA15(JL,KLEV+1) = _ONE_
  PTRA2 (JL,KLEV+1) = _ZERO_
  PTRA25(JL,KLEV+1) = _ONE_
ENDDO


DO JK = 2 , KLEV+1
  IKM1 = JK-1
  DO JL = KIDIA,KFDIA


!     ------------------------------------------------------------------

!*         3.1  EQUIVALENT ZENITH ANGLE
!               -----------------------

! 310 CONTINUE

    ZMUE  = (  -ZC0I (JL,JK)) * PSEC5(JL)&
     &+ (_ONE_-ZC0I5(JL,JK)) * PSEC (JL)&
     &+ ZC0I (JL,JK) * 1.66_JPRB
    ZMUE5 = (_ONE_-ZC0I5(JL,JK)) * PSEC5(JL)+ ZC0I5(JL,JK) * 1.66_JPRB
    PRMU0 (JL,JK) = -ZMUE/(ZMUE5**2)
    ZMU0  = PRMU0(JL,JK)
    PRMU05(JL,JK) = _ONE_/ZMUE5
    ZMU05 = PRMU05(JL,JK)


!     ------------------------------------------------------------------

!*         3.2  REFLECT./TRANSMISSIVITY DUE TO RAYLEIGH AND AEROSOLS
!               ----------------------------------------------------

! 320 CONTINUE

    ZGAP  = PCGAZ (JL,IKM1)
    ZGAP5 = PCGAZ5(JL,IKM1)
    ZWW   = PPIZAZ (JL,IKM1)
    ZWW5  = PPIZAZ5(JL,IKM1)
    ZTO   = PTAUAZ (JL,IKM1)
    ZTO5  = PTAUAZ5(JL,IKM1)
    ZBMU0 =      - 0.75_JPRB * ZGAP  * ZMU05- 0.75_JPRB * ZGAP5 * ZMU0
    ZBMU05 = _HALF_ - 0.75_JPRB * ZGAP5 * ZMU05

    ZDEN0  =&
     &( - ZWW + ZBMU0*ZWW5 + ZBMU05*ZWW ) * ZTO5 / ZMU05 &
     &+ (_ONE_ - ZWW5 + ZBMU05 * ZWW5) * ZTO  / ZMU05 &
     &+ (_ONE_ - ZWW5 + ZBMU05 * ZWW5) * ZTO5 *(-ZMU0)&
     &/(ZMU05**2)&
     &+ ( -ZWW ) * (_ONE_ - ZWW5 +_TWO_*ZBMU05*ZWW5)*ZTO5**2 / ZMU05**2 &
     &+ (1-ZWW5) * (   - ZWW  +_TWO_*ZBMU0 *ZWW5 +_TWO_*ZBMU05*ZWW )&
     &*ZTO5**2 / ZMU05**2 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU05*ZWW5)*2*ZTO *ZTO5 &
     &/ ZMU05**2 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU05*ZWW5)*ZTO5**2 &
     &*(-2*ZMU0*ZMU05)/ ZMU05**4
    ZDEN05= _ONE_ + (_ONE_ - ZWW5 + ZBMU05 * ZWW5) * ZTO5 / ZMU05 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU05*ZWW5)*ZTO5**2 / ZMU05**2
!--> change in programmation     
    PRAY1 (JL,IKM1) = ZBMU0  * ZWW5 * ZTO5 / (ZMU05 * ZDEN05)&
     &+ ZBMU05 * ZWW  * ZTO5 / (ZMU05 * ZDEN05)&
     &+ ZBMU05 * ZWW5 * ZTO  / (ZMU05 * ZDEN05)&
     &+ ZBMU05 * ZWW5 * ZTO5 &
     &* (-ZMU0 *ZDEN05 - ZMU05*ZDEN0 )&
     &/ ((ZMU05 * ZDEN05)**2)
!--> original      
!      PRAY15(JL,IKM1) = ZBMU05 * ZWW5 * ZTO5 / ZMU05 / ZDEN05
    PRAY15(JL,IKM1) = ZBMU05 * ZWW5 * ZTO5 / (ZMU05 * ZDEN05)
    PTRA1 (JL,IKM1) = -ZDEN0 /(ZDEN05**2)
    PTRA15(JL,IKM1) = _ONE_ / ZDEN05

    ZMU1  = _ZERO_
    ZMU15 = _HALF_
    ZBMU1  =     - 0.75_JPRB * ZGAP  * ZMU15- 0.75_JPRB * ZGAP5 * ZMU1
    ZBMU15 = _HALF_ - 0.75_JPRB * ZGAP5 * ZMU15
    ZDEN1  =&
     &( - ZWW + ZBMU1*ZWW5 + ZBMU15*ZWW ) * ZTO5 / ZMU15 &
     &+ (_ONE_ - ZWW5 + ZBMU15 * ZWW5) * ZTO  / ZMU15 &
     &+ (_ONE_ - ZWW5 + ZBMU15 * ZWW5) * ZTO5 *(-ZMU1)&
     &/(ZMU15**2)&
     &+ ( -ZWW ) * (_ONE_ - ZWW5 +_TWO_*ZBMU15*ZWW5)*ZTO5**2 / ZMU15**2 &
     &+ (1-ZWW5) * (   - ZWW  +_TWO_*ZBMU1 *ZWW5 +_TWO_*ZBMU15*ZWW )&
     &*ZTO5**2 / ZMU15**2 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU15*ZWW5)*2*ZTO *ZTO5 &
     &/ ZMU15**2 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU15*ZWW5)*ZTO5**2 &
     &*(-2*ZMU1*ZMU15)/ ZMU15**4
    ZDEN15= _ONE_ + (_ONE_ - ZWW5 + ZBMU15 * ZWW5) * ZTO5 / ZMU15 &
     &+ (1-ZWW5) * (_ONE_ - ZWW5 +_TWO_*ZBMU15*ZWW5)*ZTO5**2 / ZMU15**2
!--> change in programmation     
    PRAY2 (JL,IKM1) = ZBMU1  * ZWW5 * ZTO5 / (ZMU15 * ZDEN15)&
     &+ ZBMU15 * ZWW  * ZTO5 / (ZMU15 * ZDEN15)&
     &+ ZBMU15 * ZWW5 * ZTO  / (ZMU15 * ZDEN15)&
     &+ ZBMU15 * ZWW5 * ZTO5 &
     &* (-ZMU1 *ZDEN15 - ZMU15*ZDEN1 )&
     &/ ((ZMU15 * ZDEN15)**2)
!--> original      
!      PRAY25(JL,IKM1) = ZBMU15 * ZWW5 * ZTO5 / ZMU15 / ZDEN15
    PRAY25(JL,IKM1) = ZBMU15 * ZWW5 * ZTO5 / (ZMU15 * ZDEN15)
    PTRA2 (JL,IKM1) = -ZDEN1 /(ZDEN15**2)
    PTRA25(JL,IKM1) = _ONE_ / ZDEN15


    PREFZ (JL,1,JK) =  PRAY1 (JL,IKM1)&
     &+ ( PREFZ (JL,1,IKM1) * PTRA15(JL,IKM1) * PTRA25(JL,IKM1)&
     &+ PREFZ5(JL,1,IKM1) * PTRA1 (JL,IKM1) * PTRA25(JL,IKM1)&
     &+ PREFZ5(JL,1,IKM1) * PTRA15(JL,IKM1) * PTRA2 (JL,IKM1) )&
     &/ (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))&
     &- PREFZ5(JL,1,IKM1) * PTRA15(JL,IKM1) * PTRA25(JL,IKM1)&
     &* ( -PRAY2 (JL,IKM1)*PREFZ5(JL,1,IKM1)&
     &-PRAY25(JL,IKM1)*PREFZ (JL,1,IKM1) )&
     &/  (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))**2
    PREFZ5(JL,1,JK) =  PRAY15(JL,IKM1)&
     &+ PREFZ5(JL,1,IKM1) * PTRA15(JL,IKM1)&
     &* PTRA25(JL,IKM1)&
     &/ (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))

    ZTR (JL,1,IKM1) =  PTRA1 (JL,IKM1)&
     &/  (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))&
     &-  PTRA15(JL,IKM1)&
     &* (-PRAY2 (JL,IKM1)*PREFZ5(JL,1,IKM1)&
     &-PRAY25(JL,IKM1)*PREFZ (JL,1,IKM1))&
     &/  (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))**2
    ZTR5(JL,1,IKM1) =  PTRA15(JL,IKM1)&
     &/  (_ONE_-PRAY25(JL,IKM1)*PREFZ5(JL,1,IKM1))

    PREFZ (JL,2,JK) =  PRAY1 (JL,IKM1)&
     &+ PREFZ (JL,2,IKM1) * PTRA15(JL,IKM1) * PTRA25(JL,IKM1)&
     &+ PREFZ5(JL,2,IKM1) * PTRA1 (JL,IKM1) * PTRA25(JL,IKM1)&
     &+ PREFZ5(JL,2,IKM1) * PTRA15(JL,IKM1) * PTRA2 (JL,IKM1)
    PREFZ5(JL,2,JK) =  PRAY15(JL,IKM1)&
     &+ PREFZ5(JL,2,IKM1) * PTRA15(JL,IKM1) * PTRA25(JL,IKM1) 

    ZTR (JL,2,IKM1) = PTRA1 (JL,IKM1)
    ZTR5(JL,2,IKM1) = PTRA15(JL,IKM1)

  ENDDO
ENDDO

DO JL = KIDIA,KFDIA
  ZMUE  = (  -ZC0I (JL,1))*PSEC5(JL)&
   &+ (_ONE_-ZC0I5(JL,1))*PSEC (JL)+ZC0I (JL,1)*1.66_JPRB
  ZMUE5 = (_ONE_-ZC0I5(JL,1))*PSEC5(JL)+ZC0I5(JL,1)*1.66_JPRB
  PRMU0 (JL,1)=-ZMUE/(ZMUE5**2)
  PRMU05(JL,1)=_ONE_/ZMUE5
ENDDO


!     ------------------------------------------------------------------

!*         3.5    REFLECT./TRANSMISSIVITY BETWEEN SURFACE AND LEVEL
!                 -------------------------------------------------

! 350 CONTINUE

IF (NSW <= 4) THEN
  INU1=1
ELSE IF (NSW == 6) THEN
  INU1=3
END IF

IF (KNU <= INU1) THEN
  JAJ = 2
  DO JL = KIDIA,KFDIA
    PRJ0 (JL,JAJ,KLEV+1) = _ZERO_
    PRJ05(JL,JAJ,KLEV+1) = _ONE_
    PRK0 (JL,JAJ,KLEV+1) = PREFZ (JL, 1,KLEV+1)
    PRK05(JL,JAJ,KLEV+1) = PREFZ5(JL, 1,KLEV+1)
  ENDDO

  DO JK = 1 , KLEV
    IKL = KLEV+1 - JK
    IKLP1 = IKL + 1
    DO JL = KIDIA,KFDIA
      ZRE11 = PRJ0 (JL,JAJ,IKLP1) * ZTR5(JL,  1,IKL)&
       &+ PRJ05(JL,JAJ,IKLP1) * ZTR (JL,  1,IKL)
      ZRE115= PRJ05(JL,JAJ,IKLP1) * ZTR5(JL,  1,IKL)
      PRJ0 (JL,JAJ,IKL) = ZRE11
      PRJ05(JL,JAJ,IKL) = ZRE115
      PRK0 (JL,JAJ,IKL) = ZRE11  * PREFZ5(JL,  1,IKL)&
       &+ ZRE115 * PREFZ (JL,  1,IKL)
      PRK05(JL,JAJ,IKL) = ZRE115 * PREFZ5(JL,  1,IKL)
    ENDDO
  ENDDO

ELSE

  DO JAJ = 1 , 2
    DO JL = KIDIA,KFDIA
      PRJ0 (JL,JAJ,KLEV+1) = _ZERO_
      PRJ05(JL,JAJ,KLEV+1) = _ONE_
      PRK0 (JL,JAJ,KLEV+1) = PREFZ (JL,JAJ,KLEV+1)
      PRK05(JL,JAJ,KLEV+1) = PREFZ5(JL,JAJ,KLEV+1)
    ENDDO

    DO JK = 1 , KLEV
      IKL = KLEV+1 - JK
      IKLP1 = IKL + 1
      DO JL = KIDIA,KFDIA
        ZRE11 = PRJ0 (JL,JAJ,IKLP1) * ZTR5(JL,JAJ,IKL)&
         &+ PRJ05(JL,JAJ,IKLP1) * ZTR (JL,JAJ,IKL)
        ZRE115= PRJ05(JL,JAJ,IKLP1) * ZTR5(JL,JAJ,IKL)
        PRJ0 (JL,JAJ,IKL) = ZRE11
        PRJ05(JL,JAJ,IKL) = ZRE115
        PRK0 (JL,JAJ,IKL) = ZRE11  * PREFZ5(JL,JAJ,IKL)&
         &+ ZRE115 * PREFZ (JL,JAJ,IKL)
        PRK05(JL,JAJ,IKL) = ZRE115 * PREFZ5(JL,JAJ,IKL)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SWCLRTL
