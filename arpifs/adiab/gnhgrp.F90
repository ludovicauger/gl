SUBROUTINE GNHGRP (KPROMA,KSTART ,KPROF  ,KFLEV  ,PVC ,PVBH &
                  &,PRTR  ,PRTL   ,PRTM   ,PREL   ,PREM &
                  &,PRPP  ,PLNPR  ,PALPH  ,PRE0  , POROGL,POROGM &
                  &,PRE0F ,POROGLL,POROGMM,POROGLM &
                  &,PSPDT0L,PSPDT0M &
                  &,PVORT0,PDIVT0 ,PSVDT0  ,PSVDT0L,PSVDT0M &
                  &,PSVDAUX0 ,PSVDAUX0L ,PSVDAUX0M &
                  &,PUT0  ,PUT0L  ,PVT0   ,PVT0L   ,PSPDT0 &
                  &,PRDELP,PTT0   ,PTT0L  ,PTT0M &
                  &,PRGTR  ,PSITLAF,PSIDPHI,PSITLAH &
                  &,PSGRTL,PSGRTM ,PGPHL ,PGPHM   ,PGRAWL ,PGRAWM &
                  &,CDLOCK)

#ifdef DOC
!**** *GNHGRP* - Computation of the pressure force in nonhydrostatic

!     Purpose.
!     --------
!               Computation of the pressure force in nonhydrostatic

!**   Interface.
!     ----------
!        *CALL* *GNHGRP(...

!        Explicit arguments :
!        --------------------
!     KPROMA                  :  horizontal dimension
!     KSTART                  :  start of work
!     KPROF                   :  working length
!     KFLEV                   :  number of levels
!     PVC            (KFLEV)  :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PVBH         (0:KFLEV)  :  VB(J)
!     PRTR  (KPROMA,  KFLEV)  :  R(air)*temperature/(1+PROND)
!     PRTL  (KPROMA,  KFLEV)  :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV)  :  meridional component of GRAD(RT)
!     PREL  (KPROMA)          :  zonal gradient of surface pressure
!     PREM  (KPROMA)          :  meridional gradient of surface pressure
!     PRPP  (KPROMA   KFLEV)  :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV)  :  approx of log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV)  :  alpha l
!     PRE0  (KPROMA,0:KFLEV)  :  half-level pressure
!     POROGL(KPROMA)          :  zonal gradient of orography
!     POROGM(KPROMA)          :  meridional gradient of orography
!     PRE0F (KPROMA,  KFLEV)  :  full level pressure
!     POROGLL(KPROMA)         :  second zonal gradient of orography
!     POROGMM(KPROMA)         :  second meridional gradient of orography
!     POROGLM(KPROMA)         :  second mixed gradient of orography
!     PSPDT0L(KPROMA, KFLEV)  :  zonal comp. of P gradient (according to NPDVAR)
!     PSPDT0M(KPROMA, KFLEV)  :  meridional comp. of P gradient (according to NPDVAR)
!     PVORT0(KPROMA,  KFLEV)  :  vorticity
!     PDIVT0(KPROMA,  KFLEV)  :  divergence
!     PSVDT0 (KPROMA, KFLEV)  :  pseudo vert. divergence d (according to NVDVAR)
!     PSVDT0L(KPROMA, KFLEV)  :  zonal comp. of d gradient (according to NVDVAR)
!     PSVDT0M(KPROMA, KFLEV)  :  meridional comp. of d gradient (according to NVDVAR)
!     PSVDAUX0(KPROMA,KFLEV)  :  auxiliary variable for pseudo vert. div. (NVDVAR=4)
!     PSVDAUX0L(KPROMA,KFLEV) :  zonal comp.of aux.variable gradient (NVDVAR=4)
!     PSVDAUX0M(KPROMA,KFLEV) :  mer.comp. of aux.variable gradient (NVDVAR=4)
!     PUT0  (KPROMA,  KFLEV)  :  zonal wind component
!     PUT0L (KPROMA,  KFLEV)  :  zonal derivative of zonal wind component
!     PVT0  (KPROMA,  KFLEV)  :  meridional wind component
!     PVT0L (KPROMA,  KFLEV)  :  meridional derivative of mer. wind component
!     PSPDT0(KPROMA,  KFLEV)  :  pressure departure P (according to NPDVAR)
!     PRDELP(KPROMA,  KFLEV)  :  1./(Pk - Pk-1)
!     PTT0  (KPROMA,  KFLEV)  :  temperature at t.
!     PTT0L (KPROMA,  KFLEV)  :  zonal comp. of the temperature gradient
!     PTT0M (KPROMA,  KFLEV)  :  meridian comp. of the temperature gradient
!     PRGTR (KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!     PSITLAF        (KFLEV)  :  full-level basic pressure
!     PSIDPHI        (KFLEV)  :  basic geopot. diff. accros layers
!     PSITLAH      (0:KFLEV)  :  half-level basic pressure
!     PSGRTL(KPROMA,  KFLEV)  :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV)  :  meridional comp. of pressure gradient force
!     PGPHL (KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM (KPROMA,0:KFLEV)  :  meridional comp. of geopotential gradient
!     PGRAWL(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!     PGRAWM(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------


!     Reference.
!     ----------
!        See  documentation

!     Author.
!     -------
!        Radmila Bubnova

!     Modifications.
!     --------------
!        Original : 93-05-04
!     Radmila B.  : 01-01-24: cleaning of conceptual errors & happy
!                             cancellation
!     P. Smolikova 01-03-30 : variables for pressure departure and 
!                             pseudo vert. divergence
!     C. Fischer  : 02-07-09: add cdlock and intents
!     P. Smolikova 02-09-30 : variable d4 in NH
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDYN  , ONLY : SITR, NPDVAR
USE YOMDYNA , ONLY : NVDVAR

IMPLICIT NONE


! * INPUT:
INTEGER_M, INTENT(IN) :: KPROMA
INTEGER_M, INTENT(IN) :: KSTART
INTEGER_M, INTENT(IN) :: KPROF
INTEGER_M, INTENT(IN) :: KFLEV
REAL_B, INTENT(IN) :: PVC           (KFLEV)
REAL_B, INTENT(IN) :: PVBH          (0:KFLEV)
REAL_B, INTENT(IN) :: PRTR   (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PRTL   (KPROMA,KFLEV)    , PRTM   (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PREL   (KPROMA)          , PREM   (KPROMA)
REAL_B, INTENT(IN) :: PRPP   (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PLNPR  (KPROMA,KFLEV)    , PALPH  (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PRE0   (KPROMA,0:KFLEV)
REAL_B, INTENT(IN) :: POROGL (KPROMA)          , POROGM (KPROMA)
REAL_B, INTENT(IN) :: PRE0F  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: POROGLL(KPROMA)          , POROGMM(KPROMA)
REAL_B, INTENT(IN) :: POROGLM(KPROMA)
REAL_B, INTENT(IN) :: PSPDT0L (KPROMA,KFLEV)    , PSPDT0M (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PVORT0 (KPROMA,KFLEV)    , PDIVT0 (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PSVDT0  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PSVDT0L (KPROMA,KFLEV)    , PSVDT0M (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PSVDAUX0(KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PSVDAUX0L(KPROMA,KFLEV)   , PSVDAUX0M (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PUT0   (KPROMA,KFLEV)    , PVT0   (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PUT0L  (KPROMA,KFLEV)    , PVT0L  (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PRGTR  (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PRDELP (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PTT0   (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PTT0L  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PTT0M  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PSPDT0  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PSITLAF(KFLEV)           , PSIDPHI(KFLEV)
REAL_B, INTENT(IN) :: PSITLAH(0:KFLEV)

! * OUTPUT:
REAL_B, INTENT(OUT) :: PSGRTL(KPROMA,  KFLEV) , PSGRTM(KPROMA,  KFLEV)
REAL_B, INTENT(OUT) :: PGPHL (KPROMA,0:KFLEV) , PGPHM (KPROMA,0:KFLEV)
REAL_B, INTENT(OUT) :: PGRAWL(KPROMA,0:KFLEV) , PGRAWM(KPROMA,0:KFLEV)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZTILP (KPROMA,0:KFLEV)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZAL, ZCLPS, ZCORR, ZGD, ZGLNPL, ZGRAPS,&
          &ZGLNPM, ZGPFL, ZGPFM, ZGT, ZGT2, &
          &ZPOMER, ZROND, ZRPRP1, ZRT, ZRTG, ZRTG0, ZRTG3, &
          &ZRTG1, ZRTG2, ZUT0M, ZVT0M, ZHAPPYL, ZHAPPYM, &
          &ZSPD0L, ZSPD0M

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GNHGRP') CALL ABOR1('GNHGRP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------


DO JROF=KSTART,KPROF
  PGPHL (JROF,KFLEV)=POROGL(JROF)
  PGPHM (JROF,KFLEV)=POROGM(JROF)
  PGRAWL(JROF,KFLEV)=PUT0L(JROF,KFLEV)*POROGL (JROF) +&
   &PUT0 (JROF,KFLEV)*POROGLL(JROF) +&
   &PVT0L(JROF,KFLEV)*POROGM (JROF) +&
   &PVT0 (JROF,KFLEV)*POROGLM(JROF)

  ZUT0M = PVT0L (JROF,KFLEV) - PVORT0(JROF,KFLEV)
  ZVT0M = PDIVT0(JROF,KFLEV) - PUT0L (JROF,KFLEV)

  PGRAWM(JROF,KFLEV)=ZUT0M            *POROGL (JROF) +&
   &PUT0 (JROF,KFLEV)*POROGLM(JROF) +&
   &ZVT0M            *POROGM (JROF) +&
   &PVT0 (JROF,KFLEV)*POROGMM(JROF)

  ZTILP (JROF,0)     = _ZERO_
  IF (NPDVAR == 0) THEN
    ZTILP (JROF,KFLEV) = PSITLAH(KFLEV)*PSPDT0(JROF,KFLEV)
  ELSEIF (NPDVAR == 1) THEN
    ZTILP (JROF,KFLEV) = PRE0(JROF,KFLEV)*PSPDT0(JROF,KFLEV)
  ELSEIF (NPDVAR == 2) THEN
    ZTILP (JROF,KFLEV) = PRE0(JROF,KFLEV)*&
     &(EXP( PSPDT0(JROF,KFLEV) ) - _ONE_ )
  ENDIF

ENDDO

DO JLEV=1,KFLEV-1
  DO JROF=KSTART,KPROF

    IF (NPDVAR == 0) THEN
      ZTILP (JROF,JLEV) = PSITLAH(JLEV) * _HALF_*(&
       &PSPDT0(JROF,JLEV)+PSPDT0(JROF,JLEV+1) )
    ELSEIF (NPDVAR == 1) THEN
      ZTILP (JROF,JLEV) = PRE0(JROF,JLEV) * _HALF_*(&
       &PSPDT0(JROF,JLEV)+PSPDT0(JROF,JLEV+1) )
    ELSEIF (NPDVAR == 2) THEN
      ZTILP (JROF,JLEV) = PRE0(JROF,JLEV) * (&
       &EXP(_HALF_*( PSPDT0(JROF,JLEV)+PSPDT0(JROF,JLEV+1) ))&
       &-_ONE_)
    ENDIF

  ENDDO
ENDDO

DO JLEV=KFLEV,1,-1
  DO JROF=KSTART,KPROF

    IF (JLEV > 1) THEN
      ZGD = PVC(JLEV)*PRPP(JROF,JLEV)
    ELSEIF (JLEV == 1) THEN
      ZGD = _ZERO_
    ENDIF

    IF (NPDVAR==0) THEN
      ZROND = PSPDT0(JROF,JLEV)*PSITLAF(JLEV)/PRE0F(JROF,JLEV)
      ZCORR = PLNPR(JROF,JLEV)/(_ONE_+ZROND)
      ZGT=PRTR(JROF,JLEV)*(ZCORR*ZROND*PRGTR(JROF,JLEV) - ZGD)
      ZGT2 = ZCORR * PSITLAF(JLEV) * PRTR(JROF,JLEV)/PRE0F(JROF,JLEV)
      ZSPD0L = ((PSITLAF(JLEV)/PRE0F(JROF,JLEV)) * (&
       &PSPDT0L(JROF,JLEV) - PSPDT0(JROF,JLEV) * &
       &PRGTR(JROF,JLEV) * PREL(JROF)) )/(_ONE_+ZROND)
      ZSPD0M = ((PSITLAF(JLEV)/PRE0F(JROF,JLEV)) * (&
       &PSPDT0M(JROF,JLEV) - PSPDT0(JROF,JLEV) * &
       &PRGTR(JROF,JLEV) * PREM(JROF)) )/(_ONE_+ZROND)

    ELSEIF (NPDVAR==1) THEN
      ZROND = PSPDT0(JROF,JLEV)
      ZCORR = PLNPR(JROF,JLEV)/(_ONE_+ZROND)
      ZGT= - PRTR(JROF,JLEV) * ZGD
      ZGT2 = ZCORR * PRTR(JROF,JLEV)
      ZSPD0L = PSPDT0L(JROF,JLEV)/(_ONE_+ZROND)
      ZSPD0M = PSPDT0M(JROF,JLEV)/(_ONE_+ZROND)

    ELSEIF (NPDVAR==2) THEN
      ZROND = EXP(PSPDT0(JROF,JLEV))-_ONE_
      ZCORR = PLNPR(JROF,JLEV)/(_ONE_+ZROND)
      ZGT= - PRTR(JROF,JLEV) * ZGD
      ZGT2 = ZCORR * (_ONE_ + ZROND) * PRTR(JROF,JLEV)
      ZSPD0L = PSPDT0L(JROF,JLEV)
      ZSPD0M = PSPDT0M(JROF,JLEV)
    ENDIF

    PGPHL (JROF,JLEV-1)= PGPHL (JROF,JLEV)&
     &+ZCORR*PRTL(JROF,JLEV)&
     &+ZGT*PREL(JROF)&
     &-ZGT2*PSPDT0L(JROF,JLEV)
    PGPHM (JROF,JLEV-1)= PGPHM(JROF,JLEV)&
     &+ZCORR*PRTM(JROF,JLEV)&
     &+ZGT*PREM(JROF)&
     &-ZGT2*PSPDT0M(JROF,JLEV)

    IF (NVDVAR==0) THEN
      PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) + PSIDPHI(JLEV) * PSVDT0L(JROF,JLEV)
      PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) + PSIDPHI(JLEV) * PSVDT0M(JROF,JLEV)

    ELSEIF (NVDVAR==1) THEN
      PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) + PSIDPHI(JLEV) *(&
       &  PTT0(JROF,JLEV) * PSVDT0L(JROF,JLEV) &
       &+ PTT0L(JROF,JLEV) * PSVDT0(JROF,JLEV) )/SITR
      PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) + PSIDPHI(JLEV) *(&
       &  PTT0(JROF,JLEV) * PSVDT0M(JROF,JLEV) &
       &+ PTT0M(JROF,JLEV) * PSVDT0(JROF,JLEV) )/SITR

    ELSEIF (NVDVAR==2) THEN
      PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) + (_ONE_+ZROND) * (&
       & PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0L(JROF,JLEV) &
       & + PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0(JROF,JLEV) * ZSPD0L &
       & - PSVDT0(JROF,JLEV) * (PGPHL(JROF,JLEV)-PGPHL(JROF,JLEV-1)) )
      PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) + (_ONE_+ZROND) * (&
       & PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0M(JROF,JLEV) &
       & + PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0(JROF,JLEV) * ZSPD0M &
       & - PSVDT0(JROF,JLEV) * (PGPHM(JROF,JLEV)-PGPHM(JROF,JLEV-1)) )
      
    ELSEIF (NVDVAR==3) THEN
      PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) &
       & + (PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0L(JROF,JLEV) &
       & - PSVDT0(JROF,JLEV) * (PGPHL(JROF,JLEV)-PGPHL(JROF,JLEV-1)) )
      PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) &
       & + (PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDT0M(JROF,JLEV) &
       & - PSVDT0(JROF,JLEV) * (PGPHM(JROF,JLEV)-PGPHM(JROF,JLEV-1)) )

    ELSEIF (NVDVAR==4) THEN
      PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) &
       & + (PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDAUX0L(JROF,JLEV) &
       & - PSVDAUX0(JROF,JLEV) * (PGPHL(JROF,JLEV)-PGPHL(JROF,JLEV-1)) )

      PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) &
       & + (PRTR(JROF,JLEV) * PLNPR(JROF,JLEV) * PSVDAUX0M(JROF,JLEV) &
       & - PSVDAUX0(JROF,JLEV) * (PGPHM(JROF,JLEV)-PGPHM(JROF,JLEV-1)) )

    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

! the total pressure gradient force is composed from three main terms:
!
! pressure force = grad phi + dparc p_tilde/dparc pi * grad_phi +
!                  RT grad ln (total pressure)
!
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZAL   = PALPH(JROF,JLEV)

!  (p-pi)/pi for diff. variables for pressure departure
    IF (NPDVAR==0) THEN
      ZROND = PSPDT0(JROF,JLEV)*PSITLAF(JLEV)/PRE0F(JROF,JLEV)
    ELSEIF (NPDVAR==1) THEN
      ZROND = PSPDT0(JROF,JLEV)
    ELSEIF (NPDVAR==2) THEN
      ZROND = EXP(PSPDT0(JROF,JLEV))-_ONE_
    ENDIF

    ZRPRP1= _ONE_/(_ONE_+ZROND)
    ZPOMER= (ZTILP(JROF,JLEV)-ZTILP(JROF,JLEV-1))*PRDELP(JROF,JLEV)
    ZCLPS = ZAL*ZROND*ZRPRP1*PRGTR(JROF,JLEV)
    ZGRAPS= PVC(JLEV)*PRDELP(JROF,JLEV)*((_ONE_/PRE0(JROF,JLEV)) - &
     &PLNPR(JROF,JLEV)*PRDELP(JROF,JLEV))
    ZRT   = PRTR(JROF,JLEV)

    IF (NPDVAR==0) THEN
      ZRTG  = ZRT*( ZCLPS + ZGRAPS )
      ZRTG0 = ZRT*( ZCLPS + PVBH(JLEV)/PRE0(JROF,JLEV) )
      ZRTG1 = ZAL*ZRPRP1
      ZRTG3 = ZRT*PSITLAF(JLEV)/PRE0F(JROF,JLEV)
      ZRTG2 = ZRTG1*ZRTG3
    ELSEIF (NPDVAR==1) THEN
      ZRTG  = ZRT*ZGRAPS
      ZRTG0 = ZRT*( PVBH(JLEV)/PRE0(JROF,JLEV) +&
       &ZROND*PRGTR(JROF,JLEV) )
      ZRTG1 = ZAL*ZRPRP1
      ZRTG2 = ZRT*ZRTG1
      ZRTG3 = ZRT
    ELSEIF (NPDVAR==2) THEN
      ZRTG  = ZRT*ZGRAPS
      ZRTG0 = ZRT*( PVBH(JLEV)/PRE0(JROF,JLEV) +&
       &ZROND*PRGTR(JROF,JLEV) )
      ZRTG1 = ZAL*ZRPRP1
      ZRTG2 = ZRT*ZAL
      ZRTG3 = ZRT*(ZROND+1)
    ENDIF

!
! first part of RT grad ln (total pressure) containing grad P_hat
! grad P, grad q_hat resp.
!
    ZGLNPL = ZRTG3 * PSPDT0L(JROF,JLEV)
    ZGLNPM = ZRTG3 * PSPDT0M(JROF,JLEV)
!
! total full-level geopotential gradient which needs to be multiplied
! by dparc p_tilde/dparc pi
!
    ZGPFL            = PGPHL(JROF,JLEV)+ZRTG* PREL(JROF) + ZRTG1*&
     &PRTL(JROF,JLEV)  -ZRTG2*PSPDT0L(JROF,JLEV)
    ZGPFM            = PGPHM(JROF,JLEV)+ZRTG* PREM(JROF) + ZRTG1*&
     &PRTM(JROF,JLEV)  -ZRTG2*PSPDT0M(JROF,JLEV)
!
! full-level geopotential gradient (term multiplied by 1) 
! happilly cancelling with the second part of RT grad ln (total pressure) 
! containing grad pi (in fact grad pi_s)
!
    ZHAPPYL          = PGPHL(JROF,JLEV)+ZRTG0* PREL(JROF) + ZRTG1*&
     &PRTL(JROF,JLEV)  -ZRTG2*PSPDT0L(JROF,JLEV)
    ZHAPPYM          = PGPHM(JROF,JLEV)+ZRTG0* PREM(JROF) + ZRTG1*&
     &PRTM(JROF,JLEV)  -ZRTG2*PSPDT0M(JROF,JLEV)
!
! pressure force 
!
    PSGRTL(JROF,JLEV) = ZHAPPYL + ZGPFL*ZPOMER + ZGLNPL
    PSGRTM(JROF,JLEV) = ZHAPPYM + ZGPFM*ZPOMER + ZGLNPM

  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHGRP
