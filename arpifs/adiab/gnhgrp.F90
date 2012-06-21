SUBROUTINE GNHGRP (&
 ! --- INPUT ------------------------------------------------
 & KPROMA,KST ,KEND  ,KFLEV  ,PVC ,PVBH,&
 & PRTR  ,PRTL   ,PRTM   ,PREL   ,PREM,&
 & PRPP  ,PLNPR  ,PALPH  ,PRE0  , POROGL,POROGM,&
 & PRE0F ,POROGLL,POROGMM,POROGLM,&
 & PSPDT0L,PSPDT0M,&
 & PVORT0,PDIVT0 ,PSVDT0  ,PSVDT0L,PSVDT0M,&
 & PSVDAUX0 ,PSVDAUX0L ,PSVDAUX0M,&
 & PUT0  ,PUT0L  ,PVT0   ,PVT0L   ,PSPDT0,&
 & PRDELP,PTT0   ,PTT0L  ,PTT0M,&
 & PRGTR  ,PSITLAF,PSIDPHI,PSITLAH,&
 ! --- OUTPUT -----------------------------------------------
 & PSGRTL,PSGRTM ,PGPHL ,PGPHM   ,PGRAWL ,PGRAWM,&
 ! --- INPUT-TEST -------------------------------------------
 & CDLOCK)  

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

!    INPUT:
!     KPROMA                  :  horizontal dimension
!     KST                     :  start of work
!     KEND                    :  working length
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
!     PSPDT0M(KPROMA, KFLEV)  :  merid comp. of P gradient (according to NPDVAR)
!     PVORT0(KPROMA,  KFLEV)  :  vorticity
!     PDIVT0(KPROMA,  KFLEV)  :  divergence
!     PSVDT0 (KPROMA, KFLEV)  :  pseudo vert. divergence d (according to NVDVAR)
!     PSVDT0L(KPROMA, KFLEV)  :  zonal comp. of d gradient (according to NVDVAR)
!     PSVDT0M(KPROMA, KFLEV)  :  merid comp. of d gradient (according to NVDVAR)
!     PSVDAUX0(KPROMA,KFLEV)  :  auxil variable for pseudo vert. div. (NVDVAR=4)
!     PSVDAUX0L(KPROMA,KFLEV) :  zonal comp. of aux.variable gradient (NVDVAR=4)
!     PSVDAUX0M(KPROMA,KFLEV) :  merid comp. of aux.variable gradient (NVDVAR=4)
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

!    OUTPUT:
!     PSGRTL(KPROMA,  KFLEV)  :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV)  :  meridional comp. of pressure gradient force
!     PGPHL (KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM (KPROMA,0:KFLEV)  :  meridional comp. of geopotential gradient
!     PGRAWL(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!     PGRAWM(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g

!    INPUT-TEST:
!     CDLOCK                  :  used to check the number of dummy arguments.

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
!     P. Smolikova: 02-09-30: variable d4 in NH
!     K. YESSAD   : 02-11-27: optimisations for better vectorization
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN  , ONLY : SITR
USE YOMDYNA , ONLY : NVDVAR   ,NPDVAR

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVC(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVBH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUX0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUX0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUX0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRGTR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSITLAF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIDPHI(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSITLAH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHM(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGRAWL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGRAWM(KPROMA,0:KFLEV) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCLPS(KPROMA)
REAL(KIND=JPRB) :: ZCORR(KPROMA)
REAL(KIND=JPRB) :: ZGD(KPROMA)
REAL(KIND=JPRB) :: ZGLNPL(KPROMA)
REAL(KIND=JPRB) :: ZGLNPM(KPROMA)
REAL(KIND=JPRB) :: ZGPFL(KPROMA)
REAL(KIND=JPRB) :: ZGPFM(KPROMA)
REAL(KIND=JPRB) :: ZGRAPS(KPROMA)
REAL(KIND=JPRB) :: ZGT(KPROMA)
REAL(KIND=JPRB) :: ZGT2(KPROMA)
REAL(KIND=JPRB) :: ZHAPPYL(KPROMA)
REAL(KIND=JPRB) :: ZHAPPYM(KPROMA)
REAL(KIND=JPRB) :: ZPOMER(KPROMA)
REAL(KIND=JPRB) :: ZROND(KPROMA)
REAL(KIND=JPRB) :: ZRPRP1(KPROMA)
REAL(KIND=JPRB) :: ZRTG(KPROMA)
REAL(KIND=JPRB) :: ZRTG0(KPROMA)
REAL(KIND=JPRB) :: ZRTG1(KPROMA)
REAL(KIND=JPRB) :: ZRTG2(KPROMA)
REAL(KIND=JPRB) :: ZRTG3(KPROMA)
REAL(KIND=JPRB) :: ZSPD0L(KPROMA)
REAL(KIND=JPRB) :: ZSPD0M(KPROMA)
REAL(KIND=JPRB) :: ZTILP(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZUT0M(KPROMA)
REAL(KIND=JPRB) :: ZVT0M(KPROMA)

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GNHGRP',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GNHGRP') CALL ABOR1('GNHGRP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

! * Bottom for "g*grad(w)":
PGPHL (KST:KEND,KFLEV)=POROGL(KST:KEND)
PGPHM (KST:KEND,KFLEV)=POROGM(KST:KEND)
PGRAWL(KST:KEND,KFLEV)=PUT0L(KST:KEND,KFLEV)*POROGL (KST:KEND) +&
 & PUT0 (KST:KEND,KFLEV)*POROGLL(KST:KEND) +&
 & PVT0L(KST:KEND,KFLEV)*POROGM (KST:KEND) +&
 & PVT0 (KST:KEND,KFLEV)*POROGLM(KST:KEND)  

ZUT0M(KST:KEND) = PVT0L (KST:KEND,KFLEV) - PVORT0(KST:KEND,KFLEV)
ZVT0M(KST:KEND) = PDIVT0(KST:KEND,KFLEV) - PUT0L (KST:KEND,KFLEV)

PGRAWM(KST:KEND,KFLEV)=ZUT0M(KST:KEND)*POROGL (KST:KEND) +&
 & PUT0 (KST:KEND,KFLEV)*POROGLM(KST:KEND) +&
 & ZVT0M(KST:KEND)*POROGM (KST:KEND) +&
 & PVT0 (KST:KEND,KFLEV)*POROGMM(KST:KEND)  

! * Bottom for "ztilp":
IF (NPDVAR == 0) THEN
  ZTILP (KST:KEND,KFLEV) = PSITLAH(KFLEV)*PSPDT0(KST:KEND,KFLEV)
ELSEIF (NPDVAR == 1) THEN
  ZTILP (KST:KEND,KFLEV) = PRE0(KST:KEND,KFLEV)*PSPDT0(KST:KEND,KFLEV)
ELSEIF (NPDVAR == 2) THEN
  ZTILP (KST:KEND,KFLEV) = PRE0(KST:KEND,KFLEV)*&
   & (EXP( PSPDT0(KST:KEND,KFLEV) ) - 1.0_JPRB )  
ENDIF

! * Top for "ztilp":
ZTILP (KST:KEND,0)     = 0.0_JPRB

! * Half-levels 1 to KFLEV-1 for "ztilp":
DO JLEV=1,KFLEV-1
  IF (NPDVAR == 0) THEN
    ZTILP (KST:KEND,JLEV) = PSITLAH(JLEV) * 0.5_JPRB*(&
     & PSPDT0(KST:KEND,JLEV)+PSPDT0(KST:KEND,JLEV+1) )  
  ELSEIF (NPDVAR == 1) THEN
    ZTILP (KST:KEND,JLEV) = PRE0(KST:KEND,JLEV) * 0.5_JPRB*(&
     & PSPDT0(KST:KEND,JLEV)+PSPDT0(KST:KEND,JLEV+1) )  
  ELSEIF (NPDVAR == 2) THEN
    ZTILP (KST:KEND,JLEV) = PRE0(KST:KEND,JLEV) * (&
     & EXP(0.5_JPRB*( PSPDT0(KST:KEND,JLEV)+PSPDT0(KST:KEND,JLEV+1) ))&
     & -1.0_JPRB)  
  ENDIF
ENDDO

! * Levels KFLEV to 1 for "g*grad(w)" and "grad(Phi)":
DO JLEV=KFLEV,1,-1

  IF (JLEV > 1) THEN
    ZGD(KST:KEND) = PVC(JLEV)*PRPP(KST:KEND,JLEV)
  ELSEIF (JLEV == 1) THEN
    ZGD(KST:KEND) = 0.0_JPRB
  ENDIF

  IF (NPDVAR==0) THEN
    ZROND(KST:KEND) = PSPDT0(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE0F(KST:KEND,JLEV)
    ZCORR(KST:KEND) = PLNPR(KST:KEND,JLEV)/(1.0_JPRB+ZROND(KST:KEND))
    ZGT(KST:KEND)=PRTR(KST:KEND,JLEV)&
     & *(ZCORR(KST:KEND)*ZROND(KST:KEND)*PRGTR(KST:KEND,JLEV) - ZGD(KST:KEND))  
    ZGT2(KST:KEND) = ZCORR(KST:KEND) * PSITLAF(JLEV)&
     & *PRTR(KST:KEND,JLEV)/PRE0F(KST:KEND,JLEV)  
    ZSPD0L(KST:KEND) = ((PSITLAF(JLEV)/PRE0F(KST:KEND,JLEV)) * (&
     & PSPDT0L(KST:KEND,JLEV) - PSPDT0(KST:KEND,JLEV) * &
     & PRGTR(KST:KEND,JLEV) * PREL(KST:KEND)) )/(1.0_JPRB+ZROND(KST:KEND))  
    ZSPD0M(KST:KEND) = ((PSITLAF(JLEV)/PRE0F(KST:KEND,JLEV)) * (&
     & PSPDT0M(KST:KEND,JLEV) - PSPDT0(KST:KEND,JLEV) * &
     & PRGTR(KST:KEND,JLEV) * PREM(KST:KEND)) )/(1.0_JPRB+ZROND(KST:KEND))  
  ELSEIF (NPDVAR==1) THEN
    ZROND(KST:KEND) = PSPDT0(KST:KEND,JLEV)
    ZCORR(KST:KEND) = PLNPR(KST:KEND,JLEV)/(1.0_JPRB+ZROND(KST:KEND))
    ZGT(KST:KEND)= - PRTR(KST:KEND,JLEV) * ZGD(KST:KEND)
    ZGT2(KST:KEND) = ZCORR(KST:KEND) * PRTR(KST:KEND,JLEV)
    ZSPD0L(KST:KEND) = PSPDT0L(KST:KEND,JLEV)/(1.0_JPRB+ZROND(KST:KEND))
    ZSPD0M(KST:KEND) = PSPDT0M(KST:KEND,JLEV)/(1.0_JPRB+ZROND(KST:KEND))
  ELSEIF (NPDVAR==2) THEN
    ZROND(KST:KEND) = EXP(PSPDT0(KST:KEND,JLEV))-1.0_JPRB
    ZCORR(KST:KEND) = PLNPR(KST:KEND,JLEV)/(1.0_JPRB+ZROND(KST:KEND))
    ZGT(KST:KEND)= - PRTR(KST:KEND,JLEV) * ZGD(KST:KEND)
    ZGT2(KST:KEND)=ZCORR(KST:KEND)*(1.0_JPRB+ZROND(KST:KEND))*PRTR(KST:KEND,JLEV)
    ZSPD0L(KST:KEND) = PSPDT0L(KST:KEND,JLEV)
    ZSPD0M(KST:KEND) = PSPDT0M(KST:KEND,JLEV)
  ENDIF

  PGPHL (KST:KEND,JLEV-1)= PGPHL (KST:KEND,JLEV)&
   & +ZCORR(KST:KEND)*PRTL(KST:KEND,JLEV)&
   & +ZGT(KST:KEND)*PREL(KST:KEND)&
   & -ZGT2(KST:KEND)*PSPDT0L(KST:KEND,JLEV)  
  PGPHM (KST:KEND,JLEV-1)= PGPHM(KST:KEND,JLEV)&
   & +ZCORR(KST:KEND)*PRTM(KST:KEND,JLEV)&
   & +ZGT(KST:KEND)*PREM(KST:KEND)&
   & -ZGT2(KST:KEND)*PSPDT0M(KST:KEND,JLEV)  

  IF (NVDVAR==0) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV)&
     & + PSIDPHI(JLEV) * PSVDT0L(KST:KEND,JLEV)  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV)&
     & + PSIDPHI(JLEV) * PSVDT0M(KST:KEND,JLEV)  
  ELSEIF (NVDVAR==1) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV) + PSIDPHI(JLEV) *(&
     & PTT0(KST:KEND,JLEV) * PSVDT0L(KST:KEND,JLEV) &
     & + PTT0L(KST:KEND,JLEV) * PSVDT0(KST:KEND,JLEV) )/SITR  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV) + PSIDPHI(JLEV) *(&
     & PTT0(KST:KEND,JLEV) * PSVDT0M(KST:KEND,JLEV) &
     & + PTT0M(KST:KEND,JLEV) * PSVDT0(KST:KEND,JLEV) )/SITR  
  ELSEIF (NVDVAR==2) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV) + (1.0_JPRB+ZROND(KST:KEND))*(&
     & PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0L(KST:KEND,JLEV) &
     & + PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0(KST:KEND,JLEV) &
     & * ZSPD0L(KST:KEND) &
     & - PSVDT0(KST:KEND,JLEV) * (PGPHL(KST:KEND,JLEV)-PGPHL(KST:KEND,JLEV-1)) )  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV) + (1.0_JPRB+ZROND(KST:KEND))*(&
     & PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0M(KST:KEND,JLEV) &
     & + PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0(KST:KEND,JLEV) &
     & * ZSPD0M(KST:KEND) &
     & - PSVDT0(KST:KEND,JLEV) * (PGPHM(KST:KEND,JLEV)-PGPHM(KST:KEND,JLEV-1)) )  
  ELSEIF (NVDVAR==3) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV) &
     & + (PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0L(KST:KEND,JLEV) &
     & - PSVDT0(KST:KEND,JLEV) * (PGPHL(KST:KEND,JLEV)-PGPHL(KST:KEND,JLEV-1)) )  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV) &
     & + (PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDT0M(KST:KEND,JLEV) &
     & - PSVDT0(KST:KEND,JLEV) * (PGPHM(KST:KEND,JLEV)-PGPHM(KST:KEND,JLEV-1)) )  
  ELSEIF (NVDVAR==4) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV) &
     & + (PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDAUX0L(KST:KEND,JLEV)&
     & - PSVDAUX0(KST:KEND,JLEV)*(PGPHL(KST:KEND,JLEV)-PGPHL(KST:KEND,JLEV-1)) )  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV) &
     & + (PRTR(KST:KEND,JLEV) * PLNPR(KST:KEND,JLEV) * PSVDAUX0M(KST:KEND,JLEV)&
     & - PSVDAUX0(KST:KEND,JLEV)*(PGPHM(KST:KEND,JLEV)-PGPHM(KST:KEND,JLEV-1)) )  
  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

! the total pressure gradient force is composed from three main terms:

! pressure force = grad(Phi) + dparc p_tilde/dparc pi * grad(Phi) +
!                  RT grad[ ln (total pressure) ]

DO JLEV=1,KFLEV

  ! * (p-pi)/pi for diff. variables for pressure departure
  IF (NPDVAR==0) THEN
    ZROND(KST:KEND) = PSPDT0(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE0F(KST:KEND,JLEV)
  ELSEIF (NPDVAR==1) THEN
    ZROND(KST:KEND) = PSPDT0(KST:KEND,JLEV)
  ELSEIF (NPDVAR==2) THEN
    ZROND(KST:KEND) = EXP(PSPDT0(KST:KEND,JLEV))-1.0_JPRB
  ENDIF

  ZRPRP1(KST:KEND)= 1.0_JPRB/(1.0_JPRB+ZROND(KST:KEND))
  ZPOMER(KST:KEND)= (ZTILP(KST:KEND,JLEV)-ZTILP(KST:KEND,JLEV-1))&
   & *PRDELP(KST:KEND,JLEV)  
  ZCLPS(KST:KEND) = PALPH(KST:KEND,JLEV)*ZROND(KST:KEND)*ZRPRP1(KST:KEND)&
   & *PRGTR(KST:KEND,JLEV)  
  ZGRAPS(KST:KEND)= PVC(JLEV)*PRDELP(KST:KEND,JLEV)*&
   & ((1.0_JPRB/PRE0(KST:KEND,JLEV)) - PLNPR(KST:KEND,JLEV)*PRDELP(KST:KEND,JLEV))  

  IF (NPDVAR==0) THEN
    ZRTG(KST:KEND)  = PRTR(KST:KEND,JLEV)*( ZCLPS(KST:KEND) + ZGRAPS(KST:KEND) )
    ZRTG0(KST:KEND) = PRTR(KST:KEND,JLEV)*&
     & ( ZCLPS(KST:KEND) + PVBH(JLEV)/PRE0(KST:KEND,JLEV) )  
    ZRTG1(KST:KEND) = PALPH(KST:KEND,JLEV)*ZRPRP1(KST:KEND)
    ZRTG3(KST:KEND) = PRTR(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE0F(KST:KEND,JLEV)
    ZRTG2(KST:KEND) = ZRTG1(KST:KEND)*ZRTG3(KST:KEND)
  ELSEIF (NPDVAR==1) THEN
    ZRTG(KST:KEND)  = PRTR(KST:KEND,JLEV)*ZGRAPS(KST:KEND)
    ZRTG0(KST:KEND) = PRTR(KST:KEND,JLEV)*( PVBH(JLEV)/PRE0(KST:KEND,JLEV) +&
     & ZROND(KST:KEND)*PRGTR(KST:KEND,JLEV) )  
    ZRTG1(KST:KEND) = PALPH(KST:KEND,JLEV)*ZRPRP1(KST:KEND)
    ZRTG2(KST:KEND) = PRTR(KST:KEND,JLEV)*ZRTG1(KST:KEND)
    ZRTG3(KST:KEND) = PRTR(KST:KEND,JLEV)
  ELSEIF (NPDVAR==2) THEN
    ZRTG(KST:KEND)  = PRTR(KST:KEND,JLEV)*ZGRAPS(KST:KEND)
    ZRTG0(KST:KEND) = PRTR(KST:KEND,JLEV)*( PVBH(JLEV)/PRE0(KST:KEND,JLEV) +&
     & ZROND(KST:KEND)*PRGTR(KST:KEND,JLEV) )  
    ZRTG1(KST:KEND) = PALPH(KST:KEND,JLEV)*ZRPRP1(KST:KEND)
    ZRTG2(KST:KEND) = PRTR(KST:KEND,JLEV)*PALPH(KST:KEND,JLEV)
    ZRTG3(KST:KEND) = PRTR(KST:KEND,JLEV)*(ZROND(KST:KEND)+1)
  ENDIF

  ! * first part of RT grad ln (total pressure) containing grad P_hat
  !   grad P, grad q_hat resp.
  ZGLNPL(KST:KEND) = ZRTG3(KST:KEND) * PSPDT0L(KST:KEND,JLEV)
  ZGLNPM(KST:KEND) = ZRTG3(KST:KEND) * PSPDT0M(KST:KEND,JLEV)

  ! * total full-level geopotential gradient which needs to be multiplied
  !   by dparc p_tilde/dparc pi
  ZGPFL(KST:KEND) = PGPHL(KST:KEND,JLEV)+ZRTG(KST:KEND)* PREL(KST:KEND)&
   & +ZRTG1(KST:KEND)*PRTL(KST:KEND,JLEV)-ZRTG2(KST:KEND)*PSPDT0L(KST:KEND,JLEV)  
  ZGPFM(KST:KEND) = PGPHM(KST:KEND,JLEV)+ZRTG(KST:KEND)* PREM(KST:KEND)&
   & +ZRTG1(KST:KEND)*PRTM(KST:KEND,JLEV)-ZRTG2(KST:KEND)*PSPDT0M(KST:KEND,JLEV)  

  ! * full-level geopotential gradient (term multiplied by 1) 
  !   happilly cancelling with the second part of RT grad ln (total pressure) 
  !   containing grad pi (in fact grad pi_s)
  ZHAPPYL(KST:KEND) = PGPHL(KST:KEND,JLEV)+ZRTG0(KST:KEND)* PREL(KST:KEND)&
   & +ZRTG1(KST:KEND)*PRTL(KST:KEND,JLEV)-ZRTG2(KST:KEND)*PSPDT0L(KST:KEND,JLEV)  
  ZHAPPYM(KST:KEND) = PGPHM(KST:KEND,JLEV)+ZRTG0(KST:KEND)* PREM(KST:KEND)&
   & +ZRTG1(KST:KEND)*PRTM(KST:KEND,JLEV)-ZRTG2(KST:KEND)*PSPDT0M(KST:KEND,JLEV)  

  ! * pressure force 
  PSGRTL(KST:KEND,JLEV) = ZHAPPYL(KST:KEND) + ZGPFL(KST:KEND)*ZPOMER(KST:KEND)&
   & + ZGLNPL(KST:KEND)  
  PSGRTM(KST:KEND,JLEV) = ZHAPPYM(KST:KEND) + ZGPFM(KST:KEND)*ZPOMER(KST:KEND)&
   & + ZGLNPM(KST:KEND)  

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGRP',1,ZHOOK_HANDLE)
END SUBROUTINE GNHGRP
