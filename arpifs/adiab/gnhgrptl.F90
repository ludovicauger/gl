SUBROUTINE GNHGRPTL(&
 ! --- INPUT ------------------------------------------------
 & KPROMA,KST ,KEND  ,KFLEV  ,PVC    ,PVBH,&
 & PRTR  ,PRTL   ,PRTM   ,PREL   ,PREM,&
 & PRPP  ,PLNPR  ,PALPH  ,PRE0   ,POROGL ,POROGM,&
 & PRE0F ,POROGLL,POROGMM,POROGLM,&
 & PSPDT0L,PSPDT0M,&
 & PVORT0,PDIVT0 ,PSVDT0L,PSVDT0M,&
 & PUT0  ,PUT0L  ,PVT0  ,PVT0L   ,PSPDT0,&
 & PRDELP,PRGTR  ,PSITLAF,PSIDPHI,PSITLAH,&
 ! --- OUTPUT -----------------------------------------------
 & PSGRTL,PSGRTM ,PGPHL ,PGPHM   ,PGRAWL ,PGRAWM,&
 ! --- TRAJECTORY (INPUT) -----------------------------------
 & PRTR5 ,PRTL5  ,PRTM5  ,PREL5  ,PREM5,&
 & PRPP5 ,PLNPR5 ,PALPH5 ,PRE5   ,PRE5F,&
 & PSPDT5L,PSPDT5M,&
 & PVORT5,PDIVT5 ,PSVDT5L,PSVDT5M,&
 & PUT5  ,PUT5L  ,PVT5  ,PVT5L   ,PSPDT5,&
 & PRDELP5,PRGTR5,&
 & PGPHL5,PGPHM5,PGRAWL5,PGRAWM5,&
 ! --- INPUT-TEST -------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *GNHGRPTL* - Computation of the pressure force in nonhydrostatic
!                  for the tangent linear model

!     Purpose.
!     --------
!               Computation of the pressure force in nonhydrostatic
!               for the tangent linear model

!**   Interface.
!     ----------
!        *CALL* *GNHGRPTL(...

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
!     PSVDT0L(KPROMA, KFLEV)  :  zonal comp. of d gradient (according to NVDVAR)
!     PSVDT0M(KPROMA, KFLEV)  :  merid comp. of d gradient (according to NVDVAR)
!     PUT0  (KPROMA,  KFLEV)  :  zonal wind component
!     PUT0L (KPROMA,  KFLEV)  :  zonal deriv. of zonal wind component
!     PVT0  (KPROMA,  KFLEV)  :  meridional wind component
!     PVT0L (KPROMA,  KFLEV)  :  merid. deriv. of merid. wind component
!     PSPDT0 (KPROMA, KFLEV)  :  pressure departure P (according to NPDVAR)
!     PRDELP(KPROMA,  KFLEV)  :  1./(Pk - Pk-1)
!     PRGTR (KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!     PSITLAF        (KFLEV)  :  full-level basic pressure
!     PSIDPHI        (KFLEV)  :  basic geopot. diff. accros layers
!     PSITLAH      (0:KFLEV)  :  half-level basic pressure

!    OUTPUT:
!     PSGRTL(KPROMA,  KFLEV)  :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV)  :  meridional comp. of pressure gradient force
!     PGPHL (KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM (KPROMA,0:KFLEV)  :  merid. comp. of geopotential gradient
!     PGRAWL(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!     PGRAWM(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g

!    TRAJECTORY (INPUT):
!     PRTR5 (KPROMA,  KFLEV)  :  R(air)*temperature/(1+PROND)
!     PRTL5 (KPROMA,  KFLEV)  :  zonal component of GRAD(RT)
!     PRTM5 (KPROMA,  KFLEV)  :  meridional component of GRAD(RT)
!     PREL5 (KPROMA)          :  zonal gradient of surface pressure
!     PREM5 (KPROMA)          :  meridional gradient of surface pressure
!     PRPP5 (KPROMA   KFLEV)  :  1./ Pl.Pl-1
!     PLNPR5(KPROMA   KFLEV)  :  approx of log of Pl/Pl-1
!     PALPH5(KPROMA   KFLEV)  :  alpha l
!     PRE5  (KPROMA,0:KFLEV)  :  half-level pressure
!     PRE5F (KPROMA,  KFLEV)  :  full level pressure
!     PSPDT5L(KPROMA, KFLEV)  :  zonal comp. of P gradient (according to NPDVAR)
!     PSPDT5M(KPROMA, KFLEV)  :  merid comp. of P gradient (according to NPDVAR)
!     PVORT5(KPROMA,  KFLEV)  :  vorticity
!     PDIVT5(KPROMA,  KFLEV)  :  divergence
!     PSVDT5L(KPROMA, KFLEV)  :  zonal comp. of d gradient (according to NVDVAR)
!     PSVDT5M(KPROMA, KFLEV)  :  merid comp. of d gradient (according to NVDVAR)
!     PUT5  (KPROMA,  KFLEV)  :  zonal wind component
!     PUT5L (KPROMA,  KFLEV)  :  zonal deriv. of zonal wind component
!     PVT5  (KPROMA,  KFLEV)  :  meridional wind component
!     PVT5L (KPROMA,  KFLEV)  :  merid. deriv. of merid. wind component
!     PSPDT5 (KPROMA, KFLEV)  :  pressure departure P (according to NPDVAR)
!     PRDELP5(KPROMA, KFLEV)  :  1./(Pk - Pk-1)
!     PRGTR5(KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!     PGPHL5(KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM5(KPROMA,0:KFLEV)  :  merid. comp. of geopotential gradient
!     PGRAWL5(KPROMA,0:KFLEV) :  zonal comp. of w  gradient * g
!     PGRAWM5(KPROMA,0:KFLEV) :  meridional comp. of w  gradient * g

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
!        Martin Charron       CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : September 1998
!     Radmila B.+C. Fischer : 01-01-24: cleaning of conceptual errors & happy
!                             cancellation
!     C. Fischer : 01-04-18: bug correction according to cy24t1 (Petra)
!     C. Fischer : 02-07-09: remove computation of trajectory dummy arg.
!     K. YESSAD  : 02-11-27: optimisations for better vectorization
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5F(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PVORT5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PDIVT5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSVDT5L(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PSVDT5M(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUT5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUT5L(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT5(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT5L(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRGTR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)                  :: PGRAWL5(KPROMA,0:KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGRAWM5(KPROMA,0:KFLEV) ! Argument NOT used
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * TRAJECTORY (INPUT):
! * INPUT-TEST:
!     ------------------------------------------------------------------

! - model:
REAL(KIND=JPRB) :: ZCLPS(KPROMA)  
REAL(KIND=JPRB) :: ZCORR(KPROMA)  
REAL(KIND=JPRB) :: ZGD(KPROMA)  
REAL(KIND=JPRB) :: ZGLNPL(KPROMA)  
REAL(KIND=JPRB) :: ZGRAPS(KPROMA)  
REAL(KIND=JPRB) :: ZGLNPM(KPROMA)  
REAL(KIND=JPRB) :: ZGPFL(KPROMA)  
REAL(KIND=JPRB) :: ZGPFM(KPROMA)  
REAL(KIND=JPRB) :: ZGT(KPROMA)  
REAL(KIND=JPRB) :: ZGT2(KPROMA)  
REAL(KIND=JPRB) :: ZHAPPYL(KPROMA)  
REAL(KIND=JPRB) :: ZHAPPYM(KPROMA)  
REAL(KIND=JPRB) :: ZPOMER(KPROMA)  
REAL(KIND=JPRB) :: ZROND(KPROMA)  
REAL(KIND=JPRB) :: ZRPRP1(KPROMA)  
REAL(KIND=JPRB) :: ZRTG(KPROMA)  
REAL(KIND=JPRB) :: ZRTG1(KPROMA)  
REAL(KIND=JPRB) :: ZRTG2(KPROMA)  
REAL(KIND=JPRB) :: ZRTG0(KPROMA)  
REAL(KIND=JPRB) :: ZRTG3(KPROMA)  
REAL(KIND=JPRB) :: ZTILP (KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZUT0M(KPROMA)  
REAL(KIND=JPRB) :: ZVT0M(KPROMA)  
! - trajectory:
REAL(KIND=JPRB) :: ZCLPS5(KPROMA)  
REAL(KIND=JPRB) :: ZCORR5(KPROMA)  
REAL(KIND=JPRB) :: ZGD5(KPROMA)  
REAL(KIND=JPRB) :: ZGRAPS5(KPROMA)  
REAL(KIND=JPRB) :: ZGPFL5(KPROMA)  
REAL(KIND=JPRB) :: ZGPFM5(KPROMA)  
REAL(KIND=JPRB) :: ZGT25(KPROMA)  
REAL(KIND=JPRB) :: ZGT5(KPROMA)  
REAL(KIND=JPRB) :: ZPOMER5(KPROMA)  
REAL(KIND=JPRB) :: ZROND5(KPROMA)  
REAL(KIND=JPRB) :: ZRPRP15(KPROMA)  
REAL(KIND=JPRB) :: ZRTG15(KPROMA)  
REAL(KIND=JPRB) :: ZRTG25(KPROMA)  
REAL(KIND=JPRB) :: ZRTG5(KPROMA)  
REAL(KIND=JPRB) :: ZRTG05(KPROMA)  
REAL(KIND=JPRB) :: ZRTG35(KPROMA)  
REAL(KIND=JPRB) :: ZTILP5(KPROMA,0:KFLEV)

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GNHGRPTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GNHGRPTL') CALL ABOR1('GNHGRPTL: BAD NUMBER OF ARGUMENTS!')

IF (NPDVAR /= 0 .OR. NVDVAR /= 0) THEN
  CALL ABOR1('GNHGRPTL: NPDVAR AND NVDVAR EQUAL ZERO ONLY')
ENDIF

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

! * Bottom for "g*grad(w)":
PGPHL (KST:KEND,KFLEV)=0.0_JPRB
PGPHM (KST:KEND,KFLEV)=0.0_JPRB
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
  ZTILP5(KST:KEND,KFLEV) = PSITLAH(KFLEV)*PSPDT5(KST:KEND,KFLEV)
  ZTILP (KST:KEND,KFLEV) = PSITLAH(KFLEV)*PSPDT0(KST:KEND,KFLEV)
! ELSEIF (NPDVAR == 1) THEN ! not yet coded
! ELSEIF (NPDVAR == 2) THEN ! not yet coded
ENDIF

! * Top for "ztilp":
ZTILP5(KST:KEND,0)     = 0.0_JPRB
ZTILP (KST:KEND,0)     = 0.0_JPRB

! * Half-levels 1 to KFLEV-1 for "ztilp":
DO JLEV=1,KFLEV-1
  IF (NPDVAR == 0) THEN
    ZTILP5(KST:KEND,JLEV) = PSITLAH(JLEV) * 0.5_JPRB*(&
     & PSPDT5 (KST:KEND,JLEV  ) + PSPDT5 (KST:KEND,JLEV+1))  
    ZTILP (KST:KEND,JLEV) = PSITLAH(JLEV) * 0.5_JPRB*(&
     & PSPDT0 (KST:KEND,JLEV  ) + PSPDT0 (KST:KEND,JLEV+1))  
  ! ELSEIF (NPDVAR == 1) THEN ! not yet coded
  ! ELSEIF (NPDVAR == 2) THEN ! not yet coded
  ENDIF
ENDDO

! * Levels KFLEV to 1 for "g*grad(w)" and "grad(Phi)":
DO JLEV=KFLEV,1,-1

  IF (JLEV > 1) THEN
    ZGD5(KST:KEND)= PVC(JLEV)*PRPP5(KST:KEND,JLEV)
    ZGD(KST:KEND) = PVC(JLEV)*PRPP(KST:KEND,JLEV)
  ELSEIF (JLEV == 1) THEN
    ZGD5(KST:KEND)= 0.0_JPRB
    ZGD(KST:KEND) = 0.0_JPRB
  ENDIF

  IF (NPDVAR==0) THEN

    ZROND5(KST:KEND) = PSPDT5(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE5F(KST:KEND,JLEV)
    ZROND(KST:KEND)  = PSPDT0(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE5F(KST:KEND,JLEV)&
     & -PSITLAF(JLEV)*PSPDT5(KST:KEND,JLEV)*PRE0F(KST:KEND,JLEV) /&
     & (PRE5F(KST:KEND,JLEV))**2  
    ZCORR5(KST:KEND) = PLNPR5(KST:KEND,JLEV)/(1.0_JPRB+ZROND5(KST:KEND))
    ZCORR(KST:KEND)  = ( (1.0_JPRB+ZROND5(KST:KEND)) * PLNPR(KST:KEND,JLEV) -&
     & PLNPR5(KST:KEND,JLEV) * ZROND(KST:KEND) )/(1.0_JPRB+ZROND5(KST:KEND))**2  
    ZGT5(KST:KEND)=PRTR5(KST:KEND,JLEV)&
     & *(ZCORR5(KST:KEND)*ZROND5(KST:KEND)*PRGTR5(KST:KEND,JLEV)-ZGD5(KST:KEND))  
    ZGT(KST:KEND)=PRTR(KST:KEND,JLEV)&
     & *(ZCORR5(KST:KEND)*ZROND5(KST:KEND)*PRGTR5(KST:KEND,JLEV)-ZGD5(KST:KEND))&
     & +PRTR5(KST:KEND,JLEV)&
     & *(ZCORR(KST:KEND)*ZROND5(KST:KEND)*PRGTR5(KST:KEND,JLEV)+&
     & ZCORR5(KST:KEND)*ZROND(KST:KEND)*PRGTR5(KST:KEND,JLEV) + &
     & ZCORR5(KST:KEND)*ZROND5(KST:KEND)*PRGTR(KST:KEND,JLEV) - ZGD(KST:KEND) )  
    ZGT25(KST:KEND) = ZCORR5(KST:KEND) * PSITLAF(JLEV)&
     & * PRTR5(KST:KEND,JLEV)/PRE5F(KST:KEND,JLEV)  
    ZGT2(KST:KEND) = PSITLAF(JLEV) / ( PRE5F(KST:KEND,JLEV)  )**2 *&
     & ( PRE5F(KST:KEND,JLEV) * (ZCORR(KST:KEND)*PRTR5(KST:KEND,JLEV)+&
     & ZCORR5(KST:KEND)*PRTR(KST:KEND,JLEV)) - &
     & ZCORR5(KST:KEND)*PRTR5(KST:KEND,JLEV)*PRE0F(KST:KEND,JLEV) )  
    !!! add in the future ZSPD5L,ZSPD5M,ZSPD0L,ZSPD0M here for NVDVAR=2 !!!
  ! ELSEIF (NPDVAR == 1) THEN ! not yet coded
  ! ELSEIF (NPDVAR == 2) THEN ! not yet coded
  ENDIF

  PGPHL(KST:KEND,JLEV-1)= PGPHL(KST:KEND,JLEV)&
   & +ZCORR(KST:KEND)*PRTL5(KST:KEND,JLEV)+ZCORR5(KST:KEND)*PRTL(KST:KEND,JLEV)&
   & +ZGT(KST:KEND)*PREL5(KST:KEND)+ZGT5(KST:KEND)*PREL(KST:KEND)&
   & -ZGT2(KST:KEND)*PSPDT5L(KST:KEND,JLEV)&
   & -ZGT25(KST:KEND)*PSPDT0L(KST:KEND,JLEV)  

  PGPHM (KST:KEND,JLEV-1)= PGPHM(KST:KEND,JLEV)&
   & +ZCORR5(KST:KEND)*PRTM(KST:KEND,JLEV)+ZCORR(KST:KEND)*PRTM5(KST:KEND,JLEV)&
   & +ZGT5(KST:KEND)*PREM(KST:KEND)+ZGT(KST:KEND)*PREM5(KST:KEND)&
   & -ZGT25(KST:KEND)*PSPDT0M(KST:KEND,JLEV)&
   & -ZGT2(KST:KEND)*PSPDT5M(KST:KEND,JLEV)  

  IF (NVDVAR==0) THEN
    PGRAWL(KST:KEND,JLEV-1)= PGRAWL(KST:KEND,JLEV)&
     & + PSIDPHI(JLEV) *PSVDT0L(KST:KEND,JLEV)  
    PGRAWM(KST:KEND,JLEV-1)= PGRAWM(KST:KEND,JLEV)&
     & + PSIDPHI(JLEV) *PSVDT0M(KST:KEND,JLEV)  
  ! ELSEIF (NVDVAR == 1) THEN ! not yet coded
  ! ELSEIF (NVDVAR == 2) THEN ! not yet coded
  ! ELSEIF (NVDVAR == 3) THEN ! not yet coded
  ! ELSEIF (NVDVAR == 4) THEN ! not yet coded
  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

! the total pressure gradient force is composed from three main terms:

! pressure force = grad phi + dparc p_tilde/dparc pi * grad_phi +
!                  RT grad ln (total pressure)

DO JLEV=1,KFLEV

  ! * (p-pi)/pi for diff. variables for pressure departure
  IF (NPDVAR==0) THEN
    ZROND5(KST:KEND)= PSPDT5(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE5F(KST:KEND,JLEV)
    ZROND(KST:KEND) = PSPDT0(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE5F(KST:KEND,JLEV)-&
     & PSITLAF(JLEV)/(PRE5F(KST:KEND,JLEV))**2 *&
     & PSPDT5(KST:KEND,JLEV)*PRE0F(KST:KEND,JLEV)  
  ! ELSEIF (NPDVAR == 1) THEN ! not yet coded
  ! ELSEIF (NPDVAR == 2) THEN ! not yet coded
  ENDIF

  ZRPRP15(KST:KEND)= 1.0_JPRB/(1.0_JPRB+ZROND5(KST:KEND))
  ZRPRP1(KST:KEND)= -ZROND(KST:KEND)/(1.0_JPRB+ZROND5(KST:KEND))**2
  ZPOMER5(KST:KEND)= (ZTILP5(KST:KEND,JLEV)-ZTILP5(KST:KEND,JLEV-1))&
   & *PRDELP5(KST:KEND,JLEV)  
  ZPOMER(KST:KEND)=&
   & (ZTILP5(KST:KEND,JLEV)-ZTILP5(KST:KEND,JLEV-1))*PRDELP(KST:KEND,JLEV)&
   & +(ZTILP(KST:KEND,JLEV)-ZTILP(KST:KEND,JLEV-1))*PRDELP5(KST:KEND,JLEV)  
  ZCLPS5(KST:KEND)= PALPH5(KST:KEND,JLEV)*ZROND5(KST:KEND)*ZRPRP15(KST:KEND)&
   & *PRGTR5(KST:KEND,JLEV)  
  ZCLPS(KST:KEND) = PALPH5(KST:KEND,JLEV)*ZROND5(KST:KEND)*ZRPRP15(KST:KEND)&
   & *PRGTR(KST:KEND,JLEV)&
   & +PALPH5(KST:KEND,JLEV)*ZROND5(KST:KEND)*ZRPRP1(KST:KEND)&
   & *PRGTR5(KST:KEND,JLEV)&
   & +PALPH5(KST:KEND,JLEV)*ZROND(KST:KEND)*ZRPRP15(KST:KEND)&
   & *PRGTR5(KST:KEND,JLEV)&
   & +PALPH(KST:KEND,JLEV)*ZROND5(KST:KEND)*ZRPRP15(KST:KEND)&
   & *PRGTR5(KST:KEND,JLEV)  
  ZGRAPS5(KST:KEND)= PVC(JLEV)*PRDELP5(KST:KEND,JLEV)*&
   & ((1.0_JPRB/PRE5(KST:KEND,JLEV))-PLNPR5(KST:KEND,JLEV)*PRDELP5(KST:KEND,JLEV))  
  ZGRAPS(KST:KEND) = PVC(JLEV)*(&
   & PRDELP(KST:KEND,JLEV)*((1.0_JPRB/PRE5(KST:KEND,JLEV)) - &
   & PLNPR5(KST:KEND,JLEV)*PRDELP5(KST:KEND,JLEV)) + &
   & PRDELP5(KST:KEND,JLEV)*( &
   & -PRE0(KST:KEND,JLEV)/(PRE5(KST:KEND,JLEV)**2) - &
   & PLNPR(KST:KEND,JLEV)*PRDELP5(KST:KEND,JLEV) - &
   & PLNPR5(KST:KEND,JLEV)*PRDELP(KST:KEND,JLEV) ) )  

  IF (NPDVAR==0) THEN
    ZRTG5(KST:KEND) = PRTR5(KST:KEND,JLEV)*(ZCLPS5(KST:KEND)+ZGRAPS5(KST:KEND))
    ZRTG(KST:KEND)  = PRTR(KST:KEND,JLEV)*(ZCLPS5(KST:KEND)+ZGRAPS5(KST:KEND))&
     & + PRTR5(KST:KEND,JLEV)*(ZCLPS(KST:KEND) + ZGRAPS(KST:KEND))  
    ZRTG05(KST:KEND)= PRTR5(KST:KEND,JLEV)&
     & *(ZCLPS5(KST:KEND) + PVBH(JLEV)/PRE5(KST:KEND,JLEV))  
    ZRTG0(KST:KEND) = PRTR(KST:KEND,JLEV)&
     & *(ZCLPS5(KST:KEND) + PVBH(JLEV)/PRE5(KST:KEND,JLEV)) + &
     & PRTR5(KST:KEND,JLEV)&
     & *(ZCLPS(KST:KEND)-PVBH(JLEV)*PRE0(KST:KEND,JLEV)/(PRE5(KST:KEND,JLEV)**2))  
    ZRTG15(KST:KEND)= PALPH5(KST:KEND,JLEV)*ZRPRP15(KST:KEND)
    ZRTG1(KST:KEND) = PALPH5(KST:KEND,JLEV)*ZRPRP1(KST:KEND)&
     & + PALPH(KST:KEND,JLEV)*ZRPRP15(KST:KEND)  
    ZRTG35(KST:KEND)= PRTR5(KST:KEND,JLEV)*PSITLAF(JLEV)/PRE5F(KST:KEND,JLEV)
    ZRTG3(KST:KEND) = PSITLAF(JLEV)/(PRE5F(KST:KEND,JLEV))**2 *&
     & ( PRTR(KST:KEND,JLEV)*PRE5F(KST:KEND,JLEV)&
     & - PRTR5(KST:KEND,JLEV)*PRE0F(KST:KEND,JLEV) )  
    ZRTG25(KST:KEND)= ZRTG15(KST:KEND)*ZRTG35(KST:KEND)
    ZRTG2(KST:KEND) = ZRTG1(KST:KEND)*ZRTG35(KST:KEND)&
     & + ZRTG15(KST:KEND)*ZRTG3(KST:KEND)  
  ! ELSEIF (NPDVAR == 1) THEN ! not yet coded
  ! ELSEIF (NPDVAR == 2) THEN ! not yet coded
  ENDIF

  ! * first part of RT grad ln (total pressure) containing grad P_hat
  !   grad P, grad q_hat resp.
  ZGLNPL(KST:KEND) = ZRTG3(KST:KEND) * PSPDT5L(KST:KEND,JLEV)&
   & + ZRTG35(KST:KEND) * PSPDT0L(KST:KEND,JLEV)  
  ZGLNPM(KST:KEND) = ZRTG3(KST:KEND) * PSPDT5M(KST:KEND,JLEV)&
   & + ZRTG35(KST:KEND) * PSPDT0M(KST:KEND,JLEV)  

  ! * total full-level geopotential gradient which needs to be multiplied
  !   by dparc p_tilde/dparc pi
  ZGPFL5(KST:KEND) = PGPHL5(KST:KEND,JLEV)+ZRTG5(KST:KEND)*PREL5(KST:KEND)&
   & +ZRTG15(KST:KEND)*PRTL5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT5L(KST:KEND,JLEV)  
  ZGPFL(KST:KEND) = PGPHL(KST:KEND,JLEV)+ZRTG5(KST:KEND)*PREL(KST:KEND)&
   & +ZRTG(KST:KEND)*PREL5(KST:KEND)+ZRTG15(KST:KEND)*PRTL(KST:KEND,JLEV)&
   & +ZRTG1(KST:KEND)*PRTL5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT0L(KST:KEND,JLEV)&
   & -ZRTG2(KST:KEND)*PSPDT5L(KST:KEND,JLEV)  
  ZGPFM5(KST:KEND) = PGPHM5(KST:KEND,JLEV)+ZRTG5(KST:KEND)*PREM5(KST:KEND)&
   & +ZRTG15(KST:KEND)*PRTM5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT5M(KST:KEND,JLEV)  
  ZGPFM(KST:KEND) = PGPHM(KST:KEND,JLEV)+ZRTG5(KST:KEND)*PREM(KST:KEND)&
   & +ZRTG(KST:KEND)*PREM5(KST:KEND)+ZRTG15(KST:KEND)*PRTM(KST:KEND,JLEV)&
   & +ZRTG1(KST:KEND)*PRTM5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT0M(KST:KEND,JLEV)&
   & -ZRTG2(KST:KEND)*PSPDT5M(KST:KEND,JLEV)  

  ! * full-level geopotential gradient (term multiplied by 1) 
  !   happilly cancelling with the second part of RT grad ln (total pressure) 
  !   containing grad pi (in fact grad pi_s)
  ZHAPPYL(KST:KEND)=PGPHL(KST:KEND,JLEV)+ZRTG05(KST:KEND)*PREL(KST:KEND)&
   & +ZRTG0(KST:KEND)*PREL5(KST:KEND)+ZRTG15(KST:KEND)*PRTL(KST:KEND,JLEV)&
   & +ZRTG1(KST:KEND)*PRTL5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT0L(KST:KEND,JLEV)&
   & -ZRTG2(KST:KEND)*PSPDT5L(KST:KEND,JLEV)  
  ZHAPPYM(KST:KEND)=PGPHM(KST:KEND,JLEV)+ZRTG05(KST:KEND)*PREM(KST:KEND)&
   & +ZRTG0(KST:KEND)*PREM5(KST:KEND)+ZRTG15(KST:KEND)*PRTM(KST:KEND,JLEV)&
   & +ZRTG1(KST:KEND)*PRTM5(KST:KEND,JLEV)&
   & -ZRTG25(KST:KEND)*PSPDT0M(KST:KEND,JLEV)&
   & -ZRTG2(KST:KEND)*PSPDT5M(KST:KEND,JLEV)  

  ! * pressure force 

  PSGRTL(KST:KEND,JLEV) = ZHAPPYL(KST:KEND) + ZGPFL5(KST:KEND)*ZPOMER(KST:KEND)&
   & + ZGPFL(KST:KEND)*ZPOMER5(KST:KEND) + ZGLNPL(KST:KEND)  
  PSGRTM(KST:KEND,JLEV) = ZHAPPYM(KST:KEND) + ZGPFM5(KST:KEND)*ZPOMER(KST:KEND)&
   & + ZGPFM(KST:KEND)*ZPOMER5(KST:KEND) + ZGLNPM(KST:KEND)  

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGRPTL',1,ZHOOK_HANDLE)
END SUBROUTINE GNHGRPTL
