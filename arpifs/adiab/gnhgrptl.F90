SUBROUTINE GNHGRPTL(KPROMA,KSTART ,KPROF  ,KFLEV  ,PVC    ,PVBH &
                  &,PRTR  ,PRTL   ,PRTM   ,PREL   ,PREM &
                  &,PRPP  ,PLNPR  ,PALPH  ,PRPRES ,POROGL ,POROGM &
                  &,PRE0F ,POROGLL,POROGMM,POROGLM &
                  &,PSPD0L,PSPD0M &
                  &,PVORT0,PDIVT0 ,PSVD0L,PSVD0M &
                  &,PUT0  ,PUT0L  ,PVT0  ,PVT0L   ,PSPD0 &
                  &,PRDELP,PRGTR  ,PSITLAF,PSIDPHI,PSITLAH &
                  &,PSGRTL,PSGRTM ,PGPHL ,PGPHM   ,PGRAWL ,PGRAWM &
                  &,PRTR5 ,PRTL5  ,PRTM5  ,PREL5  ,PREM5 &
                  &,PRPP5 ,PLNPR5 ,PALPH5 ,PRPRES5,PRE5F &
                  &,PSPD5L,PSPD5M &
                  &,PVORT5,PDIVT5 ,PSVD5L,PSVD5M &
                  &,PUT5  ,PUT5L  ,PVT5  ,PVT5L   ,PSPD5 &
                  &,PRDELP5,PRGTR5  &
                  &,PGPHL5,PGPHM5,PGRAWL5,PGRAWM5 &
                  &)

#ifdef DOC
!**** *GNHGRPTL* - Computation of the pressure force in nonhydrostatic
!                  for the tangent linear model

!     Purpose.
!     --------
!               Computaion of the pressure force in nonhydrostatic
!               for the tangent linear model

!**   Interface.
!     ----------
!        *CALL* *GNHGRPTL(...

!        Explicit arguments :
!        --------------------
!     KPROMA                  :  horizontal dimension
!     KSTART                  :  start of work
!     KPROF                   :  working length
!     KFLEV                   :  number of levels
!     PVC            (KFLEV)  :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PVBH         (0:KFLEV)  :  VB(J)
!     PRTR  (KPROMA,  KFLEV)  :  R(air)*temperature/(1+PROND)
!  trajectory
!     PRTR5 (KPROMA,  KFLEV)  :  R(air)*temperature/(1+PROND)
!     PRTL  (KPROMA,  KFLEV)  :  zonal component of GRAD(RT)
!  trajectory
!     PRTL5 (KPROMA,  KFLEV)  :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV)  :  meridional component of GRAD(RT)
!  trajectory
!     PRTM5 (KPROMA,  KFLEV)  :  meridional component of GRAD(RT)
!     PREL  (KPROMA)          :  zonal gradient of surface pressure
!  trajectory
!     PREL5 (KPROMA)          :  zonal gradient of surface pressure
!     PREM  (KPROMA)          :  meridional gradient of surface pressure
!  trajectory
!     PREM5 (KPROMA)          :  meridional gradient of surface pressure
!     PRPP  (KPROMA   KFLEV)  :  1./ Pl.Pl-1
!  trajectory
!     PRPP5 (KPROMA   KFLEV)  :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV)  :  approx of log of Pl/Pl-1
!  trajectory
!     PLNPR5(KPROMA   KFLEV)  :  approx of log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV)  :  alpha l
!  trajectory
!     PALPH5(KPROMA   KFLEV)  :  alpha l
!     PRPRES (KPROMA   KFLEV) :  inverse of half-level pressure
!  trajectory
!     PRPRES5(KPROMA   KFLEV) :  inverse of half-level pressure
!     POROGL(KPROMA)          :  zonal gradient of orography
!     POROGM(KPROMA)          :  meridional gradient of orography
!     PRE0F (KPROMA,  KFLEV)  :  full level pressure
!  trajectory
!     PRE5F (KPROMA,  KFLEV)  :  full level pressure
!     POROGLL(KPROMA)         :  second zonal gradient of orography
!     POROGMM(KPROMA)         :  second meridional gradient of orography
!     POROGLM(KPROMA)         :  second mixed gradient of orography
!     PSPD0L(KPROMA,  KFLEV)  :  zonal comp. of P-hat  gradient
!  trajectory
!     PSPD5L(KPROMA,  KFLEV)  :  zonal comp. of P-hat  gradient
!     PSPD0M(KPROMA,  KFLEV)  :  meridional comp. of P-hat  gradient
!  trajectory
!     PSPD5M(KPROMA,  KFLEV)  :  meridional comp. of P-hat  gradient
!     PVORT0(KPROMA,  KFLEV)  :  vorticity
!  trajectory
!     PVORT5(KPROMA,  KFLEV)  :  vorticity
!     PDIVT0(KPROMA,  KFLEV)  :  divergence
!  trajectory
!     PDIVT5(KPROMA,  KFLEV)  :  divergence
!     PSVD0L(KPROMA,  KFLEV)  :  zonal comp. of d-hat  gradient
!  trajectory
!     PSVD5L(KPROMA,  KFLEV)  :  zonal comp. of d-hat  gradient
!     PSVD0M(KPROMA,  KFLEV)  :  meridional comp. of d-hat  gradient
!  trajectory
!     PSVD5M(KPROMA,  KFLEV)  :  meridional comp. of d-hat  gradient
!     PUT0  (KPROMA,  KFLEV)  :  zonal wind component
!  trajectory
!     PUT5  (KPROMA,  KFLEV)  :  zonal wind component
!     PUT0L (KPROMA,  KFLEV)  :  zonal deriv. of zonal wind component
!  trajectory
!     PUT5L (KPROMA,  KFLEV)  :  zonal deriv. of zonal wind component
!     PVT0  (KPROMA,  KFLEV)  :  meridional wind component
!  trajectory
!     PVT5  (KPROMA,  KFLEV)  :  meridional wind component
!     PVT0L (KPROMA,  KFLEV)  :  merid. deriv. of mer. wind component
!  trajectory
!     PVT5L (KPROMA,  KFLEV)  :  merid. deriv. of mer. wind component
!     PSPD0 (KPROMA,  KFLEV)  :  P-hat
!  trajectory
!     PSPD5 (KPROMA,  KFLEV)  :  P-hat
!     PRDELP(KPROMA,  KFLEV)  :  1./(Pk - Pk-1)
!  trajectory
!     PRDELP5(KPROMA,  KFLEV) :  1./(Pk - Pk-1)
!     PRGTR (KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!  trajectory
!     PRGTR5(KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!     PSITLAF        (KFLEV)  :  full-level basic pressure
!     PSIDPHI        (KFLEV)  :  basic geopot. diff. accros layers
!     PSITLAH      (0:KFLEV)  :  half-level basic pressure
!     PSGRTL(KPROMA,  KFLEV)  :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV)  :  meridional comp. of pressure gradient force
!     PGPHL (KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!  trajectory
!     PGPHL5(KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM (KPROMA,0:KFLEV)  :  merid. comp. of geopotential gradient
!  trajectory
!     PGPHM5(KPROMA,0:KFLEV)  :  merid. comp. of geopotential gradient
!     PGRAWL(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!  trajectory
!     PGRAWL5(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!     PGRAWM(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g
!  trajectory
!     PGRAWM5(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g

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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PVC           (KFLEV)
REAL_B :: PVBH          (0:KFLEV)
REAL_B :: PRTR   (KPROMA,KFLEV)    , PRTR5  (KPROMA,KFLEV)
REAL_B :: PRTL   (KPROMA,KFLEV)    , PRTM   (KPROMA,  KFLEV)
REAL_B :: PRTL5  (KPROMA,KFLEV)    , PRTM5  (KPROMA,  KFLEV)
REAL_B :: PREL   (KPROMA)          , PREM   (KPROMA)
REAL_B :: PREL5  (KPROMA)          , PREM5  (KPROMA)
REAL_B :: PRPP   (KPROMA,  KFLEV)  , PRPP5  (KPROMA,  KFLEV)
REAL_B :: PLNPR  (KPROMA,KFLEV)    , PALPH  (KPROMA,  KFLEV)
REAL_B :: PLNPR5 (KPROMA,KFLEV)
REAL_B :: PALPH5 (KPROMA,  KFLEV)
REAL_B :: PRPRES  (KPROMA,  KFLEV)
REAL_B :: PRPRES5 (KPROMA,  KFLEV)
REAL_B :: POROGL (KPROMA)          , POROGM (KPROMA)
REAL_B :: PRE0F  (KPROMA,KFLEV)    , PRE5F  (KPROMA,KFLEV)
REAL_B :: POROGLL(KPROMA)          , POROGMM(KPROMA)
REAL_B :: POROGLM(KPROMA)
REAL_B :: PSPD0L (KPROMA,KFLEV)    , PSPD0M (KPROMA,  KFLEV)
REAL_B :: PSPD5L (KPROMA,KFLEV)    , PSPD5M (KPROMA,  KFLEV)
REAL_B :: PVORT0 (KPROMA,KFLEV)    , PDIVT0 (KPROMA,  KFLEV)
REAL_B :: PVORT5 (KPROMA,KFLEV)    , PDIVT5 (KPROMA,  KFLEV)
REAL_B :: PSVD0L (KPROMA,KFLEV)    , PSVD0M (KPROMA,  KFLEV)
REAL_B :: PSVD5L (KPROMA,KFLEV)    , PSVD5M (KPROMA,  KFLEV)
REAL_B :: PUT0   (KPROMA,KFLEV)    , PVT0   (KPROMA,  KFLEV)
REAL_B :: PUT5   (KPROMA,KFLEV)    , PVT5   (KPROMA,  KFLEV)
REAL_B :: PUT0L  (KPROMA,KFLEV)    , PVT0L  (KPROMA,  KFLEV)
REAL_B :: PUT5L  (KPROMA,KFLEV)    , PVT5L  (KPROMA,  KFLEV)
REAL_B :: PRGTR  (KPROMA,KFLEV)    , PRGTR5 (KPROMA,  KFLEV)
REAL_B :: PRDELP (KPROMA,KFLEV)    , PRDELP5(KPROMA,  KFLEV)
REAL_B :: PSPD0  (KPROMA,KFLEV)
REAL_B :: PSPD5  (KPROMA,KFLEV)
REAL_B :: PSITLAF(KFLEV)           , PSIDPHI(KFLEV)
REAL_B :: PSITLAH(0:KFLEV)

REAL_B :: PSGRTL(KPROMA,  KFLEV) , PSGRTM(KPROMA,  KFLEV)
REAL_B :: PGPHL (KPROMA,0:KFLEV) , PGPHM (KPROMA,0:KFLEV)
REAL_B :: PGPHL5(KPROMA,0:KFLEV) , PGPHM5(KPROMA,0:KFLEV)
REAL_B :: PGRAWL(KPROMA,0:KFLEV) , PGRAWM(KPROMA,0:KFLEV)
REAL_B :: PGRAWL5(KPROMA,0:KFLEV) , PGRAWM5(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------

REAL_B :: ZTILP (KPROMA,0:KFLEV)
REAL_B :: ZTILP5(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: Z1AL, Z1AL5, ZAL, ZAL5, ZCLPS, ZCLPS5, ZCORR,&
          &ZCORR5, ZGD, ZGD5, ZGLNPL, ZGLNPL5, &
          &ZGRAPS, ZGRAPS5, ZGLNPM, ZGLNPM5, ZGPFL, ZGPFL5, &
          &ZGPFM, ZGPFM5, ZGT, ZGT2, ZGT25, ZGT5, ZPISTAR, &
          &ZPOMER, ZPOMER5, ZROND, ZROND5, ZRPRP1, ZRPRP15, &
          &ZRT, ZRT5, ZRTDEL, ZRTDEL5, ZRTG, ZRTG1, &
          &ZRTG15, ZRTG2, ZRTG25, ZRTG5, ZRTG0, ZRTG3, ZRTG05, ZRTG35, &
          &ZRTP, ZRTP5, ZUT0M, ZUT5M, ZVT0M, ZVT5M, &
          &ZHAPPYL, ZHAPPYM, ZHAPPYL5, ZHAPPYM5


!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

ZPISTAR = PSITLAH(KFLEV)

DO JROF=KSTART,KPROF
  PGPHL5(JROF,KFLEV)=POROGL(JROF)
  PGPHL (JROF,KFLEV)=_ZERO_
  PGPHM5(JROF,KFLEV)=POROGM(JROF)
  PGPHM (JROF,KFLEV)=_ZERO_
  PGRAWL5(JROF,KFLEV)=PUT5L(JROF,KFLEV)*POROGL (JROF) +&
   &PUT5 (JROF,KFLEV)*POROGLL(JROF) +&
   &PVT5L(JROF,KFLEV)*POROGM (JROF) +&
   &PVT5 (JROF,KFLEV)*POROGLM(JROF)
  PGRAWL(JROF,KFLEV)=PUT0L(JROF,KFLEV)*POROGL (JROF) +&
   &PUT0 (JROF,KFLEV)*POROGLL(JROF) +&
   &PVT0L(JROF,KFLEV)*POROGM (JROF) +&
   &PVT0 (JROF,KFLEV)*POROGLM(JROF)

  ZUT5M = PVT5L (JROF,KFLEV) - PVORT5(JROF,KFLEV)
  ZVT5M = PDIVT5(JROF,KFLEV) - PUT5L (JROF,KFLEV)
  ZUT0M = PVT0L (JROF,KFLEV) - PVORT0(JROF,KFLEV)
  ZVT0M = PDIVT0(JROF,KFLEV) - PUT0L (JROF,KFLEV)

  PGRAWM5(JROF,KFLEV)=ZUT5M             * POROGL (JROF) +&
   &PUT5 (JROF,KFLEV) * POROGLM(JROF) +&
   &ZVT5M             * POROGM (JROF) +&
   &PVT5 (JROF,KFLEV) * POROGMM(JROF)
  PGRAWM(JROF,KFLEV)=ZUT0M             * POROGL (JROF) +&
   &PUT0 (JROF,KFLEV) * POROGLM(JROF) +&
   &ZVT0M             * POROGM (JROF) +&
   &PVT0 (JROF,KFLEV) * POROGMM(JROF)

  ZTILP5(JROF,0)     = _ZERO_
  ZTILP (JROF,0)     = _ZERO_
  ZTILP5(JROF,KFLEV) = PSPD5(JROF,KFLEV)*ZPISTAR
  ZTILP (JROF,KFLEV) = PSPD0(JROF,KFLEV)*ZPISTAR

ENDDO

DO JLEV=1,KFLEV-1
  ZPISTAR = PSITLAH(JLEV)
  DO JROF=KSTART,KPROF
    ZTILP5(JROF,JLEV) = _HALF_*(PSPD5 (JROF,JLEV  ) +&
     &PSPD5 (JROF,JLEV+1))*ZPISTAR
    ZTILP (JROF,JLEV) = _HALF_*(PSPD0 (JROF,JLEV  ) +&
     &PSPD0 (JROF,JLEV+1))*ZPISTAR
  ENDDO
ENDDO

DO JLEV=KFLEV,2,-1
  DO JROF=KSTART,KPROF

    ZGD5=PVC(JLEV)*PRPP5(JROF,JLEV)
    ZGD =PVC(JLEV)*PRPP(JROF,JLEV)
    ZROND5 = PSPD5(JROF,JLEV)*PSITLAF(JLEV)/PRE5F(JROF,JLEV)
    ZROND  = PSPD0(JROF,JLEV)*PSITLAF(JLEV)/PRE5F(JROF,JLEV) -&
     &PSITLAF(JLEV)*PSPD5(JROF,JLEV)*PRE0F(JROF,JLEV) /&
     &(PRE5F(JROF,JLEV))**2
    ZCORR5 = PLNPR5(JROF,JLEV)/(_ONE_+ZROND5)
    ZCORR  = ( (_ONE_+ZROND5) * PLNPR(JROF,JLEV) -&
     &PLNPR5(JROF,JLEV) * ZROND )/(_ONE_+ZROND5)**2
    ZGT5=PRTR5(JROF,JLEV)*(ZCORR5*ZROND5*PRGTR5(JROF,JLEV) - ZGD5)
    ZGT=PRTR(JROF,JLEV)*(ZCORR5*ZROND5*PRGTR5(JROF,JLEV) - ZGD5)&
     &+ PRTR5(JROF,JLEV) * ( ZCORR*ZROND5*PRGTR5(JROF,JLEV) +&
     &ZCORR5*ZROND*PRGTR5(JROF,JLEV) + &
     &ZCORR5*ZROND5*PRGTR(JROF,JLEV) - ZGD )
    ZGT25 = ZCORR5 * PSITLAF(JLEV) * PRTR5(JROF,JLEV)/PRE5F(JROF,JLEV)
    ZGT2 = PSITLAF(JLEV) / ( PRE5F(JROF,JLEV)  )**2 *&
     &( PRE5F(JROF,JLEV) * (ZCORR*PRTR5(JROF,JLEV)+&
     &ZCORR5*PRTR(JROF,JLEV)) - &
     &ZCORR5*PRTR5(JROF,JLEV)*PRE0F(JROF,JLEV) )

    PGPHL5(JROF,JLEV-1)= PGPHL5(JROF,JLEV)&
     &+ZCORR5*PRTL5(JROF,JLEV)&
     &+ZGT5*PREL5(JROF)&
     &-ZGT25*PSPD5L(JROF,JLEV)
    PGPHL(JROF,JLEV-1)= PGPHL(JROF,JLEV)&
     &+ZCORR*PRTL5(JROF,JLEV)+ZCORR5*PRTL(JROF,JLEV)&
     &+ZGT*PREL5(JROF)+ZGT5*PREL(JROF)&
     &-ZGT2*PSPD5L(JROF,JLEV)-ZGT25*PSPD0L(JROF,JLEV)

    PGPHM5(JROF,JLEV-1)= PGPHM5(JROF,JLEV)&
     &+ZCORR5*PRTM5(JROF,JLEV)&
     &+ZGT5*PREM5(JROF)&
     &-ZGT25*PSPD5M(JROF,JLEV)
    PGPHM (JROF,JLEV-1)= PGPHM(JROF,JLEV)&
     &+ZCORR5*PRTM(JROF,JLEV)+ZCORR*PRTM5(JROF,JLEV)&
     &+ZGT5*PREM(JROF)+ZGT*PREM5(JROF)&
     &-ZGT25*PSPD0M(JROF,JLEV)-ZGT2*PSPD5M(JROF,JLEV)

    PGRAWL5(JROF,JLEV-1)= PGRAWL5(JROF,JLEV) + PSVD5L(JROF,JLEV) *&
     &PSIDPHI(JLEV)
    PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) + PSVD0L(JROF,JLEV) *PSIDPHI(JLEV)
    PGRAWM5(JROF,JLEV-1)= PGRAWM5(JROF,JLEV) + PSVD5M(JROF,JLEV) *&
     &PSIDPHI(JLEV)
    PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) + PSVD0M(JROF,JLEV) *PSIDPHI(JLEV)

  ENDDO
ENDDO

DO JROF=KSTART,KPROF

  ZROND5= PSPD5(JROF,1) * PSITLAF(1)/PRE5F(JROF,1)
  ZROND = PSPD0(JROF,1) * PSITLAF(1)/PRE5F(JROF,1) -&
   &PSITLAF(1)*PSPD5(JROF,1)*PRE0F(JROF,1)/&
   &(PRE5F(JROF,1))**2
  ZCORR5= PLNPR5(JROF,1)/(_ONE_+ZROND5)
  ZCORR = PLNPR(JROF,1)/(_ONE_+ZROND5)-PLNPR5(JROF,1)*ZROND/(_ONE_+ZROND5)**2
  ZGT5  = PRTR5(JROF,1)*ZCORR5*ZROND5*PRGTR5(JROF,1)
  ZGT   = PRTR5(JROF,1)*ZCORR5*ZROND5*PRGTR(JROF,1)+&
   &PRTR5(JROF,1)*ZCORR5*ZROND*PRGTR5(JROF,1)+&
   &PRTR5(JROF,1)*ZCORR*ZROND5*PRGTR5(JROF,1)+&
   &PRTR(JROF,1)*ZCORR5*ZROND5*PRGTR5(JROF,1)
  ZGT25 = ZCORR5* PSITLAF(1) * PRTR5(JROF,1)/PRE5F(JROF,1)
  ZGT2  = PSITLAF(1) / (PRE5F(JROF,1))**2 *&
   &( PRE5F(JROF,1)*(ZCORR*PRTR5(JROF,1)+&
   &ZCORR5*PRTR(JROF,1)) - ZCORR5*PRTR5(JROF,1)*&
   &PRE0F(JROF,1) )

  PGPHL5(JROF,0)=PGPHL5(JROF,1)+ZCORR5*PRTL5(JROF,1)+&
   &ZGT5*PREL5(JROF)-ZGT25*PSPD5L(JROF,1)
  PGPHL (JROF,0)=PGPHL(JROF,1)+ZCORR5*PRTL(JROF,1)&
   &+ZCORR*PRTL5(JROF,1)  + ZGT5*PREL(JROF)&
   &+ ZGT*PREL5(JROF) -ZGT25*PSPD0L(JROF,1)&
   &-ZGT2*PSPD5L(JROF,1)
  PGPHM5(JROF,0)=PGPHM5(JROF,1)+ZCORR5*PRTM5(JROF,1)+&
   &ZGT5*PREM5(JROF) -ZGT25*PSPD5M(JROF,1)
  PGPHM (JROF,0)=PGPHM(JROF,1)+ZCORR5*PRTM(JROF,1) +&
   &ZCORR*PRTM5(JROF,1)  + ZGT5*PREM(JROF)&
   &+ ZGT*PREM5(JROF) -ZGT25*PSPD0M(JROF,1)&
   &-ZGT2*PSPD5M(JROF,1)

  PGRAWL5(JROF,0)=PGRAWL5(JROF,1) + PSVD5L(JROF,1)*PSIDPHI(1)
  PGRAWL(JROF,0)=PGRAWL(JROF,1) + PSVD0L(JROF,1)*PSIDPHI(1)
  PGRAWM5(JROF,0)=PGRAWM5(JROF,1) + PSVD5M(JROF,1)*PSIDPHI(1)
  PGRAWM(JROF,0)=PGRAWM(JROF,1) + PSVD0M(JROF,1)*PSIDPHI(1)

ENDDO

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

! the total pressure gradient force is composed from three main terms:
!
! pressure force = grad phi + dparc p_tilde/dparc pi * grad_phi +
!                  RT grad ln (total pressure)

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZAL5  = PALPH5(JROF,JLEV)
    ZAL   = PALPH(JROF,JLEV)
    Z1AL5 = _ONE_ - ZAL5
    Z1AL  = - ZAL
    ZROND5= PSPD5(JROF,JLEV)*PSITLAF(JLEV)/PRE5F(JROF,JLEV)
    ZROND = PSPD0(JROF,JLEV)*PSITLAF(JLEV)/PRE5F(JROF,JLEV) -&
     &PSITLAF(JLEV)/(PRE5F(JROF,JLEV))**2 *&
     &PSPD5(JROF,JLEV)*PRE0F(JROF,JLEV)
    ZRPRP15= _ONE_/(_ONE_+ZROND5)
    ZRPRP1= -ZROND/(_ONE_+ZROND5)**2
    ZPOMER5= (ZTILP5(JROF,JLEV)-ZTILP5(JROF,JLEV-1))*PRDELP5(JROF,JLEV)
    ZPOMER= (ZTILP5(JROF,JLEV)-ZTILP5(JROF,JLEV-1))*PRDELP(JROF,&
     &JLEV)+(ZTILP(JROF,JLEV)-ZTILP(JROF,JLEV-1))*PRDELP5(JROF,&
     &JLEV)
    ZCLPS5= ZAL5*ZROND5*ZRPRP15*PRGTR5(JROF,JLEV)
    ZCLPS = ZAL5*ZROND5*ZRPRP15*PRGTR(JROF,JLEV)+&
     &ZAL5*ZROND5*ZRPRP1*PRGTR5(JROF,JLEV)+&
     &ZAL5*ZROND*ZRPRP15*PRGTR5(JROF,JLEV)+&
     &ZAL*ZROND5*ZRPRP15*PRGTR5(JROF,JLEV)
    ZGRAPS5= PVC(JLEV)*PRDELP5(JROF,JLEV)*(PRPRES5(JROF,JLEV) - &
     &PLNPR5(JROF,JLEV)*PRDELP5(JROF,JLEV))
    ZGRAPS = PVC(JLEV)*(&
     &PRDELP(JROF,JLEV)*(PRPRES5(JROF,JLEV) - &
     &PLNPR5(JROF,JLEV)*PRDELP5(JROF,JLEV)) + &
     &PRDELP5(JROF,JLEV)*(PRPRES(JROF,JLEV) - &
     &PLNPR(JROF,JLEV)*PRDELP5(JROF,JLEV) - PLNPR5(JROF,JLEV)*PRDELP(JROF,JLEV)) )

    ZRT5  = PRTR5(JROF,JLEV)
    ZRT   = PRTR(JROF,JLEV)
    ZRTP5 = ZRT5*PRGTR5(JROF,JLEV)
    ZRTP  = ZRT5*PRGTR(JROF,JLEV)+ZRT*PRGTR5(JROF,JLEV)
    ZRTDEL5= ZRT5*PRDELP5(JROF,JLEV)
    ZRTDEL= ZRT5*PRDELP(JROF,JLEV)+ZRT*PRDELP5(JROF,JLEV)
    ZRTG5 = ZRT5*(ZCLPS5 + ZGRAPS5)
    ZRTG  = ZRT*(ZCLPS5 + ZGRAPS5) + ZRT5*(ZCLPS + ZGRAPS)
    ZRTG05= ZRT5*PVBH(JLEV)*PRPRES5(JROF,JLEV)
    ZRTG0 = ZRT*PVBH(JLEV)*PRPRES5(JROF,JLEV)+ZRT5*PVBH(JLEV)*PRPRES(JROF,JLEV)
    ZRTG15= ZAL5*ZRPRP15
    ZRTG1 = ZAL5*ZRPRP1 + ZAL*ZRPRP15
    ZRTG35= ZRT5*PSITLAF(JLEV)/PRE5F(JROF,JLEV)
    ZRTG3 = PSITLAF(JLEV)/(PRE5F(JROF,JLEV))**2 *&
     &( ZRT*PRE5F(JROF,JLEV) - ZRT5*PRE0F(JROF,JLEV) )
    ZRTG25= ZRTG15*ZRTG35
    ZRTG2 = ZRTG1*ZRTG35 + ZRTG15*ZRTG3

! first part of RT grad ln (total pressure) containing grad P_hat

    ZGLNPL5 = ZRTG35 * PSPD5L(JROF,JLEV)
    ZGLNPL  = ZRTG3 * PSPD5L(JROF,JLEV) + ZRTG35 * PSPD0L(JROF,JLEV)

    ZGLNPM5 = ZRTG35 * PSPD5M(JROF,JLEV)
    ZGLNPM  = ZRTG3 * PSPD5M(JROF,JLEV) + ZRTG35 * PSPD0M(JROF,JLEV)

! total full-level geopotential gradient which needs to be multiplied
! by dparc p_tilde/dparc pi

    ZGPFL5           = PGPHL5(JROF,JLEV)+ZRTG5* PREL5(JROF) +&
     &ZRTG15*PRTL5(JROF,JLEV)  -ZRTG25*PSPD5L(JROF,JLEV)
    ZGPFL            = PGPHL(JROF,JLEV)+ZRTG5* PREL(JROF) +&
     &ZRTG* PREL5(JROF)   + ZRTG15*PRTL(JROF,JLEV) +&
     &ZRTG1*PRTL5(JROF,JLEV) - ZRTG25*PSPD0L(JROF,JLEV) -&
     &ZRTG2*PSPD5L(JROF,JLEV)

    ZGPFM5           = PGPHM5(JROF,JLEV)+ZRTG5* PREM5(JROF) +&
     &ZRTG15*PRTM5(JROF,JLEV)  -ZRTG25*PSPD5M(JROF,JLEV)
    ZGPFM            = PGPHM(JROF,JLEV)+ZRTG5* PREM(JROF)&
     &+ ZRTG* PREM5(JROF)   + ZRTG15*PRTM(JROF,JLEV) +&
     &ZRTG1*PRTM5(JROF,JLEV) - ZRTG25*PSPD0M(JROF,JLEV)&
     &- ZRTG2*PSPD5M(JROF,JLEV)

! full-level geopotential gradient (term multiplied by 1) 
! happilly cancelling with the second part of RT grad ln (total pressure) 
! containing grad pi (in fact grad pi_s)


    ZHAPPYL5           = PGPHL5(JROF,JLEV)+ZRTG05* PREL5(JROF) +&
     &ZRTG15*PRTL5(JROF,JLEV)  -ZRTG25*PSPD5L(JROF,JLEV)
    ZHAPPYL            = PGPHL(JROF,JLEV)+ZRTG05* PREL(JROF) +&
     &ZRTG0* PREL5(JROF)   + ZRTG15*PRTL(JROF,JLEV) +&
     &ZRTG1*PRTL5(JROF,JLEV) - ZRTG25*PSPD0L(JROF,JLEV) -&
     &ZRTG2*PSPD5L(JROF,JLEV)

    ZHAPPYM5           = PGPHM5(JROF,JLEV)+ZRTG05* PREM5(JROF) +&
     &ZRTG15*PRTM5(JROF,JLEV)  -ZRTG25*PSPD5M(JROF,JLEV)
    ZHAPPYM            = PGPHM(JROF,JLEV)+ZRTG05* PREM(JROF)&
     &+ ZRTG0* PREM5(JROF)   + ZRTG15*PRTM(JROF,JLEV) +&
     &ZRTG1*PRTM5(JROF,JLEV) - ZRTG25*PSPD0M(JROF,JLEV)&
     &- ZRTG2*PSPD5M(JROF,JLEV)

! pressure force 

    PSGRTL(JROF,JLEV) = ZHAPPYL + ZGPFL5*ZPOMER + ZGPFL*ZPOMER5 + ZGLNPL

    PSGRTM(JROF,JLEV) = ZHAPPYM + ZGPFM5*ZPOMER + ZGPFM*ZPOMER5 + ZGLNPM

  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GNHGRPTL
