SUBROUTINE LAPINEBAD(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,PSLBUF1,&
! -----------------------------------------------------------------------
 & PURL9,PVRL9,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PCL9,&
! -----------------------------------------------------------------------
 & PURL95,PVRL95,&
 & PUL95,PVL95,PTL95,PGFLL95,PCL95,&
! -----------------------------------------------------------------------
 & PUL0,PVL0,PTL0,PCL0,&
! -----------------------------------------------------------------------
 & PUL05,PVL05,PTL05,PCL05,&
! -----------------------------------------------------------------------
 & PUT1,PVT1,PTT1,PGFLT1,&
 & PSPT1,&
 & PUT15,PVT15,&
! -----------------------------------------------------------------------
 & PLON,PLAT,PQX,PQY,&
 & PLON5,PLAT5,PR5,PS5,&
! -----------------------------------------------------------------------
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,PDVER,PVINTW,&
! -----------------------------------------------------------------------
 & PCOSCO,PSINCO,PCOPHI,PSINLA,&
 & PLEV,&
! -----------------------------------------------------------------------
 & PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,KDEP,&
! -----------------------------------------------------------------------
 & KLOCK,CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,&
 & NFLEVG   ,NDGSAH   ,NDGENH   ,&
 & NRLEVX   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG
USE YOMCT0   , ONLY : LRPLANE
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,&
 & NTLAG    ,LADVF    ,L2TLFF   
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,&
 & VCUICO   ,NVAUTF   ,&
 & NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
 & RC2P1    ,RC2M1    ,VRLEVX   ,VRDETAH  
USE YOMCVER  , ONLY : LVERTFE
USE YOMRIP   , ONLY : RTDT
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YEMGEO   , ONLY : EDELX    ,EDELY

!**** *LAPINEBAD* - semi-LAgrangian scheme:(Interpolation -Part B)
!                                               (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.
!           Second part of from 'old' LAPINEAD

!**   Interface.
!     ----------
!        *CALL* *LAPINEBAD(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector pointed towards the
!                    true North pole.
!          PGNORDM - meridian component of the vector pointed towards the
!                    true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
! -----------------------------------------------------------------------
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PUL9    - Quantity to interpolate at O in the U-wind equation.
!          PVL9    - Quantity to interpolate at O in the V-wind equation.
!          PTL9    - Quantity to interpolate at O in the temperature equation.
!          PGFLL9  - Quantity to interpolate at O GFL
!          PCL9    - 3D quantity to interpolate at O in the continuity equation
! -----------------------------------------------------------------------
!          PURL95  - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL95  - V-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PUL95   - Quantity to interpolate at O in the U-wind equation.
!          PVL95   - Quantity to interpolate at O in the V-wind equation.
!          PTL95   - Quantity to interpolate at O in the temperature equation.
!          PGFLL95 - Quantity to interpolate at O GFL
!          PCL95   - 3D quantity to interpolate at O in the continuity equation
! -----------------------------------------------------------------------
!          PUL0    - second quantity to interpolate linearly at O
!                    in the U-wind equation (NWLAG=3).
!          PVL0    - second quantity to interpolate linearly at O
!                    in the V-wind equation (NWLAG=3).
!          PTL0    - second quantity to interpolate linearly at O
!                    in the temperature equation (NTLAG=3).
!          PCL0    - is used here for optimisations.
! -----------------------------------------------------------------------
!          PUL05   - second quantity to interpolate linearly at O
!                    in the U-wind equation (NWLAG=3).
!          PVL05   - second quantity to interpolate linearly at O
!                    in the V-wind equation (NWLAG=3).
!          PTL05   - second quantity to interpolate linearly at O
!                    in the temperature equation (NTLAG=3).
!          PCL05   - is used here for optimisations.
! -----------------------------------------------------------------------
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PGFLT1  - t+dt GFL
!          PSPT1   - t+dt ground pressure term ps or ln(ps).
!          PUT15   - t+dt U-wind.  (trajectory)
!          PVT15   - t+dt V-wind.  (trajectory)
! -----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
! -----------------------------------------------------------------------
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!                    interpolation point and the grid-point.
!          KDEP    - indication of the interpolation stencil latitudial
!                    dependences (used for LVECADIN=.T. option in ALADIN)

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMES/ELARMES' or 'CALL LAIDEP',
!          so see comments in these subroutines for meaning.

!          PQX
!          PQY
!          PR5
!          PS5

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    
!     ---------     LARCINB5
!                   LACONE
!                   LARCHE
!                   VERINTAD
!                   LACONEAD - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T.
!                   LARCHEAD
!                   LARCINBAD

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        D. Salmond (ECMWF)

! Modifications
! -------------
!   Original : 08/02/05
!   D.Salmond     08-Feb-2005 New LAPINEBAD
!   C.Temperton: 03/03/05: Re-use results of LARCHE from LAPINE5
!   C.Temperton: 07/03/05: Re-use results of LASCAW from LAPINE5
!   F. Vana :  26/09/06 LRPLANE=.T.
!   F. Vana :  08-Jan-2007 KDEP array for LAM
!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)   :: PGFLL95(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY(KPROMA,NFLEVG) 

REAL(KIND=JPRB)   :: ZR(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZDP9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZU9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZV9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZGFL9(KPROMA,NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   :: ZC9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   :: ZWF(KPROMA,NFLEVG) 

INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,NFLEVG,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,NFLEVG,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDEP(KPROMA,NFLEVG)

! The following arrays correspond to the last iteration
! of the algorithm used to find the departure point:
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PS5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PLON(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PLAT(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PLON5(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PLAT5(KPROMA,NFLEVG)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(8) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

!     trigonometric arrays.

REAL(KIND=JPRB) :: ZP5    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQ5    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZP7    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQ7    (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINCO7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOSCO7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINLA7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOPHI7(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLON7  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLAT7  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLON8  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLAT8  (KPROMA,NFLEVG)

!     interpolated quantities arrays.

REAL(KIND=JPRB) :: ZU95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZU96(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV96(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZU97(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZV97(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUT15(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVT15(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPT1(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPTO(KPROMA,NFLEVG+1)
! The following arrays are for the L2TLFF option:
REAL(KIND=JPRB) :: ZZUZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZZVZ9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZZUZ95(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZZVZ95(KPROMA,NFLEVG)

!     geographical parameters.

REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

REAL(KIND=JPRB) :: ZGMDTX(KPROMA)
REAL(KIND=JPRB) :: ZGMDTY(KPROMA)
REAL(KIND=JPRB) :: ZINEZV(KPROMA)

!     miscellaneous

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: IGLGLO, JGL, JLEV, JROF, JGFL  
INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: IDIM
INTEGER(KIND=JPIM) :: IXLAG(6)
INTEGER(KIND=JPIM) :: IOUT(KPROMA,NFLEVG)

LOGICAL :: LLOCK_UP
LOGICAL :: LL2TLFFO, LLADJO
LOGICAL :: LLVERCOR, LLADVFW, LLCOMPUTE_OMVAK_O

REAL(KIND=JPRB) :: ZCOPH, ZDEPI, &
 & ZDSTRET, ZPHI, &
 & ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZSINX, &
 & ZZUT1, ZZVT1, &
 & ZCOPH5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
 & ZSINX5, ZZUT15, ZZVT15, ZDLUN, ZDLUX, ZDGUN, ZDGUX, &
 & ZTXO, ZTYO, ZTXO5, ZTYO5 


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lacone.intfb.h"
#include "laconead.intfb.h"
#include "larcinb5.intfb.h"
#include "larcinbad.intfb.h"
#include "larche.intfb.h"
#include "elarche.intfb.h"
#include "larchead.intfb.h"
#include "elarchead.intfb.h"
#include "verintad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEBAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINEBAD') CALL ABOR1('LAPINEBAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:

!*       1.1   preliminar initialisations:

ZDEPI=2.0_JPRB*RPI
ZDSTRET=2.0_JPRB*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

LLADJO=.TRUE.  ! tells LAIDEP it's being called from LAPINEBAD

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUNG,JPRB)
  ZDLUX=REAL(NDLUXG,JPRB)
  ZDGUN=REAL(NDGUNG,JPRB)
  ZDGUX=REAL(NDGUXG,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
     & (ZDLUX-PINDX(JROF))))*&
     & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
  ENDDO
  ! * Retrieval of the origin point coordinates from LAPINEA5
  !   is not needed. Here we use directly "2 Omega vectorial a k"
  !   stored to PLON5, PLAT5. (There's no additional computation
  !   since trajectories were already computed.)
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!*       1.2   settings to zero:

! Zero local trig arrays:
PLON(:,:)=0.0_JPRB
PLAT(:,:)=0.0_JPRB

! Zero input arrays used as work space:
PSINCO(:,:)=0.0_JPRB
PCOSCO(:,:)=0.0_JPRB
PSINLA(:,:)=0.0_JPRB
PCOPHI(:,:)=0.0_JPRB
PLEV(:,:)=0.0_JPRB
PQX(:,:)=0.0_JPRB
PQY(:,:)=0.0_JPRB
ZR(:,:)=0.0_JPRB
ZS(:,:)=0.0_JPRB

! Zero interpolated quantities:
ZDP9(:,:)=0.0_JPRB
ZU9(:,:)=0.0_JPRB
ZV9(:,:)=0.0_JPRB
ZT9(:,:)=0.0_JPRB
ZGFL9(:,:,:)=0.0_JPRB
ZC9(:,:)=0.0_JPRB
ZWF(:,:)=0.0_JPRB

ZZUZ9(:,:)=0.0_JPRB
ZZVZ9(:,:)=0.0_JPRB

! Zero interpolation coefficients:
PDLO(:,:,:)=0.0_JPRB
PDLAT(:,:)=0.0_JPRB
PCLA(:,:,:)=0.0_JPRB
PDVER(:,:)=0.0_JPRB
PVINTW(:,:,:)=0.0_JPRB

IOUT(:,:)=0

!*       1.3   AD-trajectory:
!              (K.Y.: this part can be put in a new routine LAPINEB5)

CALL LARCINB5(KASLB1,KPROMA,&
 & KSTART,KPROF,NFLEVG,KFLDN,KFLDX,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,&
 & RLOCEN,RMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & KL0,KLH0,PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & PUL95,PVL95,PUL05,PVL05,&
 & PLON5,PLAT5,&
 & ZU95,ZV95,ZZUZ95,ZZVZ95,&
 & 'LARCINB5')  

!!! Temporary:
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZP5(JROF,JLEV)=PR5(JROF,JLEV)
    ZQ5(JROF,JLEV)=PS5(JROF,JLEV)
  ENDDO
ENDDO

IF (L2TLFF) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZUT15(JROF,JLEV)=PUT15(JROF,JLEV) &
       & +ZPP5*ZU95(JROF,JLEV)+ZQQ5*ZV95(JROF,JLEV)  
      ZVT15(JROF,JLEV)=PVT15(JROF,JLEV) &
       & +ZPP5*ZV95(JROF,JLEV)-ZQQ5*ZU95(JROF,JLEV)  
    ENDDO
  ENDDO

  IF (LRPLANE) THEN
    ZU96(KSTART:KPROF,1:NFLEVG)=PLON5(KSTART:KPROF,1:NFLEVG)
    ZV96(KSTART:KPROF,1:NFLEVG)=PLAT5(KSTART:KPROF,1:NFLEVG)
  ELSE
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & PLON5,PLAT5,ZU96,ZV96)  
  ENDIF

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV) &
       & +ZPP5*ZU96(JROF,JLEV)+ZQQ5*ZV96(JROF,JLEV)  
      ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV) &
       & -ZQQ5*ZU96(JROF,JLEV)+ZPP5*ZV96(JROF,JLEV)  
    ENDDO
  ENDDO

  IF (LRPLANE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ! * compute new origin point:
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ! * new estimate of trajectory wind:
        ZZUT15=0.5_JPRB*(ZUT15(JROF,JLEV)+ZZUZ95(JROF,JLEV))
        ZZVT15=0.5_JPRB*(ZVT15(JROF,JLEV)+ZZVZ95(JROF,JLEV))  
        ! * compute the new origin point
        ZTXO5=PINDX(JROF)-2.0_JPRB*ZZUT15*ZGMDTX(JROF)
        ZTYO5=PINDY(JROF)-2.0_JPRB*ZZVT15*ZGMDTY(JROF)
        ZLON7(JROF,JLEV)=ZTXO5*ZINEZV(JROF)+PINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        ZLAT7(JROF,JLEV)=ZTYO5*ZINEZV(JROF)+PINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
        IF((ZTXO5 > ZDLUN).OR.(ZTXO5 < ZDLUX)) IOUT(JROF,JLEV)=1
        IF((ZTYO5 > ZDGUN).OR.(ZTYO5 < ZDGUX)) &
          & IOUT(JROF,JLEV)=IOUT(JROF,JLEV)+2
        ZTXO5=MIN(MAX(ZTXO5,ZDLUN),ZDLUX)
        ZTYO5=MIN(MAX(ZTYO5,ZDGUN),ZDGUX)
        ZCOSCO7(JROF,JLEV)=ZTXO5*ZINEZV(JROF)+PINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        ZSINCO7(JROF,JLEV)=ZTYO5*ZINEZV(JROF)+PINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
      ENDDO
    ENDDO
    ! * compute rotation matrix and Coriolis term "2 Omega wedge a k"
    !   at the new origine point ON.
    ZLON8(:,:)=ZLON7(:,:)
    ZLAT8(:,:)=ZLAT7(:,:)
    CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & ZCOSCO7,ZSINCO7,ZP7,ZQ7,ZLON8,ZLAT8)  
    ZU97(KSTART:KPROF,1:NFLEVG)=ZLON8(KSTART:KPROF,1:NFLEVG)
    ZV97(KSTART:KPROF,1:NFLEVG)=ZLAT8(KSTART:KPROF,1:NFLEVG)
  ELSE
    ! * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZPP95=ZP5(JROF,JLEV)
        ZQQ95=ZQ5(JROF,JLEV)
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)
        ! * new estimate of trajectory wind:
        ZZUT15=0.5_JPRB*(&
         & ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
         & +ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))  
        ZZVT15=0.5_JPRB*(&
         & -ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
         & -ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))  
        ! * compute new origin point:
        ZPHI5=0.5_JPRB*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
        ZCOPH5=1.0_JPRB-0.5_JPRB*ZPHI5*ZPHI5
        ZSINX5=ZCOPH5*RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)/RA
        ZSINLA7(JROF,JLEV)=PGEMU(JROF)*(2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB)&
         & -ZZVT15*PGSQM2(JROF)*ZSINX5  
        ZCOSCO7(JROF,JLEV)=PGSQM2(JROF)*(2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB)&
         & +ZZVT15*PGEMU(JROF)*ZSINX5  
        ZSINCO7(JROF,JLEV)=-ZZUT15*ZSINX5
        ZCOPHI7(JROF,JLEV)=2.0_JPRB*ZCOPH5*ZCOPH5-1.0_JPRB
      ENDDO
    ENDDO
    ! * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,ZLON7,ZLAT7,ZP7,ZQ7)  
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON7,ZLAT7,ZU97,ZV97)  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!        4.4   SPECIAL TREATMENT OF CORIOLIS TERM:
!              CASE "L2TLFF=T".

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL scheme).
!   Works for the following configurations:
!    - LVERCOR=.F.
!    - 3TL scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T.
!    - NWLAG=3.
!    - RW2TLFF=1. (RW2TLFF in ]0,1[ not coded in AD code).

IF (L2TLFF) THEN

  IF (LRPLANE) THEN
    ! * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP7(JROF,JLEV)*PGNORDM(JROF)-ZQ7(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ7(JROF,JLEV)*PGNORDM(JROF)+ZP7(JROF,JLEV)*PGNORDL(JROF)
        ZU9(JROF,JLEV)=ZU9(JROF,JLEV)&
         & +ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
        ZV9(JROF,JLEV)=ZV9(JROF,JLEV)&
         & +ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
        ZPP=ZU97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & +ZV97(JROF,JLEV)*PVT1(JROF,JLEV)  
        ZQQ=ZV97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & -ZU97(JROF,JLEV)*PVT1(JROF,JLEV)  
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         & +PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ  
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         & +PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP  
      ENDDO
    ENDDO

    ! * compute rotation matrix and Coriolis term at the new origin point.
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+ZU9(JROF,JLEV)
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+ZV9(JROF,JLEV)
      ENDDO
    ENDDO
    ZU9(:,:)=0.0_JPRB
    ZV9(:,:)=0.0_JPRB
    CALL ELARCHEAD(KPROMA,KSTART,KPROF,NFLEVG,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PQX,PQY,PLON,PLAT,&
     & ZCOSCO7,ZSINCO7,ZLON7,ZLAT7)

    ! * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ! * compute the new origin point ON.
        ZTXO=ZINEZV(JROF)*PCOSCO(JROF,JLEV)
        ZTYO=ZINEZV(JROF)*PSINCO(JROF,JLEV)
        PCOSCO(JROF,JLEV)=0.0_JPRB
        PSINCO(JROF,JLEV)=0.0_JPRB
        IF ((IOUT(JROF,JLEV) == 1).OR.(IOUT(JROF,JLEV) == 3)) ZTXO=0.0_JPRB
        IF  (IOUT(JROF,JLEV) >= 2) ZTYO=0.0_JPRB
        ZTXO=ZTXO+PLON(JROF,JLEV)*ZINEZV(JROF)
        ZTYO=ZTYO+PLAT(JROF,JLEV)*ZINEZV(JROF)
        PLON(JROF,JLEV)=0.0_JPRB
        PLAT(JROF,JLEV)=0.0_JPRB
        ZZUT1=-2.0_JPRB*ZTXO*ZGMDTX(JROF)
        ZZVT1=-2.0_JPRB*ZTYO*ZGMDTY(JROF)
        ZTXO=0.0_JPRB
        ZTYO=0.0_JPRB
        ! * subtract old estimate of advected coriolis term
        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZU9(JROF,JLEV)=ZU9(JROF,JLEV)-ZPP5*PUT1(JROF,JLEV)+ZQQ5*PVT1(JROF,JLEV)
        ZV9(JROF,JLEV)=ZV9(JROF,JLEV)-ZQQ5*PUT1(JROF,JLEV)-ZPP5*PVT1(JROF,JLEV)
        ZPP=-ZU96(JROF,JLEV)*PUT1(JROF,JLEV)-ZV96(JROF,JLEV)*PVT1(JROF,JLEV)
        ZQQ=-ZV96(JROF,JLEV)*PUT1(JROF,JLEV)+ZU96(JROF,JLEV)*PVT1(JROF,JLEV)
        ! * new estimate of trajectory
        ZZUZ9(JROF,JLEV)=ZZUZ9(JROF,JLEV)+0.5_JPRB*ZZUT1
        ZZVZ9(JROF,JLEV)=ZZVZ9(JROF,JLEV)+0.5_JPRB*ZZVT1
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+0.5_JPRB*ZZUT1
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+0.5_JPRB*ZZVT1
        ! * compute new origin point
        PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
        PQY(JROF,JLEV)=PQY(JROF,JLEV)-PGNORDL(JROF)*ZPP+PGNORDM(JROF)*ZQQ
      ENDDO
    ENDDO

  ELSE

    ! * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP5=ZP7(JROF,JLEV)*PGNORDM(JROF)-ZQ7(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ7(JROF,JLEV)*PGNORDM(JROF)+ZP7(JROF,JLEV)*PGNORDL(JROF)
        ZU9(JROF,JLEV)=ZU9(JROF,JLEV)&
         & +ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
        ZV9(JROF,JLEV)=ZV9(JROF,JLEV)&
         & +ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
        ZPP=ZU97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & +ZV97(JROF,JLEV)*PVT1(JROF,JLEV)  
        ZQQ=ZV97(JROF,JLEV)*PUT1(JROF,JLEV)&
         & -ZU97(JROF,JLEV)*PVT1(JROF,JLEV)  
        PQX(JROF,JLEV)=PQX(JROF,JLEV)&
         & +PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ  
        PQY(JROF,JLEV)=PQY(JROF,JLEV)&
         & +PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP  
      ENDDO
    ENDDO

    ! * compute rotation matrix and Coriolis term at the new origin point.
    CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & ZLON7,ZLAT7,ZU97,ZV97,PLON,PLAT,ZU9,ZV9)  
    CALL LARCHEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,&
     & ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,&
     & PLON,PLAT,PQX,PQY)  
    ZU9(:,:)=0.0_JPRB
    ZV9(:,:)=0.0_JPRB

    ! * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZPP1=PGNORDM(JROF)
        ZQQ1=-PGNORDL(JROF)

        ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
        ZPP95=ZP5(JROF,JLEV)
        ZQQ95=ZQ5(JROF,JLEV)
        ! * new estimate of trajectory wind for traj:
        ZZUT15=0.5_JPRB*(&
         & ZPP1*ZUT15(JROF,JLEV)+ZQQ1*ZVT15(JROF,JLEV)&
         & +ZPP95*ZZUZ95(JROF,JLEV)+ZQQ95*ZZVZ95(JROF,JLEV))  
        ZZVT15=0.5_JPRB*(&
         & -ZQQ1*ZUT15(JROF,JLEV)+ZPP1*ZVT15(JROF,JLEV)&
         & -ZQQ95*ZZUZ95(JROF,JLEV)+ZPP95*ZZVZ95(JROF,JLEV))  
        ! * subtract old estimate of advected Coriolis term for traj:
        ZUT15(JROF,JLEV)=ZUT15(JROF,JLEV)&
         & -ZPP5*ZU95(JROF,JLEV)-ZQQ5*ZV95(JROF,JLEV)  
        ZVT15(JROF,JLEV)=ZVT15(JROF,JLEV)&
         & +ZQQ5*ZU95(JROF,JLEV)-ZPP5*ZV95(JROF,JLEV)  
        ! * compute new origin point for traj:
        ZPHI5=0.5_JPRB*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
        ZCOPH5=1.0_JPRB-0.5_JPRB*ZPHI5*ZPHI5
        ZSINX5=ZCOPH5*RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)/RA

        ! * compute new origin point:
        ZCOPH=4.0_JPRB*ZCOPH5*PCOPHI(JROF,JLEV)
        ZZUT1=-ZSINX5*PSINCO(JROF,JLEV)
        ZSINX=-ZZUT15*PSINCO(JROF,JLEV)
        ZCOPH=ZCOPH+PGSQM2(JROF)*4.0_JPRB*ZCOPH5*PCOSCO(JROF,JLEV)
        ZZVT1=PGEMU(JROF)*ZSINX5*PCOSCO(JROF,JLEV)
        ZSINX=ZSINX+PGEMU(JROF)*ZZVT15*PCOSCO(JROF,JLEV)
        ZCOPH=ZCOPH+PGEMU(JROF)*4.0_JPRB*ZCOPH5*PSINLA(JROF,JLEV)
        ZZVT1=ZZVT1-PGSQM2(JROF)*ZSINX5*PSINLA(JROF,JLEV)
        ZSINX=ZSINX-PGSQM2(JROF)*ZZVT15*PSINLA(JROF,JLEV)
        ZCOPH=ZCOPH+RTDT*(1.0_JPRB-ZPHI5*ZPHI5/6.0_JPRB)*ZSINX/RA
        ZPHI=-RTDT*(ZCOPH5*ZPHI5/3.0_JPRB)*ZSINX/RA
        ZPHI=ZPHI-ZPHI5*ZCOPH
        ZZUT1=ZZUT1+0.5_JPRB*RTDT*ZZUT15*ZPHI/&
         & (RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))  
        ZZVT1=ZZVT1+0.5_JPRB*RTDT*ZZVT15*ZPHI/&
         & (RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))  
        ! * subtract old estimate of advected Coriolis term:
        ZU9(JROF,JLEV) = ZU9(JROF,JLEV) &
         & -ZPP5*PUT1(JROF,JLEV) +ZQQ5*PVT1(JROF,JLEV)  
        ZV9(JROF,JLEV) = ZV9(JROF,JLEV) &
         & -ZQQ5*PUT1(JROF,JLEV) -ZPP5*PVT1(JROF,JLEV)  
        ZPP=-ZU96(JROF,JLEV)*PUT1(JROF,JLEV) &
         & -ZV96(JROF,JLEV)*PVT1(JROF,JLEV)  
        ZQQ=-ZV96(JROF,JLEV)*PUT1(JROF,JLEV) &
         & +ZU96(JROF,JLEV)*PVT1(JROF,JLEV)  
        ! * new estimate of trajectory wind:
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+0.5_JPRB*(ZPP1*ZZUT1-ZQQ1*ZZVT1)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+0.5_JPRB*(ZQQ1*ZZUT1+ZPP1*ZZVT1)
        ZPP9=0.5_JPRB*(ZZUZ95(JROF,JLEV)*ZZUT1+ZZVZ95(JROF,JLEV)*ZZVT1)
        ZQQ9=0.5_JPRB*(ZZVZ95(JROF,JLEV)*ZZUT1-ZZUZ95(JROF,JLEV)*ZZVT1)
        ZZUZ9(JROF,JLEV)=ZZUZ9(JROF,JLEV)+0.5_JPRB*(ZPP95*ZZUT1-ZQQ95*ZZVT1)  
        ZZVZ9(JROF,JLEV)=ZZVZ9(JROF,JLEV)+0.5_JPRB*(ZQQ95*ZZUT1+ZPP95*ZZVT1)  
        ! * compute new origin point:
        PQX(JROF,JLEV)=PQX(JROF,JLEV)+ZPP9
        PQY(JROF,JLEV)=PQY(JROF,JLEV)+ZQQ9
        PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ  
        PQY(JROF,JLEV)=PQY(JROF,JLEV)-PGNORDL(JROF)*ZPP+PGNORDM(JROF)*ZQQ  
        PSINCO(JROF,JLEV)=0.0_JPRB
        PCOSCO(JROF,JLEV)=0.0_JPRB
        PSINLA(JROF,JLEV)=0.0_JPRB
        PCOPHI(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO

  ENDIF

ENDIF

!        4.3   ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.
!   ==> AD not yet coded.

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM.

! * Relaxation of thin layer hypothesis is currently not coded in TL code.
LLVERCOR=.FALSE.
LLADVFW=.FALSE.

LLCOMPUTE_OMVAK_O= &
 & (((.NOT.LLVERCOR).AND.LADVF).OR.(LLVERCOR.AND.(LADVF.OR.LLADVFW)))

IF (LLCOMPUTE_OMVAK_O) THEN
  ! First compute trajectory
  IF(LRPLANE) THEN
    ! calculation of LACONE done already in ELARCHE -> results are in
    !  zlon, zlat tables. 
    ZU96(KSTART:KPROF,1:NFLEVG)=PLON5(KSTART:KPROF,1:NFLEVG)
    ZV96(KSTART:KPROF,1:NFLEVG)=PLAT5(KSTART:KPROF,1:NFLEVG)
  ELSE
    ! First run LACONE on trajectory values: (=> ZU96,ZV96)
    CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
     & RA,RPI,PLON5,PLAT5,ZU96,ZV96)  
  ENDIF
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
      ZU9(JROF,JLEV)=ZU9(JROF,JLEV)+ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
      ZV9(JROF,JLEV)=ZV9(JROF,JLEV)+ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
      ZPP=ZU96(JROF,JLEV)*PUT1(JROF,JLEV)+ZV96(JROF,JLEV)*PVT1(JROF,JLEV)  
      ZQQ=ZV96(JROF,JLEV)*PUT1(JROF,JLEV)-ZU96(JROF,JLEV)*PVT1(JROF,JLEV)  
      PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
      PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
    ENDDO
  ENDDO
  IF(LRPLANE) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PLON(JROF,JLEV)=PLON(JROF,JLEV)+ZU9(JROF,JLEV)
        PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+ZV9(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    ! N.B. ZU95 and ZV95 are not altered by LACONEAD:
    CALL LACONEAD(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
     & RA,RPI,PLON5,PLAT5,ZU95,ZV95,PLON,PLAT,ZU9,ZV9)  
  ENDIF
  ZU9(:,:)=0.0_JPRB
  ZV9(:,:)=0.0_JPRB
ENDIF

!        4.1   ADD CONTRIBUTIONS.

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF,JLEV)*PGNORDM(JROF)-ZQ5(JROF,JLEV)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF,JLEV)*PGNORDM(JROF)+ZP5(JROF,JLEV)*PGNORDL(JROF)
    ZU9(JROF,JLEV)=ZU9(JROF,JLEV)+ZPP5*PUT1(JROF,JLEV)-ZQQ5*PVT1(JROF,JLEV)  
    ZV9(JROF,JLEV)=ZV9(JROF,JLEV)+ZQQ5*PUT1(JROF,JLEV)+ZPP5*PVT1(JROF,JLEV)  
    ZPP=ZU95(JROF,JLEV)*PUT1(JROF,JLEV)+ZV95(JROF,JLEV)*PVT1(JROF,JLEV)  
    ZQQ=ZV95(JROF,JLEV)*PUT1(JROF,JLEV)-ZU95(JROF,JLEV)*PVT1(JROF,JLEV)  
    PQX(JROF,JLEV)=PQX(JROF,JLEV)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    PQY(JROF,JLEV)=PQY(JROF,JLEV)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
  ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZT9(JROF,JLEV)=ZT9(JROF,JLEV)+PTT1(JROF,JLEV)
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZGFL9(JROF,JLEV,JGFL)=ZGFL9(JROF,JLEV,JGFL)+ &
         & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       3.    ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT
!              TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              -----------------------------------------------

IF (NVLAG == 2) THEN   !!! TL/AD not done !!!

ELSEIF (NVLAG == 3) THEN

  IF(LVERTFE) THEN
    ZSPTO(KSTART:KPROF,1:NFLEVG)=0.0_JPRB
    ZSPTO(KSTART:KPROF,NFLEVG+1)=PSPT1(KSTART:KPROF)
    CALL VERINTAD(KPROMA,KSTART,KPROF,NFLEVG,ZSPT1,ZSPTO,0)
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZC9(JROF,JLEV)=ZC9(JROF,JLEV)&
         & +VDELB(JLEV)*VRDETAH(JLEV)*ZSPT1(JROF,JLEV)  
        ZDP9(JROF,JLEV)=ZDP9(JROF,JLEV)&
         & +VDELB(JLEV)*VRDETAH(JLEV)*ZSPT1(JROF,JLEV)  
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZDP9(JROF,JLEV)=ZDP9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
        ZC9(JROF,JLEV)=ZC9(JROF,JLEV)+VDELB(JLEV)*PSPT1(JROF)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERPOLATIONS AT THE ORIGIN POINT
!              ----------------------------------

IDIM=0
IF (NWLAG == 3) IDIM=IDIM+8
IF (NWLAG == 3 .AND. LL2TLFFO) IDIM=IDIM+32
IDIM=IDIM+32
IF (NWLAG == 3) IDIM=IDIM+8
IF (NWLAG == 3 .AND. LL2TLFFO) IDIM=IDIM+32
IDIM=IDIM+32
IF (NTLAG == 3) IDIM=IDIM+8
IDIM=IDIM+32
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) IDIM=IDIM+32
ENDDO
IF (NVLAG == 2) IDIM=IDIM+32
IF (NVLAG == 3) IDIM=IDIM+8
IDIM=IDIM+12

IWISA=3

IXLAG(1)=NVLAG
IXLAG(2)=NTLAG
IXLAG(4)=NWLAG

IROT=1
LLOCK_UP=.TRUE.

CALL LARCINBAD(KASLB1,KPROMA,KSTGLO,&
 & KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN,KFLDX,&
 & ISTALAT,IWISA,IXLAG,IROT,&
 & NVSEPC,NVSEPL,LRPLANE,&
 & LL2TLFFO,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),&
 & RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & VETAF,VETAH,NVAUTF,VCUICO,NRLEVX,VRLEVX,&
 & IDIM,NFLDSLB1,PSLBUF1,&
 & PURL9,PVRL9,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,&
 & PCL9,PCL0,&
 & PURL95,PVRL95,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & PCL95,PCL05,&
 & KL0,KLH0,PDLO5,&
 & PDLAT5,PCLA5,PDVER5,PVINTW5,KDEP,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PLON,PLAT,&
 & PQX,PQY,&
 & ZDP9,&
 & ZU9,ZV9,ZT9,ZGFL9,&
 & ZC9,&
 & ZZUZ9,ZZVZ9,&
 & PLON5,PLAT5,&
 & ZP5,ZQ5,&
 & KLOCK,LLOCK_UP,'LARCINBAD')

IF(LRPLANE) THEN
  ! * The PLON,PLAT perturbations are passed to
  !   LAPINEAAD in the PSINLA,PCOPHY arrays similarly
  !   to the NL code arrangement.
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSINLA(JROF,JLEV)= PLON(JROF,JLEV)+PSINLA(JROF,JLEV)
      PCOPHI(JROF,JLEV)= PLAT(JROF,JLEV)+PCOPHI(JROF,JLEV)
    ENDDO
  ENDDO
  PLON(KSTART:KPROF,:) = 0.0_JPRB
  PLAT(KSTART:KPROF,:) = 0.0_JPRB
ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEBAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEBAD
