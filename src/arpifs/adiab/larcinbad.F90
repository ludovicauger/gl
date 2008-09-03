SUBROUTINE LARCINBAD(KASLB1,KPROMA,KSTGLO,&
 & KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
 & KFLDX,KSTABUF,&
 & KWISA,KXLAG,KROT,KVSEPC,KVSEPL,LDPLANE,&
 & LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KDIM,KFLDSLB1,PSLBUF1,&
 & PURL0,PVRL0,&
 & PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PGFLSL,&
 & PCSL,PCSL2,&
 & PURL05,PVRL05,&
 & PUSL5,PVSL5,PUSL25,PVSL25,PTSL5,PTSL25,PGFLSL5,&
 & PCSL5,PCSL25,&
 & KL0,KLH0,PDLO5,PDLAT5,&
 & PCLA5,PDVER5,PVINTW5,KDEP,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PLON,PLAT,PO,PQ,&
 & PDP,&
 & PUF,PVF,PTF,PGFLF,&
 & PCF,&
 & PUFZ,PVFZ,&
 & PLON5,PLAT5,PR5,PS5,&
 & KLOCK,LDOCK_UP,CDLOCK)  

!**** *LARCINBAD - semi-LAgrangian scheme:   (adjoint version - Part B)

!     Purpose.
!     --------
!       - adjoints of interpolations at origin point.

!       Second part of from 'old' LAPINEAD

!**   Interface.
!     ----------
!        *CALL* *LARCINBAD(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTGLO  - global offset into nproma buffer.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KWISA   - (obsolete variable)
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          KVSEPC  - vertical separation for use in update loop (cubic).
!          KVSEPL  - vertical separation for use in update loop (linear).
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosine of the g.p. longitude on the computational sphere.
!          PSILON  - sine of the g.p. longitude on the computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
! ----------------------------------------------------------------------------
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
!          KDEP    - indication of the interpolation stencil latitudial
!                    dependences (used for LVECADIN=.T. option in ALADIN)
! ----------------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - REAL(KRLEVX).
!          KDIM    - Number of independent updates
!          KFLDSLB1- second dimension of SLBUF1
!          PSLBUF1 - set of semi-Lagrangian buffers for interpolation.
! ----------------------------------------------------------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PUSL    - Quantity to interpolate at O in the U-wind equation.
!          PVSL    - Quantity to interpolate at O in the V-wind equation.
!          PUSL2   - Second quantity to interpolate at 0
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL    - Quantity to interpolate at O in the temperature equation.
!          PTSL2   - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL  - Quantity to interpolate at O - GFL
!          PCSL    - 3D quantity to interpolate at O in the continuity equation.
!          PCSL2   - Second quantity to interpolate at O
!                    in the continuity equation.
! ----------------------------------------------------------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PX5     - 2D quantity to interpolate at O in the continuity equation.
!          PX05    - second 2D quantity to interpolate linearly at 0
!                    in the continuity equation (NVLAG=3).
!          PUSL5   - Quantity to interpolate at O in the U-wind equation.
!          PVSL5   - Quantity to interpolate at O in the V-wind equation.
!          PUSL25  - Second quantity to interpolate at 0
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL5   - Quantity to interpolate at O in the temperature equation.
!          PTSL25  - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL5 - Quantity to interpolate at O - GFL
!          PCSL5   - 3D quantity to interpolate at O in the continuity equation.
!          PCSL25  - Second quantity to interpolate at O
!                    in the continuity equation.
! ----------------------------------------------------------------------------
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PDP     - Interpolated 2D term at O for continuity equation.
!          PUF     - Interpolated quantity at O in the U-wind equation.
!          PVF     - Interpolated quantity at O in the V-wind equation.
!          PTF     - Interpolated quantity at O in the temperature equation.
!          PGFLF   - Interpolated quantity at O - GFL
!          PCF     - Interpolated 3D quantity at O in the continuity equation.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEBAD
!        Calls: see below.

!     Reference.
!     ----------

!     Author.
!     -------
!        D. Salmond (ECMWF)

!     Modifications.
!     --------------
!      Original: 05/02/05
!      D.Salmond   08-Feb-2005 New LARCINBAD
!      C.Temperton 05/03/03: Re-use previous results of LARCHE
!      C.Temperton 05/03/07: Re-use previous results of LASCAW
!      F. Vana 06/12/12: - LDPLANE=.T. (special treatment for LVECADIN=.T.)
!                        - NEC-SX optimization
!      Modified 19-Mar-2007 K. Yessad: reorder according to LARCINB.
!      F. Vana 17-Jul-2007 - cleaning
!      E.Holm      07/06/27: Option to advect without wind increments (LADV5)
!      G.Mozdzynski 21-Feb-2008: Use of locks made dynamic for performance
!      NEC      11-Dec-2007 Optimizations
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM     ,JPRB
USE YOMCST  , ONLY : RPI
USE PTRSLB1 , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1U9  ,MSLB1V9  ,&
 & MSLB1T9  ,MSLB1GFL9 ,MSLB1U0  ,MSLB1V0  ,&
 & MSLB1T0  ,MSLB1C9  ,MSLB1C0 ,RPARSL1  
USE YOMHOOK , ONLY : LHOOK,   DR_HOOK
USE YOMSLREP, ONLY : LSLADREP, MASK_SLTOT, NADCORE, LSLCORE, LVECADIN
USE YOMVAR  , ONLY : NSIM4D
USE YOMLUN  , ONLY : NULERR, NULOUT
USE YOMCT0  , ONLY : NPROC
USE YOMMASK , ONLY : MASK_SL1, LSLONDEM
USE YOM_YGFL, ONLY : YGFL     ,YGFLC
USE OML_MOD  

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPL 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1*KFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLSL(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL5(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL25(KASLB1,KFLDN:KFLDX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,KFLEV,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDEP(KPROMA,KFLEV)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(KPROMA,KFLEV) 

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PS5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:)
LOGICAL           ,INTENT(IN)    :: LDOCK_UP 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

!REAL(KIND=JPRB) :: ZDLAT(KPROMA,KFLEV)
!REAL(KIND=JPRB) :: ZCLA (KPROMA,KFLEV,2:4)
!REAL(KIND=JPRB) :: ZDLO (KPROMA,KFLEV,0:3)
REAL(KIND=JPRB) :: ZFUN5 (KPROMA,KFLEV,12)
!REAL(KIND=JPRB) :: ZDVER   (KPROMA,KFLEV)
!REAL(KIND=JPRB) :: ZVINTW  (KPROMA,KFLEV,2:4)
!REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
!REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)
!REAL(KIND=JPRB) :: ZTF     (KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: ISIGN(KFLDSLB1)

INTEGER(KIND=JPIM) :: IENOUGH, IHOR, ISEP, &
 & ITLAG, IVLAG, IWIS, IWLAG, JLEV, &
 & JROF, INCA, JINC, JFLD, JGFL,&
 & ILEVELS,ISTART,ISTOP,IOFF, JSTAR, IPOI, IPROF, ILOCK

LOGICAL         :: LLADV5

REAL(KIND=JPRB) :: ZD1,ZD2,Z6_R

REAL(KIND=JPRB),ALLOCATABLE    :: ZINC(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: INC(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN8 (:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN12(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSIGN32(:,:,:,:)

INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP8 (:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP12(:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IMAP32(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZDEPI, ZPIS2
INTEGER(KIND=JPIM) :: IERR

#include "abor1.intfb.h"
#include "laiddi_init.intfb.h"
#include "laidditlad.intfb.h"
#include "elaidditlad.intfb.h"
#include "laitli_init.intfb.h"
#include "laitlitlad.intfb.h"
#include "laitri_init.intfb.h"
#include "laitritlad.intfb.h"
#include "elaitritlad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINBAD') CALL ABOR1('LARCINBAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

!*        1.1 Precompute functions for cubic interpolation:

Z6_R=1.0_JPRB/6._JPRB
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZD1=PDLO5(JROF,JLEV,1)
    ZD2=PDLO5(JROF,JLEV,2)
    ZFUN5(JROF,JLEV,1)=0.5_JPRB*(ZD1+1.0_JPRB)*(ZD1-2.0_JPRB)*(ZD1-1.0_JPRB)
    ZFUN5(JROF,JLEV,2)=-0.5_JPRB*(ZD1+1.0_JPRB)*(ZD1-2.0_JPRB)*ZD1
    ZFUN5(JROF,JLEV,3)=ZD1*(ZD1-1.0_JPRB)*(ZD1+1.0_JPRB)*Z6_R
    ZFUN5(JROF,JLEV,4)=0.5_JPRB*(ZD2+1.0_JPRB)*(ZD2-2.0_JPRB)*(ZD2-1.0_JPRB)
    ZFUN5(JROF,JLEV,5)=-0.5_JPRB*(ZD2+1.0_JPRB)*(ZD2-2.0_JPRB)*ZD2
    ZFUN5(JROF,JLEV,6)=ZD2*(ZD2-1.0_JPRB)*(ZD2+1.0_JPRB)*Z6_R
    ZFUN5(JROF,JLEV,7)=0.5_JPRB*(3._JPRB*ZD1*ZD1-4._JPRB*ZD1-1.0_JPRB)
    ZFUN5(JROF,JLEV,8)=-0.5_JPRB*(3._JPRB*ZD1*ZD1-2.0_JPRB*ZD1-2.0_JPRB)
    ZFUN5(JROF,JLEV,9)=(3._JPRB*ZD1*ZD1-1.0_JPRB)*Z6_R
    ZFUN5(JROF,JLEV,10)=0.5_JPRB*(3._JPRB*ZD2*ZD2-4._JPRB*ZD2-1.0_JPRB)
    ZFUN5(JROF,JLEV,11)=-0.5_JPRB*(3._JPRB*ZD2*ZD2-2.0_JPRB*ZD2-2.0_JPRB)
    ZFUN5(JROF,JLEV,12)=(3._JPRB*ZD2*ZD2-1.0_JPRB)*Z6_R
  ENDDO
ENDDO

!*        1.2 Miscellaneous:

IF (LVECADIN) THEN
  ALLOCATE(ZINC(KDIM*KFLEV+1,KPROMA))
  ALLOCATE(INC(KDIM*KFLEV+1,KPROMA))
ELSE
  ALLOCATE(ZINC(KDIM,1))
  ALLOCATE(INC(KDIM,1))
ENDIF

ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI

IHOR=0    !!! for revised application of LAIDDITLAD

IERR=0
DO JFLD=1,KFLDSLB1
  IF( ABS(RPARSL1(JFLD)) ==  1.0_JPRB )THEN
    ISIGN(JFLD)=INT(1.5_JPRB - 0.5_JPRB * RPARSL1(JFLD))
  ELSE
    IERR=IERR+1
  ENDIF
ENDDO
IF (IERR > 0) CALL ABOR1('LARCINBAD: RPARSL1 INVALID SIGN')

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)

! * Input variable IWIS for LASCAW.
IWIS=103

! * Computation of ISEP
ISEP=KVSEPC               ! cubic interpolations
IENOUGH=4

IF( LSLADREP )THEN
  ALLOCATE(ZSIGN8 (KPROMA,8 ,KFLEV,2))
  ALLOCATE(IMAP8  (KPROMA,8 ,KFLEV))
  ALLOCATE(ZSIGN12(KPROMA,12,KFLEV,2))
  ALLOCATE(IMAP12 (KPROMA,12,KFLEV))
  ALLOCATE(ZSIGN32(KPROMA,32,KFLEV,2))
  ALLOCATE(IMAP32 (KPROMA,32,KFLEV))
  CALL LAIDDI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KLH0(1,1,0),IMAP12,ZSIGN12)
  CALL LAITLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KL0(1,1,0),IMAP8,ZSIGN8)
  CALL LAITRI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KL0(1,1,0),IMAP32,ZSIGN32)
ELSE
  ALLOCATE(ZSIGN8 (1,1,1,2))
  ALLOCATE(IMAP8  (1,1,1))
  ALLOCATE(ZSIGN12(1,1,1,2))
  ALLOCATE(IMAP12 (1,1,1))
  ALLOCATE(ZSIGN32(1,1,1,2))
  ALLOCATE(IMAP32 (1,1,1))
ENDIF

!*        1.3 Zero local arrays:

!ZDLAT(:,:)=0.0_JPRB
!ZCLA(:,:,:)=0.0_JPRB
!ZDLO(:,:,:)=0.0_JPRB
!ZDVER(:,:)=0.0_JPRB
!ZVINTW(:,:,:)=0.0_JPRB

!     ------------------------------------------------------------------

!*       2.    ORIGIN POINT INTERPOLATIONS FOR GMV VARIABLES.
!              ----------------------------------------------

INCA=1
ILOCK=0

IF (LDPLANE .AND. LVECADIN) THEN  !* LAM geometry on vector platforms

  ! * U-Momentum equation:

  IF(IWLAG == 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZUF(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1U0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1U0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PUSL2,PUSL25,PUF)
    INCA=INCA+8

    ! --- save U in some cases:
    IF (LD2TLFF1) THEN
      ! Interpolate U at the origin point and use PUFZ
      ! to store the interpolated quantities.
      CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1UR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1UR0)),&
       & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,PURL05,PUFZ)  
      INCA=INCA+32
    ELSE
      ! Save PUF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PUF(KSTART:KPROF,1:KFLEV)=&
       & PUF(KSTART:KPROF,1:KFLEV)+PUFZ(KSTART:KPROF,1:KFLEV)  
    ENDIF

  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (ELAITRE_GMV_AD = ELAITRITLAD for the time being)
  CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1U9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1U9)),&
   & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PUSL5,PUF)  
  INCA=INCA+32

  ! * V-Momentum equation:

  IF(IWLAG == 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZVF(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1V0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1V0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PVSL2,PVSL25,PVF)
    INCA=INCA+8

    ! --- save V in some cases:
    IF (LD2TLFF1) THEN
      ! Interpolate V at the origin point and use PVFZ
      ! to store the interpolated quantities.
      CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1VR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1VR0)),&
       & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,PVRL05,PVFZ)  
      INCA=INCA+32
    ELSE
      ! Save PVF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PVF(KSTART:KPROF,1:KFLEV)=&
       & PVF(KSTART:KPROF,1:KFLEV)+PVFZ(KSTART:KPROF,1:KFLEV)  
    ENDIF

  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (ELAITRE_GMV_AD = ELAITRITLAD for the time being)
  CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1V9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1V9)),&
   & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PVSL5,PVF)  
  INCA=INCA+32

  ! * Temperature equation:

  IF(ITLAG == 3) THEN
    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZTF(KSTART:KPROF,1:KFLEV)=PTF(KSTART:KPROF,1:KFLEV)
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1T0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1T0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PTSL2,PTSL25,PTF)
    INCA=INCA+8
  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (ELAITRE_GMV_AD = ELAITRITLAD for the time being)
  CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1T9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1T9)),&
   & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PTSL5,PTF) 
  INCA=INCA+32

ELSE      !* global model or LAM on scalars

  ! * U-Momentum equation:

  IF(IWLAG == 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZUF(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
    ILOCK=ILOCK+1
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1U0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1U0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PUSL2,PUSL25,PUF)  
    INCA=INCA+8
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

    ! --- save U in some cases:
    IF (LD2TLFF1) THEN
      ! Interpolate U at the origin point and use PUFZ
      ! to store the interpolated quantities.
      LLADV5=.FALSE.
      ILOCK=ILOCK+1
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
      CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1UR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1UR0)),&
       & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,PURL0,PURL05,PUFZ)  
      INCA=INCA+32
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))
    ELSE
      ! Save PUF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PUF(KSTART:KPROF,1:KFLEV)=&
       & PUF(KSTART:KPROF,1:KFLEV)+PUFZ(KSTART:KPROF,1:KFLEV)  
    ENDIF

  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (LAITRE_GMV_AD = LAITRITLAD for the time being)
  LLADV5=.FALSE.
  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1U9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1U9)),&
   & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PUSL,PUSL5,PUF)  
  INCA=INCA+32
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  ! * V-Momentum equation:

  IF(IWLAG == 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZVF(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
    ILOCK=ILOCK+1
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1V0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1V0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PVSL2,PVSL25,PVF)  
    INCA=INCA+8
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

    ! --- save V in some cases:
    IF (LD2TLFF1) THEN
      ! Interpolate V at the origin point and use PVFZ
      ! to store the interpolated quantities.
      LLADV5=.FALSE.
      ILOCK=ILOCK+1
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
      CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1VR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1VR0)),&
       & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,PVRL0,PVRL05,PVFZ)  
      INCA=INCA+32
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))
    ELSE
      ! Save PVF in case of refined treatment of
      ! Coriolis term and lagged physics in 2TL scheme:
      PVF(KSTART:KPROF,1:KFLEV)=&
       & PVF(KSTART:KPROF,1:KFLEV)+PVFZ(KSTART:KPROF,1:KFLEV)  
    ENDIF

  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (LAITRE_GMV_AD = LAITRITLAD for the time being)
  LLADV5=.FALSE.
  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1V9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1V9)),&
   & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PVSL,PVSL5,PVF)  
  INCA=INCA+32
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  ! * Temperature equation:

  IF(ITLAG == 3) THEN
    ! --- part of the RHS requiring a trilinear interpolation:
    ! ZTF(KSTART:KPROF,1:KFLEV)=PTF(KSTART:KPROF,1:KFLEV)
    ILOCK=ILOCK+1
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1T0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1T0)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PTSL2,PTSL25,PTF)  
    INCA=INCA+8
    IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))
  ENDIF

  ! --- part of the RHS requiring a "high order" interpolation:
  !     (LAITRE_GMV_AD = LAITRITLAD for the time being)
  LLADV5=.FALSE.
  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,MSLB1T9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1T9)),&
   & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
   & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & INC(INCA,1),ZINC(INCA,1),KDIM,PTSL,PTSL5,PTF) 
  INCA=INCA+32
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

ENDIF        !* End of LAM/GM model splitting

!     ------------------------------------------------------------------

!*       3.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.

IF (LDPLANE .AND. LVECADIN) THEN  !* LAM geometry on vector platforms

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      ! --- part of the RHS requiring a "high order" interpolation:
      !     (ELAITRE_GFL_AD = ELAITRITLAD for the time being)
      IPOI=(YGFLC(JGFL)%MP_SL1-1)*(KFLEV+2)
      CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1GFL9+IPOI,ISEP,IMAP32,&
       & ZSIGN32(1,1,1,ISIGN(MSLB1GFL9+IPOI)),&
       & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,&
       & PGFLSL5(1,KFLDN,YGFLC(JGFL)%MP_SL1),&
       & PGFLF(1,1,JGFL))  
      INCA=INCA+32
    ENDIF
  ENDDO

ELSE      !* global model or LAM on scalars


  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      ! --- part of the RHS requiring a "high order" interpolation:
      !     (LAITRE_GFL_AD = LAITRITLAD for the time being)
      IPOI=(YGFLC(JGFL)%MP_SL1-1)*(KFLEV+2)
      LLADV5=YGFLC(JGFL)%LADV5
      ILOCK=ILOCK+1
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
      CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,MSLB1GFL9+IPOI,ISEP,IMAP32,&
       & ZSIGN32(1,1,1,ISIGN(MSLB1GFL9+IPOI)),&
       & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
       & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & INC(INCA,1),ZINC(INCA,1),KDIM,&
       & PGFLSL(1,KFLDN,YGFLC(JGFL)%MP_SL1),PGFLSL5(1,KFLDN,YGFLC(JGFL)%MP_SL1),&
       & PGFLF(1,1,JGFL))  
      INCA=INCA+32
      IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))
    ENDIF
  ENDDO

ENDIF        !* End of LAM/GM model splitting

!     ------------------------------------------------------------------

!*       4.    ORIGIN POINT INTERPOLATIONS FOR GMVS VARIABLES.
!              -----------------------------------------------

! The interpolations are tri-dimensional and 2D ones.

! * Continuity equation:

IF (LDPLANE .AND. LVECADIN) THEN  !* LAM geometry on vector platforms

  ! --- 3D part of the RHS requiring a "high order" interpolation:
  !     (ELAITRE_GMV_AD = ELAITRITLAD for the time being)
  IF(IVLAG == 2) THEN
    CALL ELAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,MSLB1C9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1C9)),&
     & KDEP,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
     & ZFUN5,KL0(1,1,0),PVINTW,PVINTW5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF)  
    INCA=INCA+32
  ENDIF

  ! --- 3D part of the RHS requiring a trilinear interpolation:
  IF(IVLAG == 3) THEN
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1C9,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1C9)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PCSL,PCSL5,PCF)
    INCA=INCA+8
  ENDIF

  ! --- 2D part of the RHS requiring a "high order" interpolation:
  CALL ELAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & MSLB1C0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1C0)),&
   & KDEP,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
   & KLH0(1,1,0),INC(INCA,1),ZINC(INCA,1),KDIM,PCSL25,PDP)  
  INCA=INCA+12

ELSE      !* global model or LAM on scalars

  ! --- 3D part of the RHS requiring a "high order" interpolation:
  !     (LAITRE_GMV_AD = LAITRITLAD for the time being)

  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))

  IF(IVLAG == 2) THEN
    LLADV5=.FALSE.
    CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,MSLB1C9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1C9)),&
     & LVECADIN,LLADV5,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,&
     & ZFUN5,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PCSL,PCSL5,PCF)  
    INCA=INCA+32
  ENDIF

  ! --- 3D part of the RHS requiring a trilinear interpolation:
  IF(IVLAG == 3) THEN
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & MSLB1C9,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1C9)),&
     & LVECADIN,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & INC(INCA,1),ZINC(INCA,1),KDIM,PCSL,PCSL5,PCF)  
    INCA=INCA+8
  ENDIF

  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

  ! --- 2D part of the RHS requiring a "high order" interpolation:
  ILOCK=ILOCK+1
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(ILOCK))
  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & MSLB1C0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1C0)),&
   & LVECADIN,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
   & KLH0(1,1,0),INC(INCA,1),ZINC(INCA,1),KDIM,PCSL2,PCSL25,PDP)  
  INCA=INCA+12
  IF (OML_OMP().AND..NOT.LVECADIN ) CALL OML_INCR_EVENT(KPROF,KLOCK(ILOCK))

ENDIF        !* End of LAM/GM model splitting

!     ------------------------------------------------------------------

!*       5.    ADDITIONAL TASKS.
!              -----------------

IF( ILOCK > SIZE(KLOCK) )THEN
  WRITE(NULOUT,'("LARCINBAD: ILOCK > SIZE(KLOCK), ILOCK=",I2," SIZE(KLOCK)=",I2)')&
   & ILOCK,SIZE(KLOCK)
  CALL ABOR1('LARCINBAD: PLEASE INCREASE JP_LOCKS IN CALL_SL_AD')
ENDIF


IF (LVECADIN) THEN

  IF (OML_OMP()) CALL OML_WAIT_EVENT(KSTGLO,KLOCK(1))  

  ! Finally, do all the updates together (if in vector mode):

  !!! NOTE: On no account should the following loop ordering be changed!
  !!! (loop on JINC must be innermost for vectorization;
  !!! the chopping is done to guarantee safety of the vectorization;
  !!! outer loop must be on JROF for reproducibility)

  !!! NOTE2 (for LAM): The contribution of the points outside
  !!! C+I domain is always zero. Hence the computation of ZINC
  !!! and INC is skipped there as we don't care those points.
  !!! However this can be a source of problem for some platforms
  !!! or strict options as it is realized by setting the INC=0
  !!! (which is out of the SL buffer bounds) there. 


  INCA=INCA-1

  IF(KDIM  /=  INCA) THEN
    WRITE(NULERR,*) "KDIM,INCA=",KDIM,INCA
    DO JGFL=1,YGFL%NUMFLDS
      WRITE(NULERR,*) "JGFL,YGFLC=",JGFL,YGFLC(JGFL)%LADV
    ENDDO
    CALL ABOR1('LARCINBAD: KDIM /= INCA')
  ENDIF
  
  DO JROF=KSTART,KPROF
    ISTOP=0
    DO JLEV=1,ISEP
      ILEVELS=(KFLEV-JLEV)/ISEP + 1
      ISTART=ISTOP+1
      ISTOP=ISTART+ILEVELS*INCA-1
#if defined(VPP)
!OCL NOVREC
#elif defined(NECSX)
!CDIR VWORK=STACK
!CDIR VWORKSZ=4M
!CDIR UNROLL=4
!CDIR NODEP
!CDIR GTHREORDER
!CDIR VOVERTAKE(PSLBUF1)
#endif
      DO JINC=ISTART,ISTOP
        PSLBUF1(INC(JINC,JROF))=PSLBUF1(INC(JINC,JROF))+ZINC(JINC,JROF)  
      ENDDO
    ENDDO
  ENDDO

  IF (OML_OMP()) CALL OML_INCR_EVENT(KPROF,KLOCK(1))  

ENDIF


IF( .NOT.LSLADREP .AND. NSIM4D == 0 .AND. LSLONDEM .AND. NPROC > 1)THEN
  
  DO JLEV=1,KFLEV
!OCL NOVREC
    DO JROF=KSTART,KPROF
      IOFF=MOD(KL0(JROF,JLEV,0),KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,0)+1,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,1)-1,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,1),KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,1)+1,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,1)+2,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,2)-1,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,2),KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,2)+1,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,2)+2,KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,3),KASLB1)+1
      MASK_SL1(IOFF)=1
      IOFF=MOD(KL0(JROF,JLEV,3)+1,KASLB1)+1
      MASK_SL1(IOFF)=1
    ENDDO
  ENDDO

ENDIF

IF( LSLADREP .AND. NSIM4D == 0 .AND. NPROC > 1  )THEN
  DO JLEV=1,KFLEV
    DO JSTAR=1,32
!OCL NOVREC
      DO JROF=KSTART,KPROF
        IOFF=MOD(IMAP32(JROF,JSTAR,JLEV)-1,KASLB1)+1
        IF( LSLCORE(IOFF) )THEN
          ! NSLCORE POINT HAS BEEN UPDATED
          MASK_SLTOT(NADCORE(KSTGLO+JROF-1))=1
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

!PDLAT(:,:)=PDLAT(:,:)+ZDLAT(:,:)
!PCLA(:,:,:)=PCLA(:,:,:)+ZCLA(:,:,:)
!PDLO(:,:,:)=PDLO(:,:,:)+ZDLO(:,:,:)
!PDVER(:,:)=PDVER(:,:)+ZDVER(:,:)
!PVINTW(:,:,:)=PVINTW(:,:,:)+ZVINTW(:,:,:)

!     ------------------------------------------------------------------

!*       6.    DESALLOCATIONS.
!              ---------------

IF (ALLOCATED(ZINC)) DEALLOCATE(ZINC)
IF (ALLOCATED(INC)) DEALLOCATE(INC)

IF(ALLOCATED(ZSIGN8 )) DEALLOCATE(ZSIGN8 )
IF(ALLOCATED(ZSIGN12)) DEALLOCATE(ZSIGN12)
IF(ALLOCATED(ZSIGN32)) DEALLOCATE(ZSIGN32)
IF(ALLOCATED(IMAP8  )) DEALLOCATE(IMAP8  )
IF(ALLOCATED(IMAP12 )) DEALLOCATE(IMAP12 )
IF(ALLOCATED(IMAP32 )) DEALLOCATE(IMAP32 )

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINBAD
