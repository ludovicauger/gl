SUBROUTINE LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KWISA,KXLAG,KROT,LDPLANE,&
 & LDSLPHY,LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
 & PURL0,PVRL0,PX,&
 & PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PGFLSL,PCSL,&
 & PURL05,PVRL05,PX5,&
 & PUSL5,PVSL5,PUSL25,PVSL25,PTSL5,PTSL25,PGFLSL5,PCSL5,&
 & PLON,PLAT,PO,PQ,&
 & PDP,&
 & PUF,PVF,PTF,PGFLF,PCF,PUFZ,PVFZ,&
 & PLON5,PLAT5,PO5,PQ5,&
 & PDP5,&
 & PUF5,PVF5,PTF5,PGFLF5,PCF5,PUFZ5,PVFZ5,&
 & PUSLP,PVSLP,PTSLP,PGFLSLP,   &! ldslphy=.T.: TL not yet coded.
 & PUPF,PVPF,PTPF,PGFLPF,        &! ldslphy=.T.: TL not yet coded.
 & KL0,KLH0,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,&
 & CDLOCK)  

#ifdef DOC
!**** *LARCINBTL - semi-LAgrangian scheme:(Interpolation)
!                                            (tangent-linear version)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINBTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KWISA   - switch :
!                    KWISA=1: interpolations for wind to find trajectory.
!                    KWISA=3: origin point interp.
!                    KWISA=4: origin point interpolations, U and V only
!                                (used in adjoint of semi-Lagrangian scheme)
!                    KWISA=3: 3D model.
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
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
! ---------------------------- trajectory variables --------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
! ----------------------------------------------------------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PX      - 2D quantity to interpolate at O in continuity eqn.
!          PUSL    - Quantity to interpolate at O in U-wind eqn.
!          PVSL    - Quantity to interpolate at O in V-wind eqn.
!          PUSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL    - Quantity to interpolate at O in temperature eqn.
!          PTSL2   - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL  - Quantity to interpolate at O 
!          PCSL    - 3D quantity to interpolate at O in continuity eqn.
! ---------------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PX5     - 2D quantity to interpolate at O in continuity eqn.
!          PUSL5   - Quantity to interpolate at O in U-wind eqn.
!          PVSL5   - Quantity to interpolate at O in V-wind eqn.
!          PUSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL5   - Quantity to interpolate at O in temperature eqn.
!          PTSL25  - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL5 - Quantity to interpolate at O 
!          PCSL5   - 3D quantity to interpolate at O in continuity eqn.
! ----------------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PDP     - Interpolated 2D term at O for continuity equation.
!          PUF     - Interpolated quantity at O in the U-wind eqn.
!          PVF     - Interpolated quantity at O in the V-wind eqn.
!          PTF     - Interpolated quantity at O in the temperature eqn.
!          PGFLF   - Interpolated quantity at O 
!          PCF     - Interpolated 3D quantity at O in the cont. eqn.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PDP5    - Interpolated 2D term at O for continuity equation.
!          PUF5    - Interpolated quantity at O in the U-wind eqn.
!          PVF5    - Interpolated quantity at O in the V-wind eqn.
!          PTF5    - Interpolated quantity at O in the temperature eqn.
!          PGFLF5  - Interpolated quantity at O 
!          PCF5    - Interpolated 3D quantity at O in the cont. eqn.
!          PUFZ5 and PVFZ5 for SL2TL scheme:
!          PUFZ5   - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ5   - Interpolated V-wind at O for L2TLFF=.T. option.
! ----------------------------------------------------------------------------

!        ADDITIONAL INPUT:
!          PUSLP   - additional quantity in U-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PVSLP   - additional quantity in V-wind eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PTSLP   - additional quantity in T eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLSLP - additional quantity in for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).

!        ADDITIONAL OUTPUT:
!          PUPF    - Interpolated quantity at O in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVPF    - Interpolated quantity at O in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTPF    - Interpolated quantity at O in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PGFLPF  - Interpolated quantity at O 
!                    for split physics (if LDSLPHY=.T. only).

!        ADDITIONAL INPUT:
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
! ---------------------------- trajectory variables --------------------------
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
! ----------------------------------------------------------------------------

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

!        Called by LAINORTL.
!        Calls LARCHETL, LAITRITL, LAITLITL,
!              LAIDDITL, [ELARCHETL].

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original: 99/07/12
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-03-01 by C. Temperton: precompute functions for    
!                                           cubic interpolation.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)                  :: PDSTRET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)                  :: PC2P1 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)                  :: PLOCEN ! Argument NOT used
REAL(KIND=JPRB)                  :: PMUCEN ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)                  :: PGECLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGESLO(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL5(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF5(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PUSLP(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVSLP(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTSLP(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLSLP(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUPF(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVPF(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTPF(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLPF(KPROMA,KFLEV,YGFL%NUMFLDS) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,KFLEV,2:4) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * ADDITIONAL INPUT:
! * ADDITIONAL OUTPUT:
! * ADDITIONAL INPUT:
! * INPUT-TEST:
! ----------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFUN5 (KPROMA,KFLEV,12)
REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZTF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZUF5    (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF5    (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZTF5    (KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: ITLAG, IVLAG, IWLAG, JLEV, JROF,JGFL

REAL(KIND=JPRB) :: ZD1,ZD2,Z6_R
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "laidditl.intfb.h"
#include "laitlitl.intfb.h"
#include "laitritl.intfb.h"
#include "larchetl.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LARCINBTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LARCINBTL') CALL ABOR1('LARCINBTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

IF (LDPLANE) THEN

  CALL ABOR1('LARCINBTL: T/L NOT YET CODED FOR PLANE')
! IF (KROT == 1) THEN
!   CALL ELARCHETL(...)
! ENDIF

ELSE

  CALL LARCHETL(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,&
   & KROT,PLON,PLAT,PO,PQ,&
   & PLON5,PLAT5,PO5,PQ5)  

ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA == 3) THEN

!         5.1   Vertical interpolating scheme.

!*        5.1.1 Tridimensional interpolations:
!                 - for the U-wind equation quantity.
!                 - for the V-wind equation quantity.
!                 - for the temperature equation quantity.
!                 - for the humidity equation quantity.
!                 - for the prognostic ozone equation quantity.
!                 - for the passive scalar equation quantity
!               if vertical interpolating scheme.

! * Precompute functions for cubic interpolation:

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

! * Momentum equation.
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
   & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & PUSL,PUSL5,PUF,PUF5)  
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
   & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & PVSL,PVSL5,PVF,PVF5)  
  IF(IWLAG == 3) THEN
    IF (LD2TLFF1) THEN
!     Interpolate U, V at the origin point and use PUFZ, PVFZ
!     to store the interpolated quantities.
      CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
       & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & PURL0,PURL05,PUFZ,PUFZ5)  
      CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
       & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & PVRL0,PVRL05,PVFZ,PVFZ5)  
    ELSE
!     Save PUF,PVF in case of refined treatment of
!     Coriolis term and lagged physics in 2TL scheme:
      PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
      PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
      PUFZ5(KSTART:KPROF,1:KFLEV)=PUF5(KSTART:KPROF,1:KFLEV)
      PVFZ5(KSTART:KPROF,1:KFLEV)=PVF5(KSTART:KPROF,1:KFLEV)
    ENDIF
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & PUSL2,PUSL25,ZUF,ZUF5)  
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & PVSL2,PVSL25,ZVF,ZVF5)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
        PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
        PUF5(JROF,JLEV)=PUF5(JROF,JLEV) +ZUF5(JROF,JLEV)
        PVF5(JROF,JLEV)=PVF5(JROF,JLEV) +ZVF5(JROF,JLEV)
      ENDDO
    ENDDO
!   * Linear Interpolation of physics term P for each variable
    IF( LDSLPHY ) THEN    !!! T/L NOT YET CODED !!!
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PUSLP,PUPF)              
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PVSLP,PVPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PTSLP,PTPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PQSLP,PQPF)
!         IF(LDADVO3) THEN
!           CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!            &,KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!            &,PO3SLP,PO3PF) 
!         ENDIF
    ENDIF
  ENDIF
! * Temperature equation.
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
   & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
   & PTSL,PTSL5,PTF,PTF5)  
  IF(ITLAG == 3) THEN
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & PTSL2,PTSL25,ZTF,ZTF5)  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
        PTF5(JROF,JLEV)=PTF(JROF,JLEV) + ZTF5(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
       & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
       & PGFLSL(1,KFLDN,JGFL),PGFLSL5(1,KFLDN,JGFL),&
       & PGFLF(1,1,JGFL),PGFLF5(1,1,JGFL))  
    ENDIF
  ENDDO

!*        5.1.2 Tridimensional interpolation
!               for the 3D continuity equation quantity
!               if vertical interpolating scheme.

  IF(IVLAG == 2) THEN
    CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,&
     & KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5,&
     & PCSL,PCSL5,PCF,PCF5)  
  ENDIF

  IF(IVLAG == 3) THEN
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
     & PDLAT5,PDLO5(1,1,1),PDVER5,&
     & PCSL,PCSL5,PCF,PCF5)  
  ENDIF

!*        5.1.3 Interpolation for 2D terms of continuity equation
!               if vertical interpolating scheme.

  CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,KLH0(1,1,0),&
   & PX,PX5,PDP,PDP5)  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBTL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINBTL

