SUBROUTINE LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
          &,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF &
          &,KWISA,KXLAG,KROT,LDPLANE &
          &,LDSLPHY,LDADVO3,LD2TLFF1 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
          &,PLOCEN,PMUCEN &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
          &,PURL0,PVRL0,PX &
          &,PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PQSL,PO3SL,PCSL &
          &,PURL05,PVRL05,PX5 &
          &,PUSL5,PVSL5,PUSL25,PVSL25,PTSL5,PTSL25,PQSL5,PO3SL5,PCSL5 &
          &,PLON,PLAT,PO,PQ &
          &,PDP &
          &,PUF,PVF,PTF,PQF,PO3F,PCF,PUFZ,PVFZ &
          &,PLON5,PLAT5,PO5,PQ5 &
          &,PDP5 &
          &,PUF5,PVF5,PTF5,PQF5,PO3F5,PCF5,PUFZ5,PVFZ5 &
          &,PUSLP,PVSLP,PTSLP,PQSLP,PO3SLP &  ! ldslphy=.T.: TL not yet coded.
          &,PUPF,PVPF,PTPF,PQPF,PO3PF &       ! ldslphy=.T.: TL not yet coded.
          &,KL0,KLH0 &
          &,PDLO,PDLAT,PCLA,PDVER,PVINTW &
          &,PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5 &
          &,CDLOCK)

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
!          KBUF    - number of buffers.
!          KWISA   - array containing switches.
!                    KWISA(1)=1: interpolations for wind to find trajectory.
!                    KWISA(1)=3: origin point interp.
!                    KWISA(1)=4: origin point interpolations, U and V only
!                                (used in adjoint of semi-Lagrangian scheme)
!                    KWISA(2)=3: 3D model.
! === begin of obsolete SLNI3TL scheme ========================================
!                    KWISA(3)=0 (resp. 1): SL scheme with (resp. without)
!                                          vertical interpolations.
! ===  end  of obsolete SLNI3TL scheme ========================================
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
!          LDADVO3 - .T. if advection of thermodynamic ozone.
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
!          PQSL    - Quantity to interpolate at O in humidity eqn.
!          PO3SL   - Quantity to interpolate at O in "O3"-eqn.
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
!          PQSL5   - Quantity to interpolate at O in humidity eqn.
!          PO3SL5  - Quantity to interpolate at O in "O3"-eqn.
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
!          PQF     - Interpolated quantity at O in the humidity eqn.
!          PO3F    - Interpolated quantity at O in the "O3" eqn.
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
!          PQF5    - Interpolated quantity at O in the humidity eqn.
!          PO3F5   - Interpolated quantity at O in the "O3" eqn.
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
!          PQSLP   - additional quantity in q eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).
!          PO3SLP  - additional quantity in ozone eqn for split physics
!                    to be interpolated at O (if LDSLPHY=.T. only).

!        ADDITIONAL OUTPUT:
!          PUPF    - Interpolated quantity at O in U-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PVPF    - Interpolated quantity at O in V-wind eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PTPF    - Interpolated quantity at O in T eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PQPF    - Interpolated quantity at O in q eqn
!                    for split physics (if LDSLPHY=.T. only).
!          PO3PF   - Interpolated quantity at O in ozone eqn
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
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KWISA(4)
INTEGER_M,INTENT(IN) ::  KXLAG(6)
INTEGER_M,INTENT(IN) ::  KROT
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSLPHY
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LD2TLFF1
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
REAL_B,INTENT(IN) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PX5(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SL5(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCSL5 (KASLB1,KFLDN:KFLDX,KBUF)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3F(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVFZ(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3F5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUFZ5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVFZ5(KPROMA,KFLEV)

! * ADDITIONAL INPUT:
REAL_B,INTENT(IN) ::  PUSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PTSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PQSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PO3SLP(KASLB1,KFLDN:KFLDX,KBUF)

! * ADDITIONAL OUTPUT:
REAL_B,INTENT(OUT) ::  PUPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQPF (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3PF(KPROMA,KFLEV)

! * ADDITIONAL INPUT:
INTEGER_M,INTENT(INOUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLO (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,2:4)

! * INPUT-TEST:
CHARACTER*9,INTENT(IN) :: CDLOCK

! ----------------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZFUN5 (KPROMA,KFLEV,12)
REAL_B :: ZUF     (KPROMA,KFLEV)
REAL_B :: ZVF     (KPROMA,KFLEV)
REAL_B :: ZTF     (KPROMA,KFLEV)
REAL_B :: ZUF5    (KPROMA,KFLEV)
REAL_B :: ZVF5    (KPROMA,KFLEV)
REAL_B :: ZTF5    (KPROMA,KFLEV)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ITLAG, IVLAG, IWLAG, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZD1,ZD2

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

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

  CALL LARCHETL(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON,PLAT,PO,PQ &
   &,PLON5,PLAT5,PO5,PQ5)

ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA(1) == 3) THEN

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

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZD1=PDLO5(JROF,JLEV,1)
      ZD2=PDLO5(JROF,JLEV,2)
      ZFUN5(JROF,JLEV,1)=_HALF_*(ZD1+_ONE_)*(ZD1-_TWO_)*(ZD1-_ONE_)
      ZFUN5(JROF,JLEV,2)=-_HALF_*(ZD1+_ONE_)*(ZD1-_TWO_)*ZD1
      ZFUN5(JROF,JLEV,3)=ZD1*(ZD1-_ONE_)*(ZD1+_ONE_)/6._JPRB
      ZFUN5(JROF,JLEV,4)=_HALF_*(ZD2+_ONE_)*(ZD2-_TWO_)*(ZD2-_ONE_)
      ZFUN5(JROF,JLEV,5)=-_HALF_*(ZD2+_ONE_)*(ZD2-_TWO_)*ZD2
      ZFUN5(JROF,JLEV,6)=ZD2*(ZD2-_ONE_)*(ZD2+_ONE_)/6._JPRB
      ZFUN5(JROF,JLEV,7)=_HALF_*(3._JPRB*ZD1*ZD1-4._JPRB*ZD1-_ONE_)
      ZFUN5(JROF,JLEV,8)=-_HALF_*(3._JPRB*ZD1*ZD1-_TWO_*ZD1-_TWO_)
      ZFUN5(JROF,JLEV,9)=(3._JPRB*ZD1*ZD1-_ONE_)/6._JPRB
      ZFUN5(JROF,JLEV,10)=_HALF_*(3._JPRB*ZD2*ZD2-4._JPRB*ZD2-_ONE_)
      ZFUN5(JROF,JLEV,11)=-_HALF_*(3._JPRB*ZD2*ZD2-_TWO_*ZD2-_TWO_)
      ZFUN5(JROF,JLEV,12)=(3._JPRB*ZD2*ZD2-_ONE_)/6._JPRB
    ENDDO
  ENDDO

! * Momentum equation.
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
   &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
   &,PUSL,PUSL5,PUF,PUF5)
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
   &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
   &,PVSL,PVSL5,PVF,PVF5)
  IF(IWLAG == 3) THEN
    IF (LD2TLFF1) THEN
!     Interpolate U, V at the origin point and use PUFZ, PVFZ
!     to store the interpolated quantities.
      CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
       &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
       &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
       &,PURL0,PURL05,PUFZ,PUFZ5)
      CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
       &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
       &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
       &,PVRL0,PVRL05,PVFZ,PVFZ5)
    ELSE
!     Save PUF,PVF in case of refined treatment of
!     Coriolis term and lagged physics in 2TL scheme:
      PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
      PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
      PUFZ5(KSTART:KPROF,1:KFLEV)=PUF5(KSTART:KPROF,1:KFLEV)
      PVFZ5(KSTART:KPROF,1:KFLEV)=PVF5(KSTART:KPROF,1:KFLEV)
    ENDIF
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
     &,PDLAT5,PDLO5(1,1,1),PDVER5 &
     &,PUSL2,PUSL25,ZUF,ZUF5)
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
     &,PDLAT5,PDLO5(1,1,1),PDVER5 &
     &,PVSL2,PVSL25,ZVF,ZVF5)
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
!          &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PUSLP,PUPF)              
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PVSLP,PVPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PTSLP,PTPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!          &,PQSLP,PQPF)
!         IF(LDADVO3) THEN
!           CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!            &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
!            &,PO3SLP,PO3PF) 
!         ENDIF
    ENDIF
  ENDIF
! * Temperature equation.
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
   &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
   &,PTSL,PTSL5,PTF,PTF5)
  IF(ITLAG == 3) THEN
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
     &,PDLAT5,PDLO5(1,1,1),PDVER5 &
     &,PTSL2,PTSL25,ZTF,ZTF5)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
        PTF5(JROF,JLEV)=PTF(JROF,JLEV) + ZTF5(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
! * Humidity equation.
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
   &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
   &,PQSL,PQSL5,PQF,PQF5)
! * Prognostic ozone equation.
  IF(LDADVO3) THEN
    CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
     &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
     &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
     &,PO3SL,PO3SL5,PO3F,PO3F5)
  ENDIF

!*        5.1.2 Tridimensional interpolation
!               for the 3D continuity equation quantity
!               if vertical interpolating scheme.

  IF(IVLAG == 2) THEN
    CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
     &,KFLDX,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5 &
     &,KL0(1,1,0),PDVER,PVINTW,PDVER5,PVINTW5 &
     &,PCSL,PCSL5,PCF,PCF5)
  ENDIF

  IF(IVLAG == 3) THEN
    CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
     &,PDLAT5,PDLO5(1,1,1),PDVER5 &
     &,PCSL,PCSL5,PCF,PCF5)
  ENDIF

!*        5.1.3 Interpolation for 2D terms of continuity equation
!               if vertical interpolating scheme.

  CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
   &,KBUF,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,ZFUN5,KLH0(1,1,0)&
   &,PX,PX5,PDP,PDP5)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCINBTL



