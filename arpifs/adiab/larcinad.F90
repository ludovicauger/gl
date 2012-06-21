SUBROUTINE LARCINAD(KASLB1,KPROMA,KSTGLO &
          &,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KFPASS,KBUF,KSTABUF,KBUFP &
          &,KWISA,KXLAG,KROT,KVSEPC,KVSEPL,LDPLANE &
          &,LDSLPHY,LDADVO3,LD2TLFF1 &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KDIM,KFLDSLB1,KSLB1,PSLBUF1 &
          &,PURL0,PVRL0,PWRL0 &
          &,PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PQSL &
          &,PO3SL,PSVSL,PCSL,PCSL2 &
          &,PURL05,PVRL05,PWRL05 &
          &,PUSL5,PVSL5,PUSL25,PVSL25,PTSL5,PTSL25,PQSL5 &
          &,PO3SL5,PCSL5,PCSL25 &
          &,PLON,PLAT,PO,PQ &
          &,PUF0,PVF0,PWF0,PDP,PDP0 &
          &,PUF,PVF,PTF,PQF &
          &,PO3F,PSVF,PCF &
          &,PUFZ,PVFZ &
          &,PLON5,PLAT5,PO5,PQ5 &
          &,PUF05,PVF05,PWF05,PDP5,PDP05 &
          &,PUF5,PVF5,PTF5,PQF5 &
          &,PO3F5,PCF5,PUFZ5,PVFZ5 &
          &,PUSLP,PVSLP,PTSLP,PQSLP,PO3SLP &
          &,PUPF,PVPF,PTPF,PQPF,PO3PF)

USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,&
            &MSLB1VR9 ,MSLB1SP0 ,MSLB1SP9 ,MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1U0  ,MSLB1V0  ,&
            &MSLB1T0  ,MSLB1C9  ,MSLB1C0 ,&
            &RPARSL1
USE YOMSLREP, ONLY : LSLADREP, MASK_SLTOT, NADCORE, LSLCORE
USE YOMVAR  , ONLY : NSIM4D
USE YOMLUN  , ONLY : NULOUT
USE YOMCT0  , ONLY : NPROC
USE YOMMASK , ONLY : MASK_SL1, LSLONDEM
USE YOMOML  

#ifdef DOC
!**** *LARCINAD - semi-LAgrangian scheme:   (adjoint version)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square (more points if CUD-5 interpolation),
!         and of the interpolation point.
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCINAD(......)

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
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KFPASS  - number of passive scalars.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KWISA   - array containing switches.
!                    KWISA(1)=1: interpolations for wind to find trajectory.
!                    KWISA(1)=2 (resp. 3): medium (resp. origin) point interp.
!                    KWISA(2)=3          : 3D model.
!                    KWISA(3)=0 (resp. 1): semi-lag scheme with (resp. without)
!                                          vertical interpolations.
!                    KWISA(4)=0 (resp. 1): linear (resp. cubic) interpolations
!                                          to find trajectory [N.B. KWISA(4)=1
!                                          only valid for 2D model]
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NQLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          KVSEPC  - vertical separation for use in update loop (cubic).
!          KVSEPL  - vertical separation for use in update loop (linear).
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
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.
! ---------------------------- trajectory variables --------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
! ----------------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - REAL(KRLEVX).
!          KDIM    - Number of independent updates
!          KFLDSLB1- second dimension of SLBUF1
!          KSLB1   - third dimension of SLBUF1
! ---------------------------- trajectory variables --------------------------
!          PURL05   - U-component of the wind.
!          PVRL05   - V-component of the wind.
!          PWRL05  - W-component of the wind.
!          PX5     - 2D quantity to interpolate at the origin or medium point
!                    point in the continuity equation.
!          PX05    - second 2D quantity to interpolate linearly
!                    in the continuity equation
!                    at the origin point if NVLAG=3.
!          PUSL5   - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL5   - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PUSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PTSL5   - Quantity to interpolate at the origin or medium point
!                    in the temperature equation.
!          PTSL25  - Second quantity to interpolate at the origin point
!                    (if NTLAG=3) in the temperature equation.
!          PQSL5   - Quantity to interpolate at the origin or medium point
!                    in the humidity equation.
!          PO3SL5  - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone.
!          PCSL5   - 3D quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PCSL25  - Second quantity to interpolate at the origin point
!                    in the continuity equation.
! ----------------------------------------------------------------------------
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PWF0    - Interpolated W-wind at the medium point.
!          PDP     - Interpolated 2D term for continuity equation
!                    (origin point).
!          PDP0    - 2D term interpolated liearly for continuity equation
!                    at middle point if NVLAG=1
!                    at origin if NVLAG=3.
!          PTF     - Interpolated quantity at the origin or medium point
!                    in the temperature equation.
!          PQF     - Interpolated quantity at the origin or medium point
!                    in the humidity equation.
!          PO3F    - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone.
!          PSVF    - Interpolated quantity at the origin or medium point
!                    for passive scalars.
!          PCF     - Interpolated 3D quantity at the origin or medium point
!                    in the continuity equation.
!          PUFZ    - Interpolated quantity at the origin or medium point
!                    in the U component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PVFZ    - Interpolated quantity at the origin or medium point
!                    in the V component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]

!        OUTPUT:
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF05   - Interpolated U-wind at the medium point.
!          PVF05   - Interpolated V-wind at the medium point.
!          PWF05   - Interpolated W-wind at the medium point.
!          PDP5    - Interpolated 2D term for continuity equation
!                    (origin point).
!          PDP05   - 2D term interpolated liearly for continuity equation
!                    at middle point if NVLAG=1
!                    at origin if NVLAG=3.
!          PUF5    - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF5    - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PTF5    - Interpolated quantity at the origin or medium point
!                    in the temperature equation.
!          PQF5    - Interpolated quantity at the origin or medium point
!                    in the humidity equation.
!          PO3F5   - Interpolated quantity at the origin or medium point
!                    for grid-point prognostic ozone.
!          PCF5    - Interpolated 3D quantity at the origin or medium point
!                    in the continuity equation.
!          PUFZ5   - Interpolated quantity at the origin or medium point
!                    in the U component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PVFZ5   - Interpolated quantity at the origin or medium point
!                    in the V component of momentum equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]
! ----------------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PSLBUF1 - set of semi-Lagrangian buffers for interpolation.
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - W-component of the wind.
!          PUF     - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF     - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PX      - 2D quantity to interpolate at the origin or medium point
!                    point in the continuity equation.
!          PX0     - second 2D quantity to interpolate linearly
!                    in the continuity equation
!                    at the origin point if NVLAG=3.
!          PUSL    - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL    - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PUSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PTSL    - Quantity to interpolate at the origin or medium point
!                    in the temperature equation.
!          PTSL2   - Second quantity to interpolate at the origin point
!                    (if NTLAG=3) in the temperature equation.
!          PQSL    - Quantity to interpolate at the origin or medium point
!                    in the humidity equation.
!          PO3SL   - Quantity to interpolate at the origin or medium point
!                    for grid-point prognostic ozone.
!          PSVSL   - Quantity to interpolate at the origin or medium point
!                    in the passive scalars equations.
!          PCSL    - 3D quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PCSL2   - Second quantity to interpolate at the origin point
!                    in the continuity equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESAD, [ELARMESAD] and LAINORAD.
!        Calls LARCHEAD, LAITRITLAD, LAITLITLAD, LASCAWAD, [ELASCAWAD],
!              LAIDDITLAD, LAIDLITLAD, [ELARCHEAD].

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original: 99/10/07
!      Modified 00-02-04 by C. Temperton: ZINC array transposed
!      Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                         when NVLAG=3.
!      Modified 00-02-09 by C. Temperton: longer vectors in update loop.
!      Modified 00-02-17 by C. Temperton: more optimization....
!      Modified 00-03-01 by C. Temperton: precompute functions for
!                                         cubic interpolation.
!      Modified 00-06-15 by C. Temperton: make vectorization safe.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDSLPHY



!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KWISA(4)
INTEGER_M,INTENT(IN) ::  KXLAG(6)
INTEGER_M,INTENT(IN) ::  KROT
INTEGER_M,INTENT(IN) ::  KVSEPC
INTEGER_M,INTENT(IN) ::  KVSEPL
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LD2TLFF1
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
REAL_B,INTENT(IN) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLEV5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
INTEGER_M,INTENT(IN) ::  KDIM
INTEGER_M,INTENT(IN) ::  KFLDSLB1
INTEGER_M,INTENT(IN) ::  KSLB1
REAL_B,INTENT(IN) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQ  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUF0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVF0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWF0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDP (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDP0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3F(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVF(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PCF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUFZ(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVFZ(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUPF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVPF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTPF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQPF (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3PF(KPROMA,KFLEV)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PWRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PUSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PVSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PUSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PVSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PTSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PTSL25(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PQSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PO3SL5(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PCSL5 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PCSL25 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PDP05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO3F5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PCF5 (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUFZ5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVFZ5(KPROMA,KFLEV)

!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PLEV(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSLBUF1(KASLB1*KFLDSLB1*KSLB1)
REAL_B,INTENT(INOUT) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUF (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVF (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PUSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PQSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PO3SL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PSVSL(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCSL (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCSL2(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PTSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PQSLP(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PO3SLP(KASLB1,KFLDN:KFLDX,KBUF)

!     LOCAL:
REAL_B :: ZDLAT(KPROMA,KFLEV)
REAL_B :: ZCLA (KPROMA,KFLEV,2:4)
REAL_B :: ZDLO (KPROMA,KFLEV,0:3)
REAL_B :: ZDLAT5(KPROMA,KFLEV)
REAL_B :: ZCLA5 (KPROMA,KFLEV,2:4)
REAL_B :: ZDLO5 (KPROMA,KFLEV,0:3)
REAL_B :: ZFUN5 (KPROMA,KFLEV,12)
INTEGER_M :: IL0  (KPROMA,KFLEV,0:3)
INTEGER_M :: ILH0 (KPROMA,KFLEV,0:3)
INTEGER_M :: ILEV (KPROMA,KFLEV)
REAL_B :: ZDVER   (KPROMA,KFLEV)
REAL_B :: ZVINTW  (KPROMA,KFLEV,2:4)
REAL_B :: ZDVER5  (KPROMA,KFLEV)
REAL_B :: ZVINTW5 (KPROMA,KFLEV,2:4)
REAL_B :: ZUF     (KPROMA,KFLEV)
REAL_B :: ZVF     (KPROMA,KFLEV)
REAL_B :: ZTF     (KPROMA,KFLEV)
REAL_B :: ZUF5    (KPROMA,KFLEV)
REAL_B :: ZVF5    (KPROMA,KFLEV)
REAL_B :: ZTF5    (KPROMA,KFLEV)

INTEGER_M :: ISIGN(KFLDSLB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDA, IDAZ, IDC, IDI, IDIZ, IDL, IDLZ, IDQ,&
             &IDQZ, IDSP, IDSV, IDSVZ, IDT, IDTZ, IDU, &
             &IDUR, IDUZ, IDV, IDVR, IDVZ, IFLD, IFLDN, &
             &IFLDZ, IHOR, ILVP2, INCUD, IPTX, IQLAG, ISPDLAG, &
             &ISVDLAG, ITLAG, IVLAG, IWIS, IWLAG, JLEV, &
             &JROF, JVAR, INCA, ISEP, JINC, JFLD, &
             &ILEVELS,ISTART,ISTOP,IOFF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTDLX, LLVENIN

!     LOCAL REAL SCALARS
REAL_B :: ZDUM,ZD1,ZD2

REAL_B,ALLOCATABLE    :: ZINC(:,:)
INTEGER_M,ALLOCATABLE :: INC(:,:)

REAL_B,ALLOCATABLE :: ZSIGN4 (:,:,:,:)
REAL_B,ALLOCATABLE :: ZSIGN8 (:,:,:,:)
REAL_B,ALLOCATABLE :: ZSIGN12(:,:,:,:)
REAL_B,ALLOCATABLE :: ZSIGN32(:,:,:,:)

INTEGER_M,ALLOCATABLE :: IMAP4 (:,:,:)
INTEGER_M,ALLOCATABLE :: IMAP8 (:,:,:)
INTEGER_M,ALLOCATABLE :: IMAP12(:,:,:)
INTEGER_M,ALLOCATABLE :: IMAP32(:,:,:)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ALLOCATE(ZINC(KDIM*KFLEV+1,KPROMA))
ALLOCATE(INC(KDIM*KFLEV+1,KPROMA))


IHOR=0    !!! for revised application of LAIDDITLAD

!     * SLI/SLNI:
IF (KWISA(3) == 0) THEN
  LLVENIN=.FALSE.
ELSEIF (KWISA(3) == 1) THEN
  LLVENIN=.TRUE.
  CALL ABOR1('LARCINAD: LVENIN=.TRUE. NOT ALLOWED IN T/L')
ELSE
  CALL ABOR1('LARCINAD: WRONG VALUE FOR KWISA(3)')
ENDIF

DO JFLD=1,KFLDSLB1
  IF(     RPARSL1(JFLD) ==  _ONE_ )THEN
    ISIGN(JFLD)=1
  ELSEIF( RPARSL1(JFLD) == -_ONE_ )THEN
    ISIGN(JFLD)=2
  ELSE
    CALL ABOR1("larcinad: RPARSL1 invalid sign")
  ENDIF
ENDDO

!     * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)

!     * Input variable IWIS for LASCAW and LACUDW.
!     * Computation of ISEP
IF (KWISA(1) == 1) THEN
!       * trajectory research.
  IWIS=101
  ISEP=KVSEPL               ! linear interpolations
ELSEIF (KWISA(1) == 2) THEN
!       * medium point interpolations.
  IF (IVLAG /= 1.AND.&
   &(ITLAG == 1.OR.IWLAG == 1)) THEN
    IWIS=101
  ELSEIF (IVLAG == 1) THEN
    IWIS=102
  ENDIF
  ISEP=KVSEPL               ! linear interpolations
ELSEIF (KWISA(1) == 3) THEN
!       * origin point interpolations.
  IWIS=103
  ISEP=KVSEPC               ! cubic interpolations
ELSE
  IWIS=-999
  CALL ABOR1('LARCINAD: WRONG VALUE FOR IWIS')
ENDIF

!      ZERO LOCAL ARRAYS:
ZDLAT(:,:)=_ZERO_
ZCLA(:,:,:)=_ZERO_
ZDLO(:,:,:)=_ZERO_
ZDVER(:,:)=_ZERO_
ZVINTW(:,:,:)=_ZERO_

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!        (This is a repeat of the TRAJECTORY calculation)
!     ------------------------------------------------------------------

IF (LDPLANE) THEN

  CALL ABOR1('LARCINAD: ADJOINT NOT YET CODED FOR PLANE')
! IF (KROT == 1) THEN
!   CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
!    &PGEMU,PGSQM2,PGECLO,PGESLO,&
!    &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
! ENDIF

! CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
!    &,KDLUN,KDLUX,KDGUN,KDGUX &
!    &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI &
!    &,PCOSCO,PSINCO,PLEV &
!    &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
!    &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
!    &,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW)

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON5,PLAT5,PO5,PQ5 )

  CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0 &
     &,P4JP,PIS2,PLSDEPI,PLATI &
     &,PIPI0,PIPI1,PIPI2,PLON5,PLAT5,PLEV5 &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZDLAT5,ZCLA5(1,1,2),ZDLO5(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
     &,ILEV,ZDVER5,ZVINTW5,ZDUM,ZDUM)

ENDIF

IF( LSLADREP )THEN
  IF( IWIS == 101 )THEN
    ALLOCATE(ZSIGN8 (KPROMA,8 ,KFLEV,2))
    ALLOCATE(IMAP8  (KPROMA,8 ,KFLEV))
    CALL LAITLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,IL0(1,1,0),IMAP8,ZSIGN8)
  ELSEIF( IWIS == 102 )THEN
    ALLOCATE(ZSIGN4 (KPROMA,4 ,KFLEV,2))
    ALLOCATE(IMAP4  (KPROMA,4 ,KFLEV))
    ALLOCATE(ZSIGN8 (KPROMA,8 ,KFLEV,2))
    ALLOCATE(IMAP8  (KPROMA,8 ,KFLEV))
    CALL LAIDLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,ILH0(1,1,1),IMAP4,ZSIGN4)
    CALL LAITLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,IL0(1,1,0),IMAP8,ZSIGN8)
  ELSEIF( IWIS == 103 )THEN
    ALLOCATE(ZSIGN4 (KPROMA,4 ,KFLEV,2))
    ALLOCATE(IMAP4  (KPROMA,4 ,KFLEV))
    ALLOCATE(ZSIGN8 (KPROMA,8 ,KFLEV,2))
    ALLOCATE(IMAP8  (KPROMA,8 ,KFLEV))
    ALLOCATE(ZSIGN12(KPROMA,12,KFLEV,2))
    ALLOCATE(IMAP12 (KPROMA,12,KFLEV))
    ALLOCATE(ZSIGN32(KPROMA,32,KFLEV,2))
    ALLOCATE(IMAP32 (KPROMA,32,KFLEV))
    CALL LAIDLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,ILH0(1,1,1),IMAP4,ZSIGN4)
    CALL LAIDDI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,ILH0(1,1,0),IMAP12,ZSIGN12)
    CALL LAITLI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,IL0(1,1,0),IMAP8,ZSIGN8)
    CALL LAITRI_INIT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,IL0(1,1,0),IMAP32,ZSIGN32)
  ELSE
    CALL ABOR1('LARCINAD: INVALID IWIS')
  ENDIF
ELSE
  ALLOCATE(ZSIGN4 (1,1,1,2))
  ALLOCATE(IMAP4  (1,1,1))
  ALLOCATE(ZSIGN8 (1,1,1,2))
  ALLOCATE(IMAP8  (1,1,1))
  ALLOCATE(ZSIGN12(1,1,1,2))
  ALLOCATE(IMAP12 (1,1,1))
  ALLOCATE(ZSIGN32(1,1,1,2))
  ALLOCATE(IMAP32 (1,1,1))
ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------


IF (KWISA(1) == 1) THEN

!*      Trilinear interpolations.

  INCA=1
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1UR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1UR0)) &
   &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PURL05,PUF0,PUF05)
  INCA=INCA+8
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1VR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1VR0)) &
   &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PVRL05,PVF0,PVF05)
  INCA=INCA+8
  CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1WR0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1WR0)) &
   &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
   &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PWRL05,PWF0,PWF05)
  INCA=INCA+8


ENDIF

!     ------------------------------------------------------------------

!*       4.    MEDIUM POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA(1) == 2) THEN

!*      Trilinear interpolation for 3D term.
!       4 points interpolation for 2D term.

  INCA=1
!       * Continuity equation.
  IF (IVLAG == 1) THEN         ! (not supported)
    CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1SP0,ISEP,IMAP4,ZSIGN4(1,1,1,ISIGN(MSLB1SP0)) &
     &,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1),ILH0(1,1,1)&
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL25,PDP,PDP5)
    INCA=INCA+4
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1C0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1C0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF,PCF5)
    INCA=INCA+8
  ENDIF
!       * Momentum equation.
  IF(IWLAG == 1) THEN
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1U0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1U0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PUSL5,PUF,PUF5)
    INCA=INCA+8
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1V0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1V0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PVSL5,PVF,PVF5)
    INCA=INCA+8
  ENDIF
!       * Temperature equation.
  IF(ITLAG == 1) THEN
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1T0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1T0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PTSL5,PTF,PTF5)
    INCA=INCA+8
  ENDIF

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

!         Precompute functions for cubic interpolation:

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZD1=ZDLO5(JROF,JLEV,1)
      ZD2=ZDLO5(JROF,JLEV,2)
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

  INCA=1
!           * Momentum equation.
  IF(IWLAG == 3) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZUF(JROF,JLEV)=PUF(JROF,JLEV) 
        ZVF(JROF,JLEV)=PVF(JROF,JLEV) 
      ENDDO
    ENDDO
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1U0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1U0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PUSL25,ZUF,ZUF5)
    INCA=INCA+8
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1V0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1V0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PVSL25,ZVF,ZVF5)
    INCA=INCA+8
    IF (LD2TLFF1) THEN
!           Interpolate U, V at the origin point and use PUFZ, PVFZ
!           to store the interpolated quantities.
      CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
       &,KFLDX,KBUF,MSLB1UR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1UR0)) &
       &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
       &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
       &,INC(INCA,1),ZINC(INCA,1),KDIM,PURL05,PUFZ,PUFZ5)
      INCA=INCA+32
      CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
       &,KFLDX,KBUF,MSLB1VR0,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1VR0)) &
       &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
       &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
       &,INC(INCA,1),ZINC(INCA,1),KDIM,PVRL05,PVFZ,PVFZ5)
      INCA=INCA+32
    ELSE
!           Save PUF,PVF in case of refined treatment of
!           Coriolis term and lagged physics in 2TL scheme:
      PUF(KSTART:KPROF,1:KFLEV)=&
       &PUF(KSTART:KPROF,1:KFLEV)+PUFZ(KSTART:KPROF,1:KFLEV)
      PVF(KSTART:KPROF,1:KFLEV)=&
       &PVF(KSTART:KPROF,1:KFLEV)+PVFZ(KSTART:KPROF,1:KFLEV)
    ENDIF
  ENDIF
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1U9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1U9)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
   &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PUSL5,PUF,PUF5)
  INCA=INCA+32
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1V9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1V9)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
   &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PVSL5,PVF,PVF5)
  INCA=INCA+32

! Linear Interpolation of physics term P for each variable
    IF( LDSLPHY ) THEN    !!! ADJ NOT YET CODED !!!
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!          &,PUSLP,PUPF)              
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!          &,PVSLP,PVPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!          &,PTSLP,PTPF) 
!         CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!          &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!          &,PQSLP,PQPF)
!         IF(LDADVO3) THEN
!           CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
!            &,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
!            &,PO3SLP,PO3PF) 
!         ENDIF
    ENDIF

!           * Temperature equation.
  IF(ITLAG == 3) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZTF(JROF,JLEV)=PTF(JROF,JLEV)
      ENDDO
    ENDDO
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1T0,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1T0)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PTSL25,ZTF,ZTF5)
    INCA=INCA+8
  ENDIF
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1T9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1T9)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
   &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PTSL5,PTF,PTF5)
  INCA=INCA+32

!           * Humidity equation.
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1Q9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1Q9)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
   &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PQSL5,PQF,PQF5)
  INCA=INCA+32

!           * Prognostic ozone equation.
  IF(LDADVO3) THEN
  CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,MSLB1O39,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1O39)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
   &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
   &,INC(INCA,1),ZINC(INCA,1),KDIM,PO3SL5,PO3F,PO3F5)
  INCA=INCA+32
  ENDIF

!*        5.1.2 Tridimensional interpolation
!               for the 3D continuity equation quantity
!               if vertical interpolating scheme.

  IF(IVLAG == 2) THEN
    CALL LAITRITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
     &,KFLDX,KBUF,MSLB1C9,ISEP,IMAP32,ZSIGN32(1,1,1,ISIGN(MSLB1C9)) &
     &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5 &
     &,ZFUN5,IL0(1,1,0),ZDVER,ZVINTW,ZDVER5,ZVINTW5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF,PCF5)
    INCA=INCA+32
  ENDIF

  IF(IVLAG == 3) THEN
    CALL LAITLITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
     &,KBUF,MSLB1C9,ISEP,IMAP8,ZSIGN8(1,1,1,ISIGN(MSLB1C9)) &
     &,ZDLAT,ZDLO(1,1,1),IL0(1,1,1),ZDVER &
     &,ZDLAT5,ZDLO5(1,1,1),ZDVER5 &
     &,INC(INCA,1),ZINC(INCA,1),KDIM,PCSL5,PCF,PCF5)
    INCA=INCA+8
  ENDIF

!*        5.1.3 Interpolation for 2D terms of continuity equation
!               if vertical interpolating scheme.

  CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX &
   &,KBUF,MSLB1C0,ISEP,IMAP12,ZSIGN12(1,1,1,ISIGN(MSLB1C0)) &
   &,ZDLAT,ZCLA,ZDLO,ZDLAT5,ZCLA5,ZDLO5,ZFUN5 &
   &,ILH0(1,1,0),INC(INCA,1),ZINC(INCA,1),KDIM,PCSL25,PDP,PDP5)
  INCA=INCA+12

ENDIF

! Finally, do all the updates together:

!!! NOTE: On no account should the following loop ordering be changed!
!!! (loop on JINC must be innermost for vectorization;
!!! the chopping is done to guarantee safety of the vectorization;
!!! outer loop must be on JROF for reproducibility)

INCA=INCA-1

IF (OML_OMP() .AND. KWISA(1) == 3) CALL OML_WAIT_EVENT(KSTGLO)

DO JROF=KSTART,KPROF
  ISTOP=0
  DO JLEV=1,ISEP
    ILEVELS=(KFLEV-JLEV)/ISEP + 1
    ISTART=ISTOP+1
    ISTOP=ISTART+ILEVELS*INCA-1
!OCL NOVREC
    DO JINC=ISTART,ISTOP
      PSLBUF1(INC(JINC,JROF))=PSLBUF1(INC(JINC,JROF)) &
       & +ZINC(JINC,JROF)
    ENDDO
  ENDDO
ENDDO

IF( .NOT.LSLADREP .AND. NSIM4D == 0 .AND. LSLONDEM .AND. NPROC > 1)THEN
  DO JROF=KSTART,KPROF
    ISTOP=0
    DO JLEV=1,ISEP
      ILEVELS=(KFLEV-JLEV)/ISEP + 1
      ISTART=ISTOP+1
      ISTOP=ISTART+ILEVELS*INCA-1
!OCL NOVREC
      DO JINC=ISTART,ISTOP
       IOFF=MOD(INC(JINC,JROF)-1,KASLB1)+1
        MASK_SL1(IOFF)=1
      ENDDO
    ENDDO
  ENDDO
ENDIF


IF( LSLADREP .AND. NSIM4D == 0 .AND. NPROC > 1  )THEN
  DO JROF=KSTART,KPROF
    ISTOP=0
    DO JLEV=1,ISEP
      ILEVELS=(KFLEV-JLEV)/ISEP + 1
      ISTART=ISTOP+1
      ISTOP=ISTART+ILEVELS*INCA-1
!OCL NOVREC
      DO JINC=ISTART,ISTOP
        IOFF=MOD(INC(JINC,JROF)-1,KASLB1)+1
        IF( LSLCORE(IOFF) )THEN
          ! NSLCORE POINT HAS BEEN UPDATED
          MASK_SLTOT(NADCORE(KSTGLO+JROF-1))=1
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (OML_OMP() .AND. KWISA(1) == 1) CALL OML_INCR_EVENT(KPROF)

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

! IF (KROT == 1) THEN
!   CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
!    &PGEMU,PGSQM2,PGECLO,PGESLO,&
!    &PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
! ENDIF

! CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
!    &,KDLUN,KDLUX,KDGUN,KDGUX &
!    &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,KHVI &
!    &,PCOSCO,PSINCO,PLEV &
!    &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
!    &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)&
!    &,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW)

ELSE

  CALL LASCAWAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR &
     &,P4JP,PIS2,PLSDEPI,PLATI &
     &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV,PLON5,PLAT5,PLEV5 &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),ZDVER,ZVINTW)

  CALL LARCHEAD(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON,PLAT,PO,PQ &
   &,PLON5,PLAT5,PO5,PQ5)

ENDIF

DEALLOCATE(ZINC)
DEALLOCATE(INC)

IF(ALLOCATED(ZSIGN4 )) DEALLOCATE(ZSIGN4 )
IF(ALLOCATED(ZSIGN8 )) DEALLOCATE(ZSIGN8 )
IF(ALLOCATED(ZSIGN12)) DEALLOCATE(ZSIGN12)
IF(ALLOCATED(ZSIGN32)) DEALLOCATE(ZSIGN32)
IF(ALLOCATED(IMAP4  )) DEALLOCATE(IMAP4  )
IF(ALLOCATED(IMAP8  )) DEALLOCATE(IMAP8  )
IF(ALLOCATED(IMAP12 )) DEALLOCATE(IMAP12 )
IF(ALLOCATED(IMAP32 )) DEALLOCATE(IMAP32 )
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCINAD
