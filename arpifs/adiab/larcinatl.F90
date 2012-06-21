SUBROUTINE LARCINATL(KASLB1,KPROMA &
          &,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
          &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KBUF,KSTABUF &
          &,KWISA,KROT,LDPLANE &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,PURL0,PVRL0,PWRL0 &
          &,PURL05,PVRL05,PWRL05 &
          &,PLON,PLAT,PO,PQ &
          &,PUF0,PVF0,PWF0 &
          &,PLON5,PLAT5,PO5,PQ5 &
          &,PUF05,PVF05,PWF05 &
          &,KL0,KLH0,PDLO &
          &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
          &,PDLO5 &
          &,PDLAT5,PCLA5,PDVER5,PVINTW5)


#ifdef DOC
!**** *LARCINATL - semi-LAgrangian scheme:(Trajectory)
!                                        (tangent-linear version)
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
!        *CALL* *LARCINATL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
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
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - W-component of the wind.
! ---------------------------- trajectory variables --------------------------
!          PURL05   - U-component of the wind.
!          PVRL05   - V-component of the wind.
!          PWRL05  - W-component of the wind.
! ----------------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PWF0    - Interpolated W-wind at the medium point.
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF05   - Interpolated U-wind at the medium point.
!          PVF05   - Interpolated V-wind at the medium point.
!          PWF05   - Interpolated W-wind at the medium point.
! ----------------------------------------------------------------------------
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
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
!       TRAJECTORY VARIABLES :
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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESTL and LAIDEPTL.
!        Calls LARCHETL, LAITLITL, LASCAWTL.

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
!        Modified 00-11-09 by C. Temperton: streamlining.    
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

!     INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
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
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M            ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KWISA(4)
INTEGER_M,INTENT(IN) ::  KROT
LOGICAL,INTENT(IN) ::  LDPLANE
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
REAL_B,INTENT(IN) ::  PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLEV(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOSCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINCO5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSINLA5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PCOPHI5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLEV5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PDLO (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KL0 (KPROMA,KFLEV,0:3)
INTEGER_M,INTENT(INOUT) :: KLH0 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4)
INTEGER_M,INTENT(INOUT) :: KLEV(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PDVER(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,KFLEV,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,KFLEV,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,KFLEV,2:4)


REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
REAL_B,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05(KASLB1,KFLDN:KFLDX,KBUF)
!     OUTPUT:
REAL_B,INTENT(OUT) ::  PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF0(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLON5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PLAT5(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PO5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PQ5  (KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUF05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVF05(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PWF05(KPROMA,KFLEV)

!     LOCAL:
REAL_B :: ZFUN5 (KPROMA,KFLEV,12)
REAL_B :: ZUF     (KPROMA,KFLEV)
REAL_B :: ZVF     (KPROMA,KFLEV)
REAL_B :: ZTF     (KPROMA,KFLEV)
REAL_B :: ZUF5    (KPROMA,KFLEV)
REAL_B :: ZVF5    (KPROMA,KFLEV)
REAL_B :: ZTF5    (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDA, IDAZ, IDC, IDI, IDIZ, IDL, IDLZ, IDQ,&
             &IDQZ, IDSP, IDSV, IDSVZ, IDT, IDTZ, IDU, &
             &IDUR, IDUZ, IDV, IDVR, IDVZ, IFLD, IFLDN, &
             &IFLDZ, IHOR, ILVP2, IPTX, &
             &IWIS, JLEV, &
             &JROF, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZD1,ZD2

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLVENIN


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IHOR=1

!     * SLI/SLNI:
IF (KWISA(3) == 0) THEN
  LLVENIN=.FALSE.
ELSEIF (KWISA(3) == 1) THEN
  LLVENIN=.TRUE.
  CALL ABOR1('LARCINTL: LVENIN=.TRUE. NOT ALLOWED IN T/L')
ELSE
  CALL ABOR1('LARCINTL: WRONG VALUE FOR KWISA(3)')
ENDIF

!     * Input variable IWIS for LASCAW.
IF (KWISA(1) == 1) THEN
!       * trajectory research.
  IWIS=101
ELSEIF (KWISA(1) == 3) THEN
!       * origin point interpolations.
  IWIS=103
ELSE
  IWIS=-999
  CALL ABOR1('LARCINATL: WRONG VALUE FOR IWIS')
ENDIF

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

  CALL ABOR1('LARCINATL: T/L NOT YET CODED FOR PLANE')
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
!    &,PDLAT,PCLA(1,1,2),PDLO(1,1,0),KL0(1,1,0),KLH0(1,1,0)&
!    &,KLEV,PDVER,PVINTW,ZVDERW,ZHVW)

ELSE

  CALL LARCHETL(KPROMA,KSTART,KPROF,KFLEV &
   &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
   &,PLOCEN,PMUCEN,PCOLON,PSILON &
   &,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
   &,KROT,PLON,PLAT,PO,PQ &
   &,PLON5,PLAT5,PO5,PQ5)

  CALL LASCAWTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX &
     &,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR &
     &,P4JP,PIS2,PLSDEPI,PLATI &
     &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV,PLON5,PLAT5,PLEV5 &
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,PDLAT,PCLA(1,1,2),PDLO(1,1,0),KL0(1,1,0),KLH0(1,1,0)&
     &,KLEV,PDVER,PVINTW,PDLAT5,PCLA5(1,1,2),PDLO5(1,1,0)&
     &,PDVER5,PVINTW5)

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------


IF (KWISA(1) == 1) THEN

!*      Trilinear interpolations.

  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PDLAT5,PDLO5(1,1,1),PDVER5 &
   &,PURL0,PURL05,PUF0,PUF05)
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PDLAT5,PDLO5(1,1,1),PDVER5 &
   &,PVRL0,PVRL05,PVF0,PVF05)
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN &
   &,KFLDX,KBUF,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER &
   &,PDLAT5,PDLO5(1,1,1),PDVER5 &
   &,PWRL0,PWRL05,PWF0,PWF05)


ENDIF


RETURN
END SUBROUTINE LARCINATL



