      SUBROUTINE LAINOR2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &          ,PINDX,PINDY
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PU9,PV9,PC9
     &          ,PZUZ9,PZVZ9)

#ifdef DOC
!**** *LAINOR2- semi-LAgrangian scheme:
!               INterpolations corresponding to the ORigin.
!               2D model.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR2(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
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
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDQMH[X]- Use quasi-monotone interpolation in the horizontal
!                    for field X (Wind, eq. height).
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL9    - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUL0    - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL0    - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PCL0    - Second quantity to interpolate at the origin point
!                    in the continuity equation (if NVLAG=3).
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the pole.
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

!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PU9     - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV9     - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PC9     - Interpolated quantity at the origin point for the
!                    continuity equation.
!          PZUZ9   - Interpolated quantity at the origin point for the
!                    U-component of the wind equation (additional).
!                    [Used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).
!                    [Used if L2TLFF=.T. to store V interpolated at O]

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCIN2.
!        Is called by LADINE (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF), by simplification of LAINOR

!     Modifications.
!     --------------
!        Original : 98/01/19
!        Modified July 1998 by K. YESSAD and C. TEMPERTON: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of the CUD-5 interpolations.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KASLB1
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KGLN
      INTEGER,INTENT(IN) ::  KGLX
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KDLUN
      INTEGER,INTENT(IN) ::  KDLUX
      INTEGER,INTENT(IN) ::  KDGUN
      INTEGER,INTENT(IN) ::  KDGUX
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDQMHW
      LOGICAL,INTENT(IN) ::  LDQMHP
      REAL,INTENT(IN) ::  PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PINDX(KPROMA)
      REAL,INTENT(IN) ::  PINDY(KPROMA)
      INTEGER,INTENT(IN) ::  KSTTYP
      REAL,INTENT(IN) ::  PDSTRET
      REAL,INTENT(IN) ::  PC2M1
      REAL,INTENT(IN) ::  PC2P1
      REAL,INTENT(IN) ::  P4JP
      REAL,INTENT(IN) ::  PI
      REAL,INTENT(IN) ::  PDEPI
      REAL,INTENT(IN) ::  PIS2
      REAL,INTENT(IN) ::  PLOCEN
      REAL,INTENT(IN) ::  PMUCEN
      REAL,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PLATI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI0(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI1(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI2(KGLN:KGLX)
      REAL,INTENT(IN) ::  PCOLON(KPROMA)
      REAL,INTENT(IN) ::  PSILON(KPROMA)
      REAL,INTENT(IN) ::  PGEMU (KPROMA)
      REAL,INTENT(IN) ::  PGSQM2(KPROMA)
      REAL,INTENT(IN) ::  PGECLO(KPROMA)
      REAL,INTENT(IN) ::  PGESLO(KPROMA)

!     INPUT AND OUTPUT:
      REAL,INTENT(INOUT) ::  PCOSCO(KPROMA)
      REAL,INTENT(INOUT) ::  PSINCO(KPROMA)
      REAL,INTENT(INOUT) ::  PSINLA(KPROMA)
      REAL,INTENT(INOUT) ::  PCOPHI(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PLON(KPROMA)
      REAL,INTENT(OUT) ::  PLAT(KPROMA)
      REAL,INTENT(OUT) ::  PO(KPROMA)
      REAL,INTENT(OUT) ::  PQ(KPROMA)
      REAL,INTENT(OUT) ::  PU9 (KPROMA)
      REAL,INTENT(OUT) ::  PV9 (KPROMA)
      REAL,INTENT(OUT) ::  PC9 (KPROMA)
      REAL,INTENT(OUT) ::  PZUZ9 (KPROMA)
      REAL,INTENT(OUT) ::  PZVZ9 (KPROMA)

!     LOCAL:
      INTEGER IWISA(4)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IWISA(1)=3
      IWISA(2)=2
      IWISA(3)=0
      IWISA(4)=0

      IXLAG(1)=KVLAG
      IXLAG(4)=KWLAG

      IF(LDPLANE) THEN

        DO JROF=KSTART,KPROF

!           computations on horizontal plans.

          PSINCO(JROF)=2.*PSINCO(JROF)-PINDY(JROF)
          PCOSCO(JROF)=2.*PCOSCO(JROF)-PINDX(JROF)
        ENDDO

      ELSE

        DO JROF=KSTART,KPROF

!           computations on horizontal plans.

          PSINLA(JROF)=2.*PCOPHI(JROF)*PSINLA(JROF)-PGEMU (JROF)
          PSINCO(JROF)=2.*PCOPHI(JROF)*PSINCO(JROF)
          PCOSCO(JROF)=2.*PCOPHI(JROF)*PCOSCO(JROF)-PGSQM2(JROF)

!           Computation of the angle <0,G> before calling LARCIN2:

          PCOPHI(JROF)=2.*PCOPHI(JROF)*PCOPHI(JROF)-1.

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN2 FOR INTERPOLATIONS.
!              -----------------------------------

      IROT=1

!     Warning: ZURL0,ZVRL0,ZUF0,ZVF0 are not
!              used in this call to LARCIN2.

      CALL LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN,KFLDX
     &           ,KDLUN,KDLUX,KDGUN,KDGUX
     &           ,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT
     &           ,LDPLANE,LDQMHW,LDQMHP
     &           ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &           ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &           ,ZURL0,ZVRL0
     &           ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &           ,PLON,PLAT
     &           ,PO,PQ
     &           ,ZUF0,ZVF0
     &           ,PU9,PV9,PC9
     &           ,PZUZ9,PZVZ9)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAINOR2


