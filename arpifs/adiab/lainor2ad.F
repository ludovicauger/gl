      SUBROUTINE LAINOR2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &          ,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05
     &          ,PINDX,PINDY
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PU9,PV9,PC9
     &          ,PLON5,PLAT5
     &          ,PO5,PQ5
     &          ,PU95,PV95,PC95
     &          ,PZUZ9,PZVZ9)

#ifdef DOC
!**** *LAINOR2AD- semi-LAgrangian scheme:   (adjoint version)
!                 INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.


!**   Interface.
!     ----------
!        *CALL* *LAINOR2AD(...)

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
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG  -  Switch for different discretizations of momentum
!                    equations.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
! -------------------------- trajectory variables ---------------------------
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL95   - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUL05   - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL05   - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PCL05   - Second quantity to interpolate at the origin point
!                    in the continuity equation (if NVLAG=3).
! ---------------------------------------------------------------------------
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
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the
!                    pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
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
!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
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
! -------------------------- trajectory variables ---------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!        OUTPUT:
! -------------------------- trajectory variables ---------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PU95    - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV95    - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PC95    - Interpolated quantity at the origin point for the
!                    continuity equation.
! ---------------------------------------------------------------------------
!          PZUZ9   - Interpolated quantity at the origin point for the
! (not used          U-component of the wind equation (additional).
! for now) PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls LARCIN2AD.
!        Is called by LADINEAD (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/06/15
!        Modified 98-12-15 by C.Temperton: Cleaning, following LAINOR2.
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
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDQMHW
      LOGICAL,INTENT(IN) ::  LDQMHP
      REAL,INTENT(IN) :: PLON(KPROMA)
      REAL,INTENT(IN) :: PLAT(KPROMA)
      REAL,INTENT(IN) :: PO(KPROMA)
      REAL,INTENT(IN) :: PQ(KPROMA)
      REAL,INTENT(IN) :: PU9 (KPROMA)
      REAL,INTENT(IN) :: PV9 (KPROMA)
      REAL,INTENT(IN) :: PC9 (KPROMA)
      REAL,INTENT(IN) :: PUL95 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PVL95 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PCL95 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PUL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PVL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PCL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) :: PINDX(KPROMA)
      REAL,INTENT(IN) :: PINDY(KPROMA)
      REAL,INTENT(IN) :: PLSDEPI(KGLN:KGLX)
      REAL,INTENT(IN) :: PLATI(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI0(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI1(KGLN:KGLX)
      REAL,INTENT(IN) :: PIPI2(KGLN:KGLX)
      REAL,INTENT(IN) :: PCOLON(KPROMA)
      REAL,INTENT(IN) :: PSILON(KPROMA)
      REAL,INTENT(IN) :: PGEMU (KPROMA)
      REAL,INTENT(IN) :: PGSQM2(KPROMA)
      REAL,INTENT(IN) :: PGECLO(KPROMA)
      REAL,INTENT(IN) :: PGESLO(KPROMA)

!     INPUT AND OUTPUT:
      REAL,INTENT(INOUT) :: PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PCOSCO(KPROMA)
      REAL,INTENT(INOUT) :: PSINCO(KPROMA)
      REAL,INTENT(INOUT) :: PSINLA(KPROMA)
      REAL,INTENT(INOUT) :: PCOPHI(KPROMA)
      REAL,INTENT(INOUT) :: PCOSCO5(KPROMA)
      REAL,INTENT(INOUT) :: PSINCO5(KPROMA)
      REAL,INTENT(INOUT) :: PSINLA5(KPROMA)
      REAL,INTENT(INOUT) :: PCOPHI5(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) :: PLON5(KPROMA)
      REAL,INTENT(OUT) :: PLAT5(KPROMA)
      REAL,INTENT(OUT) :: PO5(KPROMA)
      REAL,INTENT(OUT) :: PQ5(KPROMA)
      REAL,INTENT(OUT) :: PU95 (KPROMA)
      REAL,INTENT(OUT) :: PV95 (KPROMA)
      REAL,INTENT(OUT) :: PC95 (KPROMA)
      REAL,INTENT(OUT) :: PZUZ9 (KPROMA)
      REAL,INTENT(OUT) :: PZVZ9 (KPROMA)

!     LOCAL:
      INTEGER IWISA(4)
      INTEGER IXLAG(6)
      REAL ZCOPHI5(KPROMA)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IWISA(1)=3
      IWISA(2)=2
      IWISA(3)=0
      IWISA(4)=0

      IXLAG(1)=KVLAG
      IXLAG(4)=KWLAG

      IF(LDPLANE) THEN    !! AD not done !!

        DO JROF=KSTART,KPROF

!           computations on horizontal plans.

          PSINCO(JROF)=2.*PSINCO(JROF)-PINDY(JROF)
          PCOSCO(JROF)=2.*PCOSCO(JROF)-PINDX(JROF)
        ENDDO

      ELSE

        DO JROF=KSTART,KPROF

!           computations on horizontal plans (TRAJECTORY).

          PSINLA5(JROF)=2.*PCOPHI5(JROF)*PSINLA5(JROF)-PGEMU (JROF)
          PSINCO5(JROF)=2.*PCOPHI5(JROF)*PSINCO5(JROF)
          PCOSCO5(JROF)=2.*PCOPHI5(JROF)*PCOSCO5(JROF)-PGSQM2(JROF)

!           Computation of the angle <0,G> before calling LARCIN:

          ZCOPHI5(JROF)=PCOPHI5(JROF)
          PCOPHI5(JROF)=2.*PCOPHI5(JROF)*PCOPHI5(JROF)-1.

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

      IROT=1

!  Warning: ZURL0,ZVRL0,ZUF0,ZVF0,ZURL05,ZVRL05,ZUF05,ZVF05 are not
!              used in this call to LARCIN2AD.

      CALL LARCIN2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN,KFLDX
     &           ,KDLUN,KDLUX,KDGUN,KDGUX
     &           ,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT
     &           ,LDPLANE,LDQMHW,LDQMHP
     &           ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &           ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &           ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &           ,ZURL0,ZVRL0
     &           ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &           ,ZURL05,ZVRL05
     &           ,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05
     &           ,PLON,PLAT
     &           ,PO,PQ
     &           ,ZUF0,ZVF0
     &           ,PU9,PV9,PC9
     &           ,PLON5,PLAT5
     &           ,PO5,PQ5
     &           ,ZUF05,ZVF05
     &           ,PU95,PV95,PC95
     &           ,PZUZ9,PZVZ9)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IF(LDPLANE) THEN    !! AD not done !!

        DO JROF=KSTART,KPROF

!           computations on horizontal plans.

          PSINCO(JROF)=2.*PSINCO(JROF)-PINDY(JROF)
          PCOSCO(JROF)=2.*PCOSCO(JROF)-PINDX(JROF)
        ENDDO

      ELSE

        DO JROF=KSTART,KPROF   !!  (ADJOINT loop)

!           Computation of the angle <0,G> after calling LARCIN2AD:

          PCOPHI(JROF)=4.*PCOPHI(JROF)*ZCOPHI5(JROF)

!           computations on horizontal plans.

          PCOPHI(JROF)=PCOPHI(JROF)+2.0*PCOSCO5(JROF)*PCOSCO(JROF)
          PCOSCO(JROF)=2.0*ZCOPHI5(JROF)*PCOSCO(JROF)
          PCOPHI(JROF)=PCOPHI(JROF)+2.0*PSINCO5(JROF)*PSINCO(JROF)
          PSINCO(JROF)=2.0*ZCOPHI5(JROF)*PSINCO(JROF)
          PCOPHI(JROF)=PCOPHI(JROF)+2.0*PSINLA5(JROF)*PSINLA(JROF)
          PSINLA(JROF)=2.0*ZCOPHI5(JROF)*PSINLA(JROF)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAINOR2AD


