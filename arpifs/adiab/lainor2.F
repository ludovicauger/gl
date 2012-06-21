      SUBROUTINE LAINOR2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &          ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,KCUD
     &          ,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,KANTW,KANTV,KANT0
     &          ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &          ,PDUR,PINDX,PINDY
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI,KPTX,KDLX
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PU9,PV9,PC9
     &          ,PZUZ9,PZVZ9)

#ifdef DOC
!**** *LAINOR2- semi-LAgrangian scheme:
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!     If KANT0=0:
!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.
!     If KANT0=1:
!      Once the origin point O is known, this subroutine determines
!      the anterior point A in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the anterior point
!      of the SL trajectory. This case only occurs in the two-time level
!      semi-Lagrangian scheme.


!**   Interface.
!     ----------
!        *CALL* *LAINOR(...)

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
!          KCUD    - switch for CUD interpolation at origin points,1->ON.
!          KULOUT  - Output logical unity.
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
!          KANTW   - 1/0: interpolation/no interpolation required at the
!                    anterior point for momentum equation.
!          KANTV   - 1/0: interpolation/no interpolation required at the
!                    anterior point for continuity equation.
!          KANT0   - 1/0: anterior/origin point.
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
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          KINDLAT - Help table for horizontal box search: gives the number
!                    of the latitude immediately north of the interpolation
!                    point.
!          PDLLAT  - Help table to find the normalised distance (linear weight)
!                    between the interpolation point and the latitude
!                    immediately north.
!          KRLATX  - Dimension of KINDLAT and PDLLAT.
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
!          PCUDWM  - weights for CUD-5 meridian derivatives.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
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
!          PLEV    - vertical coordinate of the interpolation point.
!          KPTX    - index for locating in array PDUR.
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
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation (additional).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      REAL PUL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PINDX(KPROMA)
      REAL PINDY(KPROMA)
      INTEGER KINDLAT(KRLATX)
      REAL PDLLAT(KRLATX)
      REAL PLSDEPI(KGLN:KGLX)
      REAL PLATI(KGLN:KGLX)
      REAL PIPI0(KGLN:KGLX)
      REAL PIPI1(KGLN:KGLX)
      REAL PIPI2(KGLN:KGLX)
      REAL PCUDWM(-3:6,2)
      REAL PCOLON(KPROMA)
      REAL PSILON(KPROMA)
      REAL PGEMU (KPROMA)
      REAL PGSQM2(KPROMA)
      REAL PGECLO(KPROMA)
      REAL PGESLO(KPROMA)
!     INPUT AND OUTPUT:
      REAL PCOSCO(KPROMA)
      REAL PSINCO(KPROMA)
      REAL PSINLA(KPROMA)
      REAL PCOPHI(KPROMA)
!     OUTPUT:
      REAL PLON(KPROMA)
      REAL PLAT(KPROMA)
      REAL PO(KPROMA)
      REAL PQ(KPROMA)
      REAL PDP9(KPROMA)
      REAL PDP0(KPROMA)
      REAL PU9 (KPROMA)
      REAL PV9 (KPROMA)
      REAL PC9 (KPROMA)
      REAL PZUZ9 (KPROMA)
      REAL PZVZ9 (KPROMA)
!     LOCAL:
      INTEGER IWISA(3)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

      IWISA(1)=3+KANT0
      IWISA(3)=0

      IXLAG(1)=KVLAG
      IXLAG(4)=KWLAG
      IWISA(2)=2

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

!           Computation of the angle <0,G> before calling LARCIN:

          PCOPHI(JROF)=2.*PCOPHI(JROF)*PCOPHI(JROF)-1.

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

      IROT=1

!  Warning: ZURL0,ZVRL0,ZUF0,ZVF0 are not
!              used in this call to LARCIN.

      CALL LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN,KFLDX
     &           ,KDLUN,KDLUX,KDGUN,KDGUX,KCUD
     &           ,KULOUT,KBUF,KSTABUF,KBUFP,IWISA,IXLAG,IROT
     &           ,KANTW,KANTV
     &           ,LDPLANE,LDQMHW,LDQMHP
     &           ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &           ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &           ,KINDLAT,PDLLAT,KRLATX
     &           ,ZURL0,ZVRL0
     &           ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &           ,PDUR,KPTX
     &           ,PLON,PLAT
     &           ,PO,PQ
     &           ,ZUF0,ZVF0
     &           ,PU9,PV9,PC9
     &           ,PZUZ9,PZVZ9)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAINOR2


