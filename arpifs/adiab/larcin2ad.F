      SUBROUTINE LARCIN2AD(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX
     &          ,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KBUF,KSTABUF,KBUFP
     &          ,KWISA,KXLAG,KROT,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &          ,PURL0,PVRL0
     &          ,PUSL,PVSL,PCSL,PUSL2,PVSL2,PCSL2
     &          ,PURL05,PVRL05
     &          ,PUSL5,PVSL5,PCSL5,PUSL25,PVSL25,PCSL25
     &          ,PLON,PLAT
     &          ,PO,PQ
     &          ,PUF0,PVF0
     &          ,PUF,PVF,PCF
     &          ,PLON5,PLAT5
     &          ,PO5,PQ5
     &          ,PUF05,PVF05
     &          ,PUF5,PVF5,PCF5
     &          ,PUFZ,PVFZ)

#ifdef DOC
!**** *LARCIN2AD -semi-LAgrangian scheme:   (adjoint version)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations (2-d model).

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
!        *CALL* *LARCIN2AD(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1
!          KPROMA  - horizontal dimension.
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
!          KWISA   - array containing switches.
!                    KWISA(1)=1: medium point interpolations for wind
!                                to find trajectory.
!                    KWISA(1)=2 (resp. 3, 4): medium (resp. origin, anterior)
!                                point interp.
!                    KWISA(2)=2          : 2D model.
!                    KWISA(4)=0 (resp. 1): linear (resp. cubic) interpolations
!                                          to find trajectory [N.B. KWISA(4)=1
!                                          only valid for 2D model]
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NQLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDQMHX  - Use quasi-monotone interpolation in the horizontal
!                    for field X.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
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
!          PUF0    - Interpolated U-wind at the medium point.
!          PVF0    - Interpolated V-wind at the medium point.
!          PUF     - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF     - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PCF     - Interpolated quantity at the origin or medium point
!                    in the continuity equation.
! ------------------------ trajectory variables ---------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
! -------------------------------------------------------------------------
! ------------------------ trajectory variables ---------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PUSL5   - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL5   - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PCSL5   - Quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PUSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL25  - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL25  - Second quantity to interpolate at the origin point
!                    (if NVLAG=3) in the continuity equation.
! -------------------------------------------------------------------------

!        OUTPUT:
! ------------------------ trajectory variables ---------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF05   - Interpolated U-wind at the medium point.
!          PVF05   - Interpolated V-wind at the medium point.
!          PUF5    - Interpolated quantity at the origin or medium point
!                    in the U-component of the wind equation.
!          PVF5    - Interpolated quantity at the origin or medium point
!                    in the V-component of the wind equation.
!          PCF5    - Interpolated quantity at the origin or medium point
!                    in the continuity equation.
! -------------------------------------------------------------------------
!          PUFZ    - Interpolated quantity at the origin point
! (not               in the U component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]
!  used)   PVFZ    - Interpolated quantity at the origin point
!                    in the V component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]
! -------------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PUSL    - Quantity to interpolate at the origin or medium point
!                    in the U-component of the wind equation.
!          PVSL    - Quantity to interpolate at the origin or medium point
!                    in the V-component of the wind equation.
!          PCSL    - Quantity to interpolate at the origin or medium point
!                    in the continuity equation.
!          PUSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the U-component of the wind equation.
!          PVSL2   - Second quantity to interpolate at the origin point
!                    (if NWLAG=3) in the V-component of the wind equation.
!          PCSL2   - Second quantity to interpolate at the origin point
!                    (if NVLAG=3) in the continuity equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARMESAD, (ELARMESAD) and LAINORAD.
!        Calls LARCHEAD, (ELARCHEAD), LASCAWAD, (ELASCAWAD),
!              LAIDDITLAD, LAIDLITLAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/10/20
!        Modified 98-12-23 by C.Temperton: Cleaning, following LARCIN2.
!        Modified 99-01-06 by C.Temperton: NVLAG=1 option added.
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
      INTEGER,INTENT(IN) ::  KWISA(4)
      INTEGER,INTENT(IN) ::  KXLAG(6)
      INTEGER,INTENT(IN) ::  KROT
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDQMHW
      LOGICAL,INTENT(IN) ::  LDQMHP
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
      REAL,INTENT(IN) ::  PCOSCO5(KPROMA)
      REAL,INTENT(IN) ::  PSINCO5(KPROMA)
      REAL,INTENT(IN) ::  PSINLA5(KPROMA)
      REAL,INTENT(IN) ::  PCOPHI5(KPROMA)
      REAL,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUSL5 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVSL5 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCSL5 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUSL25(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVSL25(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCSL25(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUF(KPROMA)
      REAL,INTENT(IN) ::  PVF(KPROMA)
      REAL,INTENT(IN) ::  PCF(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) :: PUFZ(KPROMA)
      REAL,INTENT(OUT) :: PVFZ(KPROMA)
      REAL,INTENT(OUT) :: PLON5(KPROMA)
      REAL,INTENT(OUT) :: PLAT5(KPROMA)
      REAL,INTENT(OUT) :: PO5  (KPROMA)
      REAL,INTENT(OUT) :: PQ5  (KPROMA)
      REAL,INTENT(OUT) :: PUF05(KPROMA)
      REAL,INTENT(OUT) :: PVF05(KPROMA)
      REAL,INTENT(OUT) :: PUF5 (KPROMA)
      REAL,INTENT(OUT) :: PVF5 (KPROMA)
      REAL,INTENT(OUT) :: PCF5 (KPROMA)

!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) :: PCOSCO(KPROMA)
      REAL,INTENT(INOUT) :: PSINCO(KPROMA)
      REAL,INTENT(INOUT) :: PSINLA(KPROMA)
      REAL,INTENT(INOUT) :: PCOPHI(KPROMA)
      REAL,INTENT(INOUT) :: PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PUSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PVSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PCSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) :: PCSL2(KASLB1,KFLDN:KFLDX,KBUF)

!     LOCAL:
      REAL ZDLAT(KPROMA)
      REAL ZCLA (KPROMA,1,2:4)
      REAL ZDLO (KPROMA,1,0:3)
      REAL ZDLAT5(KPROMA)
      REAL ZCLA5 (KPROMA,1,2:4)
      REAL ZDLO5 (KPROMA,1,0:3)
      INTEGER IL0  (KPROMA,1,0:3)
      INTEGER ILH0 (KPROMA,1,0:3)
      REAL ZUF     (KPROMA)
      REAL ZVF     (KPROMA)
      REAL ZTF     (KPROMA)
      REAL ZUF5    (KPROMA)
      REAL ZVF5    (KPROMA)
      REAL ZTF5    (KPROMA)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IHOR=0

!     * I[X]LAG:
      IVLAG=KXLAG(1)
      IWLAG=KXLAG(4)

!     * Cubic interpolations required for trajectory or not.
      IF (KWISA(4).EQ.1) THEN
        LLCUTRA=.TRUE.
      ELSE
        LLCUTRA=.FALSE.
      ENDIF

!     * Input variable IWIS for LASCAW.
      IF (KWISA(1).EQ.1) THEN
!       * trajectory research.
        IF (LLCUTRA) THEN
          IWIS=203
        ELSE
          IWIS=201
        ENDIF
      ELSEIF (KWISA(1).EQ.2) THEN
!       * medium point interpolations.
        IWIS=203
      ELSEIF (KWISA(1).EQ.3) THEN
!       * origin point interpolations.
        IWIS=203
      ELSE
        IWIS=-999
        CALL ABOR1('LARCIN2: WRONG VALUE FOR IWIS')
      ENDIF

!     ZERO LOCAL ARRAYS:
      ZDLAT(1:KPROMA)=0.0
      ZCLA(1:KPROMA,1,2:4)=0.0
      ZDLO(1:KPROMA,1,0:3)=0.0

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
!
!              Variables, the name of which ends by 'USELESS', are useless
!              in a 2D model.
!     ------------------------------------------------------------------

      IF (LDPLANE) THEN          

        IF (KROT.EQ.1) THEN
          CALL ELARCHE(KPROMA,KSTART,KPROF,1,
     &     PGEMU,PGSQM2,PGECLO,PGESLO,
     &     PCOSCO5,PSINCO5,PO5,PQ5,PLON5,PLAT5)
        ENDIF

        CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &     ,PCOSCO5,PSINCO5,ZLEVUSELESS
     &     ,ZVETAFUSELESS,ZVETAHUSELESS,IVAUTFUSELESS
     &     ,IVAUTNUSELESS,ZVCUICOUSELESS,1,1.0
     &     ,ZDLAT5,ZCLA5(1,1,2),ZDLO5(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS
     &     ,ZHVWUSELESS)

      ELSE

        CALL LARCHE(KPROMA,KSTART,KPROF,1
     &   ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &   ,PLOCEN,PMUCEN,PCOLON,PSILON
     &   ,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &   ,KROT,PLON5,PLAT5,PO5,PQ5)

        CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &     ,P4JP,PIS2,PLSDEPI,PLATI
     &     ,PIPI0,PIPI1,PIPI2,PLON5,PLAT5
     &     ,ZLEVUSELESS,ZVETAFUSELESS,ZVETAHUSELESS
     &     ,IVAUTFUSELESS,IVAUTNUSELESS,ZVCUICOUSELESS,1,1.0
     &     ,ZDLAT5,ZCLA5(1,1,2),ZDLO5(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS
     &     ,ZVDERWUSELESS,ZHVWUSELESS)

      ENDIF

!     ------------------------------------------------------------------

!*       3.    MEDIUM POINT INTERPOLATIONS OF WIND
!              FOR COMPUTATION OF MEDIUM POINT.
!              -----------------------------------

      IF (KWISA(1).EQ.1) THEN

!*        3.2  2D SHALLOW WATER MODEL.

        IF (KWISA(4).EQ.1) THEN

!*        3.21 12 points interpolations.
          CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &     ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &     ,PURL0,PURL05,PUF0,PUF05)
          CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &     ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &     ,PVRL0,PVRL05,PVF0,PVF05)
        ELSE

!*        3.22 Linear interpolations.
          CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)
     &     ,IL0(1,1,1),PURL0,PURL05,PUF0,PUF05)
          CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)
     &     ,IL0(1,1,1),PVRL0,PVRL05,PVF0,PVF05)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       5.    MEDIUM POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.2.AND.IVLAG.EQ.1) THEN 

!*       5.01  12 points interpolations for semi lagrangian terms
!              in continuity equation (NVLAG=1).
!              (2D shallow water model).

        CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &      ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &      ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &      ,PCSL,PCSL5,PCF,PCF5)

      ENDIF

!     ------------------------------------------------------------------

!*       7.    ORIGIN POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.3) THEN

!*       7.01 Interpolations for semi lagrangian terms
!              (2D shallow water model).

        IF (LDQMHW.OR.LDQMHP) THEN
          CALL ABOR1('LARCIN2AD: QUASI-MONOTONE OPTIONS NOT ALLOWED')
        ENDIF

        IF (IWLAG.EQ.3) THEN
          DO JROF=KSTART,KPROF
            ZUF(JROF)=PUF(JROF)
            ZVF(JROF)=PVF(JROF)
          ENDDO
          CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)
     &     ,IL0(1,1,1),PUSL2,PUSL25,ZUF,ZUF5)
          CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)
     &     ,IL0(1,1,1),PVSL2,PVSL25,ZVF,ZVF5)
! (AD of this loop not done)
!           Save PUF,PVF in case of refined treatment of
!           Coriolis term in 2TL scheme:
!         DO JROF=KSTART,KPROF
!           PUFZ(JROF)=PUF(JROF)
!           PVFZ(JROF)=PVF(JROF)
!         ENDDO
        ENDIF

        IF (IVLAG.EQ.3) THEN
          DO JROF=KSTART,KPROF
            ZTF(JROF)=PCF(JROF)
          ENDDO
          CALL LAIDLITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),ZDLAT5,ZDLO5(1,1,1)
     &     ,IL0(1,1,1),PCSL2,PCSL25,ZTF,ZTF5)
        ENDIF

        CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &        ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &        ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &        ,PUSL,PUSL5,PUF,PUF5)
        CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &        ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &        ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &        ,PVSL,PVSL5,PVF,PVF5)
        CALL LAIDDITLAD(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &        ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO
     &        ,ZDLAT5,ZCLA5,ZDLO5,IL0(1,1,0)
     &        ,PCSL,PCSL5,PCF,PCF5)
!  for completeness!   (not really necessary)
        DO JROF=KSTART,KPROF
          PUF5(JROF)=PUF5(JROF)+ZUF5(JROF)
          PVF5(JROF)=PVF5(JROF)+ZVF5(JROF)
          PCF5(JROF)=PCF5(JROF)+ZTF5(JROF)
        ENDDO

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

      IF (LDPLANE) THEN                  !! AD not done yet !!

        IF (KROT.EQ.1) THEN
          CALL ELARCHE(KPROMA,KSTART,KPROF,1,
     &     PGEMU,PGSQM2,PGECLO,PGESLO,
     &     PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
        ENDIF

        CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR
     &     ,PCOSCO,PSINCO,ZLEVUSELESS,ZVETAFUSELESS
     &     ,ZVETAHUSELESS,IVAUTFUSELESS,IVAUTNUSELESS
     &     ,ZVCUICOUSELESS,1,1.0
     &     ,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS
     &     ,ZHVWUSELESS)

      ELSE

        CALL LASCAWAD(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &     ,P4JP,PIS2,PLSDEPI,PLATI
     &     ,PIPI0,PIPI1,PIPI2,PLON,PLAT,ZLEV,PLON5,PLAT5
     &     ,ZLEV5USELESS,ZVETAFUSELESS,ZVETAHUSELESS
     &     ,IVAUTFUSELESS,IVAUTNUSELESS,ZVCUICOUSELESS,1,1.0
     &     ,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS
     &     ,ZDLAT5,ZCLA5,ZDLO5,ZDVER5USELESS,ZVINTW5USELESS
     &     ,ZVDERWUSELESS,ZHVWUSELESS)

        CALL LARCHEAD(KPROMA,KSTART,KPROF,1
     &   ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &   ,PLOCEN,PMUCEN,PCOLON,PSILON
     &   ,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &   ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
     &   ,KROT,PLON,PLAT,PO,PQ
     &   ,PLON5,PLAT5,PO5,PQ5)

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LARCIN2AD


