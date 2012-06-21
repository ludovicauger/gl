      SUBROUTINE LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX
     &          ,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KBUF,KSTABUF,KBUFP
     &          ,KWISA,KXLAG,KROT,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PURL0,PVRL0
     &          ,PUSL,PVSL,PCSL,PUSL2,PVSL2,PCSL2
     &          ,PLON,PLAT,PO,PQ
     &          ,PUF0,PVF0
     &          ,PUF,PVF,PCF
     &          ,PUFZ,PVFZ)

#ifdef DOC
!**** *LARCIN2 -  semi-LAgrangian scheme:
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
!         point situated at the upper left corner of the 16 points square,
!         and of the interpolation point.
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCIN2(......)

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
!                    KWISA(1)=1: interpolations for wind to find trajectory.
!                    KWISA(1)=2 (resp. 3): medium (resp. origin) point interp.
!                    KWISA(2)=2          : 2D model.
!                    KWISA(4)=0 (resp. 1): linear (resp. cubic) interpolations
!                                          to find trajectory
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NQLAG,NWLAG,NSVDLAG,NSPDLAG).
!                    Only KXLAG(1) and KXLAG(4) are used in the 2D model.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDQMH[X]- Use quasi-monotone interpolation in the horizontal
!                    for field X (Wind, eq. height).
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

!        OUTPUT:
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
!          PUFZ    - Interpolated quantity at the origin point
!                    in the U component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]
!          PVFZ    - Interpolated quantity at the origin point
!                    in the V component of momentum equation
!                    [used if L2TLFF=.T. in 2TL scheme]

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------

!        Called by LARMES2, ELARMES2 and LAINOR2.
!        Calls LARCHE, LASCAW, ELARCHE, ELASCAW,
!              LAIDDI, LAIDLI, LAIDQM.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF), by simplification of LARCIN

!     Modifications.
!     --------------
!        Original : 98/01/19
!        Modified July 1998 by K. YESSAD and C. TEMPERTON: cleaning
!               - removal of the CUD-5 interpolations.
!               - removal of the useless dummy arguments. 
!               - complete declaration of dummy arguments.
!               - correction of false comments.
!               - improvement of code readability (indentation and numbering
!                 of comments for ex.).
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
      REAL,INTENT(IN) ::  PCOSCO(KPROMA)
      REAL,INTENT(IN) ::  PSINCO(KPROMA)
      REAL,INTENT(IN) ::  PSINLA(KPROMA)
      REAL,INTENT(IN) ::  PCOPHI(KPROMA)
      REAL,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCSL2(KASLB1,KFLDN:KFLDX,KBUF)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PLON(KPROMA)
      REAL,INTENT(OUT) ::  PLAT(KPROMA)
      REAL,INTENT(OUT) ::  PO  (KPROMA)
      REAL,INTENT(OUT) ::  PQ  (KPROMA)
      REAL,INTENT(OUT) ::  PUF0(KPROMA)
      REAL,INTENT(OUT) ::  PVF0(KPROMA)
      REAL,INTENT(OUT) ::  PUF (KPROMA)
      REAL,INTENT(OUT) ::  PVF (KPROMA)
      REAL,INTENT(OUT) ::  PCF (KPROMA)
      REAL,INTENT(OUT) ::  PUFZ(KPROMA)
      REAL,INTENT(OUT) ::  PVFZ(KPROMA)

!     LOCAL:
      REAL ZDLAT(KPROMA)
      REAL ZCLA (KPROMA,1,2:4)
      REAL ZDLO (KPROMA,1,0:3)
      INTEGER IL0  (KPROMA,1,0:3)
      INTEGER ILH0 (KPROMA,1,0:3)
      REAL ZUF     (KPROMA)
      REAL ZVF     (KPROMA)
      REAL ZTF     (KPROMA)
!     * ZIL will become useless when removing sequence 2.02 in ELASCAW
      REAL ZIL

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

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!
!              Variables, the name of which ends by 'USELESS', are useless
!              in a 2D model.
!     ------------------------------------------------------------------

      IF (LDPLANE) THEN

        IF (KROT.EQ.1) THEN
          CALL ELARCHE(KPROMA,KSTART,KPROF,1,
     &     PGEMU,PGSQM2,PGECLO,PGESLO,
     &     PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
        ENDIF

        CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &   ,KDLUN,KDLUX,KDGUN,KDGUX
     &   ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &   ,PCOSCO,PSINCO,ZLEVUSELESS
     &   ,ZVETAFUSELESS,ZVETAHUSELESS,IVAUTFUSELESS,IVAUTNUSELESS
     &   ,ZVCUICOUSELESS,1,1.0
     &   ,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &   ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS
     &   ,ZHVWUSELESS,ZIL
     &   )

      ELSE

        CALL LARCHE(KPROMA,KSTART,KPROF,1
     &   ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &   ,PLOCEN,PMUCEN,PCOLON,PSILON
     &   ,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &   ,KROT,PLON,PLAT,PO,PQ)

        CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &   ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &   ,P4JP,PIS2,PLSDEPI,PLATI
     &   ,PIPI0,PIPI1,PIPI2,PLON,PLAT,ZLEVUSELESS
     &   ,ZVETAFUSELESS,ZVETAHUSELESS,IVAUTFUSELESS,IVAUTNUSELESS
     &   ,ZVCUICOUSELESS,1,1.0
     &   ,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &   ,ILEVUSELESS,ZDVERUSELESS,ZVINTWUSELESS,ZVDERWUSELESS
     &   ,ZHVWUSELESS)

      ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------

      IF (KWISA(1).EQ.1) THEN

        LLTDLX=.FALSE.
        IF (LLCUTRA) THEN
!*        * 12 points interpolations.
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PURL0,PUF0)
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PVRL0,PVF0)
        ELSE
!*        * Bilinear interpolations.
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PURL0,PUF0)
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PVRL0,PVF0)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       4.    MEDIUM POINT INTERPOLATIONS.
!              ----------------------------

      IF (KWISA(1).EQ.2.AND.IVLAG.EQ.1) THEN

        LLTDLX=.FALSE.

!*      12 points interpolations for continuity equation term.

        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &   ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &   ,PCSL,PCF)

      ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

      IF (KWISA(1).EQ.3) THEN

        LLTDLX=.FALSE.
        IF(.NOT.LDQMHW) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PUSL,PUF)
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PVSL,PVF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PUSL,PUF)
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PVSL,PVF)
        ENDIF
        IF(.NOT.LDQMHP) THEN
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PCSL,PCF)
        ELSE
          CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PCSL,PCF)
        ENDIF

        IF (IWLAG.EQ.3) THEN
!         Save PUF,PVF in case of refined treatment of
!         Coriolis term in 2TL scheme:
          PUFZ(KSTART:KPROF)=PUF(KSTART:KPROF)
          PVFZ(KSTART:KPROF)=PVF(KSTART:KPROF)
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PUSL2,ZUF)
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PVSL2,ZVF)
          DO JROF=KSTART,KPROF
            PUF(JROF)=PUF(JROF)+ZUF(JROF)
            PVF(JROF)=PVF(JROF)+ZVF(JROF)
          ENDDO
        ENDIF

        IF (IVLAG.EQ.3) THEN
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PCSL2,ZTF)
          DO JROF=KSTART,KPROF
            PCF(JROF)=PCF(JROF)+ZTF(JROF)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LARCIN2


