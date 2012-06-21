      SUBROUTINE LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX
     &          ,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KCUD,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KWISA,KXLAG,KROT,KANTW,KANTV,LDPLANE
     &          ,LDQMHW,LDQMHP
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,PURL0,PVRL0
     &          ,PUSL,PVSL,PCSL,PUSL2,PVSL2,PCSL2
     &          ,PDUR,KPTX
     &          ,PLON,PLAT
     &          ,PO,PQ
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
!         point situated at the upper left corner of the 16 points
!         square (more points if CUD-5 interpolation),
!         and of the interpolation point.
!       - interpolations.

!**   Interface.
!     ----------
!        *CALL* *LARCIN(......)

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
!          KCUD    - switch for CUD interpolation at origin pointS, 1->ON.
!          KULOUT  - Output logical unity.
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
!          KANTW   - 1/0: interpolation/no interpolation required at the
!                    anterior point for momentum equation.
!          KANTV   - 1/0: interpolation/no interpolation required at the
!                    anterior point for continuity equation.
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
!          PCUDWM  - weights for CUD-5 meridian derivatives.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          KINDLAT - Help table for horizontal box search: gives the number
!                    of the latitude immediately north of the interpolation
!                    point.
!          PDLLAT  - Help table to find the normalised distance (linear weight)
!                    between the interpolation point and the latitude
!                    immediately north.
!          KRLATX  - Dimension of KINDLAT and PDLLAT.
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
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.

!        INPUT/OUTPUT:
!          KPTX    - index for locating in array PDUR.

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
!        See documentation

!     Externals.
!     ----------

!        Called by LARMES, ELARMES and LAINOR.
!        Calls LARCHE, LASCAW, ELASCAW,
!              LAIDDI, LACUDW, ELACUDW, LAICDD, ELARCHE,
!              LAIDQM.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF), by simplification of LARCIN

!     Modifications.
!     --------------
!        Original : 98/01/19
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      INTEGER KWISA(4)
      INTEGER KXLAG(6)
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
      REAL PCOSCO(KPROMA)
      REAL PSINCO(KPROMA)
      REAL PSINLA(KPROMA)
      REAL PCOPHI(KPROMA)
      INTEGER KINDLAT(KRLATX)
      REAL PDLLAT(KRLATX)
      REAL PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCSL (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCSL2(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR  (KASLB1,KFLDN:KFLDX,KBUF)
!     OUTPUT:
      REAL PLON(KPROMA)
      REAL PLAT(KPROMA)
      REAL PO  (KPROMA)
      REAL PQ  (KPROMA)
      REAL PUF0(KPROMA)
      REAL PVF0(KPROMA)
      REAL PUF (KPROMA)
      REAL PVF (KPROMA)
      REAL PCF (KPROMA)
      REAL PUFZ(KPROMA)
      REAL PVFZ(KPROMA)
!     LOCAL:
      REAL ZDLAT(KPROMA)
      REAL ZCLA (KPROMA,1,2-KCUD:4)
      REAL ZDLO (KPROMA,1,-3*KCUD:3+3*KCUD)
      REAL ZDX1 (KCUD*KPROMA,1,-1:3)
      REAL ZDX2 (KCUD*KPROMA,1,-1:3)
      REAL ZDX3 (KCUD*KPROMA,1,-1:3)
      REAL ZDX4 (KCUD*KPROMA,1,-1:3)
      INTEGER IL0  (KPROMA,1,-3*KCUD:3+3*KCUD)
      INTEGER ILH0 (KPROMA,1,-3*KCUD:3+3*KCUD)
      INTEGER ILEV (KPROMA)
      REAL ZDVER   (KPROMA)
      REAL ZVINTW  (KPROMA,1,2:4)
      REAL ZIL     (KPROMA,1,4)
      REAL ZUF     (KPROMA)
      REAL ZVF     (KPROMA)
      REAL ZTF     (KPROMA)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IHOR=0

      IVLAG=KXLAG(1)
      IWLAG=KXLAG(4)

      IF (KCUD.EQ.1.AND.KWISA(1).EQ.3) THEN
        INCUD=1
      ELSEIF (KCUD.EQ.1.AND.KWISA(1).EQ.4) THEN
        IF (IWLAG.EQ.3.AND.IVLAG.EQ.3) THEN
          INCUD=0
        ELSE
          INCUD=1
        ENDIF
      ELSE
        INCUD=0
      ENDIF

      IF (KWISA(1).EQ.0) THEN
        IWIS=201
      ELSEIF (KWISA(1).EQ.-1) THEN
        IWIS=202
      ELSEIF (KWISA(1).EQ.1.OR.KWISA(1).EQ.2.OR.KWISA(1).EQ.3) THEN
        IWIS=203
      ELSE
        IWIS=-999
        WRITE (KULOUT,*) 'LARCIN: WRONG VALUE FOR IWIS.'
        CALL ABOR1('LARCIN: ABOR1 CALLED')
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

        IF (KROT.EQ.1) THEN
          CALL ELARCHE(KPROMA,KSTART,KPROF,1,
     &     PGEMU,PGSQM2,PGECLO,PGESLO,
     &     PCOSCO,PSINCO,PO,PQ,PLON,PLAT)
        ENDIF

        IF (INCUD.EQ.0) THEN
          CALL ELASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &     ,PCOSCO,PSINCO,ZLEV
     &     ,ZVETAF,ZVETAH,IVAUTF,IVAUTN,ZVCUICO,1,1.0
     &     ,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW,ZIL
     &     )
        ELSE
          CALL ELACUDW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR
     &     ,PCOSCO,PSINCO,ZLEV
     &     ,ZVETAF,IVAUTF,IVAUTN,ZVCUICO,1,1.0
     &     ,ZDLAT,ZCLA
     &     ,ZDLO,ZDX1,ZDX2,ZDX3,ZDX4
     &     ,IL0,ILH0,ILEV,ZDVER,ZVINTW)
        ENDIF

      ELSE

        CALL LARCHE(KPROMA,KSTART,KPROF,1
     &   ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
     &   ,PLOCEN,PMUCEN,PCOLON,PSILON
     &   ,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &   ,KROT,PLON,PLAT,PO,PQ)

        IF (INCUD.EQ.0) THEN
          CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR,0
     &     ,P4JP,PIS2,PLSDEPI,PLATI
     &     ,PIPI0,PIPI1,PIPI2,PLON,PLAT,ZLEV
     &     ,ZVETAF,ZVETAH,IVAUTF,IVAUTN,ZVCUICO,1,1.0
     &     ,ZDLAT,ZCLA(1,1,2),ZDLO(1,1,0),IL0(1,1,0),ILH0(1,1,0)
     &     ,ILEV,ZDVER,ZVINTW,ZVDERW,ZHVW,ZIL)
        ELSE
          CALL LACUDW(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX
     &     ,KFLDN,KFLDX,KSTABUF,KBUFP,IWIS,IHOR
     &     ,P4JP,PI,PIS2,PLSDEPI,PLATI
     &     ,PLON,PLAT,ZLEV
     &     ,ZVETAF,IVAUTF,IVAUTN,ZVCUICO,1,1.0
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,ZDLAT,ZCLA
     &     ,ZDLO,ZDX1,ZDX2,ZDX3,ZDX4
     &     ,IL0,ILH0,ILEV,ZDVER,ZVINTW)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3.    MEDIUM POINT INTERPOLATIONS OF WIND
!              FOR COMPUTATION OF MEDIUM POINT.
!              -----------------------------------

      IF (KWISA(1).EQ.1) THEN

!*        3.2  2D SHALLOW WATER MODEL.

        LLTDLX=.FALSE.
        IF (KWISA(4).EQ.1) THEN

!*        3.21 12 points interpolations.
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PURL0,PUF0)
          CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &     ,PVRL0,PVF0)
        ELSE

!*        3.22 Linear interpolations.
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PURL0,PUF0)
          CALL LAIDLI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &     ,KFLDX,KBUF,ZDLAT,ZDLO(1,1,1),IL0(1,1,1)
     &     ,PVRL0,PVF0)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       5.    MEDIUM POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.2.AND.IVLAG.EQ.1) THEN

        LLTDLX=.FALSE.

!*       5.01  12 points interpolations for semi lagrangian terms
!              in continuity equation (NVLAG=1).
!              (2D shallow water model).

        CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &   ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &   ,PCSL,PCF)

      ENDIF

!     ------------------------------------------------------------------

!*       7.    ORIGIN POINT INTERPOLATIONS. 2D MODEL.
!              --------------------------------------

      IF (KWISA(1).EQ.3) THEN

        IF (KCUD.EQ.1) THEN

!           Initialisation of indices for array PDUR.

          ILVP2=1
          IPTX=KFLDN
          IDU=IPTX
          IPTX=IPTX+ILVP2
          IDV=IPTX
          IPTX=IPTX+ILVP2
          IDC=IPTX
          IPTX=IPTX+ILVP2

        ENDIF

!*       7.01 Interpolations for semi lagrangian terms
!              (2D shallow water model).

        LLTDLX=.FALSE.
        IF (KCUD.EQ.1) THEN
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,1
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PUSL,PDUR(1,IDU,1),PUF)
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,1
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PVSL,PDUR(1,IDV,1),PVF)
          CALL LAICDD(KASLB1,KPROMA,KSTART,KPROF,1
     &     ,KFLDN,KFLDX,KBUF,ZDLAT,ZDLO
     &     ,ZDX1,ZDX2,ZDX3,ZDX4,ZCLA,IL0,LLTDLX,KDLX,PCUDWM
     &     ,PCSL,PDUR(1,IDC,1),PCF)
        ELSE
          IF(.NOT.LDQMHW) THEN
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PUSL,PUF)
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PVSL,PVF)
          ELSE
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PUSL,PUF)
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PVSL,PVF)
          ENDIF
          IF(.NOT.LDQMHP) THEN
            CALL LAIDDI(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PCSL,PCF)
          ELSE
            CALL LAIDQM(KASLB1,KPROMA,KSTART,KPROF,1,KFLDN
     &       ,KFLDX,KBUF,ZDLAT,ZCLA,ZDLO,IL0(1,1,0),LLTDLX,KDLX
     &       ,PCSL,PCF)
          ENDIF
        ENDIF

        IF (IWLAG.EQ.3) THEN
!           Save PUF,PVF in case of refined treatment of
!           Coriolis term in 2TL scheme:
          DO JROF=KSTART,KPROF
            PUFZ(JROF)=PUF(JROF)
            PVFZ(JROF)=PVF(JROF)
          ENDDO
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

!*       9.    ANTERIOR POINT INTERPOLATIONS. 2D MODEL.
!              ----------------------------------------

!C    For two time level scheme if interpolations of t-dt values are needed.
!C    To be coded later.

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LARCIN2


