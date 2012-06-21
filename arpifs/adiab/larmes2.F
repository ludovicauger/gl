      SUBROUTINE LARMES2(KASLB1,KPROMA,KSTART,KPROF,KGLN
     &          ,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG
     &          ,KITER,PVMAX1,PVMAX2,LDPLANE,LDSETTLS,LDCUTRA,LDELTRA
     &          ,PURL0,PVRL0,PURL,PVRL,PCL0
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PDTSA,PDTS62,PDTS22,PDT
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PNORDL,PNORDM
     &          ,PLON,PLAT
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PR,PS,PC0)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *LARMES2 - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere (2-d model)

!     Purpose.
!     --------

!     The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMES2(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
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
!          KULOUT  - output logical unit.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for discretization of continuity equation.
!          KWLAG   - Switch for discretization of momentum equation.
!          KITER   - Number of iterations for computing the medium point.
!          PVMAX1  - For a wind above this value, print of a warning.
!          PVMAX2  - For a wind above this value, CALL ABOR1.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDCUTRA - .T./.F.: Cubic/Bilinear interpolation for wind quantities
!                    in the iterative algorithm of trajectory research.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PCL0    - Quantity to interpolate at the medium point in the
!                    continuity equation.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PC0     - Interpolated quantity at the medium point for the
!                    continuity equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls  LARCIN2.
!        Is called by LADINE (2D shallow water model).

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF), by simplification of LARMES

!     Modifications.
!     --------------
!     Original : 98/01/19
!     Modifications:
!     Modified 98-03-04 by C. Temperton: remove redundant ILOC function
!     Modified July 1998 by K. YESSAD and C. TEMPERTON: cleaning
!          - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!          - removal of the CUD-5 interpolations.
!          - removal of useless dummy arguments.
!          - complete declaration of dummy arguments.
!          - correction of false comments.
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
      INTEGER,INTENT(IN) ::  KULOUT
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KITER
      REAL,INTENT(IN) ::  PVMAX1
      REAL,INTENT(IN) ::  PVMAX2
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDSETTLS
      LOGICAL,INTENT(IN) ::  LDCUTRA
      LOGICAL,INTENT(IN) ::  LDELTRA
      REAL,INTENT(IN) ::  PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PURL(KPROMA)
      REAL,INTENT(IN) ::  PVRL(KPROMA)
      REAL,INTENT(IN) ::  PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      INTEGER,INTENT(IN) ::  KSTTYP
      REAL,INTENT(IN) ::  PDSTRET
      REAL,INTENT(IN) ::  PC2M1
      REAL,INTENT(IN) ::  PC2P1
      REAL,INTENT(IN) ::  P4JP
      REAL,INTENT(IN) ::  PI
      REAL,INTENT(IN) ::  PDEPI
      REAL,INTENT(IN) ::  PIS2
      REAL,INTENT(IN) ::  PDTSA
      REAL,INTENT(IN) ::  PDTS62
      REAL,INTENT(IN) ::  PDTS22
      REAL,INTENT(IN) ::  PDT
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
      REAL,INTENT(IN) ::  PNORDL(KPROMA)
      REAL,INTENT(IN) ::  PNORDM(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PLON(KPROMA)
      REAL,INTENT(OUT) ::  PLAT(KPROMA)
      REAL,INTENT(OUT) ::  PCOSCO(KPROMA)
      REAL,INTENT(OUT) ::  PSINCO(KPROMA)
      REAL,INTENT(OUT) ::  PSINLA(KPROMA)
      REAL,INTENT(OUT) ::  PCOPHI(KPROMA)
      REAL,INTENT(OUT) ::  PR (KPROMA)
      REAL,INTENT(OUT) ::  PS (KPROMA)
      REAL,INTENT(OUT) ::  PC0 (KPROMA)

!     LOCAL:
      REAL ZUF(KPROMA)
      REAL ZVF(KPROMA)
      INTEGER IWISA(4)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

      ZNOR=0.
      ZEW=0.
      ZVMAX1=PVMAX1*PVMAX1
      ZVMAX2=PVMAX2*PVMAX2

      DO JROF=KSTART,KPROF
        ZNOR=MAX(PVRL(JROF)*PVRL(JROF),ZNOR)
        ZEW =MAX(PURL(JROF)*PURL(JROF),ZEW )
      ENDDO

      IF (ZNOR.GT.ZVMAX1) THEN
        WRITE(KULOUT,*) ' MAX V WIND=',SQRT(ZNOR)
      ENDIF
      IF (LMESSP.AND.ZEW.GT.ZVMAX1) THEN
        WRITE(KULOUT,*) ' MAX U WIND=',SQRT(ZEW)
      ENDIF
      IF (ZNOR.GT.ZVMAX2) THEN
        ZNOR=0.0
        DO JROF=KSTART,KPROF
          ZNORX=PVRL(JROF)*PVRL(JROF)
          ZNOR=MAX(ZNORX,ZNOR)
          IF(ZNOR.EQ.ZNORX) THEN
            IROFEXP=JROF
          ENDIF
        ENDDO
        WRITE(KULOUT,*) ' V WIND TOO STRONG, EXPLOSION.'
        WRITE(KULOUT,*) ' POINT= ',IROFEXP
        WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
        WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
        CALL ABOR1(' !!!V WIND TOO STRONG, EXPLOSION!!!')
      ENDIF
      IF (LMESSP.AND.ZEW.GT.ZVMAX2) THEN
        ZEW=0.0
        DO JROF=KSTART,KPROF
          ZEWX=PVRL(JROF)*PVRL(JROF)
          ZEW=MAX(ZEWX,ZEW)
          IF(ZEW.EQ.ZEWX) THEN
            IROFEXP=JROF
          ENDIF
        ENDDO
        WRITE(KULOUT,*) ' U WIND TOO STRONG, EXPLOSION.'
        WRITE(KULOUT,*) ' POINT= ',IROFEXP
        WRITE(KULOUT,*) ' PCOLON= ',PCOLON(IROFEXP)
        WRITE(KULOUT,*) ' PGEMU = ',PGEMU(IROFEXP)
        CALL ABOR1(' !!!U WIND TOO STRONG, EXPLOSION!!!')
      ENDIF

      IWISA(3)=0

      IF (LDCUTRA) THEN
        IWISA(4)=1
      ELSE
        IWISA(4)=0
      ENDIF

      IXLAG(1)=KVLAG
      IXLAG(4)=KWLAG

      IF((LDSETTLS.OR.LDELTRA).AND.(KITER.GT.1)) THEN
        ZDTS22=PDTS22*4
        ZDTSA=PDTSA*2
        ZDTS62=PDTS62*4
        ZDT=PDT*2
      ELSE
        ZDTS22=PDTS22
        ZDTSA=PDTSA
        ZDTS62=PDTS62
        ZDT=PDT
      ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

      DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

!       Computation of the norm of the real wind vector.
!       Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
!       then computation of the coordinates of the medium point "M".
!       If LDSETTLS=T and JITER < KITER the origin point "O" is computed
!       instead of the medium point "M", and "M" is computed only at
!       the last iteration (JITER = KITER).

        IF (JITER.EQ.1) THEN

          DO JROF=KSTART,KPROF

!             computations on horizontal plans.

            ZNOR2= ( PURL(JROF)*PURL(JROF)
     &       +PVRL(JROF)*PVRL(JROF) )
            PCOPHI(JROF)=1.-ZDTS22*ZNOR2
            ZSPHSV           =ZDTSA*(1.-ZDTS62*ZNOR2)
            ZINT= ( PURL(JROF)*PNORDL(JROF)
     &       +PVRL(JROF)*PNORDM(JROF) )*ZSPHSV
            PSINLA(JROF)= PGEMU(JROF)*PCOPHI(JROF)
     &       -ZINT*PGSQM2(JROF)
            PCOSCO(JROF)= PGSQM2(JROF)*PCOPHI(JROF)
     &       +ZINT* PGEMU(JROF)
            PSINCO(JROF)=-( PURL(JROF)*PNORDM(JROF)
     &       -PVRL(JROF)*PNORDL(JROF) )*ZSPHSV

          ENDDO

        ELSE

          DO JROF=KSTART,KPROF

!             ZPU,ZPV are the coordinates of VM in the local repere
!             related to G.

            IF(LDSETTLS) THEN
              ZPU= 0.5*(PR(JROF)*ZUF(JROF)
     &         +PS(JROF)*ZVF(JROF)
     &         +PURL(JROF)*PNORDM(JROF)
     &         -PVRL(JROF)*PNORDL(JROF))
              ZPV=0.5*(-PS(JROF)*ZUF(JROF)
     &         +PR(JROF)*ZVF(JROF)
     &         +PURL(JROF)*PNORDL(JROF)
     &         +PVRL(JROF)*PNORDM(JROF))
            ELSE
              ZPU= PR(JROF)*ZUF(JROF)
     &         +PS(JROF)*ZVF(JROF)
              ZPV=-PS(JROF)*ZUF(JROF)
     &         +PR(JROF)*ZVF(JROF)
            ENDIF
            ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
            IF (JITER.EQ.KITER) THEN
              PCOPHI(JROF) =1.-PDTS22*ZNOR2
              ZSPHSV       =PDTSA*(1.-PDTS62*ZNOR2)
            ELSE
              PCOPHI(JROF) =1.-ZDTS22*ZNOR2
              ZSPHSV       =ZDTSA*(1.-ZDTS62*ZNOR2)
            ENDIF
            ZINT              =ZPV*ZSPHSV
            PSINLA(JROF) = PGEMU(JROF)*PCOPHI(JROF)
     &       -ZINT*PGSQM2(JROF)
            PCOSCO(JROF) = PGSQM2(JROF)*PCOPHI(JROF)
     &       +ZINT* PGEMU(JROF)
            PSINCO(JROF) =-ZPU*ZSPHSV

          ENDDO

        ENDIF

!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".

        IF(JITER.NE.KITER) THEN

!         If LDSETTLS=T and JITER < KITER the wind is interpolated at
!         the origin point "O" instead of at the medium point "M".
!         In the other cases the wind is interpolated at "M".

          IWISA(1)=1
          IWISA(2)=2
          IROT=1

!          Warning: ZUL0,ZVL0,ZCL0,
!                   ZU0,ZV0,ZC0,
!                   ZZUZ0,ZZVZ0,LLQMHW,LLQMHP
!                   are not used in this call of LARCIN2.

          CALL LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,LDPLANE
     &     ,LLQMHW,LLQMHP
     &     ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &     ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &     ,PURL0,PVRL0
     &     ,ZUL0,ZVL0,ZCL0,ZUL0,ZVL0,ZCL0
     &     ,PLON,PLAT
     &     ,PR,PS
     &     ,ZUF,ZVF
     &     ,ZU0,ZV0,ZC0
     &     ,ZZUZ0,ZZVZ0)

        ELSE

          IF (KVLAG.EQ.1) THEN

            IWISA(1)=2
            IWISA(2)=2
            IROT=0

!           Warning: ZURL0,ZVRL0,ZUL0,ZVL0,ZCL0,
!                    ZUF0,ZVF0,ZU0,ZV0,ZC0,
!                    ZZUZ0,ZZVZ0,LLQMHW,LLQMHP
!                    are not used in this call of LARCIN2.

            CALL LARCIN2(
     &        KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &       ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &       ,KBUF,KSTABUF,KBUFP
     &       ,IWISA,IXLAG,IROT,LDPLANE
     &       ,LLQMHW,LLQMHP
     &       ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &       ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2
     &       ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &       ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &       ,ZURL0,ZVRL0
     &       ,ZUL0,ZVL0,PCL0,ZUL0,ZVL0,ZCL0
     &       ,PLON,PLAT
     &       ,PR,PS
     &       ,ZUF0,ZVF0
     &       ,ZU0,ZV0,PC0
     &       ,ZZUZ0,ZZVZ0)

          ENDIF

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE LARMES2
