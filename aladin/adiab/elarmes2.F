      SUBROUTINE ELARMES2(KASLB1,KPROMA,KSTART,KPROF,KSTGLO,KGLN
     &          ,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &          ,KULOUT,KBUF,KSTABUF,KBUFP
     &          ,KVLAG,KWLAG
     &          ,KITER,PVMAX1,PVMAX2,LDPLANE,LDSETTLS,LDCUTRA
     &          ,LDELTRA
     &          ,PURL0,PVRL0,PURL,PVRL
     &          ,PCL0
     &          ,PINDX,PINDY,PGMDTX,PGMDTY
     &          ,KINDLAT,PDLLAT,KRLATX
     &          ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &          ,PDTSA,PDTS62,PDTS22,PDT
     &          ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &          ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &          ,PNORDL,PNORDM
     &          ,PLON,PLAT
     &          ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &          ,PR,PS,PC0)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NSLCORE

#ifdef DOC
!**** *ELARMES2 - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere (2-d model)

!     Purpose.
!     --------

!     The computation of the location of the medium point I of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!     In ELARMES2, the trajectories are straight lines on the plane.

!**   Interface.
!     ----------
!        *CALL* *ELARMES2(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KCUD    - switch for CUD interpolation at departure points,1->ON.
!          KULOUT  - Output logical unity.
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KVLAG   - Switch for different discretizations of continuity
!                    equation.
!          KWLAG   - Switch for different discretizations of momentum
!                    equations.
!          KITER   - Number of iterations for computing the medium
!                    point.
!          PVMAX1  - For a wind above this value, print of a warning.
!          PVMAX2  - For a wind above this value, CALL ABOR1.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- switch: .T. = SETTLS two-time-level scheme
!          LDCUTRA - switch: .T. = cubic interpolation to find origin point
!          LDELTRA - switch: .T. = "elegant" algorithm to find origin point
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PURL    - U-component of the wind.
!          PVRL    - V-component of the wind.
!          PCL0    - Quantity to interpolate at the medium point in the
!                    continuity equation.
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
!          PDTSA   - (Delta t/a)
!          PDTS62  - (Delta t/a)*(Delta t/a)/6
!          PDTS22  - (Delta t/a)*(Delta t/a)/2
!          PDT     - For leap-frog scheme (three-time level scheme):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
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
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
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
!       !Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCIN2, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Fischer (CNRM/GMAP), by phasing of ELARMES following LARMES2

!     Modifications.
!     --------------
!     Original : 98/06/10
!     Modifications:
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      REAL PURL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVRL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL PURL(KPROMA)
      REAL PVRL(KPROMA)
      REAL PCL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PINDX(KPROMA)
      REAL PINDY(KPROMA)
      REAL PGMDTX(KPROMA)
      REAL PGMDTY(KPROMA)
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
      REAL PNORDL(KPROMA)
      REAL PNORDM(KPROMA)
!     OUTPUT:
      REAL PLON(KPROMA)
      REAL PLAT(KPROMA)
      REAL PCOSCO(KPROMA)
      REAL PSINCO(KPROMA)
      REAL PSINLA(KPROMA)
      REAL PCOPHI(KPROMA)
      REAL PR (KPROMA)
      REAL PS (KPROMA)
      REAL PC0 (KPROMA)
!     LOCAL:
      REAL ZUF(KPROMA)
      REAL ZVF(KPROMA)
      REAL ZINEZV(KPROMA)
      INTEGER IWISA(4)
      INTEGER IXLAG(6)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*** The displacement matrix PR, PS is set here. It regards
!    possible NWLAG = 1 option, which is not interesting in
!    the case of the plane. If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

      ZNOR=0.
      ZEW=0.
      ZDLUN=REAL(KDLUN)
      ZDLUX=REAL(KDLUX)
      ZDGUN=REAL(KDGUN)
      ZDGUX=REAL(KDGUX)
      ZVMAX1=PVMAX1*PVMAX1
      ZVMAX2=PVMAX2*PVMAX2
      DO JROF=KSTART,KPROF
        ZINEZV(JROF)=MAX(0.,SIGN(1.,(PINDX(JROF)-ZDLUN)*
     &     (ZDLUX-PINDX(JROF))))*
     &     MAX(0.,SIGN(1.,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
      ENDDO

      DO JROF=KSTART,KPROF
        ZNOR=MAX(PVRL(JROF)*PVRL(JROF),ZNOR)
        ZEW=MAX(PURL(JROF)*PURL(JROF),ZEW )
        PR(JROF)=1.
        PS(JROF)=0.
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
          ZEWX=PURL(JROF)*PURL(JROF)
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
        ZCOEDT=2.
      ELSE
        ZDTS22=PDTS22
        ZDTSA=PDTSA
        ZDTS62=PDTS62
        ZDT=PDT
        ZCOEDT=1.
      ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

      DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "I".


        IF (JITER.EQ.1) THEN

          DO JROF=KSTART,KPROF

!         computations on horizontal plans.

            ZINDX=PINDX(JROF)
            ZINDY=PINDY(JROF)
            ZINEZ=ZINEZV(JROF)

!     Compute the relative coordinates of departure point of trajectory

            ZTXO = ZINDX-2.*PURL(JROF)*PGMDTX(JROF)
            ZTYO = ZINDY-2.*PVRL(JROF)*PGMDTY(JROF)
            PLON(JROF) = ZTXO*ZINEZ +
     &                        ZINDX*(1.-ZINEZ)
            PLAT(JROF) = ZTYO*ZINEZ +
     &                        ZINDY*(1.-ZINEZ)

!     Return back the departure point if it is out of the C+I zone

            ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
            ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)


!    Fill the array elements by coordinates of the middle point
!    Set the middle point to the arrival point if it is left or right
!    out of C+I zone

            PCOSCO(JROF) = 0.5*(ZTXO+ZINDX)*ZINEZ+
     &                        ZINDX*(1.-ZINEZ)
            PSINCO(JROF) = 0.5*(ZTYO+ZINDY)*ZINEZ+
     &                        ZINDY*(1.-ZINEZ)

          ENDDO

        ELSE

          DO JROF=KSTART,KPROF

            ZINDX=PINDX(JROF)
            ZINDY=PINDY(JROF)
            ZINEZ=ZINEZV(JROF)

!     Compute the relative coordinates of departure point of trajectory

            ZTXO = ZINDX-2.*ZUF(JROF)*PGMDTX(JROF)
            ZTYO = ZINDY-2.*ZVF(JROF)*PGMDTY(JROF)
            PLON(JROF) = ZTXO*ZINEZ +
     &                        ZINDX*(1.-ZINEZ)
            PLAT(JROF) = ZTYO*ZINEZ +
     &                        ZINDY*(1.-ZINEZ)

!     Return back the departure point if it is out of the C+I zone

            ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
            ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

!    Fill the array elements by coordinates of the middle point
!    Set the middle point to the arrival point if it is left or right
!    out of C+I zone

            PCOSCO(JROF) = 0.5*(ZTXO+ZINDX)*ZINEZ+
     &                        ZINDX*(1.-ZINEZ)
            PSINCO(JROF) = 0.5*(ZTYO+ZINDY)*ZINEZ+
     &                        ZINDY*(1.-ZINEZ)

          ENDDO

        ENDIF


!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "I".


        IF(JITER.NE.KITER) THEN

          IWIS0=0
          IWISA(1)=1
          IWISA(2)=2
          IROT=0

!        Warning: ZUL0,ZVL0,ZCL0,ZDUR,
!                 ZU0,ZV0,ZC0,
!                 ZZUZ0,ZZVZ0,LLQMHW,LLQMHP
!                 are not used in this call of LARCIN2.

          CALL LARCIN2(KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KCUD,KULOUT,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,0,0,LDPLANE
     &     ,LLQMHW,LLQMHP
     &     ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &     ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,PURL0,PVRL0
     &     ,ZUL0,ZVL0,ZCL0,ZUL0,ZVL0,ZCL0
     &     ,ZDUR,IPTX
     &     ,PLON,PLAT
     &     ,PR,PS
     &     ,ZUF,ZVF
     &     ,ZU0,ZV0,ZC0
     &     ,ZZUZ0,ZZVZ0)

        ELSE

          IF (KVLAG.EQ.1) THEN
            IWIS0=0
            IWISA(1)=2
            IWISA(2)=2
            IROT=0
          ELSE
            IWIS0=-999
          ENDIF

!          Warning: ZUL0,ZVL0,ZCL0,ZDUR,
!                   ZU0,ZV0,ZC0,
!                   ZZUZ0,ZZVZ0,LLQMHW,LLQMHP
!                   are not used in this call of LARCIN2.

          IF (IWIS0.NE.-999) CALL LARCIN2(
     &      KASLB1,KPROMA,KSTART,KPROF,KGLN,KGLX,KFLDN
     &     ,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX
     &     ,KCUD,KULOUT,KBUF,KSTABUF,KBUFP
     &     ,IWISA,IXLAG,IROT,0,0,LDPLANE
     &     ,LLQMHW,LLQMHP
     &     ,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2
     &     ,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,PCUDWM
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI
     &     ,KINDLAT,PDLLAT,KRLATX
     &     ,ZURL0,ZVRL0
     &     ,ZUL0,ZVL0,PCL0,ZUL0,ZVL0,ZCL0
     &     ,ZDUR,IPTX
     &     ,PLON,PLAT
     &     ,PR,PS
     &     ,ZUF0,ZVF0
     &     ,ZU0,ZV0,PC0
     &     ,ZZUZ0,ZZVZ0)

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE ELARMES2
