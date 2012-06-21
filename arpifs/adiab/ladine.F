      SUBROUTINE LADINE(KGL1,KGL2,KASLB1,KPROMA,KFLDN,KFLDX,KBUF,KBUFP
     &                 ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO
     &                 ,PGESLO,PGNORDL,PGNORDM,POROG,PINDX,PINDY
     &                 ,PURL0,PVRL0,PURL,PVRL
     &                 ,PUL0,PVL0,PCL0,PUL9,PVL9,PCL9,PDUR
     &                 ,PUT1,PVT1,PSPT1,PUSI,PVSI)


      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NDGSAH   ,NDGENH   ,NRLATX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LRPLANE  ,LCUD     ,LMESSP
      USE YOMDYN   , ONLY : RCUDWM   ,NVLAG    ,NWLAG    ,NITMP    ,
     &            VMAX1    ,VMAX2    ,LADVF    ,LCORAN   ,LQMHW    ,
     &            LQMHP    ,LSETTLS  ,L2TLFF   ,LELTRA
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMGEM   , ONLY : NLOEN    ,NINDLAT  ,RDLLAT   ,NSTTYP   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,
     &            RC2M1
      USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE YOMMP    , ONLY : NSLOFF
      USE YEMGEO   , ONLY : EDELX    ,EDELY

#ifdef DOC
!**** *LADINE* - semi-LAgrangian scheme:
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).
!                2D Shallow water.

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!**   Interface.
!     ----------
!        *CALL* *LADINE(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KGL1    - first latitude of work.
!          KGL2    - last latitude of work.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          KBUF    - number of buffers.
!          KBUFP   - position of the latitudes in the buffer.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PGNORDL - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PGNORDM - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!          POROG   - orography 
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PUL0    - Quantity to interpolate at the medium point in the
!                    U-component of the wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    V-component of the wind equation.
!          PCL0    - Quantity to interpolate at the medium point in the
!                    continuity equation.
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL9    - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PDUR    - Fields of longitudinal derivatives for CUD interpolation.

!        INPUT AND OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PSPT1   - t+dt equivalent height.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMES2 - Computes the medium point coordinates then
!     ----------              interpolations at this point.
!                   LAINOR2 - Computes the origin point coordinates then
!                             interpolations at this point.
!                   Called by CPG2LAG.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        K. YESSAD after the subroutine LAG2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992
!        Modification by K. YESSAD: MAY 1992.
!        Modified by M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        Modification by K. YESSAD: DEC 1992.
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-01-28 by M. Tolstykh (orography term in shallow water
!                   semi-lagrangian scheme).
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Remove of useless arrays ZGOMVRL and ZGOMVRM (all corresponding
!               computations made in CPG2 for implicit treatment of Coriolis
!               terms).
!             - Simplification of treatment of NVLAG=2 formulation of
!               2D shallow-water continuity equation.
!        R. BUBNOVA (JAN 1995): Plane geometry.
!        K. YESSAD (AUGUST 1995):
!             - Update dummy arguments in CALL LAINOR (accurate 2TL SL scheme).
!             - DO loops updated according to F90 norms.
!       Modified 96-10-23 by M. Hortal: LTWOTL passed to LARMES
!               (wind averaged along trajectory to find midpoint in 2TL scheme)
!        K. YESSAD (MARCH 1996): 
!             - New arguments to LARMES and LAINOR.
!       Modified 97-05-19 by C. Temperton: LCORAN,LEVGO,LCUTRA options added
!       Modified 98-01-19 by C. Temperton: 2TL SL; call LARMES2 and LAINOR2
!       Modified 98-06-11 by C. Fischer: add ELARMES2
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER KBUFP(NDGSA:NDGEN)
      REAL PCOLON (KPROMA )
      REAL PSILON (KPROMA )
      REAL PGEMU  (KPROMA )
      REAL PGSQM2 (KPROMA )
      REAL PGECLO (KPROMA )
      REAL PGESLO (KPROMA )
      REAL PGNORDL(KPROMA )
      REAL PGNORDM(KPROMA )
      REAL POROG  (KPROMA )
      REAL PINDX  (KPROMA )
      REAL PINDY  (KPROMA )
      REAL PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PURL  (KPROMA)
      REAL PVRL  (KPROMA)
      REAL PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUSI  (KPROMA)
      REAL PVSI  (KPROMA)

!     INPUT AND OUTPUT:
      REAL PUT1  (KPROMA)
      REAL PVT1  (KPROMA)
      REAL PSPT1 (KPROMA)

!     LOCAL:

!     trigonometric arrays.

      REAL ZSINCO(KPROMA)
      REAL ZCOSCO(KPROMA)
      REAL ZSINLA(KPROMA)
      REAL ZCOPHI(KPROMA)
      REAL ZLEV  (KPROMA)
      REAL ZP    (KPROMA)
      REAL ZQ    (KPROMA)
      REAL ZR    (KPROMA)
      REAL ZS    (KPROMA)

!     interpolated quantities arrays.

      REAL ZU0(KPROMA)
      REAL ZV0(KPROMA)
      REAL ZC0(KPROMA)
      REAL ZU9(KPROMA)
      REAL ZV9(KPROMA)
      REAL ZC9(KPROMA)
      REAL ZZUZ9(KPROMA)         ! To allow L2TLFF option
      REAL ZZVZ9(KPROMA)         ! To allow L2TLFF option

      REAL ZGMDTX(KPROMA)
      REAL ZGMDTY(KPROMA)
      REAL ZLON   (KPROMA )
      REAL ZLAT   (KPROMA )
      INTEGER ISTALAT(NDGSAH:NDGENH)

!     LOCAL (TO USE LATER IN COMMON BLOCKS):
      REAL ZLSDEPI(NDGSA:NDGEN)

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!              ---------------------------

      IF (LMESSP) THEN  
        CALL ABOR1('LADINE: NO DISTRIBUTED MEMORY VERSION')
      ELSE
        ISTART = NDIST(KGL1)
        IPROF  = NDIEND(KGL2)
      ENDIF

      ZDEPI  =2.*RPI
      ZPIS2  =0.5*RPI

      ZDSTRET=2.*RSTRET
      DO JGL=NDGSAH,NDGENH
        ZLSDEPI(JGL)=REAL(NLOEN(JGL))/ZDEPI
      ENDDO

      DO JGL=NDGSAH,NDGENH
        IF( LMESSP )THEN
          ISTALAT(JGL)=NSLOFF(JGL)
        ELSE
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDIF
      ENDDO

      IF(LCUD) THEN
        ICUDM=0
        ICUDO=1
      ELSE
        ICUDM=0
        ICUDO=0
      ENDIF

! caution: for a future implementation in plane geometry, PGEMU
! must be replaced by PGM and PGM should then be added to the
! input arguments of LADINE (see LAPINE)

      IF (LRPLANE) THEN
        DO JROF=ISTART,IPROF
          ZGMDTX(JROF)=0.5*PGEMU(JROF)*RTDT/EDELX
          ZGMDTY(JROF)=0.5*PGEMU(JROF)*RTDT/EDELY
        ENDDO
      ENDIF

!     Dirty specification of LCUTRA:
      LLCUTRA=.FALSE.

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

      IF (LRPLANE) THEN
        CALL ELARMES2(KPROMA,KPROMA,ISTART,IPROF,1,NDGSAH,NDGENH
     &           ,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,NULOUT,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG,NITMP,VMAX1,VMAX2
     &           ,LRPLANE,LSETTLS,LLCUTRA,LELTRA
     &           ,PURL0,PVRL0,PURL,PVRL,PCL0
     &           ,PINDX,PINDY,ZGMDTX,ZGMDTY
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RDTSA,RDTS62,RDTS22,RTDT
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PGNORDL,PGNORDM
     &           ,ZLON,ZLAT
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI
     &           ,ZR,ZS
     &           ,ZC0)
      ELSE
        CALL LARMES2(KPROMA,KPROMA,ISTART,IPROF,1,NDGSAH,NDGENH
     &           ,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,NULOUT,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG,NITMP,VMAX1,VMAX2
     &           ,LRPLANE,LSETTLS,LLCUTRA,LELTRA
     &           ,PURL0,PVRL0,PURL,PVRL,PCL0
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RDTSA,RDTS62,RDTS22,RTDT
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PGNORDL,PGNORDM
     &           ,ZLON,ZLAT
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI
     &           ,ZR,ZS
     &           ,ZC0)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

      CALL LAINOR2(KPROMA,KPROMA,ISTART,IPROF,NDGSAH,NDGENH,KFLDN,KFLDX
     &           ,NDLUN,NDLUX,NDGUN,NDGUX,ICUDO
     &           ,NULOUT,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG
     &           ,LRPLANE,LQMHW,LQMHP
     &           ,0,0,0
     &           ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &           ,PDUR,PINDX,PINDY
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,IPTX,IDLX
     &           ,ZLON,ZLAT
     &           ,ZP,ZQ
     &           ,ZU9,ZV9,ZC9
     &           ,ZZUZ9,ZZVZ9)

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF LAGRANGIAN TRENDS.
!              ---------------------------------

!*       4.1   MOMENTUM EQUATION.

      IF (LADVF.AND.LCORAN) THEN
!     Analytic treatment of the Coriolis term

        IF (LRPLANE) THEN

!*        calculation of LACONE done already in ELARCHE -> results are in
!         zlon, zlat tables.

          DO JROF=ISTART,IPROF
            ZU0(JROF)=ZLON(JROF)
            ZV0(JROF)=ZLAT(JROF)
          ENDDO

        ELSE

          CALL LACONE(KPROMA,ISTART,IPROF,1,NSTTYP
     &         ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &         ,RA,RPI,ZLON,ZLAT,ZU0,ZV0)

        ENDIF

        DO JROF=ISTART,IPROF
          ZU9(JROF)=ZU9(JROF)+ZU0(JROF)
          ZV9(JROF)=ZV9(JROF)+ZV0(JROF)
        ENDDO
      ENDIF

      DO JROF=ISTART,IPROF
        ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
        ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
        PUT1(JROF) = PUT1(JROF) + ZPP*ZU9(JROF) + ZQQ*ZV9(JROF)
        PVT1(JROF) = PVT1(JROF) - ZQQ*ZU9(JROF) + ZPP*ZV9(JROF)
      ENDDO

      IF (L2TLFF) THEN
        DO JROF=ISTART,IPROF
          ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
          ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
!           new estimate of trajectory wind:
          ZUT1=0.5*(PUT1(JROF)-PUSI(JROF)
     &       +ZPP*ZZUZ9(JROF)+ZQQ*ZZVZ9(JROF))
          ZVT1=0.5*(PVT1(JROF)-PVSI(JROF)
     &       -ZQQ*ZZUZ9(JROF)+ZPP*ZZVZ9(JROF))
!           subtract old estimate of advected Coriolis term:
          PUT1(JROF)=PUT1(JROF)-ZPP*ZU0(JROF)
          PVT1(JROF)=PVT1(JROF)+ZQQ*ZU0(JROF)
!           compute new origin point:
          ZPHI=0.5*RTDT*SQRT(ZUT1*ZUT1+ZVT1*ZVT1)/RA
          ZCOPH=1.0-0.5*ZPHI*ZPHI
          ZSINX=ZCOPH*RTDT*(1.0-ZPHI*ZPHI/6.0)/RA
          ZSINLA(JROF)=PGEMU(JROF)*(2.0*ZCOPH*ZCOPH-1.0)
     &       -ZVT1*PGSQM2(JROF)*ZSINX
          ZCOSCO(JROF)=PGSQM2(JROF)*(2.0*ZCOPH*ZCOPH-1.0)
     &       +ZVT1*PGEMU(JROF)*ZSINX
          ZSINCO(JROF)=-ZUT1*ZSINX
          ZCOPHI(JROF)=2.0*ZCOPH*ZCOPH-1.0
        ENDDO
        CALL LARCHE(KPROMA,ISTART,IPROF,1,NSTTYP,ZDSTRET,RC2M1,RC2P1,
     &    RPI,ZDEPI,RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,
     &    PGESLO,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,1,ZLON,ZLAT,ZP,ZQ)
        CALL LACONE(KPROMA,ISTART,IPROF,1,NSTTYP
     &       ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &       ,RA,RPI,ZLON,ZLAT,ZU0,ZV0)
!         add new estimate of advected Coriolis term:
        DO JROF=ISTART,IPROF
          ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
          ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
          PUT1(JROF) = PUT1(JROF) + ZPP*ZU0(JROF) + ZQQ*ZV0(JROF)
          PVT1(JROF) = PVT1(JROF) - ZQQ*ZU0(JROF) + ZPP*ZV0(JROF)
        ENDDO
      ENDIF


!*       4.2   CONTINUITY EQUATION.

      IF (NVLAG.EQ.1) THEN
        DO JROF=ISTART,IPROF
          PSPT1(JROF)=PSPT1(JROF)+ZC0(JROF)+ZC9(JROF)
        ENDDO
      ELSE
        DO JROF=ISTART,IPROF
          PSPT1(JROF)=PSPT1(JROF)+ZC9(JROF)
        ENDDO
      ENDIF

!C    -------------------------------------------------------------
!C    Put here second call to LAINOR for anterior point if required
!C     in two-time level scheme, then add interpolated quantities
!C     to P(X)T1 arrays.
!C    -------------------------------------------------------------

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LADINE
