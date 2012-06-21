      SUBROUTINE LADINE(KGL1,KGL2,KASLB1,KPROMA,KFLDN,KFLDX,KBUF,KBUFP
     &                 ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO
     &                 ,PGESLO,PGNORDL,PGNORDM,POROG,PINDX,PINDY
     &                 ,PURL0,PVRL0,PURL,PVRL
     &                 ,PUL0,PVL0,PCL0,PUL9,PVL9,PCL9,PDUR
     &                 ,PUT1,PVT1,PSPT1)


      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NFPASS   ,NDGSAH   ,NDGENH   ,
     &            NRLATX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LNHDYN   ,LRPLANE  ,LCUD     ,
     &            LMESSP
      USE YOMDYN   , ONLY : RCUDWM   ,NLOSP    ,NVLAG    ,NWLAG    ,
     &            NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,
     &            VMAX1    ,VMAX2    ,LADVF    ,LCORAN   ,LQMW     ,
     &            LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,LQMHP    ,
     &            LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,LQMPD    ,
     &            LQMHPD   ,LQMVD    ,LQMHVD   ,LAVTRA
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMGEM   , ONLY : NLOEN    ,NINDLAT  ,RDLLAT   ,NSTTYP   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,
     &            RC2M1
      USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE YOMMP    , ONLY : NSLOFF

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

!     Externals.    LARMES  - Computes the medium point coordinates then
!     ----------              interpolations at this point.
!                   LAINOR  - Computes the origin point coordinates then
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
      REAL PURL  (KASLB1)
      REAL PVRL  (KASLB1)
      REAL PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL PDUR  (KASLB1,KFLDN:KFLDX,KBUF)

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

      REAL ZLON   (KPROMA )
      REAL ZLAT   (KPROMA )
      INTEGER IDLX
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

      IDLX=0
      LLADVL=.FALSE.
      LLADVI=.FALSE.
      LLADVA=.FALSE.
      LLGPO3=.FALSE.
      IF(LCUD) THEN
        ICUDM=0
        ICUDO=1
      ELSE
        ICUDM=0
        ICUDO=0
      ENDIF
      LLHVSV=.FALSE.
      IHVI=0

!     Dirty specification of LCUTRA:
      LLCUTRA=.FALSE.

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

!     Warning: NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG,LLVENIN,LLADVL,LLADVI,LLADVA,
!              LLGPO3,LNHDYN,ZWRL0,ZWRL,
!              ZTL0,ZQL0,ZSVL0,ZX,ZSVDL0,ZSPDL0
!              ZUZ9,ZVZ9,ZTZ9,ZQZ9,ZLZ9,ZIZ9,ZAZ9,ZO3Z9
!              PDUR,
!              ZVETAF,ZVETAH,IVAUTF,IVAUTN,ZVCUICO,
!              IDLX,
!              ZDP0,ZT0,ZQ0,ZSV0,
!              ZC0,ZSVD0,ZSPD0,ZWF,ZZUZ9,ZZVZ9,ZZTZ9,ZZQZ9,ZZLZ9,
!              ZZIZ9,ZZAZ9,ZZO3Z9
!              are not used in this call of LARMES.

      CALL LARMES(KPROMA,KPROMA,ISTART,IPROF,1,1,NDGSAH,NDGENH
     &           ,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,ICUDM,IHVI,LLHVSV
     &           ,NFPASS,NULOUT,KBUF,ISTALAT,KBUFP,NCONF,NLOSP
     &           ,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG
     &           ,NITMP,VMAX1,VMAX2,LLVENIN,LRPLANE,LAVTRA,LLCUTRA
     &           ,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP
     &           ,LQMQ,LQMHQ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD
     &           ,LLADVL,LLADVI,LLADVA,LLGPO3
     &           ,PURL0,PVRL0,ZWRL0,PURL,PVRL,ZWRL
     &           ,PUL0,PVL0,ZTL0,ZQL0,ZSVL0,PCL0,ZX,ZSVDL0,ZSPDL0
     &           ,ZUZ9,ZVZ9,ZTZ9,ZQZ9,ZLZ9,ZIZ9,ZAZ9,ZO3Z9
     &           ,PDUR
     &           ,ZVETAF,ZVETAH,IVAUTF,IVAUTN,ZVCUICO,1,1.
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RDTSA,RDTS62,RDTS22,RTDT
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PGNORDL,PGNORDM
     &           ,ZLON,ZLAT
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,ZLEV,IDLX
     &           ,ZR,ZS,ZDP0,ZU0,ZV0,ZT0,ZQ0,ZSV0
     &           ,ZC0,ZSVD0,ZSPD0,ZWF,ZZUZ9,ZZVZ9,ZZTZ9,ZZQZ9,ZZLZ9
     &           ,ZZIZ9,ZZAZ9,ZZO3Z9)

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

!     Warning: NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG,LLVENIN,LLADVL,LLADVI,LLADVA,
!              LLGPO3,LNHDYN,PUL0,PVL0,ZTL9,ZTL0,ZQL9,
!              ZSVDL9,ZSVDL0,ZSPDL9,ZSPDL0,ZYL9
!              ZLL9,ZIL9,ZAL9,ZO3L9,ZSVL9,
!              ZUZ9,ZVZ9,ZTZ9,ZQZ9,
!              ZLZ9,ZIZ9,ZAZ9,ZO3Z9,ZSVZ9,
!              ZVETAF,ZVETAH,ZVETAON,ZVETAOX,IVAUTF,IVAUTN,ZVCUICO,
!              ZDP9,ZDP0,ZT9,ZQ9,
!              ZL9,ZI9,ZA9,ZO39,ZSV9,ZC9,ZSVD9,ZSPD9,ZY9
!              ZZUZ9,ZZVZ9,ZZTZ9,ZZQZ9,
!              ZZLZ9,ZZIZ9,ZZAZ9,ZZO3Z9,ZZSVZ9
!              are not used in this call of LAINOR.

      CALL LAINOR(KPROMA,KPROMA,ISTART,IPROF,1,NDGSAH,NDGENH,KFLDN,KFLDX
     &           ,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,ICUDO,IHVI,LLHVSV
     &           ,NFPASS,NULOUT,KBUF,ISTALAT,KBUFP,NCONF,NLOSP
     &           ,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG,LLVENIN
     &           ,LRPLANE,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP
     &           ,LQMQ,LQMHQ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD
     &           ,LLADVL,LLADVI,LLADVA,LLGPO3,0,0,0,0
     &           ,PUL9,PVL9,PUL0,PVL0,ZTL9,ZTL0,ZQL9
     &           ,ZLL9,ZIL9,ZAL9,ZO3L9,ZSVL9,PCL9,ZX,PCL0
     &           ,ZSVDL9,ZSVDL0,ZSPDL9,ZSPDL0,ZYL9
     &           ,ZUZ9,ZVZ9,ZTZ9,ZQZ9
     &           ,ZLZ9,ZIZ9,ZAZ9,ZO3Z9,ZSVZ9,PDUR,PINDX,PINDY
     &           ,ZVETAF,ZVETAH,ZVETAON,ZVETAOX
     &           ,IVAUTF,IVAUTN,ZVCUICO,1,1.0
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,ZLEV,IPTX,IDLX
     &           ,ZLON,ZLAT
     &           ,ZP,ZQ
     &           ,ZDP9,ZDP0,ZU9,ZV9,ZT9,ZQ9
     &           ,ZL9,ZI9,ZA9,ZO39,ZSV9,ZC9,ZSVD9,ZSPD9,ZY9
     &           ,ZZUZ9,ZZVZ9,ZZTZ9,ZZQZ9
     &           ,ZZLZ9,ZZIZ9,ZZAZ9,ZZO3Z9,ZZSVZ9)

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF LAGRANGIAN TRENDS.
!              ---------------------------------

!*       4.1   MOMENTUM EQUATION.

      IF (LADVF.AND.LCORAN) THEN
!     Analytic treatment of the Coriolis term
        CALL LACONE(KPROMA,ISTART,IPROF,1,NSTTYP
     &       ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &       ,RA,RPI,ZLON,ZLAT,ZU0,ZV0)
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
