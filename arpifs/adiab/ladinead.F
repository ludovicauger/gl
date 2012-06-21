      SUBROUTINE LADINEAD(KSTART,KPROF,KASLB1,KPROMA,KFLDN,KFLDX,KBUF
     &                 ,KBUFP,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO
     &                 ,PGESLO,PGNORDL,PGNORDM,PINDX,PINDY
     &                 ,PURL0,PVRL0,PURL,PVRL
     &                 ,PUL0,PVL0,PCL0,PUL9,PVL9,PCL9
     &                 ,PURL05,PVRL05,PURL5,PVRL5
     &                 ,PUL05,PVL05,PCL05,PUL95,PVL95,PCL95
     &                 ,PUT1,PVT1,PSPT1,PUSI,PVSI)


      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,
     &            NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NDGSAH   ,
     &            NDGENH
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LRPLANE  ,LMESSP
      USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NITMP    ,
     &            VMAX1    ,VMAX2    ,LADVF    ,LCORAN   ,LQMHW    ,
     &            LQMHP    ,LSETTLS  ,L2TLFF   ,LELTRA   ,LCUTRA
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,
     &            RC2M1
      USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE YOMMP    , ONLY : NSLOFF

#ifdef DOC
!**** *LADINEAD* - semi-LAgrangian scheme:   (adjoint version)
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
!        *CALL* *LADINEAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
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
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
! ---------------------------- trajectory variables ----------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PUL05   - Quantity to interpolate at the medium point in the
!                    U-component of the wind equation.
!          PVL05   - Quantity to interpolate at the medium point in the
!                    V-component of the wind equation.
!          PCL05   - Quantity to interpolate at the medium point in the
!                    continuity equation.
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL95   - Quantity to interpolate at the origin point in the
!                    continuity equation.
! ------------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PSPT1   - t+dt equivalent height.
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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    SLADJTR2 -Computes the medium point coordinates then
!     ----------              interpolations at this point. (repeat of
!                             LARMES2, intermediate results saved)
!                   LAINOR2  -Computes the origin point coordinates then
!                             interpolations at this point.
!                   LARMES2AD-Computes the medium point coordinates then
!                             interpolations at this point.
!                   LAINOR2AD-Computes the origin point coordinates then
!                             interpolations at this point.
!                   Called by CPG2LGAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/10/22
!        Modified 98-12-22 by C.Temperton: Cleaning, following LADINE.
!        Modified 99-01-07 by C.Temperton: LCORAN option added.
!        Modified 99-01-15 by C.Temperton: Introduction of SLADJTR2.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KASLB1
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KBUFP(NDGSAG:NDGENG)
      REAL,INTENT(IN) ::  PCOLON (KPROMA )
      REAL,INTENT(IN) ::  PSILON (KPROMA )
      REAL,INTENT(IN) ::  PGEMU  (KPROMA )
      REAL,INTENT(IN) ::  PGSQM2 (KPROMA )
      REAL,INTENT(IN) ::  PGECLO (KPROMA )
      REAL,INTENT(IN) ::  PGESLO (KPROMA )
      REAL,INTENT(IN) ::  PGNORDL(KPROMA )
      REAL,INTENT(IN) ::  PGNORDM(KPROMA )
      REAL,INTENT(IN) ::  PINDX  (KPROMA )
      REAL,INTENT(IN) ::  PINDY  (KPROMA )
      REAL,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PURL5 (KPROMA)
      REAL,INTENT(IN) ::  PVRL5 (KPROMA)
      REAL,INTENT(IN) ::  PUL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL05 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL95 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL95 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL95 (KASLB1,KFLDN:KFLDX,KBUF)

!     INPUT AND OUTPUT:
      REAL,INTENT(INOUT) ::  PUT1  (KPROMA)
      REAL,INTENT(INOUT) ::  PVT1  (KPROMA)
      REAL,INTENT(INOUT) ::  PSPT1 (KPROMA)
      REAL,INTENT(INOUT) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PURL  (KPROMA)
      REAL,INTENT(INOUT) ::  PVRL  (KPROMA)
      REAL,INTENT(INOUT) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(INOUT) ::  PUSI  (KPROMA)
      REAL,INTENT(INOUT) ::  PVSI  (KPROMA)

!     LOCAL:

!     trigonometric arrays.

      REAL ZSINCO(KPROMA)
      REAL ZCOSCO(KPROMA)
      REAL ZSINLA(KPROMA)
      REAL ZCOPHI(KPROMA)
      REAL ZP    (KPROMA)
      REAL ZQ    (KPROMA)
      REAL ZR    (KPROMA)
      REAL ZS    (KPROMA)
      REAL ZSINCO5(KPROMA,NITMP)
      REAL ZCOSCO5(KPROMA,NITMP)
      REAL ZSINLA5(KPROMA,NITMP)
      REAL ZCOPHI5(KPROMA,NITMP)
      REAL ZP5    (KPROMA)
      REAL ZQ5    (KPROMA)
      REAL ZR5    (KPROMA,NITMP)
      REAL ZS5    (KPROMA,NITMP)
      REAL ZSINCO6(KPROMA)
      REAL ZCOSCO6(KPROMA)
      REAL ZSINLA6(KPROMA)
      REAL ZCOPHI6(KPROMA)

!     interpolated quantities arrays.

      REAL ZU0(KPROMA)
      REAL ZV0(KPROMA)
      REAL ZC0(KPROMA)
      REAL ZU9(KPROMA)
      REAL ZV9(KPROMA)
      REAL ZC9(KPROMA)
      REAL ZZUZ9(KPROMA)         ! To allow L2TLFF option
      REAL ZZVZ9(KPROMA)         ! To allow L2TLFF option
      REAL ZU05(KPROMA)
      REAL ZV05(KPROMA)
      REAL ZC05(KPROMA)
      REAL ZU95(KPROMA)
      REAL ZV95(KPROMA)
      REAL ZC95(KPROMA)
      REAL ZU96(KPROMA)
      REAL ZV96(KPROMA)
      REAL ZUF5(KPROMA,NITMP)
      REAL ZVF5(KPROMA,NITMP)

      REAL ZLON   (KPROMA )
      REAL ZLAT   (KPROMA )
      REAL ZLON5  (KPROMA )
      REAL ZLAT5  (KPROMA )
      INTEGER ISTALAT(NDGSAH:NDGENH)

!     LOCAL (TO USE LATER IN COMMON BLOCKS):
      REAL ZLSDEPI(NDGSAH:NDGENH)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

      IF (LMESSP) THEN  
        CALL ABOR1('LADINEAD: NO DISTRIBUTED MEMORY VERSION')
      ENDIF

      ZDEPI  =2.*RPI
      ZPIS2  =0.5*RPI

      ZDSTRET=2.*RSTRET
      DO JGL=NDGSAG,NDGENG
        ZLSDEPI(JGL)=REAL(NLOENG(JGL))/ZDEPI
      ENDDO

      DO JGL=NDGSAH,NDGENH
        IF( LMESSP )THEN
          ISTALAT(JGL)=NSLOFF(JGL)
        ELSE
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDIF
      ENDDO

!     Zero local trig arrays:
      ZSINCO(1:KPROMA)=0.0
      ZCOSCO(1:KPROMA)=0.0
      ZSINLA(1:KPROMA)=0.0
      ZCOPHI(1:KPROMA)=0.0
      ZP(1:KPROMA)=0.0
      ZQ(1:KPROMA)=0.0
      ZR(1:KPROMA)=0.0
      ZS(1:KPROMA)=0.0
      ZLON(1:KPROMA)=0.0
      ZLAT(1:KPROMA)=0.0

!     ------------------------------------------------------------------

!              FIRST RERUN TRAJECTORY CALCULATIONS
!              -----------------------------------

      CALL SLADJTR2(KPROMA,KPROMA,KSTART,KPROF,NDGSAH,NDGENH
     &           ,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,NULOUT,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG,NITMP
     &           ,LRPLANE,LSETTLS,LLCUTRA,LELTRA
     &           ,PURL05,PVRL05,PURL5,PVRL5
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RDTSA,RDTS62,RDTS22,RTDT
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH)
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PGNORDL,PGNORDM
     &           ,ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5
     &           ,ZR5,ZS5,ZUF5,ZVF5)

      ZCOSCO6(KSTART:KPROF)=ZCOSCO5(KSTART:KPROF,NITMP)
      ZSINCO6(KSTART:KPROF)=ZSINCO5(KSTART:KPROF,NITMP)
      ZSINLA6(KSTART:KPROF)=ZSINLA5(KSTART:KPROF,NITMP)
      ZCOPHI6(KSTART:KPROF)=ZCOPHI5(KSTART:KPROF,NITMP)

!     ------------------------------------------------------------------

!     The only useful output from LAINOR2 is ZP5,ZQ5,ZU95,ZV95. In
!     the 3-d model it will be worth having a special version.

      CALL LAINOR2(KPROMA,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,KFLDN,KFLDX
     &           ,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG
     &           ,LRPLANE,LQMHW,LQMHP
     &           ,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05
     &           ,PINDX,PINDY
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH)
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,ZCOSCO6,ZSINCO6,ZSINLA6,ZCOPHI6
     &           ,ZLON5,ZLAT5
     &           ,ZP5,ZQ5
     &           ,ZU95,ZV95,ZC95
     &           ,ZZUZ9,ZZVZ9)      !!! last two arrays not used !!!

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF LAGRANGIAN TRENDS.
!              ---------------------------------

!*       4.1   MOMENTUM EQUATION.

      IF (L2TLFF) THEN  !! AD not done !!
        DO JROF=KSTART,KPROF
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
        CALL LARCHE(KPROMA,KSTART,KPROF,1,NSTTYP,ZDSTRET,RC2M1,RC2P1,
     &    RPI,ZDEPI,RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,
     &    PGESLO,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,1,ZLON,ZLAT,ZP,ZQ)
        CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP
     &       ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &       ,RA,RPI,ZLON,ZLAT,ZU0,ZV0)
!         add new estimate of advected Coriolis term:
        DO JROF=KSTART,KPROF
          ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
          ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
          PUT1(JROF) = PUT1(JROF) + ZPP*ZU0(JROF) + ZQQ*ZV0(JROF)
          PVT1(JROF) = PVT1(JROF) - ZQQ*ZU0(JROF) + ZPP*ZV0(JROF)
        ENDDO
      ENDIF

      DO JROF=KSTART,KPROF
        ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
        ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
        ZU9(JROF)=ZPP5*PUT1(JROF)-ZQQ5*PVT1(JROF)
        ZV9(JROF)=ZQQ5*PUT1(JROF)+ZPP5*PVT1(JROF)
        ZPP=ZU95(JROF)*PUT1(JROF)+ZV95(JROF)*PVT1(JROF)
        ZQQ=ZV95(JROF)*PUT1(JROF)-ZU95(JROF)*PVT1(JROF)
        ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
        ZQ(JROF)=ZQ(JROF)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
      ENDDO

      IF (LADVF.AND.LCORAN) THEN     !! LRPLANE version not done !!
!     First run LACONE on trajectory values: (=> ZU96,ZV96)
        CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP
     &       ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &       ,RA,RPI,ZLON5,ZLAT5,ZU96,ZV96)
        DO JROF=KSTART,KPROF
          ZPP=ZU96(JROF)*PUT1(JROF)+ZV96(JROF)*PVT1(JROF)
          ZQQ=ZV96(JROF)*PUT1(JROF)-ZU96(JROF)*PVT1(JROF)
          ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
          ZQ(JROF)=ZQ(JROF)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
        ENDDO
!       N.B. ZU95 and ZV95 are not altered by LACONEAD:
        CALL LACONEAD(KPROMA,KSTART,KPROF,1,NSTTYP
     &       ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN
     &       ,RA,RPI,ZLON5,ZLAT5,ZU95,ZV95,ZLON,ZLAT,ZU9,ZV9)
      ENDIF

!*       4.2   CONTINUITY EQUATION.

      IF (NVLAG.EQ.1) THEN
        DO JROF=KSTART,KPROF
          ZC0(JROF)=PSPT1(JROF)
          ZC9(JROF)=PSPT1(JROF)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          ZC9(JROF)=PSPT1(JROF)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------
!     Restore:
      ZCOSCO6(KSTART:KPROF)=ZCOSCO5(KSTART:KPROF,NITMP)
      ZSINCO6(KSTART:KPROF)=ZSINCO5(KSTART:KPROF,NITMP)
      ZSINLA6(KSTART:KPROF)=ZSINLA5(KSTART:KPROF,NITMP)
      ZCOPHI6(KSTART:KPROF)=ZCOPHI5(KSTART:KPROF,NITMP)

      CALL LAINOR2AD(KPROMA,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,KFLDN
     &           ,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG
     &           ,LRPLANE,LQMHW,LQMHP
     &           ,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0
     &           ,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05
     &           ,PINDX,PINDY
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH)
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI
     &           ,ZCOSCO6,ZSINCO6,ZSINLA6,ZCOPHI6
     &           ,ZLON,ZLAT
     &           ,ZP,ZQ
     &           ,ZU9,ZV9,ZC9
     &           ,ZLON5,ZLAT5
     &           ,ZP5,ZQ5
     &           ,ZU95,ZV95,ZC95
     &           ,ZZUZ9,ZZVZ9)
!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

      CALL LARMES2AD(KPROMA,KPROMA,KSTART,KPROF,NDGSAH,NDGENH
     &           ,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,NULOUT,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG,NITMP
     &           ,LRPLANE,LSETTLS,LLCUTRA,LELTRA
     &           ,PURL0,PVRL0,PURL,PVRL,PCL0
     &           ,PURL05,PVRL05,PURL5,PVRL5,PCL05
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RDTSA,RDTS62,RDTS22,RTDT
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH)
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &           ,PGNORDL,PGNORDM
     &           ,ZLON,ZLAT
     &           ,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI
     &           ,ZR,ZS,ZC0
     &           ,ZLON5,ZLAT5
     &           ,ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5
     &           ,ZR5,ZS5,ZUF5,ZVF5,ZC05)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LADINEAD
