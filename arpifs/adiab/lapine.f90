      SUBROUTINE LAPINE(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX
     &                 ,KBUF,KBUFP
     &                 ,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO
     &                 ,PGNORDL,PGNORDM,PINDX,PINDY
     &                 ,PURL0,PVRL0,PWRL0,PURL9,PVRL9,PURL,PVRL,PWRL
     &                 ,PX0,PX9
     &                 ,PUL9,PVL9,PTL9,PQL9
     &                 ,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9
     &                 ,PSVDL9,PSPDL9,PYL9
     &                 ,PUZ9,PVZ9,PTZ9,PQZ9
     &                 ,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9
     &                 ,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0
     &                 ,PUZ0,PVZ0,PTZ0,PQZ0
     &                 ,PO3Z0,PLZ0,PIZ0,PAZ0,PSVZ0,PDUR
     &                 ,PUT1,PVT1,PTT1,PQT1
     &                 ,PO3T1,PLT1,PIT1,PAT1,PSVT1
     &                 ,PSVDT1,PSPDT1,PYT1,PSPT1
     &                 ,PSINCO,PCOSCO,PSINLA,PCOPHI,PLEV
     &                 ,PQX,PQY,PR,PS
     &                 ,PDP0,PDP9,PU9,PV9,PT9,PQ9
     &                 ,PO39,PL9,PI9,PA9,PC9,PU0
     &                 ,PV0,PT0,PQ0,PC0,PWF )


      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,
     &            NRLEVX   ,NRLATX   ,LGPO3    ,LGPL     ,LGPI     ,
     &            LGPA     ,LSPL     ,LSPI     ,LSPA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LVENIN   ,LNHDYN   ,LRPLANE  ,
     &            LCUD     ,LMESSP
      USE YOMDYN   , ONLY : RCUDWM   ,NVLAG    ,NWLAG    ,
     &            NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,
     &            VMAX1    ,VMAX2    ,VESL     ,VETAON   ,
     &            VETAOX   ,LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,
     &            LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,
     &            LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,
     &            LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,
     &            L2TLFF   ,LHVSV    ,LSETTLS  ,LELTRA
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,
     &            VCUICO   ,NVAUTF   ,NVAUTN   ,NINDLAT  ,RDLLAT   ,
     &            NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,
     &            RC2P1    ,RC2M1    ,VRLEVX
      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
      USE YOMSC2   , ONLY : NSTABUF  ,NSLWIDE
      USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOMPHY   , ONLY : LMPHYS

#ifdef DOC
!**** *LAPINE* - semi-LAgrangian scheme:
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!**   Interface.
!     ----------
!        *CALL* *LAPINE(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          KBUF    - number of buffers.
!          KBUFP   - position of the latitudes in the buffer.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector pointed towards the
!                    true North pole.
!          PGNORDM - meridian component of the vector pointed towards the
!                    true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL9   - U-component of the wind, to be interpolated at the
!                    origin point if L2TLFF=.T. and not lagged physics.
!          PVRL9   - V-component of the wind, to be interpolatedat the
!                    origin point if L2TLFF=.T. and not lagged physics..
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PWRL    - W-component of the wind for research of medium point.
!          PX0     - 2D quantity to interpolate at the medium point
!                    in the continuity equation or linearly at the
!                    departure point if NVLAG=3.
!          PX9     - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PTL9    - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PQL9    - Quantity to interpolate at the origin point in the
!                    humidity equation.
!          PO3L9   - Quantity to interpolate at the origin point for
!                    ozone mixing ratio (EC).
!          PLL9    - Quantity to interpolate at the origin point for
!                    cloud liquid water.
!          PIL9    - Quantity to interpolate at the origin point for
!                    cloud ice.
!          PAL9    - Quantity to interpolate at the origin point for
!                    cloud fraction.
!          PSVL9   - Quantity to interpolate at the origin point in the
!                    passive scalar equations.
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PSVDL9  - 3D quantity to interpolate at the origin point
!                    in the vertical divergence equation.
!          PSPDL9  - 3D quantity to interpolate at the origin point
!                    in the pressure departure equation.
!          PYL9    - 3D quantity to interpolate at the origin point
!                    in the Y-term s.-i. n.-h. iterations.
!          PUZ9    - Quantity to interpolate at O or M according to NWLAG 
!                    in the U-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PVZ9    - Quantity to interpolate at O or M according to NWLAG
!                    in the V-component of the wind equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PTZ9    - Quantity to interpolate at O or M according to NTLAG
!                    in the temperature equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PQZ9    - Quantity to interpolate at O or M according to NQLAG
!                    in the specific humidity equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PO3Z9   - Quantity to interpolate at the origin point for
!                    ozone mixing ratio: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PLZ9    - Quantity to interpolate at the origin point for
!                    cloud liquid water: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PIZ9    - Quantity to interpolate at the origin point for
!                    cloud ice: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PAZ9    - Quantity to interpolate at the origin point for
!                    cloud fraction: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PSVZ9   - Quantity to interpolate at the origin point in the
!                    passive scalars equation: part containing
!                    the semi-lagrangian vertical advection in the case
!                    of non interpolating vertical scheme.
!          PUL0    - Quantity to interpolate at the medium point in the
!                    zonal wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    meridional wind equation.
!          PTL0    - Quantity to interpolate at the medium point in the
!                    temperature equation.
!          PQL0    - Quantity to interpolate at the medium point in the
!                    moisture equation.
!          PCL0    - 3D quantity to interpolate at the medium point in the
!                    continuity equation.
!          PSVDL0  - 3D quantity to interpolate at the medium point in the
!                    vertical divergence equation.
!          PSPDL0  - 3D quantity to interpolate at the medium point in the
!                    pressure departure equation.
!          PUZ0    - Part of the t term evaluated at the final point in
!                    the U-component of the wind equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PVZ0    - Part of the t term evaluated at the final point in
!                    the V-component of the wind equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PTZ0    - Part of the t term evaluated at the final point in
!                    the temperature equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PQZ0    - Part of the t term evaluated at the final point in
!                    the specific humidity equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PO3Z0   - Part of the t term evaluated at the final point in
!                    the ozone mixing ratio, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PLZ0    - Part of the t term evaluated at the final point in
!                    the cloud liquid water, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PIZ0    - Part of the t term evaluated at the final point in
!                    the cloud ice, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PAZ0    - Part of the t term evaluated at the final point in
!                    the cloud fraction, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PSVZ0   - Part of the t term evaluated at the final point in
!                    the passive scalars equation, containing the
!                    semi-lagrangian vertical advection in the case of
!                    non interpolating vertical scheme.
!          PDUR    - Longitudinal derivatives of all fields at the origin point
!                    for CUD interpolation.

!        INPUT AND OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PTT1    - t+dt temperature.
!          PQT1    - t+dt humidity.
!          PO3T1   - t+dt ozone mixing ratio.
!          PLT1    - t+dt cloud liquid water.
!          PIT1    - t+dt cloud ice.
!          PAT1    - t+dt cloudiness.
!          PSVT1   - t+dt passive scalars.
!          PSVDT1  - t+dt vertical divergence.
!          PSPDT1  - t+dt pressure departure.
!          PYT1    - t+dt Y-term for the s.-i. n.-h. iterations.
!          PSPT1   - t+dt ground pressure term ps or ln(ps).

!        WORKSPACE: work arrays put as dummy arguments only to save memory.
!          These quantities are used in 'CALL LARMES/ELARMES' or 'CALL LAINOR',
!          so see comments in these subroutines for meaning.

!          PSINCO
!          PCOSCO
!          PSINLA
!          PCOPHI
!          PLEV
!          PQX
!          PQY
!          PR
!          PS
!          PDP0
!          PDP9
!          PU9
!          PV9
!          PT9
!          PQ9
!          PO39
!          PL9
!          PI9
!          PA9
!          PC9
!          PU0
!          PV0
!          PT0
!          PQ0
!          PC0
!          PWF

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMES  - Computes the medium point coordinates then
!     ----------              interpolations at this point.
!                   ELARMES - idem for plane geometry.
!                   LAINOR  - Computes the origin point coordinates then
!                             interpolations at this point.
!                   LACONE  - Analytical computation of 2*Omega*Vec*r if
!                             LADVF=.T. and LCORAN=.T.
!                   LARCHE
!                   Called by CPGLAG.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP).  22/11/1991.
!        K. YESSAD: FEBRUARY 1992.
!        K. YESSAD: MAY 1992.
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        M.HAMRUD: 94-01-31 Memory savings (use of "work-space")
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-10-17 M. Tolstykh: CUD interpolation, variable decentering
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Constant part of decentering factor becomes VESLA for
!               explicit terms and vertical residual advections.
!        R. BUBNOVA (22 JAN 1995):
!             - Plane geometry, after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!             - Second-order decentering in two-time level SL scheme.
!             - DO loops updated according to F90 norms.
!        K. YESSAD (MARCH 1996):
!             - New option LCORAN=.T. (analytical computation of 2*Omega*Vec*r).
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified 96-04-17 by C. Temperton:
!             - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Removal of variable uncentering.
!        Modified 96-10-23 by C. Temperton / M. Hortal:
!             - Analytic treatment of Coriolis term in 2TL scheme for
!               option L2TLFF=T.
!        Modified 97-05-19 by C. Temperton: LCUTRA option added      
!               (only used for 2D model)
!        Modified by K. YESSAD (MAY 1998): adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - VESLA is replaced by VESL.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!             - replace NDGSA,NDGEN by NDGSAG,NDGENG
!             - adaptation of L2TLFF to NSTTYP=2 (correction of residual bugs).
!             - LRPLANE version of L2TLFF.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call
!               and in calls to LARMES and LAINOR.
!        Modified 98-12-18 by K. YESSAD and I. GOSPODINOV: option LELTRA.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


!     INPUT:
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KSTGLO
      INTEGER,INTENT(IN) ::  KASLB1
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KBUF
      INTEGER,INTENT(IN) ::  KBUFP(NDGSAG:NDGENG)
      REAL,INTENT(IN) ::  PCOLON (KPROMA )
      REAL,INTENT(IN) ::  PSILON (KPROMA )
      REAL,INTENT(IN) ::  PGM    (KPROMA )
      REAL,INTENT(IN) ::  PGEMU  (KPROMA )
      REAL,INTENT(IN) ::  PGSQM2 (KPROMA )
      REAL,INTENT(IN) ::  PGECLO (KPROMA )
      REAL,INTENT(IN) ::  PGESLO (KPROMA )
      REAL,INTENT(IN) ::  PGNORDL(KPROMA )
      REAL,INTENT(IN) ::  PGNORDM(KPROMA )
      REAL,INTENT(IN) ::  PINDX  (KPROMA )
      REAL,INTENT(IN) ::  PINDY  (KPROMA )
      REAL,INTENT(IN) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PWRL0 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PURL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVRL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PURL  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PVRL  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PWRL  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PX0   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PX9   (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PO3L9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PLL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PIL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PAL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVL9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSPDL9(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PYL9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PO3Z9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PLZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PIZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PAZ9  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVZ9 (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PTL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PQL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSVDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PSPDL0(KASLB1,KFLDN:KFLDX,KBUF)
      REAL,INTENT(IN) ::  PUZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PVZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PTZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PQZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PO3Z0 (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PLZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PIZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PAZ0  (KASLB1,NFLEVG)
      REAL,INTENT(IN) ::  PSVZ0 (KASLB1,NFLEVG+2,NFPASS)
      REAL,INTENT(IN) ::  PDUR  (KASLB1,KFLDN:KFLDX,KBUF)

!     INPUT AND OUTPUT:
      REAL,INTENT(INOUT) ::  PUT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PVT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PTT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PQT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PO3T1 (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PLT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PIT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PAT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PSVT1 (KPROMA,NFLEVG,NFPASS)
      REAL,INTENT(INOUT) ::  PSVDT1(KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PSPDT1(KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PYT1  (KPROMA,NFLEVG)
      REAL,INTENT(INOUT) ::  PSPT1 (KPROMA)

!     WORKSPACE:

!     trigonometric arrays.

      REAL PSINCO(KPROMA,NFLEVG)
      REAL PCOSCO(KPROMA,NFLEVG)
      REAL PSINLA(KPROMA,NFLEVG)
      REAL PCOPHI(KPROMA,NFLEVG)
      REAL PLEV  (KPROMA,NFLEVG)
      REAL PQX   (KPROMA,NFLEVG)
      REAL PQY   (KPROMA,NFLEVG)
      REAL PR    (KPROMA,NFLEVG)
      REAL PS    (KPROMA,NFLEVG)

!     interpolated quantities arrays.

      REAL PDP0(KPROMA,NFLEVG)
      REAL PDP9(KPROMA,NFLEVG)
      REAL PU9 (KPROMA,NFLEVG)
      REAL PV9 (KPROMA,NFLEVG)
      REAL PT9 (KPROMA,NFLEVG)
      REAL PQ9 (KPROMA,NFLEVG)
      REAL PO39(KPROMA,NFLEVG)
      REAL PL9 (KPROMA,NFLEVG)
      REAL PI9 (KPROMA,NFLEVG)
      REAL PA9 (KPROMA,NFLEVG)
      REAL PC9 (KPROMA,NFLEVG)
      REAL PU0 (KPROMA,NFLEVG)
      REAL PV0 (KPROMA,NFLEVG)
      REAL PT0 (KPROMA,NFLEVG)
      REAL PQ0 (KPROMA,NFLEVG)
      REAL PC0 (KPROMA,NFLEVG)
      REAL PWF (KPROMA,NFLEVG)

!     LOCAL:

!     interpolated quantities arrays.

      REAL ZSV9(KPROMA,NFLEVG,NFPASS)
      REAL ZUZ9(KPROMA,NFLEVG)
      REAL ZVZ9(KPROMA,NFLEVG)
      REAL ZTZ9(KPROMA,NFLEVG)
      REAL ZQZ9(KPROMA,NFLEVG)
      REAL ZO3Z9(KPROMA,NFLEVG)
      REAL ZLZ9(KPROMA,NFLEVG)
      REAL ZIZ9(KPROMA,NFLEVG)
      REAL ZAZ9(KPROMA,NFLEVG)
      REAL ZSVZ9(KPROMA,NFLEVG,NFPASS)
!     * for NH:
      REAL,ALLOCATABLE :: ZSVD0(:,:), ZSPD0(:,:)
      REAL,ALLOCATABLE :: ZSVD9(:,:), ZSPD9(:,:), ZY9(:,:)

!     geographical parameters.

      REAL ZGMDTX(KPROMA)
      REAL ZGMDTY(KPROMA)
      REAL ZINEZV(KPROMA)
      REAL ZLON(KPROMA,NFLEVG)
      REAL ZLAT(KPROMA,NFLEVG)
      REAL ZLSDEPI(NDGSAH:NDGENH)

      INTEGER IDLX(NFLEVG)
      INTEGER ISTALAT(NDGSAH:NDGENH)

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!              ---------------------------

      ZDEPI  =2.*RPI
      ZPIS2  =0.5*RPI

      ZDSTRET=2.*RSTRET
      IF (LMESSP) THEN
        DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,
     &   MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
          IGLGLO=JGL+NFRSTLOFF
          ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO))/ZDEPI
        ENDDO
      ELSE
        DO JGL=NDGSAG,NDGENG
          ZLSDEPI(JGL)=REAL(NLOENG(JGL))/ZDEPI
        ENDDO
      ENDIF

      IF(LNHDYN) THEN
        ALLOCATE (ZSVD0(KPROMA,NFLEVG),ZSPD0(KPROMA,NFLEVG))
        ALLOCATE (ZSVD9(KPROMA,NFLEVG),ZSPD9(KPROMA,NFLEVG))
        ALLOCATE (ZY9(KPROMA,NFLEVG))
      ENDIF              

      DO JLEV=1,NFLEVG
        IDLX(JLEV)=0
      ENDDO
      LLADVL=.FALSE.
      LLADVI=.FALSE.
      LLADVA=.FALSE.
      IF(LADVAMV) THEN
        IF(LSPL.OR.LGPL) LLADVL=.TRUE.
        IF(LSPI.OR.LGPI) LLADVI=.TRUE.
        IF(LSPA.OR.LGPA) LLADVA=.TRUE.
      ENDIF
      IF(LCUD) THEN
        ICUDM=0
        ICUDO=1
      ELSE
        ICUDM=0
        ICUDO=0
      ENDIF

      LLHVSV=(NFPASS.GT.0).AND.LHVSV
      IF (LLHVSV.AND.(.NOT.LVENIN)) THEN
        IHVIM=0
        IHVIO=1
      ELSE
        IHVIM=0
        IHVIO=0
      ENDIF

!     Dirty specification of LCUTRA:
      LLCUTRA=.FALSE.

      LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

      IF(LRPLANE) THEN
        ZDLUN=REAL(NDLUN)
        ZDLUX=REAL(NDLUX)
        ZDGUN=REAL(NDGUN)
        ZDGUX=REAL(NDGUX)
        DO JROF = KSTART, KPROF
          ZGMDTX (JROF)=0.5*PGM(JROF)*RTDT/EDELX
          ZGMDTY (JROF)=0.5*PGM(JROF)*RTDT/EDELY
          ZINEZV(JROF)=MAX(0.,SIGN(1.,(PINDX(JROF)-ZDLUN)*
     &     (ZDLUX-PINDX(JROF))))*
     &     MAX(0.,SIGN(1.,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
        ENDDO
      ENDIF

      ZESGM=1.-VESL
      ZESGP=1.+VESL

      DO JGL=NDGSAH,NDGENH
        IF( LMESSP )THEN
          ISTALAT(JGL)=NSLOFF(JGL)
        ELSE
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

!     Warning: ZSVL0,PO3Z9,PLZ9,PIZ9,PAZ9,PDUR,
!              ZSV0,ZO3Z9,ZLZ9,ZIZ9,ZAZ9
!              are not used in this call of LARMES or ELARMES.

      LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
      IF (LRPLANE) THEN

        CALL ELARMES(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH
     &   ,NDGENH,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &   ,ICUDM,IHVIM,LHVSV
     &   ,NFPASS,NULOUT,KBUF,ISTALAT,KBUFP
     &   ,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG
     &   ,NITMP,VMAX1,VMAX2,LVENIN,LRPLANE,LLSETTLS,LLCUTRA,LELTRA
     &   ,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP
     &   ,LQMQ,LQMHQ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD
     &   ,LGPO3,LLADVL,LLADVI,LLADVA
     &   ,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL
     &   ,PUL0,PVL0,PTL0,PQL0,ZSVL0,PCL0,PX0,PSVDL0,PSPDL0
     &   ,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9
     &   ,PDUR
     &   ,PINDX,PINDY,ZGMDTX,ZGMDTY
     &   ,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX
     &   ,NINDLAT,RDLLAT,NRLATX
     &   ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &   ,RDTSA,RDTS62,RDTS22,RTDT
     &   ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &   ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &   ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PGNORDL,PGNORDM
     &   ,ZLON,ZLAT
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IDLX
     &   ,PR,PS,PDP0,PU0,PV0,PT0,PQ0,ZSV0
     &   ,PC0,ZSVD0,ZSPD0,PWF,ZUZ9,ZVZ9,ZTZ9,ZQZ9,ZO3Z9,ZLZ9
     &   ,ZIZ9,ZAZ9)

      ELSE

        CALL LARMES(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH
     &   ,NDGENH,KFLDN,KFLDX
     &   ,NDLUN,NDLUX,NDGUN,NDGUX
     &   ,ICUDM,IHVIM,LHVSV
     &   ,NFPASS,NULOUT,KBUF,ISTALAT,KBUFP
     &   ,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG
     &   ,NITMP,VMAX1,VMAX2,LVENIN,LRPLANE,LLSETTLS,LLCUTRA,LELTRA
     &   ,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP
     &   ,LQMQ,LQMHQ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD
     &   ,LGPO3,LLADVL,LLADVI,LLADVA
     &   ,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL
     &   ,PUL0,PVL0,PTL0,PQL0,ZSVL0,PCL0,PX0,PSVDL0,PSPDL0
     &   ,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9
     &   ,PDUR
     &   ,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX
     &   ,NINDLAT,RDLLAT,NRLATX
     &   ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &   ,RDTSA,RDTS62,RDTS22,RTDT
     &   ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &   ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &   ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &   ,PGNORDL,PGNORDM
     &   ,ZLON,ZLAT
     &   ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IDLX
     &   ,PR,PS,PDP0,PU0,PV0,PT0,PQ0,ZSV0
     &   ,PC0,ZSVD0,ZSPD0,PWF,ZUZ9,ZVZ9,ZTZ9,ZQZ9,ZO3Z9,ZLZ9
     &   ,ZIZ9,ZAZ9)

      ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

      CALL LAINOR(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN
     &           ,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX
     &           ,ICUDO,IHVIO,LHVSV
     &           ,NFPASS,KBUF,ISTALAT,KBUFP
     &           ,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG,LVENIN,LRPLANE
     &           ,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP,LQMQ,LQMHQ
     &           ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD
     &           ,LGPO3,LLADVL,LLADVI,LLADVA,LL2TLFFO
     &           ,PURL9,PVRL9
     &           ,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PQL9
     &           ,PO3L9,PLL9,PIL9,PAL9,PSVL9,PCL9,PX9,PX0
     &           ,PSVDL9,PSVDL0,PSPDL9,PSPDL0,PYL9
     &           ,PUZ9,PVZ9,PTZ9,PQZ9
     &           ,PO3L9,PLZ9,PIZ9,PAZ9,PSVZ9,PDUR,PINDX,PINDY
     &           ,VETAF,VETAH,VETAON,VETAOX
     &           ,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX
     &           ,NINDLAT,RDLLAT,NRLATX
     &           ,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2
     &           ,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)
     &           ,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM
     &           ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,IDLX
     &           ,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IPTX
     &           ,ZLON,ZLAT
     &           ,PQX,PQY
     &           ,PDP9,PDP0,PU9,PV9,PT9,PQ9
     &           ,PO3L9,PL9,PI9,PA9,ZSV9,PC9,ZSVD9,ZSPD9,ZY9
     &           ,ZUZ9,ZVZ9,ZTZ9,ZQZ9
     &           ,ZO3Z9,ZLZ9,ZIZ9,ZAZ9,ZSVZ9)

!     ------------------------------------------------------------------

!*       4.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.
!              ----------------------------------------------------

!        4.1   ADD CONTRIBUTIONS COMMON TO SLI AND SLNI SCHEMES.

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)-PQY(JROF,JLEV)*PGNORDL(JROF)
          ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)+PQX(JROF,JLEV)*PGNORDL(JROF)
          IF (NWLAG.EQ.1) THEN
            ZRR=PR(JROF,JLEV)*PGNORDM(JROF)-PS(JROF,JLEV)*PGNORDL(JROF)
            ZSS=PS(JROF,JLEV)*PGNORDM(JROF)+PR(JROF,JLEV)*PGNORDL(JROF)
            PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &       +ZRR*PU0(JROF,JLEV)+ZSS*PV0(JROF,JLEV)
     &       +ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
            PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &       -ZSS*PU0(JROF,JLEV)+ZRR*PV0(JROF,JLEV)
     &       -ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
          ELSE
            PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &       +ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
            PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &       -ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
          ENDIF
        ENDDO
      ENDDO

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          IF (NTLAG.EQ.1) THEN
            PTT1(JROF,JLEV) =
     &       PTT1(JROF,JLEV)+PT9(JROF,JLEV)+PT0(JROF,JLEV)
          ELSE
            PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PT9(JROF,JLEV)
          ENDIF
          IF (LVENIN.AND.NQLAG.EQ.1) THEN
            PQT1(JROF,JLEV) =
     &       PQT1(JROF,JLEV)+PQ9(JROF,JLEV)+PQ0(JROF,JLEV)
          ELSE
            PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+PQ9(JROF,JLEV)
          ENDIF
          IF(LGPO3) THEN
            PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)+PO39(JROF,JLEV)
          ENDIF
          IF(LLADVL) THEN
            PLT1(JROF,JLEV)=PLT1(JROF,JLEV)+PL9(JROF,JLEV)
          ENDIF
          IF(LLADVI) THEN
            PIT1(JROF,JLEV)=PIT1(JROF,JLEV)+PI9(JROF,JLEV)
          ENDIF
          IF(LLADVA) THEN
            PAT1(JROF,JLEV)=PAT1(JROF,JLEV)+PA9(JROF,JLEV)
          ENDIF
          IF(LNHDYN) THEN
            IF (NSVDLAG.EQ.1) THEN
              PSVDT1(JROF,JLEV)=
     &         PSVDT1(JROF,JLEV)+ZSVD9(JROF,JLEV)+ZSVD0(JROF,JLEV)
            ELSE
              PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+ZSVD9(JROF,JLEV)
            ENDIF
            IF (NSPDLAG.EQ.1) THEN
              PSPDT1(JROF,JLEV)=
     &         PSPDT1(JROF,JLEV)+ZSPD9(JROF,JLEV)+ZSPD0(JROF,JLEV)
            ELSE
              PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)+ZSPD9(JROF,JLEV)
            ENDIF
            PYT1(JROF,JLEV)=PYT1(JROF,JLEV)+ZY9(JROF,JLEV)
          ENDIF
        ENDDO
      ENDDO

      DO JVAR=1,NFPASS
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)
     &                           +ZSV9(JROF,JLEV,JVAR)
          ENDDO
        ENDDO
      ENDDO

!        4.2   SPECIAL TREATMENT OF CORIOLIS TERM.

      IF (LADVF.AND.LCORAN) THEN

        IF (LRPLANE) THEN

!*        calculation of LACONE done already in ELARCHE -> results are in
!         zlon, zlat tables.

          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              PU9(JROF,JLEV) = ZLON(JROF,JLEV)
              PV9(JROF,JLEV) = ZLAT(JROF,JLEV)
            ENDDO
          ENDDO

        ELSE

          CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP
     &               ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI
     &               ,ZLON,ZLAT,PU9,PV9)

        ENDIF

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
            ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
            PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &                     +ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
            PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &                     -ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
          ENDDO
        ENDDO

      ENDIF

!     Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!     Works for the following configurations:
!      - 3TL SLI scheme, LADVF=.T., LCORAN=.T. or
!        2TL SL scheme, LADVF=.T., LCORAN=.T.,
!      - NWLAG=3.

      IF (L2TLFF) THEN

        IF (LRPLANE) THEN

!         * compute new origin point:
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
              ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
              ZPP9=PQX(JROF,JLEV)
              ZQQ9=PQY(JROF,JLEV)
              ZPP1=PGNORDM(JROF)
              ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
              ZUT1=0.5*(
     &          ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)
     &         +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))
              ZVT1=0.5*(
     &         -ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)
     &         -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))
!             * subtract old estimate of advected Coriolis term:
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         -ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         +ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
!             * compute new origin point:
              ZTXO=PINDX(JROF)-2.*ZUT1*ZGMDTX(JROF)
              ZTYO=PINDY(JROF)-2.*ZVT1*ZGMDTY(JROF)
              ZLON(JROF,JLEV)
     &         =ZTXO*ZINEZV(JROF)+PINDX(JROF)*(1.-ZINEZV(JROF))
              ZLAT(JROF,JLEV)
     &         =ZTYO*ZINEZV(JROF)+PINDY(JROF)*(1.-ZINEZV(JROF))
              ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
              ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
              PCOSCO(JROF,JLEV)=ZTXO*ZINEZV(JROF)
     &         +PINDX(JROF)*(1.-ZINEZV(JROF))
              PSINCO(JROF,JLEV)=ZTYO*ZINEZV(JROF)
     &         +PINDY(JROF)*(1.-ZINEZV(JROF))
            ENDDO
          ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
          CALL ELARCHE(KPROMA,KSTART,KPROF,NFLEVG
     &     ,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PQX,PQY,ZLON,ZLAT)
          PU9(KSTART:KPROF,1:NFLEVG)=ZLON(KSTART:KPROF,1:NFLEVG)
          PV9(KSTART:KPROF,1:NFLEVG)=ZLAT(KSTART:KPROF,1:NFLEVG) 
!         * add new estimate of advected Coriolis term:
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
              ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         +ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         -ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
            ENDDO
          ENDDO

        ELSE

!         * compute new origin point:
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
              ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
              ZPP9=PQX(JROF,JLEV)
              ZQQ9=PQY(JROF,JLEV)
              ZPP1=PGNORDM(JROF)
              ZQQ1=-PGNORDL(JROF)
!             * new estimate of trajectory wind:
              ZUT1=0.5*(
     &          ZPP1*PUT1(JROF,JLEV)+ZQQ1*PVT1(JROF,JLEV)
     &         +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))
              ZVT1=0.5*(
     &         -ZQQ1*PUT1(JROF,JLEV)+ZPP1*PVT1(JROF,JLEV)
     &         -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))
!             * subtract old estimate of advected Coriolis term:
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         -ZPP*PU9(JROF,JLEV)-ZQQ*PV9(JROF,JLEV)
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         +ZQQ*PU9(JROF,JLEV)-ZPP*PV9(JROF,JLEV)
!             * compute new origin point:
              ZPHI=0.5*RTDT*SQRT(ZUT1*ZUT1+ZVT1*ZVT1)/RA
              ZCOPHI=1.0-0.5*ZPHI*ZPHI
              ZSINX=ZCOPHI*RTDT*(1.0-ZPHI*ZPHI/6.0)/RA
              PSINLA(JROF,JLEV)=PGEMU(JROF)*(2.0*ZCOPHI*ZCOPHI-1.0)
     &         -ZVT1*PGSQM2(JROF)*ZSINX
              PCOSCO(JROF,JLEV)=PGSQM2(JROF)*(2.0*ZCOPHI*ZCOPHI-1.0)
     &         +ZVT1*PGEMU(JROF)*ZSINX
              PSINCO(JROF,JLEV)=-ZUT1*ZSINX
              PCOPHI(JROF,JLEV)=2.0*ZCOPHI*ZCOPHI-1.0
            ENDDO
          ENDDO
!         * compute rotation matrix and Coriolis term at the new origin point.
          CALL LARCHE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP,ZDSTRET
     &     ,RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN
     &     ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO
     &     ,PCOSCO,PSINCO,PSINLA,PCOPHI,1,ZLON,ZLAT,PQX,PQY)
          CALL LACONE(KPROMA,KSTART,KPROF,NFLEVG,NSTTYP
     &     ,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI
     &     ,ZLON,ZLAT,PU9,PV9)
!         * add new estimate of advected Coriolis term:
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
              ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         +ZPP*PU9(JROF,JLEV)+ZQQ*PV9(JROF,JLEV)
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         -ZQQ*PU9(JROF,JLEV)+ZPP*PV9(JROF,JLEV)
            ENDDO
          ENDDO

        ENDIF

      ENDIF

!        4.3   ADD ADDITIONAL CONTRIBUTIONS FOR SLNI SCHEME.

      IF (LVENIN) THEN

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            IF (LVADRES) THEN
              ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
     &         /SIGN(MAX(1.E-30,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
            ELSE
              ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
            ENDIF
            IF (NWLAG.EQ.1) THEN
              ZRR=PR(JROF,JLEV)*PGNORDM(JROF)
     &         -PS(JROF,JLEV)*PGNORDL(JROF)
              ZSS=PS(JROF,JLEV)*PGNORDM(JROF)
     &         +PR(JROF,JLEV)*PGNORDL(JROF)
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         +2.*ZDV*(ZRR*ZUZ9(JROF,JLEV)+ZSS*ZVZ9(JROF,JLEV))
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         +2.*ZDV*(-ZSS*ZUZ9(JROF,JLEV)+ZRR*ZVZ9(JROF,JLEV))
            ELSE
              ZPP=PQX(JROF,JLEV)*PGNORDM(JROF)
     &         -PQY(JROF,JLEV)*PGNORDL(JROF)
              ZQQ=PQY(JROF,JLEV)*PGNORDM(JROF)
     &         +PQX(JROF,JLEV)*PGNORDL(JROF)
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         +ZDV*(PUZ0(JROF,JLEV)*ZESGP
     &         +(ZPP*ZUZ9(JROF,JLEV)+ZQQ*ZVZ9(JROF,JLEV))
     &         *ZESGM)
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         +ZDV*(PVZ0(JROF,JLEV)*ZESGP
     &         +(-ZQQ*ZUZ9(JROF,JLEV)+ZPP*ZVZ9(JROF,JLEV))
     &         *ZESGM)
            ENDIF
          ENDDO
        ENDDO

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            IF (LVADRES) THEN
              ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
     &         /SIGN(MAX(1.E-30,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
            ELSE
              ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
            ENDIF
            IF (NTLAG.EQ.1) THEN
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+2.*ZDV*ZTZ9(JROF,JLEV)
            ELSE
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+ZDV*(ZTZ9(JROF,JLEV)
     &         *ZESGM+PTZ0(JROF,JLEV)*ZESGP)
            ENDIF
            IF (NQLAG.EQ.1) THEN
              PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+2.*ZDV*ZQZ9(JROF,JLEV)
            ELSEIF (NQLAG.EQ.2) THEN
              PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+ZDV*(ZQZ9(JROF,JLEV)
     &         *ZESGM+PQZ0(JROF,JLEV)*ZESGP )
            ENDIF
            IF(LGPO3) THEN
              PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)+ZDV*
     &         (ZO3Z9(JROF,JLEV)*ZESGM+PO3Z0(JROF,JLEV)*ZESGP)
            ENDIF
            IF(LLADVL) THEN
              PLT1(JROF,JLEV)=PLT1(JROF,JLEV)+ZDV*
     &         (ZLZ9(JROF,JLEV)*ZESGM+PLZ0(JROF,JLEV)*ZESGP)
            ENDIF
            IF(LLADVI) THEN
              PIT1(JROF,JLEV)=PIT1(JROF,JLEV)+ZDV*
     &         (ZIZ9(JROF,JLEV)*ZESGM+PIZ0(JROF,JLEV)*ZESGP)
            ENDIF
            IF(LLADVA) THEN
              PAT1(JROF,JLEV)=PAT1(JROF,JLEV)+ZDV*
     &         (ZAZ9(JROF,JLEV)*ZESGM+PAZ0(JROF,JLEV)*ZESGP)
            ENDIF
          ENDDO
        ENDDO

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              IF (LVADRES) THEN
                ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
     &           /SIGN(MAX(1.E-30,ABS(PWF(JROF,JLEV))),PWF(JROF,JLEV))
              ELSE
                ZDV=0.5*(VETAF(JLEV)-PLEV(JROF,JLEV))
              ENDIF
              PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)
     &         +ZDV*(ZSVZ9(JROF,JLEV,JVAR)*ZESGM
     &         +PSVZ0(JROF,JLEV,JVAR)*ZESGP )
            ENDDO
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       5.    ADD QUANTITIES INTERPOLATED AT THE MEDIUM AND ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.
!              ----------------------------------------------------

      IF (NVLAG.EQ.1) THEN

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*
     &       (PDP9(JROF,JLEV)+PDP0(JROF,JLEV)+PC0(JROF,JLEV))
          ENDDO
        ENDDO

      ELSEIF (NVLAG.EQ.2) THEN

        IF (LVENIN) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              PDP9(JROF,JLEV)=0.
            ENDDO
          ENDDO
        ENDIF

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*
     &       (PDP9(JROF,JLEV)+PC9(JROF,JLEV))
          ENDDO
        ENDDO

      ELSEIF (NVLAG.EQ.3) THEN

        IF (LVENIN) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KSTART,KPROF
              PDP0(JROF,JLEV)=0.
            ENDDO
          ENDDO
        ENDIF

        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PSPT1(JROF)=PSPT1(JROF)+VDELB(JLEV)*
     &       (PDP9(JROF,JLEV)+PC9(JROF,JLEV)+PDP0(JROF,JLEV))
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       6.    FINISH
!              ------

!     * Deallocation
      IF(LNHDYN) THEN
        IF (ALLOCATED (ZSVD0)) DEALLOCATE (ZSVD0)
        IF (ALLOCATED (ZSPD0)) DEALLOCATE (ZSPD0)
        IF (ALLOCATED (ZSVD9)) DEALLOCATE (ZSVD9)
        IF (ALLOCATED (ZSPD9)) DEALLOCATE (ZSPD9)
        IF (ALLOCATED (ZY9)) DEALLOCATE (ZY9)
      ENDIF

      RETURN
      END SUBROUTINE LAPINE
