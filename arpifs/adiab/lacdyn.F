      SUBROUTINE LACDYN(CDCONF,KPROMA,KPROMNH,KSTART,KPROF,KFPASS,PDT
     &                 ,PUT9  ,PVT9  ,PTT9  ,PQT9  ,PSVDT9,PSPDT9
     &                 ,PLT9  ,PIT9  ,PAT9  ,PO3T9 ,PSVT9
     &                 ,PDIVT9,PSPT9 ,PTT9L ,PTT9M ,PSPDT9L,PSPDT9M      
     &                 ,PSPT9L,PSPT9M,PRES9
     &                 ,PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9
     &                 ,PSVDNLT9,PSPDNLT9,PYNLT9,PLHU9 , PLHV9
     &                 ,PUT0  ,PVT0  ,PTT0  ,PQT0
     &                 ,PLT0  ,PIT0  ,PAT0  ,PO3T0
     &                 ,PSVT0 ,PSVDT0,PSPDT0,PDIVT0,PSPT0
     &                 ,PTT0L ,PTT0M ,PSPDT0L,PSPDT0M,PSPT0L,PSPT0M
     &                 ,PRES0 ,PRES0F,PKAP  ,PDELP9
     &                 ,PLNPR0,PLNPR9,PALPH0,PRRED0,PRTR0
     &                 ,PDELP0,PRDELP,PEVEL ,PVVEL ,PSGRTL,PSGRTM,PEVT
     &                 ,PGPHL ,PGPHM ,PGRAWL,PGRAWM,PLHU0 ,PLHV0
     &                 ,PGM   ,PRCORI,POMVRL,POMVRM,PSQM2
     &                 ,PRATAX,PRATAH,POROG ,POROGL,POROGM
     &                 ,POROGLL,POROGMM,POROGLM
     &                 ,PTSOL ,PQSOL
     &                 ,PUL9  ,PVL9  ,PTL9  ,PQL9
     &                 ,PLL9  ,PIL9  ,PAL9  ,PO3L9 ,PSVL9 ,PCL9
     &                 ,PSVDL9,PSPDL9
     &                 ,PUL0  ,PVL0  ,PTL0  ,PQL0  ,PCL0  ,PX9   
     &                 ,PSVDL0,PSPDL0,PYL9  ,PX0
     &                 ,PUL99 ,PVL99 ,PTL99 ,PCL99 ,PX99
     &                 ,PUZ9  ,PVZ9  ,PTZ9  ,PQZ9
     &                 ,PLZ9  ,PIZ9  ,PAZ9  ,PO3Z9 ,PSVZ9
     &                 ,PUT1  ,PVT1  ,PTT1  ,PQT1
     &                 ,PLT1  ,PIT1  ,PAT1  ,PO3T1 ,PSVT1 ,PSPT1 
     &                 ,PSVDT1,PSPDT1,PYT1 
     &                 ,PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9
     &                 ,PUSI  ,PVSI  ,PTSI  ,PSVDSI,PSPDSI,PSPSI
     &                 ,PURL  ,PVRL  ,PWRL
     &                 ,PVORT0,PUT0L,PVT0L)


      USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN    ,LGPL     ,
     &            LGPI     ,LGPA     ,LGPO3    ,LSPL     ,LSPI     ,LSPA
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LVENIN   ,LSPRT    ,
     &            LNHDYN   ,LRPLANE  ,LSIDG    ,LRFRIC   ,LRUBC
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,
     &            RKAPPA
      USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,RKRF     ,SIALPH   ,
     &            SILNPR   ,SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,
     &            NLOSP    ,NVLAG    ,NWLAG    ,NTLAG    ,NQLAG    ,
     &            NSPDLAG  ,NSVDLAG  ,NVINTSL  ,NODEC    ,BETADT   ,
     &            SITR     ,SIRPRG   ,SIRPRN   ,VESL     ,VESLA    ,
     &            RCMSLP0  ,XIDT     ,LVADL    ,LVADRES  ,LADVAMV  ,
     &            LADVF    ,LCORAN   ,LIMPF    ,L2TLAW   ,L2TLAT   ,
     &            L2TLFF   ,LSETTLS
      USE YOMSTA   , ONLY : RTSUR
      USE YOMGEM   , ONLY : VETAH    ,VDELB    ,VETAF    ,RSTRET   ,VP00
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS

#ifdef DOC
!**** *LACDYN*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------
!          This subroutine computes the equation quantities at t-dt
!          and t at each grid-point of the colocation grid (Gauss
!          grid and poles at all levels, for the ground and for the
!          extra-level JLEV=0), except for the derivative terms
!          of CUD-5 scheme.

!**   Interface.
!     ----------
!        *CALL* *LACDYN(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - configuration.
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension of non-hydrostatic work tables
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars in grid-point space.
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     Delta t at the first time-step, 2 Delta t otherwise.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PTT9    - temperature at t-dt.
!          PQT9    - humidity at t-dt.
!          PSVDT9  - vertical divergence at t-dt.
!          PSPDT9  - pressure departure at t-dt.
!          PLT9    - liquid water at t-dt.
!          PIT9    - ice at t-dt.
!          PAT9    - cloud fraction at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PSVT9   - passive scalars at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PSPT9   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPDT9L - zonal derivative of the t-dt pressure departure.
!          PSPDT9M - meridional derivative of the t-dt pressure departure.
!          PDT     - two time-steps (one timestep for 2TL).  (input)
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PRES9   - pressure on an interlayer at t-dt.
!          PEDOTT9 - etadot at t-dt                          (input/output)
!          PUNLT9  - nonlinear term in U-equn at t-dt        (input/output)
!          PVNLT9  - nonlinear term in V-equn at t-dt        (input/output)
!          PTNLT9  - nonlinear term in T-equn at t-dt        (input/output)
!          PSPNLT9 - nonlinear term in ps-equn at t-dt       (input/output)
!          PSVDNLT9- nonlinear term in d_hat-equn at t-dt    (input/output)
!          PSPDNLT9- nonlinear term in P_hat-equn at t-dt    (input/output)
!          PYNLT9  - nonlinear term in Y-corr. s.-i. at t-dt (input/output)
!          PLHU9   - half-level u-wind at t-dt                               
!          PLHV9   - half-level v-wind at t-dt                               
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PAT0    - cloud fraction at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PSVT0   - passive scalars at t.
!          PSVDT0  - vertical divergence at t.
!          PSPDT0  - pressure departure at t.
!          PDIVT0  - divergence at t.
!          PSPT0   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t.
!          PTT0L   - zonal derivative of the t temperature.
!          PTT0M   - meridian derivative of the t temperature.
!          PSPDT0L - zonal derivative of the t pressure departure.
!          PSPDT0M - meridional derivative of the t pressure departure.
!          PSPT0L  - zonal derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PSPT0M  - meridian derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PRES0   - pressure on an interlayer at t.
!          PRES0F  - pressure on a layer at t.
!          PKAP    - R/CP at t.
!          PDELP9  - pressure depth of layers at t-dt.
!          PLNPR0  - logarithmic pressure depth of layers at t.
!          PLNPR9  - logarithmic pressure depth of layers at t-dt.
!          PALPH0  - logarithmic pressure depth of half-layers at t.
!          PRRED0  - reduced gass constant by (1.+Prond) in nh at t.
!          PRTR0   - R*T at t.
!          PDELP0  - pressure depth of layers at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
!          PVVEL   - w/P a t.
!          PEVT    - ETADOT dP/dETA at the top at t.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PGPHL   - half-level zonal geopotential gradient.
!          PGPHM   - half-level meridional geopotential gradient.
!          PGRAWL  - half-level g* zonal gradient of vertical velocity w.
!          PGRAWM  - half-level g* meridional gradient of vertical velocity w.
!          PLHU0   - half-level u-wind at t                               
!          PLHV0   - half-level v-wind at t                               
!          PGM     - map factor.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
!          PSQM2   - cosinus(latitude) on the computational sphere.
!          PRATAX  - curvature term Cx = dm/dx (used when plane).
!          PRATAH  - curvature term Cy = dm/dy (used when plane).
!          POROG   - orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.
!          POROGLL - second order zonal derivative of the orography.
!          POROGMM - second order meridional derivative of the orography.
!          POROGLM - second order crossed derivative of the orography.
!          PTSOL   - surface temperature.
!          PQSOL   - surface specific humidity.

!        INPUT/OUTPUT:
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!                    (as input contains only the t-dt physics).
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!                    (as input contains only the t-dt physics).
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!                    (as input contains only the t-dt physics).
!          PQL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!                    (as input contains only the t-dt physics).
!          PLL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud liquid water.
!                    (as input contains only the t-dt physics).
!          PIL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud ice water.
!                    (as input contains only the t-dt physics).
!          PAL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud fraction.
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC).
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    (as input contains only the t-dt physics).
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains zero).
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the vertical divergence.
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the pressure departure.
!          PUL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if NWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NWLAG=3,
!                    for the U-wind equation.
!                    (as input contains zero).
!          PVL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if NWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NWLAG=3,
!                    for the V-wind equation.
!                    (as input contains zero).
!          PTL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if NTLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NTLAG=3,
!                    for the temperature equation.
!                    (as input contains zero).
!          PQL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point for the moisture equation.
!                    (as input contains zero).
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!                    (as input contains zero).
!          PX9     - 2D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains only the t-dt physics).
!          PSVDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point for the vertical divergence.
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point for the pressure departure.
!          PYL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the Y-term in s.-i. nh iterations.
!          PX0     - 2D semi-lagrangian quantity to be interpolated at the
!                    medium point if NVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NVLAG=3 for
!                    the continuity equation.
!                    (as input contains zero).
!          PUL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: U-component.
!                    (as input contains zero).
!          PVL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: V-component.
!                    (as input contains zero).
!          PTL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the temperature equation.
!                    (as input contains zero).
!          PCL99   - 3D semi-lagrangian quantity to be interpolated at the
!                    anterior point for the continuity equation.
!                    (as input contains zero).
!          PX99    - 2D semi-lagrangian quantity to be interpolated at the
!                    anterior point for the continuity equation.
!                    (as input contains only the t-dt physics).
!          PUZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if NWLAG=2 or 3) or at the medium
!                    point (if NWLAG=1) for the wind equation: U-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PVZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if NWLAG=2 or 3) or at the medium
!                    point (if NWLAG=1) for the wind equation: V-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PTZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if NTLAG=2 or 3) or at the medium
!                    point (if NTLAG=1) for the temperature equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PQZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if NQLAG=2) or at the medium
!                    point (if NQLAG=1) for the humidity equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PLZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud liquid water (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PIZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud ice water (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PAZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud fraction (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PO3Z9   - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the ozone mixing ratio (ECMWF prognostic O3)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PSVZ9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!                    (as input contains zero).
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!                    (as input contains zero).
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
!                    (as input contains zero).
!          PQT1    - t+dt term and other final point terms
!                    for the humidity equation.
!                    (as input contains zero).
!          PLT1    - t+dt term and other final point terms
!                    for cloud liquid water.
!                    (as input contains zero).
!          PIT1    - t+dt term and other final point terms
!                    for cloud ice.
!                    (as input contains zero).
!          PAT1    - t+dt term and other final point terms
!                    for cloud fraction.
!                    (as input contains zero).
!          PO3T1   - t+dt term and other final point terms
!                    for ozone mixing ratio (EC).
!                    (as input contains zero).
!          PSVT1   - t+dt term and other final point terms
!                    for the passive scalars equation.
!                    (as input contains zero).
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.
!                    (as input contains zero).
!          PSVDT1  - t+dt term and other final point terms
!                    for the vertical divergence equation.
!                    (as input contains zero).
!          PSPDT1  - t+dt term and other final point terms
!                    for the pressure departure equation.
!                    (as input contains zero).
!          PYT1    - t+dt term and other final point terms
!                    for the Y-term in s.i. nh iterations.
!                    (as input contains zero).
!          PVORT0  - vorticity at time t
!          PUT0L   - zonal wind at tima t
!          PVT0L   - meridional wind at time t
!
!        OUTPUT:
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point if L2TLFF=.T. with not lagged physics.
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point if L2TLFF=.T. with not lagged physics.
!          PUSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the U-wind equation.
!          PVSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the V-wind equation.
!          PTSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the temperature equation.
!          PSVDSI  - Part of the t semi-implicit term evaluated at the
!                    final point in the vertical divergence equation.
!          PSPDSI  - Part of the t semi-implicit term evaluated at the
!                    final point in the pressure departure equation.
!          PSPSI   - Part of the t semi-implicit term evaluated at the
!                    final point in the continuity equation.
!          PURL    - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point) 
!          PVRL    - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point) 
!          PWRL    - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point) 


!          Warning: PSQM2
!                   are not used in this version of LACDYN but
!                   are let for possible use in the future.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           LASURE,LASSIE,LAVENT,LATTEX,LATTES,LAVAUR,LAVABO
!           Called by CPG.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routines
!          CPLGDY1 and LAGSIMP coded by Maurice IMBARD.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        D. Giard : 18.05.1992  : no "beta-term" if NNMI iteration
!        D. Giard : 30.10.1992  : CDCONF='M' for diabatic NNMI iteration
!        K. YESSAD and M. HORTAL: NOVEMBER 1992
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme with
!                   exact residual advections, option LVADRES=.T.).
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                                        with not reduced divergence.
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equation.
!        Modified 94-05-12 by C. Temperton: spectral RT option
!        Modified 94-06-29 by C. Temperton: semi-implicit Coriolis terms
!        Modified 94-09-08 M.Tolstykh: modified decentering in semi-Lag scheme
!        Modified 94-11-12 by C. Temperton: introduction of LADVF switch
!        Modified 95-02-06 by C. Temperton: two-time-level scheme
!        Modified JAN 1995 by K. YESSAD:
!          - Delta m=1: harmonisation of surface
!            values of liquid water, ice and cloudiness with eulerian
!            computations (Z[X]SOL=0 instead of Z[X]SOL=P[X]T0(NFLEVG))
!            -> additional residual advections under switch IDPSFI=1.
!          - Constant part of decentering factor becomes VESLA for explicit
!            terms and vertical residual advections.
!        Modified JAN 1995 by R. BUBNOVA:
!          - Plane geometry in momentum equation.
!        Modified AUGUST 1995 by K. YESSAD:
!          - Modularisation: call to new routines LASURE, LASSIE, LAVENT, 
!            LATTEX, LATTES and LAVAUR + some cleaning and optimisations.
!          - Possibility of having differents decentering coefficients
!            for explicit and SI terms also in the two-time level scheme.
!          - Two-time level SL scheme for NLOSP=1.
!          - Modification in continuity equation to advect: 
!             ln(ps)+zcmslp0*phisol/(Ra*Tref) instead of ln(ps) if NLOSP=0.
!             ps+zcmslp0*(psref*phisol)/(Ra*Tref) instead of ps if NLOSP=1.
!            (after an idea of Tanguay/Ritchie). 
!          - Accurate version of two-time level semi-lagrangian scheme,
!            after Tolstykh and Janousek.
!          - Second-order decentering in two-time level scheme.
!          - Modified formulation of continuity equation according to
!            Tanguay/Ritchie and Temperton.
!          - Completion of F90 norms rewritting for loops. 
!        Modified 96-03-07 by C. Temperton: removal of time-filter in
!            the two-time-level scheme
!        Modified 96-04-16 by C. Temperton: "alternative averaging" in
!            the two-time-level scheme
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC).
!        Modified MAY 1996 by M. JANOUSEK and R. BUBNOVA:
!          - Non hydrostatics.
!        Modified 96-08 by M. Hortal: New form of thermodynamic equation
!        Modified 96-10-23 by M. Hortal: L2TLFF passed to LATTEX
!        Modified OCT 1996 by K. YESSAD:
!          - Eulerian treatment of orography for T eqn: SLNI scheme.
!          - Removal of variable uncentering.
!        Modified JULY 1997 by P. Le Moigne:
!          - Dimensioning of OROGLL, OROGLM, OROGMM to KPROMNH
!        Modified November 1997 by R. Bubnova:  
!          - half-level wind computation moved up to CPG
!        Modified May 1998 by K. YESSAD: adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 98 by C. Fischer: correct PVIDT. to PDIVT. in arguments
!  ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     DUMMY ARRAYS.
!     INPUT:
!     t-dt quantities.
      REAL PUT9(KPROMA,NFLEVG)
      REAL PVT9(KPROMA,NFLEVG)
      REAL PTT9(KPROMA,NFLEVG)
      REAL PQT9(KPROMA,NFLEVG)
      REAL PSVDT9(KPROMNH,NFLEVG)
      REAL PSPDT9(KPROMNH,NFLEVG)
      REAL PLT9(KPROMA,NFLEVG)
      REAL PIT9(KPROMA,NFLEVG)
      REAL PAT9(KPROMA,NFLEVG)
      REAL PO3T9(KPROMA,NFLEVG)
      REAL PSVT9(KPROMA,NFLEVG,KFPASS)
      REAL PDIVT9(KPROMA,NFLEVG)
      REAL PSPT9(KPROMA)
      REAL PTT9L(KPROMA,NFLEVG)
      REAL PTT9M(KPROMA,NFLEVG)
      REAL PSPDT9L(KPROMNH,NFLEVG)
      REAL PSPDT9M(KPROMNH,NFLEVG)
      REAL PSPT9L(KPROMA)
      REAL PSPT9M(KPROMA)
      REAL PRES9(KPROMA,0:NFLEVG)
      REAL PLHU9(KPROMNH,0:NFLEVG)
      REAL PLHV9(KPROMNH,0:NFLEVG)
!     t quantities.
      REAL PUT0(KPROMA,NFLEVG)
      REAL PVT0(KPROMA,NFLEVG)
      REAL PTT0(KPROMA,NFLEVG)
      REAL PQT0(KPROMA,NFLEVG)
      REAL PLT0(KPROMA,NFLEVG)
      REAL PIT0(KPROMA,NFLEVG)
      REAL PAT0(KPROMA,NFLEVG)
      REAL PO3T0(KPROMA,NFLEVG)
      REAL PSVT0(KPROMA,NFLEVG,KFPASS)
      REAL PSVDT0(KPROMA,NFLEVG)
      REAL PSPDT0(KPROMA,NFLEVG)
      REAL PDIVT0(KPROMA,NFLEVG)
      REAL PSPT0(KPROMA)
      REAL PTT0L(KPROMA,NFLEVG)
      REAL PTT0M(KPROMA,NFLEVG)
      REAL PSPDT0L(KPROMA,NFLEVG)
      REAL PSPDT0M(KPROMA,NFLEVG)
      REAL PSPT0L(KPROMA)
      REAL PSPT0M(KPROMA)
      REAL PRES0(KPROMA,0:NFLEVG)
      REAL PRES0F(KPROMA,NFLEVG)
      REAL PLHU0(KPROMNH,0:NFLEVG)
      REAL PLHV0(KPROMNH,0:NFLEVG)
!     other t-dt (PDELP9) and t quantities.
      REAL PKAP(KPROMA,NFLEVG)
      REAL PDELP9(KPROMA,0:NFLEVG+1)
      REAL PLNPR0(KPROMA,NFLEVG)
      REAL PLNPR9(KPROMA,NFLEVG)
      REAL PALPH0(KPROMA,NFLEVG)
      REAL PRRED0(KPROMNH,NFLEVG)
      REAL PRTR0 (KPROMNH,NFLEVG)
      REAL PDELP0(KPROMA,0:NFLEVG+1)
      REAL PRDELP(KPROMA,NFLEVG)
      REAL PEVEL(KPROMA,0:NFLEVG)
      REAL PVVEL(KPROMA,NFLEVG)
      REAL PEVT (KPROMA)
      REAL PSGRTL(KPROMA,NFLEVG)
      REAL PSGRTM(KPROMA,NFLEVG)
      REAL PGPHL(KPROMNH,0:NFLEVG)
      REAL PGPHM(KPROMNH,0:NFLEVG)
      REAL PGRAWL(KPROMNH,0:NFLEVG)
      REAL PGRAWM(KPROMNH,0:NFLEVG)
!     geographical quantities.
      REAL PGM   (KPROMA)
      REAL PRCORI(KPROMA),POMVRL(KPROMA),POMVRM(KPROMA)
      REAL PSQM2 (KPROMA)
      REAL PRATAX(KPROMA),PRATAH(KPROMA)
      REAL POROG(KPROMA)
      REAL POROGL(KPROMA),POROGM(KPROMA)
      REAL POROGLL(KPROMNH),POROGMM(KPROMNH),POROGLM(KPROMNH)
!     surface quantities.
      REAL PTSOL(KPROMA)
      REAL PQSOL(KPROMA)
!     INPUT/OUTPUT.
!     Quantities for interpolations.
      REAL PUL9(KPROMA,NFLSA:NFLEN)
      REAL PVL9(KPROMA,NFLSA:NFLEN)
      REAL PTL9(KPROMA,NFLSA:NFLEN)
      REAL PQL9(KPROMA,NFLSA:NFLEN)
      REAL PLL9(KPROMA,NFLSA:NFLEN)
      REAL PIL9(KPROMA,NFLSA:NFLEN)
      REAL PAL9(KPROMA,NFLSA:NFLEN)
      REAL PO3L9(KPROMA,NFLSA:NFLEN)
      REAL PSVL9(KPROMA,NFLSA:NFLEN,KFPASS)
      REAL PCL9(KPROMA,NFLSA:NFLEN)
      REAL PSVDL9(KPROMA,NFLSA:NFLEN)
      REAL PSPDL9(KPROMA,NFLSA:NFLEN)
      REAL PUL0(KPROMA,NFLSA:NFLEN)
      REAL PVL0(KPROMA,NFLSA:NFLEN)
      REAL PTL0(KPROMA,NFLSA:NFLEN)
      REAL PQL0(KPROMA,NFLSA:NFLEN)
      REAL PCL0(KPROMA,NFLSA:NFLEN)
      REAL PX9(KPROMA)
      REAL PSVDL0(KPROMA,NFLSA:NFLEN)
      REAL PSPDL0(KPROMA,NFLSA:NFLEN)
      REAL PYL9(KPROMA,NFLSA:NFLEN)
      REAL PX0(KPROMA)
      REAL PUL99(KPROMA,NFLSA:NFLEN)
      REAL PVL99(KPROMA,NFLSA:NFLEN)
      REAL PTL99(KPROMA,NFLSA:NFLEN)
      REAL PCL99(KPROMA,NFLSA:NFLEN)
      REAL PX99(KPROMA)
      REAL PUZ9(KPROMA,NFLSA:NFLEN)
      REAL PVZ9(KPROMA,NFLSA:NFLEN)
      REAL PTZ9(KPROMA,NFLSA:NFLEN)
      REAL PQZ9(KPROMA,NFLSA:NFLEN)
      REAL PLZ9(KPROMA,NFLSA:NFLEN)
      REAL PIZ9(KPROMA,NFLSA:NFLEN)
      REAL PAZ9(KPROMA,NFLSA:NFLEN)
      REAL PO3Z9(KPROMA,NFLSA:NFLEN)
      REAL PSVZ9(KPROMA,NFLSA:NFLEN,KFPASS)
!     t+dt final point provisional quantities.
      REAL PUT1(KPROMA,NFLEVG)
      REAL PVT1(KPROMA,NFLEVG)
      REAL PTT1(KPROMA,NFLEVG)
      REAL PQT1(KPROMA,NFLEVG)
      REAL PLT1(KPROMA,NFLEVG)
      REAL PIT1(KPROMA,NFLEVG)
      REAL PAT1(KPROMA,NFLEVG)
      REAL PO3T1(KPROMA,NFLEVG)
      REAL PSVT1(KPROMA,NFLEVG,KFPASS)
      REAL PSPT1(KPROMA)
      REAL PSVDT1(KPROMA,NFLEVG)
      REAL PSPDT1(KPROMA,NFLEVG)
      REAL PYT1(KPROMA,NFLEVG)
!     OUTPUT:
      REAL PURL0(KPROMA,NFLSA:NFLEN)
      REAL PVRL0(KPROMA,NFLSA:NFLEN)
      REAL PWRL0(KPROMA,NFLSA:NFLEN)
      REAL PURL9(KPROMA,NFLSA:NFLEN)
      REAL PVRL9(KPROMA,NFLSA:NFLEN)
      REAL PUSI(KPROMA,NFLEVG)
      REAL PVSI(KPROMA,NFLEVG)
      REAL PTSI(KPROMA,NFLEVG)
      REAL PSVDSI(KPROMA,NFLEVG)
      REAL PSPDSI(KPROMA,NFLEVG)
      REAL PSPSI(KPROMA)
      REAL PURL(KPROMA,NFLEVG)
      REAL PVRL(KPROMA,NFLEVG)
      REAL PWRL(KPROMA,NFLEVG)
!     input/output: t-dt quantities for 2TL scheme
      REAL PEDOTT9(KPROMA,NFLEVG)
      REAL PUNLT9(KPROMA,NFLEVG,2)
      REAL PVNLT9(KPROMA,NFLEVG,2)
      REAL PTNLT9(KPROMA,NFLEVG,2)
      REAL PSPNLT9(KPROMA,NFLEVG,2)
      REAL PSVDNLT9(KPROMNH,NFLEVG,2)
      REAL PSPDNLT9(KPROMNH,NFLEVG,2)
      REAL PYNLT9(KPROMNH,NFLEVG)
!     LOCAL ARRAYS:
!     * computed in GNHPDVD:
      REAL ZTNDPD(KPROMNH,NFLEVG)
      REAL ZTNDVD(KPROMNH,NFLEVG)
      REAL Z3DIVG(KPROMNH,NFLEVG)
      REAL ZD3Y0 (KPROMNH,NFLEVG)
      REAL ZD3Y9 (KPROMNH,NFLEVG)
      REAL PVORT0(KPROMA,NFLEVG)
      REAL PUT0L(KPROMA,NFLEVG)
      REAL PVT0L(KPROMA,NFLEVG)
!     * computed in LASURE:
      REAL ZUSDP1(KPROMA,NFLEVG)
      REAL ZUSDP2(KPROMA,NFLEVG)
      REAL ZUSDE1(NFLEVG)
      REAL ZUSDE2(NFLEVG)
      REAL ZREDIV(KPROMA)
!     * computed in LASSIE or LANHSI:
      REAL ZTOD9  (KPROMA,NFLEVG)
      REAL ZGAGT9L(KPROMA,NFLEVG),ZGAGT9M(KPROMA,NFLEVG)
      REAL ZTOD0  (KPROMA,NFLEVG)
      REAL ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
      REAL ZSPDS0 (KPROMNH,NFLEVG),ZSPDS9(KPROMNH,NFLEVG)
      REAL ZLPD0  (KPROMNH,NFLEVG),ZLPD9 (KPROMNH,NFLEVG)
      REAL ZSPTB(KPROMA)
      REAL ZBDT(KPROMA)
      REAL ZSDIV0(KPROMA,0:NFLEVG)
      REAL ZSDIV9(KPROMA,0:NFLEVG)
!     * used in LATTEY:
      REAL ZYL0(KPROMNH,NFLSA:NFLEN)
      REAL ZYL99(KPROMNH,NFLSA:NFLEN)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

      IF (LNHDYN) THEN

        CALL GNHPDVD(KPROMA,KPROMNH,KSTART,KPROF,NFLEVG
     &   ,LSLAG ,LTWOTL,LRPLANE                
     &   ,RG,SIDPHI,SITLAF,SIDELP,SIRDEL       
     &   ,PRCORI,PRATAX,PRATAH                 
     &   ,POROGL,POROGM,POROGLL,POROGMM,POROGLM
     &   ,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9
     &   ,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,PRES0F
     &   ,PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSVDT9        
     &   ,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM  
     &   ,ZTNDPD,ZTNDVD,Z3DIVG,ZD3Y0,ZD3Y9
     &   ,PVORT0,PUT0L,PVT0L
     &   ,PALPH0,PDT,PUL9,PVL9)

      ENDIF           

      CALL LASURE(CDCONF,BETADT,LSIDG
     &           ,KPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT
     &           ,LTWOTL,NSTEP,NODEC
     &           ,VESL,VESLA
     &           ,LSPL,LSPI,LSPA,LGPL,LGPI,LGPA,LADVAMV
     &           ,LVENIN,LVADL,LVADRES
     &           ,LEPHYS,LMPHYS,LAGPHY,NDPSFI
     &           ,L2TLAW,L2TLAT
     &           ,PGM,VETAH,VETAF,PRDELP,PRES0,PRES0F
     &           ,ZDT,ZBETA,ZBT
     &           ,LLADVL,LLADVI,LLADVA,IDPSFI
     &           ,ZBDT,ZREDIV,ZESGP,ZESGM,ZESGA,ZESAP,ZESAM,ZESAA
     &           ,ZUSDE1,ZUSDE2,ZUSDP1,ZUSDP2
     &           ,ZCMMIW,ZCMORW,ZCMANW,ZCMMIT,ZCMORT,ZCMANT
     &           )

      LL2TLFF1=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)


!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

      IF (LNHDYN) THEN

        CALL LANHSI(KPROMA,KSTART,KPROF,NFLEVG
     &   ,LTWOTL,LSPRT,LIMPF
     &   ,RD,SIRPRN,SITR,SIRPRG
     &   ,RG,RCPD,RCVD            
     &   ,SIDELP,SILNPR,SIALPH,SIRDEL
     &   ,PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0,PSVDT0,PSPDT0
     &   ,PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9,PSVDT9,PSPDT9
     &   ,PTT0L,PTT0M,PSPT0L,PSPT0M,PSPDT0L,PSPDT0M
     &   ,PTT9L,PTT9M,PSPT9L,PSPT9M,PSPDT9L,PSPDT9M
     &   ,PRCORI,ZREDIV
     &   ,ZSDIV0,ZSDIV9,ZTOD0,ZTOD9
     &   ,ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M
     &   ,ZSPDS0,ZSPDS9,ZLPD0,ZLPD9)     

      ELSE

        CALL LASSIE(KPROMA,KSTART,KPROF,NFLEVG
     &   ,LTWOTL,LSPRT,LIMPF
     &   ,RD,RKAPPA,SIRPRN,SITR,SIRPRG
     &   ,SIDELP,SILNPR,SIALPH,SIRDEL
     &   ,PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0
     &   ,PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9
     &   ,PTT0L,PTT0M,PSPT0L,PSPT0M
     &   ,PTT9L,PTT9M,PSPT9L,PSPT9M
     &   ,PRCORI
     &   ,ZSDIV0,ZSDIV9,ZTOD0,ZTOD9
     &   ,ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M
     &   )

      ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

      CALL LAVENT(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN
     &           ,NSTEP,LTWOTL,LL2TLFF1,LSETTLS
     &           ,VETAH,PRDELP,PEVEL
     &           ,PUT0,PVT0,PUT9,PVT9
     &           ,PEDOTT9
     &           ,PURL0,PVRL0,PWRL0,PURL9,PVRL9
     &           ,PURL ,PVRL ,PWRL)

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

      CALL LATTEX(KPROMA,KPROMNH,KSTART,KPROF,KFPASS,NFLEVG,NFLSA,NFLEN
     &           ,NWLAG,NTLAG,NSPDLAG,NSVDLAG
     &           ,LLADVL,LLADVI,LLADVA,LGPO3,LNHDYN,LCORAN
     &           ,ZDT,ZBT,ZBDT,XIDT
     &           ,NSTEP,LTWOTL,LSETTLS,LADVF,L2TLFF,LRPLANE,LRFRIC
     &           ,ZCMMIW,ZCMORW,ZCMANW,ZCMMIT,ZCMORT,ZCMANT
     &           ,NODEC,ZESGP,ZESGM,ZESGA,ZESAP,ZESAM,ZESAA
     &           ,ZGAGT0L,ZGAGT0M,ZTOD0,ZSPDS0,ZLPD0
     &           ,ZGAGT9L,ZGAGT9M,ZTOD9,ZSPDS9,ZLPD9
     &           ,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0
     &           ,POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF
     &           ,VETAH,PRATAX,PRATAH
     &           ,PKAP,PVVEL,PRDELP,PEVEL,RKRF
     &           ,Z3DIVG,ZTNDPD,ZTNDVD
     &           ,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PAT0,PO3T0,PSVT0
     &           ,PSPDT0,PSVDT0
     &           ,PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,PAT9,PO3T9,PSVT9
     &           ,PSPDT9,PSVDT9
     &           ,PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PSVDNLT9
     &           ,PUL0,PVL0,PTL0,PSPDL0,PSVDL0
     &           ,PUL9,PVL9,PTL9,PQL9,PLL9,PIL9,PAL9,PO3L9,PSVL9
     &           ,PSPDL9,PSVDL9
     &           ,PUL99,PVL99,PTL99
     &           ,PUT1,PVT1,PTT1,PSPDT1,PSVDT1
     &           ,PUSI,PVSI,PTSI,PSPDSI,PSVDSI
     &           )

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

      CALL LATTES(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN
     &           ,NLOSP,NVLAG,LNHDYN,LRUBC,PDT,ZDT,ZBDT,XIDT
     &           ,RCMSLP0,RTSUR,VP00,RD
     &           ,NSTEP,LTWOTL,LVENIN
     &           ,NODEC,ZESGP,ZESGM,ZESGA,ZESAP,ZESAM,ZESAA
     &           ,VDELB,POROG,POROGL,POROGM
     &           ,ZSDIV0,ZSDIV9,PEVEL,PEVT,PDELP0,PRES0,PRES9
     &           ,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9
     &           ,PSPNLT9,PCL0,PX0,PCL9,PX9,PCL99,PX99,PSPT1,PSPSI
     &           )

      IF (LNHDYN) THEN

        IYLAG=3
        CALL LATTEY(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,IYLAG
     &   ,ZBT,NSTEP,LTWOTL,LSETTLS,XIDT
     &   ,NODEC,ZESGP,ZESGM,ZESGA
     &   ,ZD3Y0,ZD3Y9,PYNLT9,ZYL0,PYL9,ZYL99,PYT1)

      ENDIF

!     ------------------------------------------------------------------

!*       6.    RESIDUAL VERTICAL ADVECTIONS FOR NON INT VERT SCHEME.
!              -----------------------------------------------------

      IF (LVENIN) THEN

        CALL LAVAUR(CDCONF,KPROMA,KSTART,KPROF,KFPASS
     &   ,NFLEVG,NFLSA,NFLEN,NWLAG,NTLAG,NQLAG
     &   ,LLADVL,LLADVI,LLADVA,LGPO3,LNHDYN,IDPSFI,LVADRES
     &   ,PDT
     &   ,RCMSLP0,POROG,RTSUR,RD,RCORDIH
     &   ,PEVEL,ZUSDP1,ZUSDP2,ZUSDE1,ZUSDE2,ZESAP,ZESAM
     &   ,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PAT0,PO3T0,PSVT0
     &   ,PTSOL,PQSOL
     &   ,PUL9,PVL9,PTL9,PQL9,PLL9,PIL9,PAL9,PO3L9,PSVL9
     &   ,PUL0,PVL0,PTL0,PQL0
     &   ,PUZ9,PVZ9,PTZ9,PQZ9,PLZ9,PIZ9,PAZ9,PO3Z9,PSVZ9
     &   ,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PAT1,PO3T1,PSVT1
     &   )

      ENDIF

!     ------------------------------------------------------------------

!*       7.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

      CALL LAVABO(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,KFPASS
     &           ,NLOSP,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG
     &           ,NVINTSL,LNHDYN,LVENIN,LL2TLFF1
     &           ,LLADVL,LLADVI,LLADVA,LGPO3,L2TLAW,L2TLAT,NODEC
     &           ,PUL9,PVL9,PTL9,PQL9,PLL9,PIL9,PAL9,PO3L9,PCL9,PSVL9
     &           ,PSVDL9,PSPDL9,PYL9
     &           ,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0
     &           ,PUL99,PVL99,PTL99,PCL99
     &           ,PUZ9,PVZ9,PTZ9,PQZ9,PLZ9,PIZ9,PAZ9,PO3Z9,PSVZ9
     &           ,PURL0,PVRL0,PWRL0,PURL9,PVRL9)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LACDYN
