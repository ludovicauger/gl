SUBROUTINE LACDYN(CDCONF,LDFULLIMP &
 &,KPROMA,KPROMNH,KSTART,KPROF,KFPASS,PDT &
 &,PUT9  ,PVT9  ,PTT9  ,PRES9F  ,PQT9 &
 &,PO3T9 ,PLT9  ,PIT9  ,PAT9 &
 &,PSVT9 ,PSVDT9,PSPDT9,PDIVT9,PSPT9 &
 &,PTT9L ,PTT9M ,PSPDT9L,PSPDT9M,PSPT9L,PSPT9M &
 &,PLHU9 ,PLHV9 &
 &,PUT0  ,PVT0  ,PTT0  ,PQT0 &
 &,PO3T0 ,PLT0  ,PIT0  ,PAT0 &
 &,PSVT0 ,PSVDT0,PSPDT0,PSPT0 &
 &,PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L &
 &,PLT0L,PIT0L,PSVT0L,PSPDT0L,PSVDT0L,PSPT0L &
 &,PDIVT0,PVORT0,PTT0M,PQT0M,PO3T0M &
 &,PLT0M,PIT0M,PSVT0M,PSPDT0M,PSVDT0M,PSPT0M &
 &,PRES0 ,PRES0F,PLHU0 ,PLHV0 &
 &,PKAP  ,PDELP9 &
 &,PLNPR0,PLNPR9,PALPH0,PRRED0,PRTR0 &
 &,PDELP0,PRDELP,PEVEL ,PVVEL ,PSDVBC,PSGRTL,PSGRTM &
 &,PGPHL ,PGPHM ,PGRAWL,PGRAWM &
 &,PGM   ,PRCORI,POMVRL,POMVRM &
 &,PRATAX,PRATAH,POROG ,POROGL,POROGM &
 &,POROGLL,POROGMM,POROGLM &
 &,PTSOL ,PQSOL &
 &,PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9 &
 &,PSVDNLT9,PSPDNLT9,PYNLT9 &
 &,PDATT99,PDACT99 &
 &,PUL9  ,PVL9  ,PTL9  ,PDATL9,PQL9 &
 &,PO3L9 ,PLL9  ,PIL9  ,PAL9  ,PSVL9 ,PCL9 &
 &,PDACL9,PSVDL9,PSPDL9 &
 &,PUL0  ,PVL0  ,PTL0  ,PQL0  ,PCL0  ,PX9   &
 &,PSVDL0,PSPDL0,PYL9  ,PX0 &
 &,PUZ9  ,PVZ9  ,PTZ9  ,PQZ9 &
 &,PO3Z9 ,PLZ9  ,PIZ9  ,PAZ9  ,PSVZ9 &
 &,PULP9 ,PVLP9 ,PTLP9 ,PQLP9 &
 &,PO3LP9,PLLP9 ,PILP9 ,PALP9 &
 &,PUT1  ,PVT1  ,PTT1  ,PQT1 &
 &,PO3T1 ,PLT1  ,PIT1  ,PAT1  ,PSVT1 ,PSPT1 &
 &,PSVDT1,PSPDT1,PYT1 &
 &,PXUT0L,PXVT0L,PXTT0L,PXQT0L,PXO3T0L &
 &,PXLT0L,PXIT0L,PXSVT0L,PXSPDT0L,PXSVDT0L,PXSPT0L &
 &,PXUT0M,PXVT0M,PXTT0M,PXQT0M,PXO3T0M &
 &,PXLT0M,PXIT0M,PXSVT0M,PXSPDT0M,PXSVDT0M,PXSPT0M &
 &,PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9 &
 &,PUSI  ,PVSI  ,PTSI  ,PSVDSI,PSPDSI,PSPSI &
 &,PURL  ,PVRL  ,PWRL)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN    ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPO3    ,&
            &LSPL     ,LSPI     ,LSPA
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LVENIN   ,LSPRT    ,&
            &LNHDYN   ,LRPLANE  ,LSIDG    ,LVSLWBC  ,&
            &LRADVTORO,LRDAORG
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF   ,SIDELP   ,&
            &SIRDEL   ,SITLAF   ,SIDPHI   ,NLOSP    ,NVLAG    ,&
            &NWLAG    ,NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,&
            &BETADT   ,SITR     ,VESL     ,RCMSLP0  ,XIDT     ,&
            &LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,LIMPF    ,&
            &L2TLFF   ,LSETTLS  ,LELTRA
USE YOMFIMP  , ONLY : BCOR_VERT,BCOR_HORIZ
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
!          and t at each grid-point of the colocation grid (Gauss/Lobatto
!          grid at all levels, for the ground and for the
!          extra-level JLEV=0), except for the derivative terms
!          of CUD-5 scheme.

!**   Interface.
!     ----------
!        *CALL* *LACDYN(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - configuration.
!          LDFULLIMP - predictor-corrector timestepping activated
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension of non-hydrostatic work tables.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars in grid-point space.
!                    (currently matches with NFPASS, so this is the
!                    number of passive scalars which are also transformed
!                    in spectral space).
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PTT9    - temperature at t-dt.
!          PRES9F  - pressure on a layer at t-dt.
!          PQT9    - humidity at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PLT9    - liquid water at t-dt.
!          PIT9    - ice at t-dt.
!          PAT9    - cloud fraction at t-dt.
!          PSVT9   - passive scalars at t-dt.
!          PSVDT9  - vertical divergence at t-dt.
!          PSPDT9  - pressure departure at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PSPT9   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPDT9L - zonal derivative of the t-dt pressure departure.
!          PSPDT9M - meridional derivative of the t-dt pressure departure.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PLHU9   - half-level u-wind at t-dt.
!          PLHV9   - half-level v-wind at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PAT0    - cloud fraction at t.
!          PSVT0   - passive scalars at t.
!          PSVDT0  - vertical divergence at t.
!          PSPDT0  - pressure departure at t.
!          PSPT0   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t.
!          PUT0L   - zonal derivative of U-wind at 't'.
!          PVT0L   - zonal derivative of V-wind at 't'.
!          PTT0L   - zonal derivative of T at 't'.
!          PQT0L   - zonal derivative of q at 't'.
!          PO3T0L  - zonal derivative of O3 at 't'.
!          PLT0L   - zonal derivative of liquid water at 't'.
!          PIT0L   - zonal derivative of ice at 't'.
!          PSVT0L  - zonal derivative of passive scalars at 't'.
!          PSPDT0L - zonal derivative of Pcha at 't'.
!          PSVDT0L - zonal derivative of dcha at 't'.
!          PSPT0L  - zonal derivative of ps/ln(ps) at 't'.
!          PDIVT0  - divergence at 't'.
!          PVORT0  - vorticity at 't'.
!          PTT0M   - meridian derivative of T at 't'.
!          PQT0M   - meridian derivative of q at 't'.
!          PO3T0M  - meridian derivative of O3 at 't'.
!          PLT0M   - meridian derivative of liquid water at 't'.
!          PIT0M   - meridian derivative of ice at 't'.
!          PSVT0M  - meridian derivative of passive scalars at 't'.
!          PSPDT0M - meridian derivative of Pcha at 't'.
!          PSVDT0M - meridian derivative of dcha at 't'.
!          PSPT0M  - meridian derivative of ps/ln(ps) at 't'.
!          PRES0   - pressure on an interlayer at t.
!          PRES0F  - pressure on a layer at t.
!          PLHU0   - half-level u-wind at t.
!          PLHV0   - half-level v-wind at t.
!          PKAP    - R/CP at t.
!          PDELP9  - pressure depth of layers at t-dt.
!          PLNPR0  - logarithmic pressure depth of layers at t.
!          PLNPR9  - logarithmic pressure depth of layers at t-dt.
!          PALPH0  - logarithmic pressure depth of half-layers at t.
!          PRRED0  - reduced gas constant by (1.+Prond) in nh at t.
!          PRTR0   - R*T at t.
!          PDELP0  - pressure depth of layers at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
!          PVVEL   - w/P a t.
!          PSDVBC  - vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of (ETADOT dP/dETA).
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PGPHL   - half-level zonal geopotential gradient.
!          PGPHM   - half-level meridional geopotential gradient.
!          PGRAWL  - half-level g* zonal gradient of vertical velocity w.
!          PGRAWM  - half-level g* meridional gradient of vertical velocity w.
!          PGM     - mapping factor.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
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
!          PEDOTT9 - etadot at t-dt.
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPNLT9 - nonlinear term in ps-equn at t-dt.
!          PSVDNLT9- nonlinear term in d_hat-equn at t-dt.
!          PSPDNLT9- nonlinear term in P_hat-equn at t-dt.
!          PYNLT9  - nonlinear term in Y-corr. s.-i. at t-dt.
!          PDATT99 - corrective term in T-eqn. with doubly sp.averaged 
!                    orography at t-dt.
!          PDACT99 - 3D corrective term in the continuity equation 
!                    with doubly sp.averaged orography at t-dt. 
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!                    (as input contains only the t-dt physics).
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!                    (as input contains only the t-dt physics).
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!                    (as input contains only the t-dt physics).
!          PDATL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for doubly sp.averaged orography in T-eqn.
!                    (as input contains zero).
!          PQL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!                    (as input contains only the t-dt physics).
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC) equation.
!                    (as input contains only the t-dt physics).
!          PLL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud liquid water equation.
!                    (as input contains only the t-dt physics).
!          PIL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud ice water equation.
!                    (as input contains only the t-dt physics).
!          PAL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud fraction equation.
!                    (as input contains only the t-dt physics).
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    (as input contains only the t-dt physics).
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains zero).
!          PDACL9  - 3D corrective quantity to be interpolated at the
!                    origin point for doubly sp.averaged orography 
!                    in the continuity equation.
!                    (as input contains zero).
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the vertical divergence equation.
!                    (as input contains only the t-dt physics).
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the pressure departure equation.
!                    (as input contains only the t-dt physics).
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
!                    medium point if NSVDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NSVDLAG=3,
!                    for the vertical divergence equation.
!                    (as input contains zero).
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if NSPDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NSPDLAG=3,
!                    for the pressure departure equation.
!                    (as input contains zero).
!          PYL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the Y-term in s.-i. nh iterations.
!          PX0     - 2D semi-lagrangian quantity to be interpolated at the
!                    medium point if NVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NVLAG=3 for
!                    the continuity equation.
!                    (as input contains zero).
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
!          PO3Z9   - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the ozone mixing ratio (ECMWF prognostic O3) equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PLZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud liquid water (ECMWF prog. cloud scheme) equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PIZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud ice water (ECMWF prog. cloud scheme) equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PAZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud fraction (ECMWF prog. cloud scheme) equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PSVZ9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PULP9   - additional quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PQLP9   - additional quantity in q eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PO3LP9  - additional quantity in ozone eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PLLP9   - additional quantity in ql eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PILP9   - additional quantity in qi eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PALP9   - additional quantity in qa eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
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
!          PO3T1   - t+dt term and other final point terms
!                    for ozone mixing ratio (EC) equation.
!                    (as input contains zero).
!          PLT1    - t+dt term and other final point terms
!                    for cloud liquid water equation.
!                    (as input contains zero).
!          PIT1    - t+dt term and other final point terms
!                    for cloud ice equation.
!                    (as input contains zero).
!          PAT1    - t+dt term and other final point terms
!                    for cloud fraction equation.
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
!          PXUT0L  - SLB2-buffer for first zonal der of U-wind.
!          PXVT0L  - SLB2-buffer for first zonal der of V-wind. 
!          PXTT0L  - SLB2-buffer for first zonal der of T.
!          PXQT0L  - SLB2-buffer for first zonal der of q.
!          PXO3T0L - SLB2-buffer for first zonal der of O3.
!          PXLT0L  - SLB2-buffer for first zonal der of liquid water.
!          PXIT0L  - SLB2-buffer for first zonal der of ice.
!          PXSVT0L - SLB2-buffer for first zonal der of passive scalars.
!          PXSPDT0L- SLB2-buffer for first zonal der of Pcha.
!          PXSVDT0L- SLB2-buffer for first zonal der of dcha.
!          PXSPT0L - SLB2-buffer for first zonal der of ps/ln(ps).
!          PXUT0M  - SLB2-buffer for first meridian der of U-wind.
!          PXVT0M  - SLB2-buffer for first meridian der of V-wind.
!          PXTT0M  - SLB2-buffer for first meridian der of T.
!          PXQT0M  - SLB2-buffer for first meridian der of q.
!          PXO3T0M - SLB2-buffer for first meridian der of O3.
!          PXLT0M  - SLB2-buffer for first meridian der of liquid water.
!          PXIT0M  - SLB2-buffer for first meridian der of ice.
!          PXSVT0M - SLB2-buffer for first meridian der of passive scalars.
!          PXSPDT0M- SLB2-buffer for first meridian der of Pcha.
!          PXSVDT0M- SLB2-buffer for first meridian der of dcha.
!          PXSPT0M - SLB2-buffer for first meridian der of ps/ln(ps).
!          --------- for all PX..T0L and PX..T0M: as input contains zero.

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

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           GNHPDVD
!           LASURE,LASSIE,LANHSI,LAVENT,LATTEX,LATTES,LATTEY,LAVAUR,LAHAUR,
!           LAVABO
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
!        Modified July 1998 by K. YESSAD and C. FISCHER: cleaning
!         - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!         - merge of VESLA and VESL into VESL
!         - reordering dummy arguments in a more convenient and logical way.
!         - (PVIDT9,PVIDT0) renamed into (PDIVT9,PDIVT0).
!         - complete declaration of dummy arguments.
!         - correction of false comments.
!        Modified 98-05-26 by E. Holm: Order of ozone changed in call,
!            and in calls to LATTEX, LAVAUR, and LAVABO.
!        Modified 98-12-18 by I. GOSPODINOV and K. YESSAD: option LELTRA.
!        Modified 98-12-04 by K. YESSAD: New option 'lradvtoro'.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-06-07 by I. GOSPODINOV and K. YESSAD: physics for LELTRA.
!        Modified 99-08-16 by C. Temperton: removal of NVINTSL, LVADL
!        Modified 99-11-18 by C. Temperton: allow LSPO3 + LSLAG
!        Modified Nov 1999 by K. YESSAD: cleaning
!         - LASSIE and LANHSI rewritten using SI.. routines => less arguments.
!         - removal of useless dummy arguments in "gnhpdvd"
!         - replace "pevel" by "psdvbc" in "lattes" to avoid the re-computation
!           of a vertical integral of divergence already computed in "gpcty".
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!  ------------------------------------------------------------------
#endif

IMPLICIT NONE


! INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
LOGICAL,INTENT(IN) :: LDFULLIMP
! * dimensions.
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMNH
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFPASS
! * quantities linked with timestep
REAL_B,INTENT(IN) ::  PDT
! * t-dt quantities.
REAL_B,INTENT(IN) ::  PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PRES9F(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PIT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PAT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT9(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PSVDT9(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPDT9(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT9(KPROMA)
REAL_B,INTENT(IN) ::  PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPDT9L(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPDT9M(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT9L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT9M(KPROMA)
REAL_B,INTENT(IN) ::  PLHU9(KPROMNH,0:NFLEVG)
REAL_B,INTENT(IN) ::  PLHV9(KPROMNH,0:NFLEVG)
! * t quantities.
REAL_B,INTENT(IN) ::  PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PIT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PAT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PSVDT0(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPDT0(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT0(KPROMA)
REAL_B,INTENT(IN) ::  PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PIT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PSPDT0L(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSVDT0L(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PIT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PSPDT0M(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSVDT0M(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PRES0F(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLHU0(KPROMNH,0:NFLEVG)
REAL_B,INTENT(IN) ::  PLHV0(KPROMNH,0:NFLEVG)
! * other t-dt (PDELP9) and t quantities.
REAL_B,INTENT(IN) ::  PKAP(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP9(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PLNPR0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLNPR9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PALPH0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PRRED0(KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PRTR0 (KPROMNH,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP0(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSDVBC(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PGPHL(KPROMNH,0:NFLEVG)
REAL_B,INTENT(IN) ::  PGPHM(KPROMNH,0:NFLEVG)
REAL_B,INTENT(IN) ::  PGRAWL(KPROMNH,0:NFLEVG)
REAL_B,INTENT(IN) ::  PGRAWM(KPROMNH,0:NFLEVG)
! * geographical quantities.
REAL_B,INTENT(IN) ::  PGM   (KPROMA)
REAL_B,INTENT(IN) ::  PRCORI(KPROMA)
REAL_B,INTENT(IN) ::  POMVRL(KPROMA)
REAL_B,INTENT(IN) ::  POMVRM(KPROMA)
REAL_B,INTENT(IN) ::  PRATAX(KPROMA)
REAL_B,INTENT(IN) ::  PRATAH(KPROMA)
REAL_B,INTENT(IN) ::  POROG (KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)
REAL_B,INTENT(IN) ::  POROGLL(KPROMNH)
REAL_B,INTENT(IN) ::  POROGMM(KPROMNH)
REAL_B,INTENT(IN) ::  POROGLM(KPROMNH)
! * surface quantities.
REAL_B,INTENT(IN) ::  PTSOL(KPROMA)
REAL_B,INTENT(IN) ::  PQSOL(KPROMA)

! INPUT/OUTPUT.
! * Quantities for extrapolations in 2TLSL scheme.
REAL_B,INTENT(INOUT) ::  PEDOTT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PUNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVDNLT9(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPDNLT9(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PYNLT9(KPROMNH,NFLEVG)
! * Quantities for interpolations.
REAL_B,INTENT(INOUT) ::  PDATT99(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PDACT99(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PDATL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PLL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PIL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PAL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,NFLSA:NFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PDACL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSVDL9(KPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSPDL9(KPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PCL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PSVDL0(KPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSPDL0(KPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PYL9(KPROMNH,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PX0(KPROMA)
REAL_B,INTENT(INOUT) ::  PUZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3Z9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PLZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PIZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PAZ9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSVZ9(KPROMA,NFLSA:NFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PULP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PLLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PILP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PALP9 (KPROMA,NFLSA:NFLEN)
! * t+dt final point provisional quantities.
REAL_B,INTENT(INOUT) ::  PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PLT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PIT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PAT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT1(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PSVDT1(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPDT1(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PYT1(KPROMNH,NFLEVG)
! * first order derivatives for option 'lradvtoro'.
REAL_B,INTENT(INOUT) :: PXUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXLT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXIT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) :: PXSPDT0L(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSVDT0L(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSPT0L(KPROMA)
REAL_B,INTENT(INOUT) :: PXUT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXVT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXLT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXIT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) :: PXSPDT0M(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSVDT0M(KPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) :: PXSPT0M(KPROMA)

! OUTPUT:
REAL_B,INTENT(OUT) ::  PURL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PWRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PURL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PUSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PTSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVDSI(KPROMNH,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPDSI(KPROMNH,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPSI(KPROMA)
REAL_B,INTENT(OUT) ::  PURL(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVRL(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PWRL(KPROMA,NFLEVG)

! LOCAL INTEGER:
INTEGER_M :: IDPSFI, IYLAG

! LOCAL REAL:
! * computed in GNHPDVD:
REAL_B :: ZD3Y0 (KPROMNH,NFLEVG)
REAL_B :: ZD3Y9 (KPROMNH,NFLEVG)
REAL_B :: ZTNDPD(KPROMNH,NFLEVG)
REAL_B :: ZTNDVD(KPROMNH,NFLEVG)
REAL_B :: Z3DIVG(KPROMNH,NFLEVG)
! * computed in LASURE:
REAL_B :: ZBETA, ZBT, ZDT, ZESGM, ZESGP
REAL_B :: ZREDIV(KPROMA)
REAL_B :: ZUSDP(KPROMA,NFLEVG)
REAL_B :: ZUSDE(NFLEVG)
! * computed in LASSIE or LANHSI:
REAL_B :: ZBDT(KPROMA)
REAL_B :: ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
REAL_B :: ZGAGT9L(KPROMA,NFLEVG),ZGAGT9M(KPROMA,NFLEVG)
REAL_B :: ZLPD0(KPROMNH,NFLEVG),ZLPD9(KPROMNH,NFLEVG)
REAL_B :: ZSDIV0(KPROMA),ZSDIV9(KPROMA)
REAL_B :: ZSPDS0 (KPROMNH,NFLEVG),ZSPDS9(KPROMNH,NFLEVG)
REAL_B :: ZSPTB(KPROMA)
REAL_B :: ZTOD0(KPROMA,NFLEVG),ZTOD9(KPROMA,NFLEVG)
! * used in LATTEY:
REAL_B :: ZYL0(KPROMNH,NFLSA:NFLEN)

! LOCAL LOGICAL:
LOGICAL :: LL2TLFF1, LLADVA, LLADVI, LLADVO3, LLADVL, LLSETTLS

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

IF (LNHDYN) THEN

  CALL GNHPDVD(KPROMA,KPROMNH,KSTART,KPROF,NFLEVG &
   &,LSLAG,LTWOTL,LRPLANE,LVSLWBC &
   &,RG,SIDPHI,SITLAF,SIDELP,SIRDEL &
   &,PRCORI,PRATAX,PRATAH &
   &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
   &,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9 &
   &,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9 &
   &,PRES0F,PRES9F &
   &,PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSPDT9,PSVDT9 &
   &,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM &
   &,PVORT0,PUT0L,PVT0L &
   &,PALPH0 &
   &,ZTNDPD,ZTNDVD,Z3DIVG,ZD3Y0,ZD3Y9)

ENDIF

CALL LASURE(CDCONF,BETADT,LSIDG &
 &,KPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT,VESL &
 &,LSPL,LSPI,LSPA,LGPL,LGPI,LGPA,LADVAMV &
 &,LVENIN,LVADRES &
 &,LEPHYS,LMPHYS,LAGPHY,NDPSFI,L2TLFF &
 &,PGM,VETAH,VETAF,PRDELP &
 &,ZDT,ZBETA,ZBT &
 &,LLADVL,LLADVI,LLADVA,IDPSFI,LL2TLFF1 &
 &,ZBDT,ZREDIV,ZESGP,ZESGM &
 &,ZUSDE,ZUSDP &
 &)
! In semi-Lagrangian, ozone is always advected if present:
LLADVO3=LSPO3.OR.LGPO3    ! Also set in LAPINE

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

IF (LNHDYN) THEN

  CALL LANHSI(KPROMA,KSTART,KPROF,NFLEVG &
   &,LTWOTL,LSPRT,LIMPF &
   &,RD,RG,SITR &
   &,PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0,PSVDT0,PSPDT0 &
   &,PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9,PSVDT9,PSPDT9 &
   &,PTT0L,PTT0M,PSPT0L,PSPT0M,PSPDT0L,PSPDT0M &
   &,PTT9L,PTT9M,PSPT9L,PSPT9M,PSPDT9L,PSPDT9M &
   &,PRCORI,ZREDIV &
   &,ZSDIV0,ZSDIV9,ZTOD0,ZTOD9 &
   &,ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M &
   &,ZSPDS0,ZSPDS9,ZLPD0,ZLPD9)     

ELSE

  CALL LASSIE(KPROMA,KSTART,KPROF,NFLEVG &
   &,LTWOTL,LSPRT,LIMPF,RD &
   &,PUT0,PVT0,PDIVT0,PQT0,PLT0,PIT0 &
   &,PUT9,PVT9,PDIVT9,PQT9,PLT9,PIT9 &
   &,PTT0L,PTT0M,PSPT0L,PSPT0M &
   &,PTT9L,PTT9M,PSPT9L,PSPT9M &
   &,PRCORI &
   &,ZSDIV0,ZSDIV9,ZTOD0,ZTOD9 &
   &,ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M &
   &)

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LAVENT(CDCONF,LDFULLIMP &
 &,KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
 &,NSTEP,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA &
 &,PSGRTL,PSGRTM,ZDT,BCOR_VERT,PRCORI &
 &,VETAH,PRDELP,PEVEL &
 &,PUT0,PVT0,PUT9,PVT9 &
 &,PUL9,PVL9 &
 &,PEDOTT9 &
 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
 &,PURL ,PVRL ,PWRL)

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEX(CDCONF,LDFULLIMP &
 &,KPROMA,KPROMNH,KSTART,KPROF,KFPASS,NFLEVG,NFLSA,NFLEN &
 &,NWLAG,NTLAG,NSPDLAG,NSVDLAG &
 &,LLADVO3,LLADVL,LLADVI,LLADVA,LNHDYN,LCORAN &
 &,ZDT,ZBT,ZBDT,XIDT,BCOR_HORIZ,BCOR_VERT &
 &,NSTEP,LTWOTL,LRDAORG,LSETTLS,LADVF,L2TLFF &
 &,ZESGP,ZESGM &
 &,ZGAGT0L,ZGAGT0M,ZTOD0,ZSPDS0,ZLPD0 &
 &,ZGAGT9L,ZGAGT9M,ZTOD9,ZSPDS9,ZLPD9 &
 &,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0 &
 &,POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF &
 &,VETAH,PRATAX,PRATAH &
 &,PKAP,PVVEL,PRDELP,PEVEL &
 &,Z3DIVG,ZTNDPD,ZTNDVD &
 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0 &
 &,PSPDT0,PSVDT0 &
 &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9 &
 &,PSPDT9,PSVDT9 &
 &,PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PSVDNLT9 &
 &,PDATT99 &
 &,PUL0,PVL0,PTL0,PSPDL0,PSVDL0 &
 &,PUL9,PVL9,PTL9,PDATL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PSVL9 &
 &,PSPDL9,PSVDL9 &
 &,PUT1,PVT1,PTT1,PSPDT1,PSVDT1 &
 &,PUSI,PVSI,PTSI,PSPDSI,PSVDSI &
 &)

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTES(CDCONF,LDFULLIMP &
 &,KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
 &,NLOSP,NVLAG,PDT,ZDT,ZBDT,XIDT,BCOR_VERT &
 &,RCMSLP0,RTSUR,VP00,RD &
 &,NSTEP,LTWOTL,LRDAORG,LVENIN,LSETTLS &
 &,ZESGP,ZESGM &
 &,VDELB,POROG,POROGL,POROGM &
 &,ZSDIV0,ZSDIV9,PSDVBC,PDELP0,PRES0 &
 &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
 &,PSPNLT9,PDACT99,PCL0,PX0,PCL9,PDACL9,PX9,PSPT1,PSPSI &
 &)

IF (LNHDYN) THEN

  IYLAG=3
  CALL LATTEY(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,IYLAG &
   &,ZBT,NSTEP,LTWOTL,LSETTLS,XIDT &
   &,ZESGP,ZESGM &
   &,ZD3Y0,ZD3Y9,PYNLT9,ZYL0,PYL9,PYT1)

ENDIF

!     ------------------------------------------------------------------

!*       6.    RESIDUAL VERTICAL ADVECTIONS FOR NON INT VERT SCHEME.
!              -----------------------------------------------------

IF (LVENIN) THEN

  CALL LAVAUR(CDCONF,KPROMA,KSTART,KPROF,KFPASS &
   &,NFLEVG,NFLSA,NFLEN,NWLAG,NTLAG,NQLAG &
   &,LLADVO3,LLADVL,LLADVI,LLADVA,LNHDYN,IDPSFI,LVADRES &
   &,PDT &
   &,RCMSLP0,POROG,RTSUR,RD,RCORDIH &
   &,PEVEL,ZUSDP,ZUSDE,ZESGP,ZESGM &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0 &
   &,PTSOL,PQSOL &
   &,PUL9,PVL9,PTL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PSVL9 &
   &,PUL0,PVL0,PTL0,PQL0 &
   &,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
   &,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PAT1,PSVT1 &
   &)

ENDIF

!     ------------------------------------------------------------------

!*       7.    RESIDUAL HORIZONTAL ADVECTIONS FOR OPTION 'LRADVTORO'
!              -----------------------------------------------------

IF (LRADVTORO) THEN
  CALL LAHAUR(KPROMA,KPROMNH,KSTART,KPROF,KFPASS,NFLEVG,&
   &LSPQ,LSPO3,LSPL,LSPI,LADVAMV,LNHDYN,&
   &NLOSP,RCMSLP0,POROGL,POROGM,RTSUR,VP00,RD,RCORDIF,&
   &PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,&
   &PLT0L,PIT0L,PSVT0L,PSPDT0L,PSVDT0L,PSPT0L,&
   &PDIVT0,PVORT0,PTT0M,PQT0M,PO3T0M,&
   &PLT0M,PIT0M,PSVT0M,PSPDT0M,PSVDT0M,PSPT0M,&
   &PXUT0L,PXVT0L,PXTT0L,PXQT0L,PXO3T0L,&
   &PXLT0L,PXIT0L,PXSVT0L,PXSPDT0L,PXSVDT0L,PXSPT0L,&
   &PXUT0M,PXVT0M,PXTT0M,PXQT0M,PXO3T0M,&
   &PXLT0M,PXIT0M,PXSVT0M,PXSPDT0M,PXSVDT0M,PXSPT0M)
ENDIF

!     ------------------------------------------------------------------

!*       8.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

CALL LAVABO(KPROMA,KPROMNH,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,KFPASS &
 &,NLOSP,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG &
 &,LRDAORG,LNHDYN,LVENIN,LSLPHY,LL2TLFF1 &
 &,LLADVO3,LLADVL,LLADVI,LLADVA &
 &,PUL9,PVL9,PTL9,PDATL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PCL9,PDACL9,PSVL9 &
 &,PSVDL9,PSPDL9,PYL9 &
 &,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0 &
 &,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9 &
 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LACDYN
