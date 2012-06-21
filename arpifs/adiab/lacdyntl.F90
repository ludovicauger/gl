SUBROUTINE LACDYNTL(CDCONF,KPROMA,KSTART,KPROF,KFPASS,PDT &
                 &,PUT9  ,PVT9  ,PTT9  ,PQT9 ,PO3T9 &
                 &,PSVT9 ,PDIVT9,PSPT9 &
                 &,PTT9L ,PTT9M ,PSPT9L,PSPT9M &
                 &,PRES9 &
                 &,PUT95 ,PVT95 ,PTT95 ,PQT95 ,PO3T95 &
                 &,PUT0  ,PVT0  ,PTT0  ,PQT0  ,PO3T0 &
                 &,PSVT0 ,PDIVT0,PSPT0 &
                 &,PTT0L ,PTT0M ,PSPT0L,PSPT0M &
                 &,PRES0 ,PRES0F &
                 &,PKAP  ,PDELP9 &
                 &,PLNPR0,PLNPR9,PALPH0 &
                 &,PDELP0,PRDELP,PEVEL ,PVVEL ,PSGRTL,PSGRTM &
                 &,PUT5  ,PVT5  ,PTT5  ,PQT5  ,PO3T5 &
                 &,PDIVT5,PSPT5 &
                 &,PTT5L ,PTT5M ,PSPT5L,PSPT5M &
                 &,PRES5 ,PKAP5 &
                 &,PDELP5,PRDELP5,PEVEL5,PVVEL5,PSGRT5L,PSGRT5M &
                 &,PGM   ,PRCORI,POMVRL,POMVRM &
                 &,PRATAX,PRATAH,POROG ,POROGL,POROGM &
                 &,PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9 &
                 &,PEDOTT95, PUNLT95, PVNLT95, PTNLT95, PSPNLT95 &
                 &,PUL9  ,PVL9  ,PTL9  ,PQL9 &
                 &,PO3L9 ,PSVL9 ,PCL9 &
                 &,PUL95 ,PVL95 ,PTL95 ,PQL95 &
                 &,PO3L95,PCL95 &
                 &,PUL0  ,PVL0  ,PTL0  ,PCL0  ,PX9  ,PX0 &
                 &,PUL05 ,PVL05 ,PTL05 ,PCL05 ,PX95 ,PX05  &
                 &,PUT1  ,PVT1  ,PTT1  ,PQT1 &
                 &,PO3T1 ,PSVT1 ,PSPT1 &
                 &,PUT15 ,PVT15 &
                 &,PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9 &
                 &,PUSI  ,PVSI  ,PTSI  ,PSPSI &
                 &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
                 &,PURL  ,PVRL  ,PWRL &
                 &,PURL5 ,PVRL5 ,PWRL5 )


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN    ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPO3    ,LSPL     ,&
            &LSPI     ,LSPA
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LVENIN   ,LSPRT    ,&
            &LNHDYN   ,LRPLANE  ,LSIDG   ,LVSLWBC
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,&
            &RKAPPA   ,RV
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,SIALPH   ,&
            &SILNPR   ,SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
            &NLOSP    ,NVLAG    ,NWLAG    ,NTLAG    ,NQLAG    ,&
            &NSPDLAG  ,NSVDLAG  ,BETADT   ,&
            &SITR     ,SIRPRG   ,SIRPRN   ,VESL     ,&
            &RCMSLP0  ,XIDT     ,LVADRES  ,LADVAMV  ,&
            &LADVF    ,LCORAN   ,LIMPF    ,L2TLFF   ,LSETTLS  ,&
            &LELTRA
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,VETAF    ,RSTRET   ,VP00
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE

#ifdef DOC
!**** *LACDYNTL* Semi-Lagrangian scheme.  (tangent-linear version)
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
!        *CALL* *LACDYNTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:      ('5' for corresponding trajectory variables)
!          CDCONF  - configuration.
!          KPROMA  - horizontal dimension.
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
!          PQT9    - humidity at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PSVT9   - passive scalars at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PSPT9   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PRES9   - pressure on an interlayer at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PSVT0   - passive scalars at t.
!          PDIVT0  - divergence at t.
!          PSPT0   - ps (NLOSP=1) or ln(ps) (NLOSP=0) at t.
!          PTT0L   - zonal derivative of the t temperature.
!          PTT0M   - meridian derivative of the t temperature.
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
!          PDELP0  - pressure depth of layers at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
!          PVVEL   - w/P a t.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PGM     - mapping factor.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
!          PRATAX  - curvature term Cx = dm/dx (used when plane).
!          PRATAH  - curvature term Cy = dm/dy (used when plane).
!          POROG   - orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.

!        INPUT/OUTPUT:   ('5' for corresponding trajectory variables)
!          PEDOTT9 - etadot at t-dt.
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPNLT9 - nonlinear term in ps-equn at t-dt.
!          PYNLT9  - nonlinear term in Y-corr. s.-i. at t-dt.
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
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC) equation.
!                    (as input contains only the t-dt physics).
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    (as input contains only the t-dt physics).
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains zero).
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
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!                    (as input contains zero).
!          PX9     - 2D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains only the t-dt physics).
!          PX0     - 2D semi-lagrangian quantity to be interpolated at the
!                    medium point if NVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NVLAG=3 for
!                    the continuity equation.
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
!          PO3T1   - t+dt term and other final point terms
!                    for ozone mixing ratio (EC) equation.
!                    (as input contains zero).
!          PSVT1   - t+dt term and other final point terms
!                    for the passive scalars equation.
!                    (as input contains zero).
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.
!                    (as input contains zero).

!        OUTPUT:   ('5' for corresponding trajectory variables)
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
!           LASURE,LASSIETL,LAVENTTL,LATTEXTL,LATTESTL,LAVABOTL
!           Called by CPG.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/08/11.
!        Clive Temperton 00-11-06 : bugfix for ozone advection.
!  ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
!     * dimensions.
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFPASS
!     * quantities linked with timestep
REAL_B,INTENT(IN) ::  PDT
!     * t-dt quantities.
REAL_B,INTENT(IN) ::  PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT9(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT9(KPROMA)
REAL_B,INTENT(IN) ::  PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT9L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT9M(KPROMA)
REAL_B,INTENT(IN) ::  PRES9(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PUT95(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT95(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT95(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT95(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T95(KPROMA,NFLEVG)
!     * t quantities.
REAL_B,INTENT(IN) ::  PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT0(KPROMA)
REAL_B,INTENT(IN) ::  PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PRES0F(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PUT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDIVT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT5(KPROMA)
REAL_B,INTENT(IN) ::  PTT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT5M(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT5L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT5M(KPROMA)
REAL_B,INTENT(IN) ::  PRES5(KPROMA,0:NFLEVG)
!     * other t-dt (PDELP9) and t quantities.
REAL_B,INTENT(IN) ::  PKAP(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP9(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PLNPR0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLNPR9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PALPH0(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP0(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PKAP5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP5(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PRDELP5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PEVEL5(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PVVEL5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSGRT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSGRT5M(KPROMA,NFLEVG)
!     * geographical quantities.
REAL_B,INTENT(IN) ::  PGM   (KPROMA)
REAL_B,INTENT(IN) ::  PRCORI(KPROMA)
REAL_B,INTENT(IN) ::  POMVRL(KPROMA)
REAL_B,INTENT(IN) ::  POMVRM(KPROMA)
REAL_B,INTENT(IN) ::  PRATAX(KPROMA)
REAL_B,INTENT(IN) ::  PRATAH(KPROMA)
REAL_B,INTENT(IN) ::  POROG (KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)

!     INPUT/OUTPUT.
!     * Quantities for extrapolations in 2TLSL scheme.
REAL_B,INTENT(INOUT) ::  PEDOTT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PUNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PEDOTT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PUNLT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVNLT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTNLT95(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPNLT95(KPROMA,NFLEVG)
!     * Quantities for interpolations.
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,NFLSA:NFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PCL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PX0(KPROMA)
REAL_B,INTENT(INOUT) ::  PUL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3L95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PCL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PUL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PCL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PX95(KPROMA)
REAL_B,INTENT(INOUT) ::  PX05(KPROMA)
!     * t+dt final point provisional quantities.
REAL_B,INTENT(INOUT) ::  PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT1(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PUT15(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT15(KPROMA,NFLEVG)

REAL_B,INTENT(INOUT) ::  PULP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,NFLSA:NFLEN)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PURL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PWRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PURL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PUSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PTSI(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPSI(KPROMA)
REAL_B,INTENT(OUT) ::  PURL(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVRL(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PWRL(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PURL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PWRL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PURL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PVRL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(OUT) ::  PURL5(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVRL5(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PWRL5(KPROMA,NFLEVG)

!     LOCAL:
!     * computed in LASURE:
REAL_B :: ZREDIV(KPROMA)
REAL_B :: ZUSDP,ZUSDE
!     * computed in LASSIE or LANHSI:
REAL_B :: ZTOD9  (KPROMA,NFLEVG)
REAL_B :: ZGAGT9L(KPROMA,NFLEVG),ZGAGT9M(KPROMA,NFLEVG)
REAL_B :: ZTOD0  (KPROMA,NFLEVG)
REAL_B :: ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
REAL_B :: ZTOD5  (KPROMA,NFLEVG)
REAL_B :: ZGAGT5L(KPROMA,NFLEVG),ZGAGT5M(KPROMA,NFLEVG)
REAL_B :: ZSPTB(KPROMA)
REAL_B :: ZBDT(KPROMA)
REAL_B :: ZSDIV0(KPROMA,0:NFLEVG)
REAL_B :: ZSDIV9(KPROMA,0:NFLEVG)
REAL_B :: ZSDIV5(KPROMA,0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDPSFI, IYLAG

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2TLFF1, LLADVA, LLADVI, LLADVL, LLSETTLS, LLADVO3

!     LOCAL REAL SCALARS
REAL_B :: ZBETA, ZBT, ZDT, ZESGM, ZESGP


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

! Remark: T/L of LASURE is not needed - results depend on 
! control variable only in the case of the vertically
! non-interpolating scheme [not allowed]

CALL LASURE(CDCONF,BETADT,LSIDG &
           &,KPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT,VESL &
           &,LSPL,LSPI,LSPA,LGPL,LGPI,LGPA,LADVAMV &
           &,LVENIN,LVADRES &
           &,LEPHYS,LMPHYS,LAGPHY,NDPSFI,L2TLFF &
           &,PGM,VETAH,VETAF,PRDELP &
           &,ZDT,ZBETA,ZBT &
           &,LLADVL,LLADVI,LLADVA,IDPSFI,LL2TLFF1 &
           &,ZBDT,ZREDIV,ZESGP,ZESGM &
           &,ZUSDE,ZUSDP )
! In semi-Lagrangian, ozone is always advected if present:
LLADVO3=LSPO3.OR.LGPO3     !! also set in LAPINETL

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIETL(KPROMA,KSTART,KPROF,NFLEVG &
 &,LTWOTL,LSPRT,LIMPF &
 &,RD,RV,RKAPPA,SIRPRN,SITR,SIRPRG &
 &,SIDELP,SILNPR,SIALPH,SIRDEL &
 &,PUT0,PVT0,PDIVT0,PQT0 &
 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
 &,PUT5,PVT5,PDIVT5,PQT5 &
 &,PTT5L,PTT5M,PSPT5L,PSPT5M &
 &,PRCORI &
 &,ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M &
 &,ZSDIV5,ZTOD5,ZGAGT5L,ZGAGT5M )

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LAVENTTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
           &,NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA &
           &,PSGRTL,PSGRTM,ZDT,PRCORI &
           &,VETAH,PRDELP,PEVEL &
           &,PUT0,PVT0,PUT9,PVT9 &
           &,PSGRT5L,PSGRT5M,PRDELP5,PEVEL5 &
           &,PUT5,PVT5,PUT95,PVT95 &
           &,PEDOTT9,PEDOTT95 &
           &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
           &,PURL ,PVRL ,PWRL &
           &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
           &,PURL5,PVRL5,PWRL5 )

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXTL(KPROMA,KSTART,KPROF,KFPASS,NFLEVG,NFLSA,NFLEN &
           &,NWLAG,NTLAG,LLADVO3,LCORAN &
           &,ZDT,ZBT,ZBDT,XIDT &
           &,NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF &
           &,ZESGP,ZESGM &
           &,ZGAGT0L,ZGAGT0M,ZTOD0 &
           &,ZGAGT9L,ZGAGT9M,ZTOD9 &
           &,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0 &
           &,POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF &
           &,VETAH,PRATAX,PRATAH &
           &,PKAP,PVVEL,PRDELP,PEVEL &
           &,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0 &
           &,PUT9,PVT9,PTT9,PQT9,PO3T9,PSVT9 &
           &,ZGAGT5L,ZGAGT5M,ZTOD5,PSGRT5L,PSGRT5M &
           &,PKAP5,PVVEL5,PRDELP5,PEVEL5 &
           &,PUT5,PVT5,PTT5,PQT5,PO3T5 &
           &,PUT95,PVT95,PTT95,PQT95,PO3T95 &
           &,PUNLT9,PVNLT9,PTNLT9 &
           &,PUL0,PVL0,PTL0 &
           &,PUL9,PVL9,PTL9,PQL9,PO3L9,PSVL9 &
           &,PUT1,PVT1,PTT1 &
           &,PUSI,PVSI,PTSI &
           &,PUNLT95,PVNLT95,PTNLT95 &
           &,PUL05,PVL05,PTL05 &
           &,PUL95,PVL95,PTL95,PQL95,PO3L95 &
           &,PUT15,PVT15 )

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
           &,NLOSP,NVLAG,PDT,ZDT,ZBDT,XIDT &
           &,RCMSLP0,RTSUR,VP00,RD &
           &,NSTEP,NTRSLTYPE,LTWOTL,LVENIN,LSETTLS &
           &,ZESGP,ZESGM &
           &,VDELB,POROG,POROGL,POROGM &
           &,ZSDIV0,ZSDIV9,PEVEL,PDELP0,PRES0,PRES9 &
           &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
           &,PSPNLT9,PCL0,PX0,PCL9,PX9,PSPT1,PSPSI &
           &,ZSDIV5,PEVEL5,PDELP5,PRES5 &
           &,PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M &
           &,PSPNLT95,PCL05,PX05,PCL95,PX95 )

!     ------------------------------------------------------------------

!*       6.    RESIDUAL VERTICAL ADVECTIONS FOR NON INT VERT SCHEME.
!              -----------------------------------------------------

!  (No T/L of non-interpolating scheme)

!     ------------------------------------------------------------------

!*       7.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

CALL LAVABOTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,KFPASS &
           &,NLOSP,NVLAG,NWLAG,NTLAG &
           &,LSLPHY,LL2TLFF1,LGPO3 &
           &,PUL9,PVL9,PTL9,PQL9,PO3L9,PCL9,PSVL9 &
           &,PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95 &
           &,PUL0,PVL0,PTL0,PCL0 &
           &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
           &,PUL05,PVL05,PTL05,PCL05 &
           &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LACDYNTL
