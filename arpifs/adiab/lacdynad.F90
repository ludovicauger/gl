SUBROUTINE LACDYNAD(CDCONF,KPROMA,KSTART,KPROF,KFPASS,PDT &
                 &,PUT9  ,PVT9  ,PTT9  ,PQT9 ,PO3T9 &
                 &,PSVT9 ,PDIVT9,PSPT9 &
                 &,PTT9L ,PTT9M ,PSPT9L,PSPT9M &
                 &,PRES9 &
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
                 &,PDELP5,PRDELP5,PEVEL5,PVVEL5 &
                 &,PGM   ,PRCORI,POMVRL,POMVRM &
                 &,PRATAX,PRATAH,POROG ,POROGL,POROGM &
                 &,PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9 &
                 &,PUL9  ,PVL9  ,PTL9  ,PQL9 &
                 &,PO3L9 ,PSVL9 ,PCL9 &
                 &,PUL0  ,PVL0  ,PTL0  ,PCL0  ,PX9  ,PX0 &
                 &,PUT1  ,PVT1  ,PTT1  ,PQT1 &
                 &,PO3T1 ,PSVT1 ,PSPT1 &
                 &,PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9 &
                 &,PUSI  ,PVSI  ,PTSI  ,PSPSI &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
                 &,PURL  ,PVRL  ,PWRL )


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
!**** *LACDYNAD* Semi-Lagrangian scheme.  (adjoint version)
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
!        *CALL* *LACDYNAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:      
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

!        INPUT/OUTPUT:   ('5' for corresponding trajectory variables)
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
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
!          PQT1    - t+dt term and other final point terms
!                    for the humidity equation.
!          PO3T1   - t+dt term and other final point terms
!                    for ozone mixing ratio (EC) equation.
!          PSVT1   - t+dt term and other final point terms
!                    for the passive scalars equation.
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.

!        INPUT:   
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
!           LASURE,LASSIEAD,LAVENTAD,LATTEXAD,LATTESAD
!           Called by CPGAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/13.
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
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
!     * t quantities.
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
!     * other t quantities.
REAL_B,INTENT(IN) ::  PKAP5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PDELP5(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN) ::  PRDELP5(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PEVEL5(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN) ::  PVVEL5(KPROMA,NFLEVG)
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
!     * Quantities for interpolations.
REAL_B,INTENT(IN) ::  PUL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PVL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PTL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PQL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PO3L9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PSVL9(KPROMA,NFLSA:NFLEN,KFPASS)
REAL_B,INTENT(IN) ::  PCL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PUL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PVL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PTL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PCL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PX9(KPROMA)
REAL_B,INTENT(IN) ::  PX0(KPROMA)
!     * t+dt final point provisional quantities.
REAL_B,INTENT(IN) ::  PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT1(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN) ::  PSPT1(KPROMA)

REAL_B,INTENT(IN) ::  PURL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PVRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PWRL0(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PURL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PVRL9(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(IN) ::  PUSI(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVSI(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTSI(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPSI(KPROMA)
REAL_B,INTENT(IN) ::  PURL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL(KPROMA,NFLEVG)

!     INPUT/OUTPUT.
!     * t-dt quantities.
REAL_B,INTENT(INOUT) ::  PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT9(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) ::  PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT9(KPROMA)
REAL_B,INTENT(INOUT) ::  PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT9L(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT9M(KPROMA)
REAL_B,INTENT(INOUT) ::  PRES9(KPROMA,0:NFLEVG)
!     * t quantities.
REAL_B,INTENT(INOUT) ::  PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT) ::  PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT0(KPROMA)
REAL_B,INTENT(INOUT) ::  PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT0L(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0M(KPROMA)
REAL_B,INTENT(INOUT) ::  PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT) ::  PRES0F(KPROMA,NFLEVG)
!     * other t-dt (PDELP9) and t quantities.
REAL_B,INTENT(INOUT) ::  PKAP(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PDELP9(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(INOUT) ::  PLNPR0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PLNPR9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PALPH0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PDELP0(KPROMA,0:NFLEVG+1)
REAL_B,INTENT(INOUT) ::  PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT) ::  PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSGRTM(KPROMA,NFLEVG)
!     * Quantities for extrapolations in 2TLSL scheme.
REAL_B,INTENT(INOUT) ::  PEDOTT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PUNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTNLT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,NFLEVG)

REAL_B,INTENT(INOUT) ::  PULP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,NFLSA:NFLEN)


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
REAL_B :: ZBDT(KPROMA)
REAL_B :: ZSDIV0(KPROMA,0:NFLEVG)
REAL_B :: ZSDIV9(KPROMA,0:NFLEVG)
REAL_B :: ZSDIV5(KPROMA,0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDPSFI, IYLAG, JROF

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
LLADVO3=LSPO3.OR.LGPO3    !! also set in LAPINEAD

ZTOD9(:,:)=_ZERO_
ZGAGT9L(:,:)=_ZERO_
ZGAGT9M(:,:)=_ZERO_
ZTOD0(:,:)=_ZERO_
ZGAGT0L(:,:)=_ZERO_
ZGAGT0M(:,:)=_ZERO_
ZTOD5(:,:)=_ZERO_
ZSDIV0(:,:)=_ZERO_
ZSDIV9(:,:)=_ZERO_
ZSDIV5(:,:)=_ZERO_

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESAD(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
           &,NLOSP,NVLAG,PDT,ZDT,ZBDT,XIDT &
           &,RCMSLP0,RTSUR,VP00,RD &
           &,NSTEP,NTRSLTYPE,LTWOTL,LVENIN,LSETTLS &
           &,ZESGP,ZESGM &
           &,VDELB,POROG,POROGL,POROGM &
           &,ZSDIV0,ZSDIV9,PEVEL,PDELP0,PRES0,PRES9 &
           &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
           &,PSPNLT9,PCL0,PX0,PCL9,PX9,PSPT1,PSPSI &
           &,PEVEL5,PDELP5,PRES5 &
           &,PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M )

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXAD(KPROMA,KSTART,KPROF,KFPASS,NFLEVG,NFLSA,NFLEN &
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
           &,PKAP5,PVVEL5,PRDELP5,PEVEL5,PTT5 &
           &,PUNLT9,PVNLT9,PTNLT9 &
           &,PUL0,PVL0,PTL0 &
           &,PUL9,PVL9,PTL9,PQL9,PO3L9,PSVL9 &
           &,PUT1,PVT1,PTT1 &
           &,PUSI,PVSI,PTSI )

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LAVENTAD(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
           &,NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA &
           &,PSGRTL,PSGRTM,ZDT,PRCORI &
           &,VETAH,PRDELP,PEVEL &
           &,PUT0,PVT0,PUT9,PVT9 &
           &,PRDELP5,PEVEL5 &
           &,PEDOTT9 &
           &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
           &,PURL ,PVRL ,PWRL )

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIEAD(KPROMA,KSTART,KPROF,NFLEVG &
 &,LTWOTL,LSPRT,LIMPF &
 &,RD,RV,RKAPPA,SIRPRN,SITR,SIRPRG &
 &,SIDELP,SILNPR,SIALPH,SIRDEL &
 &,PUT0,PVT0,PDIVT0,PQT0 &
 &,PTT0L,PTT0M,PSPT0L,PSPT0M &
 &,PDIVT5,PQT5,PRCORI &
 &,ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M &
 &,ZSDIV5,ZTOD5 )

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LACDYNAD
