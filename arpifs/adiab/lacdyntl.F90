SUBROUTINE LACDYNTL(CDCONF,KPROMA,KSTART,KPROF,KFPASS,PDT &
                 &,PUT9  ,PVT9 &
                 &,PUT95 ,PVT95 &
                 &,PUT0  ,PVT0  ,PTT0  ,PQT0  ,PO3T0 &
                 &,PSVT0 ,PDIVT0,PSPT0 &
                 &,PTT0L ,PTT0M ,PSPT0L,PSPT0M &
                 &,PRES0 &
                 &,PKAP  &
                 &,PDELP0,PRDELP,PEVEL ,PVVEL ,PSGRTL,PSGRTM &
                 &,PUT5  ,PVT5  ,PTT5  ,PQT5  ,PO3T5 &
                 &,PDIVT5,PSPT5 &
                 &,PTT5L ,PTT5M ,PSPT5L,PSPT5M &
                 &,PRES5 ,PKAP5 &
                 &,PDELP5,PRDELP5,PEVEL5,PVVEL5,PSGRT5L,PSGRT5M &
                 &,PGM   ,PRCORI,POMVRL,POMVRM &
                 &,POROG ,POROGL,POROGM &
                 &,PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9 &
                 &,PEDOTT95, PUNLT95, PVNLT95, PTNLT95, PSPNLT95 &
                 &,PUL9  ,PVL9  ,PTL9  ,PQL9 &
                 &,PO3L9 ,PSVL9 ,PCL9 &
                 &,PUL95 ,PVL95 ,PTL95 ,PQL95 &
                 &,PO3L95,PCL95 &
                 &,PUL0  ,PVL0  ,PTL0  ,PX9 &
                 &,PUL05 ,PVL05 ,PTL05 ,PX95 &
                 &,PUT1  ,PVT1  ,PTT1  ,PSPT1 &
                 &,PUT15 ,PVT15 &
                 &,PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9 &
                 &,PUSI  ,PVSI  ,PTSI  ,PSPSI &
                 &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
                 &,PURL  ,PVRL  ,PWRL &
                 &,PURL5 ,PVRL5 ,PWRL5 &
                 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN    ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPO3    ,LSPL     ,&
            &LSPI     ,LSPA
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &LVENIN   ,&
! ===  end  of obsolete SLNI3TL scheme ========================================
            &LNHDYN   ,LRPLANE  ,LSIDG   ,LVSLWBC
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,&
            &RKAPPA   ,RV
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,SIALPH   ,&
            &SILNPR   ,SIDELP   ,SIRDEL   ,SITLAF   ,SIDPHI   ,&
            &NVLAG    ,NWLAG    ,NTLAG    ,&
            &NSPDLAG  ,NSVDLAG  ,BETADT   ,&
            &SITR     ,SIRPRG   ,SIRPRN   ,VESL     ,&
            &RCMSLP0  ,XIDT     ,LADVAMV  ,&
            &LADVF    ,LIMPF    ,L2TLFF   ,LSETTLS  ,&
            &RCMSLP0  ,XIDT     ,LADVAMV  ,&
            &LELTRA
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,VETAF    ,RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE

#ifdef DOC
!**** *LACDYNTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.
!
!          Additional remarks:
!          - notation "prehyds" is for hydrostatic surface pressure.
!          - for input and output upper air variables, values are on layers
!            if no other information is provided.
!          - NH variables: "P-hat" is the reduced pressure departure;
!            "d-hat" is the reduced pseudo-vertical divergence.

!          This subroutine fills the semi-Lagrangian buffers to be
!          interpolated.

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
!          PUT9    - U-component of the wind on layers at t-dt.
!          PVT9    - V-component of the wind on layers at t-dt.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PQT0    - humidity "q" on layers at t.
!          PO3T0   - ozone mixing ratio "O3" on layers at t.
!          PSVT0   - passive scalars on layers at t.
!          PDIVT0  - semi-reduced divergence "(M**2 D')" on layers at t.
!          PSPT0   - ln(prehyds) at t.
!          PTT0L   - zonal derivative of the t temperature.
!          PTT0M   - meridian derivative of the t temperature.
!          PSPT0L  - zonal derivative of "ln(prehyds)" at t.
!          PSPT0M  - meridian derivative of "ln(prehyds)" at t.
!          PRES0   - hydrostatic pressure "prehyd" on interlayers at t.
!          PKAP    - "R/cp" on layers at t.
!          PDELP0  - pressure depth of layers at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - "(etadot d prehyd/d eta)" on interlayers at t.
!          PVVEL   - "omega/prehyd" on layers at t.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PGM     - mapping factor.
!          PRCORI  - Coriolis parameter "f = 2 Omega sin(theta)".
!          POMVRL  - zonal component of "2 Omega vec a k".
!          POMVRM  - meridian component of "2 Omega vec a k".
!          POROG   - surface orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.

!        INPUT/OUTPUT:   ('5' for corresponding trajectory variables)
!          PEDOTT9 - etadot at t-dt.
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPNLT9 - nonlinear term in continuity equn at t-dt.
!          PYNLT9  - nonlinear term in Y-corr. s.-i. at t-dt.
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PQL9    - SL quantity to be interpolated at O for "q" equation.
!          PO3L9   - SL quantity to be interpolated at O for "O3" equation.
!          PSVL9   - SL quantity to be interpolated at O
!                    for the passive scalar equations.
!          PCL9    - 3D SL quantity to be interpolated at O
!                    for the continuity equation.
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if NWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if NWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if NTLAG=3,
!                    for the temperature equation.
!          PX9     - 2D SL quantity to be interpolated at
!                    O for the continuity equation.
!          PUT1    - t+dt term and other final point terms for U-wind eqn.
!          PVT1    - t+dt term and other final point terms for V-wind eqn.
!          PTT1    - t+dt term and other final point terms for "T" eqn.
!          PSPT1   - t+dt term and other final point terms for contin. eqn.

!        OUTPUT:   ('5' for corresponding trajectory variables)
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL0   - "etadot"-component of the wind used for the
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
!          PWRL    - "etadot"-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point) 

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!  ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
! * dimensions.
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFPASS
! * quantities linked with timestep.
REAL_B,INTENT(IN) ::  PDT
! * t-dt quantities.
REAL_B,INTENT(IN) ::  PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PUT95(KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT95(KPROMA,NFLEVG)
! * t quantities.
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
! * other t-dt and t quantities.
REAL_B,INTENT(IN) ::  PKAP(KPROMA,NFLEVG)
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
! * geographical quantities.
REAL_B,INTENT(IN) ::  PGM   (KPROMA)
REAL_B,INTENT(IN) ::  PRCORI(KPROMA)
REAL_B,INTENT(IN) ::  POMVRL(KPROMA)
REAL_B,INTENT(IN) ::  POMVRM(KPROMA)
REAL_B,INTENT(IN) ::  POROG (KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)

! * INPUT/OUTPUT.
! * Quantities for extrapolations in 2TLSL scheme.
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
! * Quantities for interpolations.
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
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PUL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3L95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PCL95(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PUL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTL05(KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PX95(KPROMA)
! * t+dt final point provisional quantities.
REAL_B,INTENT(INOUT) ::  PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PUT15(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PVT15(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PULP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9 (KPROMA,NFLSA:NFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,NFLSA:NFLEN)

! * OUTPUT:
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

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

! * LOCAL REAL ARRAYS:
! * computed in LASURE:
REAL_B :: ZREDIV(KPROMA)
! === begin of obsolete SLNI3TL scheme ========================================
REAL_B :: ZUSDP,ZUSDE
! ===  end  of obsolete SLNI3TL scheme ========================================
! * computed in LASSIETL or LANHSITL:
REAL_B :: ZTOD0  (KPROMA,NFLEVG)
REAL_B :: ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
REAL_B :: ZTOD5  (KPROMA,NFLEVG)
REAL_B :: ZGAGT5L(KPROMA,NFLEVG),ZGAGT5M(KPROMA,NFLEVG)
REAL_B :: ZBDT(KPROMA)
REAL_B :: ZSDIV0(KPROMA,0:NFLEVG)
REAL_B :: ZSDIV5(KPROMA,0:NFLEVG)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IDPSFI

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LL2TLFF1, LLADVA, LLADVI, LLADVL, LLSETTLS, LLADVO3

! * LOCAL REAL SCALARS:
REAL_B :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LACDYNTL') CALL ABOR1('LACDYNTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

! Remark: T/L of LASURE is not needed - results depend on 
! control variable only in the case of the vertically
! non-interpolating scheme [not allowed]

CALL LASURE(CDCONF,BETADT,LSIDG &
           &,KPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT,VESL &
           &,LSPL,LSPI,LSPA,LGPL,LGPI,LGPA,LADVAMV &
! === begin of obsolete SLNI3TL scheme ========================================
           &,LVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &,LEPHYS,LMPHYS,LAGPHY,NDPSFI,L2TLFF &
           &,PGM,VETAH,VETAF,PRDELP &
           &,ZDTS2,ZBETA,ZBT &
           &,LLADVL,LLADVI,LLADVA,IDPSFI,LL2TLFF1 &
           &,ZBDT,ZREDIV,ZESGP,ZESGM &
! === begin of obsolete SLNI3TL scheme ========================================
           &,ZUSDE,ZUSDP &
! ===  end  of obsolete SLNI3TL scheme ========================================
           &)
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
           &,PSGRTL,PSGRTM,ZDTS2,PRCORI &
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
           &,NWLAG,NTLAG,LLADVO3 &
           &,ZDTS2,ZBT,ZBDT,XIDT &
           &,NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF &
           &,ZESGP,ZESGM &
           &,ZGAGT0L,ZGAGT0M,ZTOD0 &
           &,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0 &
           &,POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF &
           &,PKAP,PVVEL,PRDELP,PEVEL &
           &,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0 &
           &,ZGAGT5L,ZGAGT5M,ZTOD5,PSGRT5L,PSGRT5M &
           &,PKAP5,PVVEL5,PRDELP5,PEVEL5 &
           &,PUT5,PVT5,PTT5,PQT5,PO3T5 &
           &,PUNLT9,PVNLT9,PTNLT9 &
           &,PUL0,PVL0,PTL0 &
           &,PUL9,PVL9,PTL9,PQL9,PO3L9,PSVL9 &
           &,PUT1,PVT1,PTT1 &
           &,PUSI,PVSI,PTSI &
           &,PUNLT95,PVNLT95,PTNLT95 &
           &,PUL05,PVL05,PTL05 &
           &,PUL95,PVL95,PTL95,PQL95,PO3L95 &
           &,PUT15,PVT15 &
           &,'LATTEXTL')

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN &
           &,NVLAG,ZDTS2,ZBDT,XIDT &
           &,RCMSLP0,RTSUR,RD &
           &,NSTEP,NTRSLTYPE,LTWOTL &
           &,LSETTLS &
           &,ZESGP,ZESGM &
           &,VDELB,POROG,POROGL,POROGM &
           &,ZSDIV0,PEVEL,PDELP0,PRES0 &
           &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M &
           &,PSPNLT9,PCL9,PX9,PSPT1,PSPSI &
           &,ZSDIV5,PEVEL5,PDELP5,PRES5 &
           &,PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M &
           &,PSPNLT95,PCL95,PX95 &
           &,'LATTESTL')

! === begin of obsolete SLNI3TL scheme ========================================
!     ------------------------------------------------------------------

!*       6.    RESIDUAL VERTICAL ADVECTIONS FOR NON INT VERT SCHEME.
!              -----------------------------------------------------

!  (No T/L of non-interpolating scheme)
! ===  end  of obsolete SLNI3TL scheme ========================================

!     ------------------------------------------------------------------

!*       7.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

CALL LAVABOTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,KFPASS &
           &,NVLAG,NWLAG,NTLAG &
           &,LSLPHY,LL2TLFF1,LGPO3 &
           &,PUL9,PVL9,PTL9,PQL9,PO3L9,PCL9,PSVL9 &
           &,PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95 &
           &,PUL0,PVL0,PTL0 &
           &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
           &,PUL05,PVL05,PTL05 &
           &,PURL05,PVRL05,PWRL05,PURL95,PVRL95 &
           &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9 &
           &,'LAVABOTL')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LACDYNTL
