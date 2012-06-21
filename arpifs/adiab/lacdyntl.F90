SUBROUTINE LACDYNTL(CDCONF,KPROMA,KSTART,KPROF,PDT,&
 & PUT9  ,PVT9,&
 & PUT95 ,PVT95,&
 & PUT0  ,PVT0  ,PTT0  ,PGFL,&
 & PDIVT0,PSPT0,&
 & PTT0L ,PTT0M ,PSPT0L,PSPT0M,&
 & PRES0,&
 & PKAP,&
 & PDELP0,PRDELP,PEVEL ,PVVEL ,PSGRTL,PSGRTM,&
 & PUT5  ,PVT5  ,PTT5  ,PGFL5,&
 & PDIVT5,PSPT5,&
 & PTT5L ,PTT5M ,PSPT5L,PSPT5M,&
 & PRES5 ,PKAP5,&
 & PDELP5,PRDELP5,PEVEL5,PVVEL5,PSGRT5L,PSGRT5M,&
 & PGM   ,PRCORI,POMVRL,POMVRM,&
 & POROG ,POROGL,POROGM,&
 & PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9,&
 & PEDOTT95, PUNLT95, PVNLT95, PTNLT95, PSPNLT95,&
 & PUL9  ,PVL9  ,PTL9  ,PGFLL9,&
 & PCL9,&
 & PUL95 ,PVL95 ,PTL95 ,PGFLL95,&
 & PCL95,&
 & PUL0  ,PVL0  ,PTL0  ,PX9,&
 & PUL05 ,PVL05 ,PTL05 ,PX95,&
 & PUT1  ,PVT1  ,PTT1  ,PSPT1,&
 & PUT15 ,PVT15,&
 & PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9,&
 & PUSI  ,PVSI  ,PTSI  ,PSPSI,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PURL  ,PVRL  ,PWRL,&
 & PURL5 ,PVRL5 ,PWRL5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LTWOTL   ,LSPRT    ,LSIDG   
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY :        RD       ,&
 & RV  
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,NVLAG    ,&
 & NWLAG    ,NTLAG   ,&
 & BETADT   ,VESL    ,XIDT     ,&
 & LADVF   ,LIMPF    ,L2TLFF   ,&
 & LSETTLS  ,LELTRA  ,RCMSLP0  
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOM_YGFL , ONLY : YGFL, YQ

#ifdef DOC
!**** *LACDYNTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.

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
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!          PUT9    - U-component of the wind on layers at t-dt.
!          PVT9    - V-component of the wind on layers at t-dt.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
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
!          PGFLL9  - SL quantity to be interpolated at O 
!          PO3L9   - SL quantity to be interpolated at O for "O3" equation.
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
!        A. Untch 2000-12: changes to call to LASSIETL
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!  ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(KPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP0(KPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(KPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP5(KPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT95(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL95(KPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX95(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT15(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL05(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL95(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PULP9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVLP9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTLP9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLLP9(KPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL5(KPROMA,NFLEVG) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * dimensions.
! * quantities linked with timestep.
! * t-dt quantities.
! * t quantities.
! * other t-dt and t quantities.
! * geographical quantities.
! * INPUT/OUTPUT.
! * Quantities for extrapolations in 2TLSL scheme.
! * Quantities for interpolations.
! * t+dt final point provisional quantities.
! * OUTPUT:
! * INPUT-TEST:
! * computed in LASURE:
REAL(KIND=JPRB) :: ZREDIV(KPROMA)
! * computed in LASSIETL or LANHSITL:
REAL(KIND=JPRB) :: ZTOD0  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTOD5  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT5L(KPROMA,NFLEVG),ZGAGT5M(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZBDT(KPROMA)
REAL(KIND=JPRB) :: ZSDIV0(KPROMA)
REAL(KIND=JPRB) :: ZSDIV5(KPROMA)

INTEGER(KIND=JPIM) :: IDPSFI

LOGICAL :: LL2TLFF1, LLSETTLS

REAL(KIND=JPRB) :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "lassietl.intfb.h"
#include "lasure.intfb.h"
#include "lattestl.intfb.h"
#include "lattextl.intfb.h"
#include "lavabotl.intfb.h"
#include "laventtl.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LACDYNTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LACDYNTL') CALL ABOR1('LACDYNTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

! Remark: T/L of LASURE is not needed - results depend on 
! control variable only in the case of the vertically
! non-interpolating scheme [not allowed]

CALL LASURE(CDCONF,BETADT,LSIDG,&
 & KPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT,VESL,&
 & LEPHYS,LMPHYS,LAGPHY,NDPSFI,L2TLFF,&
 & PGM,&
 & ZDTS2,ZBETA,ZBT,&
 & IDPSFI,LL2TLFF1,&
 & ZBDT,ZREDIV,ZESGP,ZESGM &
 & )  

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIETL(KPROMA,KSTART,KPROF,NFLEVG,&
 & LTWOTL,LSPRT,LIMPF,&
 & RD,RV,&
 & PUT0,PVT0,PDIVT0,PGFL(1,1,YQ%MP),&
 & PTT0L,PTT0M,PSPT0L,PSPT0M,&
 & PUT5,PVT5,PDIVT5,PGFL5(1,1,YQ%MP5),&
 & PTT5L,PTT5M,PSPT5L,PSPT5M,&
 & PRCORI,&
 & ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M,&
 & ZSDIV5,ZTOD5,ZGAGT5L,ZGAGT5M )  

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LAVENTTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA,&
 & PSGRTL,PSGRTM,ZDTS2,PRCORI,&
 & VETAH,PRDELP,PEVEL,&
 & PUT0,PVT0,PUT9,PVT9,&
 & PSGRT5L,PSGRT5M,PRDELP5,PEVEL5,&
 & PUT5,PVT5,PUT95,PVT95,&
 & PEDOTT9,PEDOTT95,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PURL ,PVRL ,PWRL,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PURL5,PVRL5,PWRL5 )  

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NWLAG,NTLAG,&
 & ZDTS2,ZBT,ZBDT,XIDT,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF,&
 & ZESGP,ZESGM,&
 & ZGAGT0L,ZGAGT0M,ZTOD0,&
 & PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0,&
 & POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & PUT0,PVT0,PTT0,PGFL,&
 & ZGAGT5L,ZGAGT5M,ZTOD5,PSGRT5L,PSGRT5M,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,&
 & PUT5,PVT5,PTT5,PGFL5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & PUNLT95,PVNLT95,PTNLT95,&
 & PUL05,PVL05,PTL05,&
 & PUL95,PVL95,PTL95,PGFLL95,&
 & PUT15,PVT15,&
 & 'LATTEXTL')  

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,ZDTS2,ZBDT,XIDT,&
 & RCMSLP0,RTSUR,RD,&
 & NSTEP,NTRSLTYPE,LTWOTL,&
 & LSETTLS,&
 & ZESGP,ZESGM,&
 & VDELB,POROG,POROGL,POROGM,&
 & ZSDIV0,PEVEL,PDELP0,PRES0,&
 & PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,&
 & PSPNLT9,PCL9,PX9,PSPT1,PSPSI,&
 & ZSDIV5,PEVEL5,PDELP5,PRES5,&
 & PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M,&
 & PSPNLT95,PCL95,PX95,&
 & 'LATTESTL')  

!     ------------------------------------------------------------------

!*       7.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------

CALL LAVABOTL(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,NWLAG,NTLAG,&
 & LSLPHY,LL2TLFF1,&
 & PUL9,PVL9,PTL9,PGFLL9,PCL9,&
 & PUL95,PVL95,PTL95,PGFLL95,PCL95,&
 & PUL0,PVL0,PTL0,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PUL05,PVL05,PTL05,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & 'LAVABOTL')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LACDYNTL',1,ZHOOK_HANDLE)
END SUBROUTINE LACDYNTL
