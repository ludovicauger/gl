SUBROUTINE LACDYNAD(CDCONF,KPROMA,KSTART,KPROF,PDT,&
 & PUT9  ,PVT9,&
 & PUT0  ,PVT0  ,PTT0  ,PGFL,&
 & PDIVT0,PSPT0,&
 & PTT0L ,PTT0M ,PSPT0L,PSPT0M,&
 & PRES0,&
 & PKAP,&
 & PDELP0,PRDELP,PEVEL ,PVVEL ,PSGRTL,PSGRTM,&
 & PUT5  ,PVT5  ,PTT5  ,PGFL5,&
 & PDIVT5,PSPT5,&
 & PSPT5L,PSPT5M,&
 & PRES5 ,PKAP5,&
 & PDELP5,PRDELP5,PEVEL5,PVVEL5,&
 & PGM   ,PRCORI,POMVRL,POMVRM,&
 & POROG ,POROGL,POROGM,&
 & PEDOTT9, PUNLT9, PVNLT9, PTNLT9, PSPNLT9,&
 & PUL9  ,PVL9  ,PTL9  ,PGFLL9,&
 & PCL9,&
 & PUL0  ,PVL0  ,PTL0  ,PX9,&
 & PUT1  ,PVT1  ,PTT1 ,PSPT1,&
 & PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9,&
 & PUSI  ,PVSI  ,PTSI  ,PSPSI,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PURL  ,PVRL  ,PWRL,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSA    ,NFLEN
USE YOMCT0   , ONLY : LTWOTL   ,LSPRT    ,LSIDG   
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY :        RD       ,&
 & RKAPPA   ,RV  
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF  ,SIALPH   ,&
 & SILNPR   ,SIDELP   ,SIRDEL   ,&
 & NVLAG    ,NWLAG    ,NTLAG    ,BETADT   ,&
 & SITR     ,VESL     ,&
 & RCMSLP0  ,XIDT     ,&
 & LADVF    ,LIMPF    ,L2TLFF   ,LSETTLS  ,&
 & LELTRA  
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOM_YGFL , ONLY : YGFL, YQ

#ifdef DOC
!**** *LACDYNAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.
!          (adjoint code of NH currently not yet coded).

!          Additional remarks:
!          - notation "prehyds" is for hydrostatic surface pressure.
!          - for input and output upper air variables, values are on layers
!            if no other information is provided.
!          - NH variables: "P-hat" is the reduced pressure departure;
!            "d-hat" is the reduced pseudo-vertical divergence.
!          - some options coded in the TL are not yet coded
!            in the AD, but the corresponding dummy
!            arguments have been kept even if they are currently useless.

!          This subroutine fills the semi-Lagrangian buffers to be
!          interpolated.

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
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.

!        INPUT/OUTPUT:   ('5' for corresponding trajectory variables)
!          PUT9    - U-component of the wind on layers at t-dt.
!          PVT9    - V-component of the wind on layers at t-dt.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PGFL    - GFL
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
!          PEDOTT9 - etadot at t-dt.
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPNLT9 - nonlinear term in ps-equn at t-dt.
!          PYNLT9  - nonlinear term in Y-corr. s.-i. at t-dt.
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9    - SL quantity to be interpolated at O for "GFL" equation.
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

!        INPUT:   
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
!        Modified 2000-12  by A. Untch: call to LASSIEAD changed
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(KPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRES0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDELP0(KPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(KPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP5(KPROMA,0:NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)                  :: POMVRL(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: POMVRM(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL9(KPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSI(KPROMA) 
REAL(KIND=JPRB)                  :: PULP9(KPROMA,NFLSA:NFLEN) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVLP9(KPROMA,NFLSA:NFLEN) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTLP9(KPROMA,NFLSA:NFLEN) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLLP9(KPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(KPROMA,NFLEVG) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * dimensions.
! * quantities linked with timestep
! * t quantities.
! * other t quantities.
! * geographical quantities.
! * Quantities for interpolations.
! * t+dt final point provisional quantities.
! * INPUT/OUTPUT.
! * t-dt quantities.
! * t quantities.
! * other t-dt and t quantities.
! * Quantities for extrapolations in 2TLSL scheme.
! * INPUT-TEST:
!     ------------------------------------------------------------------

! - computed in LASURE:
REAL(KIND=JPRB) :: ZREDIV(KPROMA)
! - computed in LASSIE or LANHSI:
REAL(KIND=JPRB) :: ZTOD0  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT0L(KPROMA,NFLEVG),ZGAGT0M(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTOD5  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZBDT(KPROMA)
REAL(KIND=JPRB) :: ZSDIV0(KPROMA)
REAL(KIND=JPRB) :: ZSDIV5(KPROMA,0:NFLEVG)

INTEGER(KIND=JPIM) :: IDPSFI

LOGICAL :: LL2TLFF1,LLSETTLS

REAL(KIND=JPRB) :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "lassiead.intfb.h"
#include "lasure.intfb.h"
#include "lattesad.intfb.h"
#include "lattexad.intfb.h"
#include "laventad.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LACDYNAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LACDYNAD') CALL ABOR1('LACDYNAD: BAD NUMBER OF ARGUMENTS!')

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
! In semi-Lagrangian, ozone is always advected if present:

ZTOD0(:,:)=0.0_JPRB
ZGAGT0L(:,:)=0.0_JPRB
ZGAGT0M(:,:)=0.0_JPRB
ZTOD5(:,:)=0.0_JPRB
ZSDIV0(:)=0.0_JPRB
ZSDIV5(:,:)=0.0_JPRB

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTESAD(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,ZDTS2,ZBDT,XIDT,&
 & RCMSLP0,RTSUR,RD,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,&
 & ZESGP,ZESGM,&
 & VDELB,POROG,POROGL,POROGM,&
 & ZSDIV0,PEVEL,PDELP0,PRES0,&
 & PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,&
 & PSPNLT9,PCL9,PX9,PSPT1,PSPSI,&
 & PEVEL5,PDELP5,PRES5,&
 & PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M,&
 & 'LATTESAD')  

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

CALL LATTEXAD(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NWLAG,NTLAG,&
 & ZDTS2,ZBT,ZBDT,XIDT,&
 & NSTEP,NTRSLTYPE,LTWOTL,LSETTLS,LADVF,L2TLFF,&
 & ZESGP,ZESGM,&
 & ZGAGT0L,ZGAGT0M,ZTOD0,&
 & PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,RCMSLP0,&
 & POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,PTT5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & 'LATTEXAD')  

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LAVENTAD(KPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NSTEP,NTRSLTYPE,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA,&
 & PSGRTL,PSGRTM,ZDTS2,PRCORI,&
 & VETAH,PRDELP,PEVEL,&
 & PUT0,PVT0,PUT9,PVT9,&
 & PRDELP5,PEVEL5,&
 & PEDOTT9,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PURL ,PVRL ,PWRL )  

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

CALL LASSIEAD(KPROMA,KSTART,KPROF,NFLEVG,&
 & LTWOTL,LSPRT,LIMPF,&
 & RD,RV,RKAPPA,SITR,&
 & SIDELP,SILNPR,SIALPH,SIRDEL,&
 & PUT0,PVT0,PDIVT0,PGFL(1,1,YQ%MP),&
 & PTT0L,PTT0M,PSPT0L,PSPT0M,&
 & PDIVT5,PGFL5(1,1,YQ%MP5),PRCORI,&
 & ZSDIV0,ZTOD0,ZGAGT0L,ZGAGT0M,&
 & ZSDIV5,ZTOD5 )  
IF (LHOOK) CALL DR_HOOK('LACDYNAD',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE LACDYNAD
