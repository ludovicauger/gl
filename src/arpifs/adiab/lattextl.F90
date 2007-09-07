SUBROUTINE LATTEXTL(KPROMA,KSTART,KPROF,KFLEV,KFLSA,&
 & KFLEN,KWLAG,KTLAG,&
 & PDTS2,PBT,PBDT,PXI,&
 & KSTEP,KTRSLTYPE,LDTWOTL,LDSETTLS,&
 & LDADVF,LD2TLFF,&
 & PESGP,PESGM,&
 & PGAGT0L,PGAGT0M,PTOD0,&
 & PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,PCMSLP0,&
 & POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PGAGT5L,PGAGT5M,PTOD5,&
 & PSGRT5L,PSGRT5M,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,&
 & PUT5,PVT5,PTT5,PGFLT5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & PUNLT95,PVNLT95,PTNLT95,&
 & PUL05,PVL05,PTL05,&
 & PUL95,PVL95,PTL95,PGFLL95,&
 & PUT15,PVT15,&
 & CDLOCK)  

!**** *LATTEXTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.

!     Purpose.
!     --------
!       TL of LATTEX: see LATTEX for more information.
!       Remarks:
!        - TL of SL3TL not yet coded.
!        - TL of SL2TL: only K[X]LAG = 3 is coded.
!        - LATTEX_DNT is its own tangent linear code.

!**   Interface.
!     ----------
!        *CALL* *LATTEXTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
!          PDTS2   - 0.5*time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PBT     - PDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF.
!          PBDT    - PBT if semi-implicit scheme with unreduced
!                    divergence, PBT*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP   - Number of the current time-step.
!          KTRSLTYPE - Storage mode for semi-Lag. trajectory (1 or 2)
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          LDADVF  - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                    formulation for Coriolis term.
!          LD2TLFF - Recalculation of origin point for term 2 Omega wedge r.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PRCORI  - Coriolis parameter "f = 2 Omega sin(theta)".
!          POMVRL  - zonal component of "2 Omega vec a k".
!          POMVRM  - meridian component of "2 Omega vec a k".
!          PCMSLP0 - coefficient for Tanguay/Ritchie modification.
!          POROG   - surface orography.
!          POROGL  - zonal component of the surface orography gradient.
!          POROGM  - meridian component of the surface orography gradient.
!          PTSUR   - Reference surface temperature (standard atmosphere).
!          PRD     - Dry air constant.
!          PCORDIH - Values for the new thermodynamic eq. at half levels
!          PCORDIF - Values for the new thermodynamic eq. at full levels
!          PKAP    - "R/cp" on layers at t.
!          PVVEL   - "omega/prehyd" on layers a t.
!          PRDELP  - "1/(pressure depth of layers)" at t.
!          PEVEL   - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PGFL    - GFL on layers at t.
! ---------------------- trajectory variables -------------------------
!          PGAGT5L - semi-implicit term at time t for U-wind equation.
!          PGAGT5M - semi-implicit term at time t for V-wind equation.
!          PTOD5   - semi-implicit term at time t for temperature equation.
!          PSGRT5L - zonal component of the pressure force term.
!          PSGRT5M - meridian component of the pressure force term.
!          PKAP5   - "R/cp" on layers at t.
!          PVVEL5  - "omega/prehyd" on layers a t.
!          PRDELP5 - "1/(pressure depth of layers)" at t.
!          PEVEL5  - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT5    - U-component of the wind on layers at t.
!          PVT5    - V-component of the wind on layers at t.
!          PTT5    - temperature on layers at t.
!          PGFLT5  - GFL on layers at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9  - SL quantity to be interpolated at O 
!          PUT1    - t+dt term and other final point terms for U-wind eqn.
!          PVT1    - t+dt term and other final point terms for V-wind eqn.
!          PTT1    - t+dt term and other final point terms for "T" eqn.
! ---------------------- trajectory variables -------------------------
!          PUNLT95 - nonlinear term in U-equn at t-dt.
!          PVNLT95 - nonlinear term in V-equn at t-dt.
!          PTNLT95 - nonlinear term in T-equn at t-dt.
!          PUL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL05   - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PUL95   - SL quantity to be interpolated at O for U-wind eqn.
!          PVL95   - SL quantity to be interpolated at O for V-wind eqn.
!          PTL95   - SL quantity to be interpolated at O for "T" equation.
!          PGFLL95 - SL quantity to be interpolated at O 
!          PUT15   - t+dt term and other final point terms for U-wind eqn.
!          PVT15   - t+dt term and other final point terms for V-wind eqn.
! ---------------------------------------------------------------------

!        OUTPUT:
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T,SPD,SVD): 
!                    Part of the t semi-implicit term evaluated at the final 
!                    point in the equation for variable [X], match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation.
!                    * PUSI for U-wind equation.
!                    * PVSI for V-wind equation.
!                    * PTSI for temperature equation.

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
!           none
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF) 

!     Modifications.
!     --------------
!        Original : 99/08/10.
!        Modified 2000-11 by A. Untch: vertical finite element scheme
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Untch  June-2005: TL of Rayleigh friction
!        K.Yessad  Mar-2006: minor reorganisation to match better with LATTEX.
!        K.Yessad  Mar-2007: make the code more modular, cf. the direct code.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : LVERTFE
USE YOM_YGFL , ONLY : YGFL    ,YGFLC
USE YOMCT0   , ONLY : LRFRIC
USE YOMDYN   , ONLY : RKRF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRSLTYPE 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDADVF 
LOGICAL           ,INTENT(IN)    :: LD2TLFF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMSLP0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT5(KPROMA,KFLEV,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL95(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT15(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT15(KPROMA,KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZMOY1U(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZMOY1V(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZMOY1T(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZWT0(KPROMA)
REAL(KIND=JPRB) :: ZWT5(KPROMA)
REAL(KIND=JPRB) :: ZXT9_DUM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCXNLT9_DUM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCXNLT99_DUM(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV,JGFL,JROF
LOGICAL :: LLSETTLSW

REAL(KIND=JPRB) :: ZCMSLP, ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lattex5.intfb.h"
#include "lattex_dnt.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEXTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTEXTL') CALL ABOR1('LATTEXTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*      1.  PRELIMINARY INITIALISATIONS AND TRAJECTORY.
!       -----------------------------------------------

!       1.1 Preliminary initialisations.

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!       1.2 Trajectory.

IF (KTRSLTYPE == 1) THEN
  ! k.y.: I have put all the NTRSLTYPE=1 code in LATTEX5
  !       but this option has never worked nor been validated
  !       (missing code and aborts in some other routines).
  !       ==> code not validated, for this useless option which
  !        is probably a good candidate for pruning.
  CALL LATTEX5(&
   ! --- INPUT --------------------------------------
   & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KWLAG,KTLAG,&
   & PDTS2,PBT,PBDT,PXI,KSTEP,LDTWOTL,LDSETTLS,LDADVF,LD2TLFF,&
   & PESGP,PESGM,PRCORI,POMVRL,POMVRM,PCMSLP0,&
   & POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF,&
   & PGAGT5L,PGAGT5M,PTOD5,PSGRT5L,PSGRT5M,&
   & PKAP5,PVVEL5,PRDELP5,PEVEL5,&
   & PUT5,PVT5,PTT5,PGFLT5,&
   ! --- INPUT-OUTPUT AND OUTPUT --------------------
   & PUNLT95,PVNLT95,PTNLT95,&
   & PUL05,PVL05,PTL05,&
   & PUL95,PVL95,PTL95,PGFLL95,&
   & PUT15,PVT15,&
   ! --- INPUT-TEST ---------------------------------
   & 'LATTEX5')
ENDIF

!     ------------------------------------------------------------------

!*      2.  TREATMENT OF GMV VARIABLES.
!       -------------------------------

!*       2.1   Momentum equation.

! * LDSETTLS is replaced by LLSETTLSW=.FALSE. for wind-eqn if VESL>0 because
!   stable extrapolation deteriorates scores without improving stability.
LLSETTLSW=LDSETTLS.AND.(.NOT.(PESGP > PESGM))

DO JLEV=1,KFLEV

  ! * U
  DO JROF=KSTART,KPROF
    PUSI(JROF,JLEV)=PBT*PGAGT0L(JROF,JLEV)
  ENDDO
  IF (LDADVF) THEN
    DO JROF=KSTART,KPROF
      ZMOY1U(JROF,JLEV) = -PDTS2*PSGRTL(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZMOY1U(JROF,JLEV)=PDTS2*(PRCORI(JROF)*PVT0(JROF,JLEV)-PSGRTL(JROF,JLEV))
    ENDDO
  ENDIF
  IF (LRFRIC) THEN
    DO JROF=KSTART,KPROF
      ZMOY1U(JROF,JLEV)=ZMOY1U(JROF,JLEV)-PDTS2*RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDIF

  ! * V
  DO JROF=KSTART,KPROF
    PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
  ENDDO
  IF (LDADVF) THEN
    DO JROF=KSTART,KPROF
      ZMOY1V(JROF,JLEV) = -PDTS2*PSGRTM(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZMOY1V(JROF,JLEV)=-PDTS2*(PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV))
    ENDDO
  ENDIF

ENDDO

IF (LDTWOTL) THEN

  CALL LATTEX_DNT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LLSETTLSW,&
   & KWLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PUT0,ZXT9_DUM,ZMOY1U,&
   & PUSI,PUNLT9,PUT1,PUL0,PUL9,ZCXNLT9_DUM,ZCXNLT99_DUM)

  CALL LATTEX_DNT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LLSETTLSW,&
   & KWLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PVT0,ZXT9_DUM,ZMOY1V,&
   & PVSI,PVNLT9,PVT1,PVL0,PVL9,ZCXNLT9_DUM,ZCXNLT99_DUM)

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  ! not coded (call to LATTEX_TNT)

ENDIF

!*       2.2   Temperature equation.

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PTSI(JROF,JLEV)=PBDT(JROF)*PTOD0(JROF,JLEV)
  ENDDO
  IF(LVERTFE) THEN
    DO JROF=KSTART,KPROF
      ZWT5(JROF)=PEVEL5(JROF,JLEV)
      ZWT0(JROF)=PEVEL(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZWT5(JROF)=0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))  
      ZWT0(JROF)=0.5_JPRB*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))  
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    ZMOY1T(JROF,JLEV)=&
     & PDTS2*(PKAP(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     & +PKAP5(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     & +PKAP5(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL(JROF,JLEV))&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*PUT0(JROF,JLEV)*POROGL(JROF)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*PVT0(JROF,JLEV)*POROGM(JROF)    &
     & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *( ZWT0(JROF)*PRDELP5(JROF,JLEV)+ZWT5(JROF)*PRDELP (JROF,JLEV) )&
     & *POROG(JROF)  
  ENDDO
ENDDO

IF (LDTWOTL) THEN

  CALL LATTEX_DNT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LDSETTLS,&
   & KTLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PTT0,ZXT9_DUM,ZMOY1T,&
   & PTSI,PTNLT9,PTT1,PTL0,PTL9,ZCXNLT9_DUM,ZCXNLT99_DUM)

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  ! not coded (call to LATTEX_TNT)

ENDIF

!*       2.3   Anhydrostatic variables equations: "pressure departure".

!NYC-NH IF (LDNHDYN) THEN
!NYC-NH   TL not yet coded.
!NYC-NH ENDIF

!*       2.4a  Anhydrostatic variables equations: "vertical divergence".

!NYC-NH IF (LDNHDYN.AND.(.NOT.LGWADV)) THEN
!NYC-NH   TL not yet coded.
!NYC-NH ENDIF

!*       2.4b  Anhydrostatic variables equations: "gw".

!NYC-NH IF (LDNHDYN.AND.LGWADV) THEN
!NYC-NH   TL not yet coded.
!NYC-NH ENDIF

!     ------------------------------------------------------------------

!*      3.  TREATMENT OF GFL VARIABLES.
!       --------------------------------

IF (LDTWOTL) THEN

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1) = &
       & PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1)&
       & +PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP)  
    ENDIF
  ENDDO

ELSE    !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!     ------------------------------------------------------------------

!*      4.  DEALLOCATIONS.
!       ------------------

! Empty for the time being.

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEXTL',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEXTL

