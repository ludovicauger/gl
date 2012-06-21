SUBROUTINE LATTEXAD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,&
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
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,PTT5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & CDLOCK)  

!**** *LATTEXAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.

!     Purpose.
!     --------
!       AD of LATTEX: see LATTEX for more information.
!       Remarks:
!        - AD of SL3TL not yet coded.
!        - AD of SL2TL: only K[X]LAG = 2 is coded.
!        - LATTEXAD is not as modular as LATTEX
!          (LATTEX_TNT_AD and LATTEX_DNT_AD are not yet coded).

!**   Interface.
!     ----------
!        *CALL* *LATTEXAD(..)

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
! ---------------------- trajectory variables -------------------------
!          PKAP5   - "R/cp" on layers at t.
!          PVVEL5  - "omega/prehyd" on layers a t.
!          PRDELP5 - "1/(pressure depth of layers)" at t.
!          PEVEL5  - "etadot (d prehyd/d eta)" on interlayers at t.
!          PTT5    - temperature on layers at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PKAP    - "R/cp" on layers at t.
!          PVVEL   - "omega/prehyd" on layers a t.
!          PRDELP  - "1/(pressure depth of layers)" at t.
!          PEVEL   - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PGFL    - GFL on layers at t.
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
!          PGFLL9  - SL quantity to be interpolated at O for "GFL" equations.
!          PUT1    - t+dt term and other final point terms for U-wind eqn.
!          PVT1    - t+dt term and other final point terms for V-wind eqn.
!          PTT1    - t+dt term and other final point terms for "T" eqn.
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T): 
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
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF) 

!     Modifications.
!     --------------
!        Original : 99/10/12.
!        Modified 2000-11 by A. Untch: vertical finite element scheme
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Untch  June-2005: AD of Rayleigh friction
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
INTEGER(KIND=JPIM)               :: KTRSLTYPE ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDADVF 
LOGICAL                          :: LD2TLFF ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)                  :: POMVRL(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: POMVRM(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMSLP0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZMOY1U(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZMOY1V(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZMOY1T(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZWT0(KPROMA)
REAL(KIND=JPRB) :: ZWT5(KPROMA)

INTEGER(KIND=JPIM) :: JLEV,JGFL,JROF
LOGICAL :: LLSETTLSW

REAL(KIND=JPRB) :: ZCMSLP, ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lattex_dnt_ad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEXAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTEXAD') CALL ABOR1('LATTEXAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*      1.  PRELIMINARY INITIALISATIONS.
!       --------------------------------

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!     ------------------------------------------------------------------

!*      2.  TREATMENT OF GMV VARIABLES.
!       -------------------------------

!*       2.1   Momentum equation.

! * LDSETTLS is replaced by LLSETTLSW=.FALSE. for wind-eqn if VESL>0 because
!   stable extrapolation deteriorates scores without improving stability.
LLSETTLSW=LDSETTLS.AND.(.NOT.(PESGP > PESGM))

IF (LDTWOTL) THEN

  CALL LATTEX_DNT_AD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LLSETTLSW,&
   & KWLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PUT0,ZMOY1U,&
   & PUSI,PUNLT9,PUT1,PUL0,PUL9)

  CALL LATTEX_DNT_AD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LLSETTLSW,&
   & KWLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PVT0,ZMOY1V,&
   & PVSI,PVNLT9,PVT1,PVL0,PVL9)

ELSE         !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  ! not coded (call to LATTEX_TNT_AD)

ENDIF

DO JLEV=1,KFLEV

  ! * U
  IF (LRFRIC) THEN
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*RKRF(JLEV)*ZMOY1U(JROF,JLEV)
    ENDDO
  ENDIF
  IF (LDADVF) THEN
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)-PDTS2*ZMOY1U(JROF,JLEV)  
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PSGRTL(JROF,JLEV)=PSGRTL(JROF,JLEV)-PDTS2*ZMOY1U(JROF,JLEV)  
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PDTS2*PRCORI(JROF)*ZMOY1U(JROF,JLEV)  
    ENDDO
  ENDIF

  DO JROF=KSTART,KPROF
    PGAGT0L(JROF,JLEV)=PGAGT0L(JROF,JLEV)+PBT*PUSI(JROF,JLEV)  
  ENDDO

  ! * V
  IF (LDADVF) THEN
    DO JROF=KSTART,KPROF
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)-PDTS2*ZMOY1V(JROF,JLEV)  
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PSGRTM(JROF,JLEV)=PSGRTM(JROF,JLEV)-PDTS2*ZMOY1V(JROF,JLEV)  
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*PRCORI(JROF)*ZMOY1V(JROF,JLEV)  
    ENDDO
  ENDIF

  DO JROF=KSTART,KPROF
    PGAGT0M(JROF,JLEV)=PGAGT0M(JROF,JLEV)+PBT*PVSI(JROF,JLEV)  
  ENDDO

ENDDO

!*       2.2   Temperature equation.

IF (LDTWOTL) THEN

  CALL LATTEX_DNT_AD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,LDSETTLS,&
   & KTLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,PTT0,ZMOY1T,&
   & PTSI,PTNLT9,PTT1,PTL0,PTL9)

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  ! not coded (call to LATTEX_TNT_AD)

ENDIF

DO JLEV=1,KFLEV

  IF(LVERTFE) THEN
    ZWT5(KSTART:KPROF)=PEVEL5(KSTART:KPROF,JLEV)
  ELSE
    DO JROF=KSTART,KPROF
      ZWT5(JROF)=0.5_JPRB*(PEVEL5(JROF,JLEV)+PEVEL5(JROF,JLEV-1))  
    ENDDO
  ENDIF

  DO JROF=KSTART,KPROF
    PKAP(JROF,JLEV)=PKAP(JROF,JLEV)&
     & +PDTS2*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV)*ZMOY1T(JROF,JLEV)  
    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     & +PDTS2*PKAP5(JROF,JLEV)*PVVEL5(JROF,JLEV)*ZMOY1T(JROF,JLEV)  
    PVVEL(JROF,JLEV)=PVVEL(JROF,JLEV)&
     & +PDTS2*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV)*ZMOY1T(JROF,JLEV)  
    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGL(JROF)*ZMOY1T(JROF,JLEV)  
    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGM(JROF)*ZMOY1T(JROF,JLEV)  
    ZWT0(JROF)=PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *PRDELP5(JROF,JLEV)*POROG(JROF)*ZMOY1T(JROF,JLEV)  
    PRDELP(JROF,JLEV)=PRDELP(JROF,JLEV)&
     & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *ZWT5(JROF)*POROG(JROF)*ZMOY1T(JROF,JLEV)  
  ENDDO

  IF(LVERTFE) THEN
    DO JROF=KSTART,KPROF
      PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+ZWT0(JROF)  
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+0.5_JPRB*ZWT0(JROF)  
      PEVEL(JROF,JLEV-1)=PEVEL(JROF,JLEV-1)+0.5_JPRB*ZWT0(JROF)  
    ENDDO
  ENDIF

  DO JROF=KSTART,KPROF
    PTOD0(JROF,JLEV)=PTOD0(JROF,JLEV)+PBDT(JROF)*PTSI(JROF,JLEV)  
  ENDDO

ENDDO

!*       2.3   Anhydrostatic variables equations: "pressure departure".

!NYC-NH IF (LDNHDYN) THEN
!NYC-NH   AD not yet coded.
!NYC-NH ENDIF

!*       2.4a  Anhydrostatic variables equations: "vertical divergence".

!NYC-NH IF (LDNHDYN.AND.(.NOT.LGWADV)) THEN
!NYC-NH   AD not yet coded.
!NYC-NH ENDIF

!*       2.4b  Anhydrostatic variables equations: "gw".

!NYC-NH IF (LDNHDYN.AND.LGWADV) THEN
!NYC-NH   AD not yet coded.
!NYC-NH ENDIF

!     ------------------------------------------------------------------

!*      3.  TREATMENT OF GFL VARIABLES.
!       --------------------------------

IF (LDTWOTL) THEN

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP) = &
       & PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP)+&
       & PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1)  
    ENDIF
  ENDDO

ELSE    !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!     ------------------------------------------------------------------

!*      4.  DEALLOCATIONS.
!       ------------------

! Empty for the time being.

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEXAD',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEXAD

