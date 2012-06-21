SUBROUTINE LATTEPC(LDCORRECTOR,&
 & KPROMA,KPROMNH,KSTART,KPROF,KFLEV,KFLSA,&
 & KFLEN,KWLAG,KTLAG,KSPDLAG,KSVDLAG,LDNHDYN,&
 & PBT,PBDT,PXI,KSTEP,LDTWOTL,LDPC_NESC,LDSETTLS,&
 & LDADVF,PESGP,PESGM,&
 !---------------------------------
 ! JV input
 !---------------------------------
 & PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0,&
 & PMOY1U,PMOY1V,PMOY1T,PMOY1SPD,PMOY1SVD,&
 !---------------------------------
 ! JV for continuity equation
 !---------------------------------
 & KVLAG,PSDIV0,PVDELB,PMOY1SP,&
 !---------------------------------
 ! JV input/output 
 !---------------------------------
 & PUNLT9,PVNLT9,PTNLT9,&
 & PSPDNLT9,PSVDNLT9,PSPNLT9,&
 & PUL9,PVL9,PTL9,PSPDL9,PSVDL9,PCL9,&
 & PUT1,PVT1,PTT1,PSPDT1,PSVDT1,PSPT1 &
 & )  

#ifdef DOC
!**** *LATTEPC*   Semi-Lagrangian scheme.
!                 P/C scheme computation of ( Y(+)-Y(0) )/2 - Y(m)
!                 if: LDCORRECTOR = .F. then Y(m) - Y(0)/2 is computed 
!                     LDCORRECTOR = .T. then Y(+)          is computed

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTEPC(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension of some nh working arrays
!                    (KPROMNH=KPROMA if LDNHDYN). 
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
!          KSPDLAG - type of SL discretisation for "P-hat" equation.
!          KSVDLAG - type of SL discretisation for "d" equation.
!          LDNHDYN - .T.: non hydrostatic model; .F.: hydrostatic model.
!          PBT     - PBT*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF.
!          PBDT    - PBT if semi-implicit scheme with unreduced
!                    divergence, PBT*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          LDADVF  - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                    formulation for Coriolis term.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSPDS0  - semi-implicit term at time t for "P-hat" equation.
!          PLPD0   - semi-implicit term at time t for "d" equation.
!          PMOY1[X]- nonlinear model at time t

!        INPUT/OUTPUT:
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPDNLT9- nonlinear term in "P-hat"-equn at t-dt.
!          PSVDNLT9- nonlinear term in "d"-equn at t-dt.
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "P-hat" equation.
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "d" equation.
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
!          PSPDT1  - t+dt term and other final point terms
!                    for the "P-hat" equation.
!          PSVDT1  - t+dt term and other final point terms
!                    for the "d" equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!     J.Vivoda : general P/C scheme for 2TL without trajectories reiterations

!     Modifications.
!     --------------
!        Original : NOVEMBER 2001
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY : NULOUT

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
LOGICAL           ,INTENT(IN)    :: LDCORRECTOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPDLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDPC_NESC 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL                          :: LDADVF ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1U(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1V(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1T(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1SPD(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1SVD(KPROMNH,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDELB(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1SP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
!     INPUT - CONTINUITY EQUATION
!     INPUT/OUTPUT:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * ZMNL is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZYM (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
!     * ZY0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) ::  ZMNL  (KPROMA)
REAL(KIND=JPRB) ::  ZSI   (KPROMA)
REAL(KIND=JPRB) ::  ZY0   (KPROMA)
REAL(KIND=JPRB) ::  ZYM   (KPROMA)
REAL(KIND=JPRB) ::  ZNLRES(KPROMA)

LOGICAL :: LLSETTLSW

REAL(KIND=JPRB) :: ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEPC',0,ZHOOK_HANDLE)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!*       1.   Momentum equation. 

! * LDSETTLS is replaced by LLSETTLSW=.FALSE. for wind-eqn if VESL>0 because
!   stable extrapolation deteriorates scores without improving stability.
LLSETTLSW=.FALSE.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    !----------------------------------------------------------------
    ! U wind
    !----------------------------------------------------------------
    ZSI(KSTART:KPROF)  =PBT*PGAGT0L(KSTART:KPROF,JLEV)
    ZMNL(KSTART:KPROF) =PMOY1U(KSTART:KPROF,JLEV)

    ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)

    IF( .NOT.LDCORRECTOR )THEN

      IF (KSTEP <= 0) THEN
        ZYM(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
        ZY0(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -PUNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
             & -0.5_JPRB*PUNLT9(KSTART:KPROF,JLEV))  
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PUNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LLSETTLSW) THEN
            ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
             & -PUNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PUNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF( LDPC_NESC )THEN
          PUNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
        ELSE
          PUNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
        ENDIF
      ELSE
        PUNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
      ENDIF
      IF (KWLAG == 2.OR.KWLAG == 3) THEN
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PUL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PUT1(KSTART:KPROF,JLEV)=ZY0(KSTART:KPROF)
          ELSE
            PUL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PUT1(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)
          ENDIF
        ELSE
          IF (LLSETTLSW) THEN
            PUL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -PESGM*ZNLRES(KSTART:KPROF)  
            PUT1(KSTART:KPROF,JLEV)=PESGP*ZY0(KSTART:KPROF)
          ELSE
            PUL9(KSTART:KPROF,JLEV)=PESGM*(ZYM(KSTART:KPROF)&
             & -ZNLRES(KSTART:KPROF))  
            PUT1(KSTART:KPROF,JLEV)=PESGP*ZYM(KSTART:KPROF)
          ENDIF
        ENDIF
      ENDIF

    ELSE ! LDCORRECTOR

      IF (PXI > 0.0_JPRB) THEN
        PUT1(KSTART:KPROF,JLEV)= &
         & ZXIGP*ZNLRES(KSTART:KPROF)-PUT1(KSTART:KPROF,JLEV)  
      ELSE
        PUT1(KSTART:KPROF,JLEV)= &
         & PESGP*ZNLRES(KSTART:KPROF)-PUT1(KSTART:KPROF,JLEV)  
      ENDIF

    ENDIF

    !----------------------------------------------------------------
    ! V wind
    !----------------------------------------------------------------
    ZSI(KSTART:KPROF)  =PBT*PGAGT0M(KSTART:KPROF,JLEV)
    ZMNL(KSTART:KPROF) =PMOY1V(KSTART:KPROF,JLEV)

    ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)

    IF( .NOT.LDCORRECTOR )THEN

      IF (KSTEP <= 0) THEN
        ZYM(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
        ZY0(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -PVNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
             & -0.5_JPRB*PVNLT9(KSTART:KPROF,JLEV))  
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PVNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LLSETTLSW) THEN
            ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
             & -PVNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PVNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF( LDPC_NESC )THEN
          PVNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
        ELSE
          PVNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
        ENDIF
      ELSE
        PVNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
      ENDIF

      IF (KWLAG == 2.OR.KWLAG == 3) THEN
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PVL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PVT1(KSTART:KPROF,JLEV)=ZY0(KSTART:KPROF)
          ELSE
            PVL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PVT1(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)
          ENDIF
        ELSE
          IF (LLSETTLSW) THEN
            PVL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -PESGM*ZNLRES(KSTART:KPROF)  
            PVT1(KSTART:KPROF,JLEV)=PESGP*ZY0(KSTART:KPROF)
          ELSE
            PVL9(KSTART:KPROF,JLEV)=PESGM*(ZYM(KSTART:KPROF)&
             & -ZNLRES(KSTART:KPROF))  
            PVT1(KSTART:KPROF,JLEV)=PESGP*ZYM(KSTART:KPROF)
          ENDIF
        ENDIF
      ENDIF

    ELSE ! LDCORRECTOR

      IF (PXI > 0.0_JPRB) THEN
        PVT1(KSTART:KPROF,JLEV)= &
         & ZXIGP*ZNLRES(KSTART:KPROF)-PVT1(KSTART:KPROF,JLEV)  
      ELSE
        PVT1(KSTART:KPROF,JLEV)= &
         & PESGP*ZNLRES(KSTART:KPROF)-PVT1(KSTART:KPROF,JLEV)  
      ENDIF

    ENDIF

  ENDDO

ELSE

  WRITE(NULOUT,*) "PREDICTOR/CORRECTOR SCHEME IS NOT CODED FOR 3TL SL SCHEME"
  CALL ABOR1("LATTEPC: P/C SCHEME USED IN 3TL CONTEXT")

ENDIF

!*       2.   Temperature equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    ZSI(KSTART:KPROF)=PBDT(KSTART:KPROF)*PTOD0(KSTART:KPROF,JLEV)
    ZMNL(KSTART:KPROF)=PMOY1T(KSTART:KPROF,JLEV)

    ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)

    IF( .NOT.LDCORRECTOR )THEN

      IF (KSTEP <= 0) THEN
        ZYM(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
        ZY0(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -PTNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
             & -0.5_JPRB*PTNLT9(KSTART:KPROF,JLEV))  
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PTNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
             & -PTNLT9(KSTART:KPROF,JLEV)  
            ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSEIF(LDPC_NESC)THEN
            ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ELSE
            ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
             & -0.5_JPRB*PTNLT9(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF( LDPC_NESC )THEN
          PTNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
        ELSE
          PTNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
        ENDIF
      ELSE
        PTNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
      ENDIF
      IF (KTLAG == 2.OR.KTLAG == 3) THEN
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PTL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PTT1(KSTART:KPROF,JLEV)=ZY0(KSTART:KPROF)
          ELSE
            PTL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PTT1(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PTL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -PESGM*ZNLRES(KSTART:KPROF)  
            PTT1(KSTART:KPROF,JLEV)=PESGP*ZY0(KSTART:KPROF)
          ELSE
            PTL9(KSTART:KPROF,JLEV)=PESGM*(ZYM(KSTART:KPROF)&
             & -ZNLRES(KSTART:KPROF))  
            PTT1(KSTART:KPROF,JLEV)=PESGP*ZYM(KSTART:KPROF)
          ENDIF
        ENDIF
      ENDIF
  
    ELSE ! LDCORRECTOR

      IF (PXI > 0.0_JPRB) THEN
        PTT1(KSTART:KPROF,JLEV)= &
         & ZXIGP*ZNLRES(KSTART:KPROF)-PTT1(KSTART:KPROF,JLEV)  
      ELSE
        PTT1(KSTART:KPROF,JLEV)= &
         & PESGP*ZNLRES(KSTART:KPROF)-PTT1(KSTART:KPROF,JLEV)  
      ENDIF

    ENDIF

  ENDDO

ELSE

  WRITE(NULOUT,*) "PREDICTOR/CORRECTOR SCHEME IS NOT CODED FOR 3TL SL SCHEME"
  CALL ABOR1("LATTEPC: P/C SCHEME USED IN 3TL CONTEXT")

ENDIF

!*       5.   Anhydrostatic variables equations.

IF (LDNHDYN) THEN

!       * rescaled pressure departure.

  IF (LDTWOTL) THEN

    DO JLEV=1,KFLEV

      ZSI(KSTART:KPROF) =PBDT(KSTART:KPROF)*PSPDS0(KSTART:KPROF,JLEV)
      ZMNL(KSTART:KPROF)=PMOY1SPD(KSTART:KPROF,JLEV)

      ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)

      IF( .NOT.LDCORRECTOR )THEN
  
        IF (KSTEP <= 0) THEN
          ZYM(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
          ZY0(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
        ELSE
          IF (PXI > 0.0_JPRB) THEN
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -PSPDNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
               & -0.5_JPRB*PSPDNLT9(KSTART:KPROF,JLEV))  
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSPDNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
               & -PSPDNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSPDNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ENDIF
        ENDIF
        IF (PXI > 0.0_JPRB) THEN
          IF( LDPC_NESC )THEN
            PSPDNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
          ELSE
            PSPDNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ENDIF
        ELSE
          PSPDNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
        ENDIF
        IF (KSPDLAG == 2.OR.KSPDLAG == 3) THEN
          IF (PXI > 0.0_JPRB) THEN
            IF (LDSETTLS) THEN
              PSPDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -ZXIGM*ZNLRES(KSTART:KPROF)  
              PSPDT1(KSTART:KPROF,JLEV)=ZY0(KSTART:KPROF)
            ELSE
              PSPDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -ZXIGM*ZNLRES(KSTART:KPROF)  
              PSPDT1(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              PSPDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -PESGM*ZNLRES(KSTART:KPROF)  
              PSPDT1(KSTART:KPROF,JLEV)=PESGP*ZY0(KSTART:KPROF)
            ELSE
              PSPDL9(KSTART:KPROF,JLEV)=PESGM*(ZYM(KSTART:KPROF)&
               & -ZNLRES(KSTART:KPROF))  
              PSPDT1(KSTART:KPROF,JLEV)=PESGP*ZYM(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF
    
      ELSE ! LDCORRECTOR

        IF (PXI > 0.0_JPRB) THEN
          PSPDT1(KSTART:KPROF,JLEV)= &
           & ZXIGP*ZNLRES(KSTART:KPROF)-PSPDT1(KSTART:KPROF,JLEV)  
        ELSE
          PSPDT1(KSTART:KPROF,JLEV)= &
           & PESGP*ZNLRES(KSTART:KPROF)-PSPDT1(KSTART:KPROF,JLEV)  
        ENDIF
  
      ENDIF

    ENDDO

  ELSE

    WRITE(NULOUT,*) "PREDICTOR/CORRECTOR SCHEME IS NOT CODED FOR 3TL SL SCHEME"
    CALL ABOR1("LATTEPC: P/C SCHEME USED IN 3TL CONTEXT")

  ENDIF

!       * rescaled "pseudo" vertical divergence.
!         code is currently valid only for LDADVF=.F.

  IF (LDTWOTL) THEN

    DO JLEV=1,KFLEV

      ZSI(KSTART:KPROF) =PBT*PLPD0(KSTART:KPROF,JLEV)
      ZMNL(KSTART:KPROF)=PMOY1SVD(KSTART:KPROF,JLEV)

      ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)
  
      IF( .NOT.LDCORRECTOR )THEN

        IF (KSTEP <= 0) THEN
          ZYM(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
          ZY0(KSTART:KPROF) =ZNLRES(KSTART:KPROF)
        ELSE
          IF (PXI > 0.0_JPRB) THEN
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -PSVDNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
               & -0.5_JPRB*PSVDNLT9(KSTART:KPROF,JLEV))  
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSVDNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
               & -PSVDNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSVDNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ENDIF
        ENDIF
        IF (PXI > 0.0_JPRB) THEN
          IF( LDPC_NESC )THEN
            PSVDNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
          ELSE
            PSVDNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ENDIF
        ELSE
          PSVDNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
        ENDIF
        IF (KSVDLAG == 2.OR.KSVDLAG == 3) THEN
          IF (PXI > 0.0_JPRB) THEN
            IF (LDSETTLS) THEN
              PSVDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -ZXIGM*ZNLRES(KSTART:KPROF)  
              PSVDT1(KSTART:KPROF,JLEV)=ZY0(KSTART:KPROF)
            ELSE
              PSVDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -ZXIGM*ZNLRES(KSTART:KPROF)  
              PSVDT1(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              PSVDL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
               & -PESGM*ZNLRES(KSTART:KPROF)  
              PSVDT1(KSTART:KPROF,JLEV)=PESGP*ZY0(KSTART:KPROF)
            ELSE
              PSVDL9(KSTART:KPROF,JLEV)=PESGM*(ZYM(KSTART:KPROF)&
               & -ZNLRES(KSTART:KPROF))  
              PSVDT1(KSTART:KPROF,JLEV)=PESGP*ZYM(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF
      
      ELSE ! LDCORRECTOR

        IF (PXI > 0.0_JPRB) THEN
          PSVDT1(KSTART:KPROF,JLEV)= &
           & ZXIGP*ZNLRES(KSTART:KPROF)-PSVDT1(KSTART:KPROF,JLEV)  
        ELSE
          PSVDT1(KSTART:KPROF,JLEV)= &
           & PESGP*ZNLRES(KSTART:KPROF)-PSVDT1(KSTART:KPROF,JLEV)  
        ENDIF
  
      ENDIF

    ENDDO

  ELSE

    WRITE(NULOUT,*) "PREDICTOR/CORRECTOR SCHEME IS NOT CODED FOR 3TL SL SCHEME"
    CALL ABOR1("LATTEPC: P/C SCHEME USED IN 3TL CONTEXT")

  ENDIF

ENDIF

!----------------------------------------------------------------------
! CONTINUITY EQUATION  
!---------------------------------------------------------------------
IF (LDTWOTL) THEN

  DO JROF=KSTART,KPROF
    ZSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
  ENDDO  

  IF (KVLAG ==2.OR.KVLAG == 3) THEN  

    DO JLEV=1,KFLEV
      ZMNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)
      ZNLRES(KSTART:KPROF) = ZMNL(KSTART:KPROF) + ZSI(KSTART:KPROF)

      IF( .NOT.LDCORRECTOR )THEN

        IF (KSTEP <= 0) THEN
          ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
          ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
        ELSE
          IF (PXI > 0.0_JPRB) THEN
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=2.0_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -PSPNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)+PXI*(1.5_JPRB*ZNLRES(KSTART:KPROF) &
               & -0.5_JPRB*PSPNLT9(KSTART:KPROF,JLEV))  
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSPNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              ZYM(KSTART:KPROF)=(1.0_JPRB+PESGM)*ZNLRES(KSTART:KPROF)&
               & -PSPNLT9(KSTART:KPROF,JLEV)  
              ZY0(KSTART:KPROF)=ZNLRES(KSTART:KPROF)
            ELSEIF(LDPC_NESC)THEN
              ZYM(KSTART:KPROF)=ZNLRES(KSTART:KPROF)          
            ELSE
              ZYM(KSTART:KPROF)=1.5_JPRB*ZNLRES(KSTART:KPROF)&
               & -0.5_JPRB*PSPNLT9(KSTART:KPROF,JLEV)  
            ENDIF
          ENDIF
        ENDIF
        IF (PXI > 0.0_JPRB) THEN
          IF( LDPC_NESC )THEN
            PSPNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
          ELSE
            PSPNLT9(KSTART:KPROF,JLEV)=(1.0_JPRB+PXI)*ZNLRES(KSTART:KPROF)
          ENDIF
          IF (LDSETTLS) THEN
            PCL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             & +PVDELB(JLEV)*ZY0(KSTART:KPROF)  
          ELSE
            PCL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -ZXIGM*ZNLRES(KSTART:KPROF)  
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             & +PVDELB(JLEV)*ZYM(KSTART:KPROF)  
          ENDIF
        ELSE
          PSPNLT9(KSTART:KPROF,JLEV)=ZNLRES(KSTART:KPROF)
          IF (LDSETTLS) THEN
            PCL9(KSTART:KPROF,JLEV)=ZYM(KSTART:KPROF)&
             & -PESGM*ZNLRES(KSTART:KPROF)  
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             & +PESGP*PVDELB(JLEV)*ZY0(KSTART:KPROF)  
          ELSE
            PCL9(KSTART:KPROF,JLEV)=PESGM*( ZYM(KSTART:KPROF)&
             & -ZNLRES(KSTART:KPROF) )  
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             & +PESGP*PVDELB(JLEV)*ZYM(KSTART:KPROF)  
          ENDIF
        ENDIF
      
      ELSE ! LDCORRECTOR 
              
        IF (PXI > 0.0_JPRB) THEN

          PSPT1(KSTART:KPROF)= &
           & ZXIGP*PVDELB(JLEV)*ZNLRES(KSTART:KPROF)-PSPT1(KSTART:KPROF)  

        ELSE

          PSPT1(KSTART:KPROF)= &
           & PESGP*PVDELB(JLEV)*ZNLRES(KSTART:KPROF)-PSPT1(KSTART:KPROF)  

        ENDIF

      ENDIF

    ENDDO

  ENDIF

ELSE

  WRITE(NULOUT,*) "PREDICTOR/CORRECTOR SCHEME IS NOT CODED FOR 3TL SL SCHEME"
  CALL ABOR1("LATTEPC: P/C SCHEME USED IN 3TL CONTEXT")

ENDIF

!---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LATTEPC',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEPC

