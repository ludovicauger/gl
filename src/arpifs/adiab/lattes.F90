SUBROUTINE LATTES(LDVERCOR,&
 & KPROMA,KPROMVC,KPROMDLR,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KVLAG,PDTS2,PBDT,PXI,&
 & PCMSLP0,PTSUR,PRD,&
 & KSTEP,LDTWOTL,&
 & LDSETTLS,&
 & PESGP,PESGM,&
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PRDLR0,&
 & PVDELB,POROG,POROGL,POROGM,&
 & PSDIV0,PSDIV9,PSDVBC,PRES0,&
 & PUT0,PVT0,PSPT0,PSPT0L,PSPT0M,PSPT9,&
 & PSPNLT9,PSPNLT9_SI,PCSPNLT9,PCSPNLT99,PCL9,PCL9_SI,PX9,&
 & PSPT1,PB2VCVWEI,PSPSI,PMOY1SP,&
 & CDLOCK)  

!**** *LATTES*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for bi-dimensional
!                 variables (continuity equation).

!     Purpose.
!     --------
!        * This subroutine computes the equation quantities to be
!          interpolated at each grid-point of the colocation grid.
!          The terms considered here are the explicit terms and
!          the explicit part of the semi-implicit scheme (terms
!          previously computed in LASSIE or LANHSI).
!          Equations considered here are equations for bi-dimensional
!          variables: continuity equation.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.
!        * Remark 3: for PC schemes:
!          - this routine is called for nsiter=0.
!          - this routine is called for the predictor of lpc_old.
!          - this routine is called for the predictor of lpc_full.
!          - this routine is called for the corrector of lpc_full.

!**   Interface.
!     ----------
!        *CALL* *LATTES(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KPROMDLR    - horizontal dim. for arrays used only if "lrwsdlr=T".
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          KVLAG       - type of SL discretisation for continuity equation.
!          PDTS2       - 0.5*"pdt", where "pdt" =
!                        time step for the first time-integration step of
!                        a leap-frog scheme or all time-integration steps of
!                        a two-time level scheme; 2*time step for the following
!                        time-integration steps of a leap-frog scheme.
!          PBDT        - zbt if semi-implicit scheme with unreduced
!                        divergence, zbt*(c**2/GM**2) if semi-implicit
!                        scheme with reduced divergence, where zbt
!                        is equal to PDTS2*BETADT (BETADT is in YOMDYN) or zero
!                        according to the value of CDCONF.
!          PXI         - coeff. for "alternative averaging" in 2TL scheme
!          PCMSLP0     - Coefficient for Tanguay/Ritchie modification.
!          PTSUR       - Standard surface temperature.
!          PRD         - Dry air constant.
!          KSTEP       - Number of the current time-step.
!          LDTWOTL     - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS    - .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PVCRSSA0F   - "rs/a" on layers at t.
!          PVCASRS0F   - "a/rs" on layers at t.
!          PVCASRS0H   - "a/rs" on interlayers at t.
!          PRDLR0      - array containing "r/a", "a/r", "grad(r/a)" at t.
!          PVDELB      - (Delta B) on layers (prehyd = A+B*prehyds).
!          POROG       - surface orography.
!          POROGL      - zonal component of "rssavnabla(surf orography)"
!          POROGM      - meridian component of "rssavnabla(surf orography)"
!          PSDIV0      - SI term at time t for continuity equation (Nu*D).
!          PSDIV9      - SI term at time t-dt for continuity equation (Nu*D).
!          PSDVBC      - vertical integral of divergence computed in "gpcty",
!                        including the "lrubc" and "delta m=1" contributions
!                        of (etadot d prehyd/d eta).
!          PRES0       - hydrostatic pressure on an interlayer at t.
!          PUT0        - U-component of the wind at t.
!          PVT0        - V-component of the wind at t.
!          PSPT0       - ln(prehyds) at t.
!          PSPT0L      - zonal component of "rssavnabla ln(prehyds)".
!          PSPT0M      - meridian component of "rssavnabla ln(prehyds)".
!          PSPT9       - ln(prehyds) at t-dt.

!        INPUT/OUTPUT:
!          PSPNLT9     - nonlinear term in continuity-eun at t-dt. (predictor)
!          PSPNLT9_SI  - nonlinear term in continuity-eun at t-dt. (predictor)
!                        SI part.
!          PCSPNLT9    - nonlinear term in continuity-eun at t     (corrector)
!          PCSPNLT99   - nonlinear term in continuity-eun at t+dt/2 (corrector)
!          PCL9        - 3D SL quantity to be interpolated at O
!                        for the continuity equation.
!          PCL9_SI     - cf. PCL9 for SI terms. 
!          PX9         - 2D SL quantity to be interpolated at O
!                        for the continuity equation.
!          PSPT1       - t+dt term and other final point terms
!                        for the continuity equation.
!          PB2VCVWEI   - weight for vertical integrals, at "t", on layers.

!        OUTPUT:
!          PSPSI       - Part of the t semi-implicit term evaluated at the
!                        final point in the continuity equation, match with
!                        the notation [ - beta (Delta t/2) "cursive B" ] of the
!                        documentation.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old parts 3.3 et 3.4 
!        of LACDYN. 
!        DO loops have been updated according to F90 norms.

! Modifications
! -------------
!   Original : AUGUST 1995.
!   Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!   Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!   Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!     arrays PESGP, PESGM, PESGA, PESAP, PESAM, PESAA become scalar.
!   C. Temperton 97-02-24: modified first timestep when XIDT>0
!   D. Dvorak    98-03-12: radiative upper boundary condition ("lrubc").
!   K. YESSAD (July 1998): cleaning
!    - rewriting of option "lrubc" in a manner more consistent with
!      the writing of option "ndpsfi=1".
!    - removal of option NODEC=2
!    - merge of VESLA and VESL into VESL
!    - clearer writing of options LSETTLS=T/F
!    - clearer writing of options XIDT>0/VESL>0
!    - add uncentering in the stable extrapolation (under LDSETTLS)
!      when VESL>0 to avoid instability in the momentum equation.
!    - PVIDT0 renamed into PDIVT0.
!    - rewrite code in a more vectorisable way.
!   Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!   C. Temperton 00-02-07: removed redundant use of PX0 when NVLAG=3
!   K. YESSAD (Nov 1999): cleaning
!    - PSDIV0 and PSDIV9 have now one dimension.
!    - replace "pevel" by "psdvbc" in "lattes" to avoid the re-computation
!      of a vertical integral of divergence already computed in "gpcty".
!    - recode SL3TL like SL2TL.
!   Modified 01-06-22 by K. YESSAD:
!    - relaxation of thin layer hypothesis.
!    - correct false or ambiguous comments.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   D.Salmond (15-10-01) FULLIMP mods
!   J.Vivoda (03-2002)
!    - rationalization, PC schemes for NH dynamics (LPC_XXXX keys)
!   12-Oct-2002 J. Masek   PC bugfix
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   23-Oct-2007 K. Yessad  Cleanings + (hidden) bugs corrections.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LPC_NESC ,LPC_FULL ,LPC_CHEAP
USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VRDETAH
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMDYN   , ONLY : LSLINLC1 ,NCURRENT_ITER
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PAR_RDLR , ONLY : JP_ASRF  ,JP_DIMR0

!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMDLR
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMSLP0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0H(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(KPROMDLR,0:KFLEV,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDELB(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDIV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDIV9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9_SI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9_SI(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2VCVWEI(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1SP(KPROMA,KFLEV) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZMOYSPNL(KPROMA),ZMOYSPNL_SI(KPROMA)
REAL(KIND=JPRB) :: ZSPNLT0(KPROMA),ZSPNLT0_SI(KPROMA)
REAL(KIND=JPRB) :: ZSPNLT0FE(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSPTB(KPROMA)
REAL(KIND=JPRB) :: ZSPT1(KPROMA,KFLEV+1)
REAL(KIND=JPRB) :: ZVWEI(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVWEIM(KPROMA)
REAL(KIND=JPRB) :: ZIN(KPROMA,KFLEV),ZOU(KPROMA,KFLEV+1)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZCMSLP, ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZXIDT0, ZXIDT9

LOGICAL :: LLXIDT, LLCT, LLCTC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verint.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTES',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTES') CALL ABOR1('LATTES: BAD NUMBER OF ARGUMENTS!')

!------------------------------------------------------------------------------

!############################################
! 1. AUXILIARITIES
!############################################

LLXIDT = PXI > 0.0_JPRB

LLCT = LPC_FULL .AND. NCURRENT_ITER > 0 ! corrector for LPC_FULL
LLCTC = LPC_CHEAP .AND. NCURRENT_ITER > 0

! basic checking for compatibility of coding

IF(KVLAG == 2.AND.LVERTFE) THEN
  CALL ABOR1(' LATTES: KVLAG=2 and LVERTFE are incompatible')
ENDIF
IF((KVLAG == 3.AND.LVERTFE).AND.LLXIDT) THEN
  CALL ABOR1 &
   & (' LATTES: LVERTFE not implemented for XIDT > 0.0_JPRB and KVLAG = 3')
ENDIF
IF( LPC_NESC.AND.LVERTFE.AND.LLXIDT )THEN
  CALL ABOR1 &
   & ('LATTES: LPC_NESC.AND.LVERTFE AND SECOND ORDER DECENTERING NOT CODED')
ENDIF

! factor for nonlinear residual at time 0 ( residual = A - ZXIDT0 B)

IF( LLXIDT.AND.KSTEP>0.AND..NOT.LPC_NESC )THEN
  ZXIDT0 = 1.0_JPRB+PXI
ELSE
  ZXIDT0 = 1.0_JPRB 
ENDIF

! factor for nonlinear residual at time 9 ( residual = A - ZXIDT9 B)

IF( LLXIDT )THEN
  ZXIDT9 = 1.0_JPRB+PXI
ELSE
  ZXIDT9 = 1.0_JPRB
ENDIF

IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!------------------------------------------------------------------------------

!############################################
! 2. NONLINEAR MODEL
!############################################

ZCMSLP=PCMSLP0/(PRD*PTSUR)
DO JROF=KSTART,KPROF
  ZSPTB(JROF)=PSDVBC(JROF,KFLEV)/PRES0(JROF,KFLEV)
ENDDO
IF (LDVERCOR) THEN
  ! * the vertical integral of divergence
  !   has to be multiplied by "a**2/rs[surf]**2"
  DO JROF=KSTART,KPROF
    ZSPTB(JROF)=ZSPTB(JROF)*PVCASRS0H(JROF,KFLEV)*PVCASRS0H(JROF,KFLEV)
  ENDDO
ENDIF

IF (LDVERCOR) THEN
! * [vertical weight]_l =
!   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  IF (LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVWEI(JROF,JLEV)=PVDELB(JLEV)*PVCRSSA0F(JROF,JLEV)*PVCRSSA0F(JROF,JLEV)
      ENDDO
    ENDDO
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZIN(JROF,JLEV)=ZVWEI(JROF,JLEV)*VRDETAH(JLEV)
      ENDDO
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZIN,ZOU,0)
    ZVWEIM(KSTART:KPROF)=ZOU(KSTART:KPROF,KFLEV+1)
  ELSE 
    DO JROF=KSTART,KPROF
      ZVWEIM(JROF)=0.0_JPRB
    ENDDO
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVWEI(JROF,JLEV)=PVDELB(JLEV)*PVCRSSA0F(JROF,JLEV)*PVCRSSA0F(JROF,JLEV)
        ZVWEIM(JROF)=ZVWEIM(JROF)+ZVWEI(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZVWEI(JROF,JLEV)=ZVWEI(JROF,JLEV)/ZVWEIM(JROF)
    ENDDO
  ENDDO
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PB2VCVWEI(JROF,JLEV)=PB2VCVWEI(JROF,JLEV)+ZVWEI(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZVWEI(JROF,JLEV)=PVDELB(JLEV)
    ENDDO
  ENDDO
ENDIF

! linear model at time t

DO JROF=KSTART,KPROF
  PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
  ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
ENDDO

! nonlinear model at time t

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PMOY1SP(JROF,JLEV)=PDTS2*&
     & (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))&
     & +PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
  ENDDO
  IF (LDVERCOR) THEN
    ! * multiply the semi-reduced derivatives by "a/rs".
    DO JROF=KSTART,KPROF
      PMOY1SP(JROF,JLEV)=PMOY1SP(JROF,JLEV)*PVCASRS0F(JROF,JLEV)
    ENDDO
  ENDIF
  IF (LRWSDLR) THEN
    ! * multiply the semi-reduced derivatives by "a/r".
    DO JROF=KSTART,KPROF
      PMOY1SP(JROF,JLEV)=PMOY1SP(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    PMOY1SP(JROF,JLEV)=PMOY1SP(JROF,JLEV)+ZSPTB(JROF)
  ENDDO
ENDDO

!*       *   Continuity equation.

IF (LDTWOTL) THEN

  IF(.NOT.LLCT)THEN
    !############################################
    ! Predictor for LPC_FULL
    ! or predictor for LPC_OLD
    ! or case nsiter=0.
    !############################################

    IF (LPC_CHEAP.AND.(.NOT.LPC_NESC)) THEN
      ! LPC_CHEAP=T is currently coded for LPC_NESC only
      !  (for LPC_NESC=F interpolated quantities are not the same ones
      !  at the predictor and corrector steps, and the LPC_CHEAP code
      !  currently assumes that they are identical).
      CALL ABOR1('LATTES: If LPC_CHEAP=T, LPC_NESC should be T')
    ENDIF

    !---------------------------------------------------------------
    ! 3D buffers 
    !---------------------------------------------------------------
    DO JLEV=1,KFLEV

      ! nonlinear residual time t
      IF (LSLINLC1) THEN
        DO JROF=KSTART,KPROF
          ZSPNLT0(JROF)=PMOY1SP(JROF,JLEV)
          ZSPNLT0_SI(JROF)=ZXIDT0*PSPSI(JROF)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          ZSPNLT0(JROF)=PMOY1SP(JROF,JLEV)+ZXIDT0*PSPSI(JROF)
        ENDDO
      ENDIF
            
      ! nonlinear residual at time t+dt/2
      IF( KSTEP <= 0 )THEN
        ZMOYSPNL(KSTART:KPROF)=ZSPNLT0(KSTART:KPROF)
        IF (LSLINLC1) ZMOYSPNL_SI(KSTART:KPROF)=ZSPNLT0_SI(KSTART:KPROF)
      ELSE
        IF( LDSETTLS )THEN
          IF (LLXIDT) THEN
            DO JROF=KSTART,KPROF
              ZMOYSPNL(JROF)=2.0_JPRB*ZSPNLT0(JROF)-PSPNLT9(JROF,JLEV)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              ZMOYSPNL(JROF)=(1.0_JPRB+PESGM)*ZSPNLT0(JROF)-PSPNLT9(JROF,JLEV)
            ENDDO
            IF (LSLINLC1) THEN
              DO JROF=KSTART,KPROF
                ZMOYSPNL_SI(JROF)= &
                 & (1.0_JPRB+PESGM)*ZSPNLT0_SI(JROF)-PSPNLT9_SI(JROF,JLEV)
              ENDDO
            ENDIF
          ENDIF
        ELSEIF( .NOT.LDSETTLS .AND. LPC_FULL .AND. LPC_NESC )THEN
          IF(LLXIDT)THEN
            DO JROF=KSTART,KPROF
              ZMOYSPNL(JROF)=ZSPNLT0(JROF)&
               & +PXI*( 1.5_JPRB*PSPSI(JROF)-0.5_JPRB*PSPNLT9(JROF,JLEV) )
            ENDDO
          ELSE
            ZMOYSPNL(KSTART:KPROF)=ZSPNLT0(KSTART:KPROF)
            IF (LSLINLC1) ZMOYSPNL_SI(KSTART:KPROF)=ZSPNLT0_SI(KSTART:KPROF)
          ENDIF
        ELSE
          DO JROF=KSTART,KPROF
            ZMOYSPNL(JROF)=1.5_JPRB*ZSPNLT0(JROF)-0.5_JPRB*PSPNLT9(JROF,JLEV)
          ENDDO
          IF (LSLINLC1) THEN
            DO JROF=KSTART,KPROF
              ZMOYSPNL_SI(JROF)= &
               & 1.5_JPRB*ZSPNLT0_SI(JROF)-0.5_JPRB*PSPNLT9_SI(JROF,JLEV)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
  
      IF( LPC_FULL )THEN
  
        ! save quantity for pseudo-second order decentering valid
        ! at time t+dt/2
        IF( LLXIDT )THEN
          IF( KSTEP <= 0 )THEN
            DO JROF=KSTART,KPROF
              PCSPNLT99(JROF,JLEV)=0.0_JPRB
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PCSPNLT99(JROF,JLEV)=PXI*(1.5_JPRB*PMOY1SP(JROF,JLEV)&
               & -0.5_JPRB*PCSPNLT9(JROF,JLEV))
            ENDDO
          ENDIF
        ENDIF
  
        ! save nonlinear model at time t
        DO JROF=KSTART,KPROF
          PCSPNLT9(JROF,JLEV)=PMOY1SP(JROF,JLEV)
        ENDDO
    
      ENDIF
  
      IF( LPC_FULL.AND.LPC_NESC )THEN

        ! save linear model t to be used as t-dt next time step
        IF( LLXIDT )THEN
          DO JROF=KSTART,KPROF
            PSPNLT9(JROF,JLEV)=PSPSI(JROF)
          ENDDO
        ENDIF
      ELSE

        ! save of nonlinear residual at time t
        ! to be used as nonlinear residual at time t-dt next time step
        IF (LSLINLC1) THEN
          PSPNLT9(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV)
          PSPNLT9_SI(KSTART:KPROF,JLEV)=ZXIDT9*PSPSI(KSTART:KPROF)
        ELSE
          DO JROF=KSTART,KPROF
            PSPNLT9(JROF,JLEV)=PMOY1SP(JROF,JLEV)+ZXIDT9*PSPSI(JROF)
          ENDDO
        ENDIF
      ENDIF
  

      ! buffers filling according chosen interpolations
      IF (KVLAG == 2) THEN
 
        IF (LLXIDT) THEN
          ! Valid for FD, VFE not coded.
          DO JROF=KSTART,KPROF
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+ZMOYSPNL(JROF)
            PSPT1(JROF)=PSPT1(JROF)+ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*ZMOYSPNL(JROF)
          ENDDO
          IF (LVERTFE) THEN
            DO JROF=KSTART,KPROF
              ZSPNLT0FE(JROF,JLEV)=ZMOYSPNL(JROF) &
               & *ZVWEI(JROF,JLEV)*VRDETAH(JLEV)*PESGP
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
            ENDDO
          ENDIF
        ENDIF
 
      ELSEIF (KVLAG == 3) THEN
 
        IF (LLXIDT) THEN
          ! Valid for FD, VFE not coded.
          IF (LDSETTLS) THEN
            DO JROF=KSTART,KPROF
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+ZMOYSPNL(JROF)-ZXIGM*PSPSI(JROF)
              PSPT1(JROF)=PSPT1(JROF)+ZVWEI(JROF,JLEV)*ZSPNLT0(JROF)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+ZMOYSPNL(JROF)-ZXIGM*PSPSI(JROF)
              PSPT1(JROF)=PSPT1(JROF)+ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
            ENDDO
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            IF (LSLINLC1) THEN
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+ZMOYSPNL(JROF)
                PCL9_SI(JROF,JLEV)= &
                 & PCL9_SI(JROF,JLEV)+ZMOYSPNL_SI(JROF)-PESGM*PSPSI(JROF)
              ENDDO
            ELSE
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+ZMOYSPNL(JROF)-PESGM*PSPSI(JROF)
              ENDDO
            ENDIF
            IF( LVERTFE )THEN
              DO JROF=KSTART,KPROF
                ZSPNLT0FE(JROF,JLEV)=&
                 & ZSPNLT0(JROF)*PESGP*ZVWEI(JROF,JLEV)*VRDETAH(JLEV)
              ENDDO
              IF (LSLINLC1) THEN
                DO JROF=KSTART,KPROF
                  PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZSPNLT0_SI(JROF)
                ENDDO
              ENDIF
            ELSE
              DO JROF=KSTART,KPROF
                PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZSPNLT0(JROF)
              ENDDO
            ENDIF
          ELSE
            IF (LSLINLC1) THEN
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*ZMOYSPNL(JROF)
                PCL9_SI(JROF,JLEV)=PCL9_SI(JROF,JLEV)&
                 & +PESGM*ZMOYSPNL_SI(JROF)-PESGM*PSPSI(JROF)
              ENDDO 
            ELSE
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)&
                 & +PESGM*ZMOYSPNL(JROF)-PESGM*PSPSI(JROF)
              ENDDO 
            ENDIF
            IF (LVERTFE) THEN
              DO JROF=KSTART,KPROF
                ZSPNLT0FE(JROF,JLEV)=ZMOYSPNL(JROF) &
                 & *ZVWEI(JROF,JLEV)*VRDETAH(JLEV)*PESGP
              ENDDO
              IF (LSLINLC1) THEN
                DO JROF=KSTART,KPROF
                  PSPT1(JROF)=PSPT1(JROF) &
                   & +PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL_SI(JROF)
                ENDDO
              ENDIF
            ELSE
              DO JROF=KSTART,KPROF
                PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
              ENDDO
            ENDIF
          ENDIF
        ENDIF

      ENDIF

    ENDDO

    !------------------------------------------------------------------------
    ! 3D additional actions
    !------------------------------------------------------------------------
    IF (LVERTFE) THEN
      IF( KVLAG == 3 .OR. KVLAG == 2 )THEN
        CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
        DO JROF=KSTART,KPROF
          PSPT1(JROF)=PSPT1(JROF)+ZSPT1(JROF,KFLEV+1)
        ENDDO
      ENDIF
    ENDIF

    !------------------------------------------------------------------------
    ! 2D buffers
    !------------------------------------------------------------------------
    IF( KVLAG == 2 )THEN

      IF (LLXIDT) THEN
        DO JROF=KSTART,KPROF
          PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)-ZXIGM*PSPSI(JROF)
          PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)-PESGM*PSPSI(JROF)
          PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
        ENDDO
      ENDIF

    ELSEIF( KVLAG == 3 )THEN
          
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
      ENDDO

    ENDIF

  ELSE
    !############################################
    ! Corrector for LPC_FULL
    !############################################
    !---------------------------------------------------------------
    ! 3D buffers 
    !---------------------------------------------------------------
    DO JLEV=1,KFLEV

      !
      ! nonlinear residual time t
      !
      IF (LSLINLC1) THEN
        ZMOYSPNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)
        ZMOYSPNL_SI(KSTART:KPROF)=PSPSI(KSTART:KPROF)
      ELSE
        DO JROF=KSTART,KPROF
          ZMOYSPNL(JROF)=PMOY1SP(JROF,JLEV)+PSPSI(JROF)
        ENDDO
      ENDIF

      IF (LLXIDT) THEN
        ! Valid for FD, VFE not coded.
        IF (.NOT.LLCTC) THEN
          DO JROF=KSTART,KPROF
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)&
             & +ZXIGM*PCSPNLT9(JROF,JLEV)-PCSPNLT99(JROF,JLEV)
          ENDDO
        ENDIF
        DO JROF=KSTART,KPROF
          PSPT1(JROF)=PSPT1(JROF)&
           & +ZVWEI(JROF,JLEV)*(ZXIGP*ZMOYSPNL(JROF)-PCSPNLT99(JROF,JLEV) )
        ENDDO
      ELSE
        IF (.NOT.LLCTC) THEN
          DO JROF=KSTART,KPROF
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*PCSPNLT9(JROF,JLEV)
          ENDDO
        ENDIF
        IF (LVERTFE) THEN
          DO JROF=KSTART,KPROF
            ZSPNLT0FE(JROF,JLEV)=ZMOYSPNL(JROF) &
             & *ZVWEI(JROF,JLEV)*VRDETAH(JLEV)*PESGP
          ENDDO
          IF (LSLINLC1) THEN
            DO JROF=KSTART,KPROF
              PSPT1(JROF)=PSPT1(JROF)+ZVWEI(JROF,JLEV)*ZMOYSPNL_SI(JROF)*PESGP
            ENDDO
          ENDIF
        ELSE
          DO JROF=KSTART,KPROF
            PSPT1(JROF)=PSPT1(JROF)+ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)*PESGP
          ENDDO
        ENDIF
      ENDIF

    ENDDO

    !------------------------------------------------------------------------
    ! 3D additional actions
    !------------------------------------------------------------------------
    IF (LVERTFE) THEN
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      DO JROF=KSTART,KPROF
        PSPT1(JROF)=PSPT1(JROF)+ZSPT1(JROF,KFLEV+1)
      ENDDO
    ENDIF

    !------------------------------------------------------------------------
    ! 2D buffers
    !------------------------------------------------------------------------
    IF (.NOT.LLCTC) THEN
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)
      ENDDO
    ENDIF
    DO JROF=KSTART,KPROF
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
    ENDDO

  ENDIF

  ! add preliminary quantity for LAPGHY physics

  IF( LLXIDT )THEN
    DO JROF=KSTART,KPROF
      PSPT1(JROF)=PSPT1(JROF)-ZXIGP*PSPSI(JROF)
      PSPSI(JROF)=ZXIGP*PSPSI(JROF)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PSPT1(JROF)=PSPT1(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO
  ENDIF

ELSE

  IF (KVLAG == 2) THEN

    ! About calculation of PSPT1: valid for FD, VFE not coded.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZMOYSPNL(JROF)=PMOY1SP(JROF,JLEV)+PSPSI(JROF)
        PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*ZMOYSPNL(JROF)
        PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
      ENDDO
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)&
       & -PESGM*PBDT(JROF)*PSDIV9(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ELSEIF (KVLAG == 3) THEN

    IF(LVERTFE) THEN
      DO JLEV=1,KFLEV
        IF (LSLINLC1) THEN
          DO JROF=KSTART,KPROF
            ZMOYSPNL(JROF)=PMOY1SP(JROF,JLEV)
            ZMOYSPNL_SI(JROF)=PSPSI(JROF)
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)&
             & +PESGM*ZMOYSPNL(JROF)-PESGM*PBDT(JROF)*PSDIV9(JROF)
            PCL9_SI(JROF,JLEV)=PCL9_SI(JROF,JLEV)+PESGM*ZMOYSPNL_SI(JROF)
            ZSPNLT0FE(JROF,JLEV)=PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
            PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL_SI(JROF)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            ZMOYSPNL(JROF)=PMOY1SP(JROF,JLEV)+PSPSI(JROF)
            PCL9(JROF,JLEV)=PCL9(JROF,JLEV)&
             & +PESGM*ZMOYSPNL(JROF)-PESGM*PBDT(JROF)*PSDIV9(JROF)
            ZSPNLT0FE(JROF,JLEV)=PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
          ENDDO
        ENDIF
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      DO JROF=KSTART,KPROF
        PSPT1(JROF)=PSPT1(JROF)+ZSPT1(JROF,KFLEV+1)
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZMOYSPNL(JROF)=PMOY1SP(JROF,JLEV)+PSPSI(JROF)
          PCL9(JROF,JLEV)=PCL9(JROF,JLEV)&
           & +PESGM*ZMOYSPNL(JROF)-PESGM*PBDT(JROF)*PSDIV9(JROF)
          PSPT1(JROF)=PSPT1(JROF)+PESGP*ZVWEI(JROF,JLEV)*ZMOYSPNL(JROF)
        ENDDO
      ENDDO
    ENDIF

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ENDIF

ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTES',1,ZHOOK_HANDLE)

END SUBROUTINE LATTES

