SUBROUTINE LATTES(LDNHSITER,CDCONF,LDFULLIMP,LDVERCOR &
                 &,KPROMA,KPROMVC,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KVLAG,PDTS2,PBDT,PXI,PBCOR_VERT &
                 &,PCMSLP0,PTSUR,PRD &
                 &,KSTEP,LDTWOTL &
                 &,LDSETTLS &
                 &,PESGP,PESGM &
                 &,PVCRSSA0F,PVCASRS0F,PVCASRS0H &
                 &,PVDELB,POROG,POROGL,POROGM &
                 &,PSDIV0,PSDIV9,PSDVBC,PRES0 &
                 &,PUT0,PVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
                 &,PSPNLT9,PCSPNLT9,PCSPNLT99,PCL9,PX9 &
                 &,PSPT1,PB2VCVWEI,PSPSI,PMOY1SP &
                 &,CDLOCK)

#ifdef DOC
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

!**   Interface.
!     ----------
!        *CALL* *LATTES(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - Configuration
!          LDFULLIMP   - predictor-corrector timestepping activated
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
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
!          PBCOR_VERT  - decentring parameter for predictor-corrector scheme.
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
!          PSPNLT9     - nonlinear term in continuity-equn at t-dt. (predictor)
!          PCSPNLT9    - nonlinear term in continuity-equn at t      (corrector)
!          PCSPNLT99   - nonlinear term in continuity-equn at t+dt/2 (corrector)
!          PCL9        - 3D SL quantity to be interpolated at O
!                        for the continuity equation.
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

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!        Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA, PESAP, PESAM, PESAA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        D. Dvorak    98-03-12: radiative upper boundary condition ("lrubc").
!        K. YESSAD (July 1998): cleaning
!         - rewriting of option "lrubc" in a manner more consistent with
!           the writing of option "ndpsfi=1".
!         - removal of option NODEC=2
!         - merge of VESLA and VESL into VESL
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - PVIDT0 renamed into PDIVT0.
!         - rewrite code in a more vectorisable way.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        C. Temperton 00-02-07: removed redundant use of PX0 when NVLAG=3
!        K. YESSAD (Nov 1999): cleaning
!         - PSDIV0 and PSDIV9 have now one dimension.
!         - replace "pevel" by "psdvbc" in "lattes" to avoid the re-computation
!           of a vertical integral of divergence already computed in "gpcty".
!         - recode SL3TL like SL2TL.
!        Modified 01-06-22 by K. YESSAD:
!         - relaxation of thin layer hypothesis.
!         - correct false or ambiguous comments.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        D.Salmond (15-10-01) FULLIMP mods
!        J.Vivoda (03-2002) - rationalization, PC schemes for NH dynamics (LPC_XXXX keys)
!        J. Masek (12-10-2002) - PC bugfix.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VRDETAH
USE YOMCT0   , ONLY : LPC_NESC, LPC_FULL, LPC_NOTR

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN) :: LDNHSITER
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) :: LDFULLIMP
LOGICAL,INTENT(IN) :: LDVERCOR
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMVC
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KVLAG
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PBCOR_VERT
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PRD
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PVCRSSA0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCASRS0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCASRS0H(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVDELB(KFLEV)
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV0(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV9(KPROMA)
REAL_B,INTENT(IN) ::  PSDVBC(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPT0(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PSPT9(KPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCSPNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCSPNLT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PB2VCVWEI(KPROMVC,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PSPSI(KPROMA)
REAL_B,INTENT(OUT) ::  PMOY1SP(KPROMA,KFLEV)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN)    :: CDLOCK

! * LOCAL REAL ARRAYS:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * PMOY1SP is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZSPNLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
!     * ZMOYSPNL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
REAL_B :: ZMOYSPNL(KPROMA)
REAL_B :: ZSPNLT0(KPROMA)
REAL_B :: ZSPNLT0FE(KPROMA,KFLEV)
REAL_B :: ZSPTB(KPROMA)
REAL_B :: ZSPT1(KPROMA,KFLEV+1)
REAL_B :: ZVWEI(KPROMA,KFLEV)
REAL_B :: ZVWEIM(KPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZBC1, ZBC2, ZCMSLP, ZXIGM, ZXIGP
REAL_B :: ZXIDT0, ZXIDT9

! * LOCAL LOGICAL SCALARS:
LOGICAL LLXIDT, LLCT

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTES') CALL ABOR1('LATTES: BAD NUMBER OF ARGUMENTS!')


!     ------------------------------------------------------------------

!############################################
! 1. AUXILIARITIES
!############################################

LLXIDT = PXI > _ZERO_

LLCT = (LDFULLIMP.AND.CDCONF.EQ.'T').OR.(LPC_FULL.AND.CDCONF.EQ.'S')

IF(LDFULLIMP)THEN
  ZBC1=2.-2.*PBCOR_VERT
  ZBC2=2.-ZBC1
ENDIF

!
! basic checking for compatibility of coding
!
IF(KVLAG == 2.AND.LVERTFE) THEN
   CALL ABOR1(' LATTES: KVLAG=2 and LVERTFE are incompatible')
ENDIF
IF((KVLAG == 3.AND.LVERTFE).AND.LDVERCOR) THEN
  CALL ABOR1(' LATTES: LVERTFE not implemented for LDVERCOR and KVLAG = 3')
ENDIF
IF((KVLAG == 3.AND.LVERTFE).AND..NOT.LDSETTLS) THEN
  CALL ABOR1(' LATTES: LVERTFE not implemented for .NOT.LSETTLS and KVLAG = 3')
ENDIF
IF((KVLAG == 3.AND.LVERTFE).AND.LLXIDT) THEN
  CALL ABOR1(' LATTES: LVERTFE not implemented for XIDT > _ZERO_ and KVLAG = 3')
ENDIF
IF( LPC_NESC.AND.LVERTFE.AND.LLXIDT )THEN
  CALL ABOR1('LATTES: LPC_NESC.AND.LVERTFE AND SECOND ORDER DECENTERING NOT CODED')
ENDIF

!
! factor for nonlinear residual at time 0 ( residual = A - ZXIDT0 B)
!
IF( LLXIDT.AND.KSTEP>0.AND..NOT.LPC_NESC )THEN
  ZXIDT0 = _ONE_+PXI
ELSE
  ZXIDT0 = _ONE_ 
ENDIF

!
! factor for nonlinear residual at time 9 ( residual = A - ZXIDT9 B)
!
IF( LLXIDT )THEN
  ZXIDT9 = _ONE_+PXI
ELSE
  ZXIDT9 = _ONE_
ENDIF

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!############################################
! 2. NONLINEAR MODEL
!############################################

ZCMSLP=PCMSLP0/(PRD*PTSUR)
ZSPTB(KSTART:KPROF)=PSDVBC(KSTART:KPROF,KFLEV)/PRES0(KSTART:KPROF,KFLEV)
IF (LDVERCOR) THEN
! * the vert integral of divergence has to be multiplied by "a**2/rs[surf]**2".
  ZSPTB(KSTART:KPROF)=ZSPTB(KSTART:KPROF)* &
   & PVCASRS0H(KSTART:KPROF,KFLEV)*PVCASRS0H(KSTART:KPROF,KFLEV)
ENDIF

IF (LDVERCOR) THEN
! * [vertical weight]_l =
!   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  ZVWEIM(KSTART:KPROF)=_ZERO_
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=PVDELB(JLEV) &
     & *PVCRSSA0F(KSTART:KPROF,JLEV)*PVCRSSA0F(KSTART:KPROF,JLEV)
    ZVWEIM(KSTART:KPROF)=ZVWEIM(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)
  ENDDO
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=ZVWEI(KSTART:KPROF,JLEV)/ZVWEIM(KSTART:KPROF)
  ENDDO
  PB2VCVWEI(KSTART:KPROF,1:KFLEV)=PB2VCVWEI(KSTART:KPROF,1:KFLEV) &
   & +ZVWEI(KSTART:KPROF,1:KFLEV)
ELSE
! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=PVDELB(JLEV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

! 
! linear model at time t
!
DO JROF=KSTART,KPROF
  PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
  ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
ENDDO

!
! nonlinear model at time t
!
DO JLEV=1,KFLEV
  IF( LVERTFE )THEN
      PMOY1SP(KSTART:KPROF,JLEV)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
  ELSE
      PMOY1SP(KSTART:KPROF,JLEV)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
      IF (LDVERCOR) THEN
!         * multiply the semi-reduced derivatives by "a/rs".
        PMOY1SP(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV) &
         &*PVCASRS0F(KSTART:KPROF,JLEV)
      ENDIF
      PMOY1SP(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV) &
       &+ZSPTB(KSTART:KPROF)
  ENDIF
ENDDO

IF( .NOT.(LDNHSITER.AND.LPC_NOTR ))THEN

!*       *   Continuity equation.

IF (LDTWOTL) THEN

  IF(.NOT.(LLCT.AND.LPC_FULL))THEN
  !############################################
  ! PREDICTOR
  !############################################
          !---------------------------------------------------------------
          ! 3D buffers 
          !---------------------------------------------------------------
          DO JLEV=1,KFLEV

            IF(KVLAG.NE.4)THEN
              !
              ! nonlinear residual time t
              !
              ZSPNLT0(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)+ZXIDT0*PSPSI(KSTART:KPROF)
            
              ! 
              ! nonlinear residual at time t+dt/2
              !
              IF( KSTEP <= 0 )THEN
                ZMOYSPNL(KSTART:KPROF)=ZSPNLT0(KSTART:KPROF)
              ELSE
                IF( LDSETTLS )THEN
                  IF (LLXIDT) THEN
                    ZMOYSPNL(KSTART:KPROF)=_TWO_*&
                     &ZSPNLT0(KSTART:KPROF)&
                     &-PSPNLT9(KSTART:KPROF,JLEV)
                  ELSE
                    ZMOYSPNL(KSTART:KPROF)=(_ONE_+PESGM)*&
                     &ZSPNLT0(KSTART:KPROF)&
                     &-PSPNLT9(KSTART:KPROF,JLEV)
                  ENDIF
                ELSEIF( LPC_NESC )THEN
                  IF(LLXIDT)THEN
                    ZMOYSPNL(KSTART:KPROF)=ZSPNLT0(KSTART:KPROF)&
                     &+PXI*( 1.5_JPRB*PSPSI(KSTART:KPROF) &
                     &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV) )
                  ELSE
                    ZMOYSPNL(KSTART:KPROF)=ZSPNLT0(KSTART:KPROF)
                  ENDIF
                ELSE
                  ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
                   &ZSPNLT0(KSTART:KPROF)&
                   &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ENDIF
  
              IF( LPC_FULL )THEN
  
                ! 
                ! save quantity for pseudo-second order decentering valid at time t+dt/2
                !
                IF( LLXIDT )THEN
                  IF( KSTEP <= 0 )THEN
                    PCSPNLT99(KSTART:KPROF,JLEV)=_ZERO_
                  ELSE
                    PCSPNLT99(KSTART:KPROF,JLEV)=PXI*(1.5_JPRB*PMOY1SP(KSTART:KPROF,JLEV)&
                     &-_HALF_*PCSPNLT9(KSTART:KPROF,JLEV))
                  ENDIF
                ENDIF
  
                !
                ! save nonlinear model at time t 
                !
                PCSPNLT9(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV)
    
              ENDIF
  
              IF( LPC_NESC )THEN
                !
                ! save linear model t to be used as t-dt next time step
                !
                IF( LLXIDT )THEN
                  PSPNLT9(KSTART:KPROF,JLEV)=PSPSI(KSTART:KPROF)
                ENDIF
              ELSE
                !
                ! save of nonlinear residual at time t
                ! to be used as nonlinear residual at time t-dt next time step
                !
                PSPNLT9(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV)+ZXIDT9*PSPSI(KSTART:KPROF)
              ENDIF
  
            ENDIF


            !
            ! buffers filling according chosen interpolations
            !
            IF (KVLAG == 2) THEN
 
               IF (LLXIDT) THEN
                 PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                  &+ZMOYSPNL(KSTART:KPROF)
                 PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                  &+ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
               ELSE
                 IF( LPC_NESC )THEN
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+PESGM*ZMOYSPNL(KSTART:KPROF)
                   IF (LVERTFE) THEN
             !       * valid for ldvercor=false only.
                     ZSPNLT0FE(KSTART:KPROF,JLEV)=ZMOYSPNL(KSTART:KPROF) &
                      &*PVDELB(JLEV)*VRDETAH(JLEV)*PESGP
                   ELSE
                     PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                      &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
                   ENDIF
                 ELSE
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+PESGM*ZMOYSPNL(KSTART:KPROF)
                   PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                    &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
                 ENDIF
               ENDIF
 
             ELSEIF (KVLAG == 3) THEN
 
               IF (LLXIDT) THEN
                 IF (LDSETTLS) THEN
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+ZMOYSPNL(KSTART:KPROF)&
                    &-ZXIGM*PSPSI(KSTART:KPROF)
                   PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                    &+ZVWEI(KSTART:KPROF,JLEV)*ZSPNLT0(KSTART:KPROF)
                 ELSE
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+ZMOYSPNL(KSTART:KPROF)&
                    &-ZXIGM*PSPSI(KSTART:KPROF)
                   PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                    &+ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
                 ENDIF
               ELSE
                 IF (LDSETTLS) THEN
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+ZMOYSPNL(KSTART:KPROF)&
                    &-PESGM*PSPSI(KSTART:KPROF)
                   IF( LVERTFE )THEN
                     ZSPNLT0FE(KSTART:KPROF,JLEV)=&
                      &ZSPNLT0(KSTART:KPROF)*PESGP*PVDELB(JLEV)*VRDETAH(JLEV)
                   ELSE
                     PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                      &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZSPNLT0(KSTART:KPROF)
                   ENDIF
                 ELSEIF( LPC_NESC )THEN
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+PESGM*ZMOYSPNL(KSTART:KPROF)&
                    &-PESGM*PSPSI(KSTART:KPROF)
                   IF (LVERTFE) THEN
             !       * valid for ldvercor=false only.
                     ZSPNLT0FE(KSTART:KPROF,JLEV)=ZMOYSPNL(KSTART:KPROF) &
                      &*PVDELB(JLEV)*VRDETAH(JLEV)*PESGP
                   ELSE
                     PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                      &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
                   ENDIF
                 ELSE
                   PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                    &+PESGM*ZMOYSPNL(KSTART:KPROF)&
                    &-PESGM*PSPSI(KSTART:KPROF)
                   PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                    &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
                 ENDIF
               ENDIF

             ELSEIF (KVLAG == 4) THEN

               IF(.NOT.LLCT) THEN
                 PSPNLT9(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV)
                 PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
                  &+ ZBC1*PMOY1SP(KSTART:KPROF,JLEV)
               ELSE
                 PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV) &
                  &+ ZBC1*PSPNLT9(KSTART:KPROF,JLEV)
               ENDIF
               IF (LVERTFE) THEN
         !       * valid for ldvercor=false only.
                 ZSPNLT0FE(KSTART:KPROF,JLEV)=PMOY1SP(KSTART:KPROF,JLEV) &
                  &*PVDELB(JLEV)*VRDETAH(JLEV)
               ELSE
                 PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                  &+ZVWEI(KSTART:KPROF,JLEV)*PMOY1SP(KSTART:KPROF,JLEV)*ZBC2
               ENDIF

             ENDIF

          ENDDO

          !------------------------------------------------------------------------
          ! 3D additional actions
          !------------------------------------------------------------------------
          IF (LVERTFE) THEN 
            IF( KVLAG == 3 .OR. KVLAG == 2 )THEN
                CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPT1(KSTART:KPROF,KFLEV+1)
            ELSEIF( KVLAG == 4 )THEN
                CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                 &+ZSPT1(KSTART:KPROF,KFLEV+1)*ZBC2
            ENDIF
          ENDIF

          !------------------------------------------------------------------------
          ! 2D buffers
          !------------------------------------------------------------------------
          IF( KVLAG == 2 )THEN

            IF (LLXIDT) THEN
              DO JROF=KSTART,KPROF
                PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
                 &-ZXIGM*PSPSI(JROF)
                PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
              ENDDO
            ELSE
              DO JROF=KSTART,KPROF
                PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
                 &-PESGM*PSPSI(JROF)
                PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
              ENDDO
            ENDIF

          ELSEIF( KVLAG == 3 )THEN
          
            IF (LLXIDT) THEN
              DO JROF=KSTART,KPROF
                PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)
                PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
              ENDDO
            ELSE
              DO JROF=KSTART,KPROF
                PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)
                PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
              ENDDO
            ENDIF

          ELSEIF( KVLAG == 4 )THEN

            DO JROF=KSTART,KPROF
              IF(.NOT.LLCT) THEN
                PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)+PX9(JROF)
              ELSE
                PX9(JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)+PX9(JROF)
              ENDIF
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            ENDDO
       
          ENDIF

  ELSE
  !############################################
  ! CORRECTOR
  !############################################
          !---------------------------------------------------------------
          ! 3D buffers 
          !---------------------------------------------------------------
          DO JLEV=1,KFLEV

            !
            ! nonlinear residual time t
            !
            ZMOYSPNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)+PSPSI(KSTART:KPROF)

            IF (LLXIDT) THEN
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
               &+ZXIGM*PCSPNLT9(KSTART:KPROF,JLEV)&
               &-PCSPNLT99(KSTART:KPROF,JLEV)
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
               &+ZVWEI(KSTART:KPROF,JLEV)*(&
               & ZXIGP*ZMOYSPNL(KSTART:KPROF)&
               &-PCSPNLT99(KSTART:KPROF,JLEV) )
            ELSE
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
               &+ PESGM*PCSPNLT9(KSTART:KPROF,JLEV)
              IF (LVERTFE) THEN
        !       * valid for ldvercor=false only.
                ZSPNLT0FE(KSTART:KPROF,JLEV)=ZMOYSPNL(KSTART:KPROF) &
                 &*PVDELB(JLEV)*VRDETAH(JLEV)*PESGP
              ELSE
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
                 &+ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)*PESGP
              ENDIF
            ENDIF

          ENDDO

          !------------------------------------------------------------------------
          ! 3D additional actions
          !------------------------------------------------------------------------
          IF (LVERTFE) THEN 
              CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPT1(KSTART:KPROF,KFLEV+1)
          ENDIF

          !------------------------------------------------------------------------
          ! 2D buffers
          !------------------------------------------------------------------------
          DO JROF=KSTART,KPROF
            PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
          ENDDO

  ENDIF

  !
  ! add preliminary quantity for LAPGHY physics
  !
  ! JV IF(.NOT.(LPC_FULL.OR.LDFULLIMP))THEN
  IF(.NOT.LDFULLIMP)THEN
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
  ENDIF

ELSE

  IF (KVLAG == 2) THEN

    DO JLEV=1,KFLEV
      ZMOYSPNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)+PSPSI(KSTART:KPROF)
      PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYSPNL(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)&
       &-PESGM*PBDT(JROF)*PSDIV9(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ELSEIF (KVLAG == 3) THEN

    IF(LVERTFE) THEN
      DO JLEV=1,KFLEV
        ZMOYSPNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)+PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYSPNL(KSTART:KPROF)&
         &-PESGM*PBDT(KSTART:KPROF)*PSDIV9(KSTART:KPROF)
        ZSPNLT0FE(KSTART:KPROF,JLEV)=PESGP*PVDELB(JLEV)*&
         &ZMOYSPNL(KSTART:KPROF)
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPT1(KSTART:KPROF,KFLEV+1)
    ELSE
      DO JLEV=1,KFLEV
        ZMOYSPNL(KSTART:KPROF)=PMOY1SP(KSTART:KPROF,JLEV)+PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYSPNL(KSTART:KPROF)&
         &-PESGM*PBDT(KSTART:KPROF)*PSDIV9(KSTART:KPROF)
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
         &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
      ENDDO
    ENDIF

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ENDIF

ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTES

