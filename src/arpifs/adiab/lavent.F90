!OCL  NOEVAL
SUBROUTINE LAVENT(&
 & KPROMA,KPROMVC,KPROMDLW,KPROMDLR,KD,KF,KFLEV,KFLSA,KFLEN,&
 & KSTEP,LDTWOTL,LD2TLFF1,LDSETTLST,LDELTRA,&
 & LDVERTFE,&
 & PUSA,&
 & PVCASRS0F,PRDLR0,&
 & PSGRTL,PSGRTM,PDTS2,PRCORI,PRCORIC,&
 & PGNORDL,PGNORDM,&
 & PVETAH,PRDELP,PEVEL,PVCW0F,PWDLW0F,&
 & PUT0,PVT0,PUT9,PVT9,&
 & PUL9,PVL9,&
 & PEDOTT9,PVCASRS9F,PRDLR_ASR9F,&
 & PURL0,PVRL0,PWRL0,PWRLA,PURL9,PVRL9,&
 & PURL,PVRL,PWRL,PEXTRA,&
 & CDLOCK)

!**** *LAVENT*   Semi-Lagrangian scheme.
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          This subroutine computes the wind components at t
!          at each grid-point of the colocation grid (Gauss
!          grid and poles at all levels). These quantities will
!          be used in routine LARMES to find the semi-Lagrangian
!          trajectory.
!          LVERCOR deep-layer eqns: "(a/rs)*wind" is used
!           instead of wind, and extrapolations are done on "(a/rs)*wind".
!          LRWSDLR deep-layer eqns: "(a/r)*wind" is used
!           instead of wind, and extrapolations are done on "(a/r)*wind".

!**   Interface.
!     ----------
!        *CALL* *LAVENT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA    - horizontal dimension.
!          KPROMVC   - horizontal dimension for arrays used only if "lvercor=T"
!          KPROMDLW  - horizontal dimension for arrays used only if "lrwsdlw=T"
!          KPROMDLR  - horizontal dimension for arrays used only if "lrwsdlr=T"
!          KD        - first element of work.
!          KF        - depth of work.
!          KFLEV     - number of model layers.
!          KFLSA     - lower number of layer for arrays with extra-layers.
!          KFLEN     - upper number of layer for arrays with extra-layers.
!          KSTEP     - Number of the current time-step.
!          LDTWOTL   - .T./.F.: Two-time level/Three-time level SL scheme.
!          LD2TLFF1  - .T./.F.: Refined treatement of (2*Omega Vec r) at
!                      the origin point when there is t-dt (or t in SL2TL)
!                      physics / Other cases.
!          LDSETTLST - .T./.F.: stable (spatio-temporal)/conventional (spatial)
!                      extrapolations for t+dt/2 quantities in the SL2TL scheme
!          LDELTRA   - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                      research in the 2TLSL scheme.
!          LDVERTFE  - if .T., finite elements for vertical discretisation.
!          PUSA      - "1/a".
!          PVCASRS0F - "a/rs" at full levels at t.
!          PRDLR0    - array containing "r/a", "a/r", "grad(r/a)" at t.
!          PSGRTL    - semi-reduced zonal component of the pressure force grad.
!          PSGRTM    - semi-reduced merid component of the pressure force grad.
!          PDTS2     - 0.5*(time step) for the first time-integration step of
!                      a leap-frog scheme or all time-integration steps of
!                      a two-time level scheme; time step for the following
!                      time-integration steps of a leap-frog scheme.
!          PRCORI    - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC   - 2 Omega cos(theta).
!          PGNORDL   - zonal component ("Gnordl") of the unit vector
!                      directed towards the true North pole.
!          PGNORDM   - meridian component ("Gnordm") of the unit vector
!                      directed towards the true North pole.
!          PVETAH    - hybrid vertical coordinate eta on half layers.
!          PRDELP    - "1/(pressure depth of layers)" at t.
!          PEVEL     - "etadot (d prehyd/d eta)" on interlayers at t.
!          PVCW0F    - pseudo-vertical velocity " W = Drs/Dt " at full levels at t.
!          PWDLW0F   - vertical velocity " w = Dr/Dt " at full levels at t.
!          PUT0      - U-component of the wind at t.
!          PVT0      - V-component of the wind at t.
!          PUT9      - U-component of the wind at t-dt.
!          PVT9      - V-component of the wind at t-dt.
!          PUL9      - contains the not lagged physics for U-wind eqn.
!          PVL9      - contains the not lagged physics for V-wind eqn.

!        INPUT/OUTPUT:
!          PEDOTT9   - etadot at t-dt.
!          PVCASRS9F - "a/rs" at full levels at t-dt.
!                      (IN for SL3TL, INOUT for SL2TL)
!          PRDLR_ASR9F - "a/r" at full levels at t-dt.
!                      (IN for SL3TL, INOUT for SL2TL)

!        OUTPUT:
!          PURL0     - (a/rs)*(U-component of the wind) used for the
!                      research of the medium and origin points.
!                      (to be interpolated)
!          PVRL0     - (a/rs)*(V-component of the wind) used for the
!                      research of the medium and origin points.
!                      (to be interpolated)
!          PWRL0     - "etadot" used for the
!                      research of the medium and origin points.
!                      (to be interpolated)
!          PWRLA     - As PWRL0 but for the arrival point
!          PURL9     - (a/rs)*(U-component of the wind) to be interpolated
!                      at the origin point (if LD2TLFF1=.T. only).
!          PVRL9     - (a/rs)*(V-component of the wind) to be interpolated
!                      at the origin point (if LD2TLFF1=.T. only).
!          PURL      - (a/rs)*(U-component of the wind) used for the
!                      research of the medium and origin points.
!                      (to be used at the arrival point)
!          PVRL      - (a/rs)*(V-component of the wind) used for the
!                      research of the medium and origin points.
!                      (to be used at the arrival point)
!          PWRL      - "etadot" used for the
!                      research of the medium and origin points.
!                      (to be used at the arrival point)
!          PEXTRA    -

!        INPUT-TEST:
!          CDLOCK    - contains the name of the current subroutine;
!                      is used to check the number of dummy arguments.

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old loops 3202 and
!        3212 of LACDYN.
!        DO loops have been updated according to F90 norms.

! Modifications
! -------------
!   Original : AUGUST 1995.
!   Clive Temperton 96-03-06 : time-filtering removed from 2TL scheme
!   Clive Temperton 98-03-04 : repair 3TL semi-Lagrangian scheme
!   K. YESSAD 98-05-06: new quantities PURL9 and PVRL9 if LD2TLFF1=.T..
!   I. GOSPODINOV and K. YESSAD 98-12-18: option LELTRA.
!   I. GOSPODINOV and K. YESSAD 99-06-07: physics in option LELTRA.
!   K. YESSAD 01-06-20:
!    - relaxation of thin layer hypothesis.
!    - correction of false comments.
!    - some cleanings, especially for better vectorization.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Mar-2002 J. Vivoda  PC schemes for NH dynamics (LPC_XXXX keys)
!   12-Oct-2002 J. Masek   PC bugfix
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hortal 01-Dec-2003 Extra-fields from the dynamics
!   M.Hortal 01-Dec-2003 Vertical trajectory smoothing
!   09-Jun-2004 J. Masek   NH cleaning (LDFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   15-Sep-2004 Y. Seity : Add LSQUALL case for AROME academic 2D squall line
!   26-Nov-2007 N. Wedi  : bug correction
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMCT0   , ONLY : LAROME   ,LPC_FULL ,LPC_NESCT,LPC_CHEAP,LVERCOR
USE YOMDYNA  , ONLY : LRWSDLW  ,LRWSDLR 
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMDPHY  , ONLY : NVEXTRDYN
USE YOMCVER  , ONLY : LSVTSM
USE YOMARAR  , ONLY : LSQUALL, VSQUALL
USE PAR_RDLR , ONLY : JP_ASRF  ,JP_DIMR0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMDLW
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMDLR
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
LOGICAL           ,INTENT(IN)    :: LDSETTLST
LOGICAL           ,INTENT(IN)    :: LDELTRA 
LOGICAL           ,INTENT(IN)    :: LDVERTFE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(KPROMVC,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(KPROMDLR,0:KFLEV,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(KPROMVC,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDLW0F(KPROMDLW,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVCASRS9F(KPROMVC,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDLR_ASR9F(KPROMDLR,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRLA(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL9(KPROMA,KFLSA:KFLEN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWRL(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(KPROMA,KFLEV,NVEXTRDYN)
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::JLON, JLEV
REAL(KIND=JPRB) :: ZWRL0(KPROMA,KFLEV)
LOGICAL :: LLCT, LLSETTLST, LLPC_NESCT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAVENT') CALL ABOR1('LAVENT: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

LLCT = (LPC_FULL .AND. NCURRENT_ITER > 0)

IF (LPC_CHEAP.AND.LPC_NESCT.AND.(NCURRENT_ITER==0)) THEN
  ! Not extrapolating scheme is replaced by SETTLS-extrapolating scheme.
  LLSETTLST=.TRUE.
  LLPC_NESCT=.FALSE.
ELSE
  LLSETTLST=LDSETTLST
  LLPC_NESCT=LPC_NESCT
ENDIF

!     * Computation of wind components necessary to find the SL trajectory.

IF (LDTWOTL.AND.LDELTRA) THEN

  ! k.y.: some identical wind eqn RHS intermediate calculations are done also
  !       in CPEULDYN, LATTEX, CPDYDDH: in the future it would be desirable to
  !       do them once, in a new routine GP_TNDLAGADIAB_UV, called by CPG_GP.

  DO JLEV=1,KFLEV
    IF(LDVERTFE) THEN
      ZWRL0(KD:KF,JLEV)=PEVEL(KD:KF,JLEV)&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ELSE
      ZWRL0(KD:KF,JLEV)=&
       & 0.5_JPRB*(PEVEL(KD:KF,JLEV)+PEVEL(KD:KF,JLEV-1))&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ENDIF
  ENDDO

  ! Use the RHS of momentum equation.
  IF (LVERCOR) THEN
    ! * Eqn of (a/rs)*wind with additional W-terms. 
    ! a/ DV/Dt:
    DO JLEV=1,KFLEV
      PURL0(KD:KF,JLEV)=PUT0(KD:KF,JLEV)-PDTS2*&
       & (-PRCORI(KD:KF)*PVT0(KD:KF,JLEV)&
       & +PGNORDM(KD:KF)*PRCORIC(KD:KF)*PVCW0F(KD:KF,JLEV)&
       & +PUSA*PVCASRS0F(KD:KF,JLEV)*PVCW0F(KD:KF,JLEV)*PUT0(KD:KF,JLEV)&
       & +PVCASRS0F(KD:KF,JLEV)*PSGRTL(KD:KF,JLEV))&
       & +PUL9(KD:KF,JLEV)*0.5_JPRB
      PVRL0(KD:KF,JLEV)=PVT0(KD:KF,JLEV)-PDTS2*&
       & (PRCORI(KD:KF)*PUT0(KD:KF,JLEV)&
       & -PGNORDL(KD:KF)*PRCORIC(KD:KF)*PVCW0F(KD:KF,JLEV)&
       & +PUSA*PVCASRS0F(KD:KF,JLEV)*PVCW0F(KD:KF,JLEV)*PVT0(KD:KF,JLEV)&
       & +PVCASRS0F(KD:KF,JLEV)*PSGRTM(KD:KF,JLEV))&
       & +PVL9(KD:KF,JLEV)*0.5_JPRB
    ENDDO
    ! b/ (rs/a) * D((a/rs)*V)/Dt:
    PURL0(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)-PDTS2*PUSA*&
     & PVCASRS0F(KD:KF,1:KFLEV)*PVCW0F(KD:KF,1:KFLEV)*PUT0(KD:KF,1:KFLEV)
    PVRL0(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)-PDTS2*PUSA*&
     & PVCASRS0F(KD:KF,1:KFLEV)*PVCW0F(KD:KF,1:KFLEV)*PVT0(KD:KF,1:KFLEV)
    ! c/ D((a/rs)*V)/Dt:
    PURL0(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
    PVRL0(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
  ELSEIF (LRWSDLW.AND.(.NOT.LRWSDLR)) THEN
    ! * Eqn of wind with additional W-terms. 
    ! a/ DV/Dt:
    DO JLEV=1,KFLEV
      PURL0(KD:KF,JLEV)=PUT0(KD:KF,JLEV)-PDTS2*&
       & (-PRCORI(KD:KF)*PVT0(KD:KF,JLEV)&
       & +PGNORDM(KD:KF)*PRCORIC(KD:KF)*PWDLW0F(KD:KF,JLEV)&
       & +PUSA*PWDLW0F(KD:KF,JLEV)*PUT0(KD:KF,JLEV)&
       & +PSGRTL(KD:KF,JLEV))&
       & +PUL9(KD:KF,JLEV)*0.5_JPRB
      PVRL0(KD:KF,JLEV)=PVT0(KD:KF,JLEV)-PDTS2*&
       & (PRCORI(KD:KF)*PUT0(KD:KF,JLEV)&
       & -PGNORDL(KD:KF)*PRCORIC(KD:KF)*PWDLW0F(KD:KF,JLEV)&
       & +PUSA*PWDLW0F(KD:KF,JLEV)*PVT0(KD:KF,JLEV)&
       & +PSGRTM(KD:KF,JLEV))&
       & +PVL9(KD:KF,JLEV)*0.5_JPRB
    ENDDO
  ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
    ! * Eqn of (a/r)*wind with additional W-terms. 
    ! a/ DV/Dt:
    DO JLEV=1,KFLEV
      PURL0(KD:KF,JLEV)=PUT0(KD:KF,JLEV)-PDTS2*&
       & (-PRCORI(KD:KF)*PVT0(KD:KF,JLEV)&
       & +PGNORDM(KD:KF)*PRCORIC(KD:KF)*PWDLW0F(KD:KF,JLEV)&
       & +PUSA*PRDLR0(KD:KF,JLEV,JP_ASRF)*PWDLW0F(KD:KF,JLEV)*PUT0(KD:KF,JLEV)&
       & +PRDLR0(KD:KF,JLEV,JP_ASRF)*PSGRTL(KD:KF,JLEV))&
       & +PUL9(KD:KF,JLEV)*0.5_JPRB 
      PVRL0(KD:KF,JLEV)=PVT0(KD:KF,JLEV)-PDTS2*&
       & (PRCORI(KD:KF)*PUT0(KD:KF,JLEV)&
       & -PGNORDL(KD:KF)*PRCORIC(KD:KF)*PWDLW0F(KD:KF,JLEV)&
       & +PUSA*PRDLR0(KD:KF,JLEV,JP_ASRF)*PWDLW0F(KD:KF,JLEV)*PVT0(KD:KF,JLEV)&
       & +PRDLR0(KD:KF,JLEV,JP_ASRF)*PSGRTM(KD:KF,JLEV))&
       & +PVL9(KD:KF,JLEV)*0.5_JPRB
    ENDDO
    ! b/ (r/a) * D((a/r)*V)/Dt:
    PURL0(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)-PDTS2*PUSA*&
     & PRDLR0(KD:KF,1:KFLEV,JP_ASRF)*PWDLW0F(KD:KF,1:KFLEV)*PUT0(KD:KF,1:KFLEV)
    PVRL0(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)-PDTS2*PUSA*&
     & PRDLR0(KD:KF,1:KFLEV,JP_ASRF)*PWDLW0F(KD:KF,1:KFLEV)*PVT0(KD:KF,1:KFLEV)
    ! c/ D((a/r)*V)/Dt:
    PURL0(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    PVRL0(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
  ELSEIF ((.NOT.LRWSDLW).AND.LRWSDLR) THEN
    ! * Eqn of (a/r)*wind, but without W-terms. 
    ! a/ DV/Dt:
    DO JLEV=1,KFLEV
      PURL0(KD:KF,JLEV)=PUT0(KD:KF,JLEV)-PDTS2*&
       & (-PRCORI(KD:KF)*PVT0(KD:KF,JLEV)&
       & +PRDLR0(KD:KF,JLEV,JP_ASRF)*PSGRTL(KD:KF,JLEV))&
       & +PUL9(KD:KF,JLEV)*0.5_JPRB 
      PVRL0(KD:KF,JLEV)=PVT0(KD:KF,JLEV)-PDTS2*&
       & (PRCORI(KD:KF)*PUT0(KD:KF,JLEV)&
       & +PRDLR0(KD:KF,JLEV,JP_ASRF)*PSGRTM(KD:KF,JLEV))&
       & +PVL9(KD:KF,JLEV)*0.5_JPRB
    ENDDO
    ! b/ D((a/r)*V)/Dt:
    PURL0(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    PVRL0(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
  ELSE
    ! * Eqn of wind without W-terms.
    DO JLEV=1,KFLEV
      PURL0(KD:KF,JLEV)=PUT0(KD:KF,JLEV)-PDTS2*&
       & (-PRCORI(KD:KF)*PVT0(KD:KF,JLEV)&
       & +PSGRTL(KD:KF,JLEV))+PUL9(KD:KF,JLEV)*0.5  
      PVRL0(KD:KF,JLEV)=PVT0(KD:KF,JLEV)-PDTS2*&
       & (PRCORI(KD:KF)*PUT0(KD:KF,JLEV)&
       & +PSGRTM(KD:KF,JLEV))+PVL9(KD:KF,JLEV)*0.5  
    ENDDO
  ENDIF

  PWRL0(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)
  IF(LSVTSM) PWRLA(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)
  PURL(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)
  PVRL(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)
  PWRL(KD:KF,1:KFLEV)=PWRL0(KD:KF,1:KFLEV)

  IF (LD2TLFF1) THEN
    PURL9(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
    PVRL9(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
    IF (LVERCOR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    ENDIF
  ENDIF

ELSEIF (LDTWOTL.AND.(.NOT.LDELTRA)) THEN

  DO JLEV=1,KFLEV
    IF(LDVERTFE) THEN
      ZWRL0(KD:KF,JLEV)=PEVEL(KD:KF,JLEV)&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ELSE
      ZWRL0(KD:KF,JLEV)=&
       & 0.5_JPRB*(PEVEL(KD:KF,JLEV)+PEVEL(KD:KF,JLEV-1))&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ENDIF
  ENDDO
  IF(LSVTSM) PWRLA(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)

  IF (.NOT.LLCT) THEN

    ! * Cases:
    !   NSITER=0
    !   Predictor step of LPC_OLD
    !   Predictor step of LPC_FULL

    IF ( KSTEP <= 0 .OR. LLPC_NESCT ) THEN

      ! * non-extrapolating scheme X(t+dt) = X(t) 
      IF (LVERCOR) THEN
        PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
      ELSEIF (LRWSDLR) THEN
        PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
        PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
      ELSE
        PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
      ENDIF
      PWRL0(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)
      PURL(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)
      PVRL(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)
      PWRL(KD:KF,1:KFLEV)=PWRL0(KD:KF,1:KFLEV)

    ELSEIF (LLSETTLST) THEN

      ! * SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
      IF (LVERCOR) THEN
        PURL0(KD:KF,1:KFLEV)=&
         & 2.0_JPRB*PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)&
         & -1.0_JPRB*PUT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=&
         & 2.0_JPRB*PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)&
         & -1.0_JPRB*PVT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
      ELSEIF (LRWSDLR) THEN
        PURL0(KD:KF,1:KFLEV)=&
         & 2.0_JPRB*PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)&
         & -1.0_JPRB*PUT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=&
         & 2.0_JPRB*PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)&
         & -1.0_JPRB*PVT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
      ELSE
        PURL0(KD:KF,1:KFLEV)=2.0_JPRB*PUT0(KD:KF,1:KFLEV)&
         & -1.0_JPRB*PUT9(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=2.0_JPRB*PVT0(KD:KF,1:KFLEV)&
         & -1.0_JPRB*PVT9(KD:KF,1:KFLEV)
      ENDIF
      PWRL0(KD:KF,1:KFLEV)=2.0_JPRB*ZWRL0(KD:KF,1:KFLEV)&
       & -1.0_JPRB*PEDOTT9(KD:KF,1:KFLEV)
      IF (LVERCOR) THEN
        PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
        PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
      ELSEIF (LRWSDLR) THEN
        PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
        PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
      ELSE
        PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
        PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
      ENDIF
      PWRL(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)

    ELSE

      ! * non-SETTLS-extrapolating schemes X(t+dt) = f( X(t),X(t-dt) )
      IF (LVERCOR) THEN
        PURL0(KD:KF,1:KFLEV)=&
         & 1.5_JPRB*PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)&
         & -0.5_JPRB*PUT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=&
         & 1.5_JPRB*PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)&
         & -0.5_JPRB*PVT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
      ELSEIF (LRWSDLR) THEN
        PURL0(KD:KF,1:KFLEV)=&
         & 1.5_JPRB*PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)&
         & -0.5_JPRB*PUT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=&
         & 1.5_JPRB*PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)&
         & -0.5_JPRB*PVT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
      ELSE
        PURL0(KD:KF,1:KFLEV)=1.5_JPRB*PUT0(KD:KF,1:KFLEV)&
         & -0.5_JPRB*PUT9(KD:KF,1:KFLEV)
        PVRL0(KD:KF,1:KFLEV)=1.5_JPRB*PVT0(KD:KF,1:KFLEV)&
         & -0.5_JPRB*PVT9(KD:KF,1:KFLEV)
      ENDIF
      PWRL0(KD:KF,1:KFLEV)=1.5_JPRB*ZWRL0(KD:KF,1:KFLEV)&
       & -0.5_JPRB*PEDOTT9(KD:KF,1:KFLEV)
      PURL(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)
      PVRL(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)
      PWRL(KD:KF,1:KFLEV)=PWRL0(KD:KF,1:KFLEV)

    ENDIF

    PEDOTT9(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)
    IF (LVERCOR) THEN
      PVCASRS9F(KD:KF,1:KFLEV)=PVCASRS0F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PRDLR_ASR9F(KD:KF,1:KFLEV)=PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    ENDIF

  ELSE 

    ! * Corrector step of LPC_FULL:

    IF (LVERCOR) THEN
      PURL0(KD:KF,1:KFLEV)=PUT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
      PVRL0(KD:KF,1:KFLEV)=PVT9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PURL0(KD:KF,1:KFLEV)=PUT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
      PVRL0(KD:KF,1:KFLEV)=PVT9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
    ELSE
      PURL0(KD:KF,1:KFLEV)=PUT9(KD:KF,1:KFLEV)
      PVRL0(KD:KF,1:KFLEV)=PVT9(KD:KF,1:KFLEV)
    ENDIF
    PWRL0(KD:KF,1:KFLEV)=PEDOTT9(KD:KF,1:KFLEV)
    IF (LVERCOR) THEN
      PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
      PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
      PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    ELSE
      PURL(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
      PVRL(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
    ENDIF
    PWRL(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)

  ENDIF

  IF (LD2TLFF1) THEN
    PURL9(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
    PVRL9(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
    IF (LVERCOR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    ENDIF
  ENDIF

ELSE

  ! SL3TL:

  DO JLEV=1,KFLEV
    IF(LDVERTFE) THEN
      ZWRL0(KD:KF,JLEV)=PEVEL(KD:KF,JLEV)&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ELSE
      ZWRL0(KD:KF,JLEV)=&
       & 0.5_JPRB*(PEVEL(KD:KF,JLEV)+PEVEL(KD:KF,JLEV-1))&
       & *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(KD:KF,JLEV)
    ENDIF
  ENDDO
  IF (LVERCOR) THEN
    PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
    PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PVCASRS0F(KD:KF,1:KFLEV)
  ELSEIF (LRWSDLR) THEN
    PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
    PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)*PRDLR0(KD:KF,1:KFLEV,JP_ASRF)
  ELSE
    PURL0(KD:KF,1:KFLEV)=PUT0(KD:KF,1:KFLEV)
    PVRL0(KD:KF,1:KFLEV)=PVT0(KD:KF,1:KFLEV)
  ENDIF
  PWRL0(KD:KF,1:KFLEV)=ZWRL0(KD:KF,1:KFLEV)
  PURL(KD:KF,1:KFLEV)=PURL0(KD:KF,1:KFLEV)
  PVRL(KD:KF,1:KFLEV)=PVRL0(KD:KF,1:KFLEV)
  PWRL(KD:KF,1:KFLEV)=PWRL0(KD:KF,1:KFLEV)

  IF (LD2TLFF1) THEN
    PURL9(KD:KF,1:KFLEV)=PUT9(KD:KF,1:KFLEV)
    PVRL9(KD:KF,1:KFLEV)=PVT9(KD:KF,1:KFLEV)
    IF (LVERCOR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PVCASRS9F(KD:KF,1:KFLEV)
    ELSEIF (LRWSDLR) THEN
      PURL9(KD:KF,1:KFLEV)=PURL9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
      PVRL9(KD:KF,1:KFLEV)=PVRL9(KD:KF,1:KFLEV)*PRDLR_ASR9F(KD:KF,1:KFLEV)
    ENDIF
  ENDIF

ENDIF

IF (LAROME) THEN
  IF (LSQUALL) THEN
    DO JLEV=1,KFLEV
      DO JLON=KD,KF
        PVRL0(JLON,JLEV)=PVRL0(JLON,JLEV)+VSQUALL
        PVRL(JLON,JLEV)=PVRL(JLON,JLEV)+VSQUALL
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVENT',1,ZHOOK_HANDLE)
END SUBROUTINE LAVENT

