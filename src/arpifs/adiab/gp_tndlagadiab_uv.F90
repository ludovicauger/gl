!OCL  NOEVAL
SUBROUTINE GP_TNDLAGADIAB_UV(KST,KPROF,&
 & PVCASRS0F,PRDLR0,PSGRTL,PSGRTM,PRCORI,PRCORIC,PGNORDL,PGNORDM,&
 & PVCW0F,PWDLW0F,PGMV,PTNDU,PTNDV,PTNDASRU,PTNDASRV)

!**** *GP_TNDLAGADIAB_UV*   Compute adiabatic Lagrangian tendency of horizontal wind.

!     Purpose.
!     --------
!          Compute adiabatic Lagrangian tendency of horizontal wind, with the
!          following assumptions:
!          - explicit representation of Coriolis term.
!          - no curvature term.
!          - Rayleigh friction taken into account.
!          - pressure gradient term taken into account.

!**   Interface.
!     ----------
!        *CALL* *GP_TNDLAGADIAB_UV(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST       - first element of work.
!          KPROF     - depth of work.
!          PVCASRS0F - "a/rs" at full levels at t.
!          PRDLR0    - array containing "r/a", "a/r", "grad(r/a)" at t.
!          PSGRTL    - semi-reduced zonal component of the pressure force grad.
!          PSGRTM    - semi-reduced merid component of the pressure force grad.
!          PRCORI    - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC   - 2 Omega cos(theta).
!          PGNORDL   - zonal component ("Gnordl") of the unit vector
!                      directed towards the true North pole.
!          PGNORDM   - meridian component ("Gnordm") of the unit vector
!                      directed towards the true North pole.
!          PVCW0F    - pseudo-vertical velocity "W = Drs/Dt" at full lev at t.
!          PWDLW0F   - vertical velocity " w = Dr/Dt " at full levels at t.
!          PGMV      - GMV variables at t-dt and t.

!        OUTPUT:
!          PTNDU     - Tendency for U-wind.
!          PTNDV     - Tendency for V-wind.
!          PTNDASRU  - Tendency for (a/r)*U-wind (useful for deep-layer equations).
!          PTNDASRV  - Tendency for (a/r)*V-wind (useful for deep-layer equations).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none

!     Reference.
!     ----------
!             Arpege documentation about model equations.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP)
!         after some code present in LAVENT, CPEULDYN, LATTEX.
!        Original : SEPT 2010.

! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMCST   , ONLY : RA
USE YOMCT0   , ONLY : LVERCOR  ,LRFRIC
USE YOMDIM   , ONLY : NPROMA   ,NPROMVC  ,NPROMDLW ,NPROMDLR ,NFLEVG
USE YOMDYNA  , ONLY : LRWSDLW  ,LRWSDLR 
USE YOMDYN   , ONLY : RKRF
USE YOMGMV   , ONLY : NDIMGMV  ,YT0
USE PAR_RDLR , ONLY : JP_ASRF  ,JP_DIMR0

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(NPROMVC,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(NPROMDLR,0:NFLEVG,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(NPROMVC,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDLW0F(NPROMDLW,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDU(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRU(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRV(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::JROF, JLEV
REAL(KIND=JPRB) :: ZUSA
REAL(KIND=JPRB) :: ZKRF(NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

ZUSA=1.0_JPRB/RA

IF (LRFRIC) THEN
  ZKRF(1:NFLEVG)=RKRF(1:NFLEVG)
ELSE
  ZKRF(1:NFLEVG)=0._JPRB
ENDIF

! k.y.: some identical wind eqn RHS intermediate calculations are done also
!       in LAVENT, CPEULDYN, LATTEX, CPDYDDH: in the future it would be desirable
!       to use output of GP_TNDLAGADIAB_UV.

! Use the RHS of momentum equation.
IF (LVERCOR) THEN
  ! * Eqn of (a/rs)*wind with additional W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU(JROF,JLEV)=PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)&
       & -ZUSA*PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PVCASRS0F(JROF,JLEV)*PSGRTL(JROF,JLEV)-ZKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDV(JROF,JLEV)=-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)&
       & -ZUSA*PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PVCASRS0F(JROF,JLEV)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO
  ! b/ (rs/a) * D((a/rs)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)-ZUSA&
       & *PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)-ZUSA&
       & *PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)
    ENDDO
  ENDDO
  ! c/ D((a/rs)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDASRU(JROF,JLEV)*PVCASRS0F(JROF,JLEV)
      PTNDASRV(JROF,JLEV)=PTNDASRV(JROF,JLEV)*PVCASRS0F(JROF,JLEV)
    ENDDO
  ENDDO
ELSEIF (LRWSDLW.AND.(.NOT.LRWSDLR)) THEN
  ! * Eqn of wind with additional W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU(JROF,JLEV)=PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)&
       & -ZUSA*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PSGRTL(JROF,JLEV)-ZKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)
      PTNDV(JROF,JLEV)=-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)&
       & -ZUSA*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PSGRTM(JROF,JLEV)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)
    ENDDO
  ENDDO
ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
  ! * Eqn of (a/r)*wind with additional W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU(JROF,JLEV)= PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV) &
       & -ZUSA*PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTL(JROF,JLEV)-ZKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDV(JROF,JLEV)=-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV) &
       & -ZUSA*PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO
  ! b/ (r/a) * D((a/r)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)-ZUSA*&
       & PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)-ZUSA*&
       & PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)
    ENDDO
  ENDDO
  ! c/ D((a/r)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDASRU(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
      PTNDASRV(JROF,JLEV)=PTNDASRV(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
    ENDDO
  ENDDO
ELSEIF ((.NOT.LRWSDLW).AND.LRWSDLR) THEN
  ! * Eqn of (a/r)*wind, but without W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU(JROF,JLEV)=PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTL(JROF,JLEV)-ZKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDV(JROF,JLEV)=-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTM(JROF,JLEV)
    ENDDO
  ENDDO
  ! b/ D((a/r)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
    ENDDO
  ENDDO
ELSE
  ! * Eqn of wind without W-terms.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU(JROF,JLEV)=PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PSGRTL(JROF,JLEV)-ZKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)
      PTNDV(JROF,JLEV)=-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & -PSGRTM(JROF,JLEV)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV',1,ZHOOK_HANDLE)
END SUBROUTINE GP_TNDLAGADIAB_UV

