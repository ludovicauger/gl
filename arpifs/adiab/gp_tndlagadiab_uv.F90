!OCL  NOEVAL
SUBROUTINE GP_TNDLAGADIAB_UV(YDGMV,KST,KPROF,PRCORI,PRCORIC,PGNORDL,PGNORDM,&
 & PVCASRS0F,PRDLR0,PSGRTL,PSGRTM,&
 & PVCW0F,PWDLW0F,PGMV,PTNDU,PTNDV,PTNDU_NOC,PTNDV_NOC,PTNDASRU,PTNDASRV)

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
!          PRCORI    - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC   - 2 Omega cos(theta).
!          PGNORDL   - zonal component ("Gnordl") of the unit vector
!                      directed towards the true North pole.
!          PGNORDM   - meridian component ("Gnordm") of the unit vector
!                      directed towards the true North pole.
!          PVCASRS0F - "a/rs" at full levels at t.
!          PRDLR0    - array containing "r/a", "a/r", "grad(r/a)" at t.
!          PSGRTL    - semi-reduced zonal component of the pressure force grad.
!          PSGRTM    - semi-reduced merid component of the pressure force grad.
!          PVCW0F    - pseudo-vertical velocity "W = Drs/Dt" at full lev at t.
!          PWDLW0F   - vertical velocity " w = Dr/Dt " at full levels at t.
!          PGMV      - GMV variables at t-dt and t.

!        OUTPUT:
!          PTNDU     - Tendency for U-wind.
!          PTNDV     - Tendency for V-wind.
!          PTNDU_NOC - Tendency for U-wind without Coriolis term.
!          PTNDV_NOC - Tendency for V-wind without Coriolis term.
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
!  K. Yessad (Nov 2011): more flexible Rayleigh friction, and adaptations.
!  K. Yessad (July 2014): Move some variables.
!  O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RA
USE YOMCT0   , ONLY : LRPLANE
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LVERCOR, LRWSDLW, LRWSDLR, LCURVW, LRFRIC, LRFRICISOTR
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOEPHY   , ONLY : YREPHY
USE PAR_RDLR , ONLY : JP_ASRF, JP_DIMR0

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(YRDIM%NPROMVC,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(YRDIM%NPROMDLR,0:YRDIMV%NFLEVG,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(YRDIM%NPROMVC,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDLW0F(YRDIM%NPROMDLW,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDU(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDV(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDU_NOC(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDV_NOC(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRU(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRV(YRDIM%NPROMA,YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) ::JROF, JLEV
REAL(KIND=JPRB) :: ZUSA1,ZUSA2
REAL(KIND=JPRB) :: ZKRFU(YRDIMV%NFLEVG),ZKRFV(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTNDU_RF(YRDIM%NPROMA,YRDIMV%NFLEVG),ZTNDV_RF(YRDIM%NPROMA,YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NPROMDLR=>YRDIM%NPROMDLR, &
 & NPROMDLW=>YRDIM%NPROMDLW, NPROMVC=>YRDIM%NPROMVC, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & RKRF=>YRDYN%RKRF, &
 & LEGWWMS=>YREPHY%LEGWWMS, &
 & NSTTYP=>YRGEM%NSTTYP, &
 & NDIMGMV=>YDGMV%NDIMGMV, YT0=>YDGMV%YT0)

!     ------------------------------------------------------------------

IF (LCURVW) THEN
  ZUSA1=1.0_JPRB/RA
ELSE
  ZUSA1=0.0_JPRB
ENDIF
ZUSA2=1.0_JPRB/RA

! * tendency due to Rayleigh friction:
IF ((LRFRIC .AND. .NOT.LEGWWMS).AND.LRFRICISOTR) THEN
  ! isotropic Rayleigh friction:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZTNDU_RF(JROF,JLEV)=-RKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
      ZTNDV_RF(JROF,JLEV)=-RKRF(JLEV)*PGMV(JROF,JLEV,YT0%MV)
    ENDDO
  ENDDO
ELSEIF ((LRFRIC .AND. .NOT.LEGWWMS).AND..NOT.LRFRICISOTR) THEN
  ! non-isotropic Rayleigh friction:
  IF (.NOT.LRPLANE .AND. NSTTYP==1) THEN
    ! not tilted spherical geometry (gnordl=0, gnordm=1 everywhere):
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZTNDU_RF(JROF,JLEV)=-RKRF(JLEV)*PGMV(JROF,JLEV,YT0%MU)
        ZTNDV_RF(JROF,JLEV)=0._JPRB
      ENDDO
    ENDDO
  ELSE
    ! tilted spherical geometry or plane projection:
    ZKRFU(1:NFLEVG)=RKRF(1:NFLEVG)
    ZKRFV(1:NFLEVG)=0._JPRB
    ! what follows is also valid with any value of ZKRFV different from ZKRFU:
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZTNDU_RF(JROF,JLEV)= &
         & -(ZKRFU(JLEV)*PGNORDM(JROF)*PGNORDM(JROF)+ZKRFV(JLEV)*PGNORDL(JROF)*PGNORDL(JROF))*PGMV(JROF,JLEV,YT0%MU) &
         & + (ZKRFU(JLEV)-ZKRFV(JLEV))*PGNORDM(JROF)*PGNORDL(JROF)*PGMV(JROF,JLEV,YT0%MV)
        ZTNDV_RF(JROF,JLEV)= &
         & (ZKRFU(JLEV)-ZKRFV(JLEV))*PGNORDM(JROF)*PGNORDL(JROF)*PGMV(JROF,JLEV,YT0%MU) &
         & -(ZKRFU(JLEV)*PGNORDL(JROF)*PGNORDL(JROF)+ZKRFV(JLEV)*PGNORDM(JROF)*PGNORDM(JROF))*PGMV(JROF,JLEV,YT0%MV)
      ENDDO
    ENDDO
  ENDIF
ELSE
  ! no Rayleigh friction:
  ZTNDU_RF(KST:KPROF,1:NFLEVG)=0._JPRB
  ZTNDV_RF(KST:KPROF,1:NFLEVG)=0._JPRB
ENDIF

! * total tendency:
IF (LVERCOR) THEN
  ! * Eqn of (a/rs)*wind with additional W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU_NOC(JROF,JLEV)=-ZUSA1*PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PVCASRS0F(JROF,JLEV)*PSGRTL(JROF,JLEV)+ZTNDU_RF(JROF,JLEV)
      PTNDU(JROF,JLEV)=PTNDU_NOC(JROF,JLEV)+PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
      PTNDV_NOC(JROF,JLEV)=-ZUSA1*PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PVCASRS0F(JROF,JLEV)*PSGRTM(JROF,JLEV)+ZTNDV_RF(JROF,JLEV)
      PTNDV(JROF,JLEV)=PTNDV_NOC(JROF,JLEV)-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
    ENDDO
  ENDDO
  ! b/ (rs/a) * D((a/rs)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)-ZUSA2&
       & *PVCASRS0F(JROF,JLEV)*PVCW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)-ZUSA2&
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
      PTNDU_NOC(JROF,JLEV)=-ZUSA1*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PSGRTL(JROF,JLEV)+ZTNDU_RF(JROF,JLEV)
      PTNDU(JROF,JLEV)=PTNDU_NOC(JROF,JLEV)+PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)
      PTNDV_NOC(JROF,JLEV)=-ZUSA1*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PSGRTM(JROF,JLEV)+ZTNDV_RF(JROF,JLEV)
      PTNDV(JROF,JLEV)=PTNDV_NOC(JROF,JLEV)-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)
    ENDDO
  ENDDO
ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
  ! * Eqn of (a/r)*wind with additional W-terms. 
  ! a/ DV/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDU_NOC(JROF,JLEV)= &
       & -ZUSA1*PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTL(JROF,JLEV)+ZTNDU_RF(JROF,JLEV)
      PTNDU(JROF,JLEV)=PTNDU_NOC(JROF,JLEV)+PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
      PTNDV_NOC(JROF,JLEV)= &
       & -ZUSA1*PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MV)&
       & -PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTM(JROF,JLEV)+ZTNDV_RF(JROF,JLEV)
      PTNDV(JROF,JLEV)=PTNDV_NOC(JROF,JLEV)-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
    ENDDO
  ENDDO
  ! b/ (r/a) * D((a/r)*V)/Dt:
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)-ZUSA2*&
       & PRDLR0(JROF,JLEV,JP_ASRF)*PWDLW0F(JROF,JLEV)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)-ZUSA2*&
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
      PTNDU_NOC(JROF,JLEV)=-PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTL(JROF,JLEV)+ZTNDU_RF(JROF,JLEV)
      PTNDU(JROF,JLEV)=PTNDU_NOC(JROF,JLEV)+PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)
      PTNDV_NOC(JROF,JLEV)=-PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTM(JROF,JLEV)+ZTNDV_RF(JROF,JLEV)
      PTNDV(JROF,JLEV)=PTNDV_NOC(JROF,JLEV)-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)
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
      PTNDU_NOC(JROF,JLEV)=-PSGRTL(JROF,JLEV)+ZTNDU_RF(JROF,JLEV)
      PTNDU(JROF,JLEV)=PTNDU_NOC(JROF,JLEV)+PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MV)
      PTNDASRU(JROF,JLEV)=PTNDU(JROF,JLEV)
      PTNDV_NOC(JROF,JLEV)=-PSGRTM(JROF,JLEV)+ZTNDV_RF(JROF,JLEV)
      PTNDV(JROF,JLEV)=PTNDV_NOC(JROF,JLEV)-PRCORI(JROF)*PGMV(JROF,JLEV,YT0%MU)
      PTNDASRV(JROF,JLEV)=PTNDV(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV',1,ZHOOK_HANDLE)
END SUBROUTINE GP_TNDLAGADIAB_UV

