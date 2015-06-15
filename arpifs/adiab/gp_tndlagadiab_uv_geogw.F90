!OCL  NOEVAL
SUBROUTINE GP_TNDLAGADIAB_UV_GEOGW(YDGMV,KST,KPROF,PRCORI,PGNORDL,PGNORDM,&
 & PSGRTL,PSGRTM,PGMV,PTNDU,PTNDV,PTNDU_NOC,PTNDV_NOC,PTNDASRU,PTNDASRV)

!**** *GP_TNDLAGADIAB_UV_GEOGW*   Compute adiabatic Lagrangian tendency of horizontal wind.
! Version of CPG_GPB_NHGEOGW without deep-layer effects for NH-GEOGW model.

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
!        *CALL* *GP_TNDLAGADIAB_UV_GEOGW(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST       - first element of work.
!          KPROF     - depth of work.
!          PRCORI    - Coriolis parameter "f = 2 Omega sin(theta)".
!          PGNORDL   - zonal component ("Gnordl") of the unit vector
!                      directed towards the true North pole.
!          PGNORDM   - meridian component ("Gnordm") of the unit vector
!                      directed towards the true North pole.
!          PSGRTL    - zonal component of the pressure force grad.
!          PSGRTM    - merid component of the pressure force grad.
!          PGMV      - GMV variables at t-dt and t.

!        OUTPUT:
!          PTNDU     - Tendency for U-wind.
!          PTNDV     - Tendency for V-wind.
!          PTNDU_NOC - Tendency for U-wind without Coriolis term.
!          PTNDV_NOC - Tendency for V-wind without Coriolis term.
!          PTNDASRU  - Tendency for (a/r)*U-wind.
!          PTNDASRV  - Tendency for (a/r)*V-wind.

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
USE YOMCT0   , ONLY : LRPLANE
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LRFRIC, LRFRICISOTR
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOEPHY   , ONLY : YREPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDU(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDV(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDU_NOC(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDV_NOC(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRU(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDASRV(YRDIM%NPROMA,YRDIMV%NFLEVG)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) ::JROF, JLEV
REAL(KIND=JPRB) :: ZKRFU(YRDIMV%NFLEVG),ZKRFV(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTNDU_RF(YRDIM%NPROMA,YRDIMV%NFLEVG),ZTNDV_RF(YRDIM%NPROMA,YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV_GEOGW',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & RKRF=>YRDYN%RKRF, &
 & LEGWWMS=>YREPHY%LEGWWMS, &
 & NSTTYP=>YRGEM%NSTTYP, &
 & NDIMGMV=>YDGMV%NDIMGMV, YT0=>YDGMV%YT0)
!     ------------------------------------------------------------------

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

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GP_TNDLAGADIAB_UV_GEOGW',1,ZHOOK_HANDLE)
END SUBROUTINE GP_TNDLAGADIAB_UV_GEOGW
