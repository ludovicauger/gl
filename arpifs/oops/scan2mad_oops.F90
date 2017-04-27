SUBROUTINE SCAN2MAD_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,LD_TST_GPGFL,PTRAJEC_OOPS)

!**** *SCAN2MAD_OOPS* - Grid-point space computations (adjoint)

!     Purpose. Computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MAD_OOPS(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud   *ECMWF*
!      Original : 91-04-01

!     Modifications.
!     --------------
!      O. Marsden June 2016 : same as SCAN2MAD with GOM removed, could be remerged
!                             with SCAN2MAD when that has been cleaned up
!    -------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LSPRT
USE YOMCT3             , ONLY : NSTEP
USE YOMDYNA            , ONLY : LGRADSP
USE YOMECTAB           , ONLY : YECVAR
USE YOMVRTL            , ONLY : LIDMODEL
USE YOMVRTLX           , ONLY : L801TL
USE TESTVAR_MIX        , ONLY : LTESTADJM
USE YOMLUN             , ONLY : NULOUT
USE YOMTRAJ_OOPS       , ONLY : MSTEPTRAJ_OOPS, TRAJ_TYPE_OOPS
USE TRAJECTORY_MOD_OOPS, ONLY: LTRAJGP_OOPS


!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       , INTENT(IN)    :: YDGEOMETRY  !! INOUT needed for GP_MODEL_AD
TYPE(FIELDS)         , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)           ,INTENT(INOUT) :: YDMODEL
CHARACTER(LEN=9)     , INTENT(IN)    :: CDCONF
LOGICAL              , INTENT(IN)    :: LD_TST_GPGFL
TYPE(TRAJ_TYPE_OOPS) , INTENT(IN)    :: PTRAJEC_OOPS
!    -------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IBL, ICEND, IEND,ICSTA,IOFF,JKGLO,IST, ISTEPR
INTEGER(KIND=JPIM) :: JGFL, JROF, JLEV

!REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VD(:,:,:) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "gp_model_ad_oops.intfb.h"
#include "reset_spert.intfb.h"
#include "lcnorggad.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MAD_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)

ASSOCIATE(NDIM0=>YGFL%NDIM0, NDIM5=>YGFL%NDIM5, NUMFLDS=>YGFL%NUMFLDS, &
 & YCOMP=>YGFL%YCOMP, YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LEPHYS=>YDEPHY%LEPHYS, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, GFLT1=>YDGFL%GFLT1, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, GMVT1=>YDGMV%GMVT1, GMVT1S=>YDGMV%GMVT1S, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, &
 & YT0=>YDGMV%YT0, YT1=>YDGMV%YT1, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART, GMV_DEPART=>YDGMV5%GMV_DEPART, &
 & YT5=>YDGMV5%YT5, &
 & NSTOP=>YDRIP%NSTOP, &
 & SD_VD=>YDSURF%SD_VD, YSD_VDD=>YDSURF%YSD_VDD)
!    -------------------------------------------------------------------

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (LD_TST_GPGFL) THEN
  CALL GSTATS(1044,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,JGFL)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LGP.AND.YCOMP(JGFL)%LT1) THEN
        IF (YCOMP(JGFL)%NCOUPLING==0) THEN
          GFLT1(:,:,YCOMP(JGFL)%MP1,IBL) = GFL(:,:,YCOMP(JGFL)%MP,IBL)
          GFL(:,:,YCOMP(JGFL)%MP,IBL)= 0._JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1044,1)
ENDIF

! Following loop moved from gp_model_ad
CALL GSTATS(1044,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL,JGFL)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
! IF( .NOT. LGRADSP ) THEN
!   GMV(:,:,1:YT0%NDIM,IBL)=0.0_JPRB
! ELSE
!   GMV(:,:,1:YT0%NDIM-2,IBL)=0.0_JPRB
!   IF (NSTEP == NSTOP-1) GMV(:,:,YT0%NDIM-1:YT0%NDIM,IBL)=0.0_JPRB
! ENDIF
  GMVS(:,1:YT0%NDIMS,IBL)=0.0_JPRB
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LT1) THEN
      IF (LTESTADJM .AND. YCOMP(JGFL)%LGP .AND. .NOT.LD_TST_GPGFL) THEN
        ! GR: in test of adjoint we start from a non-zero state so
        ! we must avoid zeroing if there was no swapping to GFLT1 before...      
        ! to be cleaned...
      ELSE
         GFL(:,:,YCOMP(JGFL)%MP,IBL) = 0.0_JPRB
      ENDIF
      IF(YCOMP(JGFL)%LCDERS) THEN
        GFL(:,:,YCOMP(JGFL)%MPL,IBL) = 0.0_JPRB
        GFL(:,:,YCOMP(JGFL)%MPM,IBL) = 0.0_JPRB
      ENDIF
    ENDIF
    IF (YCOMP(JGFL)%LDIAG .AND. YCOMP(JGFL)%NCOUPLING==0) THEN
      ! Initialise adjoint to zero for diagnostic fields
      GFL(:,:,YCOMP(JGFL)%MP,IBL)= 0._JPRB
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1044,1)

!    -------------------------------------------------------------------
!*    7. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN
  ICSTA=1
  CALL GSTATS(1045,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL LCNORGGAD(YDGEOMETRY,ICSTA,ICEND,&
     & YDGSGEOM(IBL)%GELAM,YDGSGEOM(IBL)%GELAT,YDGSGEOM(IBL)%GM,&
     & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL) ,GMV(:,:,YT0%MT,IBL),&
     & GFL(:,:,YQ%MP,IBL) ,GMVS(:,YT0%MSP,IBL),&
     & GMVT1(:,:,YT1%MU,IBL) ,GMVT1(:,:,YT1%MV,IBL) ,GMVT1(:,:,YT1%MT,IBL),&
     & GFLT1(:,:,YQ%MP1,IBL) ,GMVT1S(:,YT1%MSP,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1045,1)
ENDIF

!     ------------------------------------------------------------------
!*       6.    INITIALIZE ADJOINT SURFACE FIELDS
!     ------------------------------------------------------------------

IF (NSTEP == NSTOP .AND. LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,YDMODEL%YRML_DYN%YRDYN,NSTEP)

!     ------------------------------------------------------------------
!*       4.    COMPARISON WITH OBSERVATIONS
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (ADJOINT).
!     ------------------------------------------------------------------

CALL GSTATS(35,0)

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL_AD_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,PTRAJEC_OOPS)
ENDIF

CALL GSTATS(35,1)

IF ((CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') .AND. .NOT.LTESTADJM) THEN
  ! Cobsall uses the before-timestep version of all fields except those that
  ! are diagnostic from the model. For some fields the two time-levels are
  ! not kept separate, so they require special treatment. 
  !SD_VD = SD_VD + ZSD_VD
  !DEALLOCATE(ZSD_VD)
ENDIF

!    -------------------------------------------------------------------
!*       4.0 RESET ADJOINT SURFACE FIELDS 
!    -------------------------------------------------------------------

IF (NSTEP == 0 .AND. LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,YDMODEL%YRML_DYN%YRDYN,NSTEP)
!    -------------------------------------------------------------------
!*       3.    INITIAL GRIDPOINT COMPUTATIONS
!    -------------------------------------------------------------------

!*       3.3 SETTING SENSITIVITY TO Q TO ZERO WHEN Q IS VERY SMALL
!             (to avoid spurious sensitivities to Q)

IF (L801TL) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,IST,IEND)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        IF (YDGFL5%GFL5(JROF,JLEV,YQ%MP5,IBL) < 0.0001_JPRB) THEN
          GFL(JROF,JLEV,YQ%MP,IBL) = 0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       3.x IDENTITY MODEL
IF(CDCONF(3:3) /= '0')THEN
  IF (LIDMODEL .AND. CDCONF(6:6) == 'V') THEN
!$OMP WORKSHARE
    GMV(:,:,1:YT0%NDIM,:) = GMV_DEPART(:,:,1:YT0%NDIM,:)
    GMVS(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)
    GFL(:,:,1:NDIM0,:)    = GFL_DEPART(:,:,1:NDIM0,:)
!$OMP END WORKSHARE
  ENDIF
ENDIF

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2MAD_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2MAD_OOPS
