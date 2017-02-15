SUBROUTINE SCAN2MTL_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF,LD_TST_GPGFL,LD_DFISTEP,PTRAJEC_oops)

!**** *SCAN2MTL* - Interface to computations in grid-point space

!     Purpose. Interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MTL(....)

!        Explicit arguments :
!        --------------------  
!        CDCONF       : configuration of work (see doc.)
!        LD_TST_GPGFL : if T, do timestepping on grid-point GFL.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud   *ECMWF*
!      Original 91-04-01 Mats Hamrud

!     Modifications.
!     --------------
!      O. Marsden June 2016 : same as SCAN2MTL with GOM removed, could be remerged
!                             with SCAN2MTL when that has been cleaned up
!    -------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE SURFACE_FIELDS_MIX , ONLY : GPOPER
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LSPRT, LELAM, LECMWF
USE YOMRIP             , ONLY : YRRIP
USE YOMCT3             , ONLY : NSTEP
USE YOMVAR             , ONLY : NSIM4D, NSIM4DL,LDIAG_LCT
USE YOMVRTL            , ONLY : LIDMODEL
USE YOMLCZ             , ONLY : LFORCEWR, GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP
USE YOM_YGFL           , ONLY : YGFL
USE YOEPHY             , ONLY : YREPHY
USE YOMECTAB           , ONLY : YECVAR
USE TESTVAR_MIX        , ONLY: LTESTINC, LTESTADJM
USE TRAJECTORY_MOD_OOPS, ONLY: LTRAJGP_oops
!!USE YOMTRAJ  , ONLY : NGP5, NTRAJ_CST,&
!! & MSTEPTRAJR, LPRTTRAJ, TRAJ_TYPE
USE YOMTRAJ_OOPS       , ONLY : NGP5_oops, NTRAJ_CST_oops,&
 & MSTEPTRAJ_oops,  TRAJ_TYPE_oops
USE YOMRANDOM_STREAMS  , ONLY : YR_RANDOM_STREAMS
USE RANDOM_NUMBERS_MIX , ONLY : GAUSSIAN_DISTRIBUTION
USE YOMLUN             , ONLY : NULOUT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       , INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)         , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          , INTENT(INOUT) :: YDMTRAJ
CHARACTER(LEN=9)     , INTENT(IN)    :: CDCONF
LOGICAL              , INTENT(IN)    :: LD_TST_GPGFL
LOGICAL              , INTENT(IN)    :: LD_DFISTEP
TYPE(TRAJ_TYPE_oops) , INTENT(INOUT) :: PTRAJEC_oops
!    -------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
INTEGER(KIND=JPIM) :: IBL, ICEND, ICSTA, IOFF, JKGLO, JLEV, JL,&
                    & JGFL, IGPCOMP, IST, IEND, IBLK, ISTEP
LOGICAL :: LLINC,LL_UPD_DONE

REAL(KIND=JPRB), ALLOCATABLE :: ZSP_SB5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_SG5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_RR5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_CL5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_X25(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_CI5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VF5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VV5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VD5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_WS5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VX5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VD(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZTEMP(:,:),ZTEMPC(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

!#include "abor1.intfb.h"
!#include "cobsall.intfb.h"
!#include "cobsalltl.intfb.h"
#include "gp_model_tl_oops.intfb.h"
#include "reset_spert.intfb.h"
#include "lcnorggtl.intfb.h"
#include "save_test4dinc.intfb.h"
!#include "vec2gp.intfb.h"
#include "vec2dergp.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MTL_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV,  &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM,  &
 & YDMP=>YDGEOMETRY%YRMP, YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDVAB=>YDGEOMETRY%YRVAB, &
 &  YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG,  &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP, &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)

!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!    -------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM) THEN
  IGPCOMP=MIN(YDGEM%NGPTOT,YDGEM%NGPTOT_CAP)
ELSE
  IGPCOMP=YDGEM%NGPTOT
ENDIF

LLINC=.FALSE.

!    -------------------------------------------------------------------
!*       3.    INITIAL GRIDPOINT COMPUTATIONS
!    -------------------------------------------------------------------

!*       3.4 Save linear fields for inner/outer loop tests
IF (LTESTINC .AND. NSIM4D==NSIM4DL) THEN
  CALL SAVE_TEST4DINC(YDGEOMETRY,YDGFL,YDGMV,YDGMV5,NSTEP)
ENDIF

!*       3.x IDENTITY MODEL
IF (CDCONF(3:3) /= '0')THEN
  IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
    YDGMV5%GMV_DEPART(:,:,1:YDGMV%YT0%NDIM,:) = YDGMV%GMV(:,:,1:YDGMV%YT0%NDIM,:)
    YDGMV5%GMVS_DEPART(:,1:YDGMV%YT0%NDIMS,:) = YDGMV%GMVS(:,1:YDGMV%YT0%NDIMS,:)
    YDGFL5%GFL_DEPART(:,:,1:YGFL%NDIM0,:) = YDGFL%GFL(:,:,1:YGFL%NDIM0,:)
  ENDIF
ENDIF

CALL GSTATS(34,0)

!     ------------------------------------------------------------------
!*       4.0   INITIALIZE TANGENT-LINEAR SURFACE FIELDS 
!     ------------------------------------------------------------------

IF (NSTEP == 0 .AND. YREPHY%LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,NSTEP)

!     ------------------------------------------------------------------
!*       4.    COMPARISON WITH OBSERVATIONS
!     ------------------------------------------------------------------


IF (CDCONF(6:6) == 'V') THEN

  IF (NSIM4D == 0) THEN

    ! Get SURFACE FIELDS from Trajectory
    ALLOCATE (ZSP_SB5(YDDIM%NPROMA,YDSURF%YSP_SBD%NLEVS,YDSURF%YSP_SBD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSP_SG5(YDDIM%NPROMA,YDSURF%YSP_SGD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSP_RR5(YDDIM%NPROMA,YDSURF%YSP_RRD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSP_CL5(1,1,YDDIM%NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSP_X25(1,1,YDDIM%NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSP_CI5(1,1,YDDIM%NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSD_VF5(YDDIM%NPROMA,YDSURF%YSD_VFD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSD_VV5(YDDIM%NPROMA,YDSURF%YSD_VVD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSD_VD5(YDDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSD_WS5(YDDIM%NPROMA,YDSURF%YSD_WSD%NDIM,YDDIM%NGPBLKS))
    ALLOCATE (ZSD_VX5(1,1,YDDIM%NGPBLKS)) ! Not yet used in cobs
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IST,IEND,IBLK,ZTEMP,ZTEMPC)
    DO JKGLO=1,IGPCOMP,YDDIM%NPROMA 
      IST=1
      IEND=MIN(YDDIM%NPROMA,IGPCOMP-JKGLO+1)
      IBLK=(JKGLO-1)/YDDIM%NPROMA+1

      ! Working arrays required for different KIND & INTENT conversion
      ALLOCATE (ZTEMP(YDDIM%NPROMA,NGP5_oops))
      ALLOCATE (ZTEMPC(YDDIM%NPROMA,NTRAJ_CST_oops))
      ZTEMP(:,:)=0.0_JPRB
      ZTEMPC(:,:)=0.0_JPRB
!! TEMPORARY OOPS COMMENTS !!
!!      IF(.NOT.ASSOCIATED(PTRAJEC%SRFC(IBLK)%MIX_SRFC))&
!!         & CALL ABOR1('READING TRAJEC%SRFC: TRAJEC%SRFC%MIX_SRFC NOT ALLOCATED')  
!!      ZTEMP(IST:IEND,:)=PTRAJEC%SRFC(IBLK)%MIX_SRFC(IST:IEND,:)
!!      IF(.NOT.ASSOCIATED(PTRAJEC%CST(IBLK)%MIX_CST))&
!!         & CALL ABOR1('READING TRAJEC%CST: TRAJEC%CST%MIX_CST NOT ALLOCATED')  
!!      ZTEMPC(IST:IEND,:)=PTRAJEC%CST(IBLK)%MIX_CST(IST:IEND,:)
      CALL  GPOPER(YDDIM,'GETTRAJ',YDSURF,PSP_SB=ZSP_SB5(:,:,:,IBLK),PSP_SG=ZSP_SG5(:,:,IBLK),&
        & PSP_RR=ZSP_RR5(:,:,IBLK),PSD_VF=ZSD_VF5(:,:,IBLK),PSD_VV=ZSD_VV5(:,:,IBLK),&
        & PSD_VD=ZSD_VD5(:,:,IBLK),PSD_WS=ZSD_WS5(:,:,IBLK),PFIELD=ZTEMP,PFIELD2=ZTEMPC)
      DEALLOCATE(ZTEMP,ZTEMPC)
    ENDDO
!$OMP END PARALLEL DO

  ENDIF

  ! Take a copy of the surface fields before they are updated by the GP model
  ALLOCATE (ZSD_VD(YDDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDDIM%NGPBLKS))
  ZSD_VD = YDSURF%SD_VD
  LL_UPD_DONE = YDSURF%YDUPD%L_OK

!*       4.4   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

ELSEIF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN

  ALLOCATE(ZPERTTSG(YDDIM%NDGLG*YDDIM%NDLON))
  ALLOCATE(ZPERTTS(YDGEM%NGPTOT))
  CALL GSTATS(1860,0)
  CALL GAUSSIAN_DISTRIBUTION (ZPERTTSG,YR_RANDOM_STREAMS%SCAN2MTL)
  CALL GSTATS(1860,1)
  ZPERTTS(1:YDGEM%NGPTOT)=ZPERTTSG(YDGSGEOM_NB%NUNIQUEGP(1:YDGEM%NGPTOT))
  DEALLOCATE(ZPERTTSG)
  CALL GSTATS(1046,0)

  IF(.NOT.LECMWF)THEN
  ! V. Guidard Temporary fix, should solved a better way
  YGFL%YO3%MP=6
  YGFL%YO3%MP5=6
  ! End VG 
  ENDIF
  IF (LDIAG_LCT) THEN

   CALL VEC2DERGP(YDGEOMETRY,CDCONF(6:6),YDGMV%GMV(:,:,YDGMV%YT0%MU,:),YDGMV%GMV(:,:,YDGMV%YT0%MV,:),&
        & YDGMV%GMV(:,:,YDGMV%YT0%MT,:),YDGFL%GFL(:,:,YGFL%YQ%MP,:), YDGMV%GMV(:,:,YDGMV%YT0%MDIV,:),&
        & YDGMV%GMV(:,:,YDGMV%YT0%MVOR,:),YDGMV%GMVS(:,YDGMV%YT0%MSP,:))
  ENDIF
  CALL GSTATS(1046,1)
  DEALLOCATE(ZPERTTS)
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (TANGENT LINEAR).
!     ------------------------------------------------------------------

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL_TL_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF,LD_DFISTEP,PTRAJEC_oops)
ENDIF


!     ------------------------------------------------------------------
!*       6.    RESET SURFACE-FIELD PERTURBATIONS
!     ------------------------------------------------------------------

IF (NSTEP == YRRIP%NSTOP .AND. YREPHY%LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,NSTEP)


!    -------------------------------------------------------------------
!*    7. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN

  IF(.NOT.ALLOCATED(YDFIELDS%YRGMV%GMVT1))  ALLOCATE(YDFIELDS%YRGMV%GMVT1(YDDIM%NPROMA,YDDIMV%NFLEVG,YDGMV%YT1%NDIM,YDDIM%NGPBLKS))
  IF(.NOT.ALLOCATED(YDFIELDS%YRGMV%GMVT1S)) ALLOCATE(YDFIELDS%YRGMV%GMVT1S(YDDIM%NPROMA,YDGMV%YT1%NDIMS,YDDIM%NGPBLKS))
  IF(.NOT.ALLOCATED(YDFIELDS%YRGFL%GFLT1))  ALLOCATE(YDFIELDS%YRGFL%GFLT1(YDDIM%NPROMA,YDDIMV%NFLEVG,YGFL%NDIM1,YDDIM%NGPBLKS))

  ICSTA=1

  CALL GSTATS(1896,0)
!cjfe!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,JLEV,JL,ILEV)
!cjfe!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,YDGEM%NGPTOT,YDDIM%NPROMA
    ICEND=MIN(YDDIM%NPROMA,YDGEM%NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDDIM%NPROMA+1
    IOFF=JKGLO

    IF(LFORCEWR) THEN
      DO JLEV=1,YDDIMV%NFLEVG
        DO JL=ICSTA,ICEND
          GPFORCEU(JL,JLEV,IBL,0)=YDGMV%GMV(JL,JLEV,YDGMV%YT0%MU,IBL)
          GPFORCEV(JL,JLEV,IBL,0)=YDGMV%GMV(JL,JLEV,YDGMV%YT0%MV,IBL)
          GPFORCET(JL,JLEV,IBL,0)=YDGMV%GMV(JL,JLEV,YDGMV%YT0%MT,IBL)
          GPFORCEQ(JL,JLEV,IBL,0)=YDGFL%GFL(JL,JLEV,YGFL%YQ%MP,IBL)
          GPFORCESP(JL,IBL,0)    =YDGMV%GMVS(JL,YDGMV%YT0%MSP,IBL)
        ENDDO
      ENDDO
    ENDIF

    CALL LCNORGGTL(YDGEOMETRY,ICSTA,ICEND,&
     & YDGSGEOM(IBL)%GELAM,YDGSGEOM(IBL)%GELAT,YDGSGEOM(IBL)%GM,&
     & YDGMV%GMV(:,:,YDGMV%YT0%MU,IBL) ,YDGMV%GMV(:,:,YDGMV%YT0%MV,IBL) ,YDGMV%GMV(:,:,YDGMV%YT0%MT,IBL),&
     & YDGFL%GFL(:,:,YGFL%YQ%MP,IBL) ,YDGMV%GMVS(:,YDGMV%YT0%MSP,IBL),&
     & YDGMV%GMVT1(:,:,YDGMV%YT1%MU,IBL) ,YDGMV%GMVT1(:,:,YDGMV%YT1%MV,IBL) ,YDGMV%GMVT1(:,:,YDGMV%YT1%MT,IBL),&
     & YDGFL%GFLT1(:,:,YGFL%YQ%MP1,IBL) ,YDGMV%GMVT1S(:,YDGMV%YT1%MSP,IBL))

  ENDDO
!cjfe!$OMP END DO
!cjfe!$OMP END PARALLEL
  CALL GSTATS(1896,1)
ENDIF
CALL GSTATS(34,1)

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (LD_TST_GPGFL) THEN
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFL%YCOMP(JGFL)%LGP .AND. YGFL%YCOMP(JGFL)%LT1) THEN
      IF (YGFL%YCOMP(JGFL)%NCOUPLING==0) THEN
!$OMP WORKSHARE
        YDGFL%GFL(:,:,YGFL%YCOMP(JGFL)%MP,:) = YDGFL%GFLT1(:,:,YGFL%YCOMP(JGFL)%MP1,:)
!$OMP END WORKSHARE
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2MTL_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2MTL_OOPS
