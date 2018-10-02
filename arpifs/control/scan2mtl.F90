SUBROUTINE SCAN2MTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDGOM5,YDGOM,CDCONF,LD_TST_GPGFL,LD_DFISTEP,PTRAJEC)
! FLO STRANGE!!! NGP5 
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
!      Modified 02-09-30 P. Smolikova : Interface to SC2CGAP for d4 in NH
!      C. Fischer 03-06-03 : use igpcomp/ngptot_cap in call to cobs for LAM/Jo
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C.Fischer&Z.Sahlaoui 30-Nov-2003:Allocate G.T1 arrays if not (for GP Sigma_b)
!      Y.Tremolet    01-Aug-2005 Number sections consistently with SCAN2M
!      E. Holm   06-07-11 Move NSTEP=0 to CVARGPTL
!      K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!      K. Yessad (Jan 2010): revised code (first draft)
!      H.Varella : 2010-04-20 Divergence included
!      H. Hersbach Dec 2009: reset surface perts (moved from ec_phys_tl).
!      O. Riviere Oct 2010: reset_spert put under lephys key
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      J.Hague Mar 2011: Replace part with COBSALLTL for Observation Interpolation
!      J.Hague Jun 2011: Add Call to COBSALL for YGOM5
!      A. Geer Jan 2012: COBSALL before and after the GP model for diagnostic physics
!      J. HAgue Apr 2012: Rewrite based on A Geer GOM Rewrite
!      F. vana 19-03-2012 : all time-steps treated consistently in terms Tv -> T conversion
!      A. Geer Jun 2012: Due to all-sky moist physics dependence, some of GOM5 must 
!                        be filled here.
!      V.Guidard 12-06-2012:temporary fix for ozone pointer in sigma_b computation
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling
!      K. Yessad (July 2014): Move some variables.
!      A. Geer Aug 2013/Mar 2016: Single call to cobsall now; use supergom
!      A. Geer 05 Apr 2016 Use LTESTADJM to prevent use of GOMs in scan2mtl/ad
!    -------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE SURFACE_FIELDS_MIX , ONLY : GPOPER
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LSPRT, LELAM, LECMWF
USE YOMCT3             , ONLY : NSTEP
USE YOMVAR             , ONLY : NSIM4D, NSIM4DL,LDIAG_LCT
USE YOMVRTL            , ONLY : LIDMODEL
USE YOMLCZ             , ONLY : LFORCEWR, GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP
USE YOMECTAB           , ONLY : YECVAR
USE TESTVAR_MIX        , ONLY : LTESTINC, LTESTADJM
USE TRAJECTORY_MOD     , ONLY: LTRAJGP,NGP5
USE YOMTRAJ            , ONLY : NTRAJ_CST,&
 &                              MSTEPTRAJR, LPRTTRAJ, TRAJ_TYPE
USE RANDOM_NUMBERS_MIX , ONLY : GAUSSIAN_DISTRIBUTION
USE YOMLUN             , ONLY : NULOUT
USE SUPERGOM_CLASS     , ONLY : CLASS_SUPERGOM

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM5
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM
CHARACTER(LEN=9)    ,INTENT(IN)    :: CDCONF
LOGICAL             ,INTENT(IN)    :: LD_TST_GPGFL
LOGICAL             ,INTENT(IN)    :: LD_DFISTEP
TYPE(TRAJ_TYPE)     ,INTENT(INOUT) :: PTRAJEC
!    -------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
INTEGER(KIND=JPIM) :: IBL, ICEND, ICSTA, IOFF, JKGLO, JLEV, JL,&
                    & JGFL, IGPCOMP, IST, IEND, IBLK, ISTEP
LOGICAL :: LLINC,LL_GP_DONE,LL_UPD_DONE

REAL(KIND=JPRB), ALLOCATABLE :: ZSP_SB5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_SG5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_RR5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_CL5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_X25(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP_CI5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VF5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VV5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VD5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VN5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_WS5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VX5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VD(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSD_VN(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZTEMP(:,:),ZTEMPC(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ctvtottl.intfb.h"
#include "gp_model_tl.intfb.h"
#include "reset_spert.intfb.h"
#include "lcnorggtl.intfb.h"
#include "save_test4dinc.intfb.h"
#include "vec2gp.intfb.h"
#include "vec2dergp.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDOROG=>YDGEOMETRY%YROROG,  &
 & YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)

ASSOCIATE(NDIM0=>YGFL%NDIM0, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, &
 & NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, NGPBLKS=>YDDIM%NGPBLKS, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LEPHYS=>YDEPHY%LEPHYS, &
 & LERAINGG=>YDEPHY%LERAINGG, LEGBRAD=>YDEPHY%LEGBRAD, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL=>YDGFL%GFL, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, YT0=>YDGMV%YT0, YT1=>YDGMV%YT1, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART, GMV_DEPART=>YDGMV5%GMV_DEPART, &
 & YT5=>YDGMV5%YT5, &
 & NSTOP=>YDRIP%NSTOP, &
 & SD_VD=>YDSURF%SD_VD, YSD_VDD=>YDSURF%YSD_VDD, YSD_VFD=>YDSURF%YSD_VFD, &
 & YSD_VVD=>YDSURF%YSD_VVD, YSD_WSD=>YDSURF%YSD_WSD, YSP_RRD=>YDSURF%YSP_RRD, &
 & YSP_SBD=>YDSURF%YSP_SBD, YSP_SGD=>YDSURF%YSP_SGD, YDUPD=>YDSURF%YDUPD,&
 & SD_VN=>YDSURF%SD_VN, YSD_VND=>YDSURF%YSD_VND, YSD_VN=>YDSURF%YSD_VN &
 & )
!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!    -------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

LLINC=.FALSE.

ISTEP=MSTEPTRAJR(NSTEP)

IF(.NOT.ALLOCATED(YDGMV%GMVT1))  ALLOCATE(YDGMV%GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
IF(.NOT.ALLOCATED(YDGMV%GMVT1S)) ALLOCATE(YDGMV%GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
IF(.NOT.ALLOCATED(YDGFL%GFLT1))  ALLOCATE(YDGFL%GFLT1(NPROMA,NFLEVG,NDIM1,NGPBLKS))

!    -------------------------------------------------------------------
!*       2.   TRAJECTORY HANDLING
!    -------------------------------------------------------------------

IF((CDCONF(5:5) /= 'L') .OR. LSPRT) THEN
  IF( LTRAJGP )THEN
    ! retrieve grid-point trajectory
    IF (.NOT.ALLOCATED(YDGMV5%GMV5))  ALLOCATE (YDGMV5%GMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    IF (.NOT.ALLOCATED(YDGMV5%GMV5S)) ALLOCATE (YDGMV5%GMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    IF (.NOT.ALLOCATED(YDGFL5%GFL5))  ALLOCATE (YDGFL5%GFL5(NPROMA,NFLEVG,NDIM5,NGPBLKS))
    CALL GSTATS(16,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IF(.NOT.ASSOCIATED(PTRAJEC%MAIN(IBL)%GMV))&
         & CALL ABOR1('READING TRAJEC%MAIN: TRAJEC%MAIN%GMV NOT ALLOCATED')  
      YDGMV5%GMV5(1:ICEND,:,1:YT5%NDIM,IBL)=PTRAJEC%MAIN(IBL)%GMV(1:ICEND,:,1:YT5%NDIM)
      YDGMV5%GMV5S(1:ICEND,1:YT5%NDIMS,IBL)=PTRAJEC%MAIN(IBL)%GMVS(1:ICEND,1:YT5%NDIMS)
      YDGFL5%GFL5(1:ICEND,:,1:NDIM5,IBL)=PTRAJEC%MAIN(IBL)%GFL(1:ICEND,:,1:NDIM5)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(16,1)
    IF (LPRTTRAJ)  WRITE(NULOUT,*)'GREPTRAJ GET_TRAJ_GRID GRID istep=',ISTEP
  ELSE
    IF(.NOT.ALLOCATED(YDGMV5%GMV5)) CALL ABOR1('SCAN2MTL:GMV5 NOT ALLOCATED')
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       3.    INITIAL GRIDPOINT COMPUTATIONS
!    -------------------------------------------------------------------

!*       3.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

! If LSPRT=.t. both Trajectory and model state contain Tv
IF (LSPRT) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,ICEND)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL CTVTOTTL(YDGEOMETRY,YDMODEL%YRML_DYN%YRDYN,1,ICEND,&
     & GMV(:,:,YT0%MT,IBL),GFL(:,:,YQ%MP,IBL),&
     & YDGMV5%GMV5(:,:,YT5%MT,IBL),YDGFL5%GFL5(:,:,YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       3.4 Save linear fields for inner/outer loop tests
IF (LTESTINC .AND. NSIM4D==NSIM4DL) THEN
  CALL SAVE_TEST4DINC(YDGEOMETRY,YDGFL,YDGMV,YDGMV5,YDMODEL%YRML_GCONF,NSTEP)
ENDIF

!*       3.x IDENTITY MODEL
IF (CDCONF(3:3) /= '0')THEN
  IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
    GMV_DEPART(:,:,1:YT0%NDIM,:) = GMV(:,:,1:YT0%NDIM,:)
    GMVS_DEPART(:,1:YT0%NDIMS,:) = GMVS(:,1:YT0%NDIMS,:)
    GFL_DEPART(:,:,1:NDIM0,:) = GFL(:,:,1:NDIM0,:)
  ENDIF
ENDIF

CALL GSTATS(34,0)

!     ------------------------------------------------------------------
!*       4.0   INITIALIZE TANGENT-LINEAR SURFACE FIELDS 
!     ------------------------------------------------------------------

IF (NSTEP == 0 .AND. LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,YDMODEL%YRML_DYN%YRDYN,NSTEP)

!     ------------------------------------------------------------------
!*       4.    COMPARISON WITH OBSERVATIONS
!     ------------------------------------------------------------------

LL_GP_DONE = .FALSE.

IF (CDCONF(6:6) == 'V') THEN

  IF (NSIM4D == 0) THEN

    ! Get SURFACE FIELDS from Trajectory
    ALLOCATE (ZSP_SB5(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS))
    ALLOCATE (ZSP_SG5(NPROMA,YSP_SGD%NDIM,NGPBLKS))
    ALLOCATE (ZSP_RR5(NPROMA,YSP_RRD%NDIM,NGPBLKS))
    ALLOCATE (ZSP_CL5(1,1,NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSP_X25(1,1,NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSP_CI5(1,1,NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSD_VF5(NPROMA,YSD_VFD%NDIM,NGPBLKS))
    ALLOCATE (ZSD_VV5(NPROMA,YSD_VVD%NDIM,NGPBLKS))
    ALLOCATE (ZSD_VD5(NPROMA,YSD_VDD%NDIM,NGPBLKS))
    !IF (YSD_WSD%NDIM >0 ) THEN
        ALLOCATE (ZSD_WS5(NPROMA,YSD_WSD%NDIM,NGPBLKS))
    !ENDIF   ! FLO DBG EN COURS
    ALLOCATE (ZSD_VX5(1,1,NGPBLKS)) ! Not yet used in cobs
    ALLOCATE (ZSD_VN5(NPROMA,YSD_VND%NDIM,NGPBLKS))
    ZSD_VN5=0.0_JPRB

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IST,IEND,IBLK,ZTEMP,ZTEMPC)
    DO JKGLO=1,IGPCOMP,NPROMA 
      IST=1
      IEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      IBLK=(JKGLO-1)/NPROMA+1

      ! Working arrays required for different KIND & INTENT conversion
      ALLOCATE (ZTEMP(NPROMA,NGP5))
      ALLOCATE (ZTEMPC(NPROMA,NTRAJ_CST))
      ZTEMP(:,:)=0.0_JPRB
      ZTEMPC(:,:)=0.0_JPRB
      IF(.NOT.ASSOCIATED(PTRAJEC%SRFC(IBLK)%MIX_SRFC))&
         & CALL ABOR1('READING TRAJEC%SRFC: TRAJEC%SRFC%MIX_SRFC NOT ALLOCATED')  
      ZTEMP(IST:IEND,:)=PTRAJEC%SRFC(IBLK)%MIX_SRFC(IST:IEND,:)
      IF(.NOT.ASSOCIATED(PTRAJEC%CST(IBLK)%MIX_CST))&
         & CALL ABOR1('READING TRAJEC%CST: TRAJEC%CST%MIX_CST NOT ALLOCATED')  
      ZTEMPC(IST:IEND,:)=PTRAJEC%CST(IBLK)%MIX_CST(IST:IEND,:)
     ! IF (YSD_WSD%NDIM >0 ) THEN
        CALL  GPOPER(YDDIM,YDMODEL%YRML_DYN%YRDYN,'GETTRAJ',YDSURF,PSP_SB=ZSP_SB5(:,:,:,IBLK),PSP_SG=ZSP_SG5(:,:,IBLK),&
        & PSP_RR=ZSP_RR5(:,:,IBLK),PSD_VF=ZSD_VF5(:,:,IBLK),PSD_VV=ZSD_VV5(:,:,IBLK),&
        & PSD_VD=ZSD_VD5(:,:,IBLK),PSD_WS=ZSD_WS5(:,:,IBLK),PFIELD=ZTEMP,PFIELD2=ZTEMPC)
      !ELSE
      !  CALL  GPOPER(YDDIM,YDMODEL%YRML_DYN%YRDYN,'GETTRAJ',YDSURF,PSP_SB=ZSP_SB5(:,:,:,IBLK),PSP_SG=ZSP_SG5(:,:,IBLK),&
      !  & PSP_RR=ZSP_RR5(:,:,IBLK),PSD_VF=ZSD_VF5(:,:,IBLK),PSD_VV=ZSD_VV5(:,:,IBLK),&
      !  & PSD_VD=ZSD_VD5(:,:,IBLK),PFIELD=ZTEMP,PFIELD2=ZTEMPC)

      !ENDIF
      !LOP This is a slightly dirty way to get trajectory precipitation accumulations.
      IF (LEGBRAD) ZSD_VN5(IST:IEND,YSD_VN%YACCPR5%MP,IBLK) = PTRAJEC%PHYS(IBLK)%PACCPR5(IST:IEND)


      DEALLOCATE(ZTEMP,ZTEMPC)
    ENDDO
!$OMP END PARALLEL DO
    IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ READ TRAJEC%SRFC and TRAJEC%CST istep=',ISTEP,&
     & ' in SCAN2MTL'
  ENDIF

  ! Take a copy of the surface fields before they are updated by the GP model
  ALLOCATE (ZSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS))
  ALLOCATE (ZSD_VN(NPROMA,YSD_VND%NDIM,NGPBLKS))
  ZSD_VD = SD_VD
  IF (LEGBRAD) ZSD_VN(:,YSD_VN%YACCPR5%MP,:) = SD_VN(:,YDSURF%YSD_VN%YACCPR%MP,:)


  
!FLO  TOCHECK
!  CALL YDGOM%MODEL_IN_TL(&
!      & YDGEOMETRY,YDGMV,YDSURF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_PHY_MF%YRPHY,&
!      & YECVAR,YGFL,GFL,GMV,GMVS,SD_VD,LL_GP_DONE,LL_UPD_DONE,YDGOM5)


  LL_UPD_DONE = YDUPD%L_OK

!*       4.4   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

ELSEIF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN

  ALLOCATE(ZPERTTSG(NDGLG*NDLON))
  ALLOCATE(ZPERTTS(NGPTOT))
  CALL GSTATS(1860,0)
  CALL GAUSSIAN_DISTRIBUTION (ZPERTTSG,YDMODEL%YRML_PHY_STOCH%YR_RANDOM_STREAMS%SCAN2MTL)
  CALL GSTATS(1860,1)
  ZPERTTS(1:NGPTOT)=ZPERTTSG(YDGSGEOM_NB%NUNIQUEGP(1:NGPTOT))
  DEALLOCATE(ZPERTTSG)
  CALL GSTATS(1046,0)

IF(.NOT.LECMWF)THEN
! V. Guidard Temporary fix, should solved a better way
YO3%MP=6
YO3%MP5=6
! End VG 
ENDIF
IF (LDIAG_LCT) THEN

   CALL VEC2DERGP(YDGEOMETRY,CDCONF(6:6),GMV(:,:,YT0%MU,:),GMV(:,:,YT0%MV,:),&
        & GMV(:,:,YT0%MT,:),GFL(:,:,YQ%MP,:), GMV(:,:,YT0%MDIV,:),&
        & GMV(:,:,YT0%MVOR,:),GMVS(:,YT0%MSP,:))
ELSE
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL VEC2GP(YDGEOMETRY,YDSURF,YDMODEL,CDCONF(6:6),ICEND,JKGLO,&
     & GMV(:,:,YT0%MU,IBL),GMV(:,:,YT0%MV,IBL),&
     & GMV(:,:,YT0%MT,IBL),GFL(:,:,YQ%MP,IBL),&
     & GMV(:,:,YT0%MDIV,IBL),GMV(:,:,YT0%MVOR,IBL),GFL(:,:,YO3%MP,IBL),&
     & GFL(:,:,:,IBL),GMVS(:,YT0%MSP,IBL),&
     & YDGMV5%GMV5(:,:,YT5%MU,IBL),YDGMV5%GMV5(:,:,YT5%MV,IBL),&
     & YDGMV5%GMV5(:,:,YT5%MT,IBL),YDGFL5%GFL5(:,:,YQ%MP5,IBL),&
     & YDGFL5%GFL5(:,:,YO3%MP5,IBL),YDGFL5%GFL5(:,:,:,IBL),&
     & YDGMV5%GMV5S(:,YT5%MSP,IBL),YDOROG(IBL)%OROG,YDGSGEOM(IBL)%GELAT,&
     & YDGSGEOM(IBL)%GELAM,ZPERTTS(IOFF),YDGOM,YDGOM5,&
     & PTRAJEC%SRFC(IBL),PTRAJEC%CST(IBL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF
  CALL GSTATS(1046,1)
  DEALLOCATE(ZPERTTS)
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (TANGENT LINEAR).
!     ------------------------------------------------------------------

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL_TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,LD_DFISTEP,YDFIELDS%YRSURF,PTRAJEC=PTRAJEC)
  LL_GP_DONE = .TRUE.
ENDIF

IF (CDCONF(6:6) == 'V') THEN

  IF (NSIM4D == 0) THEN

    CALL GSTATS(8,0)
!FLO CHANGE
    CALL YDGOM5%MODEL_IN(&
      & YDGEOMETRY,YDGMV,YDSURF,YDMODEL%YRML_PHY_MF%YRPHY, &
      & YT5%NDIM,YECVAR,YGFL,YDGFL5%GFL5,YDGMV5%GMV5,YDGMV5%GMV5S,&
      & ZSP_SB5,ZSP_SG5,ZSP_RR5,ZSP_CL5,ZSP_X25,ZSP_CI5,&
      & ZSD_VF5,ZSD_VV5,ZSD_VD5,ZSD_WS5,ZSD_VX5,ZSD_VN5,LL_GP_DONE,LL_UPD_DONE)
    
    !IF (ALLOCATED(ZSD_WS5)) DEALLOCATE(ZSD_WS5)
    !DEALLOCATE(ZSP_SB5,ZSP_SG5,ZSP_RR5,ZSP_CL5,ZSP_X25,ZSP_CI5,ZSD_VF5,ZSD_VV5,ZSD_VD5,ZSD_VX5,ZSD_VN5)
    DEALLOCATE(ZSP_SB5,ZSP_SG5,ZSP_RR5,ZSP_CL5,ZSP_X25,ZSP_CI5,ZSD_VF5,ZSD_VV5,ZSD_VD5,ZSD_WS5,ZSD_VX5,ZSD_VN5)

    !Thib
    WRITE(NULOUT,*)'Thib: OBSERVATION POOL TRAJECTORY GOM ARRAYS'
    CALL YDGOM5%PRINT_RMS
    !Thib

    CALL GSTATS(8,1)
  ENDIF

  IF(.NOT.LTESTADJM) THEN
    CALL YDGOM%MODEL_IN_TL(&
      & YDGEOMETRY,YDGMV,YDSURF,YDMODEL%YRML_PHY_MF%YRPHY,&
      & YECVAR,YGFL,GFL,GMV,GMVS,ZSD_VD,ZSD_VN,LL_GP_DONE,LL_UPD_DONE,YDGOM5)
  ENDIF
  
  DEALLOCATE(ZSD_VD, ZSD_VN)

ENDIF

!     ------------------------------------------------------------------
!*       6.    RESET SURFACE-FIELD PERTURBATIONS
!     ------------------------------------------------------------------

IF (NSTEP == NSTOP .AND. LEPHYS) CALL RESET_SPERT(YDGEOMETRY,YDSURF,YDMODEL%YRML_DYN%YRDYN,NSTEP)


!    -------------------------------------------------------------------
!*    7. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN

  IF(.NOT.ALLOCATED(YDGMV%GMVT1))  ALLOCATE(YDGMV%GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
  IF(.NOT.ALLOCATED(YDGMV%GMVT1S)) ALLOCATE(YDGMV%GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
  IF(.NOT.ALLOCATED(YDGFL%GFLT1))  ALLOCATE(YDGFL%GFLT1(NPROMA,NFLEVG,NDIM1,NGPBLKS))
  ICSTA=1

  CALL GSTATS(1896,0)
!cjfe!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,JLEV,JL,ILEV)
!cjfe!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    IF(LFORCEWR) THEN
      DO JLEV=1,NFLEVG
        DO JL=ICSTA,ICEND
          GPFORCEU(JL,JLEV,IBL,0)=GMV(JL,JLEV,YT0%MU,IBL)
          GPFORCEV(JL,JLEV,IBL,0)=GMV(JL,JLEV,YT0%MV,IBL)
          GPFORCET(JL,JLEV,IBL,0)=GMV(JL,JLEV,YT0%MT,IBL)
          GPFORCEQ(JL,JLEV,IBL,0)=GFL(JL,JLEV,YQ%MP,IBL)
          GPFORCESP(JL,IBL,0)    =GMVS(JL,YT0%MSP,IBL)
        ENDDO
      ENDDO
    ENDIF

    CALL LCNORGGTL(YDGEOMETRY,ICSTA,ICEND,&
     & YDGSGEOM(IBL)%GELAM,YDGSGEOM(IBL)%GELAT,YDGSGEOM(IBL)%GM,&
     & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL) ,GMV(:,:,YT0%MT,IBL),&
     & GFL(:,:,YQ%MP,IBL) ,GMVS(:,YT0%MSP,IBL),&
     & YDGMV%GMVT1(:,:,YT1%MU,IBL) ,YDGMV%GMVT1(:,:,YT1%MV,IBL) ,YDGMV%GMVT1(:,:,YT1%MT,IBL),&
     & YDGFL%GFLT1(:,:,YQ%MP1,IBL) ,YDGMV%GMVT1S(:,YT1%MSP,IBL))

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
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LGP.AND.YCOMP(JGFL)%LT1) THEN
      IF (YCOMP(JGFL)%NCOUPLING==0) THEN
!$OMP WORKSHARE
        GFL(:,:,YCOMP(JGFL)%MP,:) = YDGFL%GFLT1(:,:,YCOMP(JGFL)%MP1,:)
!$OMP END WORKSHARE
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2MTL',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2MTL
