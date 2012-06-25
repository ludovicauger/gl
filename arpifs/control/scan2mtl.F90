SUBROUTINE SCAN2MTL(CDCONF)

!**** *SCAN2MTL* - Interface to computations in grid-point space

!     Purpose. Interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MTL(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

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
!      Modified 01-01-29 C. Temperton: Case LSPRT=.TRUE.
!      C. Fischer   01-03-06: Merge LAM version into global code
!      Modified 01-06-20 D.Salmond   : Introduce GP_MODEL_TL
!      Modified 01-08-24 E. Holm     : Imported modified JGNR/I and
!                                      unmodified EJGNRGG/I from SCAN2M
!                                      because of new control variable for humidity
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
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TOROG
!      J.Hague Mar 2011: Replace part with COBSALLTL for Observation Interpolation
!      J.Hague Jun 2011: Add Call to COBSALL for YGOM5
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS  ,NDLON, NDGLG
USE YOMCT0   , ONLY :    LSPRT  , NSTOP
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : NGPTOT   
USE YOMGC    , ONLY : YRGSGEOM, YRGSGEOM_NB, YROROG
USE YOMVAR   , ONLY : NSIM4D, NSIM4DL
USE YOMTNEWT , ONLY : LIDMODEL
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_GRID
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,&
 & GPFORCET,GPFORCEQ ,GPFORCESP  
USE TESTVAR_MIX, ONLY: LTESTINC
USE RANDOM_NUMBERS_MIX, ONLY : GAUSSIAN_DISTRIBUTION
USE YOMGMV , ONLY : GMV,GMVS,GMV5,GMV5S,GMVT1,GMVT1S,GMV_DEPART,GMVS_DEPART,&
 & YT0,YT1,YT5  
USE YOMGFL     , ONLY : GFL,GFL5,GFLT1,GFL_DEPART
USE YOM_YGFL , ONLY : YGFL,YQ,YO3,YGFLC
USE YOMHCP,  ONLY : LAVALOC
USE YOMRANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_SCAN2MTL
USE YOEPHY, ONLY: LEPHYS
USE GOMS_MIX   , ONLY : YGOM, YGOM5
USE YOMECTAB   , ONLY : YECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9), INTENT(IN) :: CDCONF

!    -------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZPERTTSG(:), ZPERTTS(:)
INTEGER(KIND=JPIM) :: IBL, ICEND, ICSTA, IOFF, JKGLO, JLEV, JL, &
                    & JGFL
LOGICAL :: LLMODEL,LLINC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cobsall.intfb.h"
#include "cobsalltl.intfb.h"
#include "ctvtottl.intfb.h"
#include "gp_model_tl.intfb.h"
#include "reset_spert.intfb.h"
#include "lcnorggtl.intfb.h"
#include "lcnoravar.intfb.h"
#include "save_test4dinc.intfb.h"
#include "vec2gp.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MTL',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!    -------------------------------------------------------------------

LLINC=.FALSE.

IF(.NOT.ASSOCIATED(GMVT1))  ALLOCATE(GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
IF(.NOT.ASSOCIATED(GMVT1S)) ALLOCATE(GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
IF(.NOT.ASSOCIATED(GFLT1))  ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))

! Try to guess when we are in an actual model time step...
LLMODEL =       (CDCONF(2:2)=='A') &
        & .AND. (CDCONF(3:3)=='A') &
        & .AND. (CDCONF(4:4)=='0' .OR. CDCONF(4:4)=='A') &
        & .AND. (CDCONF(5:5)=='0') &
        & .AND. (CDCONF(6:6)=='0' .OR. CDCONF(6:6)=='V')

!    -------------------------------------------------------------------
!*       2.   TRAJECTORY HANDLING
!    -------------------------------------------------------------------

IF(CDCONF(5:5) /= 'L') THEN
  IF( LTRAJGP )THEN
!             retrieve grid-point trajectory
    IF (.NOT.ASSOCIATED(GMV5))  ALLOCATE (GMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    IF (.NOT.ASSOCIATED(GMV5S)) ALLOCATE (GMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    IF (.NOT.ASSOCIATED(GFL5))  ALLOCATE (GFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
    CALL GSTATS(16,0)
    CALL GET_TRAJ_GRID(GMV5,GMV5S,GFL5,KSTEP=NSTEP)
    CALL GSTATS(16,1)
  ELSE
    IF(.NOT.ASSOCIATED(GMV5)) CALL ABOR1('SCAN2MTL:GMV5 NOT ALLOCATED')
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
    CALL CTVTOTTL(1,ICEND,&
     & GMV(:,:,YT0%MT,IBL),GFL(:,:,YQ%MP,IBL),&
     & GMV5(:,:,YT5%MT,IBL),GFL5(:,:,YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       3.4 Save linear fields for inner/outer loop tests
IF (LTESTINC .AND. NSIM4D==NSIM4DL) THEN
  CALL SAVE_TEST4DINC(NSTEP)
ENDIF

!*       3.x IDENTITY MODEL
IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P') THEN
  IF (LIDMODEL .AND. CDCONF(6:6)=='V') THEN
    GMV_DEPART(:,:,1:YT0%NDIM,:) = GMV(:,:,1:YT0%NDIM,:)
    GMVS_DEPART(:,1:YT0%NDIMS,:) = GMVS(:,1:YT0%NDIMS,:)
    GFL_DEPART(:,:,1:YGFL%NDIM0,:) = GFL(:,:,1:YGFL%NDIM0,:)
  ENDIF
ENDIF

CALL GSTATS(34,0)

!     ------------------------------------------------------------------
!*       4.0   INITIALIZE TANGENT-LINEAR SURFACE FIELDS 
!     ------------------------------------------------------------------

IF (NSTEP == 0 .AND. LEPHYS) CALL RESET_SPERT(NSTEP)

!     ------------------------------------------------------------------
!*       4.    COMPARISON WITH OBSERVATIONS
!     ------------------------------------------------------------------

IF (CDCONF(6:6) == 'V') THEN

!  --- moved out of COBSALLTL ----
  IF(NSIM4D == 0 ) THEN
    CALL GSTATS(8,0) 
    CALL COBSALL(CDCONF,YGOM%YGLOB,YGOM5,YECVAR)
    CALL GSTATS(8,1) 
  ENDIF

  CALL COBSALLTL(CDCONF,YGOM%YGLOB,YGOM,YECVAR)

!*       4.4   GRID PONT CALCULATIONS FOR SIGMA_B OR SIGMA_A

ELSEIF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN

  ALLOCATE(ZPERTTSG(NDGLG*NDLON))
  ALLOCATE(ZPERTTS(NGPTOT))
  CALL GSTATS(1860,0)
  CALL GAUSSIAN_DISTRIBUTION (ZPERTTSG,YD_RANDOM_STREAM_SCAN2MTL)
  CALL GSTATS(1860,1)
  ZPERTTS(1:NGPTOT)=ZPERTTSG(YRGSGEOM_NB%NUNIQUEGP(1:NGPTOT))
  DEALLOCATE(ZPERTTSG)
  CALL GSTATS(1046,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL VEC2GP (CDCONF(6:6),ICEND,JKGLO,&
     & GMV(:,:,YT0%MU,IBL),GMV(:,:,YT0%MV,IBL),&
     & GMV(:,:,YT0%MT,IBL),GFL(:,:,YQ%MP,IBL),&
     & GMV(:,:,YT0%MDIV,IBL),GMV(:,:,YT0%MVOR,IBL),GFL(:,:,YO3%MP,IBL),&
     & GFL(:,:,:,IBL),GMVS(:,YT0%MSP,IBL),&
     & GMV5(:,:,YT5%MU,IBL),GMV5(:,:,YT5%MV,IBL),&
     & GMV5(:,:,YT5%MT,IBL),GFL5(:,:,YQ%MP5,IBL),&
     & GFL5(:,:,YO3%MP5,IBL),GFL5(:,:,:,IBL),&
     & GMV5S(:,YT5%MSP,IBL),YROROG(IBL)%OROG,YRGSGEOM(IBL)%GELAT,&
     & YRGSGEOM(IBL)%GELAM,ZPERTTS(IOFF),YGOM,YGOM5)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1046,1)
  DEALLOCATE(ZPERTTS)
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (TANGENT LINEAR).
!     ------------------------------------------------------------------

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL_TL(CDCONF)
ENDIF

!     ------------------------------------------------------------------
!*       6.    RESET SURFACE-FIELD PERTURBATIONS
!     ------------------------------------------------------------------

IF (NSTEP == NSTOP .AND. LEPHYS) CALL RESET_SPERT(NSTEP)

!    -------------------------------------------------------------------
!*    7. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN

  IF(.NOT.ASSOCIATED(GMVT1))  ALLOCATE(GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
  IF(.NOT.ASSOCIATED(GMVT1S)) ALLOCATE(GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
  IF(.NOT.ASSOCIATED(GFLT1))  ALLOCATE(GFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS))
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

    IF (.NOT. LAVALOC) THEN
      CALL LCNORGGTL (ICSTA,ICEND,&
       & YRGSGEOM(IBL)%GELAM,YRGSGEOM(IBL)%GELAT,YRGSGEOM(IBL)%GM,&
       & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL) ,GMV(:,:,YT0%MT,IBL),&
       & GFL(:,:,YQ%MP,IBL) ,GMVS(:,YT0%MSP,IBL),&
       & GMVT1(:,:,YT1%MU,IBL) ,GMVT1(:,:,YT1%MV,IBL) ,GMVT1(:,:,YT1%MT,IBL),&
       & GFLT1(:,:,YQ%MP1,IBL) ,GMVT1S(:,YT1%MSP,IBL))  
    ELSE
      CALL LCNORAVAR (ICSTA,ICEND,&
       & YRGSGEOM(IBL)%GELAM,YRGSGEOM(IBL)%GELAT,YRGSGEOM(IBL)%GM,&
       & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL) ,GMV(:,:,YT0%MT,IBL),&
       & GFL(:,:,YQ%MP,IBL) ,GMVS(:,YT0%MSP,IBL),&
       & GMVT1(:,:,YT1%MU,IBL) ,GMVT1(:,:,YT1%MV,IBL) ,GMVT1(:,:,YT1%MT,IBL),&
       & GFLT1(:,:,YQ%MP1,IBL) ,GMVT1S(:,YT1%MSP,IBL))  
    ENDIF
  ENDDO
!cjfe!$OMP END DO
!cjfe!$OMP END PARALLEL
  CALL GSTATS(1896,1)
ENDIF
CALL GSTATS(34,1)

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (CDCONF(7:7) /= '0') THEN
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LGP.AND.YGFLC(JGFL)%LT1) THEN
      IF (YGFLC(JGFL)%NCOUPLING==0) THEN
        GFL(:,:,YGFLC(JGFL)%MP,:) = GFLT1(:,:,YGFLC(JGFL)%MP1,:)
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MTL',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2MTL
