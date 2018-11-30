SUBROUTINE BGEVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!*** *BGEVECS* - Compute variance from ensemble vectors

!   Purpose.
!   --------

!   Interface.
!   ----------

!      CALL BGEVECS

!   Externals.
!   ----------
!              SETRAN
!              RANDOM_NUMBERS_MIX
!              STEPO
!              SC2WRG

!   Reference.
!   ----------
!      None yet!

!   Author.
!   -------
!      Gerald Desroziers

!   Modifications.
!   --------------
!      Original  07-09-01
!      L. Berre  2011       Use depart. from ens. mean (and div. by N-1)
!      M.Fisher 15-Feb-2013 SCALP_STRUCT
!      F. Vana  5-Dec-2013 arguments update for GET_TRAJ_SPEC
!      Y. Michel 10-Mar-2015 Local Correlation Tensor
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LOBS, NSPPR
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : LFAMEMBERS, NBGVECS, NOANEF, LBGTRUNC, LBGM, NSSBGV_COUNT, LANOBS,&
     & LDIAG_LCT
USE YOMANEB  , ONLY : ANEBUF, DERZANEBUF, DERMANEBUF, DERZMANEBUF
USE YOMVRTL  , ONLY : L131TL
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : JB_STRUCT
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMTRAJ  , ONLY : TRAJEC
USE YOMRANDOM_STREAMS, ONLY : YR_RANDOM_STREAMS
USE RANDOM_NUMBERS_MIX
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS, ONLY : CLASS_VARBC

!USE YOMWAVELET, ONLY : N_BGMEMBERS

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
#ifdef HYBRID_MERGE
TYPE(CONTROL_VECTOR) :: YL_ZCHI_DV
#endif
REAL(KIND=JPRB) :: ZANE(YDGEOMETRY%YRDIM%NPROMA,NOANEF)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3MEAN(:,:,:),ZSP2MEAN(:,:)

INTEGER(KIND=JPIM) :: IENDC,  ISTC, JKGLO,  ISEED,  JDATE, JMEMBER
CHARACTER (LEN = 16) ::  CLFILE

LOGICAL :: LL131TL,  LLOBS, LLDIAG_LCT

REAL(KIND=JPRB) :: ZRNBG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "fltbgerr.intfb.h"
#include "fltlcterr.intfb.h"
#include "scaleae.intfb.h"
#include "scalederae.intfb.h"
#include "setran.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "readvec.intfb.h"
#include "suensmem.intfb.h"
#include "spnorm.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BGEVECS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT)
!-----------------------------------------------------------------------
LLDIAG_LCT=.FALSE.

!              1. Randomization Estimate
!              -------------------------

! Allocate memory to store the vectors
ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,NS3D,JB_STRUCT%WJBCONF%N_BGMEMBERS))
ALLOCATE (ZSP2MEM(NSPEC2,NS2D,JB_STRUCT%WJBCONF%N_BGMEMBERS))

ALLOCATE (ZSP3MEAN(NFLEVL,NSPEC2,NS3D))
ALLOCATE (ZSP2MEAN(NSPEC2,NS2D))

! Preset buffer to zero
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ZANE(ISTC:IENDC,:) = 0.0_JPRB

  ANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

ENDDO

NBGVECS = 0

!--- Take Bg to Fourier space.
IF(.NOT.(LBGM .OR. LTRAJGP)) THEN
  CALL GSTATS(15,0)
  CALL GET_TRAJ_SPEC(YDGEOMETRY,TRAJEC(0),YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,0)
  CALL GSTATS(15,1)
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0E0000000', SPA3,YDVARBC)
ENDIF

LL131TL=L131TL
LLOBS=LOBS
IF(.NOT.LANOBS) THEN
  L131TL=.FALSE.
  LOBS=.FALSE.
ENDIF

!--- generate a date-dependent seed
CALL SETRAN (96753,KOUTSEED=ISEED)

IF (LDIAG_LCT) THEN
   ! save value of LDIAG_LCT to first compute variances
   LLDIAG_LCT=.TRUE.
   LDIAG_LCT=.FALSE.
ENDIF

!--- loop over ensemble vectors
DO JDATE=1,JB_STRUCT%WJBCONF%N_BGDATES
  ZSP3MEAN(:,:,:) = 0.0_JPRB
  ZSP2MEAN(:,:)   = 0.0_JPRB

  DO JMEMBER=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

!--- read a background
    CLFILE = JB_STRUCT%WJBCONF%CINBGSTATES
    WRITE (CLFILE(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') JMEMBER,JDATE
    WRITE (NULOUT,*) 'reading member ',JMEMBER,' date ',JDATE,' from file ',CLFILE
    IF (LFAMEMBERS) THEN
      CALL SUENSMEM(YDGEOMETRY,JMEMBER,SPA3%SP3D(:,:,1:NS3D),SPA3%SP2D(:,1:NS2D))
    ELSE
       CALL READVEC(YDGEOMETRY,CLFILE,LDJB=.FALSE.)
    ENDIF
    WRITE (NULOUT,*) 'in bgevecs, before difference: SPA norms are:'
    NSPPR=1
    CALL SPNORM(YDGEOMETRY,SPA3)

#ifdef HYBRID_MERGE
!--- generate random vector in control space (and update ISEED)

    CALL GSTATS(1958,0)
    CALL RANDOM_CTLVEC (YDGEOMETRY,YL_ZCHI_DV,.TRUE.,.FALSE.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,ISEED)
    YL_ZCHI_DV%data = YL_ZCHI_DV%data * SCALP_STRUCT%YRSCALPSQRT%data
    CALL GSTATS(1958,1)
#endif

!--- save current background state and update the ensemble mean calculation
    ZSP3MEM(:,:,:,JMEMBER)     = SPA3%SP3D(:,:,:)
    ZSP2MEM(:,1:NFD2D,JMEMBER) = SPA3%SP2D(:,1:NFD2D)
    ZSP3MEAN(:,:,:)     = ZSP3MEAN(:,:,:)     +&
                         & ZSP3MEM(:,:,:,JMEMBER)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
    ZSP2MEAN(:,1:NFD2D) = ZSP2MEAN(:,1:NFD2D) +&
                         & ZSP2MEM(:,1:NFD2D,JMEMBER)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)

  ENDDO

!--- calculate difference from mean state and accumulate variances
  DO JMEMBER=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
    SPA3%SP3D(:,:,:)     = ZSP3MEM(:,:,:,JMEMBER)     - ZSP3MEAN(:,:,:)
    SPA3%SP2D(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,JMEMBER) - ZSP2MEAN(:,1:NFD2D)
    WRITE (NULOUT,*) 'in bgevecs, after difference: SPA norms are:'
    NSPPR=1
    CALL SPNORM(YDGEOMETRY,SPA3)
    NBGVECS = NBGVECS + 1

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.
    CALL INITIALIZE_RANDOM_NUMBERS (ISEED,YR_RANDOM_STREAMS%SCAN2MTL)
    ISEED=ISEED+1
    CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0AA00A000', SPA3)
  ENDDO
ENDDO

!--- Divide sum of squares by the number of vectors minus 1
ZRNBG = 1.0_JPRB/REAL(NBGVECS-1,JPRB)
CALL SCALEAE(YDGEOMETRY,ZRNBG)

! second loop to compute the tensor
IF (LLDIAG_LCT) THEN
   LDIAG_LCT=.TRUE.
   NBGVECS = 0
   ! Preset buffers to 0
   CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC)
   DO JKGLO=1,NGPTOT,NPROMA
      ISTC=1
      IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
      ZANE(ISTC:IENDC,:) = 0.0_JPRB
      DERZANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

      DERMANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

      DERZMANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

   ENDDO
!$OMP END PARALLEL DO
   CALL GSTATS(1444,1)

   !--- loop over ensemble vectors
   DO JDATE=1,JB_STRUCT%WJBCONF%N_BGDATES
      ZSP3MEAN(:,:,:) = 0.0_JPRB
      ZSP2MEAN(:,:)   = 0.0_JPRB

      DO JMEMBER=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

!--- read a background
         CLFILE = JB_STRUCT%WJBCONF%CINBGSTATES
         WRITE (CLFILE(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') JMEMBER,JDATE
         WRITE (NULOUT,*) 'reading member ',JMEMBER,' date ',JDATE,' from file ',CLFILE
         IF (LFAMEMBERS) THEN
           CALL SUENSMEM(YDGEOMETRY,JMEMBER,SPA3%SP3D(:,:,1:NS3D),SPA3%SP2D(:,1:NS2D))
         ELSE
           CALL READVEC(YDGEOMETRY,CLFILE,LDJB=.FALSE.)
         ENDIF

!--- save current background state and update the ensemble mean calculation
         ZSP3MEM(:,:,:,JMEMBER)     = SPA3%SP3D(:,:,:)
         ZSP2MEM(:,1:NFD2D,JMEMBER) = SPA3%SP2D(:,1:NFD2D)
         ZSP3MEAN(:,:,:)     = ZSP3MEAN(:,:,:)     +&
                                       & ZSP3MEM(:,:,:,JMEMBER)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
         ZSP2MEAN(:,1:NFD2D) = ZSP2MEAN(:,1:NFD2D) +&
                                       & ZSP2MEM(:,1:NFD2D,JMEMBER)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
      ENDDO

!--- calculate difference from mean state and accumulate variances
      DO JMEMBER=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
         SPA3%SP3D(:,:,:)     = ZSP3MEM(:,:,:,JMEMBER)     - ZSP3MEAN(:,:,:)
         SPA3%SP2D(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,JMEMBER) - ZSP2MEAN(:,1:NFD2D)

         NBGVECS = NBGVECS + 1

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.
         CALL INITIALIZE_RANDOM_NUMBERS (ISEED,YR_RANDOM_STREAMS%SCAN2MTL)
         ISEED=ISEED+1
         CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0AA00A000', SPA3)
      ENDDO
   ENDDO
   !--- Divide sum of squares by the number of vectors minus 1
   ZRNBG = 1.0_JPRB/REAL(NBGVECS-1,JPRB)
   CALL SCALEDERAE(YDGEOMETRY,ZRNBG)
ENDIF

L131TL=LL131TL
LOBS=LLOBS
NSSBGV_COUNT=0
!-----------------------------------------------------------------------

!--- filter to reduce the random noise.
IF (LBGTRUNC) THEN
   CALL FLTBGERR(YDGEOMETRY)
   IF (LDIAG_LCT) CALL FLTLCTERR(YDGEOMETRY)
ENDIF

IF(ALLOCATED(ZSP3MEM)) DEALLOCATE(ZSP3MEM)
IF(ALLOCATED(ZSP2MEM)) DEALLOCATE(ZSP2MEM)
IF(ALLOCATED(ZSP3MEAN)) DEALLOCATE(ZSP3MEAN)
IF(ALLOCATED(ZSP2MEAN)) DEALLOCATE(ZSP2MEAN)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BGEVECS',1,ZHOOK_HANDLE)
END SUBROUTINE BGEVECS
