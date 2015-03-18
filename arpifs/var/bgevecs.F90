subroutine bgevecs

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
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LOBS, NSPPR
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : NBGVECS, NOANEF, LBGTRUNC, LBGM, NSSBGV_COUNT, LANOBS, &
     & LDIAG_LCT
USE YOMGEM   , ONLY : YRGEM
USE YOMANEB  , ONLY : ANEBUF, DERZANEBUF, DERMANEBUF, DERZMANEBUF
USE YOMVRTL  , ONLY : L131TL
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : JB_STRUCT
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMRANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_SCAN2MTL
USE RANDOM_NUMBERS_MIX
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
!USE YOMWAVELET, ONLY : N_BGMEMBERS

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: zane(YRDIM%NPROMA,NOANEF)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3MEAN(:,:,:),ZSP2MEAN(:,:)

INTEGER(KIND=JPIM) :: iendc,  istc, jkglo,  ISEED,  jdate, jmember
CHARACTER (LEN = 16) ::  clfile

LOGICAL :: LL131TL,  LLOBS, LLDIAG_LCT

REAL(KIND=JPRB) :: zrnbg
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "fltbgerr.intfb.h"
#include "fltlcterr.intfb.h"
#include "scaleae.intfb.h"
#include "scalederae.intfb.h"
#include "sc2wrg.intfb.h"
#include "setran.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "readvec.intfb.h"
#include "spnorm.intfb.h"
!-----------------------------------------------------------------------
ASSOCIATE(NS3D=>YRDIMF%NS3D, NS2D=>YRDIMF%NS2D, NFD2D=>YRDIMF%NFD2D, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, &
 & NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('BGEVECS',0,ZHOOK_HANDLE)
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
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  zane(istc:iendc,:) = 0.0_JPRB

  call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
enddo

NBGVECS = 0

!--- Take Bg to Fourier space.
IF(.NOT.(LBGM .OR. LTRAJGP)) THEN
  CALL GSTATS(15,0)
  CALL get_traj_spec(SPA5,0)
  CALL GSTATS(15,1)
  call STEPO('0E0000000', SPA3)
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
DO jdate=1,JB_STRUCT%WJBCONF%N_BGDATES
  ZSP3MEAN(:,:,:) = 0.0_JPRB
  ZSP2MEAN(:,:)   = 0.0_JPRB

  DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

!--- read a background
    clfile = JB_STRUCT%WJBCONF%CINBGSTATES
    WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
    WRITE (NULOUT,*) 'reading member ',jmember,' date ',jdate,' from file ',clfile
    CALL READVEC  (clfile,LDJB=.FALSE.)
    write (nulout,*) 'in bgevecs, before difference: SPA norms are:'
    NSPPR=1
    CALL SPNORM(SPA3)

!--- save current background state and update the ensemble mean calculation
    ZSP3MEM(:,:,:,jmember)     = SPA3%SP3D(:,:,:)
    ZSP2MEM(:,1:NFD2D,jmember) = SPA3%SP2D(:,1:NFD2D)
    ZSP3MEAN(:,:,:)     = ZSP3MEAN(:,:,:)     + &
&                          ZSP3MEM(:,:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
    ZSP2MEAN(:,1:NFD2D) = ZSP2MEAN(:,1:NFD2D) + &
&                          ZSP2MEM(:,1:NFD2D,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)

  ENDDO

!--- calculate difference from mean state and accumulate variances
  DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
    SPA3%SP3D(:,:,:)     = ZSP3MEM(:,:,:,jmember)     - ZSP3MEAN(:,:,:)
    SPA3%SP2D(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,jmember) - ZSP2MEAN(:,1:NFD2D)
    write (nulout,*) 'in bgevecs, after difference: SPA norms are:'
    NSPPR=1
    CALL SPNORM(SPA3)
    NBGVECS = NBGVECS + 1

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.
    CALL INITIALIZE_RANDOM_NUMBERS (ISEED,yd_random_stream_scan2mtl)
    ISEED=ISEED+1
    call STEPOTL('0AA00A000', SPA3)
  ENDDO
ENDDO

!--- Divide sum of squares by the number of vectors minus 1
zrnbg = 1.0_JPRB/real(NBGVECS-1,JPRB)
call scaleae (zrnbg)

! second loop to compute the tensor
IF (LLDIAG_LCT) THEN
   LDIAG_LCT=.TRUE.
   NBGVECS = 0
   ! Preset buffers to 0
   CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jkglo,istc,iendc)
   do jkglo=1,NGPTOT,NPROMA
      istc=1
      iendc=min(NPROMA,NGPTOT-jkglo+1)
      zane(istc:iendc,:) = 0.0_JPRB
      call SC2WRG(DERZANEBUF,jkglo,istc,iendc,zane)
      call SC2WRG(DERMANEBUF,jkglo,istc,iendc,zane)
      call SC2WRG(DERZMANEBUF,jkglo,istc,iendc,zane)
   enddo
!$OMP END PARALLEL DO
   CALL GSTATS(1444,1)

   !--- loop over ensemble vectors
   DO jdate=1,JB_STRUCT%WJBCONF%N_BGDATES
      ZSP3MEAN(:,:,:) = 0.0_JPRB
      ZSP2MEAN(:,:)   = 0.0_JPRB

      DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS

!--- read a background
         clfile = JB_STRUCT%WJBCONF%CINBGSTATES
         WRITE (clfile(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') jmember,jdate
         WRITE (NULOUT,*) 'reading member ',jmember,' date ',jdate,' from file ',clfile
         CALL READVEC  (clfile,LDJB=.FALSE.)

!--- save current background state and update the ensemble mean calculation
         ZSP3MEM(:,:,:,jmember)     = SPA3%SP3D(:,:,:)
         ZSP2MEM(:,1:NFD2D,jmember) = SPA3%SP2D(:,1:NFD2D)
         ZSP3MEAN(:,:,:)     = ZSP3MEAN(:,:,:)     + &
              &                          ZSP3MEM(:,:,:,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
         ZSP2MEAN(:,1:NFD2D) = ZSP2MEAN(:,1:NFD2D) + &
              &                          ZSP2MEM(:,1:NFD2D,jmember)/REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)
      ENDDO

!--- calculate difference from mean state and accumulate variances
      DO jmember=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
         SPA3%SP3D(:,:,:)     = ZSP3MEM(:,:,:,jmember)     - ZSP3MEAN(:,:,:)
         SPA3%SP2D(:,1:NFD2D) = ZSP2MEM(:,1:NFD2D,jmember) - ZSP2MEAN(:,1:NFD2D)

         NBGVECS = NBGVECS + 1

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.
         CALL INITIALIZE_RANDOM_NUMBERS (ISEED,yd_random_stream_scan2mtl)
         ISEED=ISEED+1
         call STEPOTL('0AA00A000', SPA3)
      ENDDO
   ENDDO
   !--- Divide sum of squares by the number of vectors minus 1
   zrnbg = 1.0_JPRB/real(NBGVECS-1,JPRB)
   CALL SCALEDERAE(zrnbg)
ENDIF

L131TL=LL131TL
LOBS=LLOBS
NSSBGV_COUNT=0
!-----------------------------------------------------------------------

!--- filter to reduce the random noise.
IF (LBGTRUNC) THEN
   CALL FLTBGERR
   IF (LDIAG_LCT) call FLTLCTERR
ENDIF

IF(ALLOCATED(ZSP3MEM)) DEALLOCATE(ZSP3MEM)
IF(ALLOCATED(ZSP2MEM)) DEALLOCATE(ZSP2MEM)
IF(ALLOCATED(ZSP3MEAN)) DEALLOCATE(ZSP3MEAN)
IF(ALLOCATED(ZSP2MEAN)) DEALLOCATE(ZSP2MEAN)
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BGEVECS',1,ZHOOK_HANDLE)
END ASSOCIATE
end subroutine bgevecs
