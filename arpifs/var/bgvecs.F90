subroutine bgvecs

!*** *BGVECS* - Random backgound vectors.

!   Purpose.
!   --------

!      To estimate variances of background error.
!      If NBGVECS.gt.0 then a random sample of vectors is generated
!      drawn from the same distribution as the background errors. The
!      variances of the sample are estimates of variances of the
!      population. The estimates are filtered to reduce the noise.

!      If NBGVECS.eq.0 then the variances for variables which are
!      explicit are simply copied from the background error buffer FCEBUF,
!      and the variances for variables which are implicit are estimated
!      by applying some (fairly crude) scaling to the explicit ones.

!   Interface.
!   ----------

!      CALL BGVECS

!   Externals.
!   ----------

!   Reference.
!   ----------
!      None yet!

!   Author.
!   -------
!    Mike Fisher *ECMWF*
!    Original  94-12-02

!   Modifications.
!   --------------
!    M.Fisher     02-09-30 : RANDOM_NUMBERS_MIX module
!    G.Desroziers 02-09-16 : also treat Aladin mean wind trajectory
!    Y.Tremolet   02-08-05 : Use control_vectors.
!    C.Cardinali  03-12-03 : Analysis Sensitivity to Observations
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!    H.Varella    21-06-11 : Write random background vectors to gribfull 
!                            files with the key LWRIBVEC_FULL
!    H.Varella    26-07-12 : Write random background vectors to raw 
!                            files with the key LFEMARSF_RAW
!    M.Fisher    15-Feb-2013 SCALP_STRUCT
!    F. Vana      5-Dec-2013 arguments update for GET_TRAJ_SPEC
!    Y. Michel : 2014-11-18 Buffers for Local Correlation Tensor
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LFDBOP, LOBS, LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : NBGVECS, MBGVEC, NOANEF, LTWBGV, LWRIBVEC, LDIAG_LCT, &
 & LBGTRUNC, LBGM, NSSBGV_COUNT, LANOBS, LWRIBVEC_FULL, LFEMARSF_RAW
USE YOMJG    , ONLY : JB_STRUCT
USE YOMGEM   , ONLY : YRGEM
USE YOMANEB  , ONLY : NANEBQ, NANEBVO, ANEBUF, & 
     & DERZANEBUF, DERMANEBUF, DERZMANEBUF
USE YOMMP0   , ONLY : NOUTTYPE
USE YOMMP    , ONLY : YRMP
USE YOMIO    , ONLY : LPPTSF
USE YOMVRTL  , ONLY : L131TL, LTLINT
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULOUT
USE YOMGRIB  , ONLY : NGRBVO, NGRBQ
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMRANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_SCAN2MTL
USE RANDOM_NUMBERS_MIX
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: zane(YRDIM%NPROMA,NOANEF),zfce(YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:), zgfl(:,:,:,:)

type(control_vector) :: YL_ZCHI_DV

INTEGER(KIND=JPIM) :: iendc, IOUTTYPE, istc, j, jk, jkglo, jlev, jn, &
                    & ISEED, JFIELD, IOFF

LOGICAL :: LL131TL, llfdbop, LLOBS, LLPPTSF, LLDIAG_LCT

REAL(KIND=JPRB) :: zrnbg
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "chavarin.intfb.h"
#include "cnt3tl.intfb.h"
#include "estsiga.intfb.h"
#include "fltbgerr.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
#include "random_ctlvec.intfb.h"
#include "scaleae.intfb.h"
#include "scalederae.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "setran.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "supp.intfb.h"
#include "wrmlpp.intfb.h"
#include "sualldfi.intfb.h"
#include "dealldfi.intfb.h"
#include "writetmp.intfb.h"
#include "fltlcterr.intfb.h"
!-----------------------------------------------------------------------
ASSOCIATE(NS3D=>YRDIMF%NS3D, NS2D=>YRDIMF%NS2D, NFD2D=>YRDIMF%NFD2D, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NPSP=>YRMP%NPSP, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YRGFL%GFL, &
 & NFLSUR=>YRDIMV%NFLSUR, NFLEVG=>YRDIMV%NFLEVG)
IF (LHOOK) CALL DR_HOOK('BGVECS',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

LLDIAG_LCT=.FALSE.

!              1. Randomization Estimate
!              -------------------------

! Preset anebuf to 0

CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jkglo,istc,iendc)
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  zane(istc:iendc,:) = 0.0_JPRB

  call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
enddo
!$OMP END PARALLEL DO
CALL GSTATS(1444,1)

IF (NBGVECS > 0) THEN

  if (LWRIBVEC) then
    LTWBGV = .true.
    llfdbop = LFDBOP
    LFDBOP = .false.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    LLPPTSF = LPPTSF
    LPPTSF = .TRUE.
    CALL SUPP (' ')
  endif

!--- Take Bg to Fourier space.
  IF ((.NOT.(LBGM .OR. LTRAJGP)).OR.LWRIBVEC_FULL) THEN
    CALL GSTATS(15,0)
    CALL get_traj_spec(SPA5,0)
    CALL GSTATS(15,1)
    call STEPO('0E0000000', SPA3)
  ENDIF

  call allocate_ctlvec(YL_ZCHI_DV)

  LL131TL=L131TL
  LLOBS=LOBS
  IF(.NOT.LANOBS) THEN
    L131TL=.FALSE.
    LOBS=.FALSE.
  ENDIF
  IF(LANOBS .OR. LBGM) CALL SUALLDFI(NULOUT)

!--- generate a date-dependent seed
  CALL SETRAN (96753,KOUTSEED=ISEED)
  IF (LDIAG_LCT) THEN
   ! save value of LDIAG_LCT to first compute variances
     LLDIAG_LCT=.TRUE.
     LDIAG_LCT=.FALSE.
  ENDIF

!--- loop over random vectors
  do jn=1,NBGVECS
    MBGVEC = jn

!--- generate random vector in control space (and update ISEED)

    CALL GSTATS(1958,0)
    CALL RANDOM_CTLVEC (YL_ZCHI_DV,.TRUE.,.true.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,ISEED)
    CALL GSTATS(1958,1)
    CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
    DO j=1,SIZE(YL_ZCHI_DV%data)
      YL_ZCHI_DV%data(j) = YL_ZCHI_DV%data(j) * SCALP_STRUCT%YRSCALPSQRT%data(j)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1444,1)

!--- transform to model variable space

    JB_STRUCT%JB_DATA%LSUBBG = .false.
    call CHAVARIN (YL_ZCHI_DV)
    JB_STRUCT%JB_DATA%LSUBBG = .NOT.JB_STRUCT%CONFIG%LCTLFG

!--- Integrate TL model, and call obs. operators.
    IF(LBGM) THEN
      LTLINT=.TRUE.
      NSSBGV_COUNT=jn
      call CNT3TL
      LTLINT=.FALSE.
    ELSEIF(LANOBS) THEN
      ALLOCATE(ZSPA3(NFLSUR,NSPEC2,NS3D))
      ALLOCATE(ZSPA2(NSPEC2,NS2D))
      ALLOCATE(ZGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS))
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
      DO j=1,NSPEC2
        ZSPA3(:,j,:)=SPA3%SP3D(:,j,:)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
      IF(NPSP == 1) ZSPA2(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D)
      call gstats(1244,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
      do j=1,NGPBLKS
           zgfl(:,:,:,j)=gfl(:,:,:,j)
      enddo
!$OMP END PARALLEL DO
      call gstats(1244,1)
      LTLINT=.TRUE.
      NSSBGV_COUNT=jn
      call CNT3TL
      LTLINT=.FALSE.
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
      DO j=1,NSPEC2
        SPA3%SP3D(:,j,:)=ZSPA3(:,j,:)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
      IF(NPSP == 1) SPA3%SP2D(:,1:NFD2D) = ZSPA2(:,1:NFD2D)
      call gstats(1244,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
      do j=1,NGPBLKS
           gfl(:,:,:,j)=zgfl(:,:,:,j)
      enddo
!$OMP END PARALLEL DO
      call gstats(1244,1)
      DEALLOCATE(ZSPA3)
      DEALLOCATE(ZSPA2)
      deallocate(zgfl)
    ENDIF

!--- transform to grid space and accumulate variances

!--- radiance computation needs trajectory, so use TL routines.

    CALL INITIALIZE_RANDOM_NUMBERS (ISEED,yd_random_stream_scan2mtl)
    ISEED=ISEED+1
    IF (.NOT. LBGM) NSTEP=0
    IF (.NOT.LWRIBVEC_FULL) call STEPOTL('0AA00A000', SPA3)

!--- compute random background vectors in gribfull format

    IF (LWRIBVEC_FULL) THEN
      DO j=1,NSPEC2
        SPA3%SP3D(:,j,:)=SPA5%SP3D(:,j,:)+SPA3%SP3D(:,j,:)
      ENDDO
      IF(NPSP==1) SPA3%SP2D(:,1:NFD2D)=SPA5%SP2D(:,1:NFD2D)+SPA3%SP2D(:,1:NFD2D)
    ENDIF

!--- write out vector
!--- (in GRIB if LGRBOP=T, in FA otherwise)
!--- (see wrmlpp.F90 : CDCONF='A' preserves both options)

    if (LWRIBVEC) then
      call wrmlpp ('A', SPA3)
      call PPFLUSH
      call PPCLOSE
    endif

    IF (LFEMARSF_RAW) CALL WRITETMP(MBGVEC,SPA3)

  enddo

  IF(LANOBS) CALL DEALLDFI(NULOUT)

  if (LWRIBVEC) then
    LTWBGV = .false.
    LFDBOP = llfdbop
    NOUTTYPE=IOUTTYPE
    LPPTSF = LLPPTSF
    CALL SUPP (' ')
  endif

!--- Divide sum of squares by the number of vectors
  IF (.NOT.LWRIBVEC_FULL) THEN
     zrnbg = 1.0_JPRB/real(NBGVECS,JPRB)
     CALL SCALEAE(zrnbg)
  ENDIF

  ! second loop to compute the tensor
IF (LLDIAG_LCT) THEN
   LDIAG_LCT=.TRUE.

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

   !--- loop over random vectors
   DO jn=1,NBGVECS
      WRITE(NULOUT, *) 'BGVECS:: second loop over random vector =',jn
      MBGVEC = jn
!--- generate random vector in control space (and update ISEED)
      CALL GSTATS(1958,0)
      CALL RANDOM_CTLVEC(YL_ZCHI_DV,.TRUE.,.true.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,ISEED)
      CALL GSTATS(1958,1)
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(j)
      DO j=1,SIZE(YL_ZCHI_DV%data)
         YL_ZCHI_DV%data(j) = YL_ZCHI_DV%data(j) * SCALP_STRUCT%YRSCALPSQRT%data(j)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
!--- transform to model variable space
      JB_STRUCT%JB_DATA%LSUBBG = .false.
      call CHAVARIN (YL_ZCHI_DV)
      JB_STRUCT%JB_DATA%LSUBBG = .NOT.JB_STRUCT%CONFIG%LCTLFG
!--- transform to grid space and accumulate variances
      CALL INITIALIZE_RANDOM_NUMBERS (ISEED,yd_random_stream_scan2mtl)
      ISEED=ISEED+1
      NSTEP=0
      call STEPOTL('0AA00A000', SPA3)
   ENDDO
   !--- Divide sum of squares by the number of vectors
   IF (.NOT.LWRIBVEC_FULL) THEN
      zrnbg = 1.0_JPRB/real(NBGVECS,JPRB)
      CALL SCALEDERAE(zrnbg)
   ENDIF
ENDIF

call deallocate_ctlvec(YL_ZCHI_DV)
L131TL=LL131TL
LOBS=LLOBS
NSSBGV_COUNT=0

ENDIF

!-----------------------------------------------------------------------

!              2. Copy Explicit Variances from FCEBUF
!              --------------------------------------

IF(NBGVECS == 0) THEN

  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBVO) THEN
      ioff=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jkglo,istc,iendc,jk,jlev)
      do jkglo=1,NGPTOT,NPROMA
        istc=1
        iendc=min(NPROMA,NGPTOT-jkglo+1)
        call SC2RDG (JB_STRUCT%JB_DATA%FCEBUF,jkglo,istc,iendc,zfce)

        zane(istc:iendc,:) = 0.0_JPRB

        do jk=istc,iendc
          do jlev=1,NFLEVG
            zane(jk,jlev+NANEBVO) = zfce(jk,jlev+ioff)**2
          enddo
        enddo

        call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
      enddo
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBQ) THEN
      ioff=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(jkglo,istc,iendc,jk,jlev)
      do jkglo=1,NGPTOT,NPROMA
        istc=1
        iendc=min(NPROMA,NGPTOT-jkglo+1)
        call SC2RDG (JB_STRUCT%JB_DATA%FCEBUF,jkglo,istc,iendc,zfce)

        zane(istc:iendc,:) = 0.0_JPRB

        do jk=istc,iendc
          do jlev=1,NFLEVG
            zane(jk,jlev+NANEBQ ) = zfce(jk,jlev+ioff)**2
          enddo
        enddo

        call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
      enddo
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
    ENDIF
  ENDDO

!--- Estimate variances for variables implicit in Jb

  call ESTSIGA ('bg')
ENDIF

!--- filter to reduce the random noise.

if ((LBGTRUNC .OR. .NOT.LWRIBVEC_FULL) .AND.(.NOT.LELAM)) call FLTBGERR
if (LBGTRUNC .AND. LDIAG_LCT) call FLTLCTERR
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BGVECS',1,ZHOOK_HANDLE)
END ASSOCIATE
end subroutine bgvecs
