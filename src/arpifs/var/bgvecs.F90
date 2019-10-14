SUBROUTINE BGVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDTCV_BGC,YDGOM,YDGOM5)

!*** *BGVECS* - Random backgound vectors.

!   Purpose.
!   --------

!      To estimate variances of background error.
!      If NBGVECS.gt.0 then a random sample of vectors is generated
!      drawn from the same distribution as the background errors. The
!      variances of the sample are estimates of variances of the
!      population. The estimates are filtered to reduce the noise.

!      If NBGVECS.eq.0 then the variances for variables which are
!      explicit are simply copied from the background error buffer FCE%BUF,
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
!    Y. Michel 10-Mar-2015 Local Correlation Tensor
!    A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!    O. Marsden    August 2016 Removed use of SPA3
!    Y. Michel, MF, June 2018 Extention of the control variable for sqrt EnVar
!-----------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0        , ONLY : LFDBOP, LOBS, LELAM
USE YOMCT3        , ONLY : NSTEP
USE YOMCVA        , ONLY : SCALP_STRUCT
USE YOMVAR        , ONLY : NBGVECS, MBGVEC, NOANEF, LTWBGV, LWRIBVEC, LDIAG_LCT,&
 & LBGTRUNC, LBGM, NSSBGV_COUNT, LANOBS, LWRIBVEC_FULL
USE YOMJG         , ONLY : JB_STRUCT
USE YOMANEB       , ONLY : NANEBQ, NANEBVO, ANEBUF,&
     & DERZANEBUF, DERMANEBUF, DERZMANEBUF
USE YOMMP0        , ONLY : NOUTTYPE
USE YOMVRTL       , ONLY : L131TL, LTLINT
USE YOMSP5        , ONLY : SPA5
USE YOMLUN        , ONLY : NULOUT
USE YOM_GRIB_CODES       , ONLY : NGRBVO, NGRBQ
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMTRAJ       , ONLY : TRAJEC
USE YOMACV        , ONLY : LJB_ACV
USE RANDOM_NUMBERS_MIX
USE CONTROL_VECTORS_MOD
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE TOVSCV_BGC_MOD, ONLY : TOVSCV_BGC
USE YOMSPJB       , ONLY : BACKGROUND
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to CNT3TL
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)      ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)        ,INTENT(IN)    :: YDTCV5
TYPE(TOVSCV_BGC)    ,INTENT(IN)    :: YDTCV_BGC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM5

REAL(KIND=JPRB) :: ZANE(YDGEOMETRY%YRDIM%NPROMA,NOANEF),ZFCE(YDGEOMETRY%YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPA3(:,:,:),ZSPA2(:,:), ZGFL(:,:,:,:)

TYPE(CONTROL_VECTOR) :: YL_ZCHI_DV
TYPE(TOVSCV) :: YLTCV

INTEGER(KIND=JPIM) :: IENDC, IOUTTYPE, ISTC, J, JK, JKGLO, JLEV, JN,&
                    & ISEED, JFIELD, IOFF

LOGICAL :: LL131TL, LLFDBOP, LLOBS, LLDIAG_LCT

REAL(KIND=JPRB) :: ZRNBG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "chavarin.intfb.h"
#include "cnt3tl.intfb.h"
#include "estsiga.intfb.h"
#include "fltbgerr.intfb.h"
#include "random_ctlvec.intfb.h"
#include "scaleae.intfb.h"
#include "scalederae.intfb.h"
#include "setran.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "supp.intfb.h"
#include "wrmlpp.intfb.h"
#include "sualldfi.intfb.h"
#include "dealldfi.intfb.h"
#include "fltlcterr.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BGVECS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFD2D=>YDDIMF%NFD2D, NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & NPSP=>YDMP%NPSP)
!-----------------------------------------------------------------------
LLDIAG_LCT=.FALSE.

!              1. Randomization Estimate
!              -------------------------

! Preset anebuf to 0

CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ZANE(ISTC:IENDC,:) = 0.0_JPRB

  ANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1444,1)

IF (NBGVECS > 0) THEN

  IF (LWRIBVEC) THEN
    LTWBGV = .TRUE.
    LLFDBOP = LFDBOP
    LFDBOP = .FALSE.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    CALL SUPP(YGFL,YDMODEL%YRML_PHY_MF%YRPHY)
  ENDIF

!--- Take Bg to Fourier space.
  IF ((.NOT.(LBGM .OR. LTRAJGP)).OR.LWRIBVEC_FULL) THEN
    CALL GSTATS(15,0)
    CALL GET_TRAJ_SPEC(YDGEOMETRY,YDDIMF,TRAJEC(0),YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,0)
    CALL GSTATS(15,1)
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0E0000000')
  ENDIF

  CALL ALLOCATE_CTLVEC(YL_ZCHI_DV)

  LL131TL=L131TL
  LLOBS=LOBS
  IF(.NOT.LANOBS) THEN
    L131TL=.FALSE.
    LOBS=.FALSE.
  ENDIF
  IF(LANOBS .OR. LBGM) CALL SUALLDFI(YDGEOMETRY,YDDIMF,NULOUT)

!--- generate a date-dependent seed
  CALL SETRAN (96753,KOUTSEED=ISEED)
  IF (LDIAG_LCT) THEN
   ! save value of LDIAG_LCT to first compute variances
     LLDIAG_LCT=.TRUE.
     LDIAG_LCT=.FALSE.
  ENDIF

!--- loop over random vectors
  DO JN=1,NBGVECS
    MBGVEC = JN

!--- generate random vector in control space (and update ISEED)

    CALL GSTATS(1958,0)
<<<<<<< HEAD
    CALL RANDOM_CTLVEC(YDGEOMETRY,YL_ZCHI_DV,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,ISEED)
=======
    CALL RANDOM_CTLVEC(YDGEOMETRY,YL_ZCHI_DV,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.FALSE.,ISEED)
>>>>>>> mf-CY46T1_bf.02
    CALL GSTATS(1958,1)
    CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
    DO J=1,SIZE(YL_ZCHI_DV%DATA)
      YL_ZCHI_DV%DATA(J) = YL_ZCHI_DV%DATA(J) * SCALP_STRUCT%YRSCALPSQRT%DATA(J)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1444,1)

!--- transform to model variable space

    JB_STRUCT%JB_DATA%LSUBBG = .FALSE.
    CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YL_ZCHI_DV,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT,YLTCV,YDTCV_BGC)
    JB_STRUCT%JB_DATA%LSUBBG = .NOT.JB_STRUCT%CONFIG%LCTLFG

!--- Integrate TL model, and call obs. operators.
    IF(LBGM) THEN
      LTLINT=.TRUE.
      NSSBGV_COUNT=JN
      CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDGOM5)
      LTLINT=.FALSE.
    ELSEIF(LANOBS) THEN
      ALLOCATE(ZSPA3(NFLSUR,NSPEC2,NS3D))
      ALLOCATE(ZSPA2(NSPEC2,NS2D))
      IF (NDIM>0) THEN
        ALLOCATE(ZGFL(NPROMA,NFLEVG,NDIM,NGPBLKS))
      ELSE
        ALLOCATE(ZGFL(1,1,1,1))
      ENDIF
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,NSPEC2
        ZSPA3(:,J,:)=YDFIELDS%YRSPEC%SP3D(:,J,:)  !! was SPA3
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
      IF(NPSP == 1) THEN
        IF(LJB_ACV) THEN 
          ZSPA2(:,1) = YDFIELDS%YRSPEC%SP2D(:,1)
          ZSPA2(:,2:NFD2D) = YDFIELDS%YRSPEC%SP2D(:,3:)
        ELSE
          ZSPA2(:,1:NFD2D) = YDFIELDS%YRSPEC%SP2D(:,1:NFD2D)  !! was SPA3
        ENDIF
      ENDIF
      CALL GSTATS(1244,0)
      IF (NDIM>0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
        DO J=1,NGPBLKS
           ZGFL(:,:,:,J)=GFL(:,:,:,J)
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
      CALL GSTATS(1244,1)
      LTLINT=.TRUE.
      NSSBGV_COUNT=JN
      CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDGOM5)
      LTLINT=.FALSE.
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,NSPEC2
        YDFIELDS%YRSPEC%SP3D(:,J,:)=ZSPA3(:,J,:)  !! was SPA3
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
      IF(NPSP == 1) THEN 
        IF(LJB_ACV) THEN 
          YDFIELDS%YRSPEC%SP2D(:,1) = ZSPA2(:,1)
          YDFIELDS%YRSPEC%SP2D(:,3:) = ZSPA2(:,2:NFD2D)
        ELSE
          YDFIELDS%YRSPEC%SP2D(:,1:NFD2D) = ZSPA2(:,1:NFD2D)  !! was SPA3
        ENDIF
      ENDIF
      CALL GSTATS(1244,0)
      IF (NDIM>0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
        DO J=1,NGPBLKS
           GFL(:,:,:,J)=ZGFL(:,:,:,J)
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
      CALL GSTATS(1244,1)
      DEALLOCATE(ZSPA3)
      DEALLOCATE(ZSPA2)
      DEALLOCATE(ZGFL)
    ENDIF

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.
    CALL INITIALIZE_RANDOM_NUMBERS (ISEED,YDMODEL%YRML_PHY_STOCH%YR_RANDOM_STREAMS%SCAN2MTL)
    ISEED=ISEED+1
    IF (.NOT. LBGM) NSTEP=0
    IF (.NOT.LWRIBVEC_FULL) CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0AA00A000',YDGOM5=YDGOM5,YDGOM=YDGOM)

!--- compute random background vectors in gribfull format
    IF (LWRIBVEC_FULL) THEN
      DO J=1,NSPEC2
        YDFIELDS%YRSPEC%SP3D(:,J,:)=SPA5%SP3D(:,J,:)+YDFIELDS%YRSPEC%SP3D(:,J,:)  !! were SPA3
      ENDDO
      IF(NPSP==1) THEN 
        IF(LJB_ACV) THEN 
          YDFIELDS%YRSPEC%SP2D(:,1)=SPA5%SP2D(:,1)+YDFIELDS%YRSPEC%SP2D(:,1)
          YDFIELDS%YRSPEC%SP2D(:,3:)=SPA5%SP2D(:,3:)+YDFIELDS%YRSPEC%SP2D(:,3:)
        ELSE
          YDFIELDS%YRSPEC%SP2D(:,1:NFD2D)=SPA5%SP2D(:,1:NFD2D)+YDFIELDS%YRSPEC%SP2D(:,1:NFD2D) !! were SPA3        ENDIF
        ENDIF
      ENDIF
    ENDIF

!--- write out vector
!--- (in GRIB if LGRBOP=T, in FA otherwise)
!--- (see wrmlpp.F90 : CDCONF='A' preserves both options)
    IF (LWRIBVEC) THEN
      CALL WRMLPP(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
 &                YDMODEL,'A')
    ENDIF

  ENDDO

  IF(LANOBS) CALL DEALLDFI(NULOUT)

  IF (LWRIBVEC) THEN
    LTWBGV = .FALSE.
    LFDBOP = LLFDBOP
    NOUTTYPE=IOUTTYPE
    CALL SUPP(YGFL,YDMODEL%YRML_PHY_MF%YRPHY)
  ENDIF

!--- Divide sum of squares by the number of vectors
  IF (.NOT.LWRIBVEC_FULL) THEN
     ZRNBG = 1.0_JPRB/REAL(NBGVECS,JPRB)
     CALL SCALEAE(YDGEOMETRY,ZRNBG)
  ENDIF

  ! second loop to compute the tensor
IF (LLDIAG_LCT) THEN
   LDIAG_LCT=.TRUE.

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

   !--- loop over random vectors
   DO JN=1,NBGVECS
      MBGVEC = JN
!--- generate random vector in control space (and update ISEED)
      CALL GSTATS(1958,0)
<<<<<<< HEAD
      CALL RANDOM_CTLVEC(YDGEOMETRY,YL_ZCHI_DV,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,ISEED)
=======
      CALL RANDOM_CTLVEC(YDGEOMETRY,YL_ZCHI_DV,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.TRUE.,.FALSE.,ISEED)
>>>>>>> mf-CY46T1_bf.02
      CALL GSTATS(1958,1)
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,SIZE(YL_ZCHI_DV%DATA)
         YL_ZCHI_DV%DATA(J) = YL_ZCHI_DV%DATA(J) * SCALP_STRUCT%YRSCALPSQRT%DATA(J)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
!--- transform to model variable space
      JB_STRUCT%JB_DATA%LSUBBG = .FALSE.
      CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YL_ZCHI_DV,BACKGROUND,TRAJEC(0),&
                  & YDVARBC,JB_STRUCT,YLTCV,YDTCV_BGC)
      JB_STRUCT%JB_DATA%LSUBBG = .NOT.JB_STRUCT%CONFIG%LCTLFG
!--- transform to grid space and accumulate variances
      CALL INITIALIZE_RANDOM_NUMBERS (ISEED,YDMODEL%YRML_PHY_STOCH%YR_RANDOM_STREAMS%SCAN2MTL)
      ISEED=ISEED+1
      NSTEP=0
      CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0AA00A000',YDGOM5=YDGOM5,YDGOM=YDGOM)
   ENDDO
   !--- Divide sum of squares by the number of vectors
   IF (.NOT.LWRIBVEC_FULL) THEN
      ZRNBG = 1.0_JPRB/REAL(NBGVECS,JPRB)
      CALL SCALEDERAE(YDGEOMETRY,ZRNBG)
   ENDIF
ENDIF

CALL DEALLOCATE_CTLVEC(YL_ZCHI_DV)
L131TL=LL131TL
LOBS=LLOBS
NSSBGV_COUNT=0

ENDIF

!-----------------------------------------------------------------------

!              2. Copy Explicit Variances from FCE%BUF
!              --------------------------------------

IF(NBGVECS == 0) THEN

  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBVO) THEN
      IOFF=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,JK,JLEV)
      DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        ZFCE = JB_STRUCT%JB_DATA%FCE%BUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA)


        ZANE(ISTC:IENDC,:) = 0.0_JPRB

        DO JK=ISTC,IENDC
          DO JLEV=1,NFLEVG
            ZANE(JK,JLEV+NANEBVO) = ZFCE(JK,JLEV+IOFF)**2
          ENDDO
        ENDDO

        ANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBQ) THEN
      IOFF=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
      CALL GSTATS(1444,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,JK,JLEV)
      DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        ZFCE = JB_STRUCT%JB_DATA%FCE%BUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA)


        ZANE(ISTC:IENDC,:) = 0.0_JPRB

        DO JK=ISTC,IENDC
          DO JLEV=1,NFLEVG
            ZANE(JK,JLEV+NANEBQ ) = ZFCE(JK,JLEV+IOFF)**2
          ENDDO
        ENDDO

        ANEBUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZANE

      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1444,1)
    ENDIF
  ENDDO

!--- Estimate variances for variables implicit in Jb

  CALL ESTSIGA(YDGEOMETRY,'bg')
ENDIF

!--- filter to reduce the random noise.

IF ((LBGTRUNC .AND. .NOT.LWRIBVEC_FULL) .AND.(.NOT.LELAM)) CALL FLTBGERR(YDGEOMETRY)
IF (LBGTRUNC .AND. LDIAG_LCT) CALL FLTLCTERR(YDGEOMETRY)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BGVECS',1,ZHOOK_HANDLE)
END SUBROUTINE BGVECS
