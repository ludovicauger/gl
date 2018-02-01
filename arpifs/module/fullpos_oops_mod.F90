MODULE FULLPOS_OOPS_MOD

USE PARKIND1,      ONLY : JPIM, JPRB
USE YOMHOOK,       ONLY : LHOOK, DR_HOOK
USE FIELDS_MOD,    ONLY : FIELDS
USE GEOMETRY_MOD,  ONLY : GEOMETRY
USE YOMCT0,        ONLY : LARPEGEF, LELAM, LGRIB_API
USE YOMLUN,        ONLY : NULOUT
USE YOMIO_SERV,    ONLY : IO_SERV_C001
USE TYPE_MODEL ,   ONLY : MODEL
USE FULLPOS      , ONLY : TFPOS
USE YOMWFPB      , ONLY : TFPSUW
USE YOMARG       , ONLY : NGRIBFILE
USE YOMFP_SERV   , ONLY : FP_SERV_C001
USE YOMFPC       , ONLY : LFPPACKING
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMMCUF, ONLY : NCUFNR
USE IOSTREAM_MIX, ONLY : YGBH

IMPLICIT NONE

SAVE

PRIVATE

PUBLIC :: FP_SETUP, FP_PROCESS, FP_DELETE

! ------------------------------------------------------------------------------  

CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE FP_SETUP(YDMODEL,YDFPOS,YDGEOMETRY)

TYPE(MODEL)        ,INTENT(INOUT) :: YDMODEL
TYPE(TFPOS)        ,INTENT(INOUT) :: YDFPOS
TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER (LEN = 35) ::  CLINE

! ------------------------------------------------------------------

#include "sufpc.intfb.h"
#include "subfpos.intfb.h"
#include "fp_serv_suiosctmpl.intfb.h"
#include "fp_serv_cpfpfilter.intfb.h"
#include "su_grib_api.intfb.h"
#include "io_serv_suiosctmpl.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_SETUP',0,ZHOOK_HANDLE)

CLINE=' '
!*    Initialize full post processing (scientif. and techn. options)
WRITE(NULOUT,*) '------ Set up F-post processing options ',CLINE
CALL SUFPC(YDGEOMETRY)

WRITE(NULOUT,*) '- Set up F-post processing, bundled part',CLINE
CALL SUBFPOS(YDFPOS,YDGEOMETRY,YDMODEL)

!* Initialize GRIB API templates from Fullpos geometry
IF (NGRIBFILE==1 .OR..NOT.LARPEGEF) THEN
  IF (LGRIB_API) THEN
    WRITE(NULOUT,'('' == Full-Pos constructor : setup GRIB API templates == '')')
    CALL SU_GRIB_API(YDGEOMETRY,YDFPOS%YFPVAB,YDMODEL%YRML_AOC%YRMCC%LMCC04,YGBH,YDFPUSERGEO=YDFPOS%YFPGEOMETRY%YFPUSERGEO(1))
  ELSE
    WRITE(NULOUT,'(''Call to SU_GRIB_API switched off'')')
  ENDIF
ENDIF

!* Initialize the I/O server for Fullpos
WRITE(NULOUT,'('' == Full-Pos constructor : setup io server file templates == '')')
CALL IO_SERV_SUIOSCTMPL(IO_SERV_C001, YDGEOMETRY,YDRIP=YDMODEL%YRML_GCONF%YRRIP, &
 & YDFPGEOMETRY=YDFPOS%YFPGEOMETRY,YDFPOPH=YDFPOS%YFPIOH%YFPOPH)

!*    Initialize Fullpos server
! Perhaps the client don't need to construct YDFPOS (possibly apart from YFPFILTERS) ?
IF (FP_SERV_C001%LFP_CLIENT .OR. FP_SERV_C001%LFP_SERVER) THEN
  CALL FP_SERV_SUIOSCTMPL (FP_SERV_C001, YDGEOMETRY)
  IF (FP_SERV_C001%LFP_SERVER_FPMTS) THEN
    IF (.NOT. LELAM) CALL FP_SERV_CPFPFILTER (FP_SERV_C001, YDGEOMETRY, YDFPOS%YFPFILTERS)
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE FP_SETUP

!-----------------------------------------------------------------------

SUBROUTINE FP_PROCESS(YDMODEL,YDFPOS, YDFPSUW, YDFIELDS, KSTEP, KLAG, LDUPDCLI, LDUPDSUW)

! NB : model input data are exclusively gridpoints (GMV/GFL)
! In-line post-processing will not reproduce off-line post-processing.

TYPE(MODEL)        , INTENT(IN) :: YDMODEL
TYPE(TFPOS)        , INTENT(IN) :: YDFPOS
TYPE(TFPSUW)       , INTENT(INOUT) :: YDFPSUW ! INOUT or the computation is lost
TYPE(FIELDS)       , INTENT(IN) :: YDFIELDS
INTEGER(KIND=JPIM) , INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM) , INTENT(IN) :: KLAG
LOGICAL            , INTENT(IN) :: LDUPDCLI
LOGICAL            , INTENT(IN) :: LDUPDSUW

REAL(KIND=JPRB) :: ZMCUFGP(YDFIELDS%GEOM%YRDIM%NPROMA,YDFIELDS%YMCUF%NCUFNR,YDFIELDS%GEOM%YRDIM%NGPBLKS)

INTEGER(KIND=JPIM)   :: ITIME
REAL(KIND=JPRB)      :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "sp2gpmcuf.intfb.h"
#include "fullpos_drv.intfb.h"
#include "gribioflush.intfb.h"
#include "sigpost.intfb.h"
#include "fpwrncf.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS',0,ZHOOK_HANDLE)

ASSOCIATE(TSTEP=>YDMODEL%YRML_GCONF%YRRIP%TSTEP,NSTOP=>YDMODEL%YRML_GCONF%YRRIP%NSTOP)

! monitoring of coupling-update frequency stays in spectral => convert to gridpoint 
IF (KLAG < 2) CALL SP2GPMCUF(YDFIELDS%GEOM,ZMCUFGP,YDFIELDS%YMCUF)
! Post-processing itself
CALL FULLPOS_DRV(YDFPOS,YDFIELDS%GEOM,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
 & YDFIELDS%YRCFU%GFUBUF,YDFIELDS%YRXFU%XFUBUF,YDFIELDS%YMCUF%NCUFNR,ZMCUFGP,YDMODEL,TSTEP,KSTEP,NSTOP,KLAG,.FALSE.,.FALSE.,LDUPDCLI,LDUPDSUW,YDFPSUW)
! Signal events for completion of post_processing
IF(IO_SERV_C001%NPROC_IO == 0) THEN
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  ITIME=INT(REAL(KSTEP,KIND=JPRB)*TSTEP+0.5_JPRB)
  CALL SIGPOST(INT(ITIME))
ENDIF

IF (LARPEGEF) THEN
  CALL FPWRNCF(KSTEP=KSTEP,PTSTEP=TSTEP)
ENDIF


END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS',1,ZHOOK_HANDLE)

END SUBROUTINE FP_PROCESS

!-----------------------------------------------------------------------

SUBROUTINE FP_PROCESS_IOREPRO(YDMODEL,YDFPOS, YDFPSUW, YDFIELDS, KSTEP, KLAG, LDUPDCLI, LDUPDSUW)

! NB : model input data are exclusively gridpoints (GMV/GFL)
! In-line post-processing can reproduce off-line post-processing.

TYPE(MODEL)        , INTENT(INOUT) :: YDMODEL ! INOUT because of su_surf_flds
TYPE(TFPOS)        , INTENT(IN) :: YDFPOS
TYPE(TFPSUW)       , INTENT(INOUT) :: YDFPSUW ! INOUT or the computation is lost
TYPE(FIELDS)       , INTENT(INOUT) :: YDFIELDS ! INOUT because of precond
INTEGER(KIND=JPIM) , INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM) , INTENT(IN) :: KLAG
LOGICAL            , INTENT(IN) :: LDUPDCLI
LOGICAL            , INTENT(IN) :: LDUPDSUW

TYPE(TSURF) :: YLSURF
REAL (KIND=JPRB), ALLOCATABLE :: ZCFUBUF (:,:,:)
REAL (KIND=JPRB), ALLOCATABLE :: ZXFUBUF (:,:,:)
REAL(KIND=JPRB) :: ZMCUFGP(YDFIELDS%GEOM%YRDIM%NPROMA,YDFIELDS%YMCUF%NCUFNR,YDFIELDS%GEOM%YRDIM%NGPBLKS)

LOGICAL :: LLSPECTRAL
INTEGER(KIND=JPIM)   :: ITIME
REAL(KIND=JPRB)      :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "fullpos_precond.intfb.h"
#include "sp2gpmcuf.intfb.h"
#include "fullpos_drv.intfb.h"
#include "gribioflush.intfb.h"
#include "sigpost.intfb.h"
#include "fpwrncf.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS_IOREPRO',0,ZHOOK_HANDLE)

ASSOCIATE(TSTEP=>YDMODEL%YRML_GCONF%YRRIP%TSTEP,NSTOP=>YDMODEL%YRML_GCONF%YRRIP%NSTOP)

! NB : model input data are exclusively gridpoints (GMV/GFL)
IF (NSTOP > 0 .AND.LFPPACKING) THEN
  ! Prepare input data for post-processing, incl physical fields pre-packing
  LLSPECTRAL=.TRUE.
  CALL FULLPOS_PRECOND(YDFIELDS%GEOM,YDFIELDS,YDMODEL,.TRUE.,KSTEP,NSTOP,KLAG,LLSPECTRAL,YLSURF,ZCFUBUF,ZXFUBUF)
  ! monitoring of coupling-update frequency stays in spectral => convert to gridpoint 
  IF (KLAG < 2) CALL SP2GPMCUF(YDFIELDS%GEOM,ZMCUFGP,YDFIELDS%YMCUF)
  ! Post-processing itself
  CALL FULLPOS_DRV(YDFPOS,YDFIELDS%GEOM,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YLSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
   & ZCFUBUF,ZXFUBUF,YDFIELDS%YMCUF%NCUFNR,ZMCUFGP,YDMODEL,TSTEP,KSTEP,NSTOP,KLAG,.FALSE.,.FALSE.,LDUPDCLI,LDUPDSUW,YDFPSUW)
ELSE
  ! monitoring of coupling-update frequency stays in spectral => convert to gridpoint 
  IF (KLAG < 2) CALL SP2GPMCUF(YDFIELDS%GEOM,ZMCUFGP,YDFIELDS%YMCUF)
  ! Post-processing itself
  CALL FULLPOS_DRV(YDFPOS,YDFIELDS%GEOM,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
   & YDFIELDS%YRCFU%GFUBUF,YDFIELDS%YRXFU%XFUBUF,YDFIELDS%YMCUF%NCUFNR,ZMCUFGP,YDMODEL,TSTEP,KSTEP,NSTOP,KLAG,.FALSE.,.FALSE.,LDUPDCLI,LDUPDSUW,YDFPSUW)
ENDIF
! Signal events for completion of post_processing
IF(IO_SERV_C001%NPROC_IO == 0) THEN
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  ITIME=INT(REAL(KSTEP,KIND=JPRB)*TSTEP+0.5_JPRB)
  CALL SIGPOST(INT(ITIME))
ENDIF
IF (LARPEGEF) THEN
  CALL FPWRNCF(KSTEP=KSTEP,PTSTEP=TSTEP)
ENDIF


END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS_IOREPRO',1,ZHOOK_HANDLE)

END SUBROUTINE FP_PROCESS_IOREPRO

!-----------------------------------------------------------------------

SUBROUTINE FP_DELETE(SELF)

TYPE(TFPOS),      INTENT(INOUT) :: SELF

REAL(KIND=JPRB)      :: ZHOOK_HANDLE

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_DELETE',0,ZHOOK_HANDLE)


! TODO: Free memory in self
!CALL DEALLOC_FPFIELDS(YFPFIELDS)

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_DELETE',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

END SUBROUTINE FP_DELETE

! ------------------------------------------------------------------------------

END MODULE FULLPOS_OOPS_MOD
