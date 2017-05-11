SUBROUTINE FULLPOS_DRV(YDGEOMETRY,YDFIELDS,YDMODEL,PTIME,KSTEP,KSTOP,KFPLAG,LDSPECTRAL)

!**** *FULLPOS_DRV*  - Fullpos process

!     Purpose.
!     --------
!        To process Fullpos

!**   Interface.
!     ----------
!        *CALL* *FULLPOS_DRV(...)

!        Explicit arguments :
!        --------------------
!           YDGEOMETRY : input model geometry
!           YDFIELDS : input model fields
!           PTIME : model time
!           KSTEP : current model time step
!           KSTOP : last model time step
!           KFPLAG : lagged/unlagged mode to call the post-processing (for physics)
!                    = 0 : unlagged mode
!                    = 1 : lagged mode, part 1 (physics + dynamics)
!                    = 2 : lagged mode, part 1 (lagged physics)
!           LDSPECTRAL : Use spectral data in input



!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*
!        Original : 31-Jul-2012 from PRESPFPOS

!     Modifications.
!     --------------
!        J Hague  : Sep-2013  optional YDSP added
!        K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE FA_MOD             , ONLY : JD_SIZ
USE YOMCT0             , ONLY : LARPEGEF, N3DINI
USE YOMFPC             , ONLY : LFPPACKING, L_READ_MODEL_DATE
USE YOMFPFIELDS        , ONLY : YFPFIELDS
USE YOMFPUSERGEO       , ONLY : YFPUSERGEO
USE YOMXFU             , ONLY : JPFUXT
USE YOMGFUB            , ONLY : GFUBUF  
USE YOMXFUB            , ONLY : XFUBUF
USE SPECTRAL_FIELDS_MOD
USE SURFACE_FIELDS_MIX , ONLY : TSURF, ALLO_SURF, COPY_SURF
USE YOMLUN             , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY)    , INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPO
TYPE(FIELDS)      , INTENT(INOUT) :: YDFIELDS
TYPE(MODEL)       , INTENT(INOUT) :: YDMODEL
REAL(KIND=JPRB)   , INTENT(IN) :: PTIME
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM), INTENT(IN) :: KSTOP
INTEGER(KIND=JPIM), INTENT(IN) :: KFPLAG
LOGICAL, INTENT(IN) :: LDSPECTRAL

!     ------------------------------------------------------------------
LOGICAL :: LLRQCFU, LLRQXFU, LLPACK, LLAGED
INTEGER(KIND=JPIM) :: IDTIME
INTEGER(KIND=JPIM) :: IDATEF(JD_SIZ)
TYPE(TSURF) :: YLSURF
REAL (KIND=JPRB), ALLOCATABLE :: ZCFUBUF (:,:,:) ! copy of cumulated fluxes buffer
REAL (KIND=JPRB), ALLOCATABLE :: ZXFUBUF (:,:,:) ! copy of instantaneous fluxes buffer
CHARACTER (LEN = 35) ::  CLINE=' '

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "dealfpos.intfb.h"
#include "su4fpos.intfb.h"
#include "predynfpos.intfb.h"
#include "pregpfpos.intfb.h"
#include "allfpos.intfb.h"
#include "suppdate.intfb.h"
#include "su_surf_flds.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FULLPOS_DRV',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

! Time-dependent request
! Allocation/deallocation is needed when namfpc is used to control the time-dependent request
CALL GSTATS(29,0)
IF (KFPLAG /= 2) THEN
  WRITE(NULOUT,*) ' == Full-Pos : allocate time-dependent arrays == ',CLINE
  CALL SU4FPOS(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_PHY_MF%YRPHY,YFPFIELDS,INT(PTIME))
ENDIF
CALL GSTATS(29,1)

LLRQCFU=YDFIELDS%YRCFU%LCUMFU.AND.(YDFIELDS%YRCFU%NFDCFU > 0).AND.(YDFIELDS%YRCFU%LREACFU.OR.KSTEP > 0)
LLRQXFU=YDFIELDS%YRXFU%LXFU  .AND.(YDFIELDS%YRXFU%NFDXFU > 0).AND.(YDFIELDS%YRXFU%LREAXFU.OR.KSTOP > 0)


CALL GSTATS(1776,0)

!*       1.    DATA PRECONDITIONNING
!              ---------------------

IF (KSTOP > 0) THEN
  ! Work on a copy of the model gridpoint fluxes because precipitations fields may be altered
  ALLOCATE(ZCFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDFIELDS%YRCFU%NFDCFU,YDGEOMETRY%YRDIM%NGPBLKS))
  ZCFUBUF(:,:,:) = GFUBUF(:,:,:)
  ALLOCATE(ZXFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDFIELDS%YRXFU%NFDXFU,YDGEOMETRY%YRDIM%NGPBLKS))
  ZXFUBUF(:,:,:) = XFUBUF(:,:,:)
  IF (LFPPACKING) THEN
    CALL SU_SURF_FLDS(YDGEOMETRY%YRDIMV,YLSURF,YDMODEL)
    CALL ALLO_SURF(YDGEOMETRY%YRDIM,YLSURF)
    CALL COPY_SURF(YLSURF,YDFIELDS%YRSURF)
    CALL PREGPFPOS(YDGEOMETRY,YLSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU,ZXFUBUF,ZCFUBUF,LLRQXFU,LLRQCFU)
  ENDIF
ENDIF

IF (KFPLAG < 2) THEN
  LLPACK=(KSTOP > 0).AND.LFPPACKING
  CALL PREDYNFPOS(YDGEOMETRY,YDMODEL%YRML_DIAG%YRMDDH,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YDFIELDS%YRGMV,YDFIELDS%YRGFL,LDSPECTRAL, &
 & LLPACK)
ENDIF


!*       2.    INITIALIZE DATE FOR I/Os
!              ------------------------

IF (LARPEGEF .AND. KFPLAG < 2) THEN
  ! Compute output date for FA. For grib the model date is used.
  IF (L_READ_MODEL_DATE) THEN
    IDTIME=0
  ELSE
    IDTIME=1-N3DINI
  ENDIF
  IF (YDFIELDS%YRXFU%LXFU) THEN
    CALL SUPPDATE(YDMODEL%YRML_GCONF%YRRIP,KSTEP,IDTIME,KEVENTTS=YDFIELDS%YRXFU%NRAZTS,KDIME=JPFUXT, &
 & KFREVENT=YDFIELDS%YRXFU%NFRRAZ,K1EVENT=YDFIELDS%YRXFU%N1RAZ,KPPDATE=IDATEF)
  ELSE
    CALL SUPPDATE(YDMODEL%YRML_GCONF%YRRIP,KSTEP,KDTIME=IDTIME,KDIME=1,KPPDATE=IDATEF)
  ENDIF
ENDIF


!*       3.    POST-PROCESSING
!              ---------------

LLAGED = (KFPLAG >= 2)
IF (KSTOP > 0) THEN
  IF (LFPPACKING) THEN
    CALL ALLFPOS(YFPUSERGEO,LLAGED,LLRQCFU,LLRQXFU,YDGEOMETRY,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YLSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
     & YDMODEL,ZCFUBUF,ZXFUBUF,YFPFIELDS,IDATEF,KSTEP,KPPSTEP=KSTEP)
  ELSE
    CALL ALLFPOS(YFPUSERGEO,LLAGED,LLRQCFU,LLRQXFU,YDGEOMETRY,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF, &
     & YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,ZCFUBUF,ZXFUBUF,YFPFIELDS,IDATEF,KSTEP,KPPSTEP=KSTEP)
  ENDIF
ELSE
  CALL ALLFPOS(YFPUSERGEO,LLAGED,LLRQCFU,LLRQXFU,YDGEOMETRY,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF, &
   & YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,GFUBUF,XFUBUF,YFPFIELDS,IDATEF,KSTEP,KPPSTEP=KSTEP)
ENDIF


CALL GSTATS(1776,1)

IF (KFPLAG /= 1) THEN
  WRITE(NULOUT,*) ' == Full-Pos : release time-dependent arrays == ',CLINE
  CALL DEALFPOS
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FULLPOS_DRV',1,ZHOOK_HANDLE)
END SUBROUTINE FULLPOS_DRV
