SUBROUTINE ALLFPOS(YDMODEL,YDFPUSERGEO,LDFPLAG,LDCFU,LDXFU,YDGEOMETRY,YDGMV,YDGFL,YDSURF,PCFUBUF,PXFUBUF,YDFPFIELDS,KDATEF, &
 & KITER,KPPSTEP)

!**** *ALLFPOS*  - A complete step of post-processing

!     Purpose.
!     --------
!           performs a complete step of post-processing :
!            - physical fields post-processing
!            - dynamical fields post-processing
!            + post event in the case of Arpege/Arome

!**   Interface.
!     ----------
!        *CALL* *ALLFPOS

!        Explicit arguments :
!        --------------------
!           YDFPUSERGEO : post-processing geometries (user parameters)
!           LDFPLAG : True if lagged post-proc. for physics (dyn pp already done)
!           LDCFU   : True if post-processing of cumulated fluxes
!           LDXFU   : True if post-processing of instantaneous fluxes
!           YDGEOMETRY : input model geometry
!           YDGMV   : input GMV fields
!           YDGFL   : input GFL fields
!           YDSURF  : input surface fields
!           PCFUBUF : input cumulated fluxes
!           PXFUBUF : input instantaneous fluxes
!           KDATEF  : Date to be written to output files for the current step
!           KITER   : current iteration of post-processing (for opdis) 
!           KPPSTEP : post-processing step number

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
!      R. El Khatib *METEO-FRANCE*
!      Original : 31-Jan-2017

!     Modifications.
!     ------------------------------------------------------------------

USE TYPE_MODEL , ONLY : MODEL
USE PARKIND1  ,ONLY : JPIM,    JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE YOMGFL   , ONLY : TGFL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE TYPE_FPFIELDS, ONLY : TFPFIELDS
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO

IMPLICIT NONE

TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
LOGICAL, INTENT(IN) :: LDFPLAG
LOGICAL, INTENT(IN) :: LDCFU
LOGICAL, INTENT(IN) :: LDXFU
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
TYPE(TGMV)  ,INTENT(IN) :: YDGMV
TYPE(TGFL)  ,INTENT(IN) :: YDGFL
TYPE(TSURF)  ,INTENT(IN) :: YDSURF
REAL(KIND=JPRB),INTENT(INOUT) :: PCFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DIAG%YRCFU%NFDCFU,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB),INTENT(INOUT) :: PXFUBUF(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DIAG%YRXFU%NFDXFU,YDGEOMETRY%YRDIM%NGPBLKS)
TYPE (TFPFIELDS), INTENT(IN)  :: YDFPFIELDS
INTEGER(KIND=JPIM), INTENT(IN) :: KDATEF(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KITER
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KPPSTEP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dynfpos.intfb.h"
#include "gridfpos.intfb.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ALLFPOS',0,ZHOOK_HANDLE)

IF (PRESENT(KPPSTEP)) THEN
  CALL GRIDFPOS(YDFPUSERGEO,YDGEOMETRY,YDSURF,YDMODEL,PCFUBUF,PXFUBUF,YDFPFIELDS,LDCFU,LDXFU,LDFPLAG,KDATEF,KSTEP=KPPSTEP)
  IF (.NOT.LDFPLAG) CALL DYNFPOS(YDMODEL,YDFPUSERGEO,YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDFPFIELDS,KITER,KDATEF,KSTEP=KPPSTEP)
ELSE
  CALL GRIDFPOS(YDFPUSERGEO,YDGEOMETRY,YDSURF,YDMODEL,PCFUBUF,PXFUBUF,YDFPFIELDS,LDCFU,LDXFU,LDFPLAG,KDATEF)
  IF (.NOT.LDFPLAG) CALL DYNFPOS(YDMODEL,YDFPUSERGEO,YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDFPFIELDS,KITER,KDATEF=KDATEF)
ENDIF

IF (LHOOK) CALL DR_HOOK('ALLFPOS',1,ZHOOK_HANDLE)

!      -----------------------------------------------------------------

END SUBROUTINE ALLFPOS
