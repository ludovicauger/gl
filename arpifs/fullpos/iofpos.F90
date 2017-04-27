SUBROUTINE IOFPOS(YDFPUSERGEO,YDGEOMETRY,YDSURF,YDXFU,YDMODEL,YDFPFIELDS,CDW,KDATEF,KSTEP)

!**** *IOFPOS*  - Controls Fullpos I/Os

!     Purpose.
!     --------
!        CONTROLS THE POST-PROCESSING.

!**   Interface.
!     ----------
!        *CALL* *IOFPOS(CDW)

!        Explicit arguments :
!        --------------------
!         CDW : configuration of I/Os for post-processing (in)
!         KSTEP : model time step (to optionally use a time stamp for the output filename)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib  *Meteo-France*
!      Original : 10-Aug-2012 from IOPACK

! Modifications
! -------------
!       R. El Khatib 25-Apr-2012 Bugfix for Mercator projection
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 09-Aug-2013 preemptive mpi barrier
!      R. El Khatib 26-Jun-2014 Bugfix since Fullpos-2 : ESPFP should be called only
!      when the horizontal interpolations subroutines are not called, and not in
!      the very specific case of the conf. 928 where a wind fields reduction is
!      bypassed in the spectral transforms (second part).
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 20-Nov-2015 simplify configuration of work and move up espfp to stepo_fpos
!      R. El Khatib 10-Dec-2015 KSTEP
!      R. El Khatib 08-Mar-2016 call to ini3wrfp
!      R. El Khatib : 23-Aug-2016 KDATEF in argument
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE TYPE_FPUSERGEO     , ONLY : TFPUSERGEO
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMXFU             , ONLY : TXFU
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK

USE YOMFPC             , ONLY : NFPDOM
USE TYPE_FPFIELDS      , ONLY : TFPFIELDS
USE PARFPOS            , ONLY : JPOSLEN, JPOSDIR
USE YOMMP0             , ONLY : NOUTTYPE
USE YOMCT0             , ONLY : LFDBOP   ,LARPEGEF ,NCONF, NFPOS
USE YOMOPH0            , ONLY : LBCINC
USE MPL_MODULE         , ONLY : MPL_BARRIER

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(TXFU)        ,INTENT(INOUT) :: YDXFU
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE (TFPFIELDS)  ,INTENT(IN)    :: YDFPFIELDS
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDW
INTEGER(KIND=JPIM),INTENT(IN) :: KDATEF(:)
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KSTEP

CHARACTER(LEN=(JPOSDIR+4+JPOSLEN+5)) :: CLFPFN(NFPDOM)
LOGICAL :: LLFDBOP
INTEGER(KIND=JPIM) :: IOUTTYPE, IDIGITS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "wrhfp.intfb.h"
#include "wrsfp.intfb.h"
#include "wrmlfp.intfb.h"
#include "wrplfp.intfb.h"
#include "sufpofname.intfb.h"
#include "abor1.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('IOFPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       8.    IO
!              --

IF (LARPEGEF) THEN
  IF (NCONF==903.AND..NOT.LBCINC) THEN
    IDIGITS=-3
  ELSE
    IDIGITS=4
  ENDIF
  CALL SUFPOFNAME(YDMODEL%YRML_GCONF%YRRIP,CDFPFN=CLFPFN,KSTEP=KSTEP,KDIGITS=IDIGITS)
  IF (NFPOS==2) THEN
    CALL WRSFP(YDGEOMETRY,YDXFU,YDMODEL%YRML_GCONF%YRRIP,YDFPUSERGEO,CDW,CLFPFN,KDATEF)
  ELSE
    CALL WRHFP(YDGEOMETRY,YDXFU,YDMODEL%YRML_GCONF%YRRIP,YDFPUSERGEO,CDW,CLFPFN,KDATEF)
  ENDIF
ELSE
  IF(NCONF/100 == 1) THEN
    LLFDBOP=LFDBOP
    LFDBOP=.FALSE.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
  ENDIF 
  IF (CDW == 'P') THEN
    CALL WRPLFP(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDFPFIELDS,'p')
  ELSEIF (CDW == 'V') THEN
    CALL WRPLFP(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDFPFIELDS,'v')
  ELSEIF (CDW == 'T') THEN
    CALL WRPLFP(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDFPFIELDS,'t')
  ELSEIF (CDW == 'F') THEN
    CALL ABOR1('IOFPOS : Flight levels I/Os not written')
  ELSEIF (CDW == 'K') THEN
    CALL ABOR1('IOFPOS : isothermic levels I/Os not written')
  ELSE
    CALL WRMLFP(YDGEOMETRY,YDSURF,YDMODEL%YRML_PHY_EC%YRECLDP,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_GCONF, &
 & YDMODEL%YRML_PHY_MF%YRPHY,YDFPFIELDS,CDW,.FALSE.)
  ENDIF
  IF(NCONF/100 == 1) THEN
    LFDBOP=LLFDBOP
    NOUTTYPE=IOUTTYPE
  ENDIF
ENDIF

! Load imbalance absorber
CALL MPL_BARRIER(CDSTRING='IOFPOS:')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('IOFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE IOFPOS
