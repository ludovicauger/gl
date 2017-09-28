SUBROUTINE SUFPINIF(YDGEOMETRY,YDMODEL,LDCFU,LDXFU,LDCLI,LDRESET,YDFIELDS)

!**** *SUFPINIF*  - Routine to initialize the fields of the model for the
!                   post-processing server (nconf=903)

!     Purpose.
!     --------
!           Initialize the fields of the model for the post-processing server (nconf=903)


!**   Interface.
!     ----------
!        *CALL* *SUFPINIF(...)*

!        Explicit arguments :
!        --------------------
!        LDCFU : Cumulated fluxes required
!        LDXFU : Cumulated fluxes required
!        LDCLI : Monthly climatology required
!        LDRESET : (re)set all surface fields to default values

!        Implicit arguments :
!        --------------------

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
!        R. El Khatib *Meteo-France*
!        Original : 10-Apr-2015
!        O. Marsden August 2016  Removed YDSPEC argument, redundant with YDFIELDS%YRSPEC

!     Modifications.
!     --------------
!        R. El Khatib 25-Mar-2016 LDCLI
!      R. El Khatib 13-Sep-2016 CFNIUA name of Upper air gp GRIB data for conf 903
!     -----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCT0       , ONLY : LELAM, LNHDYN, LARPEGEF_RDGP_INIT, LSPRT
USE YOMARG       , ONLY : NGRIBFILE
USE YOMDYNA      , ONLY : LRWSDLR
USE FIELDS_MOD   , ONLY : FIELDS
USE SPECTRAL_FIELDS_MOD
USE YOMMCUF            , ONLY : RMCUFFP, RMCUFGP, NCUFNR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY) , INTENT(INOUT) :: YDGEOMETRY
TYPE(MODEL)    , INTENT(INOUT) :: YDMODEL
LOGICAL        , INTENT(IN)    :: LDCFU
LOGICAL        , INTENT(IN)    :: LDXFU
LOGICAL        , INTENT(IN)    :: LDCLI
LOGICAL        , INTENT(IN)    :: LDRESET
TYPE(FIELDS)   , INTENT(INOUT) :: YDFIELDS

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFILE, IFILEUA, JCUFNR
LOGICAL :: LLINOR, LLSPOR, LLPACK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suspec.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "sugrido.intfb.h"
#include "sugrcfu.intfb.h"
#include "sugrxfu.intfb.h"
#include "spnorm.intfb.h"
#include "specrt.intfb.h"
#include "especrt.intfb.h"
#include "predynfpos.intfb.h"
#include "esperee.intfb.h"
#include "speree.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPINIF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NSPEC2=>YDDIM%NSPEC2)

CALL GSTATS(14,0)

IFILE=0
!     ------------------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS
!              ---------------------------

LLINOR=.TRUE.
CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_LC%YRELBC0B, & 
 & YDFIELDS%YRSPEC,KFILE=IFILE,LDRDGRIDSP=LARPEGEF_RDGP_INIT,LDINOR=LLINOR,LDSPOR=LLSPOR)

!     ------------------------------------------------------------------

!*       2.    INITIALIZE GRID POINT FIELDS
!              ----------------------------

!*       2.1   SURFACE

IF(YDMODEL%YRML_PHY_MF%YRPHY%LREASUR) THEN
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,IFILE,YDFIELDS%YRSPEC%OROG,LLSPOR,LDCLI=LDCLI,LDRESET=LDRESET)
ENDIF

!*       2.2   OCEAN MIXED LAYER (KPP)
IF(YDMODEL%YRML_PHY_EC%YREPHY%LEOCML) THEN
  CALL SUGRIDO(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL%YRML_PHY_EC%YREPHY,IFILE)
ENDIF

!*       2.3   UPPER AIR
IF( YDMODEL%YRML_GCONF%YGFL%NUMGPFLDS>0) THEN
  IF (NGRIBFILE==1) THEN
    IFILEUA=9
  ELSE
    IFILEUA=IFILE
  ENDIF
  CALL SUGRIDU(YDGEOMETRY,YDMODEL%YRML_PHY_SLIN%YREPHLI,YDMODEL%YRML_GCONF,YDMODEL%YRML_LC%YRELBC0B, &
 &             YDFIELDS%YRSPEC,YDFIELDS%YRGFL,IFILEUA)
ENDIF

!*       2.5   COMPUTE PD VD for NH case
IF (LNHDYN) THEN
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,YDMODEL%YRML_GCONF,.FALSE.,YDFIELDS%YRSPEC)
  CALL SPNH_CONV_NHVAR(YDGEOMETRY,YDMODEL%YRML_GCONF,.FALSE.,YDFIELDS%YRSPEC)
ENDIF

!*       2.6   COMPUTE RT FROM T AND Q

IF (LSPRT) THEN
  IF (LELAM) THEN
    CALL ESPECRT(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF%YGFL,0,YDFIELDS%YRSPEC)
  ELSE
    CALL SPECRT(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF%YGFL,0,YDFIELDS%YRSPEC)
  ENDIF
ENDIF

!*       3.    INITIALIZE CUMULATED FLUXES FROM INPUT FILE

IF(LDCFU) THEN
  CALL SUGRCFU(YDGEOMETRY,YDFIELDS%YRCFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,IFILE)
ENDIF

!*       4.    INITIALIZE INSTANTANEOUS FLUXES FROM INPUT FILE

IF(LDXFU) THEN
  CALL SUGRXFU(YDGEOMETRY,YDFIELDS%YRXFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,IFILE)
ENDIF

!     ------------------------------------------------------------------

!*       5.    PRINT SPECTRAL NORMS OF INPUT SPECTRAL FIELDS
!              ---------------------------------------------

CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)

!     ------------------------------------------------------------------

!*       6.    MAKE GRIDPOINT FIELDS
!              ---------------------

LLPACK=.FALSE.
CALL PREDYNFPOS(YDGEOMETRY,YDMODEL%YRML_DIAG%YRMDDH,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YDFIELDS%YRGMV,YDFIELDS%YRGFL,LLPACK)

! coupling-update frequency in gridpoint 
IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(NGPTOT,MAX(1,NCUFNR)))
RMCUFGP(:,:)=0._JPRB
DO JCUFNR=1,NCUFNR
  IF (LELAM) THEN
    CALL ESPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ELSE
    CALL SPEREE(YDGEOMETRY,1,1,RMCUFFP(1:NSPEC2,0,JCUFNR),RMCUFGP(1:NGPTOT,JCUFNR))
  ENDIF
ENDDO
!     ------------------------------------------------------------------
CALL GSTATS(14,1)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPINIF
