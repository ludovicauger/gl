SUBROUTINE SUFPINIF(YDGEOMETRY,LDCFU,LDXFU,LDCLI,LDRESET,YDFIELDS)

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

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCT0       , ONLY : LELAM, LNHDYN, LARPEGEF_RDGP_INIT
USE YOMARG       , ONLY : NGRIBFILE
USE YOMDYNA      , ONLY : LRWSDLR
USE YOMPHY       , ONLY : YRPHY
USE YOEPHY       , ONLY : YREPHY
USE YOM_YGFL     , ONLY : YGFL
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
LOGICAL, INTENT(IN) :: LDCFU
LOGICAL, INTENT(IN) :: LDXFU
LOGICAL, INTENT(IN) :: LDCLI
LOGICAL, INTENT(IN) :: LDRESET
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS

!     ------------------------------------------------------------------

! Notice : this YLMTRAJ is useless
TYPE(MTRAJ) :: YLMTRAJ
INTEGER(KIND=JPIM) :: IFILE, IFILEUA
LOGICAL :: LLINOR, LLSPOR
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
#include "etransinvh.intfb.h"
#include "transinvh.intfb.h"
#include "spnorm.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPINIF',0,ZHOOK_HANDLE)

CALL GSTATS(14,0)

IFILE=0
!     ------------------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS
!              ---------------------------

LLINOR=.TRUE.
CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSPEC,KFILE=IFILE,LDRDGRIDSP=LARPEGEF_RDGP_INIT,&
 & LDINOR=LLINOR,LDSPOR=LLSPOR)

!     ------------------------------------------------------------------

!*       2.    INITIALIZE GRID POINT FIELDS
!              ----------------------------

!*       2.1   SURFACE

IF(YRPHY%LREASUR) THEN
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,IFILE,YDFIELDS%YRSPEC%OROG,LLSPOR,LDCLI=LDCLI,LDRESET=LDRESET)
ENDIF

!*       2.2   OCEAN MIXED LAYER (KPP)
IF(YREPHY%LEOCML) THEN
  CALL SUGRIDO(YDGEOMETRY,YDFIELDS%YRSURF,IFILE)
ENDIF

!*       2.3   UPPER AIR
IF( YGFL%NUMGPFLDS>0) THEN
  IF (NGRIBFILE==1) THEN
    IFILEUA=9
  ELSE
    IFILEUA=IFILE
  ENDIF
  CALL SUGRIDU(YDGEOMETRY,YDFIELDS%YRSPEC,YDFIELDS%YRGFL,IFILEUA)
ENDIF

!*       2.5   COMPUTE PD VD for NH case
IF (LNHDYN) THEN
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.FALSE.,YDFIELDS%YRSPEC)
  CALL SPNH_CONV_NHVAR(YDGEOMETRY,.FALSE.,YDFIELDS%YRSPEC)
ENDIF

!*       3.    INITIALIZE CUMULATED FLUXES FROM INPUT FILE

IF(LDCFU) THEN
  CALL SUGRCFU(YDGEOMETRY,IFILE)
ENDIF

!*       4.    INITIALIZE INSTANTANEOUS FLUXES FROM INPUT FILE

IF(LDXFU) THEN
  CALL SUGRXFU(YDGEOMETRY,IFILE)
ENDIF

!     ------------------------------------------------------------------

!*       5.    PRINT SPECTRAL NORMS OF INPUT SPECTRAL FIELDS
!              ---------------------------------------------

CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)

!     ------------------------------------------------------------------

!*       6.    MAKE GRIDPOINT FIELDS
!              ---------------------

IF (LELAM) THEN
  CALL ETRANSINVH(YDGEOMETRY,YLMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,'0AA000000',YDFIELDS%YRSPEC)
ELSE
  CALL TRANSINVH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,'0AA000000',YDFIELDS%YRSPEC,YDMTRAJ=YLMTRAJ)
ENDIF

!     ------------------------------------------------------------------
CALL GSTATS(14,1)

IF (LHOOK) CALL DR_HOOK('SUFPINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPINIF
