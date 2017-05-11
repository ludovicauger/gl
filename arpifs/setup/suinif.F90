SUBROUTINE SUINIF(YDGEOMETRY,YDGFL,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL,KFILE,LDRDGRIDSP)

!**** *SUINIF*  - Routine to initialize the fields of the model.

!     Purpose.
!     --------
!           Initialize the fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUINIF(...)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which  file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 3 the CFNBS file is read (bias, for recursive dfi)
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
!               KFILE =12 the CFNBGHRSH/GG file is read
!        LDRDGRIDSP: T (resp. F): GMV, GMVS and spectral GFL read as grid-point
!               fields (resp. spectral fields) on files.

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
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*
!        Original : 91-11-14

!     Modifications.
!     --------------
!        M. Szczech : 01-03-20 Adding argument for the call of ESPECRT
!        P.Smolikova 02-09-30 : Interface to SUSPEC for d4 in NH
!        R. El Khatib : 02-02-19 SPECFITA rewritten
!        G. Hello : 03-09-19 : call to spnh_conv_nhvar (case NH)
!        M. Janiskova : 03-05 call for sugridu when LENCLD2
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Hamrud      01-Dec-2005 Generalized IO scheme
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        K.Yessad      June 2006   Possibility to read purely gp ARPEGE files
!        J.Haseler     02-Mar-2007 Trajectory fields may not be available
!        N.Wedi/K.Yessad (Jan 2008): different dev for NH model and PC scheme
!        E.Holm        13-Nov-2008 Add high resolution background=12, used
!                                  by rdfpinc for adding increments
!        N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        R. El Khatib : 09-99-2008 : fix use of LNHDYN+LSPRT
!        R. El Khatib  26-Nov-2008  Cleaning
!        Y.Takaya      29-Jan-2009 Ocean mixed layer fields
!        K. Yessad (July 2014): Move some variables.
!        R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!        O. Marsden      Aug 2016 Call cleanups due to removal of SPA3
!     -----------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL             , ONLY : TGFL
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMMP0             , ONLY : NPRINTLEV
USE YOMCT0             , ONLY : NCONF, LSPRT, LFBDAP,&
 &                              LELAM, LNHDYN, LIFSMIN, LECMWF
USE YOMDYNA            , ONLY : LRWSDLR
USE YOMLUN             , ONLY : NULOUT
USE TRAJECTORY_MOD     , ONLY : LTRAJHR
!USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to SUSPEC
TYPE(TGFL)          , INTENT(INOUT) :: YDGFL
TYPE(TSURF)         , INTENT(INOUT) :: YDSURF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
TYPE(TCFU)          , INTENT(INOUT) :: YDCFU
TYPE(TXFU)          , INTENT(INOUT) :: YDXFU
TYPE(MODEL)         , INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KFILE
LOGICAL, OPTIONAL   , INTENT(IN)    :: LDRDGRIDSP

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFILE
LOGICAL :: LLINOR, LLSPOR
LOGICAL :: LLRDGRIDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "especrt.intfb.h"
#include "specrt.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "sugrcfu.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "sugrido.intfb.h"
#include "sugrxfu.intfb.h"
#include "suspec.intfb.h"
#include "spnorm.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUINIF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YGFL=>YDMODEL%YRML_GCONF%YGFL, &
 & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, YDPHNC=>YDMODEL%YRML_PHY_SLIN%YRPHNC)
ASSOCIATE(NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & LCUMFU=>YDCFU%LCUMFU, LREACFU=>YDCFU%LREACFU, &
 & LEOCML=>YDEPHY%LEOCML, &
 & LENCLD2=>YDPHNC%LENCLD2, &
 & LREAXFU=>YDXFU%LREAXFU, LXFU=>YDXFU%LXFU, &
 & LREASUR=>YDPHY%LREASUR)
!     ------------------------------------------------------------------

!*       0.    PRELIMINARY SPECTRAL FIT OF PRE-PROCESSED DATA
!              ----------------------------------------------

CALL GSTATS(14,0)

IF (PRESENT(LDRDGRIDSP)) THEN
  LLRDGRIDSP=LDRDGRIDSP
ELSE
  LLRDGRIDSP=.FALSE.
ENDIF

!*       1.    INITIALIZE SPECTRAL FIELDS
!              ---------------------------

LLINOR=(NCONF /= 131. .OR. .NOT.LECMWF).AND.(KFILE /= 6.AND. KFILE /= 7)

CALL SUSPEC(YDGEOMETRY,YDGFL,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_LC%YRELBC0B, &
 &          YDSP,KFILE=KFILE,LDRDGRIDSP=LLRDGRIDSP,LDINOR=LLINOR, LDSPOR=LLSPOR)
WRITE(NULOUT,'(A,I3,A)') ' SUINIF: SUSPEC(KFILE=',KFILE,') called '
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       2.    INITIALIZE GRID POINT FIELDS
!              ----------------------------

!*       2.1   SURFACE
IF(LREASUR) THEN
  CALL SUGRIDF(YDGEOMETRY,YDSURF,YDMODEL,KFILE,YDSP%OROG,LLSPOR)
ENDIF

!*       2.2   OCEAN MIXED LAYER (KPP)
IF(LEOCML) THEN
  CALL SUGRIDO(YDGEOMETRY,YDSURF,YDEPHY,KFILE)
ENDIF

!*       2.3   UPPER AIR
IF( NUMGPFLDS>0 .OR. LENCLD2 ) THEN
  CALL SUGRIDU(YDGEOMETRY,YDMODEL%YRML_PHY_SLIN%YREPHLI,YDMODEL%YRML_GCONF,YDMODEL%YRML_LC%YRELBC0B,YDSP,YDGFL,KFILE)
ENDIF

!*       2.4   COMPUTE RT FROM T AND Q
!*       2.5   COMPUTE PD VD for NH case
IF (LNHDYN) THEN
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,YDMODEL%YRML_GCONF,.FALSE.,YDSP)
  CALL SPNH_CONV_NHVAR(YDGEOMETRY,YDMODEL%YRML_GCONF,.FALSE.,YDSP)
ENDIF

!*       2.6   COMPUTE RT FROM T AND Q

IF (LSPRT) THEN
  IF (LELAM) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YGFL,0,YDSP)
  ELSE
    IF (.NOT.(LIFSMIN .AND. LTRAJHR)) THEN
      CALL SPECRT(YDGEOMETRY,YDGFL,YGFL,0,YDSP)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE CUMULATED FLUXES FROM INPUT FILE
!              -------------------------------------------

IF(LCUMFU.AND.LREACFU) THEN
  IF (LFBDAP) THEN
    CALL SUGRCFU(YDGEOMETRY,YDCFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,KFILE)
  ELSE
    IFILE=6
    CALL SUGRCFU(YDGEOMETRY,YDCFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,IFILE)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE INSTANTANEOUS FLUXES FROM INPUT FILE
!              -----------------------------------------------

IF(LXFU.AND.LREAXFU) THEN
  IF (LFBDAP) THEN
    CALL SUGRXFU(YDGEOMETRY,YDXFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,KFILE)
  ELSE
    IFILE=7
    CALL SUGRXFU(YDGEOMETRY,YDXFU,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LC%YRELBC0B,IFILE)
  ENDIF
ENDIF
CALL GSTATS(14,1)

IF (.NOT.(LIFSMIN .AND. LTRAJHR)) THEN
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSP)
ENDIF
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUINIF

