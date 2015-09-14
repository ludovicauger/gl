SUBROUTINE SUINIF(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,KFILE, YDSP, LDRDGRIDSP)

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
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : NCONF, LSPRT, LFBDAP,&
 & LELAM, LNHDYN, LIFSMIN, LECMWF
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMPHY   , ONLY : YRPHY
USE YOEPHY   , ONLY : YREPHY
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU
USE YOPHNC   , ONLY : YRPHNC
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULOUT
USE TRAJECTORY_MOD, ONLY : LTRAJHR
!USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
LOGICAL,OPTIONAL,INTENT(IN)      :: LDRDGRIDSP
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
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & LCUMFU=>YRCFU%LCUMFU, LREACFU=>YRCFU%LREACFU, &
 & LEOCML=>YREPHY%LEOCML, &
 & LENCLD2=>YRPHNC%LENCLD2, &
 & LREAXFU=>YRXFU%LREAXFU, LXFU=>YRXFU%LXFU, &
 & LREASUR=>YRPHY%LREASUR)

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

CALL SUSPEC(YDGEOMETRY,YDGFL,YDGFL5,YDSP,KFILE=KFILE,LDRDGRIDSP=LLRDGRIDSP,LDINOR=LLINOR,LDSPOR=LLSPOR)  
IF (NPRINTLEV >=2) THEN
  WRITE(NULOUT,'(A,I3,A)') ' SUINIF: SUSPEC(KFILE=',KFILE,') called '
  CALL FLUSH(NULOUT)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INITIALIZE GRID POINT FIELDS
!              ----------------------------

!*       2.1   SURFACE
IF(LREASUR) THEN
  CALL SUGRIDF(YDGEOMETRY,YDSURF,KFILE,YDSP%OROG,LLSPOR)
ENDIF

!*       2.2   OCEAN MIXED LAYER (KPP)
IF(LEOCML) THEN
  CALL SUGRIDO(YDGEOMETRY,YDSURF,KFILE)
ENDIF

!*       2.3   UPPER AIR
IF( NUMGPFLDS>0 .OR. LENCLD2 ) THEN
  CALL SUGRIDU(YDGEOMETRY,YDGFL,KFILE)
ENDIF

!*       2.4   COMPUTE RT FROM T AND Q
!*       2.5   COMPUTE PD VD for NH case
IF (LNHDYN) THEN
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.FALSE.)
  CALL SPNH_CONV_NHVAR(YDGEOMETRY,.FALSE.)
ENDIF

!*       2.6   COMPUTE RT FROM T AND Q

IF (LSPRT) THEN
  IF (LELAM) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,YDSP=YDSP)
  ELSE
    IF (.NOT.(LIFSMIN .AND. LTRAJHR)) THEN
      CALL SPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,YDSP)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE CUMULATED FLUXES FROM INPUT FILE
!              -------------------------------------------

IF(LCUMFU.AND.LREACFU) THEN
  IF (LFBDAP) THEN
    CALL SUGRCFU(YDGEOMETRY,KFILE)
  ELSE
    IFILE=6
    CALL SUGRCFU(YDGEOMETRY,IFILE)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE INSTANTANEOUS FLUXES FROM INPUT FILE
!              -----------------------------------------------

IF(LXFU.AND.LREAXFU) THEN
  IF (LFBDAP) THEN
    CALL SUGRXFU(YDGEOMETRY,KFILE)
  ELSE
    IFILE=7
    CALL SUGRXFU(YDGEOMETRY,IFILE)
  ENDIF
ENDIF
CALL GSTATS(14,1)

IF (.NOT.(LIFSMIN .AND. LTRAJHR)) THEN
  CALL SPNORM(YDGEOMETRY,YDSP)
ENDIF
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUINIF',1,ZHOOK_HANDLE)
END SUBROUTINE SUINIF

