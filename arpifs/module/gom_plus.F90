MODULE GOM_PLUS
!
! Alan Geer   1-June-2015     ECMWF
!
! Purpose.
! --------
!
! Maintains and fills a data structure containing the model fields interpolated to
! observation locations, arranged in KSET order, and with additional re-generated
! model fields such as geopotential, full and half pressure. This makes 
! extensive use of forecast model code like GPGEO - now we need to work out how
! to OOPSify this!
!
! Replaces code previously known as "the preint routines".
!
! AJGDB could be made more automatic in the future (using the "model fields" concept
! of a few years ago) but for now it is quite hand-coded.
!
! AJGDB2 we might aspire to change the variable names to something more meaningful
! and/or consistent with the names in the GOMS, but for now these names are, to
! prevent confusion, identical to the old variables used around hop and elsewhere
!
! Possibly out of date but it might help: (see gom_mod for up-to-date accurate info)
!
!        WHERE KDLEN   = FIRST DIMENSION (OBSERVATIONS)
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              POROG   = OROGRAPHY AT OBS. PONTS
!              PLS5    = Land/Sea Mask
!              PCI5    = Sea-ice fraction
!              PAL5    = Albedo
!              PTS5    = Surface skin temperature
!              PWS5    = Soil wetness
!              PSN5    = Snow depth
!              PU10N5  = U-COMP OF 10M NEUTRAL WIND
!              PV10N5  = V-COMP OF 10M NEUTRAL WIND
!              PSST5   = SURFACE TEMPERATURE OVER SEA (duplicated obs)
!              PU05    = U-COMP OF OCEAN CURRENT
!              PV05    = V-COMP OF OCEAN CURRENT
!              PCHN5   = WAVE CHARNOCK
!              PRF5    = R
!              PVEG5   = VEGETATION
!              QN      = Negative values of humidity set to zero (AJGDB - commonality with hop call to qneglim?)
!              PWL5    = SKIN RESERVOIR
!              PZ05    = ROUGHNESS LENGTH
!              PCPTGZ5 = STATIC ENERGY (LOWER LEVEL)
!              PWET5   = WETNESS
!              PQS5    = SATURATION HUMIDITY
!              PCPTS5  = STATIC ENERGY AT THE SURFACE
!              PRI5    = RICHARDSON NO.
!              PBN5    = STABILITY FUNCTION (NEUTRAL)
!              PBM5    = DRAG COEFFICIENT FOR MOMENTUM
!              PBH5    = DRAG COEFFICIENT FOR HEAT
!              PLNPR5  = LOG. OF THE RATIO OF PRESSURE
!              PALPH5  = COEFFICIENTS OF THE HYDROSTATICS
!              PTCLS5    = CLS TEMPERATURE
!              PRESH5  = HALF LEVEL PRESS. AT OBS. POINTS
!              PRESF5  = FULL LEVEL PRESS. AT OBS. POINTS
!              PGEOPH5 = HALF LEVEL GEOP. AT OBS. POINTS
!              PGEOPF5 = FULL LEVEL GEOP. AT OBS. POINTS
!              PAPHI   = SOME SORT OF MUTANT GEOPOTENTIAL USED BY SOME SURFACE OPERATORS
!              PXP5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN P)
!              PXPD5   = ...........................................
!              PXZ5    = INTERMEDIATE ARRAY (FOR INTERPOLATION IN Z)
!              PXZD5   = ...........................................
!              PCP5    = Cp
!              PRF5    = R
!              PKAP5   = Kappa whatever that is
!              PUF5    = U VALUES (MODEL) AT OB. POINS
!              PVF5    = V VALUES (MODEL) AT OB. POINS
!              PTF5    = T VALUES (MODEL) AT OB. POINS
!              PQF5    = Q VALUES (MODEL) AT OB. POINS
!              PO3F5   = O3 VALUES (MODEL) AT OB. POINS
!              PCLWF5  = CLW VALUES (MODEL) AT OB. POINS
!              PCIWF5  = CIW VALUES (MODEL) AT OB. POINS
!              PCCF5   = CC VALUES (MODEL) AT OB. POINS
!              PCSWF5    = S (snow) VALUES (MODEL) AT OB. POINS
!              PCRWF5    = R (rain) VALUES (MODEL) AT OB. POINS
!              PCGWF5    = G (graupel) VALUES (MODEL) AT OB. POINS
!              PCLWD5  = Diagnostic CLW from callpar
!              PCIWD5  =      "     CIW      "
!              PCCD5   =      "     CC       "
!              PRFL5   = Diagnostic stratiform rain flux from callpar
!              PSFL5   =      "     stratiform snow flux      "
!              PCRFL5  =      "     convective rain flux      "
!              PCSFL5  =      "     convective snow flux      "
!              PPFRC5  =      "     large-scale precipitation fraction
!              PTSTAR5 = T*
!              PT05    = T0
!              PXYB5   = Output from GPHPRE
!              PAL     = Albedo AT OBS. PONTS
!              VGEOM   = vertical model geometry profiles

! Modifications.
! --------------
!     A.Geer      17-Apr-2015   First version
!     A.Geer      31-Dec-2015   Finally removed the spurious vertical dimension 0:NFLEVG
!     N.Bormann    1-Feb-2016   Slant-path and add lat/lon/hgt
!     A.Geer      06-Apr-2016   Copy, dot-product for test harness/hop_driver
!     A.Geer      01-Jul-2016   Last of 3 supergom/slant-path/vgeom merge bugs
!----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_GET, GOM_SET, GID, GOM_IS_INTERPOLATED, &
  & GOM_MISSING_VALUE, GOM_SUBVAR_NUMBER, GOM_NFLEVG, GOM_SUBVAR_CODES_GET, &
  & GOM_NHORIZ
USE YOMSATS,   ONLY: RDXMAX_SLANT
USE YOMOBS   , ONLY : LCACHMT, LVDFTRAJ, LVDFMIN
USE YOMANCS  , ONLY : RMDI
USE INTDYN_MOD,ONLY : YYTXYB
USE YOMSTA   , ONLY : NLEXTRAP
USE YOMCT0   , ONLY : LECMWF, L_OOPS
USE YOEPHY   , ONLY : YREPHY
USE YOMDIMF  , ONLY : YRDIMF
USE YOEVDF   , ONLY : NVTYPES
USE YOMGEM   , ONLY : TGEM
USE YOMCST   , ONLY : RG, RA, RPI
USE YOMCOCTP , ONLY : NSCATT
USE YOMPHY   , ONLY : YRPHY
USE YOMVERT  , ONLY : TVERTICAL_GEOM,ALLOC_COPY_VERTICAL_GEOM,DEALLOC_VERTICAL_GEOM

IMPLICIT NONE

PRIVATE

PUBLIC TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_CREATE_AD, GOM_PLUS_DIM_ALLOC, GOM_PLUS_BGOBS, &
  & GOM_PLUS_DESTROY, GOM_PLUS_DUMP, GEMS_TYPE_GHG, GEMS_TYPE_AERO, GEMS_TYPE_CHEM, GOM_PLUS_READ_DUMP, &
  & GOM_PLUS_DOTPROD, IH, GOM_PLUS_COPY, GOM_PLUS_ZERO, GOM_PLUS_MAKE_SLANT_PATH_TL, &
  & GOM_PLUS_MAKE_SLANT_PATH_AD, GOM_PLUS_MAKE_SLANT_PATH

TYPE TYPE_GOM_PLUS
  INTEGER(KIND=JPIM) :: NDLEN, NFLEVG, NHORIZ, NPPM, NXYB, NGEMS
  LOGICAL            :: LSRG, LPHYS
  REAL(KIND=JPRB) :: MISSING_VALUE
  REAL(KIND=JPRB), POINTER :: LAT   (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: LON   (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: OROG  (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: AL    (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: TSTAR (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: T0    (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: TS    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: LS    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: CI    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: WS    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: SN    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: U10N  (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: V10N  (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: U0    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: V0    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: CHN   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: TCLS  (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: HUCLS (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: Z0    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: WL    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: SST   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: VEG   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: CPTGZ (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: WET   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: QS    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: CPTS  (:,:)    => NULL()  
  REAL(KIND=JPRB), POINTER :: RI    (:,:)    => NULL()  
  REAL(KIND=JPRB), POINTER :: BN    (:,:)    => NULL()  
  REAL(KIND=JPRB), POINTER :: BM    (:,:)    => NULL()  
  REAL(KIND=JPRB), POINTER :: BH    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: UPD   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: ARG   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: HV    (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: Z0H   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: WSI   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: RRR   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: RSN   (:,:)    => NULL() 
  REAL(KIND=JPRB), POINTER :: ES    (:,:)    => NULL()
  REAL(KIND=JPRB), POINTER :: PRESH (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: PRESF (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: GEOPH (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: GEOPF (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: APHI  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CP    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: RF    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: KAP   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: UF    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: VF    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: TF    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: QF    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: QN    (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: O3F   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CLWF  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CIWF  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CCF   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CSWF  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CRWF  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CGWF  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CLWD  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CIWD  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CCD   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: RFL   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: SFL   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CRFL  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: CSFL  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: PFRC  (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: HGT   (:,:,:)  => NULL()
  REAL(KIND=JPRB), POINTER :: GEMS  (:,:,:,:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: GEMS_IGRIB (:)  => NULL()
  INTEGER(KIND=JPIM), POINTER :: GEMS_TYPE (:)   => NULL()
  REAL(KIND=JPRB), POINTER :: PXP   (:,:,:,:) => NULL()
  REAL(KIND=JPRB), POINTER :: PXPD  (:,:,:,:) => NULL()
  REAL(KIND=JPRB), POINTER :: PXZ   (:,:,:,:) => NULL()
  REAL(KIND=JPRB), POINTER :: PXZD  (:,:,:,:) => NULL()
  REAL(KIND=JPRB), POINTER :: PXYB  (:,:,:,:) => NULL()
  REAL(KIND=JPRB), PRIVATE, POINTER :: STORE_SFC(:,:,:) => NULL()
  REAL(KIND=JPRB), PRIVATE, POINTER :: STORE_UA0(:,:,:,:) => NULL()
  REAL(KIND=JPRB), PRIVATE, POINTER :: STORE_UA1(:,:,:,:) => NULL()
  REAL(KIND=JPRB), PRIVATE, POINTER :: STORE_PPM(:,:,:,:,:) => NULL()
  TYPE(TVERTICAL_GEOM)    , POINTER :: VGEOM => NULL()
END TYPE

SAVE

! In lieu of anything more complicated (a future enhancement...) this is 
! how we reduce the 2D-permitting arrays to 1D for the majority of obsops:
INTEGER(KIND=JPIM), PARAMETER :: IH=1

INTEGER(KIND=JPIM), PARAMETER :: GEMS_TYPE_GHG = 1
INTEGER(KIND=JPIM), PARAMETER :: GEMS_TYPE_AERO = 2
INTEGER(KIND=JPIM), PARAMETER :: GEMS_TYPE_CHEM = 3

#include "abor1.intfb.h"
#include "ctstar.intfb.h"
#include "gpgeo.intfb.h"
#include "gprcp.intfb.h"
#include "gphpre.intfb.h"
#include "ppinit.intfb.h"
#include "ppinitz.intfb.h"
#include "ctstartl.intfb.h"
#include "calc_geom_height.intfb.h"
#include "calc_geom_height_tl.intfb.h"
#include "calc_geom_height_ad.intfb.h"
#include "gpgeotl.intfb.h"
#include "gprcptl.intfb.h"
#include "gphpretl.intfb.h"
#include "ppinittl.intfb.h"
#include "ppinitztl.intfb.h"
#include "surf_inq.h"
#include "exchco.intfb.h"
#include "qneg.intfb.h"
#include "rousea.intfb.h"
#include "z0sea.intfb.h"
#include "exchco_vdf.intfb.h"
#include "surbound.intfb.h"
#include "surboundtl.intfb.h"
#include "z0seatl.intfb.h"
#include "exchco_vdftl.intfb.h"
#include "exchcotl.intfb.h"
#include "rouseatl.intfb.h"
#include "qnegtl.intfb.h"
#include "gprcpad.intfb.h"
#include "qnegad.intfb.h"
#include "gphpread.intfb.h"
#include "z0seaad.intfb.h"
#include "exchco_vdfad.intfb.h"
#include "ppinitad.intfb.h"
#include "exchcoad.intfb.h"
#include "gpgeoad.intfb.h"
#include "surboundad.intfb.h"
#include "ppinitza.intfb.h"
#include "ctstarad.intfb.h"
#include "rouseaad.intfb.h"

CONTAINS

! -------------------------------------------------------------
! Create and fill the structure - direct or TL version
!
! kdlen  - length of obs dimension in arrays
! kposm  - array of GOM IDs of these observations
! kobtype- observation type, used to determine if a GOM variable is available
!
! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_CREATE(YDEPHY,YDDIMF,YDML_PHY_MF,GP,G,KDLEN,KPOSM,KOBTYPE,YDVERT_GEOM,GP5)

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY , ONLY : TEPHY
USE YOMDIMF , ONLY : TDIMF
TYPE(TDIMF)         ,INTENT(INOUT) :: YDDIMF
TYPE(TEPHY)         ,INTENT(INOUT) :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(INOUT):: YDML_PHY_MF
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM),      INTENT(IN)    :: G
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPOSM(KDLEN)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE
TYPE(TVERTICAL_GEOM),INTENT(IN)    :: YDVERT_GEOM 
TYPE(TYPE_GOM_PLUS), OPTIONAL, INTENT(IN) :: GP5

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_create',0,ZHOOK_HANDLE)

CALL GOM_PLUS_DIM_ALLOC(YDDIMF,GP,G,KDLEN,KPOSM,KOBTYPE)
CALL ALLOC_COPY_VERTICAL_GEOM( GP%VGEOM, YDVERT_GEOM%YRVAB,  YDVERT_GEOM%YRVETA,YDVERT_GEOM%YRVFE) 
CALL GOM_PLUS_ZERO(GP) ! AJGDB why is this necessary? Came in with 43R1_v3 it seems. Niels?
CALL GOM_PLUS_FILL(YDEPHY,YDML_PHY_MF%YRPHY,GP,G,KPOSM,KOBTYPE)
IF (PRESENT(GP5)) THEN
  CALL GOM_PLUS_DERIVED_TL(YDEPHY,YDML_PHY_MF%YRPHY0,YDML_PHY_MF%YRPHY1,GP,GP5,KOBTYPE)
ELSE
  CALL GOM_PLUS_DERIVED(YDEPHY,YDML_PHY_MF%YRPHY0,YDML_PHY_MF%YRPHY1,GP,KOBTYPE)
ENDIF

IF (LHOOK) CALL DR_HOOK('gom_plus_create',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_CREATE

! -------------------------------------------------------------
! Create and fill the structure
!
! kdlen  - length of obs dimension in arrays
! kposm  - array of GOM IDs of these observations
! kobtype- observation type, used to determine if a GOM variable is available
!
! Adjoint is done in 2 calls: 1) with ld_alloc_only=.true. 2) with ld_alloc_only=.false.
!
! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_CREATE_AD(YDEPHY,YDDIMF,YDPHY0,YDPHY1,GP,G,KDLEN,KPOSM,KOBTYPE,&
  & GP5,YDVERT_GEOM,LD_ALLOC_ONLY)

USE YOEPHY , ONLY : TEPHY
USE YOMDIMF , ONLY : TDIMF
USE YOMPHY0 , ONLY : TPHY0
USE YOMPHY1 , ONLY : TPHY1
TYPE(TDIMF)         ,INTENT(INOUT) :: YDDIMF
TYPE(TEPHY)         ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY0)         ,INTENT(INOUT) :: YDPHY0
TYPE(TPHY1)         ,INTENT(INOUT) :: YDPHY1
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM),      INTENT(INOUT) :: G
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPOSM(KDLEN)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE
TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: GP5
TYPE(TVERTICAL_GEOM),INTENT(IN)    :: YDVERT_GEOM
LOGICAL,             INTENT(IN)    :: LD_ALLOC_ONLY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_create_ad',0,ZHOOK_HANDLE)

IF (LD_ALLOC_ONLY) THEN
  ! First call - set up and zero arrays to receive adjoints
  CALL GOM_PLUS_DIM_ALLOC(YDDIMF,GP,G,KDLEN,KPOSM,KOBTYPE)
  CALL ALLOC_COPY_VERTICAL_GEOM( GP%VGEOM, YDVERT_GEOM%YRVAB,  YDVERT_GEOM%YRVETA,YDVERT_GEOM%YRVFE) 
  CALL GOM_PLUS_ZERO(GP)
ELSE
  ! Second call - adjoint of gom plus; adjoints returned to goms.
  CALL GOM_PLUS_DERIVED_AD(YDEPHY,YDPHY0,YDPHY1,GP,GP5,KOBTYPE)
  CALL GOM_PLUS_FILL_AD(GP,G,KPOSM,KOBTYPE)
  CALL GOM_PLUS_ZERO(GP)
ENDIF

IF (LHOOK) CALL DR_HOOK('gom_plus_create_ad',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_CREATE_AD

! -------------------------------------------------------------
! (Create and fill the gom plus structure) - special behaviour for bgobs
! which fills the gom plus arrays itself but still needs
! to generate the "derived" stuff
! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_BGOBS(YDEPHY,YDPHY0,YDPHY1,GP,KOBTYPE,YDVERT_GEOM,GP5)

USE YOEPHY , ONLY : TEPHY
USE YOMPHY0 , ONLY : TPHY0
USE YOMPHY1 , ONLY : TPHY1
TYPE(TEPHY)         ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY0)         ,INTENT(INOUT) :: YDPHY0
TYPE(TPHY1)         ,INTENT(INOUT) :: YDPHY1
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE
TYPE(TVERTICAL_GEOM),INTENT(IN)    :: YDVERT_GEOM 
TYPE(TYPE_GOM_PLUS), OPTIONAL, INTENT(IN) :: GP5

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_bgobs',0,ZHOOK_HANDLE)

IF (PRESENT(GP5)) THEN
  CALL GOM_PLUS_DERIVED_TL(YDEPHY,YDPHY0,YDPHY1,GP,GP5,KOBTYPE)
ELSE
  CALL GOM_PLUS_DERIVED(YDEPHY,YDPHY0,YDPHY1,GP,KOBTYPE)
ENDIF

IF (LHOOK) CALL DR_HOOK('gom_plus_bgobs',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_BGOBS

! -------------------------------------------------------------
! Dimension the gom plus and call lower level routine to allocate.
! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_DIM_ALLOC(YDDIMF,GP,G,KDLEN,KPOSM,KOBTYPE)

USE YOMDIMF , ONLY : TDIMF
TYPE(TDIMF)         ,INTENT(INOUT) :: YDDIMF
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM), INTENT(IN)         :: G
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPOSM(KDLEN)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_create',0,ZHOOK_HANDLE)

! Determine dimensions from the GOM itself, not from global modules that should be private
GP%NPPM   = YRDIMF%NPPM ! (!!!should be private) used by ppinint and pp routines
GP%NDLEN  = KDLEN
GP%NFLEVG = GOM_NFLEVG(G) ! number of vertical levels
IF(KDLEN > 0) THEN
  IF(KPOSM(1)/=0) THEN
    ! number of horiz points in 2D goms, obtained from the GOMs
    ! Assume that nhoriz is constant within one set of obs (enforced by ecset.F90)
    GP%NHORIZ = GOM_NHORIZ(G,KPOSM(1))
  ELSE
    ! AJGDB hack to allow bgobs to call us with a fake kposm (all set to zero)
    GP%NHORIZ=1
  ENDIF
ELSE
  GP%NHORIZ=0
ENDIF
GP%NXYB=YYTXYB%NDIM !! again a sign of non-modular code

GP%MISSING_VALUE = GOM_MISSING_VALUE

! Currently, the following variables are only allocated when they are present in the GOMS. It is intended
! to make this fully automatic so that ALL variables coming from GOMS are only allocated if the
! GOM itself is available.
GP%NGEMS = 0
IF(GOM_IS_INTERPOLATED(G, GID%GHG,  KOBTYPE))       GP%NGEMS=GP%NGEMS+GOM_SUBVAR_NUMBER(G, GID%GHG)
IF(GOM_IS_INTERPOLATED(G, GID%AERO, KOBTYPE))       GP%NGEMS=GP%NGEMS+GOM_SUBVAR_NUMBER(G, GID%AERO)
IF(GOM_IS_INTERPOLATED(G, GID%CHEM_ASSIM, KOBTYPE)) GP%NGEMS=GP%NGEMS+GOM_SUBVAR_NUMBER(G, GID%CHEM_ASSIM)

GP%LSRG = ( GOM_IS_INTERPOLATED(G, GID%S, KOBTYPE)&
  & .OR. GOM_IS_INTERPOLATED(G, GID%R, KOBTYPE)&
  & .OR. GOM_IS_INTERPOLATED(G, GID%G, KOBTYPE))
GP%LPHYS = GOM_IS_INTERPOLATED(G, GID%PHYS, KOBTYPE)

CALL GOM_PLUS_ALLOC(GP, KDLEN, GP%NFLEVG, GP%NHORIZ, GP%NPPM, GP%NXYB, GP%LSRG, GP%LPHYS, GP%NGEMS)

IF (LHOOK) CALL DR_HOOK('gom_plus_dim_alloc',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DIM_ALLOC

! --------------------------------------------------------------
! Fill gom_plus from gom. This is intended to be called
! in both direct and TL cases, and to be ignorant of whether
! it is called for TL or direct usage.
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_FILL(YDEPHY,YDPHY,GP,G,KPOSM,KOBTYPE)

USE YOEPHY , ONLY : TEPHY
USE YOMPHY , ONLY : TPHY
TYPE(TEPHY)          ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY)           ,INTENT(INOUT) :: YDPHY
TYPE(TYPE_GOM_PLUS),  INTENT(INOUT) :: GP
TYPE(TYPE_GOM),       INTENT(IN)    :: G 
INTEGER(KIND=JPIM),   INTENT(IN)    :: KPOSM(GP%NDLEN)
INTEGER(KIND=JPIM),   INTENT(IN)    :: KOBTYPE

REAL(KIND=JPRB), DIMENSION(GP%NDLEN,GP%NHORIZ) :: ZCVH, ZTVH, ZCVL, ZTVL
REAL(KIND=JPRB) :: ZRTFREEZSICE, ZRVCOV(0:NVTYPES)
INTEGER(KIND=JPIM) :: JOBS, JHORIZ, IGEMS, IGEMS_START, ISUBVAR
LOGICAL :: LLGOT, LLGOT1, LLGOT2, LLGOT3

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_fill',0,ZHOOK_HANDLE)

IF(LECMWF) THEN
  ZRTFREEZSICE = 271.46_JPRB
  ! AJGDB it seems unfortunate that we need to check all these logicals before calling surf_inq()
  ! Surely that routine could be protected against calls when these things are untrue...
  IF (YRPHY%LMPHYS .OR. YREPHY%LEPHYS) THEN
    IF (YRPHY%LRAYFM15 .OR. .NOT. YRPHY%LRAY) THEN
      CALL SURF_INQ(YREPHY%YSURF,PRTFREEZSICE=ZRTFREEZSICE,PRVCOV=ZRVCOV)
    ENDIF
  ENDIF
ENDIF

DO JOBS = 1,GP%NDLEN

  ! Latitude/longitude
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%LAT, GP%LAT(JOBS,:))
  IF ((.NOT.LLGOT)) THEN
    CALL ABOR1('gom_plus: latitude undefined')
  ENDIF
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%LON, GP%LON(JOBS,:))
  IF ((.NOT.LLGOT)) THEN
    CALL ABOR1('gom_plus: longitude undefined')
  ENDIF

  ! orography
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%OROG, GP%OROG(JOBS,:))

  ! albedo 
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_ALBF, GP%AL(JOBS,:))

  ! lsm and sea ice 
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_LSM,  GP%LS(JOBS,:))
  IF (LECMWF) THEN
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_CI, GP%CI(JOBS,:))
  ELSE
    GP%CI(JOBS,:)=0.0_JPRB
    ! Old .not. ld_surf case: where(gp%ts(jobs,:) < zrtfreezsice) gp%ci(jobs,:) = 1._jprb - gp%ls(jobs,:)
    WHERE(GP%TS(JOBS,:) < ZRTFREEZSICE) GP%CI(JOBS,:) = 1._JPRB
  ENDIF

  ! AJGDB U10N, V10N, WS, TS, Z0, SN in preint/s used to have "set_missing=0.0" only in the TL
  ! AJGDB ultimately no-one should rely on this as in the future, where missing, the relevant gom_plus pointer 
  ! will be NULL
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%RR_T, GP%TS(JOBS,:), PSET_MISSING=0.0_JPRB)

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%SB_Q, GP%WS(JOBS,:), PSET_MISSING=0.0_JPRB)
  IF(.NOT.LLGOT) THEN
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%RR_W, GP%WS(JOBS,:), PSET_MISSING=0.0_JPRB)
  ENDIF

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%SG_F, GP%SN(JOBS,:), PSET_MISSING=0.0_JPRB)

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VD_10NU, GP%U10N(JOBS,:), PSET_MISSING=0.0_JPRB)
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VD_10NV, GP%V10N(JOBS,:), PSET_MISSING=0.0_JPRB)
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VD_UPD,  GP%UPD(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_Z0F,  GP%Z0(JOBS,:), PSET_MISSING=0.0_JPRB)
  IF (LECMWF) THEN
    ! AJGDB please, can't we agree on units????
    GP%Z0(JOBS,:)=GP%Z0(JOBS,:)/RG
  ENDIF

  GP%WL(JOBS,:) = 1.0_JPRB ! gom modernisation: this used to be done in the old cobs.f90 but seemed rather pointless

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_UCUR,  GP%U0(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_VCUR,  GP%V0(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%WS_CHAR,  GP%CHN(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%CL_TCLS,  GP%TCLS(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%CL_HUCLS, GP%HUCLS(JOBS,:))

  LLGOT = GOM_GET(G, KPOSM(JOBS),   GID%RR_T_OCEAN, GP%SST(JOBS,:)) 
  IF (.NOT.LLGOT) THEN
    ! surface temperature needs to be stored in psst5 whether rr_t_ocean
    ! (surf. temp. interpolated with lsm) is used or not
    GP%SST(JOBS,:)=GP%TS(JOBS,:)
  ENDIF

  IF (LECMWF) THEN
    ! Fudge veg, because it is only used for surbound, which does not reflect
    ! the ecmwf surface parameterization, anyhow. if it is needed for some
    ! more serious purpose, the arrays tvl,tvh,cvl,cvh should be ouput 
    ! AJGDB basically ECMWF should just send VEG through the GOMS rather
    ! than trying to fudge it here. At least fudge it in the model, not here!
    LLGOT  = GOM_GET(G, KPOSM(JOBS), GID%VF_CVH, ZCVH(JOBS,:)) 
    LLGOT1 = GOM_GET(G, KPOSM(JOBS), GID%VF_TVH, ZTVH(JOBS,:))
    LLGOT2 = GOM_GET(G, KPOSM(JOBS), GID%VF_CVL, ZCVL(JOBS,:))
    LLGOT3 = GOM_GET(G, KPOSM(JOBS), GID%VF_TVL, ZTVL(JOBS,:))
    IF(LLGOT.AND.LLGOT1.AND.LLGOT2.AND.LLGOT3) THEN
      GP%VEG(JOBS,:)=&
        & ZCVH(JOBS,:)*ZRVCOV(NINT(ZTVH(JOBS,:)))+&
        & ZCVL(JOBS,:)*ZRVCOV(NINT(ZTVL(JOBS,:)))  
    ELSE
      GP%VEG(JOBS,:)=0.0_JPRB
    ENDIF
  ELSE
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VF_VEG, GP%VEG(JOBS,:))
  ENDIF

! Fudge Veg COMPLETELY AND UTTERLY for OOPS and IFS without Physics 
  IF (L_OOPS .OR. (.NOT.YREPHY%LEPHYS)) THEN
      GP%VEG(JOBS,:)=0.0_JPRB
  END IF

  ! Canari land-surface variables from PPOBSAC (AJGDB) 
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VV_ARG, GP%ARG(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VV_HV,  GP%HV (JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VV_Z0H, GP%Z0H(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%VV_SAB, GP%WSI(JOBS,:))

  ! Canari snow stuff (?) from PPOBSN (AJGDB) Note that "SN" is already available
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%X2_PRWA, GP%RRR(JOBS,:))
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%X2_PRSN, GP%RSN(JOBS,:))

  ! surface pressure - presh processing is completed in "gom_plus_derived"
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%SP, GP%PRESH(JOBS,GP%NFLEVG,:))
  IF (.NOT.LLGOT) THEN
    CALL ABOR1('gom_plus: surface pressure undefined')
  ENDIF

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%U, GP%UF(JOBS,:,:))
  IF(.NOT. LLGOT) THEN
    IF(GOM_GET(G, KPOSM(JOBS), GID%UL, GP%UF(JOBS,GP%NFLEVG,:))) THEN
      ! This situation occurs for observations where interpolating
      ! the whole vertical profile would be a waste.
      DO JHORIZ=1,GP%NHORIZ
        GP%UF(JOBS,1:GP%NFLEVG-1,JHORIZ) = GP%UF(JOBS,GP%NFLEVG,JHORIZ)
      ENDDO
    ELSE
      CALL ABOR1('gom_plus: gp%uf undefined')
    ENDIF
  ENDIF

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%V, GP%VF(JOBS,1:GP%NFLEVG,:))
  IF(.NOT. LLGOT) THEN
    IF(GOM_GET(G, KPOSM(JOBS), GID%VL, GP%VF(JOBS,GP%NFLEVG,:))) THEN
      DO JHORIZ=1,GP%NHORIZ
        GP%VF(JOBS,1:GP%NFLEVG-1,JHORIZ) = GP%VF(JOBS,GP%NFLEVG,JHORIZ)
      ENDDO
    ELSE
      CALL ABOR1('gom_plus: gp%vf undefined')
    ENDIF
  ENDIF

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%T, GP%TF(JOBS,1:GP%NFLEVG,:))
  IF(.NOT. LLGOT) THEN
    IF(GOM_GET(G, KPOSM(JOBS), GID%TL, GP%TF(JOBS,GP%NFLEVG,:))) THEN
      DO JHORIZ=1,GP%NHORIZ
        GP%TF(JOBS,1:GP%NFLEVG-1,JHORIZ) = GP%TF(JOBS,GP%NFLEVG,JHORIZ)
      ENDDO
    ELSE
      CALL ABOR1('gom_plus: gp%tf undefined')
    ENDIF
  ENDIF

  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%Q, GP%QF(JOBS,1:GP%NFLEVG,:))
  IF(.NOT. LLGOT) THEN
    IF(GOM_GET(G, KPOSM(JOBS), GID%QL, GP%QF(JOBS,GP%NFLEVG,:))) THEN
      DO JHORIZ=1,GP%NHORIZ
        GP%QF(JOBS,1:GP%NFLEVG-1,JHORIZ) = GP%QF(JOBS,GP%NFLEVG,JHORIZ)
      ENDDO
    ELSE
      CALL ABOR1('gom_plus: gp%qf undefined')
    ENDIF
  ENDIF

  ! initialisation of ozone for rttov
  ! AJGDB gp%o3f(jobs,1:gp%nflevg,:) = 1.e-07 ! AJGDB this probably doesn't work as it will be overwritten...
  ! AJGDB let's see if this works - we need to tell later on (e.g. hradp_ml) if we have a valid O3 field or not:
  ! llgot = gom_get(g, kposm(jobs), gid%o3, gp%o3f(jobs,1:nflevg,:), pset_missing=0.0_jprb)
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%O3, GP%O3F(JOBS,1:GP%NFLEVG,:))

  ! AJGDB L,I,A were always set to 0 when missing in direct and TL case - this could be misleading and we 
  ! could try to remove it in the future. 
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%L, GP%CLWF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%I, GP%CIWF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)
  LLGOT = GOM_GET(G, KPOSM(JOBS), GID%A, GP%CCF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)

  IF (GOM_IS_INTERPOLATED(G, GID%S, KOBTYPE))&
    & LLGOT = GOM_GET(G, KPOSM(JOBS), GID%S, GP%CSWF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)

  IF (GOM_IS_INTERPOLATED(G, GID%R, KOBTYPE))&
    & LLGOT = GOM_GET(G, KPOSM(JOBS), GID%R, GP%CRWF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)

  IF (GOM_IS_INTERPOLATED(G, GID%G, KOBTYPE))&
    & LLGOT = GOM_GET(G, KPOSM(JOBS), GID%G, GP%CGWF(JOBS,1:GP%NFLEVG,:), PSET_MISSING=0.0_JPRB)

  ! AJGDB we should consider unifying some of these all-sky microwave variables with the above
  IF (GOM_IS_INTERPOLATED(G, GID%PHYS, KOBTYPE)) THEN
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 1, GP%CLWD(JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 2, GP%CIWD(JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 3, GP%CCD (JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 4, GP%RFL (JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 5, GP%SFL (JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 6, GP%CRFL(JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 7, GP%CSFL(JOBS,1:GP%NFLEVG,:))
    LLGOT = GOM_GET(G, KPOSM(JOBS), GID%PHYS, 8, GP%PFRC(JOBS,1:GP%NFLEVG,:))
  ENDIF

  IGEMS = 0
  IF(GOM_IS_INTERPOLATED(G, GID%GHG, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%GHG)
      IGEMS = IGEMS+1
      LLGOT = GOM_GET(G, KPOSM(JOBS), GID%GHG, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS))  
      GP%GEMS_TYPE(IGEMS) = GEMS_TYPE_GHG   
    ENDDO
    CALL GOM_SUBVAR_CODES_GET(G, GID%GHG, GP%GEMS_IGRIB(IGEMS_START:IGEMS)) 
  ENDIF

  IF(GOM_IS_INTERPOLATED(G, GID%AERO, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%AERO)
      IGEMS = IGEMS+1
      LLGOT = GOM_GET(G, KPOSM(JOBS), GID%AERO, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS))  
      GP%GEMS_TYPE(IGEMS) = GEMS_TYPE_AERO   
    ENDDO
    CALL GOM_SUBVAR_CODES_GET(G, GID%AERO, GP%GEMS_IGRIB(IGEMS_START:IGEMS)) 
  ENDIF

  IF(GOM_IS_INTERPOLATED(G, GID%CHEM_ASSIM, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%CHEM_ASSIM)
      IGEMS = IGEMS+1
      LLGOT = GOM_GET(G, KPOSM(JOBS), GID%CHEM_ASSIM, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS))  
      GP%GEMS_TYPE(IGEMS) = GEMS_TYPE_CHEM  
    ENDDO
    CALL GOM_SUBVAR_CODES_GET(G, GID%CHEM_ASSIM, GP%GEMS_IGRIB(IGEMS_START:IGEMS)) 
  ENDIF

ENDDO


IF (LHOOK) CALL DR_HOOK('gom_plus_fill',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_FILL

! --------------------------------------------------------------
! Fill gom_plus from gom 
! (in adjoint sense it is of course, fill gom from gom_plus)
!
! Not all variables available in the direct and TL have yet
! been added here; they will need to be if used in the future.
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_FILL_AD(GP,G,KPOSM,KOBTYPE)

TYPE(TYPE_GOM_PLUS),  INTENT(INOUT) :: GP
TYPE(TYPE_GOM),       INTENT(INOUT) :: G 
INTEGER(KIND=JPIM),   INTENT(IN)    :: KPOSM(GP%NDLEN)
INTEGER(KIND=JPIM),   INTENT(IN)    :: KOBTYPE

INTEGER(KIND=JPIM) :: JOBS
INTEGER(KIND=JPIM) :: IGEMS, IGEMS_START, ISUBVAR
LOGICAL :: LLSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_fill_ad',0,ZHOOK_HANDLE)

DO  JOBS = 1,GP%NDLEN

  ! AJGDB this is all horrible: 
  IF(LECMWF) GP%Z0(JOBS,:) = GP%Z0(JOBS,:)/RG

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%RR_T,    GP%TS(JOBS,:),   LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%VF_Z0F,  GP%Z0(JOBS,:),   LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%VD_10NU, GP%U10N(JOBS,:), LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%VD_10NV, GP%V10N(JOBS,:), LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%SB_Q,    GP%WS(JOBS,:),   LDSUM=.TRUE.)
  IF(.NOT.LLSET) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%RR_W,  GP%WS(JOBS,:),   LDSUM=.TRUE.)
  ENDIF
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%SG_F,    GP%SN(JOBS,:),   LDSUM=.TRUE.)

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%U, GP%UF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  IF(.NOT.LLSET) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%UL, SUM(GP%UF(JOBS,1:GP%NFLEVG,:),DIM=1), LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%V, GP%VF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  IF(.NOT.LLSET) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%VL, SUM(GP%VF(JOBS,1:GP%NFLEVG,:),DIM=1), LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%T, GP%TF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  IF(.NOT.LLSET) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%TL, SUM(GP%TF(JOBS,1:GP%NFLEVG,:),DIM=1), LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%Q, GP%QF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  IF(.NOT.LLSET) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%QL, SUM(GP%QF(JOBS,1:GP%NFLEVG,:),DIM=1), LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%O3, GP%O3F (JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%L,  GP%CLWF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%I,  GP%CIWF(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  LLSET = GOM_SET(G, KPOSM(JOBS), GID%A,  GP%CCF (JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)

  IGEMS = 0
  IF(GOM_IS_INTERPOLATED(G, GID%GHG, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%GHG)
      IGEMS = IGEMS+1
      LLSET = GOM_SET(G, KPOSM(JOBS), GID%GHG, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS), LDSUM=.TRUE.)  
    ENDDO
  ENDIF

  IF(GOM_IS_INTERPOLATED(G, GID%AERO, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%AERO)
      IGEMS = IGEMS+1
      LLSET = GOM_SET(G, KPOSM(JOBS), GID%AERO, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS), LDSUM=.TRUE.)  
    ENDDO
  ENDIF

  IF(GOM_IS_INTERPOLATED(G, GID%CHEM_ASSIM, KOBTYPE)) THEN
    IGEMS_START = IGEMS+1
    DO ISUBVAR = 1,GOM_SUBVAR_NUMBER(G, GID%CHEM_ASSIM)
      IGEMS = IGEMS+1
      LLSET = GOM_SET(G, KPOSM(JOBS), GID%CHEM_ASSIM, ISUBVAR, GP%GEMS(JOBS,1:GP%NFLEVG,:,IGEMS), LDSUM=.TRUE.)  
    ENDDO
  ENDIF

  IF (GOM_IS_INTERPOLATED(G, GID%PHYS, KOBTYPE)) THEN
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 1, GP%CLWD(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 2, GP%CIWD(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 3, GP%CCD (JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 4, GP%RFL (JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 5, GP%SFL (JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 6, GP%CRFL(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 7, GP%CSFL(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
    LLSET = GOM_SET(G, KPOSM(JOBS), GID%PHYS, 8, GP%PFRC(JOBS,1:GP%NFLEVG,:), LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(G, KPOSM(JOBS), GID%SP, GP%PRESH(JOBS,GP%NFLEVG,:), LDSUM=.TRUE.)

ENDDO


IF (LHOOK) CALL DR_HOOK('gom_plus_fill_ad',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_FILL_AD

! --------------------------------------------------------------
! Compute quantities derived from GOM variables
! AJGDB we have two options here: (a) keep the model isolated from the observation
! world and interpolate this stuff across in the GOMS and possible do vertical
! interpolation in the GOMS (at extra cost)  or (b) accept
! that we need to use model functions to manipulate model variables in a way
! consistent with the model, which is a key part of many osbervation operators.
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_DERIVED(YDEPHY,YDPHY0,YDPHY1,GP,KOBTYPE)

USE YOEPHY , ONLY : TEPHY
USE YOMPHY0 , ONLY : TPHY0
USE YOMPHY1 , ONLY : TPHY1
TYPE(TEPHY)          ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY0)          ,INTENT(INOUT) :: YDPHY0
TYPE(TPHY1)          ,INTENT(INOUT) :: YDPHY1
TYPE(TYPE_GOM_PLUS),  INTENT(INOUT) :: GP
INTEGER(KIND=JPIM),   INTENT(IN)    :: KOBTYPE

LOGICAL :: LLVDF5
INTEGER(KIND=JPIM) :: JHORIZ, JLEV
REAL(KIND=JPRB) :: ZAPHIH (GP%NDLEN,0:GP%NFLEVG,GP%NHORIZ) ! geopotential on model half levels for surface fields
REAL(KIND=JPRB) :: ZUF(GP%NDLEN),ZVF(GP%NDLEN),ZH10(GP%NDLEN)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_derived',0,ZHOOK_HANDLE)

DO JHORIZ = 1,GP%NHORIZ

  ! These lines are hopefully not needed at some stage.
  GP%APHI(:,:,JHORIZ) = 0.0_JPRB         ! Uninitialised otherwise
  GP%QN(:,:,JHORIZ) = 0.0_JPRB           ! Uninitialised otherwise

  ! AJGDB to bit-replicate existing code, no TL of this exists, though that is obviously wrong!
  ! (either L,I,A is never used in assimilation, not thoroughly tested, or there never are negative
  ! values in the direct)
  WHERE ( GP%CLWF(:,1:GP%NFLEVG,JHORIZ) < 0.0_JPRB) GP%CLWF(:,1:GP%NFLEVG,JHORIZ) = 0.0_JPRB
  WHERE ( GP%CIWF(:,1:GP%NFLEVG,JHORIZ) < 0.0_JPRB) GP%CIWF(:,1:GP%NFLEVG,JHORIZ) = 0.0_JPRB
  WHERE ( GP%CCF(:,1:GP%NFLEVG,JHORIZ) < 0.0_JPRB) GP%CCF(:,1:GP%NFLEVG,JHORIZ) = 0.0_JPRB

  GP%PRESH(:,GP%NFLEVG,JHORIZ) = EXP(GP%PRESH(:,GP%NFLEVG,JHORIZ))

  CALL GPHPRE(GP%NDLEN,GP%NFLEVG,1,GP%NDLEN,GP%VGEOM%YRVAB,GP%PRESH(:,:,JHORIZ),&
    & PXYB=GP%PXYB(:,:,:,JHORIZ), PRESF=GP%PRESF(:,:,JHORIZ))

  CALL GPRCP(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG, PQ=GP%QF(:,1:GP%NFLEVG,JHORIZ),&
    & PCP=GP%CP(:,:,JHORIZ), PR=GP%RF(:,:,JHORIZ), PKAP=GP%KAP(:,:,JHORIZ))

  ! geopotential calculation
  DO JLEV=0,GP%NFLEVG-1
    GP%GEOPH(:,JLEV,JHORIZ)=0.0_JPRB
  ENDDO
  GP%GEOPH(:,GP%NFLEVG,JHORIZ)=GP%OROG(:,JHORIZ)

  CALL GPGEO(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%GEOPH(:,:,JHORIZ),GP%GEOPF(:,:,JHORIZ),&
    & GP%TF(:,1:GP%NFLEVG,JHORIZ), GP%RF(:,:,JHORIZ),&
    & GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ), GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
    & GP%VGEOM)

  CALL CALC_GEOM_HEIGHT(GP%NDLEN, GP%NFLEVG, GP%LAT(:,JHORIZ),&
    & GP%GEOPF(:,:,JHORIZ),GP%PRESF(:,:,JHORIZ),GP%TF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%QF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%HGT(:,1:GP%NFLEVG,JHORIZ))

  ! compution of aux. arrays for vertical interpolations
  ! AJGDB some of tthis stuff may belong more logically in a pp-preparation routine

  ! vertical interpolations in p
  CALL PPINIT(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,GP%PRESH(:,:,JHORIZ),&
    & GP%PRESF(:,:,JHORIZ),GP%PXP(:,:,:,JHORIZ),GP%PXPD(:,:,:,JHORIZ))

  ! vertical interpolations in z
  CALL PPINITZ(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,GP%GEOPH(:,:,JHORIZ),&
    & GP%GEOPF(:,:,JHORIZ),GP%PXZ(:,:,:,JHORIZ),GP%PXZD(:,:,:,JHORIZ))

  ! compute t* and t0
  CALL CTSTAR(GP%NDLEN,1,GP%NDLEN,&
    & GP%TF(:,NLEXTRAP,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),&
    & GP%PRESF(:,NLEXTRAP,JHORIZ),GP%OROG(:,JHORIZ),&
    & GP%TSTAR(:,JHORIZ),GP%T0(:,JHORIZ))

ENDDO

DO JHORIZ = 1,GP%NHORIZ

  ! AJGDB I don't understand why the surface operators need their own mutant
  ! geopotential, but OK, we might as well make it:
  ZAPHIH(:,GP%NFLEVG,JHORIZ)=0.0_JPRB
  CALL GPGEO(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,ZAPHIH(:,:,JHORIZ),GP%APHI(:,:,JHORIZ),&
    & GP%TF(:,1:GP%NFLEVG,JHORIZ),GP%RF(:,:,JHORIZ),&
    & GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ), GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
    & GP%VGEOM)

ENDDO

! AJGDB more exceptionalism - we shouldn't need to check all these logicals...
IF (LECMWF .OR. (.NOT. LCACHMT)) THEN

  ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
  ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
  ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
  ! not just make it universally available?
  LLVDF5=.FALSE.
  LLVDF5=(LVDFTRAJ.AND.(KOBTYPE == NSCATT)) ! currently, limited usage to scatt data

  DO JHORIZ = 1,GP%NHORIZ

    ! correct for ocean current
    IF (YREPHY%LECURR) THEN
      ZUF=GP%UF(:,GP%NFLEVG,JHORIZ)-GP%U0(:,JHORIZ)
      ZVF=GP%VF(:,GP%NFLEVG,JHORIZ)-GP%V0(:,JHORIZ)
    ELSE
      ZUF=GP%UF(:,GP%NFLEVG,JHORIZ)
      ZVF=GP%VF(:,GP%NFLEVG,JHORIZ)
    ENDIF

    ! compute the roughness length over sea
    IF (.NOT.LECMWF) THEN
      CALL ROUSEA(GP%NDLEN,1,GP%NDLEN,GP%APHI(:,GP%NFLEVG,JHORIZ),&
        & GP%UF(:,GP%NFLEVG,JHORIZ),GP%VF(:,GP%NFLEVG,JHORIZ),GP%LS(:,JHORIZ),GP%Z0(:,JHORIZ))  
    ENDIF
    IF (LLVDF5) THEN
      ZH10(1:GP%NDLEN)=10.0_JPRB*RG
      CALL Z0SEA(GP%NDLEN,1,GP%NDLEN,ZH10(:),&
        & GP%U10N(:,JHORIZ),GP%V10N(:,JHORIZ),GP%LS(:,JHORIZ),GP%CHN(:,JHORIZ),GP%Z0(:,JHORIZ))  
    ENDIF

    ! new thermodynamic variable and boundary conditions.
    CALL QNEG(GP%NDLEN,1,GP%NDLEN,GP%QF(:,GP%NFLEVG,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ))
    CALL SURBOUND(&
      & YDEPHY,YDPHY1,GP%NDLEN,1,GP%NDLEN,&
      & GP%APHI(:,GP%NFLEVG,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),&
      & GP%TS(:,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),&
      & GP%WS(:,JHORIZ),GP%VEG(:,JHORIZ),GP%WL(:,JHORIZ),&
      & GP%SN(:,JHORIZ),GP%LS(:,JHORIZ),&
      & GP%ES(:,JHORIZ),GP%CPTGZ(:,JHORIZ),GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),GP%CPTS(:,JHORIZ))

    ! computation of the modified roughness lengths.
    IF (LLVDF5) THEN
      CALL EXCHCO_VDF(GP%NDLEN,1,GP%NDLEN,&
        & ZUF(:),ZVF(:),GP%U10N(:,JHORIZ),GP%V10N(:,JHORIZ),&
        & GP%APHI(:,GP%NFLEVG,JHORIZ),GP%Z0(:,JHORIZ),&
        & GP%RI(:,JHORIZ),GP%BN(:,JHORIZ),GP%BM(:,JHORIZ))
    ELSE
      CALL EXCHCO(&
        & YDPHY0,GP%NDLEN,1,GP%NDLEN,&
        & GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),&
        & GP%APHI(:,GP%NFLEVG,JHORIZ),ZAPHIH(:,GP%NFLEVG,JHORIZ),GP%RF(:,GP%NFLEVG,JHORIZ),&
        & GP%TS(:,JHORIZ),ZUF(:),ZVF(:),GP%Z0(:,JHORIZ),GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),&
        & GP%RI(:,JHORIZ),GP%BN(:,JHORIZ),GP%BM(:,JHORIZ),GP%BH(:,JHORIZ))
    ENDIF

  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('gom_plus_derived',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DERIVED

! --------------------------------------------------------------
! Compute quantities derived from GOM variables - TL
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_DERIVED_TL(YDEPHY,YDPHY0,YDPHY1,GP,GP5,KOBTYPE)
 
USE YOEPHY , ONLY : TEPHY
USE YOMPHY0 , ONLY : TPHY0
USE YOMPHY1 , ONLY : TPHY1
TYPE(TEPHY)         ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY0)         ,INTENT(INOUT) :: YDPHY0
TYPE(TPHY1)         ,INTENT(INOUT) :: YDPHY1
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: GP5
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE

LOGICAL :: LLVDF5
LOGICAL :: LLUN5(GP%NDLEN) ! Allow perturbations in UN10
INTEGER(KIND=JPIM) :: JHORIZ, JLEV
REAL(KIND=JPRB), DIMENSION(GP%NDLEN,0:GP%NFLEVG) :: ZAPHIH, ZAPHIH5 ! geopotential for surface fields
REAL(KIND=JPRB), DIMENSION(GP%NDLEN,GP%NFLEVG) :: ZAPHIF5  
REAL(KIND=JPRB), DIMENSION(GP%NDLEN) :: ZUF,ZVF,ZH10,ZUF5,ZVF5,ZH105

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_derived_tl',0,ZHOOK_HANDLE)

DO JHORIZ=1,GP%NHORIZ

  ! AJGDB to bit-replicate prior code, no TL of this direct code exists, though that is obviously wrong!
  ! (either L,I,A is never used in assimilation, not thoroughly tested, or there never are negative 
  ! values in the direct)
  !where ( gp%clwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%clwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  !where ( gp%ciwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ciwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  !where ( gp%ccf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ccf(:,1:gp%nflevg,jhoriz) = 0.0_jprb

  GP%PRESH(:,GP%NFLEVG,JHORIZ) = GP5%PRESH(:,GP%NFLEVG,JHORIZ)*GP%PRESH(:,GP%NFLEVG,JHORIZ)

CALL GPHPRETL(GP%NDLEN,GP%NFLEVG,1,GP%NDLEN,GP%VGEOM%YRVAB,GP%PRESH(:,:,JHORIZ),GP5%PRESH(:,:,JHORIZ),&
    & PXYB=GP%PXYB(:,:,:,JHORIZ),PXYB5=GP5%PXYB(:,:,:,JHORIZ),PRESF=GP%PRESF(:,:,JHORIZ))

  CALL GPRCPTL (GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,PQ=GP%QF(:,1:GP%NFLEVG,JHORIZ),&
              &PCP=GP%CP(:,:,JHORIZ),PR=GP%RF(:,:,JHORIZ),PKAP=GP%KAP(:,:,JHORIZ),&
              &PCP5=GP5%CP(:,:,JHORIZ),PR5=GP5%RF(:,:,JHORIZ))

  ! geop. calculation
  DO JLEV=0,GP%NFLEVG
    GP%GEOPH(1:GP%NDLEN,JLEV,JHORIZ)=0.0_JPRB
  ENDDO

  CALL GPGEOTL (GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,&
    & GP%GEOPH(:,:,JHORIZ),GP%GEOPF(:,:,JHORIZ),&
    & GP%TF(:,1:GP%NFLEVG,JHORIZ),GP%RF(:,:,JHORIZ),&
    & GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
    & GP5%TF(:,1:GP%NFLEVG,JHORIZ),GP5%RF(:,:,JHORIZ),&
    & GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),GP%VGEOM)

  CALL CALC_GEOM_HEIGHT_TL(GP%NDLEN, GP%NFLEVG, GP5%LAT(:,JHORIZ),&
    & GP%GEOPF(:,:,JHORIZ),GP%PRESF(:,:,JHORIZ),GP%TF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%QF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%HGT(:,1:GP%NFLEVG,JHORIZ),&
    & GP5%GEOPF(:,:,JHORIZ),GP5%PRESF(:,:,JHORIZ),GP5%TF(:,1:GP%NFLEVG,JHORIZ),&
    & GP5%QF(:,1:GP%NFLEVG,JHORIZ))

  ! compution of aux. arrays for vertical interpolations

  ! vertical interpolations in p
  CALL PPINITTL (GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,GP%PRESH(:,:,JHORIZ),GP%PRESF(:,:,JHORIZ),&
    & GP%PXP(:,:,:,JHORIZ),GP%PXPD(:,:,:,JHORIZ),GP5%PRESH(:,:,JHORIZ),GP5%PRESF(:,:,JHORIZ),&
    & GP5%PXP(:,:,:,JHORIZ))

  ! vertical interpolations in z
  CALL PPINITZTL (GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,&
    & GP%GEOPH(:,:,JHORIZ),GP%GEOPF(:,:,JHORIZ),&
    & GP%PXZ(:,:,:,JHORIZ),GP%PXZD(:,:,:,JHORIZ),&
    & GP5%PXZ(:,:,:,JHORIZ))  

  ! compute t* and t0
  CALL CTSTARTL (GP%NDLEN,1,GP%NDLEN,&
    & GP%TF(:,NLEXTRAP,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),GP%PRESF(:,NLEXTRAP,JHORIZ),&
    & GP%TSTAR(:,JHORIZ),GP%T0(:,JHORIZ),&
    & GP5%TF(:,NLEXTRAP,JHORIZ),GP5%PRESH(:,GP%NFLEVG,JHORIZ),&
    & GP5%PRESF(:,NLEXTRAP,JHORIZ))  

ENDDO

! AJGDB more exceptionalism - we shouldn't need to check all these logicals...
IF(LECMWF .OR. (.NOT. LCACHMT)) THEN

  ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
  ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
  ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
  ! not just make it universally available?
  LLVDF5=.FALSE.
  LLVDF5=(LVDFTRAJ.AND.(KOBTYPE == NSCATT)) ! currently, limited usage to scatt data

  DO JHORIZ=1,GP%NHORIZ

    ! AJGDB that extra surface geop. calculation again. Is this really necessary given what we do above?
    ZAPHIH5(:,GP%NFLEVG)=0.0_JPRB
    ZAPHIH (:,GP%NFLEVG)=0.0_JPRB
    ZAPHIF5 (:,GP%NFLEVG)=0.0_JPRB ! zaphih5 needs to be recomputed; gp5 is IN only
    CALL GPGEO(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,ZAPHIH5(:,:),ZAPHIF5(:,:),&
      & GP5%TF(:,1:GP%NFLEVG,JHORIZ),GP5%RF(:,:,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),&
      & GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
      & GP%VGEOM)
    CALL GPGEOTL(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,&
      & ZAPHIH(:,:),GP%APHI(:,:,JHORIZ),&
      & GP%TF(:,1:GP%NFLEVG,JHORIZ),GP%RF(:,:,JHORIZ),GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),&
      & GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),GP5%TF(:,1:GP%NFLEVG,JHORIZ),GP5%RF(:,:,JHORIZ),&
      & GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),GP%VGEOM)  
    ! correct for ocean current
    IF (YREPHY%LECURR) THEN
      ZUF5=GP5%UF(:,GP%NFLEVG,JHORIZ)-GP5%U0(:,JHORIZ)
      ZVF5=GP5%VF(:,GP%NFLEVG,JHORIZ)-GP5%V0(:,JHORIZ)
    ELSE
      ZUF5=GP5%UF(:,GP%NFLEVG,JHORIZ)
      ZVF5=GP5%VF(:,GP%NFLEVG,JHORIZ)
    ENDIF
    ZUF=GP%UF(:,GP%NFLEVG,JHORIZ)
    ZVF=GP%VF(:,GP%NFLEVG,JHORIZ)

    ! compute the roughness length over sea
    IF(.NOT.LECMWF) THEN
      CALL ROUSEATL(GP%NDLEN,1,GP%NDLEN,&
        & GP5%APHI(:,GP%NFLEVG,JHORIZ),GP5%UF(:,GP%NFLEVG,JHORIZ),GP5%VF(:,GP%NFLEVG,JHORIZ),GP5%LS(:,JHORIZ),&
        & GP%APHI (:,GP%NFLEVG,JHORIZ),GP%UF (:,GP%NFLEVG,JHORIZ),GP%VF (:,GP%NFLEVG,JHORIZ),&
        & GP%Z0(:,JHORIZ))  
    ENDIF
    IF (LLVDF5) THEN
      ZH105=10.0_JPRB*RG
      ZH10 = 0.0_JPRB
      CALL Z0SEATL(GP%NDLEN,1,GP%NDLEN,&
        & ZH105,GP5%U10N(:,JHORIZ),GP5%V10N(:,JHORIZ),GP5%LS(:,JHORIZ),GP5%CHN(:,JHORIZ),&
        & ZH10 ,GP%U10N(:,JHORIZ) ,GP%V10N(:,JHORIZ),&
        & GP%Z0(:,JHORIZ))
    ENDIF

    ! new thermodynamic variable and boundary conditions.
    CALL QNEGTL(GP%NDLEN,1,GP%NDLEN,GP5%QF(:,GP%NFLEVG,JHORIZ),GP%QF(:,GP%NFLEVG,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ))
    CALL SURBOUNDTL(YDEPHY,YDPHY1,GP%NDLEN,1,GP%NDLEN,&
      & GP5%QN(:,GP%NFLEVG,JHORIZ),GP5%TF(:,GP%NFLEVG,JHORIZ),GP5%TS(:,JHORIZ),GP5%PRESH(:,GP%NFLEVG,JHORIZ),&
      & GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),GP%TS(:,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),&
      & GP%APHI(:,GP%NFLEVG,JHORIZ),&
      & GP5%WS(:,JHORIZ),GP5%VEG(:,JHORIZ),GP5%WL(:,JHORIZ),GP5%SN(:,JHORIZ),GP5%LS(:,JHORIZ),&
      & GP%WS(:,JHORIZ),GP%VEG(:,JHORIZ),GP%WL(:,JHORIZ),GP%SN(:,JHORIZ),&
      & GP5%ES(:,JHORIZ),GP5%WET(:,JHORIZ),GP5%QS(:,JHORIZ),&
      & GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),GP%CPTGZ(:,JHORIZ),GP%CPTS(:,JHORIZ))

    ! computation of the modified roughness lengths.
    IF(LLVDF5) THEN
      IF(ANY(GP5%UPD(:,JHORIZ)==GOM_MISSING_VALUE)) THEN
        LLUN5=.FALSE.
      ELSE
        LLUN5=LVDFMIN.AND.(GP5%UPD(:,JHORIZ) > 0.5_JPRB)
      ENDIF
      CALL EXCHCO_VDFTL(GP%NDLEN,1,GP%NDLEN,LLUN5,&
        & ZUF5,ZVF5,GP5%U10N(:,JHORIZ),GP5%V10N(:,JHORIZ),&
        & GP5%APHI(:,GP%NFLEVG,JHORIZ),GP5%Z0(:,JHORIZ),&
        & ZUF,ZVF,GP%U10N(:,JHORIZ) ,GP%V10N(:,JHORIZ) ,&
        & GP%APHI (:,GP%NFLEVG,JHORIZ),GP%Z0(:,JHORIZ) ,&
        & GP%BN(:,JHORIZ) ,GP%BM(:,JHORIZ))
    ELSE
      CALL EXCHCOTL(YDPHY0,GP%NDLEN,1,GP%NDLEN,&
        & GP5%QN(:,GP%NFLEVG,JHORIZ),GP5%TF(:,GP%NFLEVG,JHORIZ),&
        & GP5%APHI(:,GP%NFLEVG,JHORIZ),ZAPHIH5(:,GP%NFLEVG),GP5%RF(:,GP%NFLEVG,JHORIZ),&
        & GP5%TS(:,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),&
        & GP%APHI(:,GP%NFLEVG,JHORIZ),ZAPHIH(:,GP%NFLEVG),GP%RF(:,GP%NFLEVG,JHORIZ),GP%TS(:,JHORIZ),&
        & ZUF5,ZVF5,GP5%Z0(:,JHORIZ),&
        & ZUF,ZVF,GP%Z0(:,JHORIZ),&
        & GP5%WET(:,JHORIZ),GP5%QS(:,JHORIZ),&
        & GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),&
        & GP5%RI(:,JHORIZ),&
        & GP%BN(:,JHORIZ),GP%BM(:,JHORIZ),GP%BH(:,JHORIZ))
    ENDIF

  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('gom_plus_derived_tl',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DERIVED_TL

! --------------------------------------------------------------
! Compute quantities derived from GOM variables - Adjoint
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_DERIVED_AD(YDEPHY,YDPHY0,YDPHY1,GP,GP5,KOBTYPE)

USE YOEPHY , ONLY : TEPHY
USE YOMPHY0 , ONLY : TPHY0
USE YOMPHY1 , ONLY : TPHY1
TYPE(TEPHY)         ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY0)         ,INTENT(INOUT) :: YDPHY0
TYPE(TPHY1)         ,INTENT(INOUT) :: YDPHY1
TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: GP5
INTEGER(KIND=JPIM),  INTENT(IN)    :: KOBTYPE

LOGICAL :: LLVDF5
LOGICAL :: LLUN5(GP%NDLEN) ! Allow perturbations in UN10
INTEGER(KIND=JPIM) :: JHORIZ, JLEV
REAL(KIND=JPRB), DIMENSION(GP%NDLEN,0:GP%NFLEVG) :: ZAPHIH, ZAPHIH5 ! geopotential on model levels for surface fields
REAL(KIND=JPRB), DIMENSION(GP%NDLEN,GP%NFLEVG) :: ZAPHIF5  
REAL(KIND=JPRB), DIMENSION(GP%NDLEN) :: ZUF,ZVF,ZH10,ZUF5,ZVF5,ZH105,ZQS,ZWET

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_derived_ad',0,ZHOOK_HANDLE)

IF(LECMWF .OR. (.NOT. LCACHMT)) THEN

  ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
  ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
  ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
  ! not just make it universally available?
  LLVDF5=.FALSE.
  LLVDF5=(LVDFTRAJ.AND.(KOBTYPE == NSCATT)) ! currently, limited usage to scatt data

  DO JHORIZ=1,GP%NHORIZ

    ZQS (1:GP%NDLEN)=0.0_JPRB
    ZWET(1:GP%NDLEN)=0.0_JPRB
    ZUF (1:GP%NDLEN)=0.0_JPRB
    ZVF (1:GP%NDLEN)=0.0_JPRB
    ZH10(1:GP%NDLEN)=0.0_JPRB
    ZAPHIH5(1:GP%NDLEN,GP%NFLEVG)=0.0_JPRB
    ZAPHIH(1:GP%NDLEN,0:GP%NFLEVG)=0.0_JPRB
    ZAPHIF5(1:GP%NDLEN,GP%NFLEVG)=0.0_JPRB

    ! Correct for ocean current
    IF (YREPHY%LECURR) THEN
      ZUF5(1:GP%NDLEN)=GP5%UF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)-GP5%U0(1:GP%NDLEN,JHORIZ)
      ZVF5(1:GP%NDLEN)=GP5%VF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)-GP5%V0(1:GP%NDLEN,JHORIZ)
    ELSE
      ZUF5(1:GP%NDLEN)=GP5%UF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)
      ZVF5(1:GP%NDLEN)=GP5%VF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)
    ENDIF

    CALL GPGEO(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,ZAPHIH5(:,:),ZAPHIF5(:,:),&
      & GP5%TF(:,1:GP%NFLEVG,JHORIZ),GP5%RF(:,:,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),&
      & GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
      &GP%VGEOM)

    ! Thermodynamic variables and drag coefficients
    IF(LLVDF5) THEN
      IF(ANY(GP5%UPD(:,JHORIZ)==GOM_MISSING_VALUE)) THEN
        LLUN5=.FALSE.
      ELSE
        LLUN5=LVDFMIN.AND.(GP5%UPD(:,JHORIZ) > 0.5_JPRB)
      ENDIF
      CALL EXCHCO_VDFAD(GP%NDLEN,1,GP%NDLEN,LLUN5,&
        & ZUF5,ZVF5,GP5%U10N(:,JHORIZ),GP5%V10N(:,JHORIZ),&
        & ZAPHIF5(:,GP%NFLEVG),GP5%Z0(:,JHORIZ),&
        & ZUF,ZVF,GP%U10N(:,JHORIZ) ,GP%V10N(:,JHORIZ) ,&
        & GP%APHI (:,GP%NFLEVG,JHORIZ),GP%Z0(:,JHORIZ) ,&
        & GP%BN(:,JHORIZ) ,GP%BM(:,JHORIZ))
    ELSE
      CALL EXCHCOAD(YDPHY0,GP%NDLEN,1,GP%NDLEN,&
        & GP5%QN(:,GP%NFLEVG,JHORIZ),GP5%TF(:,GP%NFLEVG,JHORIZ),&
        & ZAPHIF5(:,GP%NFLEVG),ZAPHIH5(:,GP%NFLEVG),GP5%RF(:,GP%NFLEVG,JHORIZ),&
        & GP5%TS(:,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),&
        & GP%APHI(:,GP%NFLEVG,JHORIZ),ZAPHIH(:,GP%NFLEVG),GP%RF(:,GP%NFLEVG,JHORIZ),GP%TS(:,JHORIZ),&
        & ZUF5(:),ZVF5(:),GP5%Z0(:,JHORIZ),&
        & GP%UF(:,GP%NFLEVG,JHORIZ),GP%VF(:,GP%NFLEVG,JHORIZ),GP%Z0(:,JHORIZ),&
        & GP5%WET(:,JHORIZ),GP5%QS(:,JHORIZ),&
        & GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),&
        & GP5%RI(:,JHORIZ),&
        & GP%BN(:,JHORIZ),GP%BM(:,JHORIZ),GP%BH(:,JHORIZ))
    ENDIF

    CALL SURBOUNDAD(YDEPHY,YDPHY1,GP%NDLEN,1,GP%NDLEN,&
      & GP5%QN(:,GP%NFLEVG,JHORIZ),GP5%TF(:,GP%NFLEVG,JHORIZ),GP5%TS(:,JHORIZ),GP5%PRESH(:,GP%NFLEVG,JHORIZ),&
      & GP%QN(:,GP%NFLEVG,JHORIZ),GP%TF(:,GP%NFLEVG,JHORIZ),GP%TS(:,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),&
      & GP%APHI(:,GP%NFLEVG,JHORIZ),&
      & GP5%WS(:,JHORIZ),GP5%VEG(:,JHORIZ),GP5%WL(:,JHORIZ),GP5%SN(:,JHORIZ),GP5%LS(:,JHORIZ),&
      & GP%WS(:,JHORIZ),GP%VEG(:,JHORIZ),GP%WL(:,JHORIZ),GP%SN(:,JHORIZ),&
      & GP5%ES(:,JHORIZ),GP5%WET(:,JHORIZ),GP5%QS(:,JHORIZ),&
      & GP%WET(:,JHORIZ),GP%QS(:,JHORIZ),&
      & GP%CPTGZ(:,JHORIZ),GP%CPTS(:,JHORIZ))

    CALL QNEGAD(GP%NDLEN,1,GP%NDLEN,GP5%QF(:,GP%NFLEVG,JHORIZ),GP%QF(:,GP%NFLEVG,JHORIZ),GP%QN(:,GP%NFLEVG,JHORIZ))

    ! Adjoint of the roughness length over sea
    IF(.NOT.LECMWF) THEN
      CALL ROUSEAAD(GP%NDLEN,1,GP%NDLEN,&
        & ZAPHIF5(:,GP%NFLEVG),GP5%UF(:,GP%NFLEVG,JHORIZ),GP5%VF(:,GP%NFLEVG,JHORIZ),GP5%LS(:,JHORIZ),&
        & GP%APHI(:,GP%NFLEVG,JHORIZ),GP%UF(:,GP%NFLEVG,JHORIZ),GP%VF(:,GP%NFLEVG,JHORIZ),&
        & GP%Z0(:,JHORIZ))  
    ENDIF
    IF (LLVDF5) THEN
      ZH105(1:GP%NDLEN)=10.0_JPRB*RG
      CALL Z0SEAAD(GP%NDLEN,1,GP%NDLEN,&
        & ZH105,GP5%U10N(:,JHORIZ),GP5%V10N(:,JHORIZ),GP5%LS(:,JHORIZ),GP5%CHN(:,JHORIZ),&
        & ZH10,GP%U10N(:,JHORIZ),GP%V10N(:,JHORIZ) ,&
        & GP%Z0(:,JHORIZ))  
      ZH10 (1:GP%NDLEN)= 0.0_JPRB
    ENDIF

    ! Correct for ocean current
    ! AJGDB I am suspicious this (copied from old preint routines) is not TL/AD correct,
    ! or is at least confusing - see the TL equivalent is keyed on lecurr.
    IF (LLVDF5) THEN
      GP%UF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)=GP%UF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)+ZUF(1:GP%NDLEN)
      GP%VF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)=GP%VF(1:GP%NDLEN,GP%NFLEVG,JHORIZ)+ZVF(1:GP%NDLEN)
    ENDIF

    ! Adjoint of of geopotential on model levels
    CALL GPGEOAD(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,ZAPHIH,GP%APHI(:,:,JHORIZ),&!! olivier
      & GP%TF(:,1:GP%NFLEVG,JHORIZ),GP%RF(:,:,JHORIZ),&
      & GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),GP5%TF(:,1:GP%NFLEVG,JHORIZ),&
      & GP5%RF(:,:,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),GP%VGEOM)  

  ENDDO
ENDIF

DO JHORIZ=1,GP%NHORIZ

  CALL CTSTARAD(GP%NDLEN,1,GP%NDLEN,&
    & GP%TF(:,NLEXTRAP,JHORIZ),GP%PRESH(:,GP%NFLEVG,JHORIZ),GP%PRESF(:,NLEXTRAP,JHORIZ),&
    & GP%TSTAR(:,JHORIZ),GP%T0(:,JHORIZ),&
    & GP5%TF(:,NLEXTRAP,JHORIZ),GP5%PRESH(:,GP%NFLEVG,JHORIZ),&
    & GP5%PRESF(:,NLEXTRAP,JHORIZ))  

  CALL PPINITZA(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,&
    & GP%GEOPH(:,:,JHORIZ),GP%GEOPF(:,:,JHORIZ),&
    & GP%PXZ(:,:,:,JHORIZ),GP%PXZD(:,:,:,JHORIZ),&
    & GP5%PXZ(:,:,:,JHORIZ))  

  CALL PPINITAD(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,GP%NPPM,GP%PRESH(:,:,JHORIZ),GP%PRESF(:,:,JHORIZ),&
    & GP%PXP(:,:,:,JHORIZ),GP%PXPD(:,:,:,JHORIZ),GP5%PRESH(:,:,JHORIZ),GP5%PRESF(:,:,JHORIZ),&
    & GP5%PXP(:,:,:,JHORIZ))

  CALL CALC_GEOM_HEIGHT_AD(GP%NDLEN, GP%NFLEVG, GP5%LAT(:,JHORIZ),&
    & GP%GEOPF(:,:,JHORIZ),GP%PRESF(:,:,JHORIZ),GP%TF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%QF(:,1:GP%NFLEVG,JHORIZ),&
    & GP%HGT(:,1:GP%NFLEVG,JHORIZ),&
    & GP5%GEOPF(:,:,JHORIZ),GP5%PRESF(:,:,JHORIZ),GP5%TF(:,1:GP%NFLEVG,JHORIZ),&
    & GP5%QF(:,1:GP%NFLEVG,JHORIZ))

  CALL GPGEOAD(GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,&
    & GP%GEOPH(:,:,JHORIZ),GP%GEOPF(:,:,JHORIZ),&
    & GP%TF(:,1:GP%NFLEVG,JHORIZ),GP%RF(:,:,JHORIZ),&
    & GP%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ),&
    & GP5%TF(:,1:GP%NFLEVG,JHORIZ),GP5%RF(:,:,JHORIZ),&
    & GP5%PXYB(:,:,YYTXYB%M_LNPR,JHORIZ),GP5%PXYB(:,:,YYTXYB%M_ALPH,JHORIZ), GP%VGEOM)

  CALL GPRCPAD (GP%NDLEN,1,GP%NDLEN,GP%NFLEVG,PQ=GP%QF(:,1:GP%NFLEVG,JHORIZ),&
    & PCP=GP%CP(:,:,JHORIZ),PR=GP%RF(:,:,JHORIZ),&
    & PKAP=GP%KAP(:,:,JHORIZ),PCP5=GP5%CP(:,:,JHORIZ),PR5=GP5%RF(:,:,JHORIZ))

  CALL GPHPREAD(GP%NDLEN,GP%NFLEVG,1,GP%NDLEN,GP%VGEOM%YRVAB,GP%PRESH(:,:,JHORIZ),GP5%PRESH(:,:,JHORIZ),&!! olivier
    & PXYB=GP%PXYB(:,:,:,JHORIZ),PXYB5=GP5%PXYB(:,:,:,JHORIZ),PRESF=GP%PRESF(:,:,JHORIZ))

  GP%PRESH(:,GP%NFLEVG,JHORIZ)=GP5%PRESH(:,GP%NFLEVG,JHORIZ)*GP%PRESH(:,GP%NFLEVG,JHORIZ)

ENDDO

IF (LHOOK) CALL DR_HOOK('gom_plus_derived_ad',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DERIVED_AD

! -------------------------------------------------------------
! Allocate memory

! AJGDB allocate everything, just like in hop where these were automatic variables
! for the future we might want only to allocate what we need, looking at
! the GOM first.

! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_ALLOC(GP, KDLEN, KFLEVG, KHORIZ, KPPM, KXYB, &
 & LDSRG, LDPHYS, KGEMS)

TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLEN, KFLEVG, KHORIZ, KPPM, KXYB
LOGICAL, INTENT(IN)                :: LDSRG, LDPHYS
INTEGER(KIND=JPIM), INTENT(IN)     :: KGEMS 

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: INSFC, INUA0, INUA1, INPPVAR

IF (LHOOK) CALL DR_HOOK('gom_plus_alloc',0,ZHOOK_HANDLE)

! Always attempt to deallocate first, as the gom_plus can be re-used multiple times
! in the kset loop. AJGDB: future performance saving: _reuse_ storage if at all 
! possible
CALL GOM_PLUS_DESTROY(GP)

! Number of components must be managed manually by people adding new
! fields to the gom_plus: (AJGDB - all this could be done more elegantly 
! and safely in future using "fields" code to manage these pointers)
INSFC = 38
ALLOCATE(GP%STORE_SFC(KDLEN, KHORIZ, INSFC))

GP%OROG => GP%STORE_SFC(:,:,1)
GP%AL   => GP%STORE_SFC(:,:,2)
GP%TSTAR=> GP%STORE_SFC(:,:,3)
GP%T0   => GP%STORE_SFC(:,:,4)
GP%TS   => GP%STORE_SFC(:,:,5)
GP%LS   => GP%STORE_SFC(:,:,6)
GP%CI   => GP%STORE_SFC(:,:,7)
GP%WS   => GP%STORE_SFC(:,:,8)
GP%SN   => GP%STORE_SFC(:,:,9)
GP%U10N => GP%STORE_SFC(:,:,10)
GP%V10N => GP%STORE_SFC(:,:,11)
GP%U0   => GP%STORE_SFC(:,:,12)
GP%V0   => GP%STORE_SFC(:,:,13)
GP%CHN  => GP%STORE_SFC(:,:,14)
GP%TCLS => GP%STORE_SFC(:,:,15)
GP%HUCLS=> GP%STORE_SFC(:,:,16)
GP%Z0   => GP%STORE_SFC(:,:,17)
GP%WL   => GP%STORE_SFC(:,:,18)
GP%SST  => GP%STORE_SFC(:,:,19)
GP%VEG  => GP%STORE_SFC(:,:,20)
GP%CPTGZ=> GP%STORE_SFC(:,:,21)
GP%WET  => GP%STORE_SFC(:,:,22)
GP%QS   => GP%STORE_SFC(:,:,23)
GP%CPTS => GP%STORE_SFC(:,:,24)  
GP%RI   => GP%STORE_SFC(:,:,25)  
GP%BN   => GP%STORE_SFC(:,:,26)  
GP%BM   => GP%STORE_SFC(:,:,27)  
GP%BH   => GP%STORE_SFC(:,:,28) 
GP%UPD  => GP%STORE_SFC(:,:,29) 
GP%ARG  => GP%STORE_SFC(:,:,30) 
GP%HV   => GP%STORE_SFC(:,:,31) 
GP%Z0H  => GP%STORE_SFC(:,:,32) 
GP%WSI  => GP%STORE_SFC(:,:,33) 
GP%RRR  => GP%STORE_SFC(:,:,34) 
GP%RSN  => GP%STORE_SFC(:,:,35) 
GP%ES   => GP%STORE_SFC(:,:,36) 
GP%LAT  => GP%STORE_SFC(:,:,37) 
GP%LON  => GP%STORE_SFC(:,:,38) 

INUA0 = 2
ALLOCATE(GP%STORE_UA0(KDLEN,0:KFLEVG, KHORIZ, INUA0))

INUA1 = 16
IF(LDPHYS .AND. LDSRG) CALL ABOR1('gom_plus: gom should not simultaneously contain PHYS and S, R or G')
IF(LDSRG) INUA1=INUA1+3
IF(LDPHYS) INUA1=INUA1+8
ALLOCATE(GP%STORE_UA1(KDLEN, KFLEVG, KHORIZ, INUA1))

GP%PRESF => GP%STORE_UA1(:,:,:,1)
GP%GEOPF => GP%STORE_UA1(:,:,:,2)
GP%APHI  => GP%STORE_UA1(:,:,:,3)
GP%CP    => GP%STORE_UA1(:,:,:,4)
GP%RF    => GP%STORE_UA1(:,:,:,5)
GP%KAP   => GP%STORE_UA1(:,:,:,6)

GP%UF  => GP%STORE_UA1(:,:,:,7)
GP%VF  => GP%STORE_UA1(:,:,:,8)
GP%TF  => GP%STORE_UA1(:,:,:,9)
GP%QF  => GP%STORE_UA1(:,:,:,10)
GP%QN  => GP%STORE_UA1(:,:,:,11)
GP%O3F => GP%STORE_UA1(:,:,:,12)
GP%CLWF=> GP%STORE_UA1(:,:,:,13)
GP%CIWF=> GP%STORE_UA1(:,:,:,14)
GP%CCF => GP%STORE_UA1(:,:,:,15)
GP%HGT => GP%STORE_UA1(:,:,:,16)
IF (LDSRG) THEN
  GP%CSWF=> GP%STORE_UA1(:,:,:,17)
  GP%CRWF=> GP%STORE_UA1(:,:,:,18)
  GP%CGWF=> GP%STORE_UA1(:,:,:,19)
ENDIF
IF (LDPHYS) THEN
  GP%CLWD=> GP%STORE_UA1(:,:,:,17)
  GP%CIWD=> GP%STORE_UA1(:,:,:,18)
  GP%CCD => GP%STORE_UA1(:,:,:,19)
  GP%RFL => GP%STORE_UA1(:,:,:,20)
  GP%SFL => GP%STORE_UA1(:,:,:,21)
  GP%CRFL=> GP%STORE_UA1(:,:,:,22)
  GP%CSFL=> GP%STORE_UA1(:,:,:,23)
  GP%PFRC=> GP%STORE_UA1(:,:,:,24)
ENDIF

! AJGDB p296 of Metcalf et al. suggests that pointer assignment should preserve the
! array bounds of the target. In practice it does not and it has to be specified
! explicitly with (1:,0:,1:). Is this a compiler bug?
! AJGDB2 Could be perhaps be done (neater?) with real, dimension(1:,0:,1:)::presh??
! AJGDB3 also most of the 0:kflevg dimensions are for the convenience of the
! vertical interpolation, not the user!

! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now
#if !defined (__GFORTRAN__)

GP%PRESH(1:,0:,1:)=> GP%STORE_UA0(:,:,:,1)
GP%GEOPH(1:,0:,1:)=> GP%STORE_UA0(:,:,:,2)

#else

ALLOCATE(GP%PRESH(KDLEN,0:KFLEVG, KHORIZ))
ALLOCATE(GP%GEOPH(KDLEN,0:KFLEVG, KHORIZ))

#endif

INPPVAR = 4
ALLOCATE(GP%STORE_PPM(KDLEN,0:KFLEVG, KPPM, KHORIZ, INPPVAR))
! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now
#if !defined (__GFORTRAN__)
GP%PXP (1:,0:,1:,1:)=> GP%STORE_PPM(:,:,:,:,1)
GP%PXPD(1:,0:,1:,1:)=> GP%STORE_PPM(:,:,:,:,2)
GP%PXZ (1:,0:,1:,1:)=> GP%STORE_PPM(:,:,:,:,3)
GP%PXZD(1:,0:,1:,1:)=> GP%STORE_PPM(:,:,:,:,4)
#else
ALLOCATE(GP%PXP(KDLEN,0:KFLEVG, KPPM, KHORIZ))
ALLOCATE(GP%PXPD(KDLEN,0:KFLEVG, KPPM, KHORIZ))
ALLOCATE(GP%PXZ(KDLEN,0:KFLEVG, KPPM, KHORIZ))
ALLOCATE(GP%PXZD(KDLEN,0:KFLEVG, KPPM, KHORIZ))
#endif

ALLOCATE(GP%PXYB(KDLEN, KFLEVG, KXYB, KHORIZ))

ALLOCATE(GP%GEMS(KDLEN,KFLEVG,KHORIZ,KGEMS))
ALLOCATE(GP%GEMS_IGRIB(KGEMS))
ALLOCATE(GP%GEMS_TYPE(KGEMS))


!Allocate the vertical geometry type; allocations inside type happen in the _fill(_ad) routine
ALLOCATE(GP%VGEOM)


IF (LHOOK) CALL DR_HOOK('gom_plus_alloc',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_ALLOC

! -------------------------------------------------------------
! Deallocate memory and nullify dangling pointers, in case
! the gom plus is re-used.
! -------------------------------------------------------------
SUBROUTINE GOM_PLUS_DESTROY(GP)

TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_destroy',0,ZHOOK_HANDLE)

IF(ASSOCIATED(GP%STORE_SFC)) DEALLOCATE(GP%STORE_SFC)
IF(ASSOCIATED(GP%STORE_UA0)) DEALLOCATE(GP%STORE_UA0)
IF(ASSOCIATED(GP%STORE_UA1)) DEALLOCATE(GP%STORE_UA1)
IF(ASSOCIATED(GP%STORE_PPM)) DEALLOCATE(GP%STORE_PPM)
IF(ASSOCIATED(GP%GEMS))      DEALLOCATE(GP%GEMS)
IF(ASSOCIATED(GP%GEMS_IGRIB))DEALLOCATE(GP%GEMS_IGRIB)
IF(ASSOCIATED(GP%GEMS_TYPE)) DEALLOCATE(GP%GEMS_TYPE)
IF(ASSOCIATED(GP%PXYB))      DEALLOCATE(GP%PXYB)

IF (ASSOCIATED(GP%VGEOM) ) THEN
  CALL DEALLOC_VERTICAL_GEOM(GP%VGEOM)
  DEALLOCATE(GP%VGEOM)
  NULLIFY(GP%VGEOM)
END IF


NULLIFY(GP%LAT )
NULLIFY(GP%LON )
NULLIFY(GP%OROG )
NULLIFY(GP%AL   )
NULLIFY(GP%TSTAR)
NULLIFY(GP%T0   )
NULLIFY(GP%TS   ) 
NULLIFY(GP%LS   ) 
NULLIFY(GP%CI   ) 
NULLIFY(GP%WS   ) 
NULLIFY(GP%SN   ) 
NULLIFY(GP%U10N ) 
NULLIFY(GP%V10N ) 
NULLIFY(GP%U0   ) 
NULLIFY(GP%V0   ) 
NULLIFY(GP%CHN  ) 
NULLIFY(GP%TCLS ) 
NULLIFY(GP%HUCLS) 
NULLIFY(GP%Z0   ) 
NULLIFY(GP%WL   ) 
NULLIFY(GP%SST  ) 
NULLIFY(GP%VEG  ) 
NULLIFY(GP%CPTGZ) 
NULLIFY(GP%WET  ) 
NULLIFY(GP%QS   ) 
NULLIFY(GP%CPTS )  
NULLIFY(GP%RI   )  
NULLIFY(GP%BN   )  
NULLIFY(GP%BM   )  
NULLIFY(GP%BH   ) 
NULLIFY(GP%UPD  ) 
NULLIFY(GP%ARG  ) 
NULLIFY(GP%HV   ) 
NULLIFY(GP%Z0H  ) 
NULLIFY(GP%WSI  ) 
NULLIFY(GP%RRR  ) 
NULLIFY(GP%RSN  ) 
NULLIFY(GP%ES   )
NULLIFY(GP%PRESH)
NULLIFY(GP%PRESF)
NULLIFY(GP%GEOPH)
NULLIFY(GP%GEOPF)
NULLIFY(GP%APHI )
NULLIFY(GP%CP   )
NULLIFY(GP%RF   )
NULLIFY(GP%KAP  )
NULLIFY(GP%UF   )
NULLIFY(GP%VF   )
NULLIFY(GP%TF   )
NULLIFY(GP%QF   )
NULLIFY(GP%QN   )
NULLIFY(GP%O3F  )
NULLIFY(GP%CLWF )
NULLIFY(GP%CIWF )
NULLIFY(GP%CCF  )
NULLIFY(GP%HGT  )
NULLIFY(GP%CSWF )
NULLIFY(GP%CRWF )
NULLIFY(GP%CGWF )
NULLIFY(GP%CLWD )
NULLIFY(GP%CIWD )
NULLIFY(GP%CCD  )
NULLIFY(GP%RFL  )
NULLIFY(GP%SFL  )
NULLIFY(GP%CRFL )
NULLIFY(GP%CSFL )
NULLIFY(GP%PFRC )
NULLIFY(GP%PXP  )
NULLIFY(GP%PXPD )
NULLIFY(GP%PXZ  )
NULLIFY(GP%PXZD )

IF (LHOOK) CALL DR_HOOK('gom_plus_destroy',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DESTROY

! --------------------------------------------------------------
! Dump GOM plus to a file: used for debugging and test harnesses
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_DUMP(GP, KU)

TYPE(TYPE_GOM_PLUS), INTENT(IN) :: GP
INTEGER(KIND=JPIM), INTENT(IN)  :: KU ! file handle 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_dump',0,ZHOOK_HANDLE)

WRITE(KU) GP%NDLEN, GP%NFLEVG, GP%NHORIZ, GP%NPPM, GP%NXYB, &
  & GP%NGEMS, ASSOCIATED(GP%CSWF), ASSOCIATED(GP%CLWD), &
  & GP%MISSING_VALUE
WRITE(KU) GP%STORE_SFC
WRITE(KU) GP%STORE_UA0
WRITE(KU) GP%STORE_UA1
WRITE(KU) GP%STORE_PPM
WRITE(KU) GP%GEMS
WRITE(KU) GP%GEMS_IGRIB
WRITE(KU) GP%GEMS_TYPE
WRITE(KU) GP%PXYB

IF (LHOOK) CALL DR_HOOK('gom_plus_dump',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DUMP

! -------------------------------------------------------------------
! Read GOM plus from dump file: used for debugging and test harnesses
! -------------------------------------------------------------------
SUBROUTINE GOM_PLUS_READ_DUMP(GP, KU)

TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
INTEGER(KIND=JPIM), INTENT(IN)     :: KU

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_read_dump',0,ZHOOK_HANDLE)

READ(KU) GP%NDLEN, GP%NFLEVG, GP%NHORIZ, GP%NPPM, GP%NXYB, GP%NGEMS, &
  & GP%LSRG, GP%LPHYS, GP%MISSING_VALUE 

CALL GOM_PLUS_ALLOC(GP, GP%NDLEN, GP%NFLEVG, GP%NHORIZ, GP%NPPM, GP%NXYB, GP%LSRG, GP%LPHYS, GP%NGEMS)

READ(KU) GP%STORE_SFC
READ(KU) GP%STORE_UA0

! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now
#if defined(__GFORTRAN__)

GP%PRESH(1:,0:,1:)=GP%STORE_UA0(:,:,:,1)
GP%GEOPH(1:,0:,1:)=GP%STORE_UA0(:,:,:,2)

#endif

READ(KU) GP%STORE_UA1
READ(KU) GP%STORE_PPM

#if defined(__GFORTRAN__)
GP%PXP (1:,0:,1:,1:)=GP%STORE_PPM(:,:,:,:,1)
GP%PXPD(1:,0:,1:,1:)=GP%STORE_PPM(:,:,:,:,2)
GP%PXZ (1:,0:,1:,1:)=GP%STORE_PPM(:,:,:,:,3)
GP%PXZD(1:,0:,1:,1:)=GP%STORE_PPM(:,:,:,:,4)
#endif

READ(KU) GP%GEMS
READ(KU) GP%GEMS_IGRIB
READ(KU) GP%GEMS_TYPE
READ(KU) GP%PXYB

IF (LHOOK) CALL DR_HOOK('gom_plus_read_dump',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_READ_DUMP

! --------------------------------------------------------------
! Zero all fields in a gom_plus
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_ZERO(GP)

TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_zero',0,ZHOOK_HANDLE)

GP%STORE_SFC=0.0_JPRB
GP%STORE_UA0=0.0_JPRB
GP%STORE_UA1=0.0_JPRB
GP%STORE_PPM=0.0_JPRB
GP%GEMS=0.0_JPRB
GP%PXYB=0.0_JPRB

IF (LHOOK) CALL DR_HOOK('gom_plus_zero',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_ZERO

! --------------------------------------------------------------
! Copy a gom_plus (pointers would be incorrect with Fortran
! default assignment)
!
! khoriz_reduce is optional and just for the slant path to stop
! that duplicating almost all this code and generating bugs (3 
! so far)
!
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_COPY(GP,GP2,KHORIZ_REDUCE)

TYPE(TYPE_GOM_PLUS), INTENT(INOUT) :: GP
TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: GP2
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KHORIZ_REDUCE

INTEGER(KIND=JPIM) :: IHORIZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_copy',0,ZHOOK_HANDLE)

IHORIZ = GP2%NHORIZ
IF(PRESENT(KHORIZ_REDUCE)) IHORIZ=KHORIZ_REDUCE

CALL GOM_PLUS_ALLOC(GP, GP2%NDLEN, GP2%NFLEVG, IHORIZ, GP2%NPPM, &
  & GP2%NXYB, ASSOCIATED(GP2%CSWF), ASSOCIATED(GP2%CLWD), GP2%NGEMS)

! Dimensions and other settings
GP%NDLEN =GP2%NDLEN
GP%NFLEVG=GP2%NFLEVG
GP%NHORIZ=IHORIZ
GP%NPPM  =GP2%NPPM
GP%NXYB  =GP2%NXYB
GP%NGEMS =GP2%NGEMS
GP%LSRG  =GP2%LSRG
GP%LPHYS =GP2%LPHYS
GP%MISSING_VALUE=GP2%MISSING_VALUE

IF(.NOT.PRESENT(KHORIZ_REDUCE)) THEN

  ! Main storage arrays for atmospheric data
  GP%STORE_SFC =GP2%STORE_SFC
  GP%STORE_UA0 =GP2%STORE_UA0
  GP%STORE_UA1 =GP2%STORE_UA1
  GP%STORE_PPM =GP2%STORE_PPM
  GP%GEMS      =GP2%GEMS
  GP%PXYB      =GP2%PXYB

ENDIF

! Other info that's passed around with the gom_plus
GP%GEMS_IGRIB=GP2%GEMS_IGRIB
GP%GEMS_TYPE =GP2%GEMS_TYPE
CALL ALLOC_COPY_VERTICAL_GEOM( GP%VGEOM, GP2%VGEOM%YRVAB, GP2%VGEOM%YRVETA, GP2%VGEOM%YRVFE )

IF (LHOOK) CALL DR_HOOK('gom_plus_copy',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_COPY

! --------------------------------------------------------------
! Dot product
! --------------------------------------------------------------
SUBROUTINE GOM_PLUS_DOTPROD(GP,GP2,PROD)

TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: GP
TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: GP2
REAL(KIND=JPRB),     INTENT(OUT) :: PROD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('gom_plus_dotprod',0,ZHOOK_HANDLE)

IF(GP%NDLEN  /= GP2%NDLEN)  CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - ndlen') 
IF(GP%NFLEVG /= GP2%NFLEVG) CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - nflevg') 
IF(GP%NHORIZ /= GP2%NHORIZ) CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - nhoriz') 
IF(GP%NPPM   /= GP2%NPPM)   CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - nppm') 
IF(GP%NXYB   /= GP2%NXYB)   CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - nxyb') 
IF(GP%NGEMS  /= GP2%NGEMS)  CALL ABOR1('GOM_PLUS_DOTPROD: Incompatible gom_plus - ngems') 

PROD =        SUM(GP%STORE_SFC*GP2%STORE_SFC)
PROD = PROD + SUM(GP%STORE_UA0*GP2%STORE_UA0)
PROD = PROD + SUM(GP%STORE_UA1*GP2%STORE_UA1)
PROD = PROD + SUM(GP%STORE_PPM*GP2%STORE_PPM)
PROD = PROD + SUM(GP%GEMS*GP2%GEMS)
PROD = PROD + SUM(GP%PXYB*GP2%PXYB)

IF (LHOOK) CALL DR_HOOK('gom_plus_dotprod',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PLUS_DOTPROD


! Subroutine to convert a 2d gom_plus to a 1d slant-path profile.
!     ------------------------------------------------------------------
SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH(GPFULL, GPSLANT, PZENITH)

TYPE(TYPE_GOM_PLUS),INTENT(IN)    :: GPFULL   ! Input 2d-gom_plus
TYPE(TYPE_GOM_PLUS),INTENT(INOUT) :: GPSLANT  ! Output 1d slant-path profile
REAL(KIND=JPRB),INTENT(IN)   :: PZENITH(GPFULL%NDLEN) ! Zenith angle in [deg]

REAL(KIND=JPRB)    :: ZDX ! Spacing between 2d-gom profiles [m]
INTEGER(KIND=JPIM) :: IOBS, ILEV
INTEGER(KIND=JPIM) :: IX1, IX2
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRB)    :: ZXLOC, Z_HGT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!=============================================================

IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path',0,ZHOOK_HANDLE)

! Allocate the output gom_plus structure
ZDX = RDXMAX_SLANT / REAL(GPFULL%NHORIZ-1)
IF (GPFULL%NHORIZ > 0) THEN
  CALL GOM_PLUS_COPY(GPSLANT,GPFULL,KHORIZ_REDUCE=1)
ELSE
  CALL ABOR1('make_slant_path: input structure has horizontal dimension 0 - this should not happen!')
ENDIF

! Loop through observations and derive the slant path
DO IOBS = 1, GPFULL%NDLEN
  IF(PZENITH(IOBS) /= RMDI .AND. PZENITH(IOBS) /= 0.0_JPRB) THEN 

    ! Neglecting surface displacement here - maybe deal with it later
    GPSLANT%STORE_SFC(IOBS,IH,:) = GPFULL%STORE_SFC(IOBS,1,:)

    ! Calculate  displacement in plane-parallel 2d atmosphere and interpolate.
    ! Limit z_hgt to be above zero, so that zxloc stays within the covered plane.
    Z_HGT = MAX(0.0_JPRB,GPFULL%HGT(IOBS,GPFULL%NFLEVG,1))

    DO ILEV = GPFULL%NFLEVG, 1, -1          ! Loop from bottom to top.

      ZXLOC =  Z_HGT * TAN(PZENITH(IOBS) * RPI / 180.0_JPRB)

      IX1 = MIN(1 + INT(ZXLOC/ZDX), GPFULL%NHORIZ - 1)
      IX2 = IX1 + 1

      ZW2 = MIN(1.0_JPRB,(ZXLOC - (ZDX * (IX1-1)))/ZDX)
      ZW1 = 1.0_JPRB - ZW2

      ! Linearly interpolate all variables.
      ! Note we might want to distinguish between different interpolation methods
      ! here in the future, e.g., nearest-point for cloud/rain fields, but that's
      ! not done yet. 

      GPSLANT%STORE_UA0(IOBS,ILEV,IH,:) = ZW1 * GPFULL%STORE_UA0(IOBS,ILEV,IX1,:) + ZW2 * GPFULL%STORE_UA0(IOBS,ILEV,IX2,:)
      GPSLANT%STORE_UA1(IOBS,ILEV,IH,:) = ZW1 * GPFULL%STORE_UA1(IOBS,ILEV,IX1,:) + ZW2 * GPFULL%STORE_UA1(IOBS,ILEV,IX2,:)
      GPSLANT%PXYB(IOBS,ILEV,:,IH)      = ZW1 * GPFULL%PXYB(IOBS,ILEV,:,IX1)      + ZW2 * GPFULL%PXYB(IOBS,ILEV,:,IX2)
      GPSLANT%PXP(IOBS,ILEV,:,IH)       = ZW1 * GPFULL%PXP(IOBS,ILEV,:,IX1)       + ZW2 * GPFULL%PXP(IOBS,ILEV,:,IX2)
      GPSLANT%PXZ(IOBS,ILEV,:,IH)       = ZW1 * GPFULL%PXZ(IOBS,ILEV,:,IX1)       + ZW2 * GPFULL%PXZ(IOBS,ILEV,:,IX2)
      GPSLANT%PXPD(IOBS,ILEV-1,:,IH)    = ZW1 * GPFULL%PXPD(IOBS,ILEV-1,:,IX1)    + ZW2 * GPFULL%PXPD(IOBS,ILEV-1,:,IX2)
      GPSLANT%PXZD(IOBS,ILEV-1,:,IH)    = ZW1 * GPFULL%PXZD(IOBS,ILEV-1,:,IX1)    + ZW2 * GPFULL%PXZD(IOBS,ILEV-1,:,IX2)
      IF (GPFULL%NGEMS > 0) THEN
        GPSLANT%GEMS(IOBS,ILEV,IH,:)    = ZW1 * GPFULL%GEMS(IOBS,ILEV,IX1,:)      + ZW2 * GPFULL%GEMS(IOBS,ILEV,IX2,:)
      ENDIF

       ! Interpolate height of next level above for (approximate) calculation of displacement at next level
      IF (ILEV > 1) THEN
        Z_HGT = ZW1 * GPFULL%HGT(IOBS,ILEV-1,IX1) + ZW2 * GPFULL%HGT(IOBS,ILEV-1,IX2)
      ENDIF
   ENDDO
 
   GPSLANT%STORE_UA0(IOBS,0,IH,:) = ZW1 * GPFULL%STORE_UA0(IOBS,0,IX1,:) + ZW2 * GPFULL%STORE_UA0(IOBS,0,IX2,:)

  ELSE

    ! Just use first profile if zenith angle is missing or really nadir

    GPSLANT%STORE_SFC(IOBS,IH,:)   = GPFULL%STORE_SFC(IOBS,1,:)
    GPSLANT%STORE_UA0(IOBS,:,IH,:) = GPFULL%STORE_UA0(IOBS,:,1,:)
    GPSLANT%STORE_UA1(IOBS,:,IH,:) = GPFULL%STORE_UA1(IOBS,:,1,:)
    GPSLANT%PXP(IOBS,:,:,IH)       = GPFULL%PXP(IOBS,:,:,1)    
    GPSLANT%PXZ(IOBS,:,:,IH)       = GPFULL%PXZ(IOBS,:,:,1)   
    GPSLANT%PXPD(IOBS,:,:,IH)      = GPFULL%PXPD(IOBS,:,:,1) 
    GPSLANT%PXZD(IOBS,:,:,IH)      = GPFULL%PXZD(IOBS,:,:,1)
    GPSLANT%PXYB(IOBS,:,:,IH)      = GPFULL%PXYB(IOBS,:,:,1)
    IF (GPFULL%NGEMS > 0) THEN
      GPSLANT%GEMS(IOBS,:,IH,:) = GPFULL%GEMS(IOBS,:,1,:) 
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path',1,ZHOOK_HANDLE)

END SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH


! TL of Subroutine to convert a 2d gom_plus to a 1d slant-path profile.
!     ------------------------------------------------------------------
SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH_TL(GPFULL, GPSLANT, GPFULL5, PZENITH)

TYPE(TYPE_GOM_PLUS),INTENT(IN)    :: GPFULL   ! Input 2d-gom_plus
TYPE(TYPE_GOM_PLUS),INTENT(INOUT) :: GPSLANT  ! Output 1d slant-path profile
TYPE(TYPE_GOM_PLUS),INTENT(IN)    :: GPFULL5   ! Input 2d-gom_plus
REAL(KIND=JPRB),INTENT(IN)   :: PZENITH(GPFULL%NDLEN) ! Zenith angle in [deg]

REAL(KIND=JPRB)    :: ZDX ! Spacing between 2d-gom profiles [m]
INTEGER(KIND=JPIM) :: IOBS, ILEV
INTEGER(KIND=JPIM) :: IX1, IX2
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRB)    :: ZW1_5, ZW2_5
REAL(KIND=JPRB)    :: ZXLOC, Z_HGT
REAL(KIND=JPRB)    :: ZXLOC5, Z_HGT5

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!=============================================================

IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path_tl',0,ZHOOK_HANDLE)

! Allocate the output gom_plus structure
ZDX = RDXMAX_SLANT / REAL(GPFULL%NHORIZ-1)
IF (GPFULL5%NHORIZ > 0 .AND. GPFULL%NHORIZ > 0) THEN
  CALL GOM_PLUS_COPY(GPSLANT,GPFULL,KHORIZ_REDUCE=1)
ELSE
  CALL ABOR1('make_slant_path_tl: input structure has horizontal dimension 0 - this should not happen!')
ENDIF
IF (GPFULL5%NHORIZ /= GPFULL%NHORIZ .OR. GPFULL5%NFLEVG /= GPFULL%NFLEVG )THEN
  CALL ABOR1('make_slant_path_tl: input TL and direct GOM-plus inconsistent!')
ENDIF

! Loop through observations and derive the slant path
DO IOBS = 1, GPFULL5%NDLEN
  IF(PZENITH(IOBS) /= RMDI .AND. PZENITH(IOBS) /= 0.0_JPRB) THEN 

    ! Neglecting surface displacement here - maybe deal with it later
    GPSLANT%STORE_SFC(IOBS,IH,:)  = GPFULL%STORE_SFC(IOBS,1,:)

    ! Calculate  displacement in plane-parallel 2d atmosphere and interpolate.
    IF(GPFULL5%HGT(IOBS,GPFULL5%NFLEVG,1) >= 0.0_JPRB)THEN
      Z_HGT5 = GPFULL5%HGT(IOBS,GPFULL5%NFLEVG,1)
      Z_HGT  = GPFULL%HGT(IOBS,GPFULL5%NFLEVG,1)
    ELSE
      Z_HGT5 = 0.0_JPRB
      Z_HGT  = 0.0_JPRB
    ENDIF

    DO ILEV = GPFULL5%NFLEVG, 1, -1          ! Loop from bottom to top.

      ZXLOC5 =  Z_HGT5 * TAN(PZENITH(IOBS) * RPI / 180.0_JPRB)
      ZXLOC  =  Z_HGT  * TAN(PZENITH(IOBS) * RPI / 180.0_JPRB)

      IX1 = MIN(1 + INT(ZXLOC5/ZDX), GPFULL5%NHORIZ - 1)
      IX2 = IX1 + 1

      ZW2_5 = (ZXLOC5-(ZDX*(IX1-1)))/ZDX
      ZW2   = ZXLOC/ZDX
      IF(ZW2_5 > 1.0_JPRB)THEN
        ZW2_5 = 1.0_JPRB
        ZW2   = 0.0_JPRB
      ENDIF

      ZW1_5 = 1.0_JPRB - ZW2_5
      ZW1   = - ZW2

      ! Linearly interpolate all variables.
      ! Note we might want to distinguish between different interpolation methods
      ! here in the future, e.g., nearest-point for cloud/rain fields, but that's
      ! not done yet. 

      GPSLANT%STORE_UA0(IOBS,ILEV,IH,:) = ZW1_5 * GPFULL%STORE_UA0(IOBS,ILEV,IX1,:)&
       &                             + ZW2_5 * GPFULL%STORE_UA0(IOBS,ILEV,IX2,:)&
       &                             + ZW1 * GPFULL5%STORE_UA0(IOBS,ILEV,IX1,:) &
       &                             + ZW2 * GPFULL5%STORE_UA0(IOBS,ILEV,IX2,:)
      GPSLANT%STORE_UA1(IOBS,ILEV,IH,:) = ZW1_5 * GPFULL%STORE_UA1(IOBS,ILEV,IX1,:)&
       &                             + ZW2_5 * GPFULL%STORE_UA1(IOBS,ILEV,IX2,:)&
       &                             + ZW1 * GPFULL5%STORE_UA1(IOBS,ILEV,IX1,:) &
       &                             + ZW2 * GPFULL5%STORE_UA1(IOBS,ILEV,IX2,:)
      GPSLANT%PXYB(IOBS,ILEV,:,IH)      = ZW1_5 * GPFULL%PXYB(IOBS,ILEV,:,IX1)     &
       &                             + ZW2_5 * GPFULL%PXYB(IOBS,ILEV,:,IX2)     &
       &                             + ZW1 * GPFULL5%PXYB(IOBS,ILEV,:,IX1)      &
       &                             + ZW2 * GPFULL5%PXYB(IOBS,ILEV,:,IX2)
      GPSLANT%PXP(IOBS,ILEV,:,IH)       = ZW1_5 * GPFULL%PXP(IOBS,ILEV,:,IX1)      &
       &                             + ZW2_5 * GPFULL%PXP(IOBS,ILEV,:,IX2)      &
       &                             + ZW1 * GPFULL5%PXP(IOBS,ILEV,:,IX1)       &
       &                             + ZW2 * GPFULL5%PXP(IOBS,ILEV,:,IX2)
      GPSLANT%PXZ(IOBS,ILEV,:,IH)       = ZW1_5 * GPFULL%PXZ(IOBS,ILEV,:,IX1)      &
       &                             + ZW2_5 * GPFULL%PXZ(IOBS,ILEV,:,IX2)      &
       &                             + ZW1 * GPFULL5%PXZ(IOBS,ILEV,:,IX1)       &
       &                             + ZW2 * GPFULL5%PXZ(IOBS,ILEV,:,IX2)
      GPSLANT%PXPD(IOBS,ILEV-1,:,IH)     = ZW1_5 * GPFULL%PXPD(IOBS,ILEV-1,:,IX1)   &
       &                             + ZW2_5 * GPFULL%PXPD(IOBS,ILEV-1,:,IX2)   &
       &                             + ZW1 * GPFULL5%PXPD(IOBS,ILEV-1,:,IX1)    &
       &                             + ZW2 * GPFULL5%PXPD(IOBS,ILEV-1,:,IX2)
      GPSLANT%PXZD(IOBS,ILEV-1,:,IH)    = ZW1_5 * GPFULL%PXZD(IOBS,ILEV-1,:,IX1)   &
       &                             + ZW2_5 * GPFULL%PXZD(IOBS,ILEV-1,:,IX2)   &
       &                             + ZW1 * GPFULL5%PXZD(IOBS,ILEV-1,:,IX1)    &
       &                             + ZW2 * GPFULL5%PXZD(IOBS,ILEV-1,:,IX2)
      IF (GPFULL%NGEMS > 0) THEN
        GPSLANT%GEMS(IOBS,ILEV,IH,:)    = ZW1_5 * GPFULL%GEMS(IOBS,ILEV,IX1,:)     &
         &                           + ZW2_5 * GPFULL%GEMS(IOBS,ILEV,IX2,:)     &
         &                           + ZW1 * GPFULL5%GEMS(IOBS,ILEV,IX1,:)      &
         &                           + ZW2 * GPFULL5%GEMS(IOBS,ILEV,IX2,:)
      ENDIF

      ! Interpolate height of next level above for (approximate) calculation of displacement at next level
      IF (ILEV > 1) THEN
        Z_HGT5 = ZW1_5 * GPFULL5%HGT(IOBS,ILEV-1,IX1) + ZW2_5 * GPFULL5%HGT(IOBS,ILEV-1,IX2)
        Z_HGT  = ZW1_5 * GPFULL%HGT(IOBS,ILEV-1,IX1)  + ZW2_5 * GPFULL%HGT(IOBS,ILEV-1,IX2)&
         &     + ZW1   * GPFULL5%HGT(IOBS,ILEV-1,IX1) + ZW2   * GPFULL5%HGT(IOBS,ILEV-1,IX2)
      ENDIF
   ENDDO
 
   GPSLANT%STORE_UA0(IOBS,0,IH,:) = ZW1_5 * GPFULL%STORE_UA0(IOBS,0,IX1,:)&
    &                             + ZW2_5 * GPFULL%STORE_UA0(IOBS,0,IX2,:)&
    &                             + ZW1 * GPFULL5%STORE_UA0(IOBS,0,IX1,:) &
    &                             + ZW2 * GPFULL5%STORE_UA0(IOBS,0,IX2,:)

  ELSE

    ! Just use first profile if zenith angle is missing or really nadir

    GPSLANT%STORE_SFC(IOBS,IH,:)   = GPFULL%STORE_SFC(IOBS,1,:)
    GPSLANT%STORE_UA0(IOBS,:,IH,:) = GPFULL%STORE_UA0(IOBS,:,1,:)
    GPSLANT%STORE_UA1(IOBS,:,IH,:) = GPFULL%STORE_UA1(IOBS,:,1,:)
    GPSLANT%PXP(IOBS,:,:,IH)       = GPFULL%PXP(IOBS,:,:,1)   
    GPSLANT%PXZ(IOBS,:,:,IH)       = GPFULL%PXZ(IOBS,:,:,1) 
    GPSLANT%PXPD(IOBS,:,:,IH)      = GPFULL%PXPD(IOBS,:,:,1)
    GPSLANT%PXZD(IOBS,:,:,IH)      = GPFULL%PXZD(IOBS,:,:,1) 
    GPSLANT%PXYB(IOBS,:,:,IH)      = GPFULL%PXYB(IOBS,:,:,1)
    IF (GPFULL%NGEMS > 0) THEN
      GPSLANT%GEMS(IOBS,:,IH,:) = GPFULL%GEMS(IOBS,:,1,:) 
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path_tl',1,ZHOOK_HANDLE)

END SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH_TL

! AD of Subroutine to convert a 2d gom_plus to a 1d slant-path profile.
!     ------------------------------------------------------------------
SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH_AD(GPFULL, GPSLANT, GPFULL5, PZENITH, LD_ALLOC)

TYPE(TYPE_GOM_PLUS),INTENT(INOUT) :: GPFULL   ! Gradient of 2d-gom_plus
TYPE(TYPE_GOM_PLUS),INTENT(INOUT) :: GPSLANT  ! Input gradients of 1d slant-path profile
TYPE(TYPE_GOM_PLUS),INTENT(IN)    :: GPFULL5  ! Input 2d-gom_plus (direct)
REAL(KIND=JPRB),INTENT(IN)        :: PZENITH(GPFULL5%NDLEN) ! Zenith angle in [deg]
LOGICAL, INTENT(IN)               :: LD_ALLOC

REAL(KIND=JPRB)    :: ZDX ! Spacing between 2d-gom profiles [m]
INTEGER(KIND=JPIM) :: IOBS, ILEV
INTEGER(KIND=JPIM) :: IX1, IX2
INTEGER(KIND=JPIM) :: IX1S(GPFULL5%NFLEVG), IX2S(GPFULL5%NFLEVG)
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRB)    :: ZW1_5(GPFULL5%NFLEVG), ZW2_5(GPFULL5%NFLEVG)
REAL(KIND=JPRB)    :: ZW2_5A(GPFULL5%NFLEVG)
REAL(KIND=JPRB)    :: ZXLOC, Z_HGT
REAL(KIND=JPRB)    :: ZXLOC5, Z_HGT5

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!=============================================================

IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path_ad',0,ZHOOK_HANDLE)

! Allocate the output gom_plus structure
ZDX = RDXMAX_SLANT / REAL(GPFULL%NHORIZ-1)
IF (GPFULL5%NHORIZ <= 0 .OR. GPFULL%NHORIZ <= 0) THEN
  CALL ABOR1('make_slant_path_ad: input structure has horizontal dimension 0 - this should not happen!')
ENDIF
IF (GPFULL5%NHORIZ /= GPFULL%NHORIZ .OR. GPFULL5%NFLEVG /= GPFULL%NFLEVG )THEN
  CALL ABOR1('make_slant_path_ad: input AD and direct GOM-plus inconsistent!')
ENDIF

IF(LD_ALLOC)THEN
  CALL GOM_PLUS_COPY(GPSLANT,GPFULL,KHORIZ_REDUCE=1)
  CALL GOM_PLUS_ZERO(GPSLANT)
ELSE

  ! Loop through observations and derive the slant path

  DO IOBS = 1, GPFULL%NDLEN
    IF(PZENITH(IOBS) /= RMDI .AND. PZENITH(IOBS) /= 0.0_JPRB) THEN 

      ! Calculate  displacement in plane-parallel 2d atmosphere and interpolate.
      Z_HGT5 = MAX(0.0_JPRB,GPFULL5%HGT(IOBS,GPFULL5%NFLEVG,1))

      DO ILEV = GPFULL5%NFLEVG, 1, -1          ! Loop from bottom to top.

        ZXLOC5 =  Z_HGT5 * TAN(PZENITH(IOBS) * RPI / 180.0_JPRB)

        IX1S(ILEV) = MIN(1 + INT(ZXLOC5/ZDX), GPFULL5%NHORIZ - 1)
        IX2S(ILEV) = IX1S(ILEV) + 1

        ZW2_5A(ILEV) = (ZXLOC5 - (ZDX * (IX1S(ILEV)-1)))/ZDX
        ZW2_5(ILEV) = MIN(1.0_JPRB,ZW2_5A(ILEV))
        ZW1_5(ILEV) = 1.0_JPRB - ZW2_5(ILEV)

        ! Interpolate height of next level above for (approximate) calculation of displacement at next level
        IF (ILEV > 1) THEN
          Z_HGT5 = ZW1_5(ILEV) * GPFULL5%HGT(IOBS,ILEV-1,IX1S(ILEV)) + ZW2_5(ILEV) * GPFULL5%HGT(IOBS,ILEV-1,IX2S(ILEV))
        ENDIF

      ENDDO

      !   Adjoint part
      !=================================================================

      ! Linearly interpolate all variables.
      ! Note we might want to distinguish between different interpolation methods
      ! here in the future, e.g., nearest-point for cloud/rain fields, but that's
      ! not done yet. 

      Z_HGT = 0.0_JPRB
      ZXLOC = 0.0_JPRB

      IX1 = IX1S(1)
      IX2 = IX2S(1)

      GPFULL%STORE_UA0(IOBS,0,IX1,:) = GPFULL%STORE_UA0(IOBS,0,IX1,:) + ZW1_5(1) * GPSLANT%STORE_UA0(IOBS,0,IH,:)
      GPFULL%STORE_UA0(IOBS,0,IX2,:) = GPFULL%STORE_UA0(IOBS,0,IX2,:) + ZW2_5(1) * GPSLANT%STORE_UA0(IOBS,0,IH,:)
      ZW1 = SUM(GPFULL5%STORE_UA0(IOBS,0,IX1,:) * GPSLANT%STORE_UA0(IOBS,0,IH,:))
      ZW2 = SUM(GPFULL5%STORE_UA0(IOBS,0,IX2,:) * GPSLANT%STORE_UA0(IOBS,0,IH,:))
      GPSLANT%STORE_UA0(IOBS,0,IH,:) = 0.0_JPRB

      DO ILEV = 1, GPFULL5%NFLEVG 
      
        IX1 = IX1S(ILEV)
        IX2 = IX2S(ILEV)

        ! Interpolate height of next level above for (approximate) calculation of displacement at next level
        IF (ILEV > 1) THEN
          GPFULL%HGT(IOBS,ILEV-1,IX1) = GPFULL%HGT(IOBS,ILEV-1,IX1) + ZW1_5(ILEV) * Z_HGT
          GPFULL%HGT(IOBS,ILEV-1,IX2) = GPFULL%HGT(IOBS,ILEV-1,IX2) + ZW2_5(ILEV) * Z_HGT
          ZW1 = ZW1 + GPFULL5%HGT(IOBS,ILEV-1,IX1) * Z_HGT
          ZW2 = ZW2 + GPFULL5%HGT(IOBS,ILEV-1,IX2) * Z_HGT
          Z_HGT = 0.0_JPRB
        ENDIF

        IF (GPFULL%NGEMS > 0) THEN
          GPFULL%GEMS(IOBS,ILEV,IX1,:) = GPFULL%GEMS(IOBS,ILEV,IX1,:) + ZW1_5(ILEV) * GPSLANT%GEMS(IOBS,ILEV,IH,:)
          GPFULL%GEMS(IOBS,ILEV,IX2,:) = GPFULL%GEMS(IOBS,ILEV,IX2,:) + ZW2_5(ILEV) * GPSLANT%GEMS(IOBS,ILEV,IH,:)
          ZW1 = ZW1 + SUM(GPFULL5%GEMS(IOBS,ILEV,IX1,:) * GPSLANT%GEMS(IOBS,ILEV,IH,:))
          ZW2 = ZW2 + SUM(GPFULL5%GEMS(IOBS,ILEV,IX2,:) * GPSLANT%GEMS(IOBS,ILEV,IH,:))
          GPSLANT%GEMS(IOBS,ILEV,IH,:) = 0.0_JPRB
        ENDIF

        GPFULL%PXZD(IOBS,ILEV-1,:,IX1) = GPFULL%PXZD(IOBS,ILEV-1,:,IX1) + ZW1_5(ILEV) * GPSLANT%PXZD(IOBS,ILEV-1,:,IH)
        GPFULL%PXZD(IOBS,ILEV-1,:,IX2) = GPFULL%PXZD(IOBS,ILEV-1,:,IX2) + ZW2_5(ILEV) * GPSLANT%PXZD(IOBS,ILEV-1,:,IH)
        ZW1 = ZW1 + SUM(GPFULL5%PXZD(IOBS,ILEV-1,:,IX1) * GPSLANT%PXZD(IOBS,ILEV-1,:,IH))
        ZW2 = ZW2 + SUM(GPFULL5%PXZD(IOBS,ILEV-1,:,IX2) * GPSLANT%PXZD(IOBS,ILEV-1,:,IH))
        GPSLANT%PXZD(IOBS,ILEV-1,:,IH) = 0.0_JPRB

        GPFULL%PXPD(IOBS,ILEV-1,:,IX1) = GPFULL%PXPD(IOBS,ILEV-1,:,IX1) + ZW1_5(ILEV) * GPSLANT%PXPD(IOBS,ILEV-1,:,IH)
        GPFULL%PXPD(IOBS,ILEV-1,:,IX2) = GPFULL%PXPD(IOBS,ILEV-1,:,IX2) + ZW2_5(ILEV) * GPSLANT%PXPD(IOBS,ILEV-1,:,IH)
        ZW1 = ZW1 + SUM(GPFULL5%PXPD(IOBS,ILEV-1,:,IX1) * GPSLANT%PXPD(IOBS,ILEV-1,:,IH))
        ZW2 = ZW2 + SUM(GPFULL5%PXPD(IOBS,ILEV-1,:,IX2) * GPSLANT%PXPD(IOBS,ILEV-1,:,IH))
        GPSLANT%PXPD(IOBS,ILEV-1,:,IH) = 0.0_JPRB

        GPFULL%PXZ(IOBS,ILEV,:,IX1) = GPFULL%PXZ(IOBS,ILEV,:,IX1) + ZW1_5(ILEV) * GPSLANT%PXZ(IOBS,ILEV,:,IH)
        GPFULL%PXZ(IOBS,ILEV,:,IX2) = GPFULL%PXZ(IOBS,ILEV,:,IX2) + ZW2_5(ILEV) * GPSLANT%PXZ(IOBS,ILEV,:,IH)
        ZW1 = ZW1 + SUM(GPFULL5%PXZ(IOBS,ILEV,:,IX1) * GPSLANT%PXZ(IOBS,ILEV,:,IH))
        ZW2 = ZW2 + SUM(GPFULL5%PXZ(IOBS,ILEV,:,IX2) * GPSLANT%PXZ(IOBS,ILEV,:,IH))
        GPSLANT%PXZ(IOBS,ILEV,:,IH) = 0.0_JPRB

        GPFULL%PXP(IOBS,ILEV,:,IX1) = GPFULL%PXP(IOBS,ILEV,:,IX1) + ZW1_5(ILEV) * GPSLANT%PXP(IOBS,ILEV,:,IH)
        GPFULL%PXP(IOBS,ILEV,:,IX2) = GPFULL%PXP(IOBS,ILEV,:,IX2) + ZW2_5(ILEV) * GPSLANT%PXP(IOBS,ILEV,:,IH)
        ZW1 = ZW1 + SUM(GPFULL5%PXP(IOBS,ILEV,:,IX1) * GPSLANT%PXP(IOBS,ILEV,:,IH))
        ZW2 = ZW2 + SUM(GPFULL5%PXP(IOBS,ILEV,:,IX2) * GPSLANT%PXP(IOBS,ILEV,:,IH))
        GPSLANT%PXP(IOBS,ILEV,:,IH) = 0.0_JPRB

        GPFULL%PXYB(IOBS,ILEV,:,IX1) = GPFULL%PXYB(IOBS,ILEV,:,IX1) + ZW1_5(ILEV) * GPSLANT%PXYB(IOBS,ILEV,:,IH)
        GPFULL%PXYB(IOBS,ILEV,:,IX2) = GPFULL%PXYB(IOBS,ILEV,:,IX2) + ZW2_5(ILEV) * GPSLANT%PXYB(IOBS,ILEV,:,IH)
        ZW1 = ZW1 + SUM(GPFULL5%PXYB(IOBS,ILEV,:,IX1) * GPSLANT%PXYB(IOBS,ILEV,:,IH))
        ZW2 = ZW2 + SUM(GPFULL5%PXYB(IOBS,ILEV,:,IX2) * GPSLANT%PXYB(IOBS,ILEV,:,IH))
        GPSLANT%PXYB(IOBS,ILEV,:,IH) = 0.0_JPRB

        GPFULL%STORE_UA1(IOBS,ILEV,IX1,:) = GPFULL%STORE_UA1(IOBS,ILEV,IX1,:) + ZW1_5(ILEV) * GPSLANT%STORE_UA1(IOBS,ILEV,IH,:)
        GPFULL%STORE_UA1(IOBS,ILEV,IX2,:) = GPFULL%STORE_UA1(IOBS,ILEV,IX2,:) + ZW2_5(ILEV) * GPSLANT%STORE_UA1(IOBS,ILEV,IH,:)
        ZW1 = ZW1 + SUM(GPFULL5%STORE_UA1(IOBS,ILEV,IX1,:) * GPSLANT%STORE_UA1(IOBS,ILEV,IH,:))
        ZW2 = ZW2 + SUM(GPFULL5%STORE_UA1(IOBS,ILEV,IX2,:) * GPSLANT%STORE_UA1(IOBS,ILEV,IH,:))
        GPSLANT%STORE_UA1(IOBS,ILEV,IH,:) = 0.0_JPRB

        GPFULL%STORE_UA0(IOBS,ILEV,IX1,:) = GPFULL%STORE_UA0(IOBS,ILEV,IX1,:) + ZW1_5(ILEV) * GPSLANT%STORE_UA0(IOBS,ILEV,IH,:)
        GPFULL%STORE_UA0(IOBS,ILEV,IX2,:) = GPFULL%STORE_UA0(IOBS,ILEV,IX2,:) + ZW2_5(ILEV) * GPSLANT%STORE_UA0(IOBS,ILEV,IH,:)
        ZW1 = ZW1 + SUM(GPFULL5%STORE_UA0(IOBS,ILEV,IX1,:) * GPSLANT%STORE_UA0(IOBS,ILEV,IH,:))
        ZW2 = ZW2 + SUM(GPFULL5%STORE_UA0(IOBS,ILEV,IX2,:) * GPSLANT%STORE_UA0(IOBS,ILEV,IH,:))
        GPSLANT%STORE_UA0(IOBS,ILEV,IH,:) = 0.0_JPRB

        ZW2 = ZW2 - ZW1
        ZW1 = 0.0_JPRB

        IF(ZW2_5A(ILEV) <= 1.0_JPRB)THEN
          ZXLOC = ZXLOC + ZW2/ZDX
        ENDIF
        ZW2 = 0.0_JPRB

        Z_HGT = Z_HGT + TAN(PZENITH(IOBS) * RPI / 180.0_JPRB) * ZXLOC
        ZXLOC = 0.0_JPRB

      ENDDO

      IF(GPFULL5%HGT(IOBS,GPFULL5%NFLEVG,1) >= 0.0_JPRB)THEN
        GPFULL%HGT(IOBS,GPFULL5%NFLEVG,1) = GPFULL%HGT(IOBS,GPFULL5%NFLEVG,1) + Z_HGT
      ENDIF
      Z_HGT = 0.0_JPRB

      ! Neglecting surface displacement here - maybe deal with it later
      GPFULL%STORE_SFC(IOBS,1,:) = GPFULL%STORE_SFC(IOBS,1,:) + GPSLANT%STORE_SFC(IOBS,IH,:)
 
    ELSE

      ! Just use first profile if zenith angle is missing or really nadir
      IF (GPFULL%NGEMS > 0) THEN
        GPFULL%GEMS(IOBS,:,1,:) = GPFULL%GEMS(IOBS,:,1,:) + GPSLANT%GEMS(IOBS,:,IH,:)
        GPSLANT%GEMS(IOBS,:,IH,:) = 0.0_JPRB
      ENDIF

      GPFULL%PXYB(IOBS,:,:,1) = GPFULL%PXYB(IOBS,:,:,1) + GPSLANT%PXYB(IOBS,:,:,IH) 
      GPSLANT%PXYB(IOBS,:,:,IH) = 0.0_JPRB

      GPFULL%PXZD(IOBS,:,:,1) = GPFULL%PXZD(IOBS,:,:,1) + GPSLANT%PXZD(IOBS,:,:,IH)
      GPSLANT%PXZD(IOBS,:,:,IH) = 0.0_JPRB

      GPFULL%PXPD(IOBS,:,:,1) = GPFULL%PXPD(IOBS,:,:,1) + GPSLANT%PXPD(IOBS,:,:,IH)
      GPSLANT%PXPD(IOBS,:,:,IH) = 0.0_JPRB

      GPFULL%PXZ(IOBS,:,:,1)  = GPFULL%PXZ(IOBS,:,:,1) + GPSLANT%PXZ(IOBS,:,:,IH)
      GPSLANT%PXZ(IOBS,:,:,IH) = 0.0_JPRB

      GPFULL%PXP(IOBS,:,:,1)  = GPFULL%PXP(IOBS,:,:,1) + GPSLANT%PXP(IOBS,:,:,IH)
      GPSLANT%PXP(IOBS,:,:,IH) = 0.0_JPRB

      GPFULL%STORE_UA1(IOBS,:,1,:)   = GPFULL%STORE_UA1(IOBS,:,1,:) + GPSLANT%STORE_UA1(IOBS,:,IH,:) 
      GPSLANT%STORE_UA1(IOBS,:,IH,:) = 0.0_JPRB

      GPFULL%STORE_UA0(IOBS,:,1,:)   = GPFULL%STORE_UA0(IOBS,:,1,:) &
       &                                          + GPSLANT%STORE_UA0(IOBS,:,IH,:) 
      GPSLANT%STORE_UA0(IOBS,:,IH,:) = 0.0_JPRB

      GPFULL%STORE_SFC(IOBS,1,:)     = GPFULL%STORE_SFC(IOBS,1,:) + GPSLANT%STORE_SFC(IOBS,IH,:)
      GPSLANT%STORE_SFC(IOBS,IH,:) = 0.0_JPRB
    ENDIF
  ENDDO
ENDIF


IF (LHOOK) CALL DR_HOOK('gom_plus_make_slant_path_ad',1,ZHOOK_HANDLE)

END SUBROUTINE GOM_PLUS_MAKE_SLANT_PATH_AD

END MODULE GOM_PLUS


