module gom_plus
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

! Modifications.
! --------------
!     A.Geer      17-Apr-2015   First version
!     A.Geer      31-Dec-2015   Finally removed the spurious vertical dimension 0:NFLEVG

!----------------------------------------------------------------------------

use parkind1 , only : jpim, jprb
use yomhook  , only : lhook, dr_hook
use gom_mod  , only : type_gom, gom_get, gom_set, gid, gom_is_interpolated, &
  & gom_missing_value, gom_subvar_number, gom_nflevg, gom_subvar_codes_get, &
  & gom_nhoriz
use yomobs   , only : lcachmt, lvdftraj, lvdfmin
use yomvert  , only : tvab,tveta !! yrvab
use intdyn_mod,only : yytxyb
use yomsta   , only : nlextrap
use yomct0   , only : lecmwf, lelam
use yoephy   , only : yrephy
use yomdimf  , only : yrdimf
use yoevdf   , only : nvtypes
use yomgem   , only : tgem
use yomcst   , only : rg
use yomcoctp , only : nscatt
use yommp0   , only : myproc
use yomvar   , only : nsim4d ! AJGDB it is wrong to use a DA module, but temporarily preserve existing behaviour
!use yomphy   , only : lrayfm15, lray, lmphys 
USE YOMPHY,    ONLY : YRPHY

implicit none

private

public type_gom_plus, gom_plus_create, gom_plus_destroy, gom_plus_dump, &
  & gems_type_ghg, gems_type_aero, gems_type_chem, gom_plus_read_dump, ih

type type_gom_plus
  integer(kind=jpim) :: ndlen, nflevg, nhoriz, nppm, nxyb, ngems
  real(kind=jprb), pointer :: orog  (:,:)    => null()
  real(kind=jprb), pointer :: al    (:,:)    => null()
  real(kind=jprb), pointer :: tstar (:,:)    => null()
  real(kind=jprb), pointer :: t0    (:,:)    => null()
  real(kind=jprb), pointer :: ts    (:,:)    => null() 
  real(kind=jprb), pointer :: ls    (:,:)    => null() 
  real(kind=jprb), pointer :: ci    (:,:)    => null() 
  real(kind=jprb), pointer :: ws    (:,:)    => null() 
  real(kind=jprb), pointer :: sn    (:,:)    => null() 
  real(kind=jprb), pointer :: u10n  (:,:)    => null() 
  real(kind=jprb), pointer :: v10n  (:,:)    => null() 
  real(kind=jprb), pointer :: u0    (:,:)    => null() 
  real(kind=jprb), pointer :: v0    (:,:)    => null() 
  real(kind=jprb), pointer :: chn   (:,:)    => null() 
  real(kind=jprb), pointer :: tcls  (:,:)    => null() 
  real(kind=jprb), pointer :: hucls (:,:)    => null() 
  real(kind=jprb), pointer :: ucls  (:,:)    => null() 
  real(kind=jprb), pointer :: vcls  (:,:)    => null() 
  real(kind=jprb), pointer :: nucls (:,:)    => null() 
  real(kind=jprb), pointer :: nvcls (:,:)    => null() 
  real(kind=jprb), pointer :: z0    (:,:)    => null() 
  real(kind=jprb), pointer :: wl    (:,:)    => null() 
  real(kind=jprb), pointer :: sst   (:,:)    => null() 
  real(kind=jprb), pointer :: veg   (:,:)    => null() 
  real(kind=jprb), pointer :: cptgz (:,:)    => null() 
  real(kind=jprb), pointer :: wet   (:,:)    => null() 
  real(kind=jprb), pointer :: qs    (:,:)    => null() 
  real(kind=jprb), pointer :: cpts  (:,:)    => null()  
  real(kind=jprb), pointer :: ri    (:,:)    => null()  
  real(kind=jprb), pointer :: bn    (:,:)    => null()  
  real(kind=jprb), pointer :: bm    (:,:)    => null()  
  real(kind=jprb), pointer :: bh    (:,:)    => null() 
  real(kind=jprb), pointer :: upd   (:,:)    => null() 
  real(kind=jprb), pointer :: arg   (:,:)    => null() 
  real(kind=jprb), pointer :: hv    (:,:)    => null() 
  real(kind=jprb), pointer :: z0h   (:,:)    => null() 
  real(kind=jprb), pointer :: wsi   (:,:)    => null() 
  real(kind=jprb), pointer :: rrr   (:,:)    => null() 
  real(kind=jprb), pointer :: rsn   (:,:)    => null() 
  real(kind=jprb), pointer :: es    (:,:)    => null()
  real(kind=jprb), pointer :: presh (:,:,:)  => null()
  real(kind=jprb), pointer :: presf (:,:,:)  => null()
  real(kind=jprb), pointer :: geoph (:,:,:)  => null()
  real(kind=jprb), pointer :: geopf (:,:,:)  => null()
  real(kind=jprb), pointer :: aphi  (:,:,:)  => null()
  real(kind=jprb), pointer :: cp    (:,:,:)  => null()
  real(kind=jprb), pointer :: rf    (:,:,:)  => null()
  real(kind=jprb), pointer :: kap   (:,:,:)  => null()
  real(kind=jprb), pointer :: uf    (:,:,:)  => null()
  real(kind=jprb), pointer :: vf    (:,:,:)  => null()
  real(kind=jprb), pointer :: tf    (:,:,:)  => null()
  real(kind=jprb), pointer :: qf    (:,:,:)  => null()
  real(kind=jprb), pointer :: qn    (:,:,:)  => null()
  real(kind=jprb), pointer :: o3f   (:,:,:)  => null()
  real(kind=jprb), pointer :: clwf  (:,:,:)  => null()
  real(kind=jprb), pointer :: ciwf  (:,:,:)  => null()
  real(kind=jprb), pointer :: ccf   (:,:,:)  => null()
  real(kind=jprb), pointer :: cswf  (:,:,:)  => null()
  real(kind=jprb), pointer :: crwf  (:,:,:)  => null()
  real(kind=jprb), pointer :: cgwf  (:,:,:)  => null()
  real(kind=jprb), pointer :: clwd  (:,:,:)  => null()
  real(kind=jprb), pointer :: ciwd  (:,:,:)  => null()
  real(kind=jprb), pointer :: ccd   (:,:,:)  => null()
  real(kind=jprb), pointer :: rfl   (:,:,:)  => null()
  real(kind=jprb), pointer :: sfl   (:,:,:)  => null()
  real(kind=jprb), pointer :: crfl  (:,:,:)  => null()
  real(kind=jprb), pointer :: csfl  (:,:,:)  => null()
  real(kind=jprb), pointer :: pfrc  (:,:,:)  => null()
  real(kind=jprb), pointer :: gems  (:,:,:,:) => null()
  integer(kind=jpim), pointer :: gems_igrib (:)  => null()
  integer(kind=jpim), pointer :: gems_type (:)   => null()
  real(kind=jprb), pointer :: pxp   (:,:,:,:) => null()
  real(kind=jprb), pointer :: pxpd  (:,:,:,:) => null()
  real(kind=jprb), pointer :: pxz   (:,:,:,:) => null()
  real(kind=jprb), pointer :: pxzd  (:,:,:,:) => null()
  real(kind=jprb), pointer :: pxyb  (:,:,:,:) => null()
  real(kind=jprb), private, pointer :: store_sfc(:,:,:) => null()
  real(kind=jprb), private, pointer :: store_ua0(:,:,:,:) => null()
  real(kind=jprb), private, pointer :: store_ua1(:,:,:,:) => null()
  real(kind=jprb), private, pointer :: store_ppm(:,:,:,:,:) => null()
end type

save

! In lieu of anything more complicated (a future enhancement...) this is 
! how we reduce the 2D-permitting arrays to 1D for the majority of obsops:
integer(kind=jpim), parameter :: ih=1

integer(kind=jpim), parameter :: gems_type_ghg = 1
integer(kind=jpim), parameter :: gems_type_aero = 2
integer(kind=jpim), parameter :: gems_type_chem = 3

integer(kind=jpim), parameter :: ngom_plus_filelen = 29

#include "abor1.intfb.h"
#include "ctstar.intfb.h"
#include "gpgeo.intfb.h"
#include "gprcp.intfb.h"
#include "gphpre.intfb.h"
#include "ppinit.intfb.h"
#include "ppinitz.intfb.h"
#include "ctstartl.intfb.h"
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

contains

! -------------------------------------------------------------
! Create and fill the structure
!
! kdlen  - length of obs dimension in arrays
! kposm  - array of GOM IDs of these observations
! kobtype- observation type, used to determine if a GOM variable is available
!
! ld_alloc_only and ld_derived_only allow the randomised B
!   to initialise variables not from GOM, but from random vectors.
!
! -------------------------------------------------------------
subroutine gom_plus_create(ydgem,gp,g,kdlen,kposm,kobtype,&
  & ld_surf,ld_alloc_only,ld_derived_only,gp5,g5,ld_ad)

type(tgem), intent(inout)      :: ydgem
type(type_gom_plus), intent(inout) :: gp
type(type_gom),      intent(inout) :: g ! AJGDB this should be an IN but rotate_uv is currently working in place..
integer(kind=jpim),  intent(in)    :: kdlen
integer(kind=jpim),  intent(in)    :: kposm(kdlen)
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 
logical, optional,   intent(in)    :: ld_alloc_only
logical, optional,   intent(in)    :: ld_derived_only
logical, optional,   intent(in)    :: ld_ad
type(type_gom_plus), optional, intent(in) :: gp5
type(type_gom), optional, intent(in) :: g5 

logical :: ll_alloc, ll_fill, ll_derived, lltl, llad
logical :: llsrg, llphys

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_create',0,zhook_handle)

lltl=.false.
llad=.false.
if(present(gp5) .and. present(g5)) then 
  ! triggers TL or AD mode, rather than direct...
  if(present(ld_ad)) then
    ! Adjoint mode only if ld_ad present and true, else TL
    llad=ld_ad
    lltl=.not.ld_ad
  else
    lltl=.true.
  endif
endif

ll_alloc  =.true.
ll_fill   =.true.
ll_derived=.true.
if (present(ld_alloc_only)) then
  if(ld_alloc_only)then
    ll_fill   =.false.
    ll_derived=.false.
  endif
endif
if (present(ld_derived_only)) then
  if(ld_derived_only)then
    ll_alloc=.false.
    ll_fill =.false.
  endif
endif

! Adjoint is done in 2 calls: 1) with ld_ad=.true. and ld_alloc_only=.true. 2) with just ld_ad=.true.
if (llad .and. .not. present(ld_alloc_only)) ll_alloc=.false.

if (ll_alloc) then

  ! Determine dimensions from the GOM itself, not from global modules that should be private
  gp%nppm   = yrdimf%nppm ! (!!!should be private) used by ppinint and pp routines
  gp%ndlen  = kdlen
  gp%nflevg = gom_nflevg(g) ! number of vertical levels
  if(kdlen > 0) then
    if(kposm(1)/=0) then
      ! number of horiz points in 2D goms, obtained from the GOMs
      ! Assume that nhoriz is constant within one set of obs (enforced by ecset.F90)
      gp%nhoriz = gom_nhoriz(g,kposm(1))
    else
      ! AJGDB hack to allow bgobs to call us with a fake kposm (all set to zero)
      gp%nhoriz=1
    endif
  else
    gp%nhoriz=0
  endif
  gp%nxyb=yytxyb%ndim !! again a sign of non-modular code

  ! Currently, the following variables are only allocated when they are present in the GOMS. It is intended
  ! to make this fully automatic so that ALL variables coming from GOMS are only allocated if the
  ! GOM itself is available.
  gp%ngems = 0
  if(gom_is_interpolated(g, gid%ghg,  kobtype))       gp%ngems=gp%ngems+gom_subvar_number(g, gid%ghg)
  if(gom_is_interpolated(g, gid%aero, kobtype))       gp%ngems=gp%ngems+gom_subvar_number(g, gid%aero)
  if(gom_is_interpolated(g, gid%chem_assim, kobtype)) gp%ngems=gp%ngems+gom_subvar_number(g, gid%chem_assim)

  llsrg = ( gom_is_interpolated(g, gid%s, kobtype) &
    & .or. gom_is_interpolated(g, gid%r, kobtype) &
    & .or. gom_is_interpolated(g, gid%g, kobtype))
  llphys = gom_is_interpolated(g, gid%phys, kobtype)

  call gom_plus_alloc(gp, kdlen, gp%nflevg, gp%nhoriz, gp%nppm, gp%nxyb, llsrg, llphys, gp%ngems)

  ! Zeroing is necessary when creating an adjoint variable, but slow, so not done otherwise
  if(llad) call gom_plus_zero(gp)

endif

if (lltl) then
  ! TL
  if (ll_fill)    call gom_plus_fill(ydgem,gp,g,kposm,kobtype,ld_surf,g5)
  if (ll_derived) call gom_plus_derived_tl(gp,gp5,kobtype,ld_surf)
elseif (llad) then
  ! AD
  if (ll_derived) call gom_plus_derived_ad(gp,gp5,kobtype,ld_surf)
  if (ll_fill)    call gom_plus_fill_ad(ydgem,gp,g,kposm,kobtype,ld_surf,g5)
  call gom_plus_zero(gp)
else
  ! Direct
  if (ll_fill)    call gom_plus_fill(ydgem,gp,g,kposm,kobtype,ld_surf)
  if (ll_derived) call gom_plus_derived(gp,kobtype,ld_surf)
endif

if (lhook) call dr_hook('gom_plus_create',1,zhook_handle)
end subroutine gom_plus_create

! --------------------------------------------------------------
! Fill gom_plus from gom. This is intended to be called
! in both direct and TL cases, and to be ignnorant of whether
! it is called for TL or direct usage. 
! AJGDB: any code where there
! is still a necessity to distinguish between direct and TL, or
! where a separate TL should ideally have been implemented 
! (e.g. veg or CI fudges, not actually used in TL) needs 
! to be moved in the future. Either to the model, or at least to 
! the "derived" part of the gom_plus.
! The point is that the GOMS also use the same routines for TL 
! and direct code, with the only difference being what variables
! are active. Ultimately, this will all be done automatically
! and in the gom_plus, variables which
! are not available from GOM will not even be allocated
! and any attempt to use them should fail with a "null pointer" error.
! --------------------------------------------------------------
subroutine gom_plus_fill(ydgem,gp,g,kposm,kobtype,ld_surf,g5)

type(tgem), intent(inout)      :: ydgem
type(type_gom_plus), intent(inout) :: gp
type(type_gom),      intent(inout) :: g ! should be just "in" but see rotate_uv
integer(kind=jpim),  intent(in)    :: kposm(gp%ndlen)
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 
type(type_gom), optional, intent(in) :: g5 ! we need to remove this and end any distinction between TL and direct

real(kind=jprb), dimension(gp%ndlen,gp%nhoriz) :: zcvh, ztvh, zcvl, ztvl
real(kind=jprb) :: zrtfreezsice, zrvcov(0:nvtypes)
integer(kind=jpim) :: jobs, jhoriz, igems, igems_start, isubvar
logical :: llgot, llgot1, llgot2, llgot3, lltl

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_fill',0,zhook_handle)

lltl = present(g5) 

! Rotation of winds on grids that don't align with N and E axes
! AJGDB As per above note, this should not really be done here but in the GOMS
! The need to reference NSIM4D to make sure this is done only once is 
! not nice - there needs to be a mechanism in the GOMS themselves to rotate once
! and once only.
if ( ydgem%nsttyp > 1 .or. lelam ) then
  if (gom_is_interpolated(g,gid%u,kobtype) .or. &
   & gom_is_interpolated(g,gid%ul,kobtype) .or. &
   & gom_is_interpolated(g,gid%cl_ucls,kobtype) .or. &
   & gom_is_interpolated(g,gid%cl_nucls,kobtype)) then
    if(.not.lltl) then
      !AJGDB this can be called once in traj or multiple times in min; it should work 
      !in both places but may not - more evidence this rotate needs doing elsewhere
      if (nsim4d==0) call rotate_uv(gp%ndlen,gp%nflevg,gp%nhoriz,kposm,g)
    else
      call rotate_uv(gp%ndlen,gp%nflevg,gp%nhoriz,kposm,g,g5)
    endif
  endif
endif

!CP zrtfreezice/zrvcov initialisations
!CP normally plays the former behaviour (until cy42, pre-oops), splitted in preints/preintr routines
!CP to note that surf_inq returns zrtfreezsice=271.46_jprb (cy43)
call surf_inq(yrephy%ysurf,prtfreezsice=zrtfreezsice)
if ( ld_surf .and. &
 & (YRPHY%lmphys .or. yrephy%lephys) .and. &
 & (YRPHY%lrayfm15 .or. .not. YRPHY%lray) ) &
 & call surf_inq(yrephy%ysurf,prvcov=zrvcov)

do jobs = 1,gp%ndlen

  ! orography
  llgot = gom_get(g, kposm(jobs), gid%orog, gp%orog(jobs,:))
  if ((.not.llgot).and.(.not.lltl)) then
    call abor1('gom_plus: orography undefined')
  endif

  ! albedo 
  llgot = gom_get(g, kposm(jobs), gid%vf_albf, gp%al(jobs,:))

  ! AJGDB U10N, V10N, WS, TS, Z0, SN in preint/s used to have "set_missing=0.0" only in the TL
  ! AJGDB ultimately no-one should rely on this as in the future, where missing, the relevant gom_plus pointer 
  ! will be NULL
  llgot = gom_get(g, kposm(jobs), gid%rr_t, gp%ts(jobs,:), pset_missing=0.0_jprb)

  llgot = gom_get(g, kposm(jobs), gid%sb_q, gp%ws(jobs,:), pset_missing=0.0_jprb)
  if(.not.llgot) then
    llgot = gom_get(g, kposm(jobs), gid%rr_w, gp%ws(jobs,:), pset_missing=0.0_jprb)
  endif
  ! AJGDB this is nasty - surely if one obsop needs a units conversion it can do it locally?
  if(.not.ld_surf) gp%ws(jobs,:) = gp%ws(jobs,:)/1000._jprb

  llgot = gom_get(g, kposm(jobs), gid%sg_f, gp%sn(jobs,:), pset_missing=0.0_jprb)
  ! AJGDB this is nasty - surely if one obsop needs a units conversion it can do it locally?
  if(.not.ld_surf) gp%sn(jobs,:) = gp%sn(jobs,:)/1000._jprb

  llgot = gom_get(g, kposm(jobs), gid%vd_10nu, gp%u10n(jobs,:), pset_missing=0.0_jprb)
  llgot = gom_get(g, kposm(jobs), gid%vd_10nv, gp%v10n(jobs,:), pset_missing=0.0_jprb)
  llgot = gom_get(g, kposm(jobs), gid%vd_upd,  gp%upd(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%vf_z0f,  gp%z0(jobs,:), pset_missing=0.0_jprb)
  if (lecmwf .and. ld_surf) then
    ! AJGDB please, can't we agree on units????
    gp%z0(jobs,:)=gp%z0(jobs,:)/rg
  endif

  ! lsm and sea ice 
  !CP shifted after ts initialization as it is required for gp%ci (MF recipe)
  !CP I agree, MF should implement the EC's way (but the seaice field is still missing)
  if(.not.lltl) then
    llgot = gom_get(g, kposm(jobs), gid%vf_lsm,  gp%ls(jobs,:))
    if (lecmwf) then
      llgot = gom_get(g, kposm(jobs), gid%vf_ci, gp%ci(jobs,:))
    else
      gp%ci(jobs,:)=0.0_jprb
      ! AJGDB preserving old behaviour of preintr.F90 vs. preints.F90
      ! AJGDB this really should not be here anyway (best solution:
      ! get the seaice from the model through the GOM...)
      if( .not. ld_surf) then 
        where(gp%ts(jobs,:) < zrtfreezsice) gp%ci(jobs,:) = 1._jprb - gp%ls(jobs,:)
      else
        where(gp%ts(jobs,:) < zrtfreezsice) gp%ci(jobs,:) = 1._jprb
      endif
    endif
  else
    ! AJGDB no TL usage in hoptl but foremerly set to zero anyway. Ultimately these should 
    ! be null pointers if TL, if not interpolated with GOM!
    gp%ls(jobs,:) = 0.0_jprb
    gp%ci(jobs,:) = 0.0_jprb
  endif

  if(.not.lltl) then
    gp%wl(jobs,:) = 1.0_jprb ! gom modernisation: this used to be done in the old cobs.f90 but seemed rather pointless
  else
    gp%wl(jobs,:) = 0.0_jprb ! AJGDB pre-oops - this is/was never used in TL and seems ever more pointless
  endif

  llgot = gom_get(g, kposm(jobs), gid%vf_ucur,  gp%u0(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%vf_vcur,  gp%v0(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%ws_char,  gp%chn(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_tcls,  gp%tcls(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_hucls, gp%hucls(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_ucls, gp%ucls(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_vcls, gp%vcls(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_nucls, gp%nucls(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%cl_nvcls, gp%nvcls(jobs,:))


  llgot = gom_get(g, kposm(jobs),   gid%rr_t_ocean, gp%sst(jobs,:)) 
  if (.not.llgot) then
    ! surface temperature needs to be stored in psst5 whether rr_t_ocean
    ! (surf. temp. interpolated with lsm) is used or not
    gp%sst(jobs,:)=gp%ts(jobs,:)
  endif

  if(ld_surf .and. (.not.lltl)) then
    if (lecmwf) then
      ! Fudge veg, because it is only used for surbound, which does not reflect
      ! the ecmwf surface parameterization, anyhow. if it is needed for some
      ! more serious purpose, the arrays tvl,tvh,cvl,cvh should be ouput 
      ! AJGDB basically ECMWF should just send VEG through the GOMS rather
      ! than trying to fudge it here. At least fudge it in the model, not here!
      llgot  = gom_get(g, kposm(jobs), gid%vf_cvh, zcvh(jobs,:)) 
      llgot1 = gom_get(g, kposm(jobs), gid%vf_tvh, ztvh(jobs,:))
      llgot2 = gom_get(g, kposm(jobs), gid%vf_cvl, zcvl(jobs,:))
      llgot3 = gom_get(g, kposm(jobs), gid%vf_tvl, ztvl(jobs,:))
      if(llgot.and.llgot1.and.llgot2.and.llgot3) then
        gp%veg(jobs,:)=&
          & zcvh(jobs,:)*zrvcov(nint(ztvh(jobs,:)))+&
          & zcvl(jobs,:)*zrvcov(nint(ztvl(jobs,:)))  
      else
        gp%veg(jobs,:)=gom_missing_value
      endif
    else
      llgot = gom_get(g, kposm(jobs), gid%vf_veg, gp%veg(jobs,:))
    endif
  else
    ! AJGDB usual note that this case (unused gom variable in TL case) should be expected to be a NULL 
    ! pointer in the future
    gp%veg(jobs,:)=0.0_jprb
  endif

  ! Canari land-surface variables from PPOBSAC (AJGDB) 
  llgot = gom_get(g, kposm(jobs), gid%vv_arg, gp%arg(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%vv_hv,  gp%hv (jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%vv_z0h, gp%z0h(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%vv_sab, gp%wsi(jobs,:))

  ! Canari snow stuff (?) from PPOBSN (AJGDB) Note that "SN" is already available
  llgot = gom_get(g, kposm(jobs), gid%x2_prwa, gp%rrr(jobs,:))
  llgot = gom_get(g, kposm(jobs), gid%x2_prsn, gp%rsn(jobs,:))

  ! surface pressure - presh processing is completed in "gom_plus_derived"
  llgot = gom_get(g, kposm(jobs), gid%sp, gp%presh(jobs,gp%nflevg,:))
  if (.not.llgot) then
    call abor1('gom_plus: surface pressure undefined')
  endif

  llgot = gom_get(g, kposm(jobs), gid%u, gp%uf(jobs,:,:))
  if(.not. llgot) then
    if(gom_get(g, kposm(jobs), gid%ul, gp%uf(jobs,gp%nflevg,:))) then
      ! This situation occurs for observations where interpolating
      ! the whole vertical profile would be a waste.
      do jhoriz=1,gp%nhoriz
        gp%uf(jobs,1:gp%nflevg-1,jhoriz) = gp%uf(jobs,gp%nflevg,jhoriz)
      enddo
    else
      call abor1('gom_plus: gp%uf undefined')
    endif
  endif

  llgot = gom_get(g, kposm(jobs), gid%v, gp%vf(jobs,1:gp%nflevg,:))
  if(.not. llgot) then
    if(gom_get(g, kposm(jobs), gid%vl, gp%vf(jobs,gp%nflevg,:))) then
      do jhoriz=1,gp%nhoriz
        gp%vf(jobs,1:gp%nflevg-1,jhoriz) = gp%vf(jobs,gp%nflevg,jhoriz)
      enddo
    else
      call abor1('gom_plus: gp%vf undefined')
    endif
  endif

  llgot = gom_get(g, kposm(jobs), gid%t, gp%tf(jobs,1:gp%nflevg,:))
  if(.not. llgot) then
    if(gom_get(g, kposm(jobs), gid%tl, gp%tf(jobs,gp%nflevg,:))) then
      do jhoriz=1,gp%nhoriz
        gp%tf(jobs,1:gp%nflevg-1,jhoriz) = gp%tf(jobs,gp%nflevg,jhoriz)
      enddo
    else
      call abor1('gom_plus: gp%tf undefined')
    endif
  endif

  llgot = gom_get(g, kposm(jobs), gid%q, gp%qf(jobs,1:gp%nflevg,:))
  if(.not. llgot) then
    if(gom_get(g, kposm(jobs), gid%ql, gp%qf(jobs,gp%nflevg,:))) then
      do jhoriz=1,gp%nhoriz
        gp%qf(jobs,1:gp%nflevg-1,jhoriz) = gp%qf(jobs,gp%nflevg,jhoriz)
      enddo
    else
      call abor1('gom_plus: gp%qf undefined')
    endif
  endif

  ! initialisation of ozone for rttov
  ! AJGDB gp%o3f(jobs,1:gp%nflevg,:) = 1.e-07 ! AJGDB this probably doesn't work as it will be overwritten...
  ! AJGDB let's see if this works - we need to tell later on (e.g. hradp_ml) if we have a valid O3 field or not:
  ! llgot = gom_get(g, kposm(jobs), gid%o3, gp%o3f(jobs,1:nflevg,:), pset_missing=0.0_jprb)
  llgot = gom_get(g, kposm(jobs), gid%o3, gp%o3f(jobs,1:gp%nflevg,:))

  ! AJGDB L,I,A were always set to 0 when missing in direct and TL case - this could be misleading and we 
  ! could try to remove it in the future. 
  llgot = gom_get(g, kposm(jobs), gid%l, gp%clwf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)
  llgot = gom_get(g, kposm(jobs), gid%i, gp%ciwf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)
  llgot = gom_get(g, kposm(jobs), gid%a, gp%ccf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)

  if (gom_is_interpolated(g, gid%s, kobtype)) &
    & llgot = gom_get(g, kposm(jobs), gid%s, gp%cswf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)

  if (gom_is_interpolated(g, gid%r, kobtype)) &
    & llgot = gom_get(g, kposm(jobs), gid%r, gp%crwf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)

  if (gom_is_interpolated(g, gid%g, kobtype)) &
    & llgot = gom_get(g, kposm(jobs), gid%g, gp%cgwf(jobs,1:gp%nflevg,:), pset_missing=0.0_jprb)

  ! AJGDB we should consider unifying some of these all-sky microwave variables with the above
  if (gom_is_interpolated(g, gid%phys, kobtype)) then
    llgot = gom_get(g, kposm(jobs), gid%phys, 1, gp%clwd(jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 2, gp%ciwd(jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 3, gp%ccd (jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 4, gp%rfl (jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 5, gp%sfl (jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 6, gp%crfl(jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 7, gp%csfl(jobs,1:gp%nflevg,:))
    llgot = gom_get(g, kposm(jobs), gid%phys, 8, gp%pfrc(jobs,1:gp%nflevg,:))
  endif

  igems = 0
  if(gom_is_interpolated(g, gid%ghg, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%ghg)
      igems = igems+1
      llgot = gom_get(g, kposm(jobs), gid%ghg, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems))  
      gp%gems_type(igems) = gems_type_ghg   
    enddo
    call gom_subvar_codes_get(g, gid%ghg, gp%gems_igrib(igems_start:igems)) 
  endif

  if(gom_is_interpolated(g, gid%aero, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%aero)
      igems = igems+1
      llgot = gom_get(g, kposm(jobs), gid%aero, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems))  
      gp%gems_type(igems) = gems_type_aero   
    enddo
    call gom_subvar_codes_get(g, gid%aero, gp%gems_igrib(igems_start:igems)) 
  endif

  if(gom_is_interpolated(g, gid%chem_assim, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%chem_assim)
      igems = igems+1
      llgot = gom_get(g, kposm(jobs), gid%chem_assim, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems))  
      gp%gems_type(igems) = gems_type_chem  
    enddo
    call gom_subvar_codes_get(g, gid%chem_assim, gp%gems_igrib(igems_start:igems)) 
  endif

enddo

if (lhook) call dr_hook('gom_plus_fill',1,zhook_handle)
end subroutine gom_plus_fill

! --------------------------------------------------------------
! Fill gom_plus from gom 
! (in adjoint sense it is of course, fill gom from gom_plus)
!
! Not all variables available in the direct and TL have yet
! been added here; they will need to be if used in the future.
! --------------------------------------------------------------
subroutine gom_plus_fill_ad(ydgem,gp,g,kposm,kobtype,ld_surf,g5)

type(tgem), intent(inout)      :: ydgem
type(type_gom_plus), intent(inout) :: gp
type(type_gom),      intent(inout) :: g ! should be just "in" but see rotate_uv
integer(kind=jpim),  intent(in)    :: kposm(gp%ndlen)
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 
type(type_gom),      intent(in)    :: g5 

integer(kind=jpim) :: jobs
integer(kind=jpim) :: igems, igems_start, isubvar
logical :: llset
real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_fill_ad',0,zhook_handle)

do  jobs = 1,gp%ndlen

  ! AJGDB this is all horrible: 
  if(lecmwf .and. ld_surf) gp%z0(jobs,:) = gp%z0(jobs,:)/rg
  if(.not.ld_surf) gp%ws(jobs,:) = gp%ws(jobs,:)/1000._jprb
  if(.not.ld_surf) gp%sn(jobs,:) = gp%sn(jobs,:)/1000._jprb

  llset = gom_set(g, kposm(jobs), gid%rr_t,    gp%ts(jobs,:),   ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%vf_z0f,  gp%z0(jobs,:),   ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%vd_10nu, gp%u10n(jobs,:), ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%vd_10nv, gp%v10n(jobs,:), ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%sb_q,    gp%ws(jobs,:),   ldsum=.true.)
  if(.not.llset) then
    llset = gom_set(g, kposm(jobs), gid%rr_w,  gp%ws(jobs,:),   ldsum=.true.)
  endif
  llset = gom_set(g, kposm(jobs), gid%sg_f,    gp%sn(jobs,:),   ldsum=.true.)

  llset = gom_set(g, kposm(jobs), gid%u, gp%uf(jobs,1:gp%nflevg,:), ldsum=.true.)
  if(.not.llset) then
    llset = gom_set(g, kposm(jobs), gid%ul, sum(gp%uf(jobs,1:gp%nflevg,:),dim=1), ldsum=.true.)
  endif

  llset = gom_set(g, kposm(jobs), gid%v, gp%vf(jobs,1:gp%nflevg,:), ldsum=.true.)
  if(.not.llset) then
    llset = gom_set(g, kposm(jobs), gid%vl, sum(gp%vf(jobs,1:gp%nflevg,:),dim=1), ldsum=.true.)
  endif

  llset = gom_set(g, kposm(jobs), gid%t, gp%tf(jobs,1:gp%nflevg,:), ldsum=.true.)
  if(.not.llset) then
    llset = gom_set(g, kposm(jobs), gid%tl, sum(gp%tf(jobs,1:gp%nflevg,:),dim=1), ldsum=.true.)
  endif

  llset = gom_set(g, kposm(jobs), gid%q, gp%qf(jobs,1:gp%nflevg,:), ldsum=.true.)
  if(.not.llset) then
    llset = gom_set(g, kposm(jobs), gid%ql, sum(gp%qf(jobs,1:gp%nflevg,:),dim=1), ldsum=.true.)
  endif

  llset = gom_set(g, kposm(jobs), gid%o3, gp%o3f (jobs,1:gp%nflevg,:), ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%l,  gp%clwf(jobs,1:gp%nflevg,:), ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%i,  gp%ciwf(jobs,1:gp%nflevg,:), ldsum=.true.)
  llset = gom_set(g, kposm(jobs), gid%a,  gp%ccf (jobs,1:gp%nflevg,:), ldsum=.true.)

  igems = 0
  if(gom_is_interpolated(g, gid%ghg, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%ghg)
      igems = igems+1
      llset = gom_set(g, kposm(jobs), gid%ghg, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems), ldsum=.true.)  
    enddo
  endif

  if(gom_is_interpolated(g, gid%aero, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%aero)
      igems = igems+1
      llset = gom_set(g, kposm(jobs), gid%aero, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems), ldsum=.true.)  
    enddo
  endif

  if(gom_is_interpolated(g, gid%chem_assim, kobtype)) then
    igems_start = igems+1
    do isubvar = 1,gom_subvar_number(g, gid%chem_assim)
      igems = igems+1
      llset = gom_set(g, kposm(jobs), gid%chem_assim, isubvar, gp%gems(jobs,1:gp%nflevg,:,igems), ldsum=.true.)  
    enddo
  endif

  if (gom_is_interpolated(g, gid%phys, kobtype)) then
    llset = gom_set(g, kposm(jobs), gid%phys, 1, gp%clwd(jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 2, gp%ciwd(jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 3, gp%ccd (jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 4, gp%rfl (jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 5, gp%sfl (jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 6, gp%crfl(jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 7, gp%csfl(jobs,1:gp%nflevg,:), ldsum=.true.)
    llset = gom_set(g, kposm(jobs), gid%phys, 8, gp%pfrc(jobs,1:gp%nflevg,:), ldsum=.true.)
  endif

  llset = gom_set(g, kposm(jobs), gid%sp, gp%presh(jobs,gp%nflevg,:), ldsum=.true.)

enddo

if ( ydgem%nsttyp > 1 .or. lelam ) then
  if (gom_is_interpolated(g,gid%u,kobtype) .or. &
   & gom_is_interpolated(g,gid%ul,kobtype) .or. &
   & gom_is_interpolated(g,gid%cl_ucls,kobtype) .or. &
   & gom_is_interpolated(g,gid%cl_nucls,kobtype)) then
    call rotate_uv(gp%ndlen,gp%nflevg,gp%nhoriz,kposm,g,g5,ld_ad=.true.)
  endif
endif

if (lhook) call dr_hook('gom_plus_fill_ad',1,zhook_handle)
end subroutine gom_plus_fill_ad

! --------------------------------------------------------------
! Compute quantities derived from GOM variables
! AJGDB we have two options here: (a) keep the model isolated from the observation
! world and interpolate this stuff across in the GOMS and possible do vertical
! interpolation in the GOMS (at extra cost)  or (b) accept
! that we need to use model functions to manipulate model variables in a way
! consistent with the model, which is a key part of many osbervation operators.
! --------------------------------------------------------------
subroutine gom_plus_derived(gp,kobtype,ld_surf)

USE YOMVERT, ONLY : YRVAB !! TEMPORARY OLIVIER

type(type_gom_plus), intent(inout) :: gp
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 

logical :: llvdf5
integer(kind=jpim) :: jhoriz, jlev
real(kind=jprb) :: zaphih (gp%ndlen,0:gp%nflevg,gp%nhoriz) ! geopotential on model half levels for surface fields
real(kind=jprb) :: zuf(gp%ndlen),zvf(gp%ndlen),zh10(gp%ndlen)
real(kind=jprb) :: zhook_handle

!!type(tvab) :: yrvab !! OLIVIER temporary addition just to compile


if (lhook) call dr_hook('gom_plus_derived',0,zhook_handle)

do jhoriz = 1,gp%nhoriz

  ! AJGDB to bit-replicate existing code, no TL of this exists, though that is obviously wrong!
  ! (either L,I,A is never used in assimilation, not thoroughly tested, or there never are negative
  ! values in the direct)
  where ( gp%clwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%clwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  where ( gp%ciwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ciwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  where ( gp%ccf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ccf(:,1:gp%nflevg,jhoriz) = 0.0_jprb

  gp%presh(:,gp%nflevg,jhoriz) = exp(gp%presh(:,gp%nflevg,jhoriz))

  call gphpre(gp%ndlen,gp%nflevg,1,gp%ndlen,yrvab,gp%presh(:,:,jhoriz), &
    & pxyb=gp%pxyb(:,:,:,jhoriz), presf=gp%presf(:,:,jhoriz))

  call gprcp(gp%ndlen,1,gp%ndlen,gp%nflevg, pq=gp%qf(:,1:gp%nflevg,jhoriz), &
    & pcp=gp%cp(:,:,jhoriz), pr=gp%rf(:,:,jhoriz), pkap=gp%kap(:,:,jhoriz))

  ! geopotential calculation
  do jlev=0,gp%nflevg-1
    gp%geoph(:,jlev,jhoriz)=0.0_jprb
  enddo
  gp%geoph(:,gp%nflevg,jhoriz)=gp%orog(:,jhoriz)

  call gpgeo(gp%ndlen,1,gp%ndlen,gp%nflevg,gp%geoph(:,:,jhoriz),gp%geopf(:,:,jhoriz),&
    & gp%tf(:,1:gp%nflevg,jhoriz), gp%rf(:,:,jhoriz), &
    & gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz), gp%pxyb(:,:,yytxyb%m_alph,jhoriz))

  ! compution of aux. arrays for vertical interpolations
  ! AJGDB some of tthis stuff may belong more logically in a pp-preparation routine

  ! vertical interpolations in p
  call ppinit(gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,gp%presh(:,:,jhoriz), &
    & gp%presf(:,:,jhoriz),gp%pxp(:,:,:,jhoriz),gp%pxpd(:,:,:,jhoriz))

  ! vertical interpolations in z
  call ppinitz(gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,gp%geoph(:,:,jhoriz), &
    & gp%geopf(:,:,jhoriz),gp%pxz(:,:,:,jhoriz),gp%pxzd(:,:,:,jhoriz))

  ! compute t* and t0
  call ctstar(gp%ndlen,1,gp%ndlen,&
    & gp%tf(:,nlextrap,jhoriz),gp%presh(:,gp%nflevg,jhoriz), &
    & gp%presf(:,nlextrap,jhoriz),gp%orog(:,jhoriz),&
    & gp%tstar(:,jhoriz),gp%t0(:,jhoriz))

enddo

if(ld_surf) then

  do jhoriz = 1,gp%nhoriz

    ! AJGDB I don't understand why the surface operators need their own mutant
    ! geopotential, but OK, we might as well make it:
    zaphih(:,gp%nflevg,jhoriz)=0.0_jprb
    call gpgeo(gp%ndlen,1,gp%ndlen,gp%nflevg,zaphih(:,:,jhoriz),gp%aphi(:,:,jhoriz),&
      & gp%tf(:,1:gp%nflevg,jhoriz),gp%rf(:,:,jhoriz),&      
      & gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz), gp%pxyb(:,:,yytxyb%m_alph,jhoriz))

  enddo

  ! AJGDB more exceptionalism - we shouldn't need to check all these logicals...
  if (lecmwf .or. (.not. lcachmt)) then

    ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
    ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
    ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
    ! not just make it universally available?
    llvdf5=.false.
    llvdf5=(lvdftraj.and.(kobtype == nscatt)) ! currently, limited usage to scatt data

    do jhoriz = 1,gp%nhoriz

      ! correct for ocean current
      if (yrephy%lecurr) then
        zuf=gp%uf(:,gp%nflevg,jhoriz)-gp%u0(:,jhoriz)
        zvf=gp%vf(:,gp%nflevg,jhoriz)-gp%v0(:,jhoriz)
      else
        zuf=gp%uf(:,gp%nflevg,jhoriz)
        zvf=gp%vf(:,gp%nflevg,jhoriz)
      endif

      ! compute the roughness length over sea
      if (.not.lecmwf) then
        call rousea(gp%ndlen,1,gp%ndlen,gp%aphi(:,gp%nflevg,jhoriz),&
          & gp%uf(:,gp%nflevg,jhoriz),gp%vf(:,gp%nflevg,jhoriz),gp%ls(:,jhoriz),gp%z0(:,jhoriz))  
      endif
      if (llvdf5) then
        zh10(1:gp%ndlen)=10.0_jprb*rg
        call z0sea(gp%ndlen,1,gp%ndlen,zh10(:),&
          & gp%u10n(:,jhoriz),gp%v10n(:,jhoriz),gp%ls(:,jhoriz),gp%chn(:,jhoriz),gp%z0(:,jhoriz))  
      endif

      ! new thermodynamic variable and boundary conditions.
      call qneg(gp%ndlen,1,gp%ndlen,gp%qf(:,gp%nflevg,jhoriz),gp%qn(:,gp%nflevg,jhoriz))
      call surbound(&
        & gp%ndlen,1,gp%ndlen,&
        & gp%aphi(:,gp%nflevg,jhoriz),gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),&
        & gp%ts(:,jhoriz),gp%presh(:,gp%nflevg,jhoriz),&
        & gp%ws(:,jhoriz),gp%veg(:,jhoriz),gp%wl(:,jhoriz),&
        & gp%sn(:,jhoriz),gp%ls(:,jhoriz),&
        & gp%es(:,jhoriz),gp%cptgz(:,jhoriz),gp%wet(:,jhoriz),gp%qs(:,jhoriz),gp%cpts(:,jhoriz))  

      ! computation of the modified roughness lengths.
      if (llvdf5) then
        call exchco_vdf(gp%ndlen,1,gp%ndlen,&
          & zuf(:),zvf(:),gp%u10n(:,jhoriz),gp%v10n(:,jhoriz),&
          & gp%aphi(:,gp%nflevg,jhoriz),gp%z0(:,jhoriz),&
          & gp%ri(:,jhoriz),gp%bn(:,jhoriz),gp%bm(:,jhoriz))
      else
        call exchco(&
          & gp%ndlen,1,gp%ndlen,&
          & gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),&
          & gp%aphi(:,gp%nflevg,jhoriz),zaphih(:,gp%nflevg,jhoriz),gp%rf(:,gp%nflevg,jhoriz),&
          & gp%ts(:,jhoriz),zuf(:),zvf(:),gp%z0(:,jhoriz),gp%wet(:,jhoriz),gp%qs(:,jhoriz),&
          & gp%ri(:,jhoriz),gp%bn(:,jhoriz),gp%bm(:,jhoriz),gp%bh(:,jhoriz))  
      endif

    enddo
  endif

endif

if (lhook) call dr_hook('gom_plus_derived',1,zhook_handle)
end subroutine gom_plus_derived

! --------------------------------------------------------------
! Compute quantities derived from GOM variables - TL
! --------------------------------------------------------------
subroutine gom_plus_derived_tl(gp,gp5,kobtype,ld_surf)

USE YOMVERT, ONLY : YRVAB !! TEMPORARY OLIVIER

type(type_gom_plus), intent(inout) :: gp
type(type_gom_plus), intent(in)    :: gp5
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 

logical :: llvdf5
logical :: llun5(gp%ndlen) ! Allow perturbations in UN10
integer(kind=jpim) :: jhoriz, jlev
real(kind=jprb), dimension(gp%ndlen,0:gp%nflevg) :: zaphih, zaphih5 ! geopotential for surface fields
real(kind=jprb), dimension(gp%ndlen,gp%nflevg) :: zaphif5  
real(kind=jprb), dimension(gp%ndlen) :: zuf,zvf,zh10,zuf5,zvf5,zh105

!!type(tvab) :: yrvab !! OLIVIER temporary addition just to compile

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_derived_tl',0,zhook_handle)

do jhoriz=1,gp%nhoriz

  ! AJGDB to bit-replicate prior code, no TL of this direct code exists, though that is obviously wrong!
  ! (either L,I,A is never used in assimilation, not thoroughly tested, or there never are negative 
  ! values in the direct)
  !where ( gp%clwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%clwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  !where ( gp%ciwf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ciwf(:,1:gp%nflevg,jhoriz) = 0.0_jprb
  !where ( gp%ccf(:,1:gp%nflevg,jhoriz) < 0.0_jprb) gp%ccf(:,1:gp%nflevg,jhoriz) = 0.0_jprb

  gp%presh(:,gp%nflevg,jhoriz) = gp5%presh(:,gp%nflevg,jhoriz)*gp%presh(:,gp%nflevg,jhoriz)

  call gphpretl(gp%ndlen,gp%nflevg,1,gp%ndlen,yrvab,gp%presh(:,:,jhoriz),gp5%presh(:,:,jhoriz),&
    & pxyb=gp%pxyb(:,:,:,jhoriz),pxyb5=gp5%pxyb(:,:,:,jhoriz),presf=gp%presf(:,:,jhoriz))

  call gprcptl (gp%ndlen,1,gp%ndlen,gp%nflevg,pq=gp%qf(:,1:gp%nflevg,jhoriz),&
              &pcp=gp%cp(:,:,jhoriz),pr=gp%rf(:,:,jhoriz),pkap=gp%kap(:,:,jhoriz),&
              &pcp5=gp5%cp(:,:,jhoriz),pr5=gp5%rf(:,:,jhoriz))

  ! geop. calculation
  do jlev=0,gp%nflevg
    gp%geoph(1:gp%ndlen,jlev,jhoriz)=0.0_jprb
  enddo

  call gpgeotl (gp%ndlen,1,gp%ndlen,gp%nflevg,&
    & gp%geoph(:,:,jhoriz),gp%geopf(:,:,jhoriz),&
    & gp%tf(:,1:gp%nflevg,jhoriz),gp%rf(:,:,jhoriz),&
    & gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp%pxyb(:,:,yytxyb%m_alph,jhoriz),&
    & gp5%tf(:,1:gp%nflevg,jhoriz),gp5%rf(:,:,jhoriz),&
    & gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))


  ! compution of aux. arrays for vertical interpolations

  ! vertical interpolations in p
  call ppinittl (gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,gp%presh(:,:,jhoriz),gp%presf(:,:,jhoriz),&
    & gp%pxp(:,:,:,jhoriz),gp%pxpd(:,:,:,jhoriz),gp5%presh(:,:,jhoriz),gp5%presf(:,:,jhoriz),&
    & gp5%pxp(:,:,:,jhoriz))

  ! vertical interpolations in z
  call ppinitztl (gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,&
    & gp%geoph(:,:,jhoriz),gp%geopf(:,:,jhoriz),&
    & gp%pxz(:,:,:,jhoriz),gp%pxzd(:,:,:,jhoriz),&
    & gp5%pxz(:,:,:,jhoriz))  

  ! compute t* and t0
  call ctstartl (gp%ndlen,1,gp%ndlen,&
    & gp%tf(:,nlextrap,jhoriz),gp%presh(:,gp%nflevg,jhoriz),gp%presf(:,nlextrap,jhoriz),&
    & gp%tstar(:,jhoriz),gp%t0(:,jhoriz),&
    & gp5%tf(:,nlextrap,jhoriz),gp5%presh(:,gp%nflevg,jhoriz),&
    & gp5%presf(:,nlextrap,jhoriz))  

enddo

! AJGDB more exceptionalism - we shouldn't need to check all these logicals...
if(ld_surf .and. (lecmwf .or. (.not. lcachmt))) then

  ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
  ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
  ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
  ! not just make it universally available?
  llvdf5=.false.
  llvdf5=(lvdftraj.and.(kobtype == nscatt)) ! currently, limited usage to scatt data

  do jhoriz=1,gp%nhoriz

    ! AJGDB that extra surface geop. calculation again. Is this really necessary given what we do above?
    zaphih5(:,gp%nflevg)=0.0_jprb
    zaphih (:,gp%nflevg)=0.0_jprb
    zaphif5 (:,gp%nflevg)=0.0_jprb ! zaphih5 needs to be recomputed; gp5 is IN only
    call gpgeo(gp%ndlen,1,gp%ndlen,gp%nflevg,zaphih5(:,:),zaphif5(:,:),&
      & gp5%tf(:,1:gp%nflevg,jhoriz),gp5%rf(:,:,jhoriz),gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),&
      & gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))
    call gpgeotl(gp%ndlen,1,gp%ndlen,gp%nflevg,&
      & zaphih(:,:),gp%aphi(:,:,jhoriz),&
      & gp%tf(:,1:gp%nflevg,jhoriz),gp%rf(:,:,jhoriz),gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz),&
      & gp%pxyb(:,:,yytxyb%m_alph,jhoriz),gp5%tf(:,1:gp%nflevg,jhoriz),gp5%rf(:,:,jhoriz),&
      & gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))  
    ! correct for ocean current
    if (yrephy%lecurr) then
      zuf5=gp5%uf(:,gp%nflevg,jhoriz)-gp5%u0(:,jhoriz)
      zvf5=gp5%vf(:,gp%nflevg,jhoriz)-gp5%v0(:,jhoriz)
    else
      zuf5=gp5%uf(:,gp%nflevg,jhoriz)
      zvf5=gp5%vf(:,gp%nflevg,jhoriz)
    endif
    zuf=gp%uf(:,gp%nflevg,jhoriz)
    zvf=gp%vf(:,gp%nflevg,jhoriz)

    ! compute the roughness length over sea
    if(.not.lecmwf) then
      call rouseatl(gp%ndlen,1,gp%ndlen,&
        & gp5%aphi(:,gp%nflevg,jhoriz),gp5%uf(:,gp%nflevg,jhoriz),gp5%vf(:,gp%nflevg,jhoriz),gp5%ls(:,jhoriz),&
        & gp%aphi (:,gp%nflevg,jhoriz),gp%uf (:,gp%nflevg,jhoriz),gp%vf (:,gp%nflevg,jhoriz),&
        & gp%z0(:,jhoriz))  
    endif
    if (llvdf5) then
      zh105=10.0_jprb*rg
      zh10 = 0.0_jprb
      call z0seatl(gp%ndlen,1,gp%ndlen,&
        & zh105,gp5%u10n(:,jhoriz),gp5%v10n(:,jhoriz),gp5%ls(:,jhoriz),gp5%chn(:,jhoriz),&
        & zh10 ,gp%u10n(:,jhoriz) ,gp%v10n(:,jhoriz),&
        & gp%z0(:,jhoriz))
    endif

    ! new thermodynamic variable and boundary conditions.
    call qnegtl(gp%ndlen,1,gp%ndlen,gp5%qf(:,gp%nflevg,jhoriz),gp%qf(:,gp%nflevg,jhoriz),gp%qn(:,gp%nflevg,jhoriz))
    call surboundtl(gp%ndlen,1,gp%ndlen,&
      & gp5%qn(:,gp%nflevg,jhoriz),gp5%tf(:,gp%nflevg,jhoriz),gp5%ts(:,jhoriz),gp5%presh(:,gp%nflevg,jhoriz),&
      & gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),gp%ts(:,jhoriz),gp%presh(:,gp%nflevg,jhoriz),&
      & gp%aphi(:,gp%nflevg,jhoriz),&
      & gp5%ws(:,jhoriz),gp5%veg(:,jhoriz),gp5%wl(:,jhoriz),gp5%sn(:,jhoriz),gp5%ls(:,jhoriz),&
      & gp%ws(:,jhoriz),gp%veg(:,jhoriz),gp%wl(:,jhoriz),gp%sn(:,jhoriz),&
      & gp5%es(:,jhoriz),gp5%wet(:,jhoriz),gp5%qs(:,jhoriz),&
      & gp%wet(:,jhoriz),gp%qs(:,jhoriz),gp%cptgz(:,jhoriz),gp%cpts(:,jhoriz))  

    ! computation of the modified roughness lengths.
    if(llvdf5) then
      if(any(gp5%upd(:,jhoriz)==gom_missing_value)) then
        llun5=.false.
      else
        llun5=lvdfmin.and.(gp5%upd(:,jhoriz) > 0.5_jprb)
      endif
      call exchco_vdftl(gp%ndlen,1,gp%ndlen,llun5,&
        & zuf5,zvf5,gp5%u10n(:,jhoriz),gp5%v10n(:,jhoriz),&
        & gp5%aphi(:,gp%nflevg,jhoriz),gp5%z0(:,jhoriz),&
        & zuf,zvf,gp%u10n(:,jhoriz) ,gp%v10n(:,jhoriz) ,&
        & gp%aphi (:,gp%nflevg,jhoriz),gp%z0(:,jhoriz) ,&
        & gp%bn(:,jhoriz) ,gp%bm(:,jhoriz))
    else
      call exchcotl(gp%ndlen,1,gp%ndlen,&
        & gp5%qn(:,gp%nflevg,jhoriz),gp5%tf(:,gp%nflevg,jhoriz),&
        & gp5%aphi(:,gp%nflevg,jhoriz),zaphih5(:,gp%nflevg),gp5%rf(:,gp%nflevg,jhoriz),&
        & gp5%ts(:,jhoriz),gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),&
        & gp%aphi(:,gp%nflevg,jhoriz),zaphih(:,gp%nflevg),gp%rf(:,gp%nflevg,jhoriz),gp%ts(:,jhoriz),&
        & zuf5,zvf5,gp5%z0(:,jhoriz),&
        & zuf,zvf,gp%z0(:,jhoriz) ,&
        & gp5%wet(:,jhoriz),gp5%qs(:,jhoriz),&
        & gp%wet(:,jhoriz),gp%qs(:,jhoriz),&
        & gp5%ri(:,jhoriz),&
        & gp%bn(:,jhoriz),gp%bm(:,jhoriz),gp%bh(:,jhoriz))  
    endif

  enddo
endif

if (lhook) call dr_hook('gom_plus_derived_tl',1,zhook_handle)
end subroutine gom_plus_derived_tl

! --------------------------------------------------------------
! Compute quantities derived from GOM variables - Adjoint
! --------------------------------------------------------------
subroutine gom_plus_derived_ad(gp,gp5,kobtype,ld_surf)

USE YOMVERT, ONLY : YRVAB,YRVETA !! TEMPORARY OLIVIER

type(type_gom_plus), intent(inout) :: gp
type(type_gom_plus), intent(in)    :: gp5
integer(kind=jpim),  intent(in)    :: kobtype
logical,             intent(in)    :: ld_surf 

logical :: llvdf5
logical :: llun5(gp%ndlen) ! Allow perturbations in UN10
integer(kind=jpim) :: jhoriz, jlev
real(kind=jprb), dimension(gp%ndlen,0:gp%nflevg) :: zaphih, zaphih5 ! geopotential on model levels for surface fields
real(kind=jprb), dimension(gp%ndlen,gp%nflevg) :: zaphif5  
real(kind=jprb), dimension(gp%ndlen) :: zuf,zvf,zh10,zuf5,zvf5,zh105,zqs,zwet

!!type(tvab) :: yrvab !! OLIVIER temporary addition just to compile
!!type(tveta) :: yrveta !! OLIVIER temporary addition just to compile

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_derived_ad',0,zhook_handle)

if(ld_surf .and. (lecmwf .or. (.not. lcachmt))) then

  ! AJGDB (next two lines) we need to try to remove this kind of module-driven exceptionalism. 
  ! If this stuff is strictly limited to scatterometer data it may be best part of a self-contained 
  ! scatterometer observation operator. If it is potentially useful for other obstypes, why 
  ! not just make it universally available?
  llvdf5=.false.
  llvdf5=(lvdftraj.and.(kobtype == nscatt)) ! currently, limited usage to scatt data

  do jhoriz=1,gp%nhoriz

    zqs (1:gp%ndlen)=0.0_jprb
    zwet(1:gp%ndlen)=0.0_jprb
    zuf (1:gp%ndlen)=0.0_jprb
    zvf (1:gp%ndlen)=0.0_jprb
    zh10(1:gp%ndlen)=0.0_jprb
    zaphih5(1:gp%ndlen,gp%nflevg)=0.0_jprb
    zaphih(1:gp%ndlen,0:gp%nflevg)=0.0_jprb
    zaphif5(1:gp%ndlen,gp%nflevg)=0.0_jprb

    ! Correct for ocean current
    if (yrephy%lecurr) then
      zuf5(1:gp%ndlen)=gp5%uf(1:gp%ndlen,gp%nflevg,jhoriz)-gp5%u0(1:gp%ndlen,jhoriz)
      zvf5(1:gp%ndlen)=gp5%vf(1:gp%ndlen,gp%nflevg,jhoriz)-gp5%v0(1:gp%ndlen,jhoriz)
    else
      zuf5(1:gp%ndlen)=gp5%uf(1:gp%ndlen,gp%nflevg,jhoriz)
      zvf5(1:gp%ndlen)=gp5%vf(1:gp%ndlen,gp%nflevg,jhoriz)
    endif

    call gpgeo(gp%ndlen,1,gp%ndlen,gp%nflevg,zaphih5(:,:),zaphif5(:,:),&
      & gp5%tf(:,1:gp%nflevg,jhoriz),gp5%rf(:,:,jhoriz),gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),&
      & gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))

    ! Thermodynamic variables and drag coefficients
    if(llvdf5) then
      if(any(gp5%upd(:,jhoriz)==gom_missing_value)) then
        llun5=.false.
      else
        llun5=lvdfmin.and.(gp5%upd(:,jhoriz) > 0.5_jprb)
      endif
      call exchco_vdfad(gp%ndlen,1,gp%ndlen,llun5,&
        & zuf5,zvf5,gp5%u10n(:,jhoriz),gp5%v10n(:,jhoriz),&
        & zaphif5(:,gp%nflevg),gp5%z0(:,jhoriz),&
        & zuf,zvf,gp%u10n(:,jhoriz) ,gp%v10n(:,jhoriz) ,&
        & gp%aphi (:,gp%nflevg,jhoriz),gp%z0(:,jhoriz) ,&
        & gp%bn(:,jhoriz) ,gp%bm(:,jhoriz))
    else
      call exchcoad(gp%ndlen,1,gp%ndlen,&
        & gp5%qn(:,gp%nflevg,jhoriz),gp5%tf(:,gp%nflevg,jhoriz),&
        & zaphif5(:,gp%nflevg),zaphih5(:,gp%nflevg),gp5%rf(:,gp%nflevg,jhoriz),&
        & gp5%ts(:,jhoriz),gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),&
        & gp%aphi(:,gp%nflevg,jhoriz),zaphih(:,gp%nflevg),gp%rf(:,gp%nflevg,jhoriz),gp%ts(:,jhoriz),&
        & zuf5(:),zvf5(:),gp5%z0(:,jhoriz),&
        & gp%uf(:,gp%nflevg,jhoriz),gp%vf(:,gp%nflevg,jhoriz),gp%z0(:,jhoriz),&
        & gp5%wet(:,jhoriz),gp5%qs(:,jhoriz),&
        & gp%wet(:,jhoriz),gp%qs(:,jhoriz),&
        & gp5%ri(:,jhoriz),&
        & gp%bn(:,jhoriz),gp%bm(:,jhoriz),gp%bh(:,jhoriz))  
    endif

    call surboundad(gp%ndlen,1,gp%ndlen,&
      & gp5%qn(:,gp%nflevg,jhoriz),gp5%tf(:,gp%nflevg,jhoriz),gp5%ts(:,jhoriz),gp5%presh(:,gp%nflevg,jhoriz),&
      & gp%qn(:,gp%nflevg,jhoriz),gp%tf(:,gp%nflevg,jhoriz),gp%ts(:,jhoriz),gp%presh(:,gp%nflevg,jhoriz),&
      & gp%aphi(:,gp%nflevg,jhoriz),&
      & gp5%ws(:,jhoriz),gp5%veg(:,jhoriz),gp5%wl(:,jhoriz),gp5%sn(:,jhoriz),gp5%ls(:,jhoriz),&
      & gp%ws(:,jhoriz),gp%veg(:,jhoriz),gp%wl(:,jhoriz),gp%sn(:,jhoriz),&
      & gp5%es(:,jhoriz),gp5%wet(:,jhoriz),gp5%qs(:,jhoriz),&
      & gp%wet(:,jhoriz),gp%qs(:,jhoriz),&
      & gp%cptgz(:,jhoriz),gp%cpts(:,jhoriz))  

    call qnegad(gp%ndlen,1,gp%ndlen,gp5%qf(:,gp%nflevg,jhoriz),gp%qf(:,gp%nflevg,jhoriz),gp%qn(:,gp%nflevg,jhoriz))

    ! Adjoint of the roughness length over sea
    if(.not.lecmwf) then
      call rouseaad(gp%ndlen,1,gp%ndlen,&
        & zaphif5(:,gp%nflevg),gp5%uf(:,gp%nflevg,jhoriz),gp5%vf(:,gp%nflevg,jhoriz),gp5%ls(:,jhoriz),&
        & gp%aphi(:,gp%nflevg,jhoriz),gp%uf(:,gp%nflevg,jhoriz),gp%vf(:,gp%nflevg,jhoriz),&
        & gp%z0(:,jhoriz))  
    endif
    if (llvdf5) then
      zh105(1:gp%ndlen)=10.0_jprb*rg
      call z0seaad(gp%ndlen,1,gp%ndlen,&
        & zh105,gp5%u10n(:,jhoriz),gp5%v10n(:,jhoriz),gp5%ls(:,jhoriz),gp5%chn(:,jhoriz),&
        & zh10,gp%u10n(:,jhoriz),gp%v10n(:,jhoriz) ,&
        & gp%z0(:,jhoriz))  
      zh10 (1:gp%ndlen)= 0.0_jprb
    endif

    ! Correct for ocean current
    ! AJGDB I am suspicious this (copied from old preint routines) is not TL/AD correct,
    ! or is at least confusing - see the TL equivalent is keyed on lecurr.
    if (llvdf5) then
      gp%uf(1:gp%ndlen,gp%nflevg,jhoriz)=gp%uf(1:gp%ndlen,gp%nflevg,jhoriz)+zuf(1:gp%ndlen)
      gp%vf(1:gp%ndlen,gp%nflevg,jhoriz)=gp%vf(1:gp%ndlen,gp%nflevg,jhoriz)+zvf(1:gp%ndlen)
    endif

    ! Adjoint of of geopotential on model levels
    call gpgeoad(gp%ndlen,1,gp%ndlen,gp%nflevg,yrveta%vfe_rdetah,zaphih,gp%aphi(:,:,jhoriz),&
      & gp%tf(:,1:gp%nflevg,jhoriz),gp%rf(:,:,jhoriz),&
      & gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp%pxyb(:,:,yytxyb%m_alph,jhoriz),gp5%tf(:,1:gp%nflevg,jhoriz),&
      & gp5%rf(:,:,jhoriz),gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))  

  enddo
endif

do jhoriz=1,gp%nhoriz

  call ctstarad(gp%ndlen,1,gp%ndlen,&
    & gp%tf(:,nlextrap,jhoriz),gp%presh(:,gp%nflevg,jhoriz),gp%presf(:,nlextrap,jhoriz),&
    & gp%tstar(:,jhoriz),gp%t0(:,jhoriz),&
    & gp5%tf(:,nlextrap,jhoriz),gp5%presh(:,gp%nflevg,jhoriz),&
    & gp5%presf(:,nlextrap,jhoriz))  

  call ppinitza(gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,&
    & gp%geoph(:,:,jhoriz),gp%geopf(:,:,jhoriz),&
    & gp%pxz(:,:,:,jhoriz),gp%pxzd(:,:,:,jhoriz),&
    & gp5%pxz(:,:,:,jhoriz))  

  call ppinitad(gp%ndlen,1,gp%ndlen,gp%nflevg,gp%nppm,gp%presh(:,:,jhoriz),gp%presf(:,:,jhoriz),&
    & gp%pxp(:,:,:,jhoriz),gp%pxpd(:,:,:,jhoriz),gp5%presh(:,:,jhoriz),gp5%presf(:,:,jhoriz),&
    & gp5%pxp(:,:,:,jhoriz))

  call gpgeoad(gp%ndlen,1,gp%ndlen,gp%nflevg,&
    & yrveta%vfe_rdetah,gp%geoph(:,:,jhoriz),gp%geopf(:,:,jhoriz),&
    & gp%tf(:,1:gp%nflevg,jhoriz),gp%rf(:,:,jhoriz),&
    & gp%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp%pxyb(:,:,yytxyb%m_alph,jhoriz),&
    & gp5%tf(:,1:gp%nflevg,jhoriz),gp5%rf(:,:,jhoriz),&
    & gp5%pxyb(:,:,yytxyb%m_lnpr,jhoriz),gp5%pxyb(:,:,yytxyb%m_alph,jhoriz))

  call gprcpad (gp%ndlen,1,gp%ndlen,gp%nflevg,pq=gp%qf(:,1:gp%nflevg,jhoriz),&
    & pcp=gp%cp(:,:,jhoriz),pr=gp%rf(:,:,jhoriz),&
    & pkap=gp%kap(:,:,jhoriz),pcp5=gp5%cp(:,:,jhoriz),pr5=gp5%rf(:,:,jhoriz))

  call gphpread(gp%ndlen,gp%nflevg,1,gp%ndlen,yrvab,gp%presh(:,:,jhoriz),gp5%presh(:,:,jhoriz), &
    & pxyb=gp%pxyb(:,:,:,jhoriz),pxyb5=gp5%pxyb(:,:,:,jhoriz),presf=gp%presf(:,:,jhoriz))

  gp%presh(:,gp%nflevg,jhoriz)=gp5%presh(:,gp%nflevg,jhoriz)*gp%presh(:,gp%nflevg,jhoriz)

enddo

if (lhook) call dr_hook('gom_plus_derived_ad',1,zhook_handle)
end subroutine gom_plus_derived_ad

! -------------------------------------------------------------
! Allocate memory

! AJGDB allocate everything, just like in hop where these were automatic variables
! for the future we might want only to allocate what we need, looking at
! the GOM first.

! -------------------------------------------------------------
subroutine gom_plus_alloc(gp, kdlen, kflevg, khoriz, kppm, kxyb, &
 & ldsrg, ldphys, kgems)

type(type_gom_plus), intent(inout) :: gp
integer(kind=jpim),  intent(in)    :: kdlen, kflevg, khoriz, kppm, kxyb
logical, intent(in)                :: ldsrg, ldphys
integer(kind=jpim), intent(in)     :: kgems 

real(kind=jprb)    :: zhook_handle
integer(kind=jpim) :: insfc, inua0, inua1, inppvar

if (lhook) call dr_hook('gom_plus_alloc',0,zhook_handle)

! Number of components must be managed manually by people adding new
! fields to the gom_plus: (AJGDB - all this could be done more elegantly 
! and safely in future using "fields" code to manage these pointers)
insfc = 40
allocate(gp%store_sfc(kdlen, khoriz, insfc))

gp%orog => gp%store_sfc(:,:,1)
gp%al   => gp%store_sfc(:,:,2)
gp%tstar=> gp%store_sfc(:,:,3)
gp%t0   => gp%store_sfc(:,:,4)
gp%ts   => gp%store_sfc(:,:,5)
gp%ls   => gp%store_sfc(:,:,6)
gp%ci   => gp%store_sfc(:,:,7)
gp%ws   => gp%store_sfc(:,:,8)
gp%sn   => gp%store_sfc(:,:,9)
gp%u10n => gp%store_sfc(:,:,10)
gp%v10n => gp%store_sfc(:,:,11)
gp%u0   => gp%store_sfc(:,:,12)
gp%v0   => gp%store_sfc(:,:,13)
gp%chn  => gp%store_sfc(:,:,14)
gp%tcls => gp%store_sfc(:,:,15)
gp%hucls=> gp%store_sfc(:,:,16)
gp%z0   => gp%store_sfc(:,:,17)
gp%wl   => gp%store_sfc(:,:,18)
gp%sst  => gp%store_sfc(:,:,19)
gp%veg  => gp%store_sfc(:,:,20)
gp%cptgz=> gp%store_sfc(:,:,21)
gp%wet  => gp%store_sfc(:,:,22)
gp%qs   => gp%store_sfc(:,:,23)
gp%cpts => gp%store_sfc(:,:,24)  
gp%ri   => gp%store_sfc(:,:,25)  
gp%bn   => gp%store_sfc(:,:,26)  
gp%bm   => gp%store_sfc(:,:,27)  
gp%bh   => gp%store_sfc(:,:,28) 
gp%upd  => gp%store_sfc(:,:,29) 
gp%arg  => gp%store_sfc(:,:,30) 
gp%hv   => gp%store_sfc(:,:,31) 
gp%z0h  => gp%store_sfc(:,:,32) 
gp%wsi  => gp%store_sfc(:,:,33) 
gp%rrr  => gp%store_sfc(:,:,34) 
gp%rsn  => gp%store_sfc(:,:,35) 
gp%es   => gp%store_sfc(:,:,36) 
gp%ucls => gp%store_sfc(:,:,37) 
gp%vcls => gp%store_sfc(:,:,38) 
gp%nucls => gp%store_sfc(:,:,39) 
gp%nvcls => gp%store_sfc(:,:,40) 

inua0 = 2
allocate(gp%store_ua0(kdlen,0:kflevg, khoriz, inua0))

inua1 = 15
if(ldphys .and. ldsrg) call abor1('gom_plus: gom should not simultaneously contain PHYS and S, R or G')
if(ldsrg) inua1=inua1+3
if(ldphys) inua1=inua1+8
allocate(gp%store_ua1(kdlen, kflevg, khoriz, inua1))

gp%presf => gp%store_ua1(:,:,:,1)
gp%geopf => gp%store_ua1(:,:,:,2)
gp%aphi  => gp%store_ua1(:,:,:,3)
gp%cp    => gp%store_ua1(:,:,:,4)
gp%rf    => gp%store_ua1(:,:,:,5)
gp%kap   => gp%store_ua1(:,:,:,6)

gp%uf  => gp%store_ua1(:,:,:,7)
gp%vf  => gp%store_ua1(:,:,:,8)
gp%tf  => gp%store_ua1(:,:,:,9)
gp%qf  => gp%store_ua1(:,:,:,10)
gp%qn  => gp%store_ua1(:,:,:,11)
gp%o3f => gp%store_ua1(:,:,:,12)
gp%clwf=> gp%store_ua1(:,:,:,13)
gp%ciwf=> gp%store_ua1(:,:,:,14)
gp%ccf => gp%store_ua1(:,:,:,15)
if (ldsrg) then
  gp%cswf=> gp%store_ua1(:,:,:,16)
  gp%crwf=> gp%store_ua1(:,:,:,17)
  gp%cgwf=> gp%store_ua1(:,:,:,18)
endif
if (ldphys) then
  gp%clwd=> gp%store_ua1(:,:,:,16)
  gp%ciwd=> gp%store_ua1(:,:,:,17)
  gp%ccd => gp%store_ua1(:,:,:,18)
  gp%rfl => gp%store_ua1(:,:,:,19)
  gp%sfl => gp%store_ua1(:,:,:,20)
  gp%crfl=> gp%store_ua1(:,:,:,21)
  gp%csfl=> gp%store_ua1(:,:,:,22)
  gp%pfrc=> gp%store_ua1(:,:,:,23)
endif

! AJGDB p296 of Metcalf et al. suggests that pointer assignment should preserve the
! array bounds of the target. In practice it does not and it has to be specified
! explicitly with (1:,0:,1:). Is this a compiler bug?
! AJGDB2 Could be perhaps be done (neater?) with real, dimension(1:,0:,1:)::presh??
! AJGDB3 also most of the 0:kflevg dimensions are for the convenience of the
! vertical interpolation, not the user!

! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now

#if defined(__GFORTRAN__) && ((__GNUC__ == 4) && (__GNUC_MINOR__ == 9) && (__GNUC_PATCHLEVEL__ == 2))
allocate(gp%presh(kdlen,0:kflevg, khoriz))
allocate(gp%geoph(kdlen,0:kflevg, khoriz))
#else
gp%presh(1:,0:,1:)=> gp%store_ua0(:,:,:,1)
gp%geoph(1:,0:,1:)=> gp%store_ua0(:,:,:,2)
#endif

inppvar = 4
allocate(gp%store_ppm(kdlen,0:kflevg, kppm, khoriz, inppvar))
! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now
#if defined(__GFORTRAN__) && ((__GNUC__ == 4) && (__GNUC_MINOR__ == 9) && (__GNUC_PATCHLEVEL__ == 2))
allocate(gp%pxp(kdlen,0:kflevg, kppm, khoriz))
allocate(gp%pxpd(kdlen,0:kflevg, kppm, khoriz))
allocate(gp%pxz(kdlen,0:kflevg, kppm, khoriz))
allocate(gp%pxzd(kdlen,0:kflevg, kppm, khoriz))
#else
gp%pxp (1:,0:,1:,1:)=> gp%store_ppm(:,:,:,:,1)
gp%pxpd(1:,0:,1:,1:)=> gp%store_ppm(:,:,:,:,2)
gp%pxz (1:,0:,1:,1:)=> gp%store_ppm(:,:,:,:,3)
gp%pxzd(1:,0:,1:,1:)=> gp%store_ppm(:,:,:,:,4)
#endif

allocate(gp%pxyb(kdlen, kflevg, kxyb, khoriz))

allocate(gp%gems(kdlen,kflevg,khoriz,kgems))
allocate(gp%gems_igrib(kgems))
allocate(gp%gems_type(kgems))


if (lhook) call dr_hook('gom_plus_alloc',1,zhook_handle)
end subroutine gom_plus_alloc

! -------------------------------------------------------------
! Deallocate memory and nullify dangling pointers, in case
! the gom plus is re-used.
! -------------------------------------------------------------
subroutine gom_plus_destroy(gp)

type(type_gom_plus), intent(inout) :: gp

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_destroy',0,zhook_handle)

deallocate(gp%store_sfc)
deallocate(gp%store_ua0)
deallocate(gp%store_ua1)
deallocate(gp%store_ppm)
deallocate(gp%gems)
deallocate(gp%gems_igrib)
deallocate(gp%gems_type)
deallocate(gp%pxyb)

nullify(gp%orog )
nullify(gp%al   )
nullify(gp%tstar)
nullify(gp%t0   )
nullify(gp%ts   ) 
nullify(gp%ls   ) 
nullify(gp%ci   ) 
nullify(gp%ws   ) 
nullify(gp%sn   ) 
nullify(gp%u10n ) 
nullify(gp%v10n ) 
nullify(gp%u0   ) 
nullify(gp%v0   ) 
nullify(gp%chn  ) 
nullify(gp%tcls ) 
nullify(gp%hucls) 
nullify(gp%ucls) 
nullify(gp%vcls) 
nullify(gp%nucls) 
nullify(gp%nvcls) 
nullify(gp%z0   ) 
nullify(gp%wl   ) 
nullify(gp%sst  ) 
nullify(gp%veg  ) 
nullify(gp%cptgz) 
nullify(gp%wet  ) 
nullify(gp%qs   ) 
nullify(gp%cpts )  
nullify(gp%ri   )  
nullify(gp%bn   )  
nullify(gp%bm   )  
nullify(gp%bh   ) 
nullify(gp%upd  ) 
nullify(gp%arg  ) 
nullify(gp%hv   ) 
nullify(gp%z0h  ) 
nullify(gp%wsi  ) 
nullify(gp%rrr  ) 
nullify(gp%rsn  ) 
nullify(gp%es   )
nullify(gp%presh)
nullify(gp%presf)
nullify(gp%geoph)
nullify(gp%geopf)
nullify(gp%aphi )
nullify(gp%cp   )
nullify(gp%rf   )
nullify(gp%kap  )
nullify(gp%uf   )
nullify(gp%vf   )
nullify(gp%tf   )
nullify(gp%qf   )
nullify(gp%qn   )
nullify(gp%o3f  )
nullify(gp%clwf )
nullify(gp%ciwf )
nullify(gp%ccf  )
nullify(gp%cswf )
nullify(gp%crwf )
nullify(gp%cgwf )
nullify(gp%clwd )
nullify(gp%ciwd )
nullify(gp%ccd  )
nullify(gp%rfl  )
nullify(gp%sfl  )
nullify(gp%crfl )
nullify(gp%csfl )
nullify(gp%pfrc )
nullify(gp%pxp  )
nullify(gp%pxpd )
nullify(gp%pxz  )
nullify(gp%pxzd )

if (lhook) call dr_hook('gom_plus_destroy',1,zhook_handle)
end subroutine gom_plus_destroy

! --------------------------------------------------------------
! Dump GOM plus to a file: used for debugging and test harnesses
! AJGDB not thread or multi-process safe yet. Intended for single 
! obs experiments where that is not an issue.
! --------------------------------------------------------------
subroutine gom_plus_dump(gp, kset)

type(type_gom_plus), intent(in) :: gp
integer(kind=jpim), intent(in) :: kset

real(kind=jprb) :: zhook_handle
integer(kind=jpim) :: iu
character(len=ngom_plus_filelen):: clfilename

if (lhook) call dr_hook('gom_plus_dump',0,zhook_handle)

call gom_plus_make_filename(kset, clfilename)
open(newunit=iu,file=clfilename,status='replace',action='write',form='unformatted')

write(iu) gp%ndlen, gp%nflevg, gp%nhoriz, gp%nppm, gp%nxyb, &
  & gp%ngems, associated(gp%cswf), associated(gp%clwd)

write(iu) gp%store_sfc
write(iu) gp%store_ua0
write(iu) gp%store_ua1
write(iu) gp%store_ppm
write(iu) gp%gems
write(iu) gp%gems_igrib
write(iu) gp%gems_type
write(iu) gp%pxyb

close(iu)

if (lhook) call dr_hook('gom_plus_dump',1,zhook_handle)
end subroutine gom_plus_dump

! --------------------------------------------------------------
! Read GOM plus from dump file: used for debugging and test harnesses
! AJGDB not thread or multi-process safe yet. Intended for single 
! obs experiments where that is not an issue. May become something
! more widely applicable (at cost of much disk space) in future.
! --------------------------------------------------------------
subroutine gom_plus_read_dump(gp, kset)

type(type_gom_plus), intent(inout) :: gp
integer(kind=jpim), intent(in) :: kset

logical :: llsrg, llphys
real(kind=jprb) :: zhook_handle
integer(kind=jpim) :: iu
character(len=ngom_plus_filelen):: clfilename

if (lhook) call dr_hook('gom_plus_read_dump',0,zhook_handle)

call gom_plus_make_filename(kset, clfilename)
open(newunit=iu,file=clfilename,status='old',action='read',form='unformatted')

read(iu) gp%ndlen, gp%nflevg, gp%nhoriz, gp%nppm, gp%nxyb, gp%ngems, llsrg, llphys

call gom_plus_alloc(gp, gp%ndlen, gp%nflevg, gp%nhoriz, gp%nppm, gp%nxyb, llsrg, llphys, gp%ngems)

read(iu) gp%store_sfc
read(iu) gp%store_ua0

! This is a bug in Gfortran 4.9.2 - so we provide a work-around for now
#if defined(__GFORTRAN__) && ((__GNUC__ == 4) && (__GNUC_MINOR__ == 9) && (__GNUC_PATCHLEVEL__ == 2))

gp%presh(1:,0:,1:)=gp%store_ua0(:,:,:,1)
gp%geoph(1:,0:,1:)=gp%store_ua0(:,:,:,2)

#endif

read(iu) gp%store_ua1
read(iu) gp%store_ppm

#if defined(__GFORTRAN__) && ((__GNUC__ == 4) && (__GNUC_MINOR__ == 9) && (__GNUC_PATCHLEVEL__ == 2))
gp%pxp (1:,0:,1:,1:)=gp%store_ppm(:,:,:,:,1)
gp%pxpd(1:,0:,1:,1:)=gp%store_ppm(:,:,:,:,2)
gp%pxz (1:,0:,1:,1:)=gp%store_ppm(:,:,:,:,3)
gp%pxzd(1:,0:,1:,1:)=gp%store_ppm(:,:,:,:,4)
#endif

read(iu) gp%gems
read(iu) gp%gems_igrib
read(iu) gp%gems_type
read(iu) gp%pxyb

close(iu)

if (lhook) call dr_hook('gom_plus_read_dump',1,zhook_handle)
end subroutine gom_plus_read_dump

! --------------------------------------------------------------
! Make the filename for the gom_plus_dump
! --------------------------------------------------------------
subroutine gom_plus_make_filename(kset, cdfilename)

integer(kind=jpim), intent(in) :: kset
character(len=*), intent(out)  :: cdfilename

write(cdfilename,'("gom_plus_dump_pe",i4.4,"_set",i5.5)') myproc, kset

end subroutine gom_plus_make_filename
 
! --------------------------------------------------------------
! Zero all fields in a gom_plus
! --------------------------------------------------------------
subroutine gom_plus_zero(gp)

type(type_gom_plus), intent(inout) :: gp

real(kind=jprb) :: zhook_handle

if (lhook) call dr_hook('gom_plus_zero',0,zhook_handle)

gp%store_sfc=0.0_jprb
gp%store_ua0=0.0_jprb
gp%store_ua1=0.0_jprb
gp%store_ppm=0.0_jprb
gp%gems=0.0_jprb
gp%pxyb=0.0_jprb

if (lhook) call dr_hook('gom_plus_zero',1,zhook_handle)
end subroutine gom_plus_zero

!**** rotate_uv, formerly:

!****  PREINTUV/TL/AD - CONVERSION OF U,V FROM MODEL GRID AXES TO GEOGRAPHICAL AXES
!     A. MARY           2012/07/23       METEO-FRANCE
!      after section 2.2 of OBSHOR, moved here.
!        PREINTUV IS CALLED ONLY IF NSTTYP>1 OR LELAM

! Note: The call to PREINTUV is only necessary when the model winds are not 
! projected upon regular meridian and zonal directions (North,East).
! This happen on stretched grids (NSTTYP>1) or LAM grids (Stereo-Polar, Lambert
! or Rotated-Tilted-Mercator projections).

! AJGDB: ideally I would prefer this not to reset the GOMS in place but to
! act on the extracted U,V variables in the GOM_PLUS. However, best not touch working code yet...
! or better, preintuv could be done by the GOMS themselves, owners of the GOM.

! AJGDB also, rather than checking NSTTYP and LELAM we should ideally communicate the need
! to rotate winds through the GOMs - ideally if, say, GNORDL and GNORDM were
! only GOM_IS_INTERPOLATED true when they were actually needed. I.e. the check on NSTTYP and LELAM
! were made at the model end, i.e. sugoms.F90 or cobs.F90

!**   MODIFICATIONS
!     -------------
!     V. Guidard  24-Aug-2012  Adaptation to new GOM (after obshor)
!     A. Mary     02-Oct-2012  Phasing cy39
!     A. Geer     02-Jun-2015  Combined TL and direct code as they are near-identical
!     ------------------------------------------------------------------
subroutine rotate_uv(kdlen,kflevg,khoriz,kposm,g,g5,ld_ad)

integer(kind=jpim),intent(in) :: kdlen
integer(kind=jpim),intent(in) :: kflevg
integer(kind=jpim),intent(in) :: khoriz
integer(kind=jpim),intent(in) :: kposm(kdlen)
type(type_gom),intent(inout)  :: g
type(type_gom),optional,intent(in) :: g5
logical,optional,intent(in) :: ld_ad

integer(kind=jpim) :: jobs, jlev, jh
real(kind=jprb) :: zeps

real(kind=jprb) :: zray(khoriz), zdl2(khoriz), zdm2(khoriz)
real(kind=jprb) :: zgnordl(khoriz), zgnordm(khoriz), zul(khoriz), zvl(khoriz)
real(kind=jprb) :: zu(kflevg,khoriz), zv(kflevg,khoriz)
logical         :: llgot_dl, llgot_dm, llgot_u, llgot_v
logical         :: lltl, llad

real(kind=jprb) :: zhook_handle

!     ------------------------------------------------------------------
if (lhook) call dr_hook('rotate_uv',0,zhook_handle)

zeps=1.e-8_jprb

lltl=.false.
llad=.false.
if(present(g5)) then
  lltl = (.not. present(ld_ad)) ! true or false, ld_ad triggers adjoint mode
  llad = .not. lltl
endif

! loop over obs
do jobs = 1 , kdlen

  if(.not.(lltl .or. llad)) then
    llgot_dl = gom_get(g, kposm(jobs), gid%gnordl, zgnordl)
    llgot_dm = gom_get(g, kposm(jobs), gid%gnordm, zgnordm)
  else
    llgot_dl = gom_get(g5, kposm(jobs), gid%gnordl, zgnordl)
    llgot_dm = gom_get(g5, kposm(jobs), gid%gnordm, zgnordm)
  endif
  if (llgot_dl .and. llgot_dm) then

    if(.not.(lltl .or. llad)) then
      ! ensure enough precision on the norm of compas(dl,dm)
      ! and that (dl**2+dm**2)=1
      do jh = 1, khoriz
        zray(jh)=sqrt(zgnordl(jh)**2 + zgnordm(jh)**2)
        if (zray(jh) < zeps*sqrt(2.0_jprb)) then
          zgnordl(jh) = sign(zeps,zgnordl(jh))
          zgnordm(jh) = sign(zeps,zgnordm(jh))
        endif
        zray(jh)=max(zray(jh),zeps*sqrt(2.0_jprb))
        zgnordl(jh) = zgnordl(jh) / zray(jh)
        zgnordm(jh) = zgnordm(jh) / zray(jh)
      enddo
      llgot_dl = gom_set(g, kposm(jobs), gid%gnordl, zgnordl)
      llgot_dm = gom_set(g, kposm(jobs), gid%gnordm, zgnordm)
    endif

    ! convert (rotate) ucls,vcls (1 level)
    llgot_u = gom_get(g, kposm(jobs), gid%cl_ucls, zul)
    llgot_v = gom_get(g, kposm(jobs), gid%cl_vcls, zvl)
    if (llgot_u .and. llgot_v) then
      if(.not.llad) then
        zdl2(:) = zul(:) * zgnordm(:) - zvl(:) * zgnordl(:)
        zdm2(:) = zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      else
        zdl2(:) = zul(:) * zgnordm(:) + zvl(:) * zgnordl(:)
        zdm2(:) = - zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      endif
      zul(:) = zdl2(:)
      zvl(:) = zdm2(:)
      llgot_u = gom_set(g, kposm(jobs), gid%cl_ucls, zul)
      llgot_v = gom_set(g, kposm(jobs), gid%cl_vcls, zvl)
    endif

    ! convert (rotate) nucls,nvcls (1 level)
    llgot_u = gom_get(g, kposm(jobs), gid%cl_nucls, zul)
    llgot_v = gom_get(g, kposm(jobs), gid%cl_nvcls, zvl)
    if (llgot_u .and. llgot_v) then
      if(.not.llad) then
        zdl2(:) = zul(:) * zgnordm(:) - zvl(:) * zgnordl(:)
        zdm2(:) = zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      else
        zdl2(:) = zul(:) * zgnordm(:) + zvl(:) * zgnordl(:)
        zdm2(:) = - zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      endif
      zul(:) = zdl2(:)
      zvl(:) = zdm2(:)
      llgot_u = gom_set(g, kposm(jobs), gid%cl_nucls, zul)
      llgot_v = gom_set(g, kposm(jobs), gid%cl_nvcls, zvl)
    endif

    ! convert (rotate) ul,vl (1 level)
    llgot_u = gom_get(g, kposm(jobs), gid%ul, zul)
    llgot_v = gom_get(g, kposm(jobs), gid%vl, zvl)
    if (llgot_u .and. llgot_v) then
      if(.not.llad) then
        zdl2(:) = zul(:) * zgnordm(:) - zvl(:) * zgnordl(:)
        zdm2(:) = zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      else
        zdl2(:) = zul(:) * zgnordm(:) + zvl(:) * zgnordl(:)
        zdm2(:) = - zul(:) * zgnordl(:) + zvl(:) * zgnordm(:)
      endif
      zul(:) = zdl2(:)
      zvl(:) = zdm2(:)
      llgot_u = gom_set(g, kposm(jobs), gid%ul, zul)
      llgot_v = gom_set(g, kposm(jobs), gid%vl, zvl)
    endif

    ! convert (rotate) u,v (jlev loop)
    llgot_u = gom_get(g, kposm(jobs), gid%u, zu)
    llgot_v = gom_get(g, kposm(jobs), gid%v, zv)
    if (llgot_u .and. llgot_v) then
      do jlev = 1 , kflevg
        if(.not.llad) then
          zdl2(:) = zu(jlev,:) * zgnordm(:) - zv(jlev,:) * zgnordl(:)
          zdm2(:) = zu(jlev,:) * zgnordl(:) + zv(jlev,:) * zgnordm(:)
        else
          zdl2(:) = zu(jlev,:) * zgnordm(:) + zv(jlev,:) * zgnordl(:)
          zdm2(:) = - zu(jlev,:) * zgnordl(:) + zv(jlev,:) * zgnordm(:)
        endif
        zu(jlev,:)=zdl2(:)
        zv(jlev,:)=zdm2(:)
      enddo
      llgot_u = gom_set(g, kposm(jobs), gid%u, zu)
      llgot_v = gom_set(g, kposm(jobs), gid%v, zv)
    endif
  else
    call abor1('rotate_uv : gom compas(gnordl,gnordm) is not accessible !')
  endif
enddo

if (lhook) call dr_hook('rotate_uv',1,zhook_handle)

end subroutine rotate_uv

end module gom_plus


