module gom_mod
!
! Purpose.
! --------
!
! Manages the interpolation from model to observation space.
! There are four stages in this process:

!   1) Copy from model variables into GOM (cobs.F90) -
!         "Pre interpolation buffer" - variables are in model space
!   2) Do the interpolation -
!         "Post interpolation buffer" - variables are in observation space but on the wrong PE
!   3) Do the message passing -
!         "Pool buffer" - variables are in observation space on the correct PE
!   4) GOM variables can be used in the observation operator (hop.F90)

! User access to GOM variables is via functions that access private storage 
! areas (e.g. the pre, post and pool storage areas). 

! When adding a new GOM variable, search for "GOM**" to see
! the places where it needs to be specified: 

! GOM**1 - increase the number of GOM variables appropriately
! GOM**2 - set up the ID name of the new variable
! GOM**3 - add ID numbers in sequence
! GOM**4 - define the ID name as a string, and specify the number of dimensions
! GOM**5 - (cobs.F90 and cobsad.F90) Copy model variables to/from GOM
! GOM**6 - (preint*.F90 and below) Copy GOM variables from/to hop*.F90 "packets" 
! GOM**7 - (sugoms.F90) Define how interpolation should be done for 
!          each variable and turn on interpolation for the relevant 
!          observation types.

! There are also a few special cases:

! GOM**8  - (here) Surface U/V wind polar interpolation 
! GOM**9  - (sugoms.F90) If adding a new 3D variable, specify its size

! Elsewhere, GOM variables will be treated generically. 

! Author.
! -------
!
! Alan Geer *ECMWF* 22-Mar-2012 

! Modifications.
! --------------
! 10-Jun-2012  John Hague        Optimisation
! 08-Jan-2013  Antje Inness      Add chemistry fields (chem_assim)
! T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
! 06-May-2015  Alan Geer         Transfer grib codes through the GOM, for OOPS
! 31-Aug-2015  Alan Geer         Check bit reprod using SHA256 hash (checksum)
!  1-Feb-2016  Niels Bormann     Make latitude/longitude available
! 03-Apr-2016  Alan Geer         Works under supergom now
! 07-Apr-2016  Alan Geer         Self-checksum using SHA256 - defence against OOPS
!                                passing us a duff pointer

!----------------------------------------------------------------------------

use parkind1 , only : jpim, jprb
use yomhook  , only : lhook, dr_hook
use pardimo  , only : jpnotp
use yomglobs , only : tglobs
use yommp0   , only : nprcids, myproc, nproc
use yomlun   , only : nulout 
use mpl_module,only : mpl_send, mpl_recv, mpl_wait, mpl_allreduce, &
 & jp_blocking_standard, jp_non_blocking_standard,mpl_comm_oml, &
 & mpl_gatherv
use geometry_mod , only : geometry
use yomlocs, only : tobslocs
use ecsort_mix , only : keysort
use iso_c_binding, only : c_loc, c_sizeof, c_int8_t, c_int64_t
use sha256_wrapper, only : sha256_hash
use testvar_mix, only : lgom_checksum

implicit none

save
private

interface gom_model_set
  module procedure gom_model_set_1d, gom_model_set_2d, gom_model_set_3d
end interface

interface gom_model_get
  module procedure gom_model_get_1d, gom_model_get_2d, gom_model_get_3d
end interface

interface gom_access
  module procedure gom_access_1d, gom_access_2d, gom_access_3d
end interface

interface gom_get
  module procedure gom_get_1d, gom_get_2d, gom_get_3d
end interface

interface gom_set
  module procedure gom_set_1d, gom_set_2d, gom_set_3d
end interface

public gid, ginterp, type_gom, ngomvar, type_gom_interp, &
  & type_gom_id, gom_missing_value, type_pre_interp_access
public gom_initialise, gom_destroy, &
  & gom_make_pre_interp, gom_finish_pre_interp, &
  & gom_make_post_interp, gom_finish_post_interp, &
  & gom_get_interpolation_buffers, gom_get_pre_buffer, &
  & gom_message_passing, gom_message_passing_ad, &
  & gom_model_get, gom_model_set, &
  & gom_get, gom_set, &
  & gom_set_all, gom_copy, gom_print_rms, gom_dotprod, &
  & gom_is_interpolated, gom_set_interpolated, gom_set_interp_type, &
  & gom_pre_interp_access, gom_pre_on, &
  & gom_sendobs_number, gom_sendobs_details, & 
  & gom_sendobs_number_ad, gom_sendobs_details_ad, &
  & gom_subvar_codes_set, gom_subvar_codes_get, &
  & gom_subvar_number, gom_nflevg, gom_nhoriz, &
  & gom_rotate_uv, gom_rotate_uv_ad, &
  & gom_self_checksum, nhash

! Interpolation strategy 
type type_gom_interp
  integer(kind=jpim) :: default               ! One of the following two, according to obshor:  
  integer(kind=jpim) :: bilinear_4point       ! laidliobs (NOBSHOR=201)
  integer(kind=jpim) :: bidimensional_12point ! laiddiobs (NOBSHOR=203)
  integer(kind=jpim) :: bilinear_4point_lsm   ! LSM dependent mode for Canari
  integer(kind=jpim) :: bilinear_4point_ocean ! Ocean-only mode for Canari
  integer(kind=jpim) :: nearest_neighbour     ! laidlic   
  integer(kind=jpim) :: nearest_neighbour_lsm ! laidlic with LSM dependence   
  integer(kind=jpim) :: set_zero   
  integer(kind=jpim) :: set_one    
  integer(kind=jpim) :: set_lat               ! Returns the latitude to interpolate to
  integer(kind=jpim) :: set_lon               ! Returns the longitude to interpolate to     
end type

integer(kind=jpim), parameter :: ngomvar = 67 ! Number of GOM variables (GOM**1)
 
type type_gvar
  character(len=10)  :: var_name
  integer(kind=jpim) :: ndims
end type

type type_gom_index

  private

  ! For one observation: indexes in the storage area plus other configuration.
  integer(kind=jpim) :: istart_obs           ! Start point of the observation record
  integer(kind=jpim) :: iend_obs             ! End point 
  integer(kind=jpim) :: istart(ngomvar)      ! Start point of a variable in the storage area
  integer(kind=jpim) :: iend(ngomvar)        ! End point of a variable 
  integer(kind=jpim) :: interp_type(ngomvar) ! Type of interpolation (see ginterp)
  logical            :: linterp(ngomvar)     ! Is this variable required or not?
  integer(kind=jpim) :: inprofiles           ! Size of dimensions: "multipoint" fields 
  integer(kind=jpim) :: iobtyp               ! Obs type of this observation

end type

type type_gom_store

  private

  ! Storage area for GOM observation-space data, and its size
  real(kind=jprb),pointer :: storage(:) => null()
  integer(kind=jpim)      :: ilen_storage

  ! Per-observation details for the interpolation
  type(type_gom_index),pointer :: index(:) => null()

end type

! Pre-interpolation buffer and its indexing 
type type_pre_interpolation

  private

  real(kind=jprb),pointer :: storage(:,:) => null() ! Storage area: (grid points , fields)
  real(kind=jprb),pointer :: rparob1(:)   => null() ! Parities for interpolation across pole (grid points) 
  integer(kind=jpim)      :: ilen_storage ! Total fields (e.g. sum over variables and levels)
  logical                 :: on(ngomvar)  ! Is this variable required for interpolation?

  integer(kind=jpim) :: isize(ngomvar)   ! Number of fields for this variable (e.g. number of levels)
  integer(kind=jpim) :: istart(ngomvar)  ! Start point in the storage area for this variable
  integer(kind=jpim) :: iend(ngomvar)    ! End point in the storage area for this variable
  integer(kind=jpim) :: istride(ngomvar) ! For "3D" variables, e.g. GHG, PHYS, the size of each sub-field
  logical            :: filled(ngomvar)  ! Has the user stored anything? 

end type

! Public access for slextpol in cobsall and rparob1 in slint..
type type_pre_interp_access

  real(kind=jprb),pointer :: storage(:,:) => null() ! Storage area: (grid points , fields)
  real(kind=jprb),pointer :: rparob1(:)   => null() ! Parities for interpolation across pole (grid points) 
  integer(kind=jpim)      :: ilen_storage ! Total fields (e.g. sum over variables and levels)

end type

type type_gom

  private

  ! Pre interpolation buffer (model space)
  type(type_pre_interpolation)  :: pre

  ! (observation space) GOM info  
  type(type_gom_store) :: post ! After interpolation on my PE
  type(type_gom_store) :: pool ! In observation space on my PE

  ! Interpolation settings on a per obstype, per variable basis
  integer(kind=jpim) :: interp_type(jpnotp,ngomvar)
  logical            :: linterp(jpnotp,ngomvar)

  ! Field sizes 
  integer(kind=jpim) :: inlevels           ! Number of vertical levels
  integer(kind=jpim) :: ivar_nlev(ngomvar) ! =1 if it's a surface variable, else =inlevels
  integer(kind=jpim) :: insubvar(ngomvar)  ! Normally 1 but not for GHG, PHYS etc.

  ! GRIB codes of each sub-variable (only used for GEMS variables so far)
  integer(kind=jpim),pointer :: isubvar_code(:,:) => null()

  ! Mapping of the message passing (set up by mkglobstab)
  type(tglobs),pointer :: glob => null()

end type

type(type_gom_interp), parameter :: ginterp=type_gom_interp(1,2,3,4,5,6,7,8,9,10,11)

! One ID name for each variable in the GOMS. (GOM**2)
type type_gom_id
  integer(kind=jpim) :: lat, lon, u, v, t, q, o3, l, i, a, ghg,  aero, phys, s, r, g,  &
    & ul, vl, tl, ql, sp, orog, cori, gnordl, gnordm, sb_q, sg_f, rr_t, rr_w, rr_ic, cl_tcls, &
    & cl_hucls, x2_prwa, x2_prsn, vf_z0f, vf_albf, vf_emisf, vf_lsm, vf_veg, vf_cvl, &
    & vf_cvh, vf_tvl, vf_tvh, vf_ci, vf_ucur, vf_vcur, vv_arg, vv_sab, vv_hv, vv_z0h, &
    & ws_char, vd_10nu, vd_10nv, vd_upd, vd_z0f, vx_oro, vx_tsc, vx_sno, est, esn, et2, eh2, &
    & ev1, ez, eh, rr_t_ocean, chem_assim
end type

! (GOM**3) ID pointers for the GOM variables (F95 allows default initialisations
! in the type definition above, e.g. u=1, v=2 etc. which would be better)
type(type_gom_id), parameter :: gid=type_gom_id(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,&
  & 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,&
  & 43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67)

! GOM**4 GOM names and number of dimensions
! NOTE: due to Fortran 90 rules, each string here must be padded to 10 characters.
type(type_gvar), parameter :: gvar(ngomvar) = (/ &
  & type_gvar('lat       ',1), & ! Latitude [deg]
  & type_gvar('lon       ',1), & ! Longitude [deg]
  ! GMV
  & type_gvar('u         ',2), & ! Horizontal wind component
  & type_gvar('v         ',2), & ! Horizontal wind component
  & type_gvar('t         ',2), & ! Temperature
  ! GFL
  & type_gvar('q         ',2), & ! Specific humidity
  & type_gvar('o3        ',2), & ! Ozone
  & type_gvar('l         ',2), & ! Cloud liquid water content
  & type_gvar('i         ',2), & ! Cloud ice content
  & type_gvar('a         ',2), & ! Cloud fraction
  & type_gvar('ghg       ',3), & ! Greenhouse gases
  & type_gvar('aero      ',3), & ! Aerosols
  & type_gvar('phys      ',3), & ! Diagnostic moist physics
  & type_gvar('s         ',2), & ! Snow water content
  & type_gvar('r         ',2), & ! Rain water content
  & type_gvar('g         ',2), & ! Graupel water content
  ! Lowest model level  
  ! (used by surface operators to save interpolating whole profile) 
  & type_gvar('ul        ',1), & ! Lowest model level U
  & type_gvar('vl        ',1), & ! Lowest model level V
  & type_gvar('tl        ',1), & ! Lowest model level T
  & type_gvar('ql        ',1), & ! Lowest model level Q
  ! GMVS
  & type_gvar('sp        ',1), & ! Surface pressure (GMVS)
  ! Constants
  & type_gvar('orog      ',1), & ! Orography 
  & type_gvar('cori      ',1), & ! Coriolis parameter 
  & type_gvar('gnordl    ',1), & ! Zonal component of vector directed towards geographic North.
  & type_gvar('gnordm    ',1), & ! Meridional component       "  
  ! Surface
  ! Group SB
  & type_gvar('sb_q      ',1), & ! Liquid water content (group SB=SOILB)
  ! Group SG
  & type_gvar('sg_f      ',1), & ! Content of surface snow (group SG=SNOWG)
  ! Group RR
  & type_gvar('rr_t      ',1), & ! Skin temperature (Ts) (group RR=RESVR)
  & type_gvar('rr_w      ',1), & ! Superficial reservoir water content (Ws) (group RR=RESVR)
  & type_gvar('rr_ic     ',1), & ! Superficial reservoir ice (group RR=RESVR)
  ! Group CL
  & type_gvar('cl_tcls   ',1), & ! 2m temperature (group CL=CLS)
  & type_gvar('cl_hucls  ',1), & ! 2m humidity (group CL=CLS)
  ! Group X2
  & type_gvar('x2_prwa   ',1), & ! Liquid precipitation fields in CANARI (group X2=XTRP2)
  & type_gvar('x2_prsn   ',1), & ! Solid precipitation fields in CANARI (group X2=XTRP2)
  ! Group VF
  & type_gvar('vf_z0f    ',1), & ! Gravity times surface roughness length (group VF=VARSF)
  & type_gvar('vf_albf   ',1), & ! Surface shortwave albedo (group VF=VARSF)
  & type_gvar('vf_emisf  ',1), & ! Surface longwave emissivity (group VF=VARSF)
  & type_gvar('vf_lsm    ',1), & ! Land-sea mask (group VF=VARSF)
  & type_gvar('vf_veg    ',1), & ! Vegetation cover (group VF=VARSF)
  & type_gvar('vf_cvl    ',1), & ! Low vegetation cover (group VF=VARSF)
  & type_gvar('vf_cvh    ',1), & ! High vegetation cover (group VF=VARSF)
  & type_gvar('vf_tvl    ',1), & ! Low vegetation type (group VF=VARSF)
  & type_gvar('vf_tvh    ',1), & ! High vegetation type (group VF=VARSF)
  & type_gvar('vf_ci     ',1), & ! Sea ice fraction (group VF=VARSF)
  & type_gvar('vf_ucur   ',1), & ! U-component of the ocean current (group VF=VARSF)
  & type_gvar('vf_vcur   ',1), & ! V-component of the ocean current (group VF=VARSF)
  ! Group VV
  & type_gvar('vv_arg    ',1), & ! Silt percentage within soil (group VV=VCLIV)
  & type_gvar('vv_sab    ',1), & ! Percentage of sand within the soil (group VV=VCLIV)
  & type_gvar('vv_hv     ',1), & ! Resistance to evapotranspiration (group VV=VCLIV)
  & type_gvar('vv_z0h    ',1), & ! Gravity times roughness length for heat (group VV=VCLIV)
  ! Group WS
  & type_gvar('ws_char   ',1), & ! Charnock parameter as modified by the wave model (group WS=WAVES)
  & type_gvar('vd_10nu   ',1), & ! 10m neutral U-wind (group VD=VDIAG)
  & type_gvar('vd_10nv   ',1), & ! 10m neutral V-wind (group VD=VDIAG)
  & type_gvar('vd_upd    ',1), & ! Indicates if model has run - neutral wind hack
  & type_gvar('vd_z0f    ',1), & ! Gravity times surface roughness length (group VD=VDIAG)
  ! Group VX
  & type_gvar('vx_oro    ',1), & ! Climatological surface geopotential (group VX=VCLIX)
  & type_gvar('vx_tsc    ',1), & ! Climatological surface temperature (group VX=VCLIX)
  & type_gvar('vx_sno    ',1), & ! Climatological snow cover (group VX=VCLIX)
  ! Canari 2D and 3D model errors
  & type_gvar('est       ',1), & ! 2D model errors statistics
  & type_gvar('esn       ',1), & ! 2D model errors statistics
  & type_gvar('et2       ',1), & ! 2D model errors statistics
  & type_gvar('eh2       ',1), & ! 2D model errors statistics
  & type_gvar('ev1       ',1), & ! 2D model errors statistics
  & type_gvar('ez        ',2), & ! 3D model errors statistics
  & type_gvar('eh        ',2), & ! 3D model errors statistics
  ! Special canari ocean-only skin temperature
  & type_gvar('rr_t_ocean',1) ,&
  & type_gvar('chem_assim',3) /) ! Chemistry fields

character(len=100) :: serr ! Used to construct informative error messages

real(kind=jprb)    :: gom_missing_value ! Value supplied when GOM data is not available

integer(kind=jpim), parameter :: nhash = 8 ! AJGDB belongs somewhere else really

#include "abor1.intfb.h"
#include "mkglobstab_model.intfb.h"
#include "rmglobstab.intfb.h"

contains

! -------------------------------------------------------------
! Initialise the GOMs
! -------------------------------------------------------------
subroutine gom_initialise(ydgeometry,ydobslocs,klev,kfields3d,g)

type(geometry), intent(in) :: ydgeometry
type(tobslocs), intent(in) :: ydobslocs
integer(kind=jpim), intent(in) :: klev       ! Number of vertical levels
integer(kind=jpim), intent(in) :: kfields3d(:) ! Number of sub-variables in 3D variables
type(type_gom),     intent(inout) :: g

integer(kind=jpim) :: inobs_pool, isize, id
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_INITIALISE',0,zhook_handle)

allocate(g%glob)
call mkglobstab_model(ydgeometry,ydobslocs,g%glob)

! -- Basic dimensions
g%inlevels    = klev
g%insubvar(:) = kfields3d(:)
do id=1,ngomvar
  ! Does this variable need a vertical dimension?
  if (gvar(id)%ndims == 1) then
    g%ivar_nlev(id) = 1
  else
    g%ivar_nlev(id) = g%inlevels
  endif
enddo

! GOM return value when data is not available 
! (intended to quickly trigger obvious bugs/NaNs if mistakenly used)
gom_missing_value = -huge(gom_missing_value)

! -- Initialise the pool buffer
inobs_pool=size(ydobslocs%iotp) ! YDOBSLOCS%IOTP = Observation type (per observation)
allocate(g%pool%index(inobs_pool)) 
call gom_construct_obs(ydobslocs%inprofs, ydobslocs%iotp, g, g%pool) ! YDOBSLOCS%INPROFS = Number of profiles (per observation)
allocate(g%pool%storage(g%pool%ilen_storage))

! -- Initialise the invariant parts of the pre-interpolation buffer
g%pre%on     = .false.
g%pre%istart = 0
g%pre%iend   = 0

! For the pre-buffer creation later, establish the complete 
! set of GOM variables in use, and their sizes, across all 
! processors. 
g%pre%isize   = 0
g%pre%istride = 0
do id=1,ngomvar
  if(any(g%pool%index(:)%linterp(id))) then
    g%pre%isize(id)   = g%ivar_nlev(id) * g%insubvar(id)
    g%pre%istride(id) = g%ivar_nlev(id) 
  endif
enddo 

call mpl_allreduce(g%pre%isize,  'MAX',cdstring='GOM_MOD:GOM_INITIALISE:')
call mpl_allreduce(g%pre%istride,'MAX',cdstring='GOM_MOD:GOM_INITIALISE:')

g%pre%ilen_storage = 0
do id=1,ngomvar
  if(g%pre%isize(id) > 0) then
    g%pre%on(id)       = .true.
    g%pre%istart(id)   = g%pre%ilen_storage + 1
    g%pre%iend(id)     = g%pre%ilen_storage + g%pre%isize(id) 
    g%pre%ilen_storage = g%pre%iend(id) 
  endif    
enddo

! Space for the GRIB codes associated with chemistry sub-variables
allocate(g%isubvar_code(maxval(g%insubvar),ngomvar))
g%isubvar_code = -1

if (lhook) call dr_hook('GOM_MOD:GOM_INITIALISE',1,zhook_handle)
end subroutine gom_initialise

! -------------------------------------------------------------
! Deallocate GOMS
! Not called in the IFS but will be useful to OOPS
! -------------------------------------------------------------
subroutine gom_destroy(g)
type(type_gom), intent(inout) :: g

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_DESTROY',0,zhook_handle)

if (associated(g%pool%storage)) deallocate(g%pool%storage)
if (associated(g%pool%index))   deallocate(g%pool%index)

if (    associated(g%post%storage) .or. associated(g%post%index) &
 & .or. associated(g%pre%storage)  .or. associated(g%pre%rparob1) ) then
  call abor1('GOM: Should already have called gom_finish_pre/post_interp')
  ! Why? because the pre and post interpolation storage is meant to be temporary
  ! so whenever there is a "gom_make_pre/post.." there should be a matching "gom_finish_.."
endif

if(associated(g%isubvar_code)) deallocate(g%isubvar_code)

if(associated(g%glob)) then
  call rmglobstab(g%glob)
  deallocate(g%glob)
endif

if (lhook) call dr_hook('GOM_MOD:GOM_DESTROY',1,zhook_handle)
end subroutine gom_destroy

! -------------------------------------------------------------
! Construct storage area and its index
! -------------------------------------------------------------
subroutine gom_construct_obs(kprof, kobtyp, g, s)

integer(kind=jpim), intent(in) :: kprof(:)  ! Number of profiles, per observation
integer(kind=jpim), intent(in) :: kobtyp(:) ! Observation type, per observation
type(type_gom), intent(inout)  :: g
type(type_gom_store), intent(inout) :: s ! Storage area (may be post-interp or pool)

integer(kind=jpim) :: inobs, jobs, id, ikid , isize, isize_obs(size(kobtyp))
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_CONSTRUCT_OBS',0,zhook_handle)

! Number of observations
inobs=size(kobtyp)

! Compute the basic sizes of each GOM variable on a per-observation basis
isize_obs(:) = 0
!$OMP PARALLEL DO PRIVATE(jobs, ikid)
do jobs=1,inobs

  ! Third dimension: used by the "2D" GOMs, but usually size 1. 
  s%index(jobs)%inprofiles=kprof(jobs)

  do ikid=1,ngomvar
    if(g%linterp(kobtyp(jobs),ikid)) then

      isize_obs(jobs) = isize_obs(jobs) + &
        & g%ivar_nlev(ikid) * g%insubvar(ikid) * s%index(jobs)%inprofiles

    endif
  enddo
enddo
!$OMP END PARALLEL DO

! Allocate a position in the storage area for each observation 
! (cannot be done in parallel)
isize=0
do jobs=1,inobs
  s%index(jobs)%istart_obs = isize+1
  s%index(jobs)%iend_obs   = isize
  isize = isize + isize_obs(jobs)
enddo
s%ilen_storage = isize

call gstats(1136,0)
!$OMP PARALLEL DO PRIVATE(jobs,id,isize)
do jobs=1,inobs

  ! Finish setting up the GOM indexes
  do id=1,ngomvar

    ! Observation type
    s%index(jobs)%iobtyp = kobtyp(jobs)

    if( g%linterp(kobtyp(jobs),id) ) then

      ! How this field will be used
      s%index(jobs)%linterp(id)     = .true.
      s%index(jobs)%interp_type(id) = g%interp_type(kobtyp(jobs),id)

      ! Area of storage to be used for this GOM record
      isize = g%ivar_nlev(id) * g%insubvar(id) * s%index(jobs)%inprofiles
      s%index(jobs)%istart(id) = s%index(jobs)%iend_obs+1
      s%index(jobs)%iend(id) = s%index(jobs)%iend_obs+isize
      s%index(jobs)%iend_obs = s%index(jobs)%iend_obs+isize

    else

      ! This GOM variable not used
      s%index(jobs)%linterp(id) = .false.
      s%index(jobs)%interp_type(id) = -1
      s%index(jobs)%istart(id) = 0
      s%index(jobs)%iend(id) = 0

    endif
  enddo
enddo
!$OMP END PARALLEL DO
call gstats(1136,1)

if (lhook) call dr_hook('GOM_MOD:GOM_CONSTRUCT_OBS',1,zhook_handle)
end subroutine gom_construct_obs

! -------------------------------------------------
! Finalizes the structure of the pre-interpolation
! buffer and does allocation
! -------------------------------------------------
subroutine gom_make_pre_interp(knpoints, g)

integer(kind=jpim), intent(in) :: knpoints
type(type_gom), intent(inout) :: g

integer(kind=jpim) :: id
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MAKE_PRE_INTERP',0,zhook_handle)

if (associated(g%pre%storage).or.associated(g%pre%rparob1)) &
  & call abor1( 'GOM: not allowed' )

allocate(g%pre%storage(knpoints,g%pre%ilen_storage))
g%pre%storage(:,:) = 0.0_JPRB ! strictly only needed for adjoint
allocate(g%pre%rparob1(g%pre%ilen_storage))
g%pre%filled=.false.

! Compute parities for extension over pole.
! Initial setting to 1:
g%pre%rparob1=1.0_JPRB

! U and V interpolation special cases (GOM**8)

! Change into -1 for U and V (GMV):
if (g%pre%on(gid%u)) g%pre%rparob1(g%pre%istart(gid%u):g%pre%iend(gid%u))=-1.0_JPRB
if (g%pre%on(gid%v)) g%pre%rparob1(g%pre%istart(gid%v):g%pre%iend(gid%v))=-1.0_JPRB

! Change into -1 for UL and VL (U/V option containing only the lowest model level):
if (g%pre%on(gid%ul)) g%pre%rparob1(g%pre%istart(gid%ul):g%pre%iend(gid%ul))=-1.0_JPRB
if (g%pre%on(gid%vl)) g%pre%rparob1(g%pre%istart(gid%vl):g%pre%iend(gid%vl))=-1.0_JPRB

! Change into -1 for UCUR and VCUR (VF=VARSF surface variables):
if (g%pre%on(gid%vf_ucur)) g%pre%rparob1(g%pre%istart(gid%vf_ucur):g%pre%iend(gid%vf_ucur))=-1.0_JPRB
if (g%pre%on(gid%vf_vcur)) g%pre%rparob1(g%pre%istart(gid%vf_vcur):g%pre%iend(gid%vf_vcur))=-1.0_JPRB

! Change into -1 for 10NU and 10NV (VD=VDIAG surface variables):
if (g%pre%on(gid%vd_10nu)) g%pre%rparob1(g%pre%istart(gid%vd_10nu):g%pre%iend(gid%vd_10nu))=-1.0_jprb
if (g%pre%on(gid%vd_10nv)) g%pre%rparob1(g%pre%istart(gid%vd_10nv):g%pre%iend(gid%vd_10nv))=-1.0_jprb

if (lhook) call dr_hook('GOM_MOD:GOM_MAKE_PRE_INTERP',1,zhook_handle)
end subroutine gom_make_pre_interp

! -------------------------------------------------
! Deallocates the pre-interpolation buffer
! -------------------------------------------------
subroutine gom_finish_pre_interp(g)

type(type_gom), intent(inout) :: g

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_FINISH_PRE_INTERP',0,zhook_handle)

deallocate(g%pre%storage, g%pre%rparob1)

if (lhook) call dr_hook('GOM_MOD:GOM_FINISH_PRE_INTERP',1,zhook_handle)
end subroutine gom_finish_pre_interp

! -------------------------------------------------
! Makes the post-interpolation buffer
! -------------------------------------------------
subroutine gom_make_post_interp(klev,ktslot,g,ldad)

integer(kind=jpim), intent(in) :: klev       ! Number of vertical levels
integer(kind=jpim), intent(in) :: ktslot     ! Timeslot 
type(type_gom),     intent(inout) :: g
logical, optional,  intent(in) :: ldad       ! If we are in the adjoint, ldad = true

integer(kind=jpim) :: inobs_post, iobs, ioffts, iret
integer(kind=jpim),allocatable :: iprofs(:)  ! Number of profiles per obs - always 1 here
integer(kind=jpim),allocatable :: iobstyp(:) ! Observation type
integer(kind=jpim),allocatable :: isort(:,:) ! Used in sorting ad entries

integer(kind=jpim),pointer :: iglob_nobs(:,:), iglob_type(:)
integer(kind=jpim)         :: isize, jobs
logical                    :: llad

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MAKE_POST_INTERP',0,zhook_handle)

call gstats(2023,0)

if (associated(g%post%index).or.associated(g%post%storage)) &
  & call abor1('GOM: not allowed')

! Decide if we are in adjoint or not, and then use the appropriate glob mapping
if (present(ldad)) then
  llad = ldad
else
  llad = .false.
endif
if (llad) then

  iglob_nobs  => g%glob%nobsrecvad(:,:)
  ioffts      =  g%glob%nstarecvad(1,ktslot) 
  iglob_type  => g%glob%ntyprecvad(:)

else

  iglob_nobs  => g%glob%nobssend(:,:)
  ioffts      =  g%glob%nstasend(1,ktslot)
  iglob_type  => g%glob%ntypsend(:)

endif

inobs_post = sum(iglob_nobs(:,ktslot))

allocate(g%post%index(inobs_post)) 
allocate(iprofs(inobs_post))
allocate(iobstyp(inobs_post))

! Observation details required to set up the storage area
do iobs=1,inobs_post
  iprofs(iobs)  = 1
  iobstyp(iobs) = mod(iglob_type(ioffts+iobs),100)
enddo

if (llad) then

  ! For adjoint, we need to order the storage as specified by nglobkeyad
  allocate(isort(inobs_post,3))
  do iobs=1,inobs_post
    isort(iobs,1) = iprofs(iobs)                   ! To be sorted
    isort(iobs,2) = iobstyp(iobs)                  ! To be sorted
    isort(iobs,3) = g%glob%nglobkeyad(ioffts+iobs) ! Sort by: adjoint index in post buffer
  enddo

  ! Sort in place
  call keysort(iret,isort,inobs_post,multikey=(/3/))
  if (iret /= inobs_post) call abor1('GOM: adjoint sort failed')
  
  ! Use new ordering
  iprofs(:)  = isort(:,1)
  iobstyp(:) = isort(:,2)
  deallocate(isort)

endif

call gstats(2023,1)

! Construct the storage area and its index
g%post%index%istart_obs = 0
call gom_construct_obs(iprofs, iobstyp, g, g%post)
allocate(g%post%storage(g%post%ilen_storage))

deallocate(iprofs,iobstyp)

if (lhook) call dr_hook('GOM_MOD:GOM_MAKE_POST_INTERP',1,zhook_handle)
end subroutine gom_make_post_interp

! -------------------------------------------------
! Deallocates the post-interpolation buffer
! -------------------------------------------------
subroutine gom_finish_post_interp(g)

type(type_gom), intent(inout) :: g

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_FINISH_POST_INTERP',0,zhook_handle)

deallocate(g%post%index, g%post%storage)

if (lhook) call dr_hook('GOM_MOD:GOM_FINISH_POST_INTERP',1,zhook_handle)
end subroutine gom_finish_post_interp

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (scalars)
! ----------------------------------------------------------
subroutine gom_model_set_1d(g,krof,kid,pmodel_field)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
real(kind=jprb), intent(in)    :: pmodel_field
type(type_gom), intent(inout)  :: g

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_1D',0,zhook_handle)

if (g%pre%on(kid)) then

  if (g%pre%iend(kid) /= g%pre%istart(kid)) call abor1('GOM: not a scalar variable')  
  g%pre%storage(krof,g%pre%istart(kid)) = pmodel_field

  ! Record that the user has stored something in this variable. We do not know 
  ! whether it has been done properly for every single model point (because 
  ! some points are halo points that are filled by slcomm) but this is a good start.
!!$OMP CRITICAL (GOM_MODEL_SET_1D_LOCK)
  g%pre%filled(kid) = .true.
!!$OMP END CRITICAL (GOM_MODEL_SET_1D_LOCK)

endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_1D',1,zhook_handle)
end subroutine gom_model_set_1d

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (vectors)
! ----------------------------------------------------------
subroutine gom_model_set_2d(g,krof,kid,pmodel_fields)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
real(kind=jprb), intent(in)    :: pmodel_fields(:)
type(type_gom), intent(inout)  :: g

integer(kind=jpim) :: istart, iend
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_2D',0,zhook_handle)

if (g%pre%on(kid)) then

  if ((g%pre%iend(kid)-g%pre%istart(kid)+1)/=size(pmodel_fields)) &
    & call abor1('GOM: variable size mismatch') 

  g%pre%storage(krof,g%pre%istart(kid):g%pre%iend(kid)) = pmodel_fields(:)

!!$OMP CRITICAL (GOM_MODEL_SET_2D_LOCK)
  g%pre%filled(kid) = .true.
!!$OMP END CRITICAL (GOM_MODEL_SET_2D_LOCK)

endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_2D',1,zhook_handle)
end subroutine gom_model_set_2d

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (vectors)
! ----------------------------------------------------------
subroutine gom_model_set_3d(g,krof,kid,k3d,pmodel_fields)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
integer(kind=jpim), intent(in) :: k3d  ! Field number 
real(kind=jprb), intent(in)    :: pmodel_fields(:)
type(type_gom), intent(inout)  :: g

integer(kind=jpim) :: istart, iend
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_3D',0,zhook_handle)

if (g%pre%on(kid)) then

  ! Handle "3D" fields like GHG, PHYS in chunks
  istart = g%pre%istart(kid)+g%pre%istride(kid)*(k3d-1)
  iend   = g%pre%istart(kid)+g%pre%istride(kid)*(k3d)-1
  if(iend <= g%pre%iend(kid)) then
    g%pre%storage(krof,istart:iend) = pmodel_fields(:)
  else
    call abor1('GOM_MOD: incorrect mapping of sub-variables into 3D variable')
  endif

!!$OMP CRITICAL (GOM_MODEL_SET_3D_LOCK)
  g%pre%filled(kid) = .true.
!!$OMP END CRITICAL (GOM_MODEL_SET_3D_LOCK)

endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_SET_3D',1,zhook_handle)
end subroutine gom_model_set_3d

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (scalars)
! Used by the adjoint.
! ----------------------------------------------------------
subroutine gom_model_get_1d(g,krof,kid,pmodel_field,pgc)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
real(kind=jprb), intent(inout) :: pmodel_field
type(type_gom), intent(in)     :: g    ! GOM "object"
real(kind=jprb), intent(in)    :: pgc  ! Multiplication factor (if not needed, set to 1)

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_1D',0,zhook_handle)

if (g%pre%on(kid)) then
  if (g%pre%iend(kid) /= g%pre%istart(kid)) call abor1('GOM: not a scalar variable') 
  pmodel_field = pmodel_field + g%pre%storage(krof,g%pre%istart(kid))*pgc
endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_1D',1,zhook_handle)
end subroutine gom_model_get_1d

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (vectors)
! Used by the adjoint.
! ----------------------------------------------------------
subroutine gom_model_get_2d(g,krof,kid,pmodel_fields,pgc)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
real(kind=jprb), intent(inout) :: pmodel_fields(:)
type(type_gom), intent(in)     :: g    ! GOM "object"
real(kind=jprb), intent(in)    :: pgc  ! Multiplication factor (if not needed, set to 1)

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_2D',0,zhook_handle)

if (g%pre%on(kid)) then
  if ((g%pre%iend(kid)-g%pre%istart(kid)+1)/=size(pmodel_fields)) &
    & call abor1('GOM: variable size mismatch') 
  pmodel_fields(:) = pmodel_fields(:) &
                 & + g%pre%storage(krof,g%pre%istart(kid):g%pre%iend(kid))*pgc
endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_2D',1,zhook_handle)
end subroutine gom_model_get_2d

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (vectors)
! Used by the adjoint.
! ----------------------------------------------------------
subroutine gom_model_get_3d(g,krof,kid,k3d,pmodel_fields,pgc)

integer(kind=jpim), intent(in) :: kid  ! GOM variable ID 
integer(kind=jpim), intent(in) :: krof ! Model grid point number
integer(kind=jpim), intent(in) :: k3d  ! Field number 
real(kind=jprb), intent(inout) :: pmodel_fields(:)
type(type_gom), intent(in)     :: g    ! GOM "object"
real(kind=jprb), intent(in)    :: pgc  ! Multiplication factor (if not needed, set to 1)

integer(kind=jpim) :: istart, iend
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_3D',0,zhook_handle)

if (g%pre%on(kid)) then

  ! Handle "3D" fields like GHG, PHYS in chunks
  istart = g%pre%istart(kid)+g%pre%istride(kid)*(k3d-1)
  iend   = g%pre%istart(kid)+g%pre%istride(kid)*(k3d)-1
  if(iend <= g%pre%iend(kid)) then
    pmodel_fields(:) = pmodel_fields(:) + g%pre%storage(krof,istart:iend)*pgc
  else
    call abor1('GOM_MOD: incorrect mapping of sub-variables into 3D variable')
  endif

endif

if (lhook) call dr_hook('GOM_MOD:GOM_MODEL_GET_3D',1,zhook_handle)
end subroutine gom_model_get_3d

! ------------------------------------------------------
! Gets contiguous runs of GOM variables using the same
! type of interpolation, and returns pointers to
! the pre- and post-interpolation buffers to allow
! the caller (slint) to do the actual interpolation.
!
! Designed to be called inside a do while loop, with
! the caller passing in kid_start=1 to initialise. Each
! call returns either: 
!   - a new pair of buffers (with linterp=true)
!   - no more buffers are available (with linterp=false)
! -------------------------------------------------------
subroutine gom_get_interpolation_buffers(kobs,g,kid_start,linterp,&
  & klen,kinterp_type,ppre,ppost,ldad)

integer(kind=jpim),intent(in)    :: kobs   ! Observation number
type(type_gom), intent(in)       :: g

integer(kind=jpim),intent(inout) :: kid_start ! GOM ID (updated internally: caller initialise to 1)
logical, intent(out)             :: linterp   ! Signals a new run is ready to interpolate

integer(kind=jpim),intent(out)      :: klen         ! Number of variables/levels
integer(kind=jpim),intent(out)      :: kinterp_type ! Interpolation type
real(kind=jprb),pointer             :: ppre(:,:), ppost(:) ! pointers to GOM storage areas 

logical, optional, intent(in)       :: ldad ! true if we are in adjoint

integer(kind=jpim) :: istart_model, istart_obs, iend_model, iend_obs, id
logical :: llend_of_run, llad
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_GET_INTERPOLATION_BUFFERS',0,zhook_handle)

if (present(ldad)) then
  llad = ldad
else
  llad = .false.
endif

linterp=.false.
llend_of_run=.false.
do id = kid_start,ngomvar

  if (g%post%index(kobs)%linterp(id)) then

    if( .not. linterp ) then
      istart_model = g%pre%istart(id)  
      istart_obs   = g%post%index(kobs)%istart(id) 
      kinterp_type = g%post%index(kobs)%interp_type(id)
      linterp      = .true. 
    endif
   
    if( g%post%index(kobs)%interp_type(id) == kinterp_type ) then

      ! Interpolation types are the same - we have a run.
      iend_model   = g%pre%iend(id)
      iend_obs     = g%post%index(kobs)%iend(id)  
      klen         = iend_model - istart_model + 1

      ! Check that the user has at least tried to fill this pre-interpolation
      ! buffer (this is a much neater solution than, say, initialising
      ! the buffer with unpleasant numbers and waiting for something 
      ! horrible to happen.) To test further still, use EC_FILL_NANS.
      ! Exception: setting of latitude/longitudes, where no pre-interpolation 
      ! buffer is needed.
      if (.not.g%pre%filled(id) .and. .not.llad &
       &  .and. kinterp_type /= ginterp%set_lat .and. kinterp_type /= ginterp%set_lon) then
        write(serr,'(I10)') id
        call abor1('Interpolation on variable '//trim(serr)//' but it has not been filled.')
      endif

    else
      ! Interpolation types differ
      llend_of_run  = .true.
    endif

  else
    if(linterp .and. g%pre%on(id)) then
      ! The pre-interpolation buffer has a variable switched 
      ! on that is off in the post-interpolation buffer. Therefore 
      ! we have reached the end of the continuous data section
      llend_of_run  = .true.
    endif
  endif

  if (llend_of_run) exit   
enddo

if(linterp) then
  ppre  => g%pre%storage(:,istart_model:iend_model)
  ppost => g%post%storage(istart_obs:iend_obs)
  kid_start=id ! Keep the current ID number for the next call
endif

if (lhook) call dr_hook('GOM_MOD:GOM_GET_INTERPOLATION_BUFFERS',1,zhook_handle)
end subroutine gom_get_interpolation_buffers

! --------------------------------------------------------------
! Given a GOM variable ID, returns a pointer to that variable
! in the pre-interpolation storage area. Used by slint_canari.
! Not intended for public use.
! --------------------------------------------------------------
subroutine gom_get_pre_buffer(g,kid,ppre)

type(type_gom),    intent(in) :: g   ! 
integer(kind=jpim),intent(in) :: kid ! GOM variable ID
real(kind=jprb),pointer       :: ppre(:,:)  ! pointer into GOM storage area 

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_GET_PRE_BUFFER',0,zhook_handle)

if (g%pre%on(kid)) then
  ppre => g%pre%storage(:,g%pre%istart(kid):g%pre%iend(kid))
else
  ppre => null()
endif

if (lhook) call dr_hook('GOM_MOD:GOM_GET_PRE_BUFFER',1,zhook_handle)
end subroutine gom_get_pre_buffer

! ---------------------------------------------------
! Does the message passing (formerly done by MPOBSEQ)
! ---------------------------------------------------
subroutine gom_message_passing(ktslot,ktag,g)

integer(kind=jpim), intent(in) :: ktslot ! Timeslot to be passed
integer(kind=jpim), intent(in) :: ktag   ! Tag ID to use in message passing
type(type_gom), intent(inout)  :: g

integer(kind=jpim) :: istart_buf,iend_buf,isize_buf,isize_post_obs
integer(kind=jpim) :: isend,irecv,jroc,icount,iobs_glob,iobs_pool
integer(kind=jpim) :: inprof,ivar,istart_post,iend_post
integer(kind=jpim) :: istart_glob,iend_glob
integer(kind=jpim) :: isendreq(nproc),irecv_buf_start(nproc),irecv_buf_end(nproc)
real(kind=jprb), allocatable :: zrecv_buf(:)
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MESSAGE_PASSING',0,zhook_handle)

call gstats_barrier(767)
call gstats(513,0)

! No send buffer is required: send straight out of the "post" storage area
do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  if(g%glob%nobssend(isend,ktslot) > 0) then

    ! start and end points in the gom post-interpolation storage buffer
    istart_post = g%glob%nstasend(isend,ktslot) - sum(g%glob%nobssend(:,1:ktslot-1)) + 1 
    iend_post   = istart_post + g%glob%nobssend(isend,ktslot) - 1
    istart_buf  = g%post%index(istart_post)%istart_obs
    iend_buf    = g%post%index(iend_post)%iend_obs

    call mpl_send(g%post%storage(istart_buf:iend_buf),kdest=nprcids(isend),ktag=ktag, &
      & kmp_type=jp_non_blocking_standard,krequest=isendreq(jroc), &
      & cdstring='GOM_MOD:GOM_MESSAGE_PASSING:') 

  endif
enddo

! Set up the receive buffer: same size as the pool buffer, but observations are received
! in "glob" order and in the "multipoint" case, as separate points.
allocate(zrecv_buf(g%pool%ilen_storage))

! Compute pointers into the recieve buffer
isize_buf=0
do jroc = 1,nproc
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  if(g%glob%nobsrecv(irecv,ktslot) > 0) then

    ! start and end observation number in "globstab" ordering
    istart_glob = g%glob%nstarecv(irecv,ktslot) + 1 
    iend_glob   = istart_glob + g%glob%nobsrecv(irecv,ktslot) - 1

    irecv_buf_start(irecv) = isize_buf + 1
    do iobs_glob = istart_glob, iend_glob
      iobs_pool  = g%glob%nlocrecv(iobs_glob)

      ! size of storage of one point in the post buffer 
      isize_post_obs  = (g%pool%index(iobs_pool)%iend_obs - &
        & g%pool%index(iobs_pool)%istart_obs + 1) / g%pool%index(iobs_pool)%inprofiles 

      isize_buf = isize_buf + isize_post_obs
    enddo
    irecv_buf_end(irecv) = isize_buf

  endif
enddo

!!$OMP PARALLEL DO PRIVATE(jroc,irecv,icount,isize_buf,istart_glob,iend_glob,&
!!$OMP&  iobs_glob,iobs_pool,istart_buf,iend_buf,inprof,isize_post_obs)
do jroc = 1,nproc
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  if(g%glob%nobsrecv(irecv,ktslot) > 0) then

    call mpl_recv(zrecv_buf(irecv_buf_start(irecv):irecv_buf_end(irecv)), &
    & ksource=nprcids(irecv), kmp_type=jp_blocking_standard, ktag=ktag, &
    & kcomm=mpl_comm_oml(1), kount=icount, cdstring='GOM_MOD:GOM_MESSAGE_PASSING:')  

    if(icount /= irecv_buf_end(irecv)-irecv_buf_start(irecv)+1) then
      write(serr,'(3i15)') icount, irecv_buf_start(irecv), irecv_buf_end(irecv)
      call abor1('GOM_MESSAGE_PASSING: size of send or receive vector incorrect'//trim(serr))
    endif

    ! Copy received observations into the pool buffer
    isize_buf=irecv_buf_start(irecv)
    istart_glob = g%glob%nstarecv(irecv,ktslot) + 1 
    iend_glob   = istart_glob + g%glob%nobsrecv(irecv,ktslot) - 1
    do iobs_glob = istart_glob, iend_glob

      iobs_pool  = g%glob%nlocrecv(iobs_glob) 
      istart_buf = g%pool%index(iobs_pool)%istart_obs
      iend_buf   = g%pool%index(iobs_pool)%iend_obs
      inprof     = g%pool%index(iobs_pool)%inprofiles
      isize_post_obs = (iend_buf - istart_buf + 1)/inprof
      if(inprof == 1) then

        ! Single point observation: easy
        g%pool%storage(istart_buf:iend_buf) = &
         & zrecv_buf(isize_buf:isize_buf+isize_post_obs-1)

      else

        ! Multipoint observations: insert one point into a multipoint storage section       
        call gom_singlepoint_tofrom_multipoint(g, zrecv_buf, &
         & isize_buf, iobs_pool, g%glob%nlocprof(iobs_glob), ldforward=.true.)
        
      endif

      isize_buf = isize_buf + isize_post_obs
    enddo

  endif
enddo
!!$OMP END PARALLEL DO

do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  if(g%glob%nobssend(isend,ktslot) > 0) then

    call mpl_wait(g%post%storage, krequest=isendreq(jroc), &
    & cdstring='GOM_MOD:GOM_MESSAGE_PASSING: WAIT FOR SEND' )  

  endif
enddo

deallocate(zrecv_buf)

call gstats(513,1)
call gstats_barrier2(767)

if (lhook) call dr_hook('GOM_MOD:GOM_MESSAGE_PASSING',1,zhook_handle)
end subroutine gom_message_passing

! ----------------------------------------------------------------------
! Does the message passing for the adjoint (formerly done by MPOBSEQ_AD)
! Because the adjoint mapping is not one to one, and is different from
! the direct/tl, we must create a send and recieve buffer into which to
! copy the observations. Assuming that message passing is much slower 
! than allocates and copies, this makes sense. 
! ----------------------------------------------------------------------
subroutine gom_message_passing_ad(ktslot,ktag,g)

integer(kind=jpim), intent(in) :: ktslot ! Timeslot to be passed
integer(kind=jpim), intent(in) :: ktag    ! Tag ID to use in message passing
type(type_gom), intent(inout)  :: g

integer(kind=jpim) :: iobs,ibufsize,iobs_glob,iobs_pool,iobs_post,iobsize
integer(kind=jpim) :: isend,irecv,jroc,icount,inprof,ivar
integer(kind=jpim) :: isendreq(nproc)
integer(kind=jpim) :: irecvreq(nproc)
logical            :: llad

integer(kind=jpim) :: jsndsize(nproc), jrcvsize(nproc), jsndoff(nproc), jrcvoff(nproc)
integer(kind=jpim) :: ioff

real(kind=jprb),    allocatable :: zsend_buf(:), zrecv_buf(:)

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_MESSAGE_PASSING_AD',0,zhook_handle)

call gstats_barrier(768)

!-------Create send and recv buffers for all processors-------
jsndsize(:) = 0
jrcvsize(:) = 0
call gstats(1135,0)
!$OMP PARALLEL DO PRIVATE(jroc,isend,irecv,iobs,iobs_glob,iobs_pool,inprof,iobs_post,iobsize)
do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  if(g%glob%nobssendad(isend,ktslot) > 0) then
    do iobs=1,g%glob%nobssendad(isend,ktslot)
      iobs_glob = g%glob%nstasendad(isend,ktslot) + iobs
      iobs_pool = g%glob%nlocsendad(iobs_glob) ! i.e., "MAPOMM"
      inprof    = g%pool%index(iobs_pool)%inprofiles
      ! May need to break these obs down into individual points, if they are multipoint observations
      iobsize   = (g%pool%index(iobs_pool)%iend_obs - g%pool%index(iobs_pool)%istart_obs + 1)/inprof
      jsndsize(jroc) = jsndsize(jroc) + iobsize
    enddo
  endif
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  if(g%glob%nobsrecvad(irecv,ktslot) > 0) then
    do iobs=1,g%glob%nobsrecvad(irecv,ktslot)
      iobs_glob = g%glob%nstarecvad(irecv,ktslot) + iobs
      iobs_post = g%glob%nglobkeyad(iobs_glob)
      iobsize   = g%post%index(iobs_post)%iend_obs - g%post%index(iobs_post)%istart_obs + 1
      jrcvsize(jroc)  = jrcvsize(jroc) + iobsize
    enddo
  endif
enddo
!$OMP END PARALLEL DO
call gstats(1135,1)
ibufsize=sum(jsndsize(:))
allocate(zsend_buf(ibufsize))
ibufsize=sum(jrcvsize(:))
allocate(zrecv_buf(ibufsize))
jsndoff(1)=1
jrcvoff(1)=1
do jroc=2,nproc
  jsndoff(jroc)=jsndoff(jroc-1)+jsndsize(jroc-1)
  jrcvoff(jroc)=jrcvoff(jroc-1)+jrcvsize(jroc-1)
enddo

  !-------- Fill send buffer------------
call gstats(1135,0)
!$OMP PARALLEL DO PRIVATE(jroc,isend,ibufsize,iobs,iobs_glob,iobs_pool,inprof,iobsize)
do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  if(g%glob%nobssendad(isend,ktslot) > 0) then
    ibufsize=0
    do iobs=1,g%glob%nobssendad(isend,ktslot)
      iobs_glob = g%glob%nstasendad(isend,ktslot) + iobs
      iobs_pool = g%glob%nlocsendad(iobs_glob)
      inprof    = g%pool%index(iobs_pool)%inprofiles
      iobsize   = (g%pool%index(iobs_pool)%iend_obs - g%pool%index(iobs_pool)%istart_obs + 1)/inprof
      if(inprof==1) then

        ! Single point observation: the straightforward case
        zsend_buf(jsndoff(jroc)+ibufsize:jsndoff(jroc)+ibufsize+iobsize-1) = &
           & g%pool%storage(g%pool%index(iobs_pool)%istart_obs:g%pool%index(iobs_pool)%iend_obs)

      else

        ! Extract one point from a multi-point observation  
        call gom_singlepoint_tofrom_multipoint(g, zsend_buf, jsndoff(jroc)+ibufsize, &
         & iobs_pool, g%glob%nlocprofad(iobs_glob), ldforward=.false.)
    
      endif
      ibufsize  = ibufsize + iobsize
    enddo
  endif
enddo
!$OMP END PARALLEL DO
call gstats(1135,1)

!---------Send/Recv-----
call gstats(514,0)
do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  ibufsize=jsndsize(jroc)
  if(g%glob%nobssendad(isend,ktslot) > 0) then
    call mpl_send(zsend_buf(jsndoff(jroc):jsndoff(jroc)+ibufsize-1),&
      &kdest=nprcids(isend),ktag=ktag, &
      & kmp_type=jp_non_blocking_standard,krequest=isendreq(jroc), &
      & cdstring='GOM_MOD:GOM_MESSAGE_PASSING_AD:')
  endif
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  ibufsize=jrcvsize(jroc)
  if(g%glob%nobsrecvad(irecv,ktslot) > 0) then
    call mpl_recv(zrecv_buf(jrcvoff(jroc):jrcvoff(jroc)+ibufsize-1), ksource=nprcids(irecv), &
    & kmp_type=jp_non_blocking_standard,ktag=ktag,&
    & krequest=irecvreq(jroc), &
    & cdstring='GOM_MOD:GOM_MESSAGE_PASSING_AD:')
  endif
enddo
!-------Wait---------
do jroc = 1,nproc
  isend = mod(myproc+jroc-1,nproc)+1
  if(g%glob%nobssendad(isend,ktslot) > 0) then
    call mpl_wait(zsend_buf, krequest=isendreq(jroc), &
    & cdstring='GOM_MOD:GOM_MESSAGE_PASSING_AD:' )
  endif
enddo
do jroc = 1,nproc
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  if(g%glob%nobsrecvad(irecv,ktslot) > 0) then
    call mpl_wait(zrecv_buf, krequest=irecvreq(jroc), &
    & kount=icount,cdstring='GOM_MOD:GOM_MESSAGE_PASSING_AD:' )
    if(icount /= jrcvsize(jroc)) then
      write(serr,'(3i15)') icount, jrcvsize(jroc)
      call abor1('GOM_MESSAGE_PASSING_AD: size of send or receive vector incorrect'//trim(serr))
    endif
  endif
enddo
call gstats(514,1)

!---Copy observations into the post buffer, in the correct order---
!---for the adjoint sums (i.e. to ensure bit reproducibility)------
call gstats(1135,0)
!$OMP PARALLEL DO PRIVATE(jroc,irecv,ioff,ibufsize,iobs,iobs_glob,iobs_post,iobsize)
do jroc = 1,nproc
  irecv = mod(-jroc-1+myproc+nproc,nproc)+1
  ioff=jrcvoff(jroc)
  ibufsize = 0
  do iobs=1,g%glob%nobsrecvad(irecv,ktslot)
    iobs_glob = g%glob%nstarecvad(irecv,ktslot) + iobs
    iobs_post = g%glob%nglobkeyad(iobs_glob)
    iobsize   = g%post%index(iobs_post)%iend_obs - g%post%index(iobs_post)%istart_obs + 1
    g%post%storage(g%post%index(iobs_post)%istart_obs:g%post%index(iobs_post)%iend_obs) = &
      & zrecv_buf(ioff+ibufsize:ioff+ibufsize+iobsize-1)
    ibufsize  = ibufsize + iobsize
  enddo
enddo
!$END PARALLEL DO
call gstats(1135,1)

deallocate(zrecv_buf)
deallocate(zsend_buf)

call gstats_barrier2(768)

if (lhook) call dr_hook('GOM_MOD:GOM_MESSAGE_PASSING_AD',1,zhook_handle)
end subroutine gom_message_passing_ad

! ------------------------------------------------------
! Moves data to/from the pool-side message passing buffer
! into the actual pool storage area, as required by our  
! "multipoint" approach. The dark heart of the GOMs. 
! ------------------------------------------------------
subroutine gom_singlepoint_tofrom_multipoint(g,pbuffer,kbuffer,kobs_pool,kprof_pool,ldforward)

type(type_gom),  intent(inout) :: g
real(kind=jprb), intent(inout) :: pbuffer(:)
integer(kind=jpim), intent(in) :: kbuffer    ! Start of the buffer section to be filled
integer(kind=jpim), intent(in) :: kobs_pool  ! Observation number in the pool
integer(kind=jpim), intent(in) :: kprof_pool ! Profile number within the multipoint observation
logical,            intent(in) :: ldforward

integer(kind=jpim) :: ivar, ibuffer, istart_var, istride_var
integer(kind=jpim) :: iend_var, istart_pt, iend_pt, isize_pt, inprof
integer(kind=jpim) :: istart_buf, iend_buf

inprof = g%pool%index(kobs_pool)%inprofiles

ibuffer = 0 
do ivar = 1,ngomvar
  if(g%pool%index(kobs_pool)%linterp(ivar)) then

    ! Start and end points of a multipoint variable
    istart_var = g%pool%index(kobs_pool)%istart(ivar)
    iend_var   = g%pool%index(kobs_pool)%iend(ivar)

    ! Its stride: 1D(nprofiles):1; 2D(nlevs,nprofiles):nlevs; 3D(nlevs,n3d,nprofiles):nlevs*n3d 
    istride_var = (iend_var - istart_var + 1)/inprof 

    ! The array section for a single point
    istart_pt   = istart_var+istride_var*(kprof_pool-1)
    iend_pt     = istart_var+(istride_var*kprof_pool)-1
    isize_pt    = iend_pt - istart_pt + 1

    ! The equivalent section in the buffer
    istart_buf  = kbuffer+ibuffer
    iend_buf    = kbuffer+ibuffer+isize_pt-1

    if(ldforward) then
      g%pool%storage(istart_pt:iend_pt) = pbuffer(istart_buf:iend_buf)
    else
      pbuffer(istart_buf:iend_buf) = g%pool%storage(istart_pt:iend_pt)
    endif

    ibuffer = ibuffer + isize_pt
  endif
enddo

end subroutine gom_singlepoint_tofrom_multipoint

! ---------------------------------------------------
! Rotation of wind vectors onto the N-S grid, for LAM and 
! other non-cartesian grids. It needs to be done after the
! horizontal interpolation using the interpolated compass. 
! It might be better done in the horizontal interpolation 
! (slint) but for historical reasons it is most easily put 
! here (using the gom_get and gom_set approach is easiest...)
! AJGDB the "trajectory" gom is just needed for access to the 
! interpolated compass in the TL/AD case. Hopefully this doesn't
! cause oops problems - if so, we would have to pre-interpolate 
! the compass for the adjoint operator, not trivial.
! ---------------------------------------------------
subroutine gom_rotate_uv(ktslot,g,g5)

integer(kind=jpim), intent(in) :: ktslot ! Timeslot to be passed
type(type_gom), intent(inout)  :: g
type(type_gom), optional, intent(in) :: g5 ! Trajectory GOM, if in TL mode

integer(kind=jpim) :: jroc,iobs_glob,iobs_pool(1)
integer(kind=jpim) :: inprof
integer(kind=jpim) :: istart_glob,iend_glob
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_ROTATE_UV',0,zhook_handle)

! Typically we'd iterate through observation sets to access the 
! GOM data at observation locations, but as those aren't defined here
! we iterate through the observations in message passing order.

!!$OMP PARALLEL DO PRIVATE(jroc,istart_glob,iend_glob,&
!!$OMP&  iobs_glob,iobs_pool,inprof)
do jroc = 1,nproc
  if(g%glob%nobsrecv(jroc,ktslot) > 0) then
    istart_glob = g%glob%nstarecv(jroc,ktslot) + 1
    iend_glob   = istart_glob + g%glob%nobsrecv(jroc,ktslot) - 1
    do iobs_glob = istart_glob, iend_glob

      iobs_pool = g%glob%nlocrecv(iobs_glob) 
      inprof    = g%pool%index(iobs_pool(1))%inprofiles

      ! One obs can appear multiple times in this list if it is a "multipoint/2D" observation,
      ! so deal with each observation only once, on the first of the multipoint profiles.
      if(g%glob%nlocprof(iobs_glob) == 1) then

        call set_rotate_uv(1,g%inlevels,inprof,iobs_pool,g,g5)

      endif
    enddo
  endif
enddo
!!$OMP END PARALLEL DO

if (lhook) call dr_hook('GOM_MOD:GOM_ROTATE_UV',1,zhook_handle)
end subroutine gom_rotate_uv

! ---------------------------------------------------
! Rotation of wind vectors onto the N-S grid, for LAM and 
! other non-cartesian grids. Adjoint version
! ---------------------------------------------------
subroutine gom_rotate_uv_ad(ktslot,g,g5)

integer(kind=jpim), intent(in) :: ktslot ! Timeslot to be passed
type(type_gom), intent(inout)  :: g
type(type_gom), intent(in)     :: g5 ! Trajectory GOM

integer(kind=jpim) :: jroc,iobs_glob,iobs_pool(1),iobs
integer(kind=jpim) :: inprof
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_ROTATE_UV_AD',0,zhook_handle)

!!$OMP PARALLEL DO PRIVATE(jroc,iobs,iobs_glob,iobs_pool,inprof)
do jroc = 1,nproc
  if(g%glob%nobssendad(jroc,ktslot) > 0) then
    do iobs=1,g%glob%nobssendad(jroc,ktslot)

      iobs_glob = g%glob%nstasendad(jroc,ktslot) + iobs
      iobs_pool = g%glob%nlocsendad(iobs_glob) 
      inprof    = g%pool%index(iobs_pool(1))%inprofiles

      ! One obs can appear multiple times in this list if it is a "multipoint/2D" observation,
      ! so deal with each observation only once, on the first of the multipoint profiles.
      if(g%glob%nlocprofad(iobs_glob) == 1) then

        call set_rotate_uv(1,g%inlevels,inprof,iobs_pool,g,g5,ld_ad=.true.)

      endif
    enddo
  endif
enddo
!!$OMP END PARALLEL DO

if (lhook) call dr_hook('GOM_MOD:GOM_ROTATE_UV_AD',1,zhook_handle)
end subroutine gom_rotate_uv_ad


! ------------------------------------------------------
! Sets all GOM pool variables to a specified value
! ------------------------------------------------------
subroutine gom_set_all(g,pval)

type(type_gom),  intent(inout) :: g
real(kind=jprb), intent(in)    :: pval

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_SET_ALL',0,zhook_handle)

g%pool%storage(:) = pval

if (lhook) call dr_hook('GOM_MOD:GOM_SET_ALL',1,zhook_handle)
end subroutine gom_set_all

! --------------------------------------------------------
! Copies GOM pool variables from one structure to another
! --------------------------------------------------------
subroutine gom_copy(gin,gout)

type(type_gom),  intent(in)  :: gin
type(type_gom),  intent(inout) :: gout

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_COPY',0,zhook_handle)


if (gout%pool%ilen_storage == gin%pool%ilen_storage) then
  gout%pool%storage(:) = gin%pool%storage(:)
else
  write(0,*)'g%inlevels',gin%inlevels,gout%inlevels
  write(0,*)'gom_copy',gout%pool%ilen_storage,gin%pool%ilen_storage,gout%glob%MTOTSENDOBS,gin%glob%MTOTSENDOBS
  call abor1('GOM_COPY:GOM structures need to be identical')
endif

if (lhook) call dr_hook('GOM_MOD:GOM_COPY',1,zhook_handle)
end subroutine gom_copy

! ----------------------------------------------------------
! Computes the RMS of GOM variables for diagnostic printouts
! The RMS algorithm is I hope "good enough" but it's:
!  - thread reproducible but not PE reproducible.
!  - affected by FP instability due to very large values 
!    in the square summation. 
! ----------------------------------------------------------
subroutine gom_print_rms(g)

type(type_gom),target,  intent(in) :: g ! GOM structure

type(type_gom_store), pointer :: s ! Storage area (may be post-interp or pool)

real(kind=jprb)    :: zhook_handle

! Elements of the RMS computation as a "pseudo-2D" (jpnotp, ngomvar) array 
! inside a 1D array to allow an MPL_ALLREDUCE operation
real(kind=jprb)    :: zsquare(jpnotp * ngomvar) ! Sum of squares 
integer(kind=jpim) :: inpts  (jpnotp * ngomvar) ! Number of model points
integer(kind=jpim) :: inobs  (jpnotp * ngomvar) ! Number of observations

! Final values across all PEs, as real 2D arrays.
real(kind=jprb)    :: zrms_global (jpnotp, ngomvar) ! RMS
integer(kind=jpim) :: inobs_global(jpnotp, ngomvar) ! Number of observations 

integer(kind=jpim) :: iobs, ivar, iobtyp, istart
integer(kind=jpim) :: inobs_obtyp, iend, ipos

! Hash computation
integer(kind=jpim) :: iproc, iaction

integer(kind=jpim) :: imyhash(nhash)
integer(kind=jpim), target :: ihash_pe(nhash,nproc)
integer(kind=jpim) :: iallhash(nhash), irecvct(nproc)

integer(c_int8_t) :: iblock(64,jpnotp,ngomvar)
integer(kind=jpim) :: ilen_block(jpnotp,ngomvar)
integer(kind=jpim), target :: imyhash_2d(nhash,jpnotp,ngomvar)
integer(kind=jpim), target :: ihash_pe_2d(nhash,jpnotp,ngomvar,nproc)
integer(kind=jpim) :: iallhash_2d(nhash,jpnotp,ngomvar)

integer(c_int64_t) :: inbytes

integer(kind=jpim),pointer :: ihash_flat(:), imyhash_flat(:)


if (lhook) call dr_hook('GOM_MOD:GOM_PRINT_RMS',0,zhook_handle)

call gstats(1999,0)

! It would be equally easy to produce post-interpolation buffer 
! statistics in debugging scenarios by changing this pointer to 
! "s=>g%post" - and obviously you would need to add calls 
! to gom_print_rms in places where gom%post is actually in use.
s => g%pool

! Find local sum of squares
zsquare(:) = 0.0_JPRB
inobs  (:) = 0
inpts  (:) = 0
do ivar = 1, ngomvar 

  ! Initialise hashes
  if(lgom_checksum) then
    inbytes = 0
    do iobtyp = 1,jpnotp
      call sha256_hash(c_loc(s%storage(1)),inbytes,imyhash_2d(:,iobtyp,ivar),iblock(:,iobtyp,ivar),ilen_block(iobtyp,ivar),1)
!Fix for gfortran 
!rek      call sha256_hash(c_loc(s%storage),inbytes,imyhash_2d(:,iobtyp,ivar),iblock(:,iobtyp,ivar),ilen_block(iobtyp,ivar),1)
    enddo
  endif

  do iobs = 1, size(s%index)
    if (s%index(iobs)%linterp(ivar)) then 

      iobtyp = s%index(iobs)%iobtyp  
      istart = s%index(iobs)%istart(ivar) ! Start and end point in GOM storage area
      iend   = s%index(iobs)%iend(ivar)
      ipos   = (ivar-1) * jpnotp + iobtyp ! Index in pseudo-2D (obtype, gom variable) 

      zsquare(ipos) = zsquare(ipos) + sum(s%storage(istart:iend)**2)
      inpts  (ipos) = inpts  (ipos) + (iend-istart+1)
      inobs  (ipos) = inobs  (ipos) + 1

      ! Build hash
#if defined(__GFORTRAN__)
inbytes = (iend-istart+1)*JPRB
#else
! c_sizeof is Fortran 2008
inbytes = c_sizeof(s%storage(istart:iend))
#endif
      if(lgom_checksum) call sha256_hash(c_loc(s%storage(istart:iend)),inbytes,&
        & imyhash_2d(:,iobtyp,ivar),iblock(:,iobtyp,ivar),ilen_block(iobtyp,ivar),2)

    endif
  enddo

  ! Complete hashes
  if(lgom_checksum) then
    inbytes = 0
    do iobtyp = 1,jpnotp
      call sha256_hash(c_loc(s%storage(1)),inbytes,imyhash_2d(:,iobtyp,ivar),iblock(:,iobtyp,ivar),ilen_block(iobtyp,ivar),3)
    enddo
  endif

enddo

! Sum over all processors
call gstats(666,0)
call mpl_allreduce(zsquare,'SUM',ldreprod=.true.,cdstring='GOM_MOD:GOM_PRINT_RMS')
call mpl_allreduce(inpts  ,'SUM',cdstring='GOM_MOD:GOM_PRINT_RMS')
call mpl_allreduce(inobs  ,'SUM',cdstring='GOM_MOD:GOM_PRINT_RMS')
call gstats(666,1)

! Compute RMS and escape from the pseudo-2D world
do ivar = 1, ngomvar
  do iobtyp = 1, jpnotp
    ipos = (ivar-1) * jpnotp + iobtyp ! Index in pseudo-2D
    if(inpts(ipos) > 0) then
      zrms_global(iobtyp,ivar) = sqrt(zsquare(ipos)/inpts(ipos))
    else
      zrms_global(iobtyp,ivar) = 0.0_JPRB
    endif
    inobs_global(iobtyp,ivar) = inobs(ipos) 
  enddo
enddo

! Compute SHA256 hash - may sound like overkill but fast, well
! documented and supported. Plus obviously very good collision
! resistance, as our purpose here is to use it as a checksum.
! Hash is by nature serial, so a separate hash is computed on
! each PE and all those are gathered and themselves hashed together.
! Hopefully not a bad thing to do.

! Collect hashes and compute "hash of hashes" (see also below)
if(lgom_checksum) then
  imyhash_flat(1:size(imyhash_2d))=>imyhash_2d
  ihash_flat(1:size(ihash_pe_2d))=>ihash_pe_2d
  irecvct(:)=nhash*jpnotp*ngomvar
  call mpl_gatherv(ksendbuf=imyhash_flat,krecvbuf=ihash_flat, &
    & krecvcounts=irecvct,cdstring='GOM_MOD 2D hashing')
  do ivar = 1, ngomvar
    do iobtyp = 1, jpnotp
      if(nproc > 1) then
        do iproc = 1,nproc
          iaction = 2
          if (iproc == 1) iaction = 1
          if (iproc == nproc) iaction = 3
#if defined(__GFORTRAN__)
inbytes = size(ihash_pe_2d,dim=1)*JPIM
#else
inbytes = c_sizeof(ihash_pe_2d(:,iobtyp,ivar,iproc))
#endif
          call sha256_hash(c_loc(ihash_pe_2d(:,iobtyp,ivar,iproc)),&
            & inbytes, iallhash_2d(:,iobtyp,ivar),&
            & iblock(:,iobtyp,ivar), ilen_block(iobtyp,ivar), iaction)
        enddo
      else
        iallhash_2d(:,iobtyp,ivar) = ihash_pe_2d(:,iobtyp,ivar,1)
      endif
    enddo
  enddo
endif

! Compulsory hash over the full GOM storage area (not broken down by variable)
#if defined(__GFORTRAN__)
inbytes = size(s%storage)*JPRB
#else
inbytes = c_sizeof(s%storage)
#endif
call sha256_hash(c_loc(s%storage(1)),inbytes,imyhash,iblock(:,1,1),ilen_block(1,1),0)
irecvct(:)=nhash
ihash_flat(1:size(ihash_pe))=>ihash_pe
call mpl_gatherv(ksendbuf=imyhash,krecvbuf=ihash_flat, &
   & krecvcounts=irecvct,cdstring='GOM_MOD hashing')
#if defined(__GFORTRAN__)
inbytes = size(ihash_pe)*JPIM
#else
inbytes = c_sizeof(ihash_pe)
#endif
call sha256_hash(c_loc(ihash_pe(1,1)),inbytes,iallhash(:),iblock(:,1,1),ilen_block(1,1),0)

! Print
write(nulout,*) '-------------------------------------------------------'
write(nulout,*) 'Norm of interpolation operator (GOM) variables - start'
write(nulout,*) '(not reproducible with different numbers of processors)'
write(nulout,*) '-------------------------------------------------------'

write(nulout,'("Checksum over all GOM variables: ",8Z8.8)') iallhash

do iobtyp = 1,jpnotp
  inobs_obtyp = maxval(inobs_global(iobtyp,:))
  if (inobs_obtyp > 0) then
    write(nulout,*) 'Observation type:',iobtyp,'Number of obs:',inobs_obtyp
    if(lgom_checksum) then
      write(nulout,*) '  GOM variable                RMS                                Checksum'
    else
      write(nulout,*) '  GOM variable                RMS'
    endif
    do ivar = 1, ngomvar
      if(inobs_global(iobtyp,ivar) > 0) then
        if(lgom_checksum) then
          write(nulout,'(3x,a,e30.23,2x,8z8.8)') gvar(ivar)%var_name, zrms_global(iobtyp,ivar), iallhash_2d(:,iobtyp,ivar)
        else
          write(nulout,'(3x,a,e30.23,2x,8z8.8)') gvar(ivar)%var_name, zrms_global(iobtyp,ivar)
        endif
      endif
    enddo
    write(nulout,*) '-------------------------------------------------------' 
  endif
enddo

write(nulout,*) 'Norm of interpolation operator (GOM) variables - end'
write(nulout,*) '-------------------------------------------------------'

call gstats(1999,1)

if (lhook) call dr_hook('GOM_MOD:GOM_PRINT_RMS',1,zhook_handle)
end subroutine gom_print_rms

! -------------------------------------------------
! Compute dot product
! -------------------------------------------------
subroutine gom_dotprod(g1, g2, prod)

type(type_gom),target,  intent(in) :: g1, g2 ! GOM structure
real(kind=jprb), intent(out) :: prod

real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook('GOM_MOD:GOM_DOTPROD',0,zhook_handle)

! Reasonable but not exhaustive test of compatibility between the two GOMs
if (g1%pool%ilen_storage /= g2%pool%ilen_storage) call abor1('GOM_DOTPROD: Incompatible GOMs')

! Being able to implement this in 2 lines of code somewhat justifies all the work... (AJGDB 5/4/2016)
prod = sum(g1%pool%storage * g2%pool%storage)
call mpl_allreduce(prod,'SUM',ldreprod=.true.,cdstring='GOM_MOD:GOM_DOTPROD')

if (lhook) call dr_hook('GOM_MOD:GOM_DOTPROD',1,zhook_handle)
end subroutine gom_dotprod

! -------------------------------------------------
! Maps a field pointer to the correct part of the
! storage area: level fields
! -------------------------------------------------
subroutine pointer_assign_1d(knDim1,pstorage_area,pgom_component)

integer(kind=jpim), intent(in) :: knDim1
real(kind=jprb), target,  intent(in)  :: pstorage_area(knDim1)
real(kind=jprb), pointer              :: pgom_component(:)

! Do not add DR HOOK to this routine: it causes very poor performance

pgom_component => pstorage_area

end subroutine pointer_assign_1d

! ------------------------------------------------------
! Maps the field pointer to the correct part of the
! storage area: column fields
! This is achieved by using an F77 function interface to 
! convert part of a 1D storage area to a pointer with the 
! correct 2D shape. This is hacky but the only way to do it
! in Fortran 90/95. We should be able to eliminate these "assign" 
! routines when we go to a more recent Fortran standard, 
! where this is allowed to be done directly:
!   pgom(:,:) => pstorage(:) 
! Note that this all assumes and requires a contiguous 
! memory allocation in the "storage" array.
! ------------------------------------------------------
subroutine pointer_assign_2d(knDim1,knDim2,pstorage_area,pgom_component)

integer(kind=jpim), intent(in) :: knDim1,knDim2
real(kind=jprb), target,  intent(in)  :: pstorage_area(knDim1,knDim2)
real(kind=jprb), pointer              :: pgom_component(:,:)

! Do not add DR HOOK to this routine: it causes very poor performance

pgom_component => pstorage_area

end subroutine pointer_assign_2d

! ----------------------------------------------------
! Maps the field pointer to the correct part of the
! storage area: 3d fields. See comments to _2d version
! ----------------------------------------------------
subroutine pointer_assign_3d(knDim1,knDim2,knDim3,pstorage_area,pgom_component)

integer(kind=jpim), intent(in) :: knDim1,knDim2,knDim3
real(kind=jprb), target,  intent(in)  :: pstorage_area(knDim1,knDim2,knDim3)
real(kind=jprb), pointer              :: pgom_component(:,:,:)

! Do not add DR HOOK to this routine: it causes very poor performance

pgom_component => pstorage_area

end subroutine pointer_assign_3d

! ----------------------------------------------------------
! Direct access to the contents of the GOM storage area
! by means of a pointer. There is one version for each
! shape of GOM variable (e.g. 1D, 2D, 3D). 

! Returns TRUE if the variable is available, FALSE otherwise

! NOTE: Direct access can be unsafe (e.g. the possibility 
! of dangling pointers) so it is not recommended for normal
! use. Use GOM_GET or GOM_SET by preference. 
! ----------------------------------------------------------
logical function gom_access_1d(g, kobs, kid, pvar, ldpost)

type(type_gom),target,  intent( in)  :: g    ! GOM structure
integer(kind=jpim),     intent( in)  :: kobs ! Observation number within the GOM structure
integer(kind=jpim),     intent( in)  :: kid  ! GOM variable ID
real(kind=jprb),pointer              :: pvar(:)
logical, optional,      intent( in)  :: ldpost ! Accesses POST buffer instead of the default POOL buffer.

type(type_gom_store), pointer :: s    ! GOM storage area
real(kind=jprb),pointer  :: znew (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

if (gvar(kid)%ndims /= 1) then
  call abor1('GOM_ACCESS_1D: '//gvar(kid)%var_name//' is not a 1D variable')
endif

s => g%pool
if(present(ldpost)) then
  if(ldpost) s => g%post
endif

if (s%index(kobs)%linterp(kid)) then 
  znew=>s%storage(s%index(kobs)%istart(kid):s%index(kobs)%iend(kid))
  call pointer_assign_1d( s%index(kobs)%inprofiles, znew, pvar)
  gom_access_1d = .true.
else
  pvar => null()
  gom_access_1d = .false.
endif

end function gom_access_1d
! ----------------------------------------------------------
logical function gom_access_2d(g, kobs, kid, pvar, ldpost)

type(type_gom),target,  intent( in)  :: g    ! GOM structure
integer(kind=jpim),     intent( in)  :: kobs ! Observation number within the GOM structure
integer(kind=jpim),     intent( in)  :: kid  ! GOM variable ID
real(kind=jprb),pointer              :: pvar(:,:)
logical, optional,      intent( in)  :: ldpost ! Accesses POST buffer instead of the default POOL buffer.

type(type_gom_store), pointer :: s    ! GOM storage area
real(kind=jprb),pointer  :: znew (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

if (gvar(kid)%ndims /= 2) then
  call abor1('GOM_ACCESS_2D: '//gvar(kid)%var_name//' is not a 2D variable')
endif

s => g%pool
if(present(ldpost)) then
  if(ldpost) s => g%post
endif

if (s%index(kobs)%linterp(kid)) then 
  znew=>s%storage(s%index(kobs)%istart(kid):s%index(kobs)%iend(kid))
  call pointer_assign_2d( g%inlevels, s%index(kobs)%inprofiles, znew, pvar)
  gom_access_2d = .true.
else
  pvar => null()
  gom_access_2d = .false.
endif

end function gom_access_2d
! ----------------------------------------------------------
logical function gom_access_3d(g, kobs, kid, pvar, ldpost)

type(type_gom), target,  intent( in) :: g    ! GOM structure
integer(kind=jpim),      intent( in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),      intent( in) :: kid  ! GOM variable ID
real(kind=jprb), pointer             :: pvar(:,:,:)
logical, optional,       intent( in) :: ldpost ! Accesses POST buffer instead of the default POOL buffer.

type(type_gom_store), pointer :: s    ! GOM storage area
real(kind=jprb),pointer  :: znew (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

if (gvar(kid)%ndims /= 3) then
  call abor1('GOM_ACCESS_3D: '//gvar(kid)%var_name//' is not a 3D variable')
endif

s => g%pool
if(present(ldpost)) then
  if(ldpost) s => g%post
endif

if (s%index(kobs)%linterp(kid)) then 
  znew=>s%storage(s%index(kobs)%istart(kid):s%index(kobs)%iend(kid))
  call pointer_assign_3d( g%inlevels, g%insubvar(kid), s%index(kobs)%inprofiles, znew, pvar)
  gom_access_3d = .true.
else
  pvar => null()
  gom_access_3d = .false.
endif

end function gom_access_3d
! ----------------------------------------------------------

! ----------------------------------------------------------
! Functions to get or set GOM variables. A much safer
! (but possibly slower and less flexible) means of access 
! than the pointer method offered by gom_access.
! Returns TRUE if the variable is available, FALSE otherwise
! ----------------------------------------------------------
logical function gom_get_1d(g, kobs, kid, pvar, pset_missing, ld_no_multipoint)

type(type_gom),       intent( in) :: g    ! GOM structure
integer(kind=jpim),   intent( in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent( in) :: kid  ! GOM variable ID
real(kind=jprb),      intent(out) :: pvar(:) ! Contents of the GOM variable 
real(kind=jprb), optional, intent(in) :: pset_missing ! Return value if GOM is not available (default HUGE)
logical, optional,    intent( in) :: ld_no_multipoint ! Where parts of the code are not "2D" enabled, 
                                                      ! this is a workaround

real(kind=jprb), pointer         :: zaccess(:)

! Do not add DR HOOK to this routine: it causes poor performance

gom_get_1d = .false.
if( gom_access_1d(g, kobs, kid, zaccess) ) then
  if(.not. present(ld_no_multipoint)) then
    if( all(shape(pvar) == shape(zaccess)) ) then
      pvar = zaccess 
      gom_get_1d = .true.
    else
      call abor1('GOM_GET_1D: Mismatched variable size')
    endif
  else
    ! A simple way of reducing multipoint variables
    ! in contexts where the arrays do not have the extra dimension.
    ! AJGDB ultimately, I would hope to remove this option
    pvar(1) = zaccess(1) 
    gom_get_1d = .true.
  endif
else
  if(present(pset_missing)) then
    pvar = pset_missing
  else
    pvar = gom_missing_value
  endif
endif

end function gom_get_1d
! ----------------------------------------------------------
logical function gom_get_2d(g, kobs, kid, pvar, pset_missing, ld_no_multipoint)

type(type_gom),       intent( in) :: g    ! GOM structure
integer(kind=jpim),   intent( in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent( in) :: kid  ! GOM variable ID
real(kind=jprb),      intent(out) :: pvar(:,:) ! Contents of the GOM variable 
real(kind=jprb), optional, intent(in) :: pset_missing ! Return value if GOM is not available (default HUGE)
logical, optional,    intent( in) :: ld_no_multipoint ! Workaround where parts of the code are not "2D"  

real(kind=jprb), pointer         :: zaccess(:,:)

! Do not add DR HOOK to this routine: it causes poor performance

gom_get_2d = .false.
if( gom_access_2d(g, kobs, kid, zaccess) ) then
  if(.not. present(ld_no_multipoint)) then
    if( all(shape(pvar) == shape(zaccess)) ) then
      pvar = zaccess
      gom_get_2d = .true.
    else
      call abor1('GOM_GET_2D: Mismatched variable size')
    endif
  else
    ! A simple way of reducing multipoint variables
    pvar(:,1) = zaccess(:,1) 
    gom_get_2d = .true.
  endif
else
  if(present(pset_missing)) then
    pvar = pset_missing
  else
    pvar = gom_missing_value
  endif
endif

end function gom_get_2d
! ----------------------------------------------------------
logical function gom_get_3d(g, kobs, kid, k3d, pvar, pset_missing)

type(type_gom),       intent( in) :: g    ! GOM structure
integer(kind=jpim),   intent( in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent( in) :: kid  ! GOM variable ID
integer(kind=jpim),   intent( in) :: k3d  ! GOM sub-variable ID
real(kind=jprb),      intent(out) :: pvar(:,:) ! Contents of the GOM variable 
real(kind=jprb), optional, intent(in) :: pset_missing ! Return value if GOM is not available (default HUGE)

real(kind=jprb), pointer :: zaccess(:,:,:)

! Do not add DR HOOK to this routine: it causes poor performance

gom_get_3d = .false.
if( gom_access_3d(g, kobs, kid, zaccess) ) then
  if( all(shape(pvar) == shape(zaccess(:,k3d,:))) ) then
    pvar = zaccess(:,k3d,:) 
    gom_get_3d = .true.
  else
    call abor1('GOM_GET_3D: Mismatched variable size')
  endif
else
  if(present(pset_missing)) then
    pvar = pset_missing
  else
    pvar = gom_missing_value
  endif
endif

end function gom_get_3d
! ----------------------------------------------------------
logical function gom_set_1d(g, kobs, kid, pvar, ldsum, ld_no_multipoint)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
real(kind=jprb),      intent(in) :: pvar(:) ! 
logical, optional,    intent(in) :: ldsum ! Triggers adjoint sum behaviour rather than overwrite
logical, optional,    intent(in) :: ld_no_multipoint ! Workaround where parts of the code are not "2D"  
 
real(kind=jprb), pointer         :: zaccess(:)
logical :: llsum

! Do not add DR HOOK to this routine: it causes poor performance

llsum = .false.
if(present(ldsum)) llsum = ldsum

gom_set_1d = .false.
if( gom_access_1d(g, kobs, kid, zaccess) ) then
  if(.not. present(ld_no_multipoint)) then
    if( all(shape(pvar) == shape(zaccess)) ) then
      if(llsum) then
        zaccess(:) = zaccess(:) + pvar(:)
      else
        zaccess(:) = pvar(:)  
      endif
      gom_set_1d = .true.
    else
      call abor1('GOM_SET_1D: Mismatched variable size')
    endif
  else
    ! A simple way of reducing multipoint variables
    ! AJGDB essentially a hack to get "2D" working until the 
    ! whole obs op is compatible (in its dimensions) with 2D
    if(llsum) then
      zaccess(1) = zaccess(1) + pvar(1)
    else
      zaccess(1) = pvar(1)  
    endif
    gom_set_1d = .true.
  endif
endif

end function gom_set_1d
! ----------------------------------------------------------
logical function gom_set_2d(g, kobs, kid, pvar, ldsum)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
real(kind=jprb),      intent(in) :: pvar(:,:)
logical, optional,    intent(in) :: ldsum ! Triggers adjoint sum behaviour rather than overwrite

real(kind=jprb), pointer         :: zaccess(:,:)
logical :: llsum

! Do not add DR HOOK to this routine: it causes poor performance

llsum = .false.
if(present(ldsum)) llsum = ldsum

gom_set_2d = .false.
if( gom_access_2d(g, kobs, kid, zaccess) ) then
  if( all(shape(pvar) == shape(zaccess)) ) then
    if(llsum) then
      zaccess(:,:) = zaccess(:,:) + pvar(:,:)
    else
      zaccess(:,:) = pvar(:,:)  
    endif
    gom_set_2d = .true.
  else
    call abor1('GOM_SET_2D: Mismatched variable size')
  endif
endif

end function gom_set_2d
! ----------------------------------------------------------
logical function gom_set_3d(g, kobs, kid, k3d, pvar, ldsum)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kobs ! Observation number within the GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
integer(kind=jpim),   intent(in) :: k3d  ! GOM sub-variable ID
real(kind=jprb),      intent(in) :: pvar(:,:)  
logical, optional,    intent(in) :: ldsum  ! Triggers adjoint sum behaviour rather than overwrite

real(kind=jprb), pointer         :: zaccess(:,:,:)
logical :: llsum

! Do not add DR HOOK to this routine: it causes poor performance

llsum = .false.
if(present(ldsum)) llsum = ldsum

gom_set_3d = .false.
if( gom_access_3d(g, kobs, kid, zaccess) ) then
  if( all(shape(pvar) == shape(zaccess(:,k3d,:))) ) then
    if(llsum) then
      zaccess(:,k3d,:) = zaccess(:,k3d,:) + pvar(:,:)
    else
      zaccess(:,k3d,:) = pvar(:,:)  
    endif
    gom_set_3d = .true.
  else
    call abor1('GOM_SET_3D: Mismatched variable size')
  endif
endif

end function gom_set_3d
! ----------------------------------------------------------

! --------------------------------------------------------------
! Checks to see if a GOM variable is supposed to be interpolated, 
! given the variable ID and the obtype
! --------------------------------------------------------------
logical function gom_is_interpolated(g, kid, kobtype)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
integer(kind=jpim),   intent(in) :: kobtype ! Observation type

! Do not add DR HOOK to this routine: it causes poor performance

gom_is_interpolated = g%linterp(kobtype,kid)

end function gom_is_interpolated

! -----------------------------------------------------------
! Sets the interpolation status of a GOM variable 
! AJGDB This is clunky but strict F95 and the NEC compiler
! prevents us allowing direct public access to linterp in
! type_gom, which would be less clunky
! -----------------------------------------------------------
subroutine gom_set_interpolated(g, kid, kobtype, ldinterp)

type(type_gom),               intent(inout) :: g    ! GOM structure
integer(kind=jpim), optional, intent(in)    :: kid     ! GOM variable ID
integer(kind=jpim), optional, intent(in)    :: kobtype ! Observation type
logical,                      intent(in)    :: ldinterp

! Do not add DR HOOK to this routine: it causes poor performance

if( present(kobtype) .and. present(kid) ) then

  g%linterp(kobtype,kid) = ldinterp 

elseif( present(kobtype) ) then

  g%linterp(kobtype,:)   = ldinterp

elseif( present(kid) ) then

  g%linterp(:,kid)       = ldinterp

else
  g%linterp(:,:)         = ldinterp
endif

end subroutine gom_set_interpolated

! -----------------------------------------------------------
! Sets the interpolation method for a GOM variable 
! -----------------------------------------------------------
subroutine gom_set_interp_type(g, kid, kobtype, kinterp_type)

type(type_gom),               intent(inout) :: g    ! GOM structure
integer(kind=jpim), optional, intent(in)    :: kid     ! GOM variable ID
integer(kind=jpim), optional, intent(in)    :: kobtype ! Observation type
integer(kind=jpim),           intent(in)    :: kinterp_type

! Do not add DR HOOK to this routine: it causes poor performance

if( present(kobtype) .and. present(kid) ) then

  g%interp_type(kobtype,kid) = kinterp_type 

elseif( present(kobtype) ) then

  g%interp_type(kobtype,:)   = kinterp_type

elseif( present(kid) ) then

  g%interp_type(:,kid)       = kinterp_type

else
  g%interp_type(:,:)         = kinterp_type
endif

end subroutine gom_set_interp_type

! --------------------------------------------------------------
! Gets access to the interpolation buffers used by slextpol etc.
! --------------------------------------------------------------
subroutine gom_pre_interp_access(g, pre)

type(type_gom),               intent(in)  :: g   ! GOM structure
type(type_pre_interp_access), intent(out) :: pre ! Access type

pre%storage      => g%pre%storage
pre%rparob1      => g%pre%rparob1
pre%ilen_storage =  g%pre%ilen_storage

end subroutine gom_pre_interp_access

! --------------------------------------------------------------
! Checks if a variable is on in the pre-interpolation buffer.
! This is not obtype dependent.
! --------------------------------------------------------------
logical function gom_pre_on(g, kid)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID

! Do not add DR HOOK to this routine: it causes poor performance

gom_pre_on = g%pre%on(kid)

end function gom_pre_on

! -------------------------------------------------------------
! Set codes corresponding to sub variables that can be read 
! later in the observation world. 
! -------------------------------------------------------------
subroutine gom_subvar_codes_set(g, kid, ksubvar_code)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
integer(kind=jpim),   intent(in) :: ksubvar_code(:)  ! GRIB codes

if( size(g%isubvar_code(1:g%insubvar(kid),kid)) == size(ksubvar_code) ) then
  g%isubvar_code(1:g%insubvar(kid),kid) = ksubvar_code
else
  call abor1('GOM_SUBVAR_CODES_SET: Unexpected number of subvar codes')
endif

end subroutine gom_subvar_codes_set

! -------------------------------------------------------------
! Get subvar codes - used for distinguishing sub-fields (chem, ghg, aero) 
! -------------------------------------------------------------
subroutine gom_subvar_codes_get(g, kid, ksubvar_code)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID
integer(kind=jpim),   intent(out) :: ksubvar_code(:)  ! GRIB codes

if( size(g%isubvar_code(1:g%insubvar(kid),kid)) == size(ksubvar_code) ) then
  ksubvar_code = g%isubvar_code(1:g%insubvar(kid),kid) 
else
  call abor1('GOM_SUBVAR_CODES_GET: Unexpected number of grib codes')
endif

end subroutine gom_subvar_codes_get

! ------------------------------------
! Find size of the sub-variable dimension
! ------------------------------------
integer(kind=jpim) function gom_subvar_number(g, kid)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kid  ! GOM variable ID

gom_subvar_number = g%insubvar(kid) 

end function gom_subvar_number

! ------------------------------------
! Find number of vertical levels
! ------------------------------------
integer(kind=jpim) function gom_nflevg(g)

type(type_gom),       intent(in) :: g    ! GOM structure

gom_nflevg = g%inlevels 

end function gom_nflevg

! ------------------------------------
! Find number of horizontal points ("2D" GOMS)
! ------------------------------------
integer(kind=jpim) function gom_nhoriz(g, kobs)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kobs ! Observation number within the GOM structure

gom_nhoriz = g%pool%index(kobs)%inprofiles

end function gom_nhoriz

! --------------------------------------------------------------
! Number of observations to be sent in a particular timeslot
! --------------------------------------------------------------
integer(kind=jpim) function gom_sendobs_number(g,kts)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kts  ! Timeslot number

gom_sendobs_number = g%glob%mapsendobs(kts)

end function gom_sendobs_number

! --------------------------------------------------------------
! Number of observations to be sent in a particular timeslot.
! Adjoint version.
! --------------------------------------------------------------
integer function gom_sendobs_number_ad(g,kts)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kts  ! Timeslot number

gom_sendobs_number_ad = g%glob%maprecvobsad(kts)

end function gom_sendobs_number_ad

! --------------------------------------------------------------
! Returns information describing the observations to be sent in a 
! particular timeslot
! --------------------------------------------------------------
subroutine gom_sendobs_details(g,kts,plat,plon,kcdtyp,kcdret,kobtyp)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kts  ! Timeslot number
real(kind=jprb),      intent(out):: plat(:), plon(:) ! latitude, longitude
integer(kind=jpim),   intent(out):: kcdtyp(:), kcdret(:), kobtyp(:) ! Codetype, ?, obstype

integer(kind=jpim) :: ioffts, ipromb, jobs

ioffts = g%glob%nstasend(1,kts)
ipromb = g%glob%mapsendobs(kts)

if ( size(plat) /= ipromb ) call abor1("GOM_SENDOBS_DETAILS: incorrect array size")

do jobs = 1,ipromb
  plat(jobs) = g%glob%rlatsend(ioffts+jobs)
  plon(jobs) = g%glob%rlonsend(ioffts+jobs)
  kcdtyp(jobs) = g%glob%nchsend(ioffts+jobs)
  kcdret(jobs) = g%glob%nretsend(ioffts+jobs)
  kobtyp(jobs) = mod(g%glob%ntypsend(ioffts+jobs),100)
enddo

end subroutine gom_sendobs_details

! --------------------------------------------------------------
! Returns a checksum across some (non-exhaustive) invariant 
! information held by the GOM. Used by supergom to verify it has 
! a genuine, uncorrupted GOM to work with - before we start 
! overwriting memory!
! --------------------------------------------------------------
function gom_self_checksum(g)

type(type_gom), intent(in) :: g    ! GOM structure 
integer(kind=jpim)         :: gom_self_checksum(nhash)

integer(c_int8_t)  :: iblock(64)
integer(kind=jpim) :: ilen_block
integer(c_int64_t) :: inbytes

if(.not.associated(g%glob)) call abor1('GOM_SELF_CHECKSUM: globstab not associated')

! AJGDB : won't work properly with gfortran, which needs to get with F2008 before it can do this...
#if !defined (__GFORTRAN__)
inbytes = c_sizeof(g%glob%nobssend)
call sha256_hash(c_loc(g%glob%nobssend(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,1)
inbytes = c_sizeof(g%glob%nstasend)
call sha256_hash(c_loc(g%glob%nstasend(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%glob%nobsrecv)
call sha256_hash(c_loc(g%glob%nobsrecv(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%glob%nstarecv)
call sha256_hash(c_loc(g%glob%nstarecv(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%pre%istart)
call sha256_hash(c_loc(g%pre%istart(1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%pre%iend)
call sha256_hash(c_loc(g%pre%iend(1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%pre%istart)
call sha256_hash(c_loc(g%pre%istart(1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%interp_type)
call sha256_hash(c_loc(g%interp_type(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%linterp)
call sha256_hash(c_loc(g%linterp(1,1)),inbytes,gom_self_checksum,iblock,ilen_block,2)
inbytes = c_sizeof(g%ivar_nlev)
call sha256_hash(c_loc(g%ivar_nlev(1)),inbytes,gom_self_checksum,iblock,ilen_block,3)
#else
! ... inspired by classic bad passwords worldwide:
gom_self_checksum=(/1,2,3,4,5,6,7,8/)
#endif

end function gom_self_checksum

! --------------------------------------------------------------
! Returns information describing the observations to be sent in a 
! particular timeslot. Adjoint version.
! --------------------------------------------------------------
subroutine gom_sendobs_details_ad(g,kts,plat,plon,kobtyp)

type(type_gom),       intent(in) :: g    ! GOM structure
integer(kind=jpim),   intent(in) :: kts  ! Timeslot number
real(kind=jprb),      intent(out):: plat(:), plon(:) ! latitude, longitude
integer(kind=jpim),   intent(out):: kobtyp(:) ! obstype

integer(kind=jpim) :: ioffts, ipromb, jobs, iobs

ioffts = g%glob%nstarecvad(1,kts)
ipromb = g%glob%maprecvobsad(kts)

if ( size(plat) /= ipromb ) call abor1("GOM_SENDOBS_DETAILS_AD: incorrect array size")

do jobs=1,ipromb
  iobs = g%glob%nglobkeyad(ioffts+jobs)
  plat(iobs) = g%glob%rlatrecvad(ioffts+jobs)
  plon(iobs) = g%glob%rlonrecvad(ioffts+jobs)
  kobtyp(iobs) = mod(g%glob%ntyprecvad(ioffts+jobs),100)
enddo

end subroutine gom_sendobs_details_ad

!**** rotate_uv, formerly:

! !****  PREINTUV/TL/AD - CONVERSION OF U,V FROM MODEL GRID AXES TO GEOGRAPHICAL AXES
! !     A. MARY           2012/07/23       METEO-FRANCE
!      after section 2.2 of OBSHOR, moved here.
!        PREINTUV IS CALLED ONLY IF NSTTYP>1 OR LELAM

! Note: The call to PREINTUV is only necessary when the model winds are not 
! projected upon regular meridian and zonal directions (North,East).
! This happen on stretched grids (NSTTYP>1) or LAM grids (Stereo-Polar, Lambert
! or Rotated-Tilted-Mercator projections).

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
subroutine set_rotate_uv(kdlen,kflevg,khoriz,kposm,g,g5,ld_ad)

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
if (lhook) call dr_hook('set_rotate_uv',0,zhook_handle)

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

    ! convert (rotate) ul,vl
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

    ! convert (rotate) u,v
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
    call abor1('set_rotate_uv : gom compas(gnordl,gnordm) is not accessible !')
  endif
enddo

if (lhook) call dr_hook('set_rotate_uv',1,zhook_handle)

end subroutine set_rotate_uv

end module gom_mod
