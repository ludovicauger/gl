module supergom_class
!-----------------------------------------------------------------------
!   Supergom - Manages the interpolation from model to observation space. Uses:
!
!      gom_mod  - low-level management of model input, interpolation to obs location, message passing to obs PE
!      yomglobs, mkglobstab - basic GOM tables for message passing and obs location
!      cobs, cobsall, slint, obshor - higher-level management of horizontal interpolation and model input
!      gom_plus - reconstructs additional parts of the model state (e.g. pressure profile)
!                 and provides a container for accessing model data in the obs operator
!
!   Author.
!   -------
!   Alan Geer 11-Feb-2016 - model <-> observation space interpolation in one object

!   Modifications.
!   --------------
!   F. Duruiseeau 10-Jan-2019 : Allow to use BAYRAD (multi-point with SATEM), not ECMWF
!
!
!------------------------------------------------------------------------

use parkind1, only : jpim, jpib, jprb
use yomhook , only : lhook, dr_hook
use gom_mod , only : type_gom, gom_set_all, gom_print_rms, gom_get, &
  & gom_destroy, gom_nflevg, gom_dotprod, nhash, gom_self_checksum, gom_nhoriz,gom_set_random
use gom_plus, only : type_gom_plus, gom_plus_create, gom_plus_create_ad, &
  & gom_plus_dim_alloc, gom_plus_read_dump, gom_plus_dump, gom_plus_destroy, &
  & gom_plus_zero, gom_plus_copy, gom_plus_make_slant_path, gom_plus_make_slant_path_tl, &
  & gom_plus_make_slant_path_ad
use geometry_mod , only : geometry
use yomlocs, only : tobslocs
use surface_fields_mix , only : tsurf
use obsop_sets, only : type_set_info, class_obsop_sets
use yomgmv, only : tgmv
use yomvert, only  : tvertical_geom,alloc_copy_vertical_geom,dealloc_vertical_geom
use type_model, only : model
use yomectab, only : tecvar
!use yom_ygfl, only : ygfl
use yomlun, only: nulout
use yommp0, only : myproc, my_region_ns, my_region_ew
use yomcoctp , only : nsatem
use eint_mod, only : sl_struct, deallo_sl_struct
use iso_c_binding, only : c_int8_t
use yomct0       , only : lecmwf


implicit none
private

type, public :: class_supergom
  private

  ! Interpolation store for normal use
  type(type_gom), pointer :: gom => null()

  ! Nasty store of model-geometry details we need to keep for later in OOPS
  type(tvertical_geom), pointer :: model_vert_details => null()

  ! For offline use, a store of gom_plus from dump files
  type(gp_arr), pointer :: gom_plus_store(:)=> null()

  ! For self-protection, whenever we run a method we check the GOM is valid 
  ! (and not, for example, a pointer to some random bit of memory, or it has
  ! been overwritten, or not initialised... etc)
  integer(kind=jpim) :: gom_checksum(nhash)

  ! SL Halo structures used for interpolations
  ! YROB : for observations
  type(sl_struct) :: yrob
  ! yroa : for observations (adjoint)
  type(sl_struct) :: yroa

  ! Very nasty store of the model object still needed to call model_at_obs from OOPS
  ! Not used by IFS, should be got rid of ASAP (inserted at CY45R1)
  type(model), pointer :: model_obj_ptr => null()

contains

  ! Constructors
  procedure :: create         
  procedure :: create_offline 

  ! Interface with the forecast model, once per timeslot, taking model fields as input
  procedure :: model_in
  procedure :: model_in_tl
  procedure :: model_in_ad

  ! Interface with the observation operator, once per set, with a gom_plus container as output
  procedure :: model_at_obs
  procedure :: model_at_obs_tl
  procedure :: model_at_obs_ad
  procedure :: model_at_obs_empty

  ! Please only use this next routine in CANARI/CANCER (Meteo-France)
  ! AJGDB CANCER needs to transition to GOM_PLUS/SET approach to be consistent with all other 
  ! observation processing in the IFS
  procedure :: single_model_profile_1d

  ! Manipulation of the observation-side GOM arrays (i.e. the "pool" GOMs)
  procedure :: set_zero
  procedure :: dotprod
  procedure :: print_rms
  procedure :: set_random

  ! Dump GOM plus files so that the observation-side supergom can be used offline
  procedure :: offline_dump

  ! Keep essential details of the model (e.g. vertical discretization)
  procedure, private :: grab_model_vert_details

  procedure, private :: create_sl_structs
  
  procedure :: set_model_obj_ptr
  procedure :: get_model_obj_ptr

  ! Choice of callable destructor, or rely on "final" to call it for you
  procedure :: supergom_destroy 
#if !defined (__GFORTRAN__)
  final :: supergom_final
#endif
end type

integer(kind=jpim), parameter :: ndump_filename_len=50

type gp_arr
  type(type_gom_plus) :: gp
end type gp_arr

#include "cobsall.intfb.h"
#include "cobsalltl.intfb.h"
#include "cobsallad.intfb.h"
#include "sugoms.intfb.h"
#include "su_surf_flds.intfb.h"

contains

!------------------------------------------------------------------------
subroutine create(this,ydgeometry,ydmodel,ydobslocs,ldobstl,ldcasig)
  use type_model, only : model
  class(class_supergom), intent(inout) :: this
  type(geometry),        intent(in)    :: ydgeometry
  type(model),           intent(inout) :: ydmodel
  type(tobslocs),        intent(in)    :: ydobslocs
  logical,               intent(in)    :: ldobstl ! if TRUE, set up minimal TL/AD version of GOMs
  logical, optional,     intent(in)    :: ldcasig ! if TRUE, interpolate model errors for French OI (canari)

  type(tsurf)            :: ysurf
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('create%class_supergom',0,zhook_handle)

  allocate(this%gom)
  call su_surf_flds(ydgeometry%yrdimv,ysurf,ydmodel,ldverbose=.false.)
  call sugoms(ydgeometry,ysurf,ydmodel%yrml_phy_g%yrdphy,ydmodel%yrml_gconf,ydmodel%yrml_dyn%yrslrep,ydmodel%yrml_phy_mf%yrphy, &
 & ydobslocs,this%gom,ldobstl,ldcasig)
! DEALLOCATE YSURF now
  call this%grab_model_vert_details(ydgeometry)
  call this%create_sl_structs(ydgeometry,ydmodel%yrml_dyn%yrslrep)
  this%gom_checksum = gom_self_checksum(this%gom)

  if (lhook) call dr_hook('create%class_supergom',1,zhook_handle)
end subroutine create

!------------------------------------------------------------------------
! Initialise from gom_plus dump files. Originally it was intended to use the
! gom plus dump file as a random-access file with index, which it has, but
! the requisite F2008 functionality ("access=stream","read(iu, pos=..)" positioning)
! doesn't work on Cray. So read the whole file into memory at the start; memory
! is sufficient to surprisingly large numbers of obs, but certainly not a full observing 
! system.
subroutine create_offline(this,ydgeometry,cdtag)
  class(class_supergom), intent(inout) :: this
  type(geometry),        intent(in)    :: ydgeometry
  character(len=*),      intent(in)    :: cdtag ! tag sometimes needed to identify debug dump files

  integer(kind=jpim) :: insets, iset, iu, ifile_kset
  integer(kind=jpib), allocatable :: ipos_set(:)
  character(len=ndump_filename_len) :: clfilename
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('create_offline%class_supergom',0,zhook_handle)

  call this%grab_model_vert_details(ydgeometry)

  write(clfilename,'("gom_plus_dump_",A,"_pe_",i4.4)') cdtag, myproc
  open(newunit=iu,file=trim(clfilename),status='old',action='read',form='unformatted',&
    & access='stream')

  read(iu) insets
  allocate(ipos_set(insets))
  allocate(this%gom_plus_store(insets))
  read(iu) ipos_set

  do iset=1,insets
  read(iu) ifile_kset
    if(iset == ifile_kset) then
      call gom_plus_read_dump(this%gom_plus_store(iset)%gp,iu)
      call alloc_copy_vertical_geom( this%gom_plus_store(iset)%gp%vgeom, &
        & this%model_vert_details%yrvab, this%model_vert_details%yrveta, this%model_vert_details%yrvfe )
    else
      call abor1('dump file format is not as expected')
    endif
  enddo

  close(iu)
  deallocate(ipos_set)

  if (lhook) call dr_hook('create_offline%class_supergom',1,zhook_handle)
end subroutine create_offline
!------------------------------------------------------------------------
subroutine create_sl_structs(this,ydgeometry,ydslrep)
use yomslrep , only : tslrep
class(class_supergom) , intent(inout) :: this
type(tslrep)          , intent(inout) :: ydslrep
type(geometry)        , intent(in)    :: ydgeometry

integer(kind=jpim) :: idgsah,idgenh

#include "slcset.intfb.h"

associate(yddim=>ydgeometry%yrdim, &
  & yddimv=>ydgeometry%yrdimv,ydgem=>ydgeometry%yrgem, ydmp=>ydgeometry%yrmp, ydcsgleg=>ydgeometry%yrcsgleg, &
 & ydegeo=>ydgeometry%yregeo)
associate( &
 & ndgeng=>yddim%ndgeng, ndgenl=>yddim%ndgenl, ndglg=>yddim%ndglg, &
 & ndgsag=>yddim%ndgsag, ndgsal=>yddim%ndgsal, ndgsur=>yddim%ndgsur, &
 & ndgung=>yddim%ndgung, ndguxg=>yddim%ndguxg, ndguxl=>yddim%ndguxl, &
 & ndlon=>yddim%ndlon, ndlsur=>yddim%ndlsur, ndlung=>yddim%ndlung, &
 & ndluxg=>yddim%ndluxg, ndsur1=>yddim%ndsur1, ngpblks=>yddim%ngpblks, &
 & ngptot=>ydgem%ngptot, nloeng=>ydgem%nloeng, rstret=>ydgem%rstret, &
 & myfrstactlat=>ydmp%myfrstactlat, mylstactlat=>ydmp%mylstactlat, &
 & nfrstlat=>ydmp%nfrstlat, nfrstloff=>ydmp%nfrstloff, nlstlat=>ydmp%nlstlat, &
 & nonl=>ydmp%nonl, nptrfloff=>ydmp%nptrfloff, nptrfrstlat=>ydmp%nptrfrstlat, &
 & nsta=>ydmp%nsta)

! ideally yrob%nslwide should be computed as a function of nobshor
! assume nobshor=203 (12 points interp) as this requires the larger halo
this%yrob%cver='OB'
! nslwide=2 is required for slint and slinttl interpolations
this%yrob%nslwide=2
idgsah = max(ndgsag,ndgsal+nfrstloff-this%yrob%nslwide)-nfrstloff
idgenh = min(ndgeng,ndgenl+nfrstloff+this%yrob%nslwide)-nfrstloff
call slcset(ydgeometry,this%yrob,my_region_ns,my_region_ew,&
 & ndglg,ndlon,ndgsag,ndgeng,ndgsal,ndgenl,idgsah,idgenh,&
 & ndguxl,ndlung,ndluxg,ndgung,ndguxg,&
 & ndsur1,ndlsur,ndgsur,ngptot,&
 & nptrfloff,nfrstloff,myfrstactlat,mylstactlat,&
 & nsta,nonl,nloeng,nptrfrstlat,nfrstlat,nlstlat,&
 & ydcsgleg%rmu,ydcsgleg%rsqm2,ydslrep=ydslrep)

this%yroa%cver='OA'
! nslwide=4 i.e. double required for slintad interpolations
! note only the basic slcset initialisation is required
!   yroa%nslwide=yrob%nslwide*2
this%yroa%nslwide=this%yrob%nslwide*3
idgsah = max(ndgsag,ndgsal+nfrstloff-this%yroa%nslwide)-nfrstloff
idgenh = min(ndgeng,ndgenl+nfrstloff+this%yroa%nslwide)-nfrstloff
call slcset(ydgeometry,this%yroa,my_region_ns,my_region_ew,&
 & ndglg,ndlon,ndgsag,ndgeng,ndgsal,ndgenl,idgsah,idgenh,&
 & ndguxl,ndlung,ndluxg,ndgung,ndguxg,&
 & ndsur1,ndlsur,ndgsur,ngptot,&
 & nptrfloff,nfrstloff,myfrstactlat,mylstactlat,&
 & nsta,nonl,nloeng,nptrfrstlat,nfrstlat,nlstlat,&
 & ydcsgleg%rmu,ydcsgleg%rsqm2,ldcsetonly=.true.,ydslrep=ydslrep)

end associate
end associate

end subroutine create_sl_structs

!------------------------------------------------------------------------
! AJGDB waiting desperately for a proper model state as input here...
subroutine model_in(this,&
 & ydgeometry,ydgmv,ydsurf,ydphy,kdimgmv,ydecvar,ygfl,pgfl,pgmv,pgmvs,&
 & psp_sb,psp_sg,psp_rr,psp_cl,psp_x2,psp_ci,&
!LLL & psd_vf,psd_vv,psd_vd,psd_ws,psd_vx,ldgp_done,ldupd_done)
 & psd_vf,psd_vv,psd_vd,psd_ws,psd_vx,psd_vn,ldgp_done,ldupd_done)
  use yomdyn   , only : tdyn
  use yomphy   , only : tphy
  use yom_ygfl , only : type_gfld
  class(class_supergom),intent(inout) :: this
  type(geometry)       ,intent(in)    :: ydgeometry
  type(tgmv)           ,intent(inout) :: ydgmv
  type(tsurf)          ,intent(inout) :: ydsurf
  type(tphy)           ,intent(inout) :: ydphy
  integer(kind=jpim)   ,intent(in)    :: kdimgmv
  type(tecvar)         ,intent(in)    :: ydecvar
  type(type_gfld)      ,intent(inout) :: ygfl
  real(kind=jprb)      ,intent(in)    :: pgfl(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,ygfl%ndim,ydgeometry%yrdim%ngpblks) 
  real(kind=jprb)      ,intent(in)    :: pgmv(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,kdimgmv,ydgeometry%yrdim%ngpblks) 
  real(kind=jprb)      ,intent(in)    :: pgmvs(ydgeometry%yrdim%nproma,ydgmv%ndimgmvs,ydgeometry%yrdim%ngpblks) 
  real(kind=jprb)      ,intent(in)    :: psp_sb(ydgeometry%yrdim%nproma,ydsurf%ysp_sbd%nlevs,ydsurf%ysp_sbd%ndim,&
                                       & ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psp_sg(ydgeometry%yrdim%nproma,ydsurf%ysp_sgd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psp_rr(ydgeometry%yrdim%nproma,ydsurf%ysp_rrd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psp_cl(ydgeometry%yrdim%nproma,ydsurf%ysp_cld%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psp_x2(ydgeometry%yrdim%nproma,ydsurf%ysp_x2d%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psp_ci(ydgeometry%yrdim%nproma,ydsurf%ysp_cid%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psd_vf(ydgeometry%yrdim%nproma,ydsurf%ysd_vfd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psd_vv(ydgeometry%yrdim%nproma,ydsurf%ysd_vvd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psd_vd(ydgeometry%yrdim%nproma,ydsurf%ysd_vdd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psd_ws(ydgeometry%yrdim%nproma,ydsurf%ysd_wsd%ndim,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      ,intent(in)    :: psd_vx(ydgeometry%yrdim%nproma,ydsurf%ysd_vxd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  real(kind=jprb)      ,intent(in)    :: psd_vn(ydgeometry%yrdim%nproma,ydsurf%ysd_vnd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  logical              ,intent(in)    :: ldgp_done ! to handle the last timestep, when gp model does not run
  logical              ,intent(in)    :: ldupd_done ! used by neutral winds (affects scatterometer only)

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_in%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom)))&
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call cobsall(ydgeometry,ygfl,ydphy,this%yrob,ydgmv,ydsurf,kdimgmv,this%gom,ydecvar,pgfl,pgmv,pgmvs,&
    &          psp_sb,psp_sg,psp_rr,psp_cl,psp_x2,psp_ci,&
    &          psd_vf,psd_vv,psd_vd,psd_ws,psd_vx,psd_vn,ldgp_done,ldupd_done)

  if (lhook) call dr_hook('model_in%class_supergom',1,zhook_handle)
end subroutine model_in

!------------------------------------------------------------------------
! AJGDB waiting desperately for a proper model state as input here...
subroutine model_in_tl(this,&
  & ydgeometry,ydgmv,ydsurf,ydphy,ydecvar,ygfl,pgfl,pgmv,pgmvs,psd_vd,psd_vn,ldgp_done,ldupd_done,ydgom5)
  use yomdyn   , only : tdyn
  use yomphy   , only : tphy
  use yom_ygfl , only : type_gfld
  class(class_supergom), intent(inout) :: this
  type(geometry)       , intent(in)    :: ydgeometry
  type(tgmv)           , intent(inout) :: ydgmv
  type(tsurf)          , intent(inout) :: ydsurf
  type(tphy)           , intent(inout) :: ydphy
  type(tecvar)         , intent(in)    :: ydecvar
  type(type_gfld)      , intent(inout) :: ygfl
  real(kind=jprb)      , intent(inout) :: pgfl(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,ygfl%ndim, &
                                             & ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(inout) :: pgmv(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,ydgmv%ndimgmv, &
                                             & ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(inout) :: pgmvs(ydgeometry%yrdim%nproma,ydgmv%ndimgmvs,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(in)    :: psd_vd(ydgeometry%yrdim%nproma,ydsurf%ysd_vdd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  real(kind=jprb)      , intent(in)    :: psd_vn(ydgeometry%yrdim%nproma,ydsurf%ysd_vnd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  logical              , intent(in)    :: ldgp_done ! to handle the last timestep, when gp model does not run
  logical              , intent(in)    :: ldupd_done ! used by neutral winds (affects scatterometer only)
  type(class_supergom) , intent(in)    :: ydgom5 ! Trajectory supergom, actually only needed for compass for rotate_uv

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_in_tl%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call cobsalltl(ydgeometry,ygfl,ydphy,this%yrob,ydgmv,ydsurf,this%gom,ydgom5%gom,ydecvar,pgfl,pgmv,pgmvs,psd_vd, &
 & psd_vn,ldgp_done,ldupd_done)

  if (lhook) call dr_hook('model_in_tl%class_supergom',1,zhook_handle)
end subroutine model_in_tl

!------------------------------------------------------------------------
! AJGDB waiting desperately for a proper model state as input here...
subroutine model_in_ad(this,&
  & ydgeometry,ydgmv,ydsurf,ydecvar,ygfl,pgfl,pgmv,pgmvs,psd_vd,psd_vn,ydgom5)
  use yomdyn   , only : tdyn
  use yom_ygfl , only : type_gfld
  class(class_supergom), intent(inout)  :: this
  type(geometry)       , intent(in)     :: ydgeometry
  type(tgmv)           , intent(inout)  :: ydgmv
  type(tsurf)          , intent(inout)  :: ydsurf
  type(tecvar)         , intent(in)     :: ydecvar
  type(type_gfld)      , intent(inout)  :: ygfl
  real(kind=jprb)      , intent(inout)  :: pgfl(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,ygfl%ndim, &
                                              & ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(inout)  :: pgmv(ydgeometry%yrdim%nproma,ydgeometry%yrdimv%nflevg,ydgmv%ndimgmv, &
                                               & ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(inout)  :: pgmvs(ydgeometry%yrdim%nproma,ydgmv%ndimgmvs,ydgeometry%yrdim%ngpblks)
  real(kind=jprb)      , intent(inout)  :: psd_vd(ydgeometry%yrdim%nproma,ydsurf%ysd_vdd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  real(kind=jprb)      , intent(inout)  :: psd_vn(ydgeometry%yrdim%nproma,ydsurf%ysd_vnd%ndim,ydgeometry%yrdim%ngpblks)
!LLL
  type(class_supergom) , intent(in)     :: ydgom5 ! Trajectory supergom, actually only needed for compass for rotate_uv

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_in_ad%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call cobsallad(ydgeometry,ygfl,this%yroa,ydgmv,ydsurf,this%gom,ydgom5%gom,ydecvar,pgfl,pgmv,pgmvs,psd_vd,psd_vn)

  if (lhook) call dr_hook('model_in_ad%class_supergom',1,zhook_handle)
end subroutine model_in_ad

!------------------------------------------------------------------------
! Get model profiles at observation locations, for one observation set.
! There is no need to destroy ydgp in between calls in a loop, but it should
! be manually destroyed after use with GOM_PLUS_DESTROY
subroutine model_at_obs(this,ydephy,ydml_phy_mf,ydset,ydgp)
  use yoephy               , only : tephy
  use model_physics_mf_mod , only : model_physics_mf_type
  class(class_supergom)      , intent(in)    :: this
  type(tephy)                , intent(inout) :: ydephy
  type(model_physics_mf_type), intent(inout) :: ydml_phy_mf
  type(type_set_info)        , intent(in)    :: ydset
  type(type_gom_plus)        , intent(inout) :: ydgp ! inout to manage storage across loop iterations

  type(type_gom_plus) :: ygp_slant_full
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_at_obs%class_supergom',0,zhook_handle)

  if(associated(this%gom)) then

    if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
      & call abor1("GOM is invalid: maybe corrupted or a bad pointer")
    
    ! AJGDB this check on NSATEM is undesirable: slant path behaviour should be on a generic switch
    if(ydset%obstype == nsatem .and. gom_nhoriz(this%gom,ydset%mapomm(1)) > 1 .and. LECMWF) then
      
      ! Slant path version (temporary 2D -> 1D)
      call gom_plus_create(ydephy,ydml_phy_mf,ygp_slant_full,this%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &this%model_vert_details)
      call gom_plus_make_slant_path(ygp_slant_full, ydgp, ydset%zenith)
      call gom_plus_destroy(ygp_slant_full)

    else

      ! Normal version
      call gom_plus_create(ydephy,ydml_phy_mf,ydgp,this%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &this%model_vert_details)

    endif
  else
    ! For offline testing (e.g. no GOM setup done; no model running) with gom_plus from dump files
    call gom_plus_copy(ydgp,this%gom_plus_store(ydset%id)%gp)
  endif
  
  if (lhook) call dr_hook('model_at_obs%class_supergom',1,zhook_handle)
end subroutine model_at_obs

!------------------------------------------------------------------------
! Get model profiles at observation locations, TL version
subroutine model_at_obs_tl(this,ydephy,ydml_phy_mf,ydgom5,ydset,ydgp,ydgp5)
  use yoephy               , only : tephy
  use model_physics_mf_mod , only : model_physics_mf_type
  class(class_supergom)      , intent(in)    :: this
  type(tephy)                , intent(inout) :: ydephy
  type(model_physics_mf_type), intent(inout) :: ydml_phy_mf
  type(class_supergom)       , intent(in)    :: ydgom5
  type(type_set_info)        , intent(in)    :: ydset
  type(type_gom_plus)        , intent(inout) :: ydgp  ! inout to manage storage across loop iterations
  type(type_gom_plus)        , intent(inout) :: ydgp5 ! trajectory gom plus

  type(type_gom_plus) :: ygp5_slant_full, ygp_slant_full
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_at_obs_tl%class_supergom',0,zhook_handle)

  if(associated(this%gom)) then

    if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
      & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

    ! AJGDB this check on NSATEM is undesirable: slant path behaviour should be on a generic switch
    if(ydset%obstype == nsatem .and. gom_nhoriz(this%gom,ydset%mapomm(1)) > 1) then

      ! Slant path version (temporary 2D -> 1D)
      call gom_plus_create(ydephy,ydml_phy_mf,ygp5_slant_full,ydgom5%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                  ydgom5%model_vert_details)
      call gom_plus_create(ydephy,ydml_phy_mf,ygp_slant_full,this%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                  this%model_vert_details,ygp5_slant_full)
      call gom_plus_make_slant_path(ygp5_slant_full, ydgp5, ydset%zenith)
      call gom_plus_make_slant_path_tl(ygp_slant_full, ydgp, ygp5_slant_full, ydset%zenith)
      call gom_plus_destroy(ygp5_slant_full)
      call gom_plus_destroy(ygp_slant_full)

    else

      ! Normal version
      call gom_plus_create(ydephy,ydml_phy_mf,ydgp5,ydgom5%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                  ydgom5%model_vert_details)
      call gom_plus_create(ydephy,ydml_phy_mf,ydgp,this%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                  this%model_vert_details,ydgp5)

    endif

  else
    ! For offline testing (e.g. no GOM setup done; no model running) with gom_plus from dump files
    call gom_plus_copy(ydgp,this%gom_plus_store(ydset%id)%gp)
  endif

  if (lhook) call dr_hook('model_at_obs_tl%class_supergom',1,zhook_handle)
end subroutine model_at_obs_tl

!------------------------------------------------------------------------
! Adjoint version, called twice, first to allocate and initialise adjoint
! arrays to zero (LD_ALLOC=TRUE) and second to make adjoint input of
! gom_plus into gom
subroutine model_at_obs_ad(this,ydephy,ydml_phy_mf,ydgom5,ydset,ydgp,ydgp5,ld_alloc,ydgptl)
  use yoephy               , only : tephy
  use model_physics_mf_mod , only : model_physics_mf_type
  class(class_supergom)      , intent(inout) :: this
  type(tephy)                , intent(inout) :: ydephy
  type(model_physics_mf_type), intent(inout) :: ydml_phy_mf
  type(class_supergom)       , intent(in)    :: ydgom5
  type(type_set_info)        , intent(in)    :: ydset
  type(type_gom_plus)        , intent(inout) :: ydgp
  type(type_gom_plus)        , intent(inout) :: ydgp5  ! trajectory gom plus
  logical                    , intent(in)    :: ld_alloc
  type(type_gom_plus), optional, intent(in)  :: ydgptl

  type(type_gom_plus) :: ygp5_slant_full, ygp_slant_full
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_at_obs_ad%class_supergom',0,zhook_handle)

  if(associated(this%gom)) then

    if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
      & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

    if(ydset%obstype == nsatem .and. gom_nhoriz(this%gom,ydset%mapomm(1)) > 1) then

      ! Slant path version (temporary 2D -> 1D)

      ! AJGDB temporary ygp5_slant_full needs generated twice: once on "alloc=true" and again on "alloc=false". 
      ! Optimisation needed? Temporary could be stored in "this" supergom? Note thread safety issue
      call gom_plus_create(ydephy,ydml_phy_mf,ygp5_slant_full,ydgom5%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                  ydgom5%model_vert_details)

      if (ld_alloc) call gom_plus_make_slant_path(ygp5_slant_full, ydgp5, ydset%zenith)

      ! AJGDB temporary ygp_slant_full needs alloc'd twice: once on "alloc=true" and again on "alloc=false". 
      ! Optimisation needed? We shouldn't need to allocate just to get the dims needed to pass to make_slant_path_ad when ld_alloc=true
      call gom_plus_create_ad(ydephy,ydml_phy_mf%yrphy0,ydml_phy_mf%yrphy1,ygp_slant_full,this%gom,ydset%lnset, &
        &                     ydset%mapomm,ydset%obstype,ydgp5,this%model_vert_details,ld_alloc_only=.true.)

      call gom_plus_make_slant_path_ad(ygp_slant_full, ydgp, ygp5_slant_full, ydset%zenith, ld_alloc)

      if (.not.ld_alloc) call gom_plus_create_ad(ydephy,ydml_phy_mf%yrphy0,ydml_phy_mf%yrphy1,ygp_slant_full,this%gom, &
 &                       ydset%lnset,ydset%mapomm,ydset%obstype,ygp5_slant_full,this%model_vert_details,ld_alloc_only=.false.)

      call gom_plus_destroy(ygp_slant_full)
      call gom_plus_destroy(ygp5_slant_full)

    else

      ! Normal version
      if(ld_alloc) call gom_plus_create(ydephy,ydml_phy_mf,ydgp5,ydgom5%gom,ydset%lnset,ydset%mapomm,ydset%obstype,&
        &                               ydgom5%model_vert_details)
      call gom_plus_create_ad(ydephy,ydml_phy_mf%yrphy0,ydml_phy_mf%yrphy1,ydgp,this%gom,ydset%lnset,ydset%mapomm, &
 &                            ydset%obstype,ydgp5,this%model_vert_details,ld_alloc_only=ld_alloc)

    endif

  else

    ! For offline testing in hop_driver we just provide a GOM plus for filling and 
    ! ignore the second call that would attempt to fill the adjoint GOM arrays.
    if(ld_alloc) then
      ! Easiest way to set up a gom_plus is to copy a TL version:
      call gom_plus_copy(ydgp, ydgptl) 
      call gom_plus_zero(ydgp)
    endif

  endif

  if (lhook) call dr_hook('model_at_obs_ad%class_supergom',1,zhook_handle)
end subroutine model_at_obs_ad

!------------------------------------------------------------------------
! Get an empty gom_plus container. Used only by bgobs.F90
subroutine model_at_obs_empty(this,ydgp5,kdlen,kposm,kobtype)
  class(class_supergom), intent(in)    :: this
  type(type_gom_plus)  , intent(inout) :: ydgp5
  integer(kind=jpim)   , intent(in)    :: kdlen
  integer(kind=jpim)   , intent(in)    :: kposm(kdlen)
  integer(kind=jpim)   , intent(in)    :: kobtype

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('model_at_obs_empty%class_supergom',0,zhook_handle)
 
  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
   & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call gom_plus_dim_alloc(ydgp5,this%gom,kdlen,kposm,kobtype)

  call alloc_copy_vertical_geom( ydgp5%vgeom, this%model_vert_details%yrvab,  this%model_vert_details%yrveta,&
                               & this%model_vert_details%yrvfe)
  
  if (lhook) call dr_hook('model_at_obs_empty%class_supergom',1,zhook_handle)
end subroutine model_at_obs_empty

!------------------------------------------------------------------------
! Set GOM arrays to zero - used in adjoint processing
subroutine set_zero(this)
  class(class_supergom), intent(inout) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('set_zero%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call gom_set_all(this%gom, 0.0_jprb)

  if (lhook) call dr_hook('set_zero%class_supergom',1,zhook_handle)
end subroutine set_zero
!------------------------------------------------------------------------
! Set GOM arrays to random number - used in test of adjoint 
subroutine set_random(this)
  class(class_supergom), intent(inout) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('set_random%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call gom_set_random(this%gom)

  if (lhook) call dr_hook('set_random%class_supergom',1,zhook_handle)
end subroutine set_random

!------------------------------------------------------------------------
! Dot product of GOM pool (observation-side) arrays - used e.g. in adjoint test
function dotprod(this,ydsupergom2)
  class(class_supergom), intent(in) :: this
  class(class_supergom), intent(in) :: ydsupergom2
  real(kind=jprb) :: dotprod

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('dotprod%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) & 
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  call gom_dotprod(this%gom, ydsupergom2%gom, dotprod)

  if (lhook) call dr_hook('dotprod%class_supergom',1,zhook_handle)
end function dotprod

!------------------------------------------------------------------------
! Get one GOM variable, bypassing gom_plus. Function returns true if successful.
! AJGDB highly deprecated: all obs lloops should now use a set/gom_plus approach
! to access GOM data, but that means rewrite of CANARI/CADAVR/CANCER by Meteo-France
function single_model_profile_1d(this, kposm, kvar, pvar) result(llgot)
  class(class_supergom), intent(in)    :: this
  integer(kind=jpim),    intent(in)    :: kposm ! GOM observation number (MAPOMM)
  integer(kind=jpim),    intent(in)    :: kvar  ! GOM variable ID number (GID)
  real(kind=jprb)   ,    intent(inout) :: pvar(:)
  logical :: llgot

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('single_model_profile_1d%class_supergom',0,zhook_handle)

  if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
    & call abor1("GOM is invalid: maybe corrupted or a bad pointer")

  llgot = gom_get(this%gom, kposm, kvar, pvar(:), ld_no_multipoint=.true.)

  if (lhook) call dr_hook('single_model_profile_1d%class_supergom',1,zhook_handle)
end function single_model_profile_1d

!------------------------------------------------------------------------
! Manage the nasty store of model-geometry details
subroutine grab_model_vert_details(this,ydgeometry)
  class(class_supergom), intent(inout) :: this
  type(geometry)       , intent(in),  target :: ydgeometry

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('grab_model_vert_details%class_supergom',0,zhook_handle)

  allocate(this%model_vert_details)
  !! allocate the individual vertical arrays in tvab, tvfe, tveta, and copy their values from ydgeometry
  call alloc_copy_vertical_geom( this%model_vert_details, ydgeometry%yrvab,  ydgeometry%yrveta, ydgeometry%yrvfe)

  if (lhook) call dr_hook('grab_model_vert_details%class_supergom',1,zhook_handle)
end subroutine grab_model_vert_details

!------------------------------------------------------------------------
! Manage the nasty store of model-model details
subroutine set_model_obj_ptr(this,ydmodel)
  class(class_supergom), intent(inout) :: this
  type(model)          , intent(in),  target :: ydmodel

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('set_model_obj_ptr%class_supergom',0,zhook_handle)
  
  this%model_obj_ptr => ydmodel

  if (lhook) call dr_hook('set_model_obj_ptr%class_supergom',1,zhook_handle)
end subroutine set_model_obj_ptr

!------------------------------------------------------------------------
! Manage the equally nasty retrieve of model-model details
subroutine get_model_obj_ptr(this,ydmodel_ptr)
  class(class_supergom), intent(in)    :: this
  type(model), pointer , intent(inout) :: ydmodel_ptr

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('get_model_obj_ptr%class_supergom',0,zhook_handle)
  
  if (associated(this%model_obj_ptr)) then
    ydmodel_ptr => this%model_obj_ptr
  else
    call abor1("get_model_obj_ptr@class_supergom : pointer in supergom argument is not associated !")
  endif

  if (lhook) call dr_hook('get_model_obj_ptr%class_supergom',1,zhook_handle)
end subroutine get_model_obj_ptr

!------------------------------------------------------------------------
! Print GOM norms for diagnostics and logfiles
subroutine print_rms(this)
  class(class_supergom), intent(in) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('print_rms%class_supergom',0,zhook_handle)

  if(associated(this%gom)) then
    if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
     & call abor1("GOM is invalid: maybe corrupted or a bad pointer")
    call gom_print_rms(this%gom)
  else
    write(nulout,*) '-------------------------------------------------------'
    write(nulout,*) ' GOM has not been initialised - no norm available      '
    write(nulout,*) '-------------------------------------------------------'
  endif

  if (lhook) call dr_hook('print_rms%class_supergom',1,zhook_handle)
end subroutine print_rms

!------------------------------------------------------------------------
! Dump GOM data to file to enable offline use of GOMs (currently,
! this is achieved by dumping all the gom_plus records from all sets.)
subroutine offline_dump(this,ydephy,ydml_phy_mf,ydobset,cdtag,ydgom5)
  use yoephy               , only : tephy
  use model_physics_mf_mod , only : model_physics_mf_type
  class(class_supergom)         , intent(in)    :: this
  class(tephy)                  , intent(inout) :: ydephy
  class(model_physics_mf_type)  , intent(inout) :: ydml_phy_mf
  type(class_obsop_sets)        , intent(in)    :: ydobset
  character(len=*)              , intent(in)    :: cdtag ! to distinguish e.g. TL and traj dumps
  class(class_supergom), optional, intent(in) :: ydgom5

  type(type_gom_plus) :: ygp, ygp5
  type(type_set_info) :: yset
  integer(kind=jpim)  :: jset, iu
  integer(kind=jpib)  :: ipos_index, ipos_set(ydobset%number_of_sets())
  character(len=ndump_filename_len) :: clfilename

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('offline_dump%class_supergom',0,zhook_handle)

  write(clfilename,'("gom_plus_dump_",A,"_pe_",i4.4)') cdtag, myproc
  open(newunit=iu,file=trim(clfilename),status='replace',action='write',&
    & form='unformatted',access='stream')

  write(iu) ydobset%number_of_sets()

  ! Create an empty index
  inquire(iu, pos=ipos_index)
  ipos_set = -1_JPIM
  write(iu) ipos_set

  ! Write sets one-by-one
  do jset=1,ydobset%number_of_sets()
    yset=ydobset%inform(jset)
    inquire(iu, pos=ipos_set(jset))
    write(iu) jset ! Acts as a kind of record header / cross-check
    if(present(ydgom5)) then
      ! TL
      call this%model_at_obs_tl(ydephy,ydml_phy_mf,ydgom5,yset,ygp,ygp5)
    else
      ! Direct
      call this%model_at_obs(ydephy,ydml_phy_mf,yset,ygp)
    endif
    call gom_plus_dump(ygp,iu)
  enddo

  ! Go back and fill the index with the starting point of each set record
  ! AJGDB Under Cray, this is the only working method I have found so far.
  ! I would like to be able to use "write(iu, pos=ipos_index)"
  close(iu)
  open(newunit=iu,file=clfilename,status='old',action='write',&
    & form='unformatted',access='stream')
  write(iu) ydobset%number_of_sets()
  write(iu) ipos_set

  close(iu)

  call gom_plus_destroy(ygp)
  call gom_plus_destroy(ygp5)

  if (lhook) call dr_hook('offline_dump%class_supergom',1,zhook_handle)
end subroutine offline_dump

!------------------------------------------------------------------------
! Callable destructor for use in OOPS
subroutine supergom_destroy(this)
  class(class_supergom), intent(inout) :: this

  integer(kind=jpim) :: i
  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('supergom_destroy%class_supergom',0,zhook_handle)

  if(associated(this%gom)) then
    if(any(this%gom_checksum /= gom_self_checksum(this%gom))) &
      & call abor1("GOM is invalid: maybe corrupted or a bad pointer")
    call gom_destroy(this%gom)
    deallocate(this%gom)
  endif
  call deallo_sl_struct(this%yrob)
  call deallo_sl_struct(this%yroa)
  if (associated(this%model_vert_details) ) call dealloc_vertical_geom(this%model_vert_details)
  if (associated(this%model_vert_details) ) deallocate(this%model_vert_details)
  nullify(this%model_vert_details)

  if(associated(this%gom_plus_store)) then 
    do i=1,size(this%gom_plus_store)
      call gom_plus_destroy(this%gom_plus_store(i)%gp)
    enddo
    deallocate(this%gom_plus_store)
  endif

  if (lhook) call dr_hook('supergom_destroy%class_supergom',1,zhook_handle)
end subroutine supergom_destroy

!------------------------------------------------------------------------
! Automatic destructor where scope of the supergom is within Fortran and 
! can be automatically deallocated using the "finalize" mechanism
subroutine supergom_final(this)
  type(class_supergom), intent(inout) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('supergom_final%class_supergom',0,zhook_handle)

  call supergom_destroy(this)

  if (lhook) call dr_hook('supergom_final%class_supergom',1,zhook_handle)
end subroutine supergom_final

end module supergom_class
