module gom4oops_mod

use parkind1     , only : jpim, jprb
use yomhook      , only : lhook, dr_hook
use yomlun       , only : nulout 
use geometry_mod , only : geometry, geometry_set, geometry_unset
use surface_fields_mix , only : tsurf
use gom_mod
use fields_mod

implicit none
! ------------------------------------------------------------------
public type_gom4oops, setup_gom4oops, gom4oops_copy

type type_gom4oops

  type(geometry), pointer :: geom
  logical :: llinear, lneed_setup
  type(tsurf), pointer :: ydsurf
  type(type_gom) :: gom

end type type_gom4oops

contains
! ------------------------------------------------------------------
subroutine setup_gom4oops(fld, gom)
type(fields),target,    intent(inout) :: fld
type(type_gom4oops),  intent(inout) :: gom

real(kind=jprb) :: zhook_handle

#include "sugoms.intfb.h"

if (lhook) call dr_hook('setup_gom4oops',0,zhook_handle)

if (gom%lneed_setup) then
  gom%geom=>fld%geom
  gom%ydsurf=>fld%yrsurf
  call geometry_set(gom%geom)
  call sugoms(gom%geom, fld%yrsurf, gom%gom, gom%llinear)
  call geometry_unset(gom%geom)
  gom%lneed_setup=.false.
endif

if (lhook) call dr_hook('setup_gom4oops',1,zhook_handle)
end subroutine setup_gom4oops


! ------------------------------------------------------------------
subroutine gom4oops_copy(gin, gout)
type(type_gom4oops),  intent(in)    :: gin
type(type_gom4oops),  intent(inout) :: gout

real(kind=jprb) :: zhook_handle

#include "sugoms.intfb.h"

if (lhook) call dr_hook('gom4oops_copy',0,zhook_handle)

if (gout%lneed_setup) then
  gout%geom=>gin%geom
  gout%ydsurf=>gin%ydsurf
  call geometry_set(gout%geom)
  call sugoms(gout%geom, gout%ydsurf, gout%gom, gout%llinear)
  call geometry_unset(gout%geom)
  gout%lneed_setup=.false.
endif
call gom_copy(gin%gom,gout%gom)

if (lhook) call dr_hook('gom4oops_copy',1,zhook_handle)
end subroutine gom4oops_copy
! ------------------------------------------------------------------

end module gom4oops_mod
