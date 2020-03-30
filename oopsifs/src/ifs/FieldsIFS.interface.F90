module fields_interface_mod

use fields_base_mod
use fields_mod
use fields_list_mod

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------


! ------------------------------------------------------------------------------
!> Interfaces to be called from C++ for Fortran handling of model fields
! ------------------------------------------------------------------------------

subroutine ifs_field_create_c(c_self,c_geom,c_vars, c_model) bind(c,name='ifs_field_create_f90')
use iso_c_binding
use geometry_mod
use geometry_interface_mod
use vars_list_mod, only : get_vars
use variables_mod
use type_model   , only : model
use model_list_mod
use yomlun       , only : nulout
use fckit_log_module, only : log
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_geom !< Geometry
integer(kind=c_int), intent(in)    :: c_vars !< List of variables
integer(kind=c_int), intent(in)    :: c_model !< Model

type(fields) :: template
type(fields_base) :: base_template
type(geometry)  , pointer :: geom
class(variables), pointer :: vars
class(model)    , pointer :: model_obj
class(*),pointer :: this=>null()
!!
character(len=200) :: record

!!

vars=>get_vars(c_vars)
if(associated(vars%fieldids)) then
  call fields_list%add(c_self,base_template)
else
  call fields_list%add(c_self,template)
endif
  
call fields_list%get(c_self, this)

geom=>get_geometry(c_geom)

!! increment constructor can pass in -999 if it does not have a model
if (c_model .ne. -999) then
   model_obj=>get_model(c_model)
   call log%info("          ")
   write(record,*) 'ifs_field_create checking model after getting from list -- rtdt : ',c_model,model_obj%yrml_gconf%yrrip%rtdt
   call log%info(trim(record))
   write(record,*) 'ifs_field_create checking model after getting from list -- yrdyn%sidelp : ',model_obj%yrml_dyn%yrdyn%sidelp(1:3)
   call log%info(trim(record))
   call log%info("          ")
   call log%info(trim(record))
else
   select type(this)
   type is (fields)
      call abor1('ifs_field_create_c : trying to construct a field(state) without passing in a model' )
   end select
endif 

select type(self => this)
type is (fields_base)
  call self%fields_create(geom, vars)
  write(nulout,*) 'ifs_field_create_c base ',c_self,c_model
type is (fields)
  call fields_create(self, geom, model_obj, vars)
  write(nulout,*) 'ifs_field_create_c state ',c_self,c_model
   call log%info("          ")
   write(record,*) 'ifs_field_create checking model after fields_create -- rtdt : ',c_model,model_obj%yrml_gconf%yrrip%rtdt
   call log%info(trim(record))
   write(record,*) 'ifs_field_create checking model after fields_create -- yrdyn%sidelp : ',model_obj%yrml_dyn%yrdyn%sidelp(1:3)
   call log%info(trim(record))
class default
  call abor1(' ifs_field_create_c: unexpected type ')
end select

end subroutine ifs_field_create_c

! ------------------------------------------------------------------------------

subroutine ifs_field_set_model_c(c_self,c_model) bind(c,name='ifs_field_set_model_f90')
use iso_c_binding
use yomlun    , only : nulout
use type_model, only : model
use model_list_mod
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)   :: c_model !< this is an integer reference to a model in the model_linked_list

type(fields) :: template
type(fields_base) :: base_template
class(model),  pointer :: model_ptr
class(*),pointer :: this=>null()

call fields_list%get(c_self,this)
model_ptr=>get_model(c_model)

select type(self => this)
type is (fields_base)
  write(nulout,*) 'ifs_field_set_model_c calling fields_set_model base ',c_self,c_model
  call  self%fields_set_model(model_ptr)
type is (fields)
  write(nulout,*) 'ifs_field_set_model_c calling fields_set_model state',c_self,c_model
  call fields_set_model(self, model_ptr)
class default
  call abor1(' ifs_field_set_model_c: unexpected type ')
end select


end subroutine ifs_field_set_model_c
! ------------------------------------------------------------------------------

subroutine ifs_field_delete_c(c_self) bind(c,name='ifs_field_delete_f90')
use iso_c_binding
use fields_mod
use yomlun   , only : nulout
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(*),pointer :: this=>null()

call fields_list%get(c_self, this)
select type(self => this)
type is (fields_base)
  call self%fields_delete()
  write(nulout,*) 'ifs_field_delete_c base ',c_self
type is (fields)
  call fields_delete(self)
  write(nulout,*) 'ifs_field_delete_c state ',c_self
class default
  call abor1(' ifs_field_delete_c: unexpected type ')
end select
call fields_list%remove(c_self)

end subroutine ifs_field_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_field_zero_c(c_self) bind(c,name='ifs_field_zero_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
class(*),pointer :: this=>null()

call fields_list%get(c_self, this)
select type(self => this)
type is (fields_base)
  call self%fields_zeros()
type is (fields)
  call fields_zeros(self)
class default
  call abor1(' ifs_field_zero_c: unexpected type ')
end select

end subroutine ifs_field_zero_c

! ------------------------------------------------------------------------------
! ------------------------------------------------------------------------------

subroutine ifs_field_random_c(c_self) bind(c,name='ifs_field_random_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
class(*),pointer :: this=>null()

call fields_list%get(c_self, this)
select type(self => this)
class is (fields_base)
  call self%fields_random()
class default
  call abor1(' ifs_field_random_c: unexpected type ')
end select

end subroutine ifs_field_random_c

! ------------------------------------------------------------------------------

subroutine ifs_field_copy_c(c_self,c_rhs) bind(c,name='ifs_field_copy_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs
class(*),pointer :: this=>null()
class(*),pointer :: this_rhs=>null()

call fields_list%get(c_self,this)
call fields_list%get(c_rhs ,this_rhs)

select type(rhs => this_rhs)
type is (fields_base)
  select type(self => this)
  type is (fields_base)
    call self%fields_copy(rhs)
  class default
    call abor1(' ifs_field_copy_c: unexpected type 1')
  end select
type is (fields)
  select type(self => this)
  type is (fields)
    call FIELDS_GPNORM(rhs,"field:copy rhs")
    call fields_copy(self, rhs)
    call FIELDS_GPNORM(self,"field:copy self")
  class default
    call abor1(' ifs_field_copy_c: unexpected type 2')
  end select
class default
  call abor1(' ifs_field_copy_c: unexpected type 3')
end select

end subroutine ifs_field_copy_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_add_c(c_self,c_rhs) bind(c,name='ifs_field_self_add_f90')
use parkind1, only: jpim
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs
class(*),pointer :: this=>null()
class(*),pointer :: this_rhs=>null()
integer(kind=jpim),save :: invocation=0
character(len=32) :: clfname

call fields_list%get(c_self,this)
call fields_list%get(c_rhs ,this_rhs)

select type(self => this)
type is (fields_base)
  select type(rhs => this_rhs)
  type is (fields_base)
!!$    write(clfname,'(a,i2.2)') 'oops_incr_before_add_',invocation
!!$    call self%fields_write(cdfname=trim(clfname), kfids=rhs%vars%fieldids)
!!$    write(clfname,'(a,i2.2)') 'oops_add_rhs_',invocation
!!$    call rhs%fields_write(cdfname=trim(clfname))
    call self%fields_add(rhs)
!!$    write(clfname,'(a,i2.2)') 'oops_incr_after_add_',invocation
!!$    call self%fields_write(cdfname=trim(clfname), kfids=rhs%vars%fieldids)
!!$    invocation=invocation+1
  class default
    call abor1(' ifs_field_self_add_c: unexpected type 1')
  end select
type is (fields)
  select type(rhs => this_rhs)
  type is (fields)
    call fields_add(self,rhs)
  class default
    call abor1('ifs_field_self_add_c : unexpected type 2')
  end select
class default
  call abor1(' ifs_field_self_add_c : unexpected type 3')
end select

end subroutine ifs_field_self_add_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_sub_c(c_self,c_rhs) bind(c,name='ifs_field_self_sub_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(*),pointer :: this=>null()
class(*),pointer :: this_rhs=>null()
call fields_list%get(c_self,this)
call fields_list%get(c_rhs ,this_rhs)

select type(self => this)
type is (fields_base)
  select type(rhs => this_rhs)
  type is (fields_base)
    call self%fields_sub(rhs)
  class default
    call abor1(' ifs_field_self_sub_c: unexpected type 1')
  end select
type is (fields)
  select type(rhs => this_rhs)
  type is (fields)
    call fields_sub(self,rhs)
  class default
    call abor1('ifs_field_self_sub_c : unexpected type 2')
  end select
class default
  call abor1(' ifs_field_self_sub_c : unexpected type 3')
end select

end subroutine ifs_field_self_sub_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_mul_c(c_self,c_zz) bind(c,name='ifs_field_self_mul_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz
class(*),pointer :: this=>null()
real(kind=jprb) :: zz

call fields_list%get(c_self,this)
zz = c_zz

select type(self => this)
type is (fields_base)
  call self%fields_mul(zz)
type is (fields)
  call fields_mul(self,zz)
class default
  call abor1(' ifs_field_self_mul_c : unexpected type ')
end select

end subroutine ifs_field_self_mul_c

! ------------------------------------------------------------------------------

subroutine ifs_field_axpy_c(c_self,c_zz,c_rhs) bind(c,name='ifs_field_axpy_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz
integer(kind=c_int), intent(in) :: c_rhs

class(*),pointer :: this=>null()
class(*),pointer :: this_rhs=>null()
real(kind=jprb) :: zz

call fields_list%get(c_self,this)
call fields_list%get(c_rhs ,this_rhs)
zz = c_zz

select type(self => this)
type is (fields_base)
  select type(rhs => this_rhs)
  class is (fields_base)
    call self%fields_axpy(zz,rhs)
  class default
    call abor1('ifs_field_axpy_c : unexpected type 1')
  end select
type is (fields)
  select type(rhs => this_rhs)
  type is (fields)
    call fields_axpy(self,zz,rhs)
  type is (fields_base)
    call self%fields_axpy(zz,rhs)
  class default
    call abor1('ifs_field_axpy_c : unexpected type 2')
  end select
class default
  call abor1(' ifs_field_axpy_c : unexpected type 3')
end select

end subroutine ifs_field_axpy_c

! ------------------------------------------------------------------------------

subroutine ifs_field_dot_prod_c(c_fld1,c_fld2,c_prod) bind(c,name='ifs_field_dot_prod_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
use yomlun   , only : nulout
implicit none
integer(kind=c_int), intent(in) :: c_fld1
integer(kind=c_int), intent(in) :: c_fld2
real(c_double), intent(out) :: c_prod
real(kind=jprb) :: zz
class(*),pointer :: this_fld1=>null()
class(*),pointer :: this_fld2=>null()

call fields_list%get(c_fld1,this_fld1)
call fields_list%get(c_fld2,this_fld2)
select type(fld1 => this_fld1)
type is (fields_base)
  select type(fld2 => this_fld2)
  type is (fields_base)
!    call FIELDS_GPNORM(fld1,"field:dot_prod fld1")
!    call FIELDS_GPNORM(fld2,"field:dot_prod fld2")
    if(c_fld1 == c_fld2) then
      call fld1%fields_l2_norm(zz)
    else
      call fld1%fields_dot_prod(fld2,zz)
    endif
  class default
    call abor1('ifs_field_dot_prod_c : unexpected type 1')
  end select
type is (fields)
  select type(fld2 => this_fld2)
  type is (fields)
    call FIELDS_GPNORM(fld1,"field:dot_prod fld1")
    call FIELDS_GPNORM(fld2,"field:dot_prod fld2")
    
    call fields_dot_prod(fld1,fld2,zz)
  class default
    call abor1('ifs_field_dot_prod_c : unexpected type 2')
  end select
class default
  call abor1(' ifs_field_dot_prod_c : unexpected type 3')
end select

write(nulout,*)'field:dot_prod zz=',zz
c_prod = zz
    
end subroutine ifs_field_dot_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_field_schur_prod_c(c_fld1,c_fld2) bind(c,name='ifs_field_schur_prod_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_fld1
integer(kind=c_int), intent(in) :: c_fld2
class(*),pointer :: this_fld1=>null()
class(*),pointer :: this_fld2=>null()


call fields_list%get(c_fld1,this_fld1)
call fields_list%get(c_fld2,this_fld2)

select type(fld1 => this_fld1)
type is (fields_base)
  select type(fld2 => this_fld2)
  type is (fields_base)
    call fld1%fields_schur_prod(fld2)
  class default
    call abor1('ifs_field_schur_prod_c : unexpected type 1')
  end select
type is (fields)
  select type(fld2 => this_fld2)
  type is (fields)
    call fields_schur_prod(fld1,fld2)
  class default
    call abor1('ifs_field_schur_prod_c : unexpected type 2')
  end select
class default
  call abor1(' ifs_field_schur_prod_c : unexpected type 3')
end select

end subroutine ifs_field_schur_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_field_add_incr_c(c_self,c_rhs) bind(c,name='ifs_field_add_incr_f90')
use parkind1, only: jpim
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs
integer(kind=jpim),save :: invocation=0
character(len=32) :: clfname
class(*),pointer :: this=>null()
class(*),pointer :: this_rhs=>null()
TYPE(FIELDS) :: rhs_tmp

call fields_list%get(c_self,this)
call fields_list%get(c_rhs ,this_rhs)

select type(self => this)
class is (fields_base)
  select type(rhs => this_rhs)
  class is (fields_base)
    call self%fields_add_incr(rhs)
    invocation=invocation+1
  class default
    call abor1(' ifs_field_add_incr_c: unexpected type rhs')
  end select
class default
  call abor1(' ifs_field_add_incr_c: unexpected type self')
end select

end subroutine ifs_field_add_incr_c

! ------------------------------------------------------------------------------

subroutine ifs_field_diff_incr_c(c_lhs,c_x1,c_x2) bind(c,name='ifs_field_diff_incr_f90')
use iso_c_binding
use fields_mod
implicit none
integer(kind=c_int), intent(in) :: c_lhs
integer(kind=c_int), intent(in) :: c_x1
integer(kind=c_int), intent(in) :: c_x2
class(*),pointer :: this_lhs=>null()
class(*),pointer :: this_x1=>null()
class(*),pointer :: this_x2=>null()

call fields_list%get(c_lhs,this_lhs)
call fields_list%get(c_x1 ,this_x1)
call fields_list%get(c_x2 ,this_x2)

select type(lhs => this_lhs)
class is (fields_base)
  select type(x1 => this_x1)
  class is (fields_base)
    select type(x2 => this_x2)
    class is (fields_base)
      call lhs%fields_diff_incr(x1,x2)
    class default
      call abor1(' ifs_field_diff_incr_c: unexpected type 1')
    end select
  class default
    call abor1(' ifs_field_diff_incr_c: unexpected type 2')
  end select
class default
  call abor1(' ifs_field_diff_incr_c: unexpected type 3')
end select

end subroutine ifs_field_diff_incr_c

! ------------------------------------------------------------------------------

subroutine ifs_field_change_resol_c(c_fld,c_rhs) bind(c,name='ifs_field_change_resol_f90')
use iso_c_binding
use fields_mod
use fields_fp_mod, only: fields_fp_chge_resol
use yomct0, only: lecmwf
implicit none
integer(kind=c_int), intent(in) :: c_fld
integer(kind=c_int), intent(in) :: c_rhs
class(*),pointer :: this_fld=>null()
class(*),pointer :: this_rhs=>null()

call fields_list%get(c_fld,this_fld)
call fields_list%get(c_rhs,this_rhs)

select type(fld => this_fld)
type is (fields)
  select type(rhs => this_rhs)
  type is (fields)
    if (lecmwf) then
      call fields_change_resol(fld,rhs)
    else
      call fields_fp_chge_resol(fld,rhs)
    endif
  class default
    call abor1(' ifs_field_change_resol_c: unexpected type 1')
  end select
type is (fields_base)
  select type(rhs => this_rhs)
  type is (fields_base)
    call fld%fields_copy(rhs)
  class default
    call abor1(' ifs_field_change_resol_c: unexpected type 2')
  end select
class default
  call abor1(' ifs_field_change_resol_c: unexpected type 3')
end select

end subroutine ifs_field_change_resol_c

! ------------------------------------------------------------------------------

subroutine ifs_field_read_file_c(c_fld,c_conf,c_dt,cstep) bind(c,name='ifs_field_read_file_f90')
use iso_c_binding
use parkind1, only : jpim
use fields_mod
use fields_base_mod
use fields_io_mod
use datetime_mod
use datetime_tmp_mod
use fckit_configuration_module

implicit none
integer(kind=c_int),     intent(in)    :: c_fld  !< Fields
type(c_ptr),             intent(in)    :: c_conf !< Configuration
! The DateTime pointer is intent(in) but the DateTime value can change...
type(c_ptr),             intent(in)    :: c_dt   !< DateTime
integer(kind=c_int64_t), intent(inout) :: cstep  !< Forecast step

type(datetime) :: fdate
type(datetime_tmp) :: dtime
class(*),pointer :: this_fld=>null()
logical :: lexp
integer(kind=jpim) :: ifile, istep
character(len=:),allocatable :: sexp
character(len=21) :: cldate
type(fckit_configuration) :: yconfig
character(len=:),allocatable :: filename

yconfig = fckit_configuration(c_conf)
call fields_list%get(c_fld,this_fld)

if(.not.yconfig%get("ifile",ifile)) call abor1('ifs_field_read_file_c : ifile missing')
if(.not.yconfig%get("expver",sexp)) call abor1('ifs_field_read_file_c : experiment name missing')

!call c_f_datetime(c_dt, fdate)
!call datetime_to_ifs(fdate, dtime%ndate, dtime%nsecs)
dtime%ndate = 0
dtime%nsecs = 0
cstep = 0

select type(fld => this_fld)
type is (fields)
  call read_fields(fld, ifile, dtime, istep, sexp)
  call c_f_datetime(c_dt, fdate)
  call datetime_from_ifs(fdate, dtime%ndate, dtime%nsecs)
  cstep = istep

type is (fields_base)
  if(.not.yconfig%get("filename",filename)) call abor1('ifs_field_read_file_c : filename name missing')
  call read_base_fields(fld, ifile, filename)
  if ( yconfig%has("check_last_file") ) then
    call read_base_fields(fld, ifile,"check_last_file")
  endif

class default
  call abor1(' ifs_field_read_file_c: unexpected type ')
end select



end subroutine ifs_field_read_file_c

! ------------------------------------------------------------------------------

subroutine ifs_field_write_file_c(c_fld,c_conf,c_dt,cstep,anoffset) bind(c,name='ifs_field_write_file_f90')
use iso_c_binding
use parkind1, only : jpim
use fields_mod
use fields_io_mod
use datetime_mod
use datetime_tmp_mod
use fckit_log_module, only : log
use fckit_configuration_module

implicit none
integer(kind=c_int), intent(in) :: c_fld  !< Fields
type(c_ptr), intent(in) :: c_conf !< Configuration
type(c_ptr), intent(in) :: c_dt   !< DateTime
integer(kind=c_int64_t), intent(in) :: cstep  !< Forecast step
integer(kind=c_int64_t), intent(in) :: anoffset  !< Forecast step

class(*),pointer :: this_fld=>null()
type(datetime) :: fdate
type(datetime_tmp) :: dtime
integer(kind=jpim) :: istep
integer(kind=jpim) :: i_anoffset
character(len=21) :: cldate
character(len=:),allocatable :: clnamelist
integer(kind=jpim),save :: invocation=0
character(len=32) :: clfname
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)
call log%info("Enter ifs_field_write_file_c")
call fields_list%get(c_fld,this_fld)
call c_f_datetime(c_dt, fdate)
call datetime_to_ifs(fdate, dtime%ndate, dtime%nsecs)

select type(fld => this_fld)
type is (fields)
  istep = cstep
  i_anoffset = anoffset
  if (yconfig%get("namel_pp",clnamelist)) then
    call write_fields_fp(fld, dtime, istep,clnamelist,i_anoffset)
  else if (yconfig%get( "namelist" , clnamelist )) then
    call write_fields(fld, dtime, istep, clnamelist)
  else if (yconfig%get( "surfex" , clnamelist )) then
    call write_fields_sfx(fld, dtime, istep)
  else
    call abor1('ifs_field_write_file_c : namel_pp/namelist missing in config')
  endif
type is (fields_base)
  write(clfname,'(a,i2.2)') 'OOPS_increment_',invocation
  call fld%fields_write(cdfname=trim(clfname))
  invocation=invocation+1
class default
  call abor1(' ifs_field_write_file_c: unexpected type ')
end select

end subroutine ifs_field_write_file_c

! ------------------------------------------------------------------------------

subroutine ifs_field_gpnorm_c(c_fld,cglen,cgrep) bind(c,name='ifs_field_gpnorm_f90')
use iso_c_binding
use parkind1, only: jprb
use fields_mod
use fckit_C_interop_module
implicit none
integer(kind=c_int), intent(in) :: c_fld
integer(kind=c_int), intent(in) :: cglen
character(kind=c_char, len=1), intent(in) :: cgrep(cglen)
class(*),pointer :: this_fld=>null()
character(len=:),allocatable :: clgrep
real(kind=jprb) :: ZZ

!call c_f_string(cgrep,clgrep)
clgrep=c_str_to_string(cgrep)
call fields_list%get(c_fld,this_fld)

select type(fld => this_fld)
type is (fields_base)
!  write(0,*) 'WARNING:gpnorm not implemented for fields_base'
  call fld%FIELDS_NORM(trim(clgrep),zz)
type is (fields)
  call fields_gpnorm(fld,trim(clgrep))
class default
  call abor1(' ifs_field_gpnorm_c: unexpected type ')
end select

end subroutine ifs_field_gpnorm_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_c(c_fld,c_locs,c_gom) bind(c,name='ifs_field_interp_f90')
use iso_c_binding
use fields_mod
use fields_interp_mod
use locations_mod
use supergom_class
use locs_list_mod,only: get_locs
use gom_list_mod, only : get_gom
use yomlun   , only : nulout
implicit none
integer(kind=c_int), intent(in) :: c_fld
integer(kind=c_int), intent(in) :: c_locs
integer(kind=c_int), intent(in) :: c_gom
class(*),pointer :: this_fld=>null()
class(locations), pointer :: locs
class(class_supergom), pointer :: gom

call fields_list%get(c_fld,this_fld)
locs=>get_locs(c_locs)
gom=>get_gom(c_gom)

select type(fld => this_fld)
type is (fields_base)
  call abor1('ifs_field_interp_c: unexpected fields_base')
type is (fields)
  call FIELDS_GPNORM(fld,"field:interp in")
  call fields_interp(fld, locs, gom)
class default
  call abor1('ifs_field_interp_c: unexpected type')
end select

!write(nulout,*)'field:interp gom out'
!call gom%print_rms()

end subroutine ifs_field_interp_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_tl_c(c_fld,c_locs,c_gom,c_gom5) bind(c,name='ifs_field_interp_tl_f90')
use iso_c_binding
use fields_mod
use fields_interp_mod
use locations_mod
use supergom_class
use locs_list_mod,only : get_locs
use gom_list_mod, only : get_gom
use yomlun   , only : nulout
implicit none
integer(kind=c_int), intent(in) :: c_fld
integer(kind=c_int), intent(in) :: c_locs
integer(kind=c_int), intent(in) :: c_gom
integer(kind=c_int), intent(in) :: c_gom5
class(locations), pointer :: locs
class(class_supergom), pointer :: gom
class(class_supergom), pointer :: gom5
class(*),pointer :: this_fld=>null()
class(fields), pointer :: fld_tmp

call fields_list%get(c_fld,this_fld)
locs=>get_locs(c_locs)
gom=>get_gom(c_gom)
gom5=>get_gom(c_gom5)


select type(fld => this_fld)
type is (fields_base)
  ! In the case of EnVar, there is no forecast that has
  ! turned the field_base into a fields.
  allocate(fld_tmp)
  call swap_type(fld,fld_tmp)
  call fields_interp_tl(fld_tmp, locs, gom, gom5)
  call swap_type(fld_tmp,fld)
type is (fields)
  call fields_gpnorm(fld,"field:interp tl in")
  call fields_interp_tl(fld, locs, gom, gom5)
class default
  call abor1('ifs_field_interp_tl_c: unexpected type')
end select

!write(nulout,*)'field:interp tl gom out'
!call gom%print_rms()

end subroutine ifs_field_interp_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_ad_c(c_fld,c_locs,c_gom,c_gom5) bind(c,name='ifs_field_interp_ad_f90')
use iso_c_binding
use fields_mod
use fields_interp_mod
use locations_mod
use supergom_class
use yomlun   , only : nulout
use locs_list_mod,only : get_locs
use gom_list_mod, only : get_gom
implicit none
integer(kind=c_int), intent(in) :: c_fld
integer(kind=c_int), intent(in) :: c_locs
integer(kind=c_int), intent(in) :: c_gom
integer(kind=c_int), intent(in) :: c_gom5
class(locations), pointer :: locs
class(class_supergom), pointer :: gom
class(class_supergom), pointer :: gom5
class(*),pointer :: this_fld=>null()
class(fields), pointer :: fld_tmp

call fields_list%get(c_fld,this_fld)
locs=>get_locs(c_locs)
gom=>get_gom(c_gom)
gom5=>get_gom(c_gom5)

!write(nulout,*)'field_interp_ad gom in'
!call gom%print_rms()

select type(fld => this_fld)
type is (fields_base)
  ! In the case of EnVar, there is no forecast that has
  ! turned the field_base into a fields.
  allocate(fld_tmp)
  call swap_type(fld,fld_tmp)
  call fields_interp_ad(fld_tmp, locs, gom, gom5)
  call swap_type(fld_tmp,fld)
type is (fields)
  call fields_interp_ad(fld, locs, gom, gom5)
  call fields_gpnorm(fld,"field_interp_ad out")
class default
  call abor1('ifs_field_interp_ad_c: unexpected type')
end select

end subroutine ifs_field_interp_ad_c

! ------------------------------------------------------------------------------

subroutine swap_type(in_type,out_type)
use yomlun   , only : nulout
implicit none
class(fields_base) :: in_type
class(fields_base) :: out_type

select type(xi=>in_type)
type is (fields_base) 
  select type (xo=>out_type)
  type is (fields_base)
    call xo%fields_copy(xi)
!    call xi%delete_fields()
  type is (fields)
    write(nulout,*) 'SWAP_TYPE - FIELD_BASE TO FIELD'
    call fields_create(xo,xi%geom,xi%state_model,xi%vars)
    call fields_zeros(xo)
    call xo%fields_copy(xi)
    call fields_gpnorm(xo,'IN SWAP_TYPE ')
  class default
    call abor1(' fields_swap: unexpected type 1')
  end select
type is (fields) 
  select type (xo=>out_type)
  type is (fields_base)
    write(nulout,*) 'SWAP_TYPE - FIELD TO FIELD_BASE'
    call xo%fields_zeros()
    call xo%fields_add(xi)
    call fields_delete(xi)
  type is (fields)
    call fields_copy(xo,xi)
    call fields_delete(xi)
  class default
    call abor1(' fields_swap: unexpected type 2')
  end select
class default
  call abor1(' fields_swap: unexpected type 3')
end select

end subroutine swap_type

! ------------------------------------------------------------------------------

end module fields_interface_mod
