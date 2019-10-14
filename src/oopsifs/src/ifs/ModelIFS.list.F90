module model_list_mod
! Contains linked list and access method for model object
use iso_c_binding
use model_mod, only  : model
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: model_list

private
public :: model_list,get_model

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

function  get_model(c_self)
integer(kind=c_int), intent(in) :: c_self
type(model),pointer ::  get_model
class(*),pointer :: this=>null()

call model_list%get(c_self,this)
select type(self => this)
type is (model)
  get_model=>self
class default
  call abor1('get_model : unexpected type ')
end select

end function get_model


! ------------------------------------------------------------------------------

end module model_list_mod
