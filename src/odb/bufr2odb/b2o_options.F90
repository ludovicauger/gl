#include "b2o_debug.h"

subroutine c_b2o_options_new(c_options) bind(c, name="c_b2o_new_options")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    type(b2o_options_t), pointer :: options

    allocate(options)
    ! TODO: options = b2o_default_options()
    options%allsky = .false.
    options%thinning = 1
    options%verbose = .false.
    options%position_error_tolerance = 0.1d0 ! degrees
    options%height_error_tolerance = 5.d0 ! meters
    c_options = c_loc(options)

end subroutine

subroutine c_b2o_options_delete(c_options) bind(c, name="c_b2o_delete_options")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    type(b2o_options_t), pointer :: options

    if (c_associated(c_options)) then
        call c_f_pointer(c_options, options)
        ! FIXME: deallocate(options)
        c_options = c_null_ptr
    end if

end subroutine

subroutine b2o_set_all_sky(options, onoff)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff

    options%allsky = onoff

end subroutine

subroutine c_b2o_set_all_sky(c_options, onoff) bind(c, name="c_b2o_set_all_sky")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    logical(kind=c_bool), value :: onoff
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%allsky = onoff

end subroutine

subroutine b2o_set_macc(options, onoff)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff

    options%macc = onoff

end subroutine

subroutine c_b2o_set_macc(c_options, onoff) bind(c, name="c_b2o_set_macc")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    logical(kind=c_bool), value :: onoff
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%macc = onoff

end subroutine

subroutine c_b2o_set_macc_206(c_options, onoff) bind(c, name="c_b2o_set_macc_206")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    logical(kind=c_bool), value :: onoff
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%macc_206 = onoff

end subroutine

subroutine b2o_set_macc_206(options, onoff)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff

    options%macc_206 = onoff

end subroutine

subroutine b2o_set_code_mappings_file(options, path)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    character(len=*), intent(in) :: path

    options%code_mappings_file = path

end subroutine

subroutine c_b2o_set_code_mappings_file(c_options, c_path) &
        & bind(c, name="c_b2o_set_code_mappings_file")

    use iso_c_binding
    use b2o_common
    use b2o_utility, only : c_f_string

    implicit none
    type(c_ptr) :: c_options
    character(kind=c_char), dimension(*) :: c_path
    type(b2o_options_t), pointer :: options
    character(len=512) :: path

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    call c_f_string(c_path, path)
    options%code_mappings_file = path

end subroutine

subroutine b2o_set_schema_file(options, path)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    character(len=*), intent(in) :: path

    options%schema_file = path

end subroutine

subroutine c_b2o_set_schema_file(c_options, c_path) &
        & bind(c, name="c_b2o_set_schema_file")

    use iso_c_binding
    use b2o_common
    use b2o_utility, only : c_f_string

    implicit none
    type(c_ptr) :: c_options
    character(kind=c_char), dimension(*) :: c_path
    type(b2o_options_t), pointer :: options
    character(len=512) :: path

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    call c_f_string(c_path, path)
    options%schema_file = path

end subroutine

subroutine b2o_set_height_error_tolerance(options, meters)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    real(b2o_double), intent(in) :: meters

    options%height_error_tolerance = meters

end subroutine

subroutine c_b2o_set_height_error_tolerance(c_options, meters) &
    & bind(c, name="c_b2o_set_height_error_tolerance")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    real(c_double), value :: meters
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%height_error_tolerance = meters

end subroutine

subroutine b2o_set_thinning_factor(options, factor)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    integer(b2o_int), intent(in) :: factor

    options%thinning = factor

end subroutine

subroutine c_b2o_set_thinning_factor(c_options, factor) &
    & bind(c, name="c_b2o_set_thinning_factor")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    integer(c_int), value :: factor
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%thinning = factor

end subroutine

subroutine b2o_set_position_error_tolerance(options, degrees)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    real(b2o_double), intent(in) :: degrees

    options%position_error_tolerance = degrees

end subroutine

subroutine c_b2o_set_position_error_tolerance(c_options, degrees) &
    & bind(c, name="c_b2o_set_position_error_tolerance")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    real(c_double), value :: degrees
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%position_error_tolerance = degrees

end subroutine

subroutine b2o_set_verbose(options, onoff)

    use b2o_common

    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff

    options%verbose = onoff

end subroutine

subroutine c_b2o_set_verbose(c_options, onoff) bind(c, name="c_b2o_set_verbose")

    use iso_c_binding
    use b2o_common

    implicit none
    type(c_ptr) :: c_options
    logical(kind=c_bool), value :: onoff
    type(b2o_options_t), pointer :: options

    call b2o_assert(c_associated(c_options))
    call c_f_pointer(c_options, options)
    options%verbose = onoff

end subroutine
