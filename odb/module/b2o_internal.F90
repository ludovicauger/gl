#include "b2o_debug.h"

module b2o_internal

use yomhook, only : lhook, dr_hook

use varindex_module
use getval_module

#ifndef B2O_STANDALONE
use odb_module
#endif

use b2o_common

implicit none

interface 

! b2o_access

function b2o_is_missing(handle, descriptor, offset, rank, group) result(missing)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    logical :: missing
end function

function b2o_any_missing(handle, descriptors, rank) result(any_missing)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), dimension(:), intent(in) :: descriptors
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: any_missing
end function

function b2o_is_present(handle, descriptor, rank) result(status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: status
end function

function b2o_all_present(handle, descriptors, rank) result(status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), dimension(:), intent(in) :: descriptors
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: status
end function

function b2o_which_present(handle, descriptors, which, rank) result(found)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in):: handle
    integer(kind=b2o_int), dimension(:), intent(in):: descriptors
    integer(kind=b2o_int), intent(inout) :: which
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: found
end function

function b2o_get_int(handle, descriptor, offset, rank, group) result(value)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    integer(kind=b2o_int) :: value
end function

function b2o_get_real(handle, descriptor, offset, rank, group) result(value)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    real(kind=b2o_double) :: value
end function

subroutine b2o_get_string(handle, descriptor, value)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    character(len=*), intent(out) :: value
end subroutine

subroutine b2o_get_units(handle, descriptor, units, offset, rank)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    character(len=*), intent(out) :: units
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
end subroutine

end interface

interface

function b2o_has_group(handle, id) result(success)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in), target :: handle
    integer(kind=b2o_int), intent(in) :: id
    logical :: success
end function

function b2o_find_group(handle, operator, index, value, last) result(group)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: operator
    integer(kind=b2o_int), intent(in), optional :: index
    integer(kind=b2o_int), intent(in), optional :: value
    logical, intent(in), optional :: last
    integer(kind=b2o_int) :: group
end function

function b2o_get_datetime(handle, date, time, rank) result(success)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(out) :: date
    integer(kind=b2o_int), intent(out) :: time
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: success
end function

function b2o_get_location(handle, lat, lon, rdbflag, rank) result(success)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    real(kind=b2o_double), intent(out) :: lat
    real(kind=b2o_double), intent(out) :: lon
    integer(kind=b2o_int), intent(inout), optional :: rdbflag
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: success
end function

subroutine b2o_get_rdbflag(handle, descriptor, skip, rdbflag, offset, rank)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: skip
    integer(kind=b2o_int), intent(inout) :: rdbflag
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
end subroutine

function b2o_search(handle, descriptor, rank, offset, group) result(index)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: rank
    integer(kind=b2o_int), intent(in) :: offset
    integer(kind=b2o_int), intent(in) :: group
    integer(kind=b2o_int) :: index
end function

! b2o_amend

subroutine b2o_amend_odb_codes(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

subroutine b2o_amend_sequence_number(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
end subroutine

subroutine b2o_amend_entry_number(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

subroutine b2o_amend_subset_number(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

subroutine b2o_amend_links(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

! b2o_context

function b2o_context_default() result(context)
    use b2o_common
    implicit none
    type(b2o_context_t), pointer :: context
end function

subroutine b2o_context_set_log_proc(context, log_proc)
    use b2o_common
    implicit none
    type(b2o_context_t), intent(inout) :: context
    procedure(b2o_log_proc), pointer :: log_proc
end subroutine

! b2o_convert

subroutine b2o_convert_message(handle, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
end subroutine

subroutine b2o_convert_proc(handle, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(inout) :: status
end subroutine

! b2o_decode

function b2o_next_message(handle, status) result(has_next)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(out):: status
    logical :: has_next
end function

subroutine b2o_read_message(handle, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
end subroutine

subroutine b2o_expand_message(handle, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
end subroutine

function b2o_next_subset(handle) result(has_next)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_context_t), pointer :: context
    logical :: has_next
end function

subroutine b2o_unbox_subset(handle, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
end subroutine

end interface

! b2o_handle

interface b2o_open

subroutine b2o_open_without_context(handle, path, options, status)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: path
    type(b2o_options_t), intent(in) :: options
    integer(kind=b2o_int), intent(out) :: status
end subroutine

subroutine b2o_open_with_context(context, handle, filename, options, status)
    use b2o_common
    implicit none
    type(b2o_context_t), intent(inout), target :: context
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: filename
    type(b2o_options_t), intent(in) :: options
    integer(kind=b2o_int), intent(out) :: status
end subroutine

end interface b2o_open

interface

subroutine b2o_handle_init(handle, options)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_options_t), intent(in) :: options
end subroutine

subroutine b2o_close(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

subroutine b2o_handle_finalize(handle)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
end subroutine

subroutine b2o_handle_add_table(handle, name, column_names, column_types)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: name
    character(len=*), dimension(:), intent(in) :: column_names
    character(len=*), dimension(:), intent(in) :: column_types
end subroutine

function b2o_use_table(handle, name, table_ptr) result(data)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: name
    type(b2o_table_t), pointer, optional :: table_ptr
    real(kind=b2o_double), dimension(:,:), pointer :: data
end function

subroutine b2o_reserve(handle, entries, subsets)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: entries
    integer(kind=b2o_int), intent(in), optional :: subsets
end subroutine

function b2o_pack(handle, mask) result(rows)
    use b2o_common
    type(b2o_handle_t), intent(inout) :: handle
    logical, intent(in), dimension(handle%entries) :: mask
    integer(b2o_int) :: rows
end function

! b2o_options

subroutine b2o_set_all_sky(options, onoff)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff
end subroutine

subroutine b2o_set_code_mappings_file(options, path)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    character(len=*), intent(in) :: path
end subroutine

subroutine b2o_set_schema_file(options, path)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    character(len=*), intent(in) :: path
end subroutine

subroutine b2o_set_height_error_tolerance(options, meters)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    real(kind=b2o_double), intent(in) :: meters
end subroutine

subroutine b2o_set_position_error_tolerance(options, degrees)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    real(kind=b2o_double), intent(in) :: degrees
end subroutine

subroutine b2o_set_thinning_factor(options, factor)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    integer(kind=b2o_int), intent(in) :: factor
end subroutine

subroutine b2o_set_verbose(options, onoff)
    use b2o_common
    implicit none
    type(b2o_options_t), intent(inout) :: options
    logical, intent(in) :: onoff
end subroutine

! b2o_table

function b2o_table_new(context, tables, name, column_names, column_types) result(new_table)
    use b2o_common
    implicit none
    type(b2o_context_t), intent(in) :: context
    type(b2o_table_t), pointer :: tables
    character(len=*), intent(in):: name
    character(len=*), dimension(:), intent(in) :: column_names
    character(len=*), dimension(:), intent(in) :: column_types
    type(b2o_table_t), pointer :: new_table
end function

subroutine b2o_table_finalize(tables)
    use b2o_common
    implicit none
    type(b2o_table_t), pointer :: tables
end subroutine

subroutine b2o_table_init(table)
    use b2o_common
    implicit none
    type(b2o_table_t), intent(inout) :: table
end subroutine

function b2o_table_kind(name) result(kind)
    use b2o_common
    implicit none
    character(len=*), intent(in) :: name
    integer(kind=b2o_int) :: kind
end function

function b2o_table_lookup(tables, name, used_only) result(table)
    use b2o_common
    implicit none
    type(b2o_table_t), pointer :: tables
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: used_only
    type(b2o_table_t), pointer :: table
end function

subroutine b2o_table_resize(table, rows, init)
    use b2o_common
    implicit none
    type(b2o_table_t), intent(inout) :: table
    integer(kind=b2o_int), intent(in) :: rows
    logical, intent(in), optional :: init
end subroutine

subroutine b2o_table_pack(table, mask, count_hint)
    use b2o_common
    type(b2o_table_t), intent(inout) :: table
    logical, intent(in), dimension(table%rows) :: mask
    integer(b2o_int), intent(in), optional :: count_hint
end subroutine

subroutine b2o_table_unuse_all(tables)
    use b2o_common
    implicit none
    type(b2o_table_t), pointer :: tables
end subroutine

subroutine b2o_table_print(tables)
    use b2o_common
    implicit none
    type(b2o_table_t), pointer :: tables
end subroutine

! b2o_utility

subroutine b2o_get_bits(source, dest, skip, width)
    implicit none
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(out) :: dest
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
end subroutine

subroutine b2o_set_bits(dest, source, skip, width)
    implicit none
    integer(kind=4), intent(inout) :: dest
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
end subroutine

function b2o_any_bits(bitfield, skip, width)
    implicit none
    integer(kind=4), intent(in) :: bitfield
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    logical :: b2o_any_bits
end function

function b2o_get_sounding_level(handle, rank) result(level)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int) :: level
end function

function b2o_compute_pressure(h) result(p)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: h
    real(kind=b2o_double) :: p
end function

function b2o_compute_geopotential(h, lat) result(z)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: h
    real(kind=b2o_double), value :: lat
    real(kind=b2o_double) :: z
end function

function b2o_f008001(pressure, flag)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: pressure
    integer(kind=b2o_int), intent(in) :: flag
    integer(kind=b2o_int) :: b2o_f008001
end function

function b2o_f008042(pressure, flag)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: pressure
    integer(kind=b2o_int), intent(in) :: flag
    integer(kind=b2o_int) :: b2o_f008042
end function

function b2o_nint(r) result(n)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: r
    integer(kind=b2o_int) :: n
end function

function b2o_find_free_unit() result(unit)
    use b2o_common
    implicit none
    integer(kind=b2o_int) :: unit
end function

subroutine b2o_redirect_bufrex_standard_output(unit)
    use b2o_common
    implicit none
    integer(kind=b2o_int), optional, intent(in) :: unit
end subroutine

function b2o_round(x)
    use b2o_common
    implicit none
    real(kind=b2o_double), intent(in) :: x
    real(kind=b2o_double) :: b2o_round
end function

subroutine b2o_setenv(name, value)
    implicit none
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: value
end subroutine

subroutine b2o_solar_azimuth(date, time, lat, lon, azimuth) &
    & bind(c, name="codb_solar_azimuth_")
    use, intrinsic :: iso_c_binding
    real(kind=c_double), intent(in)  :: date, time, lat, lon
    real(kind=c_double), intent(out) :: azimuth
end subroutine

subroutine b2o_solar_zenith(date, time, lat, lon, zenith) &
    & bind(c, name="codb_solar_zenith_")
    use, intrinsic :: iso_c_binding
    real(kind=c_double), intent(in)  :: date, time, lat, lon
    real(kind=c_double), intent(out) :: zenith
end subroutine

subroutine c_f_string(c_string, f_string)
    use, intrinsic :: iso_c_binding
    implicit none
    character(kind=c_char), dimension(*), intent(in) :: c_string
    character(len=*), intent(out) :: f_string
end subroutine

subroutine f_c_string(f_string, c_string, c_length)
    use, intrinsic :: iso_c_binding
    use b2o_common
    implicit none
    character(len=*), intent(in) :: f_string
    character(kind=c_char), dimension(*), intent(out) :: c_string
    integer(kind=b2o_int), intent(in) :: c_length
end subroutine

! b2o_log

subroutine b2o_check(status)
    implicit none
    integer, intent(in) :: status
end subroutine

subroutine b2o_exit(code)
    implicit none
    integer, intent(in) :: code
end subroutine

subroutine b2o_default_log_proc(level, message, mpi_rank)
    use b2o_common
    implicit none
    integer(kind=b2o_int), intent(in) :: level
    character(len=*), intent(in) :: message
    integer(kind=b2o_int), intent(in) :: mpi_rank
end subroutine

end interface

interface b2o_log

subroutine b2o_log_via_context(context, level, message)
    use b2o_common
    implicit none
    type(b2o_context_t), intent(in) :: context
    integer(kind=b2o_int), intent(in) :: level
    character(len=*), intent(in) :: message
end subroutine

subroutine b2o_log_via_handle(handle, level, message)
    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: level
    character(len=*), intent(in) :: message
end subroutine

end interface b2o_log

type(b2o_context_t), target, save :: the_default_context

contains

function b2o_get_column_count(handle) result(count)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int) :: count
    type(b2o_table_t), pointer :: table
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_get_column_count"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    count = 0
    table => handle%tables

    do while (associated(table))
        if (table%is_used) then
            count = count + table%columns
        end if
        table => table%next
    end do
    
    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

function c_b2o_get_column_count(c_handle) result(c_count) &
    & bind(c, name="b2o_get_column_count")

    use iso_c_binding

    implicit none
    type(c_ptr) :: c_handle
    integer(kind=c_int) :: c_count
    type(b2o_handle_t), pointer :: handle

    call b2o_assert(c_associated(c_handle))
    call c_f_pointer(c_handle, handle)
    c_count = b2o_get_column_count(handle)

end function

subroutine b2o_get_column_name(handle, index, name)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: index
    character(len=64), intent(out) :: name
    type(b2o_table_t), pointer :: table
    integer(kind=b2o_int) :: i
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_get_column_name"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    i = index
    table => handle%tables

    do while (associated(table))
        if (table%is_used) then
            if ((i - table%columns) > 0) then
                i = i - table%columns
            else
                exit
            end if
        end if
        table => table%next
    end do

    call b2o_assert(associated(table))
    call b2o_assert(associated(table%column_names))
    name = trim(table%column_names(i)) // "@" // trim(table%name)
    
    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

subroutine c_b2o_get_column_name(c_handle, c_index, c_name, c_length) &
    & bind(c, name="b2o_get_column_name")

    use iso_c_binding

    implicit none
    type(c_ptr) :: c_handle
    integer(kind=c_int), value :: c_index
    character(kind=c_char, len=1), dimension(*) :: c_name
    integer(kind=c_size_t), value :: c_length

    type(b2o_handle_t), pointer :: handle
    character(len=64) :: name
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "c_b2o_get_column_name"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    call b2o_assert(c_associated(c_handle))
    call c_f_pointer(c_handle, handle)
    call b2o_get_column_name(handle, c_index + 1, name)
    call b2o_assert(c_length > len_trim(name))
    call f_c_string(name, c_name, int(c_length, kind=b2o_int))

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

#ifndef B2O_STANDALONE

subroutine odb_put_message(odb_handle_, handle, pool_number)

    implicit none
    integer(kind=b2o_int), intent(in) :: odb_handle_
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: pool_number
    integer(kind=b2o_int) :: status
    type(b2o_table_t),  pointer :: table
    character(len=128) :: message
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "odb_put_message"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    table => handle%tables

    do while (associated(table))

        if (.not.table%is_used) then
            table => table%next
            cycle
        end if

        status = odb_put(odb_handle_, "@"//trim(table%name), &
            & table%data, table%rows, poolno=pool_number)

        if (status < 0) then
            write(message, "(a, i0)") "Call to odb_put() failed: ", status
            call b2o_log(handle%context, B2O_ERROR, message)
            call b2o_exit(-99)
        end if
        table => table%next

    end do

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

#endif

#ifdef B2O_STANDALONE

subroutine b2o_load_schema(h, handle, pool_number)

    implicit none
    integer(kind=b2o_int), intent(in) :: h
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(in) :: pool_number
    integer(kind=b2o_int) :: i, status
    type(b2o_options_t), pointer :: options
    type(b2o_context_t), pointer :: context
    integer(kind=b2o_int) :: unit, count
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_load_schema"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    options => handle%options
    context => handle%context

    call b2o_assert(len_trim(options%schema_file) > 0)
    call b2o_log(context, B2O_INFO, "Opening schema file: " // trim(options%schema_file))

    unit = b2o_find_free_unit()
    open(unit=unit, file=options%schema_file, status="old", iostat=status)
    if (status /= 0) then
        call b2o_log(context, B2O_ERROR, "Could not open schema file: " // trim(options%schema_file))
        call b2o_exit(B2O_IO_ERROR)
    end if

    ! Get the number of rows in schema file
    count = 0
    rewind(unit)
    do while (.true.)
        read(unit, fmt=*, iostat=status)
        if (status == 0) then
            count = count + 1
        else
            exit
        end if
    end do
    rewind(unit)

    call b2o_assert(.not.associated(handle%schema))
    allocate(handle%schema(count))

    do i = 1, count
        read(unit, fmt="(a)", iostat=status) handle%schema(i)
        if (status /= 0) then
            call b2o_log(context, B2O_ERROR, "Error while reading schema file")
            call b2o_exit(B2O_IO_ERROR)
        end if
    end do
    close(unit)

    call get_varindex(handle, h)

    call b2o_assert(associated(handle%schema))
    deallocate(handle%schema)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)
    
end subroutine

#else

subroutine b2o_load_schema(h, handle, pool_number)

    implicit none
    integer(kind=b2o_int), intent(in) :: h
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(in) :: pool_number
    type(b2o_table_t), pointer :: table, parent_table, child_table
    type(b2o_link_t), pointer :: link, new_link
    character(len=64), dimension(:), allocatable :: table_names, column_names, column_types
    character(len=64) :: name, child_name, column_name
    integer(kind=b2o_int) :: i, j, n
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_load_schema"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call get_varindex(handle, h)

    n = odb_getnames(h, "*", "table")
    allocate(table_names(n))
    n = odb_getnames(h, "*", "table", table_names)

    do i = 1, size(table_names)

        n = odb_getnames(h, table_names(i), "name")
        name = table_names(i)(2:) ! ignore '@' prefix

        if (n > 0 .and. b2o_table_kind(name) /= B2O_KIND_UNKNOWN) then
            allocate(column_names(n))
            allocate(column_types(n))
            n = odb_getnames(h, table_names(i), "name", column_names)
            n = odb_getnames(h, table_names(i), "type", column_types)
            table => b2o_table_new(handle%context, handle%tables, name, column_names, column_types)
            deallocate(column_names)
            deallocate(column_types)
        end if

    end do

    deallocate(table_names)

    link => null()
    parent_table => handle%tables

    do while (associated(parent_table))

        n = odb_getnames(h, "@"//trim(parent_table%name), "name")
        if (n == 0) exit ! TODO: shouldn't it be cycle?
        allocate(column_names(n))
        n = odb_getnames(h, "@"//trim(parent_table%name), "name", column_names)

        do j = 1, size(column_names)
            column_name = column_names(j)
            if (column_name(1:10) == "LINKOFFSET") then
                child_name = column_name(12:index(column_name, ")")-1)
                child_table => b2o_table_lookup(handle%tables, child_name)
                if (associated(child_table)) then
                    allocate(new_link)
                    if (associated(link)) then
                        link%next => new_link
                    else
                        handle%links => new_link
                    end if
                    link => new_link
                    link%parent => parent_table
                    link%child => child_table
                    link%offset_index = j
                    link%length_index = j + 1
                end if
            end if
        end do

        deallocate(column_names)
        parent_table => parent_table%next

    end do

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

#endif

#ifdef B2O_STANDALONE

subroutine b2o_varindex(handle, h, table_name, column_names, column_indices)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: h
    character(len=*), intent(in) :: table_name
    character(len=*), dimension(:), intent(in) :: column_names
    integer(kind=b2o_int), dimension(:), intent(out) :: column_indices
    integer(kind=b2o_int) :: i, j, k, m, n, p, status
    character(len=64), dimension(size(column_names)) :: column_types
    character(len=64) :: row
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_varindex"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(size(column_names) == size(column_indices))
    call b2o_assert(associated(handle%schema))

    j = 0
    do i = 1, size(handle%schema)
        if (index(handle%schema(i), "TABLE " // trim(table_name(2:))) > 0) then
            j = i
            exit
        end if
    end do

    if (j == 0) then
        call b2o_log(handle%context, B2O_ERROR, "Table definition not found: " // table_name(2:))
        call b2o_exit(B2O_INTERNAL_ERROR)
    end if

    column_types(:) = ""

    do i = 1, size(column_types)

        ! Special treatment of link offset/length columns
        if (column_names(i)(1:10) == "linkoffset") then
            column_types(i) = "linkoffset_t"
            continue
        end if

        ! Find column type in table definition
        do k = j + 1, size(handle%schema)
            row = trim(handle%schema(k))
            m = index(row, trim(column_names(i)))
            if (m > 0) then
                row = row(m:)
                n = index(row, " ")
                p = index(row, ",")
                column_types(i) = trim(row(n+1:p-1))
                exit
            end if
        end do

        if (len_trim(column_types(i)) == 0) then
            call b2o_log(handle%context, B2O_ERROR, "Column definition not found: " &
                    & // trim(column_names(i)))
            call b2o_exit(B2O_INTERNAL_ERROR)
        end if
    end do

    call b2o_handle_add_table(handle, table_name(2:), column_names, column_types) ! skip '@' prefix
    do i = 1, size(column_indices)
        column_indices(i) = i
    end do

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

#else

subroutine b2o_varindex(h, handle, table_name, column_names, column_indices)

    implicit none
    type(b2o_handle_t), intent(inout) :: h
    integer(kind=b2o_int), intent(in) :: handle
    character(len=*), intent(in) :: table_name
    character(len=*), dimension(:), intent(in) :: column_names
    integer(kind=b2o_int), dimension(:), intent(out) :: column_indices
    integer(kind=b2o_int) :: status
    character(len=128) :: message
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_varindex"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    status = odb_varindex(handle, table_name, column_names, column_indices)

    if (status < 0) then
        write(message, "(a, i0)") "Call to odb_varindex() failed: ", status
        call b2o_log(h%context, B2O_ERROR, message)
        call b2o_exit(-99)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

#endif

end module b2o_internal
