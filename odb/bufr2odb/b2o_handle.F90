#include "b2o_debug.h"

subroutine b2o_open_without_context(handle, path, options, status)

    use b2o_internal, ignore => b2o_open_without_context

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: path
    type(b2o_options_t), intent(in) :: options
    integer(kind=b2o_int), intent(out) :: status
    type(b2o_context_t), pointer :: context
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_open_without_context"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => b2o_context_default()
    call b2o_open_with_context(context, handle, path, options, status)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_open_with_context(context, handle, filename, options, status)

    use, intrinsic :: iso_fortran_env, only : error_unit
    use b2o_internal, ignore => b2o_open_with_context

    implicit none
    type(b2o_context_t), intent(inout), target :: context
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: filename
    type(b2o_options_t), intent(in) :: options
    integer(kind=b2o_int), intent(out) :: status
    integer(kind=b2o_int) :: unit, ios, npools
    logical :: has_subsets_file
    real(kind=b2o_double) :: hook_handle
    character(len=256) :: message
    character(len=*), parameter :: hook_label = "b2o_open_with_context"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(context%is_inited)
    call b2o_assert(.not.handle%is_inited)

    if (options%verbose) then
        call b2o_redirect_bufrex_standard_output(unit=error_unit)
    else
        call b2o_redirect_bufrex_standard_output()
    end if

    if (len_trim(options%code_mappings_file) /= 0) then
        call b2o_setenv("ODB_CODE_MAPPINGS", options%code_mappings_file)
    end if

    call pbopen(unit, filename, "r", status)

    if (status /= 0) then
        call b2o_log(context, B2O_ERROR, "Cannot open file: " // trim(filename))
        status = B2O_IO_ERROR
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    handle%context => context
    handle%options = options
    handle%unit = unit
    handle%filename = filename
    handle%is_inited = .true.

    call b2o_handle_init(handle, options)
    call b2o_load_schema(context%odb_handle, handle, context%pool_number)
    call getval(context%odb_handle)

    ! Load number of subsets per pool from a file (if available) to generate
    ! unique sequence numbers accross the pools.

    has_subsets_file = .false.
    if (len_trim(context%subsets_per_pool_file) /= 0) then
        inquire (file=context%subsets_per_pool_file, exist=has_subsets_file)
    end if

    if (has_subsets_file) then

        open(unit=88, file=context%subsets_per_pool_file, status="old")
        read(88, *, iostat=ios) npools
        if (ios /= 0) then
            write (message, "(a,a)") "Could not read number of subsets per pool: ", &
                & trim(context%subsets_per_pool_file)
            call b2o_log(context, B2O_ERROR, message)
            call b2o_exit(B2O_IO_ERROR)
        endif

        ! TODO: Store subsets_per_pool in handle
        if (.not.associated(context%subsets_per_pool)) then
            allocate(context%subsets_per_pool(context%number_of_pools))
        end if
        call b2o_assert(size(context%subsets_per_pool) >= context%number_of_pools)

        read(88, *, iostat=ios) &
            & context%subsets_per_pool(1:context%number_of_pools)
        if (ios /= 0) then
            write (message, "(a,a)") "Could not read number of subsets per pool: ", &
                & trim(context%subsets_per_pool_file)
            call b2o_log(context, B2O_ERROR, message)
            call b2o_exit(B2O_IO_ERROR)
        endif
        close(88)

    end if

    if (b2o_next_message(handle, status)) then
        handle%is_first_message = .true.
    else
        status = B2O_SUCCESS
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine c_b2o_new_from_file(c_handle, c_path, c_options) &
    & bind (c, name="b2o_new_from_file")

    use, intrinsic :: iso_c_binding
    use b2o_internal

    implicit none
    type(c_ptr) :: c_handle
    character(kind=c_char), dimension(*) :: c_path
    type(c_ptr) :: c_options
    type(b2o_handle_t), pointer :: handle
    type(b2o_options_t), pointer :: options
    character(len=1024) :: path
    integer(kind=b2o_int) :: status
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "c_b2o_new_from_file"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(c_associated(c_options))

    allocate(handle)

    call c_f_string(c_path, path)
    call c_f_pointer(c_options, options)
    call b2o_open(handle, path, options, status)
    call b2o_check(status)

    c_handle = c_loc(handle)

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

end subroutine

subroutine b2o_handle_init(handle, options)

    use b2o_internal, ignore => b2o_handle_init

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_options_t), intent(in) :: options
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_handle_init"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    allocate(handle%buffer(handle%buffer_capacity))
    allocate(handle%expanded_values(kvals))
    allocate(handle%unboxed_values(kvals))
    allocate(handle%unboxed_descriptors(kvals))
    allocate(handle%cvals(kvals))
    allocate(handle%ktdlst(kelem))
    allocate(handle%expanded_descriptors(kelem))
    allocate(handle%expanded_names(kelem))
    allocate(handle%expanded_units(kelem))
    allocate(handle%unboxed_units(kelem))
    allocate(handle%unboxed_names(kelem))

    nullify(handle%tables)
    nullify(handle%links)
    handle%message_number = 0
    handle%subset_number = 0
    handle%thinning = options%thinning
    handle%allsky = options%allsky

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_close(handle)

    use b2o_internal, ignore => b2o_close

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int) :: status
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_close"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_handle_finalize(handle) 
    call pbclose(handle%unit, status)

    handle%is_inited = .false.

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_handle_finalize(handle)

    use b2o_internal, ignore => b2o_handle_finalize

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_link_t), pointer :: link, next_link
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_handle_finalize"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    handle%seqno = 1

    call b2o_table_finalize(handle%tables)

    link => handle%links
    do while (associated(link))
        next_link => link%next
        deallocate(link)
        link => next_link
    end do

    deallocate(handle%buffer)
    deallocate(handle%expanded_values)
    deallocate(handle%unboxed_values)
    deallocate(handle%unboxed_descriptors)
    deallocate(handle%cvals)
    deallocate(handle%ktdlst)
    deallocate(handle%expanded_descriptors)
    deallocate(handle%expanded_names)
    deallocate(handle%expanded_units)
    deallocate(handle%unboxed_units)
    deallocate(handle%unboxed_names)

    if (associated(handle%context%subsets_per_pool)) then
        deallocate(handle%context%subsets_per_pool)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine c_b2o_delete(c_handle) bind (c, name="b2o_delete")

    use, intrinsic :: iso_c_binding
    use b2o_internal

    implicit none
    type(c_ptr) :: c_handle
    type(b2o_handle_t), pointer :: handle
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "c_b2o_delete"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    if (c_associated(c_handle)) then
        call c_f_pointer(c_handle, handle)
        call b2o_close(handle)
        ! FIXME: deallocate(handle)
        c_handle = c_null_ptr
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_reserve(handle, entries, subsets)

    use b2o_internal, ignore => b2o_reserve

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: entries
    integer(kind=b2o_int), intent(in), optional :: subsets
    type(b2o_table_t), pointer :: table
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_reserve"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(entries > 0)

    if (present(subsets)) then
        ! Override the number of subsets (e.g. in case of thinning).
        handle%subsets = subsets
    end if

    table => handle%tables
    do while (associated(table))
        table%is_used = .false.
        table => table%next
    end do

    handle%entries = entries
    handle%total_entries = handle%subsets * handle%entries
    handle%is_prepared = .true.

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

function b2o_use_table(handle, name, table_ptr) result(data)

    use b2o_internal, ignore => b2o_use_table

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: name
    type(b2o_table_t), pointer, optional :: table_ptr
    real(kind=b2o_double), dimension(:,:), pointer :: data
    type(b2o_table_t), pointer :: table
    integer(kind=b2o_int) :: rows
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_use_table"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)
    
    call b2o_assert(handle%is_prepared)

    table => b2o_table_lookup(handle%tables, name)
    if (.not.associated(table)) then
        call b2o_log(handle%context, B2O_ERROR, "Table not found: " // trim(name))
        call b2o_exit(B2O_INTERNAL_ERROR)
    end if

    select case (table%kind)
    case (B2O_KIND_HEADER)
        rows = handle%subsets
    case (B2O_KIND_BODY)
        rows = handle%subsets * handle%entries
    case default
        call b2o_log(handle%context, B2O_ERROR, "Unsupported table: " // trim(name))
        call b2o_exit(B2O_INTERNAL_ERROR)
    end select

    call b2o_table_resize(table, rows)

    data => table%data
    table%is_used = .true.
    if (present(table_ptr)) table_ptr => table

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_handle_add_table(handle, table_name, column_names, column_types)

    use b2o_internal, ignore => b2o_handle_add_table

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    character(len=*), intent(in) :: table_name
    character(len=*), dimension(:), intent(in) :: column_names
    character(len=*), dimension(:), intent(in) :: column_types
    type(b2o_table_t), pointer :: table, new_table
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_handle_add_table"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    table => b2o_table_lookup(handle%tables, table_name)
    if (associated(table)) then
        call b2o_log(handle%context, B2O_ERROR, "Found duplicate table: " // trim(table_name))
        call b2o_exit(B2O_INTERNAL_ERROR)
    end if

    new_table => b2o_table_new(handle%context, handle%tables, table_name, column_names, column_types)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)
    
end subroutine

function b2o_pack(handle, mask) result(rows)

    use b2o_internal, ignore => b2o_pack

    type(b2o_handle_t), intent(inout) :: handle
    logical, intent(in), dimension(handle%entries) :: mask
    integer(b2o_int) :: rows, j
    type(b2o_table_t), pointer :: table

    if (all(mask)) then
        rows = handle%entries
        return
    end if

    rows = count(mask)

    table => handle%tables
    do while (associated(table))
        if (table%is_used .and. table%kind == B2O_KIND_BODY) then
            call b2o_table_pack(table, mask, rows)
        end if
        table => table%next
    end do

    handle%entries = rows
    handle%total_entries = handle%subsets * handle%entries

end function
