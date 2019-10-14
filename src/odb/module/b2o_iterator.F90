#include "b2o_debug.h"

module b2o_iterator

use b2o_internal

type b2o_iterator_t
    private
    type(b2o_context_t), pointer :: context => null()
    type(b2o_handle_t), pointer :: handle => null()
    real(b2o_double), dimension(:,:), pointer :: cached_rows => null()
    integer(b2o_int) :: cached_rows_count = 0
    integer(b2o_int) :: position = 1
    integer(b2o_int) :: row_size = 0
    integer(b2o_int) :: total_count = 0
    integer(b2o_int) :: message_count = 0
end type

contains

subroutine b2o_iterator_initialize(iterator, handle)

    implicit none
    type(b2o_iterator_t), intent(inout) :: iterator
    type(b2o_handle_t), intent(in), target :: handle
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_iterator_initialize"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    iterator%context => handle%context
    iterator%handle => handle
    iterator%cached_rows => null()
    iterator%cached_rows_count = 0
    iterator%position = 1
    iterator%row_size = 0
    iterator%total_count = 0
    iterator%message_count = 0

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

subroutine b2o_iterator_finalize(iterator)

    implicit none
    type(b2o_iterator_t), intent(inout) :: iterator
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_iterator_finalize"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    if (associated(iterator%cached_rows)) then
        deallocate(iterator%cached_rows)
    end if

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

subroutine c_b2o_iterator_new(c_iterator, c_handle) bind (c, name="b2o_iterator_new")

    use iso_c_binding

    implicit none
    type(c_ptr) :: c_iterator
    type(c_ptr) :: c_handle
    type(b2o_iterator_t), pointer :: iterator
    type(b2o_handle_t), pointer :: handle
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "c_b2o_iterator_new"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    call b2o_assert(c_associated(c_handle))
    call c_f_pointer(c_handle, handle)
    allocate(iterator)
    call b2o_iterator_initialize(iterator, handle)
    c_iterator = c_loc(iterator)

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

subroutine c_b2o_iterator_delete(c_iterator) bind (c, name="b2o_iterator_delete")

    use iso_c_binding

    implicit none
    type(c_ptr) :: c_iterator
    type(b2o_iterator_t), pointer :: iterator
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "c_b2o_iterator_delete"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    if (c_associated(c_iterator)) then
        call c_f_pointer(c_iterator, iterator)
        call b2o_iterator_finalize(iterator)
        ! FIXME: deallocate(iterator)
        c_iterator = c_null_ptr
    end if

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

function b2o_iterator_next(iterator, row) result(status)

    implicit none
    type(b2o_iterator_t), intent(inout) :: iterator
<<<<<<< HEAD
    real(kind=b2o_double), dimension(*), intent(inout) :: row
    integer(kind=b2o_int) :: status
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double), dimension(*), intent(inout) :: row
    integer(b2o_int) :: status
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_iterator_next"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    status = B2O_SUCCESS

    if (iterator%position > iterator%cached_rows_count) then
        call b2o_iterator_populate(iterator, status)
        iterator%position = 1
        iterator%total_count = 0
    end if

    if (status == B2O_SUCCESS) then
        iterator%total_count = iterator%total_count + 1
        row(1:iterator%row_size) = &
            & iterator%cached_rows(1:iterator%row_size,iterator%position)
        iterator%position = iterator%position + 1
    end if

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end function

function c_b2o_iterator_next(c_iterator, row) result(status) &
    & bind (c, name="b2o_iterator_next")

    use iso_c_binding

    implicit none
    type(c_ptr) :: c_iterator
<<<<<<< HEAD
    real(kind=b2o_double), dimension(*) :: row
    integer(kind=c_int) :: status
    type(b2o_iterator_t), pointer :: iterator
    real(kind=b2o_hookt) :: hook_handle
=======
    real(c_double), dimension(*) :: row
    integer(c_int) :: status
    type(b2o_iterator_t), pointer :: iterator
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "c_b2o_iterator_next"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    call b2o_assert(c_associated(c_iterator))
    call c_f_pointer(c_iterator, iterator)
    status = b2o_iterator_next(iterator, row)

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end function

subroutine b2o_iterator_populate(iterator, status)

    implicit none
    type(b2o_iterator_t), intent(inout), target :: iterator
    integer(b2o_int), intent(out) :: status
    type(b2o_handle_t), pointer :: handle
    type(b2o_table_t), pointer :: table
    type(b2o_context_t), pointer :: context
<<<<<<< HEAD
    integer(kind=b2o_int) :: i, j, k, n, offset, entries
    real(kind=b2o_hookt) :: hook_handle
=======
    integer(b2o_int) :: i, j, k, n, offset, entries_count
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_iterator_populate"

    if (lhook) then
        call dr_hook(hook_label, 0, hook_handle)
    end if

    status = B2O_SUCCESS

    if (.not.b2o_next_message(iterator%handle, status)) then
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    else
        iterator%message_count = iterator%message_count + 1
    end if

    context => iterator%context
    handle => iterator%handle

    entries_count = sum(handle%entries(1:handle%reports))

    if (.not.associated(iterator%cached_rows) &
        & .or. iterator%cached_rows_count /= entries_count) then

        if (associated(iterator%cached_rows)) then
            deallocate(iterator%cached_rows)
        end if

        table => handle%tables
        call b2o_assert(associated(table))

        iterator%row_size = 0
        do while (associated(table))
            if (table%is_used) then
                iterator%row_size = iterator%row_size + table%columns
            end if
            table => table%next
        end do

        allocate(iterator%cached_rows(iterator%row_size, entries_count))
        iterator%cached_rows_count = entries_count

    end if

    offset = 0
    table => handle%tables

    table_loop: do while (associated(table))

        if (.not.table%is_used) then
            table => table%next
            cycle table_loop
        end if

        call b2o_assert(offset < iterator%row_size)

        select case (table%kind)
        case (B2O_KIND_HEADER)
            call b2o_assert(table%rows == handle%reports)
            n = 0
            do i = 1, handle%reports
                do j = 1, handle%entries(i)
                    do k = 1, table%columns
                        iterator%cached_rows(offset+k,n+j) = table%data(i,k)
                    end do
                end do
                n = n + handle%entries(i)
            end do
        case (B2O_KIND_BODY)
            call b2o_assert(table%rows == entries_count)
            ! iterator%cached_rows(offset+1:offset+table%columns,1:table%rows) = &
            ! & transpose(table%data(1:table%rows,1:table%columns))
            do j = 1, table%rows
                do k = 1, table%columns
                    iterator%cached_rows(offset+k,j) = table%data(j,k)
                end do
            end do
        case default
            call b2o_log(context, B2O_ERROR, "Unrecognized table: "//trim(table%name))
            status = B2O_UNRECOGNIZED_TABLE
            exit table_loop
        end select

        offset = offset + table%columns
        table => table%next

    end do table_loop

    if (lhook) then
        call dr_hook(hook_label, 1, hook_handle)
    end if

end subroutine

end module
