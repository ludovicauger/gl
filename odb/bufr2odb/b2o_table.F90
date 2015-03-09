#include "b2o_debug.h"

function b2o_table_new(tables, name, column_names) result(new_table)

    use b2o_internal, ignore => b2o_table_new

    implicit none
    type(b2o_table_t), pointer :: tables
    character(len=*), intent(in):: name
    character(len=64), dimension(:), intent(in) :: column_names
    type(b2o_table_t), pointer :: new_table
    type(b2o_table_t), pointer :: table
    integer(kind=b2o_int) :: i
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_table_new"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(len_trim(name) > 0)
    call b2o_assert(size(column_names) > 0)

    allocate(new_table)

    new_table%name = trim(name)
    new_table%kind = b2o_table_kind(name)
    new_table%is_used = .false.
    new_table%rows = 0
    new_table%next => null()
    nullify(new_table%data)

    new_table%columns = size(column_names)
    allocate(new_table%column_names(new_table%columns))
    do i = 1, new_table%columns
        new_table%column_names(i) = column_names(i)
    end do

    if (.not.associated(tables)) then
        tables => new_table
    else
        table => tables
        do while (associated(table%next))
            table => table%next
        end do
        table%next => new_table
    end if
    
    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_table_init(table)

    use b2o_internal, ignore => b2o_table_init

    implicit none
    type(b2o_table_t), intent(inout) :: table
    integer(kind=b2o_int) :: i
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_table_init"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call b2o_assert(associated(table%data))

    if        (table%name == "hdr" &
        & .or. table%name == "gnssro" &
        & .or. table%name == "sat" &
        & .or. table%name == "resat" &
        & .or. table%name == "resat_averaging_kernel" &
        & .or. table%name == "radiance" &
        & .or. table%name == "scatt" &
        & .or. table%name == "scatt_body" &
        & .or. table%name == "smos" &
        & .or. table%name == "conv_body") then
        table%data(1:table%rows,0:table%columns) = 0.d0
    else if   (table%name == "conv" &
        & .or. table%name == "errstat" &
        & .or. table%name == "collocated_imager_information" &
        & .or. table%name == "radiance_body") then
        table%data(1:table%rows,0:table%columns) = ODB_MISSING_REAL
    else if (table%name == "body") then
        table%data(1:table%rows,0:table%columns) = 0.d0
        do i = 1, table%rows
            table%data(i, j_an_depar) = ODB_MISSING_REAL
            table%data(i, j_fg_depar) = ODB_MISSING_REAL
        end do
    else if (table%name == "satob") then
        table%data(1:table%rows,0) = 0.d0
        table%data(1:table%rows,1:table%columns) = ODB_MISSING_REAL
    else
        call b2o_exit(-99)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

function b2o_table_kind(name) result(kind)

    use b2o_common

    implicit none
    character(len=*), intent(in) :: name
    integer(kind=b2o_int) :: kind
    integer :: i

    kind = B2O_KIND_UNKNOWN

    do i = 1, size(ODB_HEADER_TABLES)
        if (trim(name) == trim(ODB_HEADER_TABLES(i))) then
            kind = B2O_KIND_HEADER
            return
        end if
    end do

    do i = 1, size(ODB_BODY_TABLES)
        if (trim(name) == trim(ODB_BODY_TABLES(i))) then
            kind = B2O_KIND_BODY
            return
        end if
    end do

end function

function b2o_table_lookup(tables, name, used_only) result(table)

    use b2o_internal, ignore => b2o_table_lookup

    implicit none
    type(b2o_table_t), pointer :: tables
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: used_only
    type(b2o_table_t), pointer :: table
    logical :: found
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_table_lookup"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)
    
    found = .false.
    table => tables

    do while (associated(table))
        if (table%name == trim(name)) then
            if (present(used_only)) then
                if (used_only) then
                    found = table%is_used
                end if
            else
                found = .true.
            end if
            exit
        end if
        table => table%next
    end do

    if (.not.found) table => null()

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_table_resize(table, rows, init)

    use b2o_internal, ignore => b2o_table_resize

    implicit none
    type(b2o_table_t), intent(inout) :: table
    integer(kind=b2o_int), intent(in) :: rows
    logical, intent(in), optional :: init
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_table_resize"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    if (.not.associated(table%data)) then
        allocate(table%data(rows, 0:table%columns))
        table%rows = rows
        table%max_rows = rows
    else if (rows <= table%max_rows) then
        table%rows = rows
    else
        deallocate(table%data)
        allocate(table%data(rows, 0:table%columns))
        table%rows = rows
        table%max_rows = rows
    end if

    if (present(init)) then
        if (init) call b2o_table_init(table)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine
