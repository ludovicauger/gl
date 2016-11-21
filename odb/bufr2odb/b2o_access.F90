#include "b2o_debug.h"

function b2o_is_missing(handle, descriptor, offset, rank, group) result(missing)

    use b2o_internal, ignore => b2o_is_missing
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    logical :: missing
    integer(kind=b2o_int) :: index
    integer(kind=b2o_int) :: f, g, r
    real(kind=b2o_double) :: value
    ! real(kind=b2o_double) :: hook_handle
    ! character(len=*), parameter :: hook_label = "b2o_is_missing"

    ! if (lhook) call dr_hook(hook_label, 0, hook_handle)

    f = 0
    if (present(offset)) then
        f = offset
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    g = 1
    if (present(group)) then
        g = group
    end if

    index = b2o_search(handle, descriptor, r, f, g)

    if (index == 0) then
        missing = .true.
    else
        value = handle%unboxed_values(index)
        missing = abs(value - BUFR_MISSING_REAL) / BUFR_MISSING_REAL < 1.d-03
    end if

    ! if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

function b2o_any_missing(handle, descriptors, rank) result(any_missing)

    use b2o_internal, ignore => b2o_any_missing
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), dimension(:), intent(in) :: descriptors
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int) :: i, r
    logical :: any_missing

    any_missing = .false.

    r = 1
    if (present(rank)) then
        r = rank
    end if

    do i = 1, size(descriptors)
        if (b2o_is_missing(handle, descriptors(i), rank=r)) then
            any_missing = .true.
            exit
        end if
    end do

end function

function b2o_is_present(handle, descriptor, rank) result(is_present)

    use b2o_internal, ignore => b2o_is_present
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: is_present

    integer(kind=b2o_int) :: r
    ! real(kind=b2o_double) :: hook_handle
    ! character(len=*), parameter :: hook_label = "b2o_is_present"

    ! if (lhook) call dr_hook(hook_label, 0, hook_handle)

    r = 1
    if (present(rank)) then
        r = rank
    end if

    is_present = (b2o_search(handle, descriptor, r, 0, 1) /= 0)

    ! if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

function b2o_all_present(handle, descriptors, rank) result(all_present)

    use b2o_internal, ignore => b2o_all_present
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), dimension(:), intent(in) :: descriptors
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int) :: i, r
    logical :: all_present

    r = 1
    if (present(rank)) then
        r = rank
    end if

    all_present = .true.

    do i = 1, size(descriptors)
        if (b2o_search(handle, descriptors(i), r, 0, 1) == 0) then
            all_present = .false.
            exit
        end if
    end do

end function

function b2o_which_present(handle, descriptors, which, rank) result(found)

    use b2o_internal, ignore => b2o_which_present
    implicit none
    type(b2o_handle_t), intent(in):: handle
    integer(kind=b2o_int), dimension(:), intent(in):: descriptors
    integer(kind=b2o_int), intent(inout) :: which
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: found
    integer(kind=b2o_int) :: i, r
    character(len=128) :: message
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_which_present"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    r = 1
    if (present(rank)) then
        r = rank
    end if

    found = .false.

    do i = 1, size(descriptors)
        if (b2o_is_present(handle, descriptors(i), rank=r)) then
            if (.not.found) then
                found = .true.
                which = descriptors(i)
            else
                write (message, "(a,2i6.6)") "Found conflicting descriptors: ", &
                  & which, descriptors(i)
                call b2o_log(handle, B2O_ERROR, message)
                found = .false.
                exit
            end if
        end if
    end do

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

function b2o_get_int(handle, descriptor, offset, rank, group) result(value)

    use b2o_internal, ignore => b2o_get_int
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    integer(kind=b2o_int) :: value
    integer(kind=b2o_int) :: index, r, f, g
    real(kind=b2o_double) :: v
    ! real(kind=b2o_double) :: hook_handle
    ! character(len=*), parameter :: hook_label = "b2o_get_int"

    ! if (lhook) call dr_hook(hook_label, 0, hook_handle)

    value = ODB_MISSING_INT

    f = 0
    if (present(offset)) then
        f = offset
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    g = 1
    if (present(group)) then
        g = group
    end if

    index = b2o_search(handle, descriptor, r, f, g)

    if (index /= 0) then
        v = handle%unboxed_values(index)
        value = nint(min(v, real(ODB_MISSING_INT, kind=b2o_double)))
    end if

    ! if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

function b2o_get_real(handle, descriptor, offset, rank, group) result(value)

    use b2o_internal, ignore => b2o_get_real

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int), intent(in), optional :: group
    real(kind=b2o_double) :: value

    integer(kind=b2o_int) :: index
    integer(kind=b2o_int) :: f, r, g
    ! real(kind=b2o_double) :: hook_handle
    ! character(len=*), parameter :: hook_label = "b2o_get_real"

    ! if (lhook) call dr_hook(hook_label, 0, hook_handle)

    value = ODB_MISSING_REAL

    f = 0
    if (present(offset)) then
        f = offset
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    g = 1
    if (present(group)) then
        g = group
    end if

    index = b2o_search(handle, descriptor, r, f, g)

    if (index /= 0) then
        value = handle%unboxed_values(index)
        if (abs(value - BUFR_MISSING_REAL) / BUFR_MISSING_REAL < 1.d-03) then
            value = ODB_MISSING_REAL
        end if
    end if

    ! if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_get_string(handle, descriptor, value)

    use b2o_internal, ignore => b2o_get_string
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    character(len=*), intent(out) :: value
    integer(kind=b2o_int) :: index

    value = "        "
    index = b2o_search(handle, descriptor, 1, 0, 1)

    if (index /= 0) then
        index = int(handle%unboxed_values(index)) / 1000
        value = handle%cvals(index)
    end if

end subroutine

subroutine b2o_get_units(handle, descriptor, units, offset, rank)

    use b2o_internal, ignore => b2o_get_units
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    character(len=*), intent(out) :: units
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int) :: index, f, r

    units = ""

    f = 0
    if (present(offset)) then
        f = offset
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    index = b2o_search(handle, descriptor, r, f, 1)

    if (index /= 0) then
        units = handle%expanded_units(index - 6)
    end if

end subroutine

function b2o_has_group(handle, id) result(has_group)

    use b2o_common
    implicit none
    type(b2o_handle_t), intent(in), target :: handle
    integer(kind=b2o_int), intent(in) :: id
    logical :: has_group

    has_group = handle%kapp >= id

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
    integer(kind=b2o_int) :: i, j, k

    group = 0

    do i = 2, handle%kapp
        j = (i-1) * handle%klen + 1
        if (handle%unboxed_descriptors(j) == operator) then
            if (present(index).and.present(value)) then
                k = (i-1) * handle%klen + index
                if (nint(handle%unboxed_values(k)) == value) then
                    group = i
                end if
            else
                group = i
            end if
        end if
        if (group > 0) then
            if (.not.present(last)) exit
            if (.not.last) exit
        end if
    end do

end function

function b2o_get_datetime(handle, date, time, rank) result(success)

    use b2o_internal, ignore => b2o_get_datetime
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(out) :: date
    integer(kind=b2o_int), intent(out) :: time
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: success
    integer(kind=b2o_int) :: r
    integer(kind=b2o_int) :: year, month, day
    integer(kind=b2o_int) :: hour, minute, second
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_get_datetime"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    success = .true.

    r = 1
    if (present(rank)) then
        r = rank
    end if

    if (b2o_any_missing(handle, (/004001, 004002, 004003/), rank=r)) then
        call b2o_log(handle, B2O_WARNING, "Date not complete")
        success = .false.
    end if

    date = ODB_MISSING_INT

    if (success) then
        year = b2o_get_int(handle, 004001, rank=r)
        month = b2o_get_int(handle, 004002, rank=r)
        day = b2o_get_int(handle, 004003, rank=r)
        date = year * 10000 + month * 100 + day
    end if

    if (b2o_any_missing(handle, (/004004, 004005/), rank=r)) then
        call b2o_log(handle, B2O_WARNING, "Time not complete")
        success = .false.
    end if

    second = 0

    if (.not.b2o_is_missing(handle, 004006, rank=r)) then
        second = nint(min(59.d0, b2o_get_real(handle, 004006, rank=r)))
    end if

    time = ODB_MISSING_INT

    if (success) then
        hour = b2o_get_int(handle, 004004, rank=r)
        minute = b2o_get_int(handle, 004005, rank=r)
        time = hour * 10000 + minute * 100 + second
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)
    
end function

function b2o_get_location(handle, lat, lon, rdbflag, rank) result(success)

    use b2o_internal, ignore => b2o_get_location
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    real(kind=b2o_double), intent(out) :: lat
    real(kind=b2o_double), intent(out) :: lon
    integer(kind=b2o_int), intent(inout), optional :: rdbflag
    integer(kind=b2o_int), intent(in), optional :: rank
    logical :: success
    integer(kind=b2o_int) :: d_lat, d_lon, r
    character(len=128) :: message
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_get_location"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    lat = ODB_MISSING_REAL
    lon = ODB_MISSING_REAL
    success = .true.

    r = 1
    if (present(rank)) then
        r = rank
    end if

    if (b2o_all_present(handle, (/005002, 006002/), rank=r)) then
        d_lat = 005002; d_lon = 006002
    else if (b2o_all_present(handle, (/005001, 006001/), rank=r)) then
        d_lat = 005001; d_lon = 006001
    else
        ! call b2o_log(handle, B2O_DEBUG, "Latitude/longitude descriptors not found")
        success = .false.
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    lat = b2o_get_real(handle, d_lat, rank=r)
    lon = b2o_get_real(handle, d_lon, rank=r)

    if (any((/lat, lon/) .eq. ODB_MISSING_REAL)) then
        call b2o_log(handle, B2O_WARNING, "Latitude/longitude value is missing")
        success = .false.
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    lat = b2o_round(lat)
    lon = b2o_round(lon)

    if (present(rdbflag)) then
        call b2o_get_rdbflag(handle, d_lat, 27, rdbflag)
        call b2o_get_rdbflag(handle, d_lon, 21, rdbflag)
    end if

    if (lat < -90.d0 .or. lat > 90.d0) then
        write (message, *) "Latitude value out of range (-90, 90): ", lat
        call b2o_log(handle, B2O_WARNING, message)
        success = .false.
    endif

    if (lon < -180.d0 .or. lon > 180.d0) then
        write (message, *) "Longitude value out of range (-180, 180): ", lon
        call b2o_log(handle, B2O_WARNING, message)
        success = .false.
    endif

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_get_rdbflag(handle, descriptor, skip, rdbflag, offset, rank)

    use b2o_internal, ignore => b2o_get_rdbflag
    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: skip
    integer(kind=b2o_int), intent(inout) :: rdbflag
    integer(kind=b2o_int), intent(in), optional :: offset
    integer(kind=b2o_int), intent(in), optional :: rank
    real(kind=b2o_double) :: confidence
    integer(kind=b2o_int) :: quality
    integer(kind=b2o_int) :: f, r, g
    real(kind=b2o_double) :: hook_handle
    character(len=64) :: message
    character(len=*), parameter :: hook_label = "b2o_get_rdbflag"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    if (descriptor == 0) then
      if (lhook) call dr_hook(hook_label, 1, hook_handle)
      return
    end if

    g = b2o_find_group(handle, 222000)

    if (g /= 2) then
      if (lhook) call dr_hook(hook_label, 1, hook_handle)
      return
    end if

    f = 0
    if (present(offset)) then
        f = offset
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    quality = 0
    confidence = b2o_get_real(handle, descriptor, offset=f, rank=r, group=g)

         if (confidence > 69 .and. confidence <= 100) then ; quality = 0
    else if (confidence > 46 .and. confidence <=  69) then ; quality = 1
    else if (confidence > 23 .and. confidence <=  46) then ; quality = 2
    else if (confidence >= 0 .and. confidence <=  23) then ; quality = 3
    else if (confidence /= ODB_MISSING_REAL) then
        write(message, "(a,f0.0)") "Unexpected confidence value: ", confidence
        call b2o_log(handle, B2O_WARNING, message)
    end  if

    call b2o_set_bits(rdbflag, quality, skip, 2)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

function b2o_search(handle, descriptor, rank, offset, group) result(index)

    use b2o_internal, ignore => b2o_search

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: rank
    integer(kind=b2o_int), intent(in) :: offset
    integer(kind=b2o_int), intent(in) :: group
    integer(kind=b2o_int) :: index
    integer(kind=b2o_int) :: i, r

    r = 0
    index = 0

    if (descriptor == 0 .or. group > handle%kapp .or. group < 1) return

    do i = 1, handle%kbox
        if (handle%unboxed_descriptors(i) == descriptor) then
            r = r + 1
            if (r == rank) then
                index = i
                exit
            end if
        end if
    end do

    index = index + (group-1) * handle%klen + offset

end function
