module b2o_get

use b2o_accessor
use b2o_common
use b2o_handle
use b2o_log_mod
use b2o_utility

use eccodes

implicit none

interface b2o_get_array
    module procedure b2o_get_int_array
    module procedure b2o_get_real_array
end interface

contains

function b2o_is_missing(handle, key, rank) result(missing)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    logical :: missing
    integer(b2o_int) :: r

    r = 1
    if (present(rank)) then
        r = rank
    end if

    missing = b2o_get_real(handle, key, rank=r) .eq. ODB_MISSING_REAL

end function

function b2o_is_defined(handle, key, rank)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    logical :: b2o_is_defined
    integer(b2o_int) :: r

    r = 1
    if (present(rank)) then
        r = rank
    end if

    b2o_is_defined = handle%accessor%is_defined(handle%bufr_id, handle%subset_number, key, r)

end function

function b2o_which_defined(handle, keys, which, rank) result(found)

    type(b2o_handle_t), intent(in):: handle
    character(len=*), intent(in) :: keys(:)
    character(len=*), intent(inout) :: which
    integer(b2o_int), intent(in), optional :: rank
    logical :: found
    integer(b2o_int) :: i, r
    character(len=128) :: message

    r = 1
    if (present(rank)) then
        r = rank
    end if

    found = .false.

    do i = 1, size(keys)
        if (b2o_is_defined(handle, keys(i), rank=r)) then
            if (.not.found) then
                found = .true.
                which = keys(i)
            else
                write (message, "(a,a,' vs ',a)") "Found conflicting keys: ", &
                  & trim(which), trim(keys(i))
                call b2o_log(handle, B2O_ERROR, message)
                found = .false.
                exit
            end if
        end if
    end do

end function

function b2o_get_int(handle, key, rank, default) result(value)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    integer(b2o_int), intent(in), optional :: default
    integer(b2o_int) :: value, default_value
    integer(b2o_int) :: r

    default_value = ODB_MISSING_INT
    if (present(default)) then
        default_value = default
    end if

    if (len_trim(key) == 0) then
        value = default_value
        return
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    value = handle%accessor%get_int(handle%bufr_id, handle%subset_number, key, r)

    if (value == CODES_MISSING_LONG) then
        value = default_value
    end if

end function

function b2o_get_int_if_defined(handle, key, rank, default) result(value)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    integer(b2o_int), intent(in), optional :: default
    integer(b2o_int) :: value
    integer(b2o_int) :: r, d

    r = 1
    if (present(rank)) then
        r = rank
    end if

    d = ODB_MISSING_INT
    if (present(default)) then
        d = default
    end if

    value = d

    if (b2o_is_defined(handle, key, rank=r)) then
        value = b2o_get_int(handle, key, rank=r, default=d)
    end if

end function

recursive function b2o_get_real(handle, key, rank, default, nesting) result(value)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    real(b2o_double), intent(in), optional :: default
    integer(b2o_int), intent(in), optional :: nesting
    real(b2o_double) :: value, default_value
    integer(b2o_int) :: r, a, i
    character(len=B2O_MAX_KEY_LEN) :: path, attribute

    default_value = ODB_MISSING_REAL
    if (present(default)) then
        default_value = default
    end if

    if (len_trim(key) == 0) then
        value = default_value
        return
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    if (present(nesting)) then
        a = index(key, "->") ! find attribute position within the key
        if (a == 0) then
            call b2o_log(handle, B2O_ERROR, "Key '" // trim(key) // "' has no attribute")
            call b2o_exit(B2O_VALUE_ERROR)
        end if
        attribute = key(a+2:)
        if (nesting >= 0) then
            path = key
            do i = 1, nesting
                path = trim(path) // "->" // attribute
            end do
            value = b2o_get_real(handle, path, rank=r)
            return
        else if (nesting == -1) then ! find the last nested attribute
            path = key
            do while (b2o_is_defined(handle, trim(path) // "->" // attribute, rank=r))
                path = trim(path) // "->" // attribute
            end do
            value = b2o_get_real(handle, path, rank=r)
            return
        else
            call b2o_log(handle, B2O_ERROR, "Invalid nesting level")
            call b2o_exit(B2O_VALUE_ERROR)
        end if
    end if

    value = handle%accessor%get_real(handle%bufr_id, handle%subset_number, key, r)

    if (value == CODES_MISSING_DOUBLE) then
        value = default_value
    end if

end function

function b2o_get_real_if_defined(handle, key, rank, default) result(value)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in), optional :: rank
    real(b2o_double), intent(in), optional :: default
    real(b2o_double) :: value, d
    integer(b2o_int) :: r

    r = 1
    if (present(rank)) then
        r = rank
    end if

    d = ODB_MISSING_REAL
    if (present(default)) then
        d = default
    end if

    value = d

    if (b2o_is_defined(handle, key, rank=r)) then
        value = b2o_get_real(handle, key, rank=r, default=d)
    end if

end function

subroutine b2o_get_string(handle, key, value)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    character(len=*), intent(out) :: value

    call handle%accessor%get_string(handle%bufr_id, handle%subset_number, key, value)

end subroutine

function b2o_get_date(handle, rank) result(date)

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(in), optional :: rank
    integer(b2o_int) :: date
    integer(b2o_int) :: r, year, month, day

    r = 1
    if (present(rank)) then
        r = rank
    end if

    date   = ODB_MISSING_INT
    year   = b2o_get_int(handle, "year",   rank=r)
    month  = b2o_get_int(handle, "month",  rank=r)
    day    = b2o_get_int(handle, "day",    rank=r)

    if (any((/year, month, day/) .eq. ODB_MISSING_INT)) then
        call b2o_log(handle, B2O_WARNING, "Found missing year/month/day value")
        return
    end if

    date = year * 10000 + month * 100 + day

end function

function b2o_get_time(handle, rank) result(time)

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(in), optional :: rank
    integer(b2o_int) :: time
    integer(b2o_int) :: r, hour, minute, second
    real(b2o_double) :: d_second

    r = 1
    if (present(rank)) then
        r = rank
    end if

    time   = ODB_MISSING_INT
    hour   = b2o_get_int(handle, "hour",   rank=r)
    minute = b2o_get_int(handle, "minute", rank=r)

    d_second = b2o_get_real_if_defined(handle, "second", rank=r, default=0.d0)
    second = nint(min(59.d0, d_second))

    if (any((/hour, minute/) .eq. ODB_MISSING_INT)) then
        call b2o_log(handle, B2O_WARNING, "Found missing hour/minute value")
        return
    end if

    time = hour * 10000 + minute * 100 + second

end function

function b2o_get_lat(handle, rdbflag, rank) result(lat)

    use b2o_utility, only : b2o_round

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(inout), optional :: rdbflag
    integer(b2o_int), intent(in), optional :: rank
    real(b2o_double) :: lat
    integer(b2o_int) :: r

    r = 1
    if (present(rank)) then
        r = rank
    end if

    lat = b2o_get_real_if_defined(handle, "latitude", rank=r)
    lat = b2o_round(lat)

    if (present(rdbflag)) then
        rdbflag = b2o_get_rdbflag(handle, "latitude", 27, rdbflag)
    end if

end function

function b2o_get_lon(handle, rdbflag, rank) result(lon)

    use b2o_utility, only : b2o_round

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(inout), optional :: rdbflag
    integer(b2o_int), intent(in), optional :: rank
    real(b2o_double) :: lon
    integer(b2o_int) :: r

    lon = ODB_MISSING_REAL

    r = 1
    if (present(rank)) then
        r = rank
    end if

    lon = b2o_get_real_if_defined(handle, "longitude", rank=r)
    lon = b2o_round(lon)

    if (present(rdbflag)) then
        rdbflag = b2o_get_rdbflag(handle, "longitude", 21, rdbflag)
    end if

end function

function b2o_get_rdbflag(handle, key, skip, rdbflag, rank)

    use b2o_utility, only : b2o_set_bits

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in) :: skip
    integer(b2o_int), intent(in) :: rdbflag
    integer(b2o_int), intent(in), optional :: rank
    real(b2o_double) :: b2o_get_rdbflag
    real(b2o_double) :: confidence
    integer(b2o_int) :: quality
    integer(b2o_int) :: r
    real(b2o_double) :: hook_handle
    character(len=64) :: message

    if (len_trim(key) == 0) then
        b2o_get_rdbflag = rdbflag
        return
    end if

    r = 1
    if (present(rank)) then
        r = rank
    end if

    quality = 0
    confidence = ODB_MISSING_REAL

    if (b2o_is_defined(handle, trim(key) // "->percentConfidence", rank=r)) then
        confidence = b2o_get_real(handle, trim(key) // "->percentConfidence", rank=r)
    end if

         if (confidence > 69 .and. confidence <= 100) then ; quality = 0
    else if (confidence > 46 .and. confidence <=  69) then ; quality = 1
    else if (confidence > 23 .and. confidence <=  46) then ; quality = 2
    else if (confidence >= 0 .and. confidence <=  23) then ; quality = 3
    else if (confidence /= ODB_MISSING_REAL) then
        write(message, "(a,f0.0)") "Unexpected confidence value: ", confidence
        call b2o_log(handle, B2O_WARNING, message)
    end  if

    b2o_get_rdbflag = b2o_set_bits(quality, skip, 2, rdbflag)

end function

function b2o_get_station_id(handle, status) result (station_id)

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(out) :: status
    character(len=8) :: station_id
    integer(b2o_int) :: blockNumber, stationNumber

    station_id = "        "
    status = B2O_SUCCESS

    blockNumber = b2o_get_int(handle, "blockNumber")
    stationNumber = b2o_get_int(handle, "stationNumber")

    if (any((/blockNumber, stationNumber/) == ODB_MISSING_INT)) then
        call b2o_log(handle, B2O_WARNING, "Missing block number or station number")
        status = B2O_SKIP_MESSAGE
        return
    end if

    if (blockNumber < 0 .or. blockNumber > 99) then
        call b2o_log(handle, B2O_WARNING, "Invalid block number")
        status = B2O_SKIP_MESSAGE
        return
    end if

    if (stationNumber < 0 .or. stationNumber > 999) then
        call b2o_log(handle, B2O_WARNING, "Invalid station number")
        status = B2O_SKIP_MESSAGE
        return
    end if

    write (station_id, "(i5.5)") blockNumber * 1000 + stationNumber

end function

subroutine b2o_get_int_array(handle, key, values, n)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(out), allocatable :: values(:)
    integer(b2o_int), intent(in), optional :: n

    call codes_get_int_array(handle%bufr_id, key, values)
    where (values(:) == CODES_MISSING_LONG) values(:) = ODB_MISSING_INT

    if (present(n)) then
        if (size(values) > n) then
            call b2o_resize(values, n)
        else if (size(values) < n) then
            call b2o_log(handle, B2O_ERROR, "Unexpected number of " // trim(key) // " values")
            call b2o_exit(1)
        end if
    end if

end subroutine

subroutine b2o_get_real_array(handle, key, values, n)

    type(b2o_handle_t), intent(in) :: handle
    character(len=*), intent(in) :: key
    real(b2o_double), intent(out), allocatable :: values(:)
    integer(b2o_int), intent(in), optional :: n

    call codes_get_real8_array(handle%bufr_id, key, values)
    where (values(:) == CODES_MISSING_DOUBLE) values(:) = ODB_MISSING_REAL

    ! Allow to get an exact number of values - sometimes there can be more
    ! values for the given key than desired (e.g. pressure level of TEMP wind shear).

    if (present(n)) then
        if (size(values) > n) then
            call b2o_resize(values, n)
        else if (size(values) < n) then
            call b2o_log(handle, B2O_ERROR, "Unexpected number of " // trim(key) // " values")
            call b2o_exit(1)
        end if
    end if

end subroutine

end module b2o_get
