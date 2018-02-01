module b2o_utility

    use b2o_common

    implicit none

interface

    subroutine b2o_solar_azimuth(date, time, lat, lon, azimuth) &
        & bind(c, name="codb_solar_azimuth_")
        use, intrinsic :: iso_c_binding
        real(c_double), intent(in)  :: date, time, lat, lon
        real(c_double), intent(out) :: azimuth
    end subroutine

    subroutine b2o_solar_zenith(date, time, lat, lon, zenith) &
        & bind(c, name="codb_solar_zenith_")
        use, intrinsic :: iso_c_binding
        real(c_double), intent(in)  :: date, time, lat, lon
        real(c_double), intent(out) :: zenith
    end subroutine

    subroutine secdiff(year1, month1, day1, hour1, min1, sec1, &
        & year2, month2, day2, hour2, min2, sec2, seconds, iret) &
        & bind(c, name="secdiff") ! from eclib.h
        use, intrinsic :: iso_c_binding
        integer(c_int), intent(in) :: year1, month1, day1, hour1, min1, sec1
        integer(c_int), intent(in) :: year2, month2, day2, hour2, min2, sec2
        integer(c_int), intent(out) :: seconds, iret
    end subroutine

    subroutine secincr(year, month, day, hour, min, sec, seconds, &
        & new_year, new_month, new_day, new_hour, new_min, new_sec, iret) &
        & bind(c, name="secincr") ! from eclib.h
        use, intrinsic :: iso_c_binding
        integer(c_int), intent(in) :: year, month, day, hour, min, sec, seconds
        integer(c_int), intent(out) :: new_year, new_month, new_day, new_hour, new_min, new_sec, iret
    end subroutine

end interface

interface b2o_resize
    module procedure b2o_resize_int
    module procedure b2o_resize_real
end interface

contains

subroutine b2o_time_inc(date, time, seconds, new_date, new_time)

    ! Increments date/time by the given number of seconds.

    integer(b2o_int), value :: date, time, seconds
    integer(b2o_int), intent(out) :: new_date, new_time
    integer(b2o_int) :: year, month, day, hour, minute, second, iret

    call secincr(date / 10000, mod(date, 10000) / 100, mod(date, 100), &
               & time / 10000, mod(time / 100, 100),   mod(time, 100), seconds, &
               & year, month, day, hour, minute, second, iret)

    new_date = year * 10000 + month * 100 + day
    new_time = hour * 10000 + minute * 100 + second

end subroutine

function b2o_time_diff(date1, time1, date2, time2) result (seconds)

    ! Returns time difference (in seconds) between two date/times.

    integer(b2o_int), intent(in) :: date1, time1, date2, time2
    integer(b2o_int) :: seconds, iret

    call secdiff(date1 / 10000, mod(date1, 10000) / 100, mod(date1, 100), &
               & time1 / 10000, mod(time1 / 100, 100),   mod(time1, 100), &
               & date2 / 10000, mod(date2, 10000) / 100, mod(date2, 100), &
               & time2 / 10000, mod(time2 / 100, 100),   mod(time2, 100), &
               & seconds, iret)
end function

elemental function b2o_round(x)

    real(b2o_double), intent(in) :: x
    real(b2o_double) :: b2o_round
    real(b2o_double), parameter :: xround = 100000

    b2o_round = x

    if (x /= ODB_MISSING_REAL) then
        if (abs(x) < 10000000) then
            b2o_round = (anint(xround * x)) / xround
        end if
    end if

end function

subroutine b2o_locf(array, default)

    ! Fills missing values in an array with last occurrences carried forward.

    real(b2o_double), intent(inout) :: array(:)
    real(b2o_double), intent(in) :: default
    real(b2o_double) :: last
    integer(b2o_int) :: i

    last = default

    if (size(array) > 0) then
        if (array(1) /= ODB_MISSING_REAL) then
            last = array(1)
        end if
    end if

    do i = 1, size(array)
        if (array(i) /= ODB_MISSING_REAL) then
            last = array(i)
        else
            array(i) = last
        end if
    end do

end subroutine

pure function b2o_find_if_not(f, array, not_found) result(value)

    ! Returns first element of an array that satisfies the predicate f,
    ! otherwise returns not_found.

    interface
        logical pure function f(x)
            import b2o_double
            real(b2o_double), intent(in) :: x
        end function
    end interface

    real(b2o_double), intent(in) :: array(:), not_found
    real(b2o_double) :: value
    integer(b2o_int) :: i

    value = not_found

    do i = 1, size(array)
        if (.not.f(array(i))) then
            value = array(i)
            exit
        end if
    end do

end function

pure function b2o_is_missing_real(x) result(is_missing)

    real(b2o_double), intent(in) :: x
    logical :: is_missing

    is_missing = (x == ODB_MISSING_REAL)

end function

pure function b2o_get_bits(source, skip, width)

    integer(b2o_int), intent(in) :: source
    integer(b2o_int), intent(in) :: skip
    integer(b2o_int), intent(in) :: width
    integer(b2o_int) :: b2o_get_bits
    integer(b2o_int) :: offset, select_mask

    offset = 32 - (skip + width)
    select_mask = ishft(ishft(not(0), width-32), offset)
    b2o_get_bits = ishft(iand(source, select_mask), -offset)

end function

pure function b2o_set_bits(source, skip, width, target)

    integer(b2o_int), intent(in) :: source
    integer(b2o_int), intent(in) :: skip
    integer(b2o_int), intent(in) :: width
    integer(b2o_int), intent(in), optional :: target
    integer(b2o_int) :: b2o_set_bits
    integer(b2o_int) :: dest, offset, erase_mask

    dest = 0
    if (present(target)) then
        dest = target
    end if

    offset = 32 - (skip + width)
    erase_mask = not(ishft(ishft(not(0), width-32), offset))
    b2o_set_bits = ior(iand(dest, erase_mask), ishft(source, offset))

end function

pure function b2o_any_bits(bitfield, skip, width)

    integer(b2o_int), intent(in) :: bitfield
    integer(b2o_int), intent(in) :: skip
    integer(b2o_int), intent(in) :: width
    integer(b2o_int) :: offset, select_mask
    logical :: b2o_any_bits

    offset = 32 - (skip + width)
    select_mask = ishft(ishft(not(0), width-32), offset)
    b2o_any_bits = iand(bitfield, select_mask) /= 0

end function

!> Computes pressure (hPa) from height (m) using ICAO standard atmosphere.
!> @author Milan Dragosavac

elemental function b2o_compute_pressure(h) result(p)

    real(b2o_double), intent(in) :: h
    real(b2o_double) :: p, y
    real(b2o_double), parameter :: a = 5.252368255329d0
    real(b2o_double), parameter :: b = 44330.769230769d0
    real(b2o_double), parameter :: c = 0.000157583169442d0
    real(b2o_double), parameter :: ptro = 226.547172d0
    real(b2o_double), parameter :: po = 1013.25d0

    if (h == ODB_MISSING_REAL) then
        p =  ODB_MISSING_REAL
    else if (h > 11000.d0) then
        y = -c * (h - 11000.d0)
        p = ptro * exp(y)
    else
        y = 1.d0 - h / b
        p = po * (y**a)
    endif

end function

!> Computes geopotential from geometric height (m).

function b2o_compute_geopotential(h, lat) result(z)

    real(b2o_double), intent(in) :: h
    real(b2o_double), value :: lat
    real(b2o_double) :: z, r, phi2
    real(b2o_double), parameter :: pi = acos(-1.d0)
    real(b2o_double), parameter :: radians = pi / 180.d0
    real(b2o_double), parameter :: phi45 = sin(45.d0 * radians)

    if (any((/h, lat/) .eq. ODB_MISSING_REAL)) then
        z = ODB_MISSING_REAL
        return
    end if

    lat = lat * radians
    phi2 = sin(lat) * sin(lat)
    r = 6378.137d3 / (1.006803d0 - 0.006706d0 * phi2)
    z = gamma(phi2) / gamma(phi45**2) * (r * h) / (r + h) * B2O_GRAVITY

contains

    elemental function gamma(phi2)
        real(b2o_double), intent(in) :: phi2
        real(b2o_double) :: gamma
        gamma = 9.780325d0 * (1 + 0.00193185d0 * phi2) / sqrt(1 - 0.00669435d0 * phi2)
    end function

end function

!> Converts BUFR flag table 008001 to ODB analysis flag.
!> @author Milan Dragosavac

elemental function b2o_flag_8001(pressure, flag)

    real(b2o_double), intent(in) :: pressure
    integer(b2o_int), intent(in) :: flag
    integer(b2o_int) :: b2o_flag_8001

    integer(b2o_int) :: val
    integer(b2o_int) :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
    integer(b2o_int) :: b_std

    if (pressure == ODB_MISSING_REAL .or. flag == ODB_MISSING_INT) then
        b2o_flag_8001 = 0
        return
    end if

    val = 0

    b_surface = b2o_get_bits(flag, 25, 1)
    b_std     = b2o_get_bits(flag, 26, 1)
    b_trop    = b2o_get_bits(flag, 27, 1)
    b_maxw    = b2o_get_bits(flag, 28, 1)
    b_sign_t  = b2o_get_bits(flag, 29, 1)
    b_sign_w  = b2o_get_bits(flag, 30, 1)

    val = ior(val, b2o_set_bits(b_sign_t,  23, 1))
    val = ior(val, b2o_set_bits(b_sign_w,  24, 1))
    val = ior(val, b2o_set_bits(b_surface, 25, 1))

    if (pressure >= 10000.0_B2O_DOUBLE) then
        if (b_std == 1) then
            val = ior(val, b2o_set_bits(b_std, 26, 1))
        else
            b_std = 1
            val = ior(val, b2o_set_bits(b_std, 27, 1))
        end if
    else
        if (b_std == 1) then
            val = ior(val, b2o_set_bits(b_std, 28, 1))
        else
            b_std = 1
            val = ior(val, b2o_set_bits(b_std, 29, 1))
        end if
    end if

    val = ior(val, b2o_set_bits(b_trop, 30, 1))
    val = ior(val, b2o_set_bits(b_maxw, 31, 1))

    b2o_flag_8001 = val

end function

!> Converts BUFR flag table 008042 to ODB analysis flag.
!> @author M. Dragosavac

elemental function b2o_flag_8042(pressure, flag)

    real(b2o_double), intent(in) :: pressure
    integer(b2o_int), intent(in) :: flag
    integer(b2o_int) :: b2o_flag_8042

    integer(b2o_int) :: val
    integer(b2o_int) :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
    integer(b2o_int) :: b_std

    if (pressure == ODB_MISSING_REAL .or. flag == ODB_MISSING_INT) then
        b2o_flag_8042 = 0
        return
    end if

    val = 0

    b_surface = b2o_get_bits(flag, 14, 1)
    b_std     = b2o_get_bits(flag, 15, 1)
    b_trop    = b2o_get_bits(flag, 16, 1)
    b_maxw    = b2o_get_bits(flag, 17, 1)
    b_sign_t  = b2o_get_bits(flag, 18, 1)
    b_sign_w  = b2o_get_bits(flag, 19, 1)

    val = ior(val, b2o_set_bits(b_sign_t,  23, 1))
    val = ior(val, b2o_set_bits(b_sign_w,  24, 1))
    val = ior(val, b2o_set_bits(b_surface, 25, 1))

    if (pressure >= 10000.0_B2O_DOUBLE) then
        if (b_std == 1) then
            val = ior(val, b2o_set_bits(b_std, 26, 1))
        else
            b_std = 1
            val = ior(val, b2o_set_bits(b_std, 27, 1))
        end if
    else
        if (b_std == 1) then
            val = ior(val, b2o_set_bits(b_std, 28, 1))
        else
            b_std = 1
            val = ior(val, b2o_set_bits(b_std, 29, 1))
        end if
    end if

    val = ior(val, b2o_set_bits(b_trop, 30, 1))
    val = ior(val, b2o_set_bits(b_maxw, 31, 1))

    b2o_flag_8042 = val

end function

subroutine b2o_resize_int(array, n)

    integer(b2o_int), intent(inout), allocatable :: array(:)
    integer(b2o_int), intent(in) :: n
    integer(b2o_int), allocatable :: temporary(:)

    if (.not.allocated(array)) then
        allocate(array(n))
    else if (size(array) /= n) then
        allocate(temporary(size(array)))
        temporary(:) = array(:)
        deallocate(array)
        allocate(array(n))
        if (size(temporary) > n) then
            array(:) = temporary(:n)
        else
            array(:size(temporary)) = temporary(:)
        end if
    end if

end subroutine

subroutine b2o_resize_real(array, n)

    real(b2o_double), intent(inout), allocatable :: array(:)
    integer(b2o_int), intent(in) :: n
    real(b2o_double), allocatable :: temporary(:)

    if (.not.allocated(array)) then
        allocate(array(n))
    else if (size(array) /= n) then
        allocate(temporary(size(array)))
        temporary(:) = array(:)
        deallocate(array)
        allocate(array(n))
        if (size(temporary) > n) then
            array(:) = temporary(:n)
        else
            array(:size(temporary)) = temporary(:)
        end if
    end if

end subroutine

function b2o_find_free_unit() result(unit)

    integer(b2o_int) :: unit
    logical :: exist, opened

    do unit = 99, 7, -1
        inquire(unit=unit, exist=exist, opened=opened)
        if (exist.and..not.opened) return
    end do

    unit = -1

end function

subroutine b2o_setenv(name, value)

    use, intrinsic :: iso_c_binding

    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: value
    character(kind=c_char) :: c_name(128)
    character(kind=c_char) :: c_value(1024)
    integer(c_int) :: c_overwrite = 1

    interface ! for setenv function from stdlib.h
        subroutine c_setenv(c_name, c_value, c_overwrite) bind(c, name="setenv")
            use, intrinsic :: iso_c_binding
            character(kind=c_char), dimension(*) :: c_name
            character(kind=c_char), dimension(*) :: c_value
            integer(c_int), value :: c_overwrite
        end subroutine
    end interface

    call f_c_string(name, c_name, size(c_name))
    call f_c_string(value, c_value, size(c_value))
    call c_setenv(c_name, c_value, c_overwrite)

end subroutine

subroutine c_f_string(c_string, f_string)

    use, intrinsic :: iso_c_binding

    character(kind=c_char), dimension(*), intent(in) :: c_string
    character(len=*), intent(out) :: f_string
    integer :: i

    f_string = ""
    do i = 1, len(f_string)
        if (c_string(i) == c_null_char) exit
        f_string(i:i) = c_string(i)
    end do
    
end subroutine

subroutine f_c_string(f_string, c_string, c_length)

    use, intrinsic :: iso_c_binding

    character(len=*), intent(in) :: f_string
    character(kind=c_char), dimension(*), intent(out) :: c_string
    integer(b2o_int), intent(in) :: c_length
    integer :: i, last

    last = min(len_trim(f_string), c_length-1)
    do i = 1, last
        c_string(i) = f_string(i:i)
    end do
    c_string(last+1) = c_null_char
    
end subroutine

end module b2o_utility
