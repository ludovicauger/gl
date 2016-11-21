function b2o_round(x)

    use b2o_common

    implicit none
    real(kind=b2o_double), intent(in) :: x
    real(kind=b2o_double) :: b2o_round
    real(kind=b2o_double), parameter :: xround = 100000 

    if (abs(x) < 10000000) then 
        b2o_round = (anint(xround * x)) / xround
    else
        b2o_round = x
    endif

end function

subroutine b2o_get_bits(source, dest, skip, width)

    implicit none
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(out) :: dest
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    integer(kind=4) :: offset, select_mask

    offset = 32 - (skip + width)
    select_mask = ishft(ishft(not(0), width-32), offset)
    dest = ishft(and(source, select_mask), -offset)

end subroutine

subroutine b2o_set_bits(dest, source, skip, width)

    implicit none
    integer(kind=4), intent(inout) :: dest
    integer(kind=4), intent(in) :: source
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    integer(kind=4) :: offset, erase_mask

    offset = 32 - (skip + width)
    erase_mask = not(ishft(ishft(not(0), width-32), offset))
    dest = or(and(dest, erase_mask), ishft(source, offset))

end subroutine

function b2o_any_bits(bitfield, skip, width)

    implicit none
    integer(kind=4), intent(in) :: bitfield
    integer(kind=4), intent(in) :: skip
    integer(kind=4), intent(in) :: width
    integer(kind=4) :: offset, select_mask
    logical :: b2o_any_bits

    offset = 32 - (skip + width)
    select_mask = ishft(ishft(not(0), width-32), offset)
    b2o_any_bits = and(bitfield, select_mask) /= 0

end function

function b2o_get_sounding_level(handle, rank) result(level)

    use b2o_internal, ignore => b2o_get_sounding_level
    use b2o_common, only : B2O_GRAVITY

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in), optional :: rank
    integer(kind=b2o_int) :: level
    integer(kind=b2o_int) :: r, s, d_significance, d_geopotential
    real(kind=b2o_double) :: z, p
    character(len=16) :: units

    level = 0

    r = 1; if (present(rank)) r = rank

    if (.not.b2o_which_present(handle, (/008001, 008042/), d_significance, rank=r)) then
        return ! significance field is not present
    else if (b2o_is_missing(handle, d_significance)) then
        return ! significance has missing value
    end if

    s = b2o_get_int(handle, d_significance, rank=r)

    if (b2o_is_missing(handle, 007004, rank=r)) then
        
        ! Look for geopotential or geopotential height and convert it to
        ! pressure using ICAO standard atmosphere.

        if (b2o_which_present(handle, (/010003, 010009, 007009/), d_geopotential, rank=r)) then

            z = b2o_get_real(handle, d_geopotential, rank=r)
            if (z == ODB_MISSING_REAL) return
            call b2o_get_units(handle, d_geopotential, units, rank=r)
            if (trim(units) == "M2S-2".or.trim(units) == "M**2/S**2") then
                z = z / B2O_GRAVITY
            else if (trim(units) /= "GPM") then
                call b2o_log(handle, B2O_WARNING, "Unexpected units: " // trim(units))
                return
            end if
            p = b2o_compute_pressure(z) * 100.d0
        else
            return
        end if
    else
        p = b2o_get_real(handle, 007004, rank=r)
    end if

    select case (d_significance)
    case (008001) ; level = b2o_f008001(p, s)
    case (008042) ; level = b2o_f008042(p, s)
    end select

end function

!> Computes pressure (hPa) from height (m) using ICAO standard atmosphere.
!> @author Milan Dragosavac

function b2o_compute_pressure(h) result(p)

    use b2o_internal, ignore => b2o_compute_pressure

    implicit none
    real(kind=b2o_double), intent(in) :: h
    real(kind=b2o_double) :: p, y
    real(kind=b2o_double), parameter :: a = 5.252368255329d0
    real(kind=b2o_double), parameter :: b = 44330.769230769d0
    real(kind=b2o_double), parameter :: c = 0.000157583169442d0
    real(kind=b2o_double), parameter :: ptro = 226.547172d0
    real(kind=b2o_double), parameter :: po = 1013.25d0
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook('b2o_compute_pressure', 0, hook_handle)

    if (h > 11000.d0) then
        y = -c * (h - 11000.d0)
        p = ptro * exp(y)
    else
        y = 1.d0 - h / b
        p = po * (y**a)
    endif

    if (lhook) call dr_hook('b2o_compute_pressure', 1, hook_handle)

end function

!> Computes geopotential from geometric height (m).

function b2o_compute_geopotential(h, lat) result(z)

    use b2o_common

    implicit none
    real(kind=b2o_double), intent(in) :: h
    real(kind=b2o_double), value :: lat
    real(kind=b2o_double) :: z, r, phi2
    real(kind=b2o_double), parameter :: pi = acos(-1.d0)
    real(kind=b2o_double), parameter :: radians = pi / 180.d0
    real(kind=b2o_double), parameter :: phi45 = sin(45.d0 * radians)

    lat = lat * radians
    phi2 = sin(lat) * sin(lat)
    r = 6378.137d3 / (1.006803d0 - 0.006706d0 * phi2)
    z = gamma(phi2) / gamma(phi45**2) * (r * h) / (r + h) * B2O_GRAVITY

contains

function gamma(phi2)
    implicit none
    real(kind=b2o_double) :: phi2
    real(kind=b2o_double) :: gamma
    gamma = 9.780325d0 * (1 + 0.00193185d0 * phi2) / sqrt(1 - 0.00669435d0 * phi2)
end function

end function

!> Converts BUFR flag table 008001 to ODB analysis flag.
!> @author Milan Dragosavac

function b2o_f008001(pressure, flag)

    use b2o_internal, ignore => b2o_f008001
    implicit none
    real(kind=b2o_double), intent(in) :: pressure
    integer(kind=b2o_int), intent(in) :: flag
    integer(kind=b2o_int) :: b2o_f008001

    real(kind=b2o_double) , parameter :: eps = 1.0E-6_B2O_DOUBLE
    integer(kind=b2o_int) :: val
    integer(kind=b2o_int) :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
    integer(kind=b2o_int) :: b_std
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook('b2o_f008001', 0, hook_handle)

    b_surface = 0
    b_sign_t = 0
    b_sign_w = 0
    b_trop = 0
    b_maxw = 0
    b_std = 0
    val = 0

    call b2o_get_bits(flag, b_surface, 25, 1)
    call b2o_get_bits(flag, b_std,     26, 1)
    call b2o_get_bits(flag, b_trop,    27, 1)
    call b2o_get_bits(flag, b_maxw,    28, 1)
    call b2o_get_bits(flag, b_sign_t,  29, 1)
    call b2o_get_bits(flag, b_sign_w,  30, 1)

    call b2o_set_bits(val, b_sign_t,  23, 1)
    call b2o_set_bits(val, b_sign_w,  24, 1)
    call b2o_set_bits(val, b_surface, 25, 1)

    if (abs(pressure - BUFR_MISSING_REAL) > eps) then
        if (pressure >= 10000.0_B2O_DOUBLE) then
            if (b_std == 1) then
                call b2o_set_bits(val, b_std, 26, 1)
            else
                b_std = 1
                call b2o_set_bits(val, b_std, 27, 1)
            end if
        else
            if (b_std == 1) then
                call b2o_set_bits(val, b_std, 28, 1)
            else
                b_std = 1
                call b2o_set_bits(val, b_std, 29, 1)
            end if
        end if
    end if

    call b2o_set_bits(val, b_trop, 30, 1)
    call b2o_set_bits(val, b_maxw, 31, 1)

    b2o_f008001 = val

    if (lhook) call dr_hook('b2o_f008001', 1, hook_handle)

end function

!> Converts BUFR flag table 008042 to ODB analysis flag.
!> @author M. Dragosavac

function b2o_f008042(pressure, flag)

    use b2o_internal, ignore => b2o_f008042
    implicit none
    real(kind=b2o_double), intent(in) :: pressure
    integer(kind=b2o_int), intent(in) :: flag
    integer(kind=b2o_int) :: b2o_f008042

    real(kind=b2o_double) , parameter :: eps = 1.0E-6_B2O_DOUBLE
    integer(kind=b2o_int) :: val
    integer(kind=b2o_int) :: b_surface, b_sign_t, b_sign_w, b_trop, b_maxw
    integer(kind=b2o_int) :: b_std
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook('b2o_f008042', 0, hook_handle)

    b_surface = 0
    b_sign_t = 0
    b_sign_w = 0
    b_trop = 0
    b_maxw = 0
    b_std = 0
    val = 0

    call b2o_get_bits(flag, b_surface, 14, 1)
    call b2o_get_bits(flag, b_std,     15, 1)
    call b2o_get_bits(flag, b_trop,    16, 1)
    call b2o_get_bits(flag, b_maxw,    17, 1)
    call b2o_get_bits(flag, b_sign_t,  18, 1)
    call b2o_get_bits(flag, b_sign_w,  19, 1)

    call b2o_set_bits(val, b_sign_t,  23, 1)
    call b2o_set_bits(val, b_sign_w,  24, 1)
    call b2o_set_bits(val, b_surface, 25, 1)

    if (abs(pressure - BUFR_MISSING_REAL) > eps) then
        if (pressure >= 10000.0_B2O_DOUBLE) then
            if (b_std == 1) then
                call b2o_set_bits(val, b_std, 26, 1)
            else
                b_std = 1
                call b2o_set_bits(val, b_std, 27, 1)
            end if
        else
            if (b_std == 1) then
                call b2o_set_bits(val, b_std, 28, 1)
            else
                b_std = 1
                call b2o_set_bits(val, b_std, 29, 1)
            end if
        end if
    end if

    call b2o_set_bits(val, b_trop, 30, 1)
    call b2o_set_bits(val, b_maxw, 31, 1)

    b2o_f008042 = val

    if (lhook) call dr_hook('b2o_f008042', 1, hook_handle)

end function

function b2o_nint(r) result(n)

    use b2o_common

    implicit none
    real(kind=b2o_double), intent(in) :: r
    integer(kind=b2o_int) :: n

    n = nint(min(r, real(ODB_MISSING_INT, kind=B2O_DOUBLE)))

end function

function b2o_find_free_unit() result(unit)

    use b2o_internal, ignore => b2o_find_free_unit

    implicit none
    integer(kind=b2o_int) :: unit
    logical :: exist, opened

    do unit = 99, 7, -1
        inquire(unit=unit, exist=exist, opened=opened)
        if (exist.and..not.opened) return
    end do

    unit = -1

end function

subroutine b2o_redirect_bufrex_standard_output(unit_)

    use, intrinsic :: iso_c_binding
    use b2o_internal, ignore => b2o_redirect_bufrex_standard_output

    implicit none
    integer(kind=b2o_int), optional, intent(in) :: unit_
    integer(kind=b2o_int) :: unit
    character(len=8) :: f_unit
    real(kind=b2o_double) :: hook_handle
    character(len=64), parameter :: hook_label = &
        & "b2o_redirect_bufrex_standard_output"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    if (.not.present(unit_)) then

        unit = b2o_find_free_unit()

        ! No unit found? Very unlikely, just bail out.
        if (unit < 0) then
            if (lhook) call dr_hook(hook_label, 1, hook_handle)
            return
        end if

        ! Redirect the output to temporary scratch file.
        open(unit, status="scratch")
    else
        unit = unit_
    end if

    ! Convert unit number to C string.
    write(f_unit, "(i0)") unit

    ! Setup the environment.
    call b2o_setenv("STD_OUT", f_unit)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_setenv(name, value)

    use, intrinsic :: iso_c_binding
    use b2o_internal, ignore => b2o_setenv

    implicit none
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: value
    character(kind=c_char) :: c_name(128)
    character(kind=c_char) :: c_value(1024)
    integer(kind=c_int) :: c_overwrite = 1

    interface ! for setenv function from stdlib.h
        subroutine c_setenv(c_name, c_value, c_overwrite) bind(c, name="setenv")
            use, intrinsic :: iso_c_binding
            character(kind=c_char), dimension(*) :: c_name
            character(kind=c_char), dimension(*) :: c_value
            integer(kind=c_int), value :: c_overwrite
        end subroutine
    end interface

    call f_c_string(name, c_name, size(c_name))
    call f_c_string(value, c_value, size(c_value))
    call c_setenv(c_name, c_value, c_overwrite)

end subroutine

subroutine c_f_string(c_string, f_string)

    use, intrinsic :: iso_c_binding

    implicit none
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
    use b2o_common

    implicit none
    character(len=*), intent(in) :: f_string
    character(kind=c_char), dimension(*), intent(out) :: c_string
    integer(kind=b2o_int), intent(in) :: c_length
    integer :: i, last

    last = min(len_trim(f_string), c_length-1)
    do i = 1, last
        c_string(i) = f_string(i:i)
    end do
    c_string(last+1) = c_null_char
    
end subroutine

subroutine b2o_do_nothing
end subroutine

subroutine b2o_exit(code)

    implicit none
    integer, intent(in) :: code

    interface ! stdlib.h
        subroutine c_exit(code) bind (c, name="exit")
        use, intrinsic :: iso_c_binding
        integer(kind=c_int), value :: code
        end subroutine
    end interface

#ifdef B2O_STANDALONE
    call c_exit(code)
#else
    call abor1("b2o_exit")
#endif

end subroutine

