subroutine b2o_convert_synop_ship(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: time_period

integer(kind=b2o_int) :: iz
integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: i_bias
integer(kind=b2o_int) :: varno
integer(kind=b2o_int) :: descriptor
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: d_t2m, d_td2m, d_tsts, d_dd, d_ff
logical :: has_bias
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_synop_ship',0,zhook_handle)

select case (handle%subtype)
case (180)
  n_variables = 27
  d_t2m = 012101
  d_td2m = 012103
  d_dd = 011001
  d_ff = 011002
  d_tsts = 022043
  has_bias = .false.
case default
  n_variables = 25
  d_t2m = 012004
  d_td2m = 012006
  d_dd = 011011
  d_ff = 011012
  d_tsts = 022042
  has_bias = .true.
end select


call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

! bias 
! ----

  i_bias = 0
  if (has_bias) then
    i_bias = b2o_find_group(handle, 225000, index=4, value=40)
  end if

  statid = ' '
  if (b2o_is_present(handle, 001011)) then
    call b2o_get_string(handle, 001011, statid)
  else if (b2o_is_present(handle, 001005)) then
    if (b2o_is_missing(handle, 001005)) then
       call b2o_log(handle, B2O_WARNING, "Buoy identifier not found")
       status = B2O_SKIP_MESSAGE
       exit subset_loop
    end if
    write (statid, '(i5.5)', iostat=ios) b2o_get_int(handle, 001005)
    if (ios /= 0) then
      call b2o_log(handle, B2O_WARNING, "Failed writing buoy identifier")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  else
    call b2o_log(handle, B2O_WARNING, "Station identifier not found")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1
  hdr(iobs,i_stalt) = 0.d0

  ! Some of the new BUFR SHIP reports come with incorrect bufrtype=0 (land
  ! surface) instead of buftype=1 (sea surface).

  if (handle%subtype == 180) then
    hdr(iobs,i_bufrtype) = 1
  end if

  conv(iobs,idx_conv%n_anemoht) = b2o_get_real(handle, 010197)
  conv(iobs,idx_conv%n_baroht) = b2o_get_real(handle, 007031)
  conv(iobs,idx_conv%n_station_type) = b2o_get_real(handle, 002001)

  ! Ship speed and direction

  call set_variable(handle, 001012, g_ds, ppcode=0)
  call set_variable(handle, 001013, g_vs, ppcode=0)

  ! Station level pressure

  call set_variable(handle, 010004, g_ps, ppcode=1, bias=has_bias)

  ! MSL pressure and (reserved) geopotential

  call set_variable(handle, 010051, g_ps, press=0.0_B2O_DOUBLE, ppcode=0, bias=has_bias)
  call set_variable(handle, 0, g_z)

  ! Pressure tendency (3 hours)

  call set_variable(handle, 010061, g_ptend)

  ! Temperature, dew point and (reserved) relative humidity at 2m

  call set_variable(handle, d_t2m, g_t2m)
  call set_variable(handle, d_td2m, g_td2m)
  call set_variable(handle, 0, g_rh2m)

  ! Wind direction, speed and (reserved) 10m u/v components

  call set_variable(handle, d_dd, g_dd)
  call set_variable(handle, d_ff, g_ff)
  call set_variable(handle, 0, g_u10m)
  call set_variable(handle, 0, g_v10m)

  ! Rain amount and time period (only present in new BUFR template)

  descriptor = 0
  time_period = -nvind

  if (b2o_is_present(handle, 013019)) then
    descriptor = 013019
    time_period = 1
  else if (b2o_is_present(handle, 013020)) then
    descriptor = 013020
    time_period = 3
  else if (b2o_is_present(handle, 013021)) then
    descriptor = 013021
    time_period = 6
  else if (b2o_is_present(handle, 013022)) then
    descriptor = 013022
    time_period = 12
  else if (b2o_is_present(handle, 013023)) then
    descriptor = 013023
    time_period = 24
  end if

  if (descriptor /= 0) then
    call set_variable(handle, descriptor, g_rr) 
    call set_variable(handle, 0, g_trtr, obsvalue=time_period)
  end if

  call set_variable(handle, 010063, g_cpt) ! Characteristics of pressure change
  call set_variable(handle, 020001, g_vv)  ! Visibility
  call set_variable(handle, 020003, g_ww)  ! Present weather
  call set_variable(handle, 020004, g_w)   ! Past weather 1
  call set_variable(handle, d_tsts, g_tsts)! Sea water temperature
  call set_variable(handle, 020005, g_w2)  ! Past weather 2
  call set_variable(handle, 020010, g_n)   ! Cloud cover total
  call set_variable(handle, 020011, g_nn)  ! Cloud amount

 ! Cloud type

  do iz = 0, 2
    if (iz == 0) varno = g_cl
    if (iz == 1) varno = g_cm
    if (iz == 2) varno = g_ch
    call set_variable(handle, 020012, varno, offset=iz) 
  end do

  call set_variable(handle, 020013, g_nh) ! Cloud base height

end do subset_loop

if (lhook) call dr_hook('b2o_convert_synop_ship',1,zhook_handle)

contains

subroutine set_variable(handle, descriptor, varno, obsvalue, vertco, press, ppcode, bias, offset)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: obsvalue
    integer(kind=b2o_int), intent(in), optional :: vertco
    real(kind=b2o_double), intent(in), optional :: press
    integer(kind=b2o_int), intent(in), optional :: ppcode
    integer(kind=b2o_int), intent(in), optional :: offset
    logical,  intent(in), optional :: bias
    integer(kind=b2o_int) :: vertco_
    integer(kind=b2o_int) :: ppcode_
    integer(kind=b2o_int) :: offset_
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: press_
    real(kind=b2o_double) :: obsvalue_
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_synop_ship:set_variable", 0, hook_handle)

    jobs = jobs + 1

    ppcode_ = 0
    offset_ = 0
    rdbflag = 0
    press_ = 0.0_b2o_double
    obsvalue_ = -nvind
    vertco_ = g_gpheight

    if (present(press)) press_ = press
    if (present(ppcode)) ppcode_ = ppcode
    if (present(vertco)) vertco_ = vertco

    if (present(obsvalue)) then
        obsvalue_ = obsvalue
    else if (descriptor /= 0) then
        if (present(offset)) offset_ = offset
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag, offset_)
        obsvalue_ = b2o_get_real(handle, descriptor, offset_)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = vertco_
    body(jobs,j_press) = press_
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue_
    conv_body(jobs,idx_conv_body%n_ppcode) = ppcode_

    ! Bias correction

    if (present(bias)) then
        if (bias .and. i_bias /= 0) then
            body(jobs,j_biascorr) = b2o_get_real(handle, descriptor, group=i_bias)
        else
            body(jobs,j_biascorr) = -nvind
        end if
    end if

    if (lhook) call dr_hook("b2o_convert_synop_ship:set_variable", 1, hook_handle)

end subroutine

end subroutine b2o_convert_synop_ship
