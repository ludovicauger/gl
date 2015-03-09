subroutine b2o_convert_satob(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: satob(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: obsvalue
real(kind=b2o_double) :: bufrtype, subtype
integer(kind=b2o_int) :: i
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: isatinst
integer(kind=b2o_int), parameter :: n_variables = 5
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
character(len=16) :: statid
integer(kind=b2o_int) :: ID_FREQ
integer(kind=b2o_int) :: idataproc
real(kind=b2o_double) :: ZHOOK_HANDLE
real(kind=b2o_double),parameter       :: epsilon=0.00001D+15 ! Hz

! External function

real(kind=b2o_double) :: DATASTREAM

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_satob',0,zhook_handle)

call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
satob => b2o_use_table(handle, "satob")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

! Remap some descriptors so that the following code can be used generically.

do i=1,handle%ktdexl
    if (handle%unboxed_descriptors(i) == 002020) handle%unboxed_descriptors(i) = 002196
    if (handle%unboxed_descriptors(i) == 002028) handle%unboxed_descriptors(i) = 002221
    if (handle%unboxed_descriptors(i) == 002029) handle%unboxed_descriptors(i) = 002222
    if (handle%unboxed_descriptors(i) == 002152) handle%unboxed_descriptors(i) = 002252
    if (handle%unboxed_descriptors(i) == 002153) handle%unboxed_descriptors(i) = 002197
    if (handle%unboxed_descriptors(i) == 002154) handle%unboxed_descriptors(i) = 002198
    if (handle%unboxed_descriptors(i) == 012071) handle%unboxed_descriptors(i) = 012193
    if (handle%unboxed_descriptors(i) == 002163) handle%unboxed_descriptors(i) = 002231
    if (handle%unboxed_descriptors(i) == 002164) handle%unboxed_descriptors(i) = 002232
    if (handle%unboxed_descriptors(i) == 033035) handle%unboxed_descriptors(i) = 033252
    if (handle%unboxed_descriptors(i) == 033036) handle%unboxed_descriptors(i) = 033253
end do

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then

      satid = b2o_get_int(handle, 001007) ! satellite identifier
      idataproc = b2o_get_int(handle, 001007, offset=-5, group=2)

         if (satid.eq.783 .or. satid.eq.784) THEN        
            if (idataproc .eq. 98) THEN
! skew the satid number to 773/774 for CIMSS MODIS WINDS (MCIDAS)
               satid=satid-10          
            end if         
         end if            

    write(statid,'(i3.3)') satid
  else
    call b2o_log(handle, B2O_WARNING, "Satellite identifier not found")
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

  isatinst=nvind
  if (handle%subtype == 87) then
    select case (satid)
    case (0:99) ; isatinst=996 ! Eumetsat HD winds
    case (200:299) ; isatinst=998 ! goes HD winds
    case (783) ; isatinst=997 ! terra satellite modis winds
    case (784) ; isatinst=995 ! aqua satellite modis winds
    end select
  end if

  ! Temperature

  if (b2o_is_present(handle, 012001)) then
    if (handle%subtype == 87) then
      obsvalue = -nvind
    else
      obsvalue = b2o_get_real(handle, 012001)
    end if
    call set_variable(handle, 012001, g_t, obsvalue=obsvalue)
  else
    call set_variable(handle, 0, g_t) ! coldest cluster temperature
  end if

  ! Wind direction, speed and u/v components

  call set_variable(handle, 011001, g_dd)
  call set_variable(handle, 011002, g_ff)
  call set_variable(handle, 0, g_u)
  call set_variable(handle, 0, g_v)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = isatinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = -nvind
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  if (b2o_is_present(handle, 001031)) then
    sat(iobs,k_gen_centre) = b2o_get_real(handle, 001031)
    sat(iobs,k_gen_subcentre) = handle%ksec1(16)
  else
    sat(iobs,k_gen_centre) = nvind
    sat(iobs,k_gen_subcentre) = nvind
  end if

  bufrtype = handle%ksec1(6)
  subtype = handle%subtype
  sat(iobs,k_datastream) = datastream(bufrtype, subtype, &
   &   sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))

  if (b2o_is_present(handle, 002023)) then
    satob(iobs,idx_satob%l_comp_method) = b2o_get_real(handle, 002023)
    if (handle%ksec1(15) > 6) then
!Bufr code table 002023 changed for version of master table > 6
!IFS expect old code values
       if (satob(iobs,idx_satob%l_comp_method) == 3) then
          satob(iobs,idx_satob%l_comp_method) = 0
       else if(satob(iobs,idx_satob%l_comp_method) == 7) then
          satob(iobs,idx_satob%l_comp_method) = 3
       end if
    end if

! map comp. method=8 (reserved value) to 1 = IR as 3.9um IR winds are meant by NOAA/NESDIS or KMA
! satobfreq.F90 is changed:channel number will be added to the computational method 
! this remapping from 8 --> 1 is only temporarily!! It should be done during acquisition.
    if ( (satid.eq.254 .or. satid.eq.256 .or. satid.eq.810 ).and. &
      (satob(iobs,idx_satob%l_comp_method).eq.8.)) THEN
         satob(iobs,idx_satob%l_comp_method) = 1.
    end if

    if(satid.eq.471) then
       if ( b2o_get_real(handle, 002197) .gt. 0.4357D14-epsilon .and. &
            b2o_get_real(handle, 002197) .lt. 0.4357D14+epsilon) then
          satob(iobs,idx_satob%l_comp_method   )=3
       elseif  (b2o_get_real(handle, 002197) .gt. 0.78299D14-epsilon .and. &
            b2o_get_real(handle, 002197) .lt. 0.78299D14+epsilon) then
          satob(iobs,idx_satob%l_comp_method   )=1
       elseif  (b2o_get_real(handle, 002197) .gt. 0.277D14-epsilon .and. &
            b2o_get_real(handle, 002197) .lt. 0.277D14+epsilon) then
          satob(iobs,idx_satob%l_comp_method   )=1
       elseif  (b2o_get_real(handle, 002197) .gt. 0.4600D15-epsilon .and. &
            b2o_get_real(handle, 002197) .lt. 0.4600D15+epsilon) then
          satob(iobs,idx_satob%l_comp_method   )=2
       endif
    endif

! update of the computational Method for satellites with more than one channel per band (computational Method)
    if (handle%subtype == 87) then
      CALL SATOBFREQ(satid,b2o_get_real(handle, 002197),ID_FREQ)
      satob(iobs,idx_satob%l_comp_method) = satob(iobs,idx_satob%l_comp_method)+ &
      ID_FREQ*100
    end if
  else
    satob(iobs,idx_satob%l_comp_method) = nvind
  end if
! make computation method also available in the header 
  hdr(iobs,i_sensor) = satob(iobs,idx_satob%l_comp_method)

  if (b2o_is_present(handle, 002252)) then
    satob(iobs,idx_satob%l_instdata) = b2o_get_real(handle, 002252)
  else
    satob(iobs,idx_satob%l_instdata) = nvind
  end if
      

  if (handle%subtype == 87) then
      satob(iobs,idx_satob%l_dataproc) = idataproc ! Identification of originating/generating centre
! for each centre the order of QI values is different, but should be harmonized here to the following:
! QI_fc: Forecast-dependent EUMETSAT QI
! RFF: Recursive Filter Flag
! QI_nofc: Forecast-independent EUMETSAT QI
! if not available set to nvind
      satob(iobs,idx_satob%l_QI_fc) = nvind
      satob(iobs,idx_satob%l_RFF) = nvind
      satob(iobs,idx_satob%l_QI_nofc) = nvind
      satob(iobs,idx_satob%l_EE) = nvind

      select case (nint(satob(iobs,idx_satob%l_dataproc)))
      case (254) ! EUMETSAT 
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=2)
         satob(iobs,idx_satob%l_RFF) = nvind
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, group=5)
      case (160) ! NOAA/NESDIS
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=4)
         satob(iobs,idx_satob%l_RFF) = b2o_get_real(handle, 011001, group=3)
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, group=2)
         if (b2o_has_group(handle, 5)) then                  ! 5th application present - "Expected Error"
           satob(iobs,idx_satob%l_EE) = &
            &    (100.0_b2o_double - b2o_get_real(handle, 011001, group=5)) / 10.0_b2o_double
         end if
      case (98) ! CIMSS/WISCONSIN BUFRised at ECMWF
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=2)
         satob(iobs,idx_satob%l_RFF) = b2o_get_real(handle, 011001, group=3)
         satob(iobs,idx_satob%l_QI_nofc) = nvind
      case (173,176) ! CIMSS/WISCONSIN
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=2)
         satob(iobs,idx_satob%l_RFF) = b2o_get_real(handle, 011001, group=3)
         satob(iobs,idx_satob%l_QI_nofc) = nvind
      case (34) ! JMA
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=2)
         satob(iobs,idx_satob%l_RFF) = nvind
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, group=5)
      case (39) ! CMA
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, group=2)
         satob(iobs,idx_satob%l_RFF) = nvind
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, group=5)
      case (40) ! KMA
         satob(iobs,idx_satob%l_QI_fc) = b2o_get_real(handle, 011001, +1*handle%klen)
         satob(iobs,idx_satob%l_RFF) = nvind
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, +4*handle%klen)
       case (28) ! IMD
         satob(iobs,idx_satob%l_QI_fc) = nvind
         satob(iobs,idx_satob%l_RFF) = nvind
         satob(iobs,idx_satob%l_QI_nofc) = b2o_get_real(handle, 011001, +1*handle%klen)
     end select

      satob(iobs,idx_satob%l_segment_size_x) = b2o_get_real(handle, 002221)
      satob(iobs,idx_satob%l_segment_size_y) = b2o_get_real(handle, 002222)
      satob(iobs,idx_satob%l_tb) = b2o_get_real(handle, 012193)
      satob(iobs,idx_satob%l_chan_freq) = b2o_get_real(handle, 002197)
      satob(iobs,idx_satob%l_ham) = b2o_get_real(handle, 002231)
      satob(iobs,idx_satob%l_tcm) = b2o_get_real(handle, 002232)
      satob(iobs,idx_satob%l_ls) = b2o_get_real(handle, 008012)
  else
      satob(iobs,idx_satob%l_dataproc) = nvind
      satob(iobs,idx_satob%l_QI_fc) = nvind
      satob(iobs,idx_satob%l_RFF) = nvind
      satob(iobs,idx_satob%l_QI_nofc) = nvind
      satob(iobs,idx_satob%l_segment_size_x) = -nvind
      satob(iobs,idx_satob%l_segment_size_y) = -nvind
      satob(iobs,idx_satob%l_tb) = -nvind
      satob(iobs,idx_satob%l_chan_freq) = -nvind
      satob(iobs,idx_satob%l_ham) = nvind
      satob(iobs,idx_satob%l_tcm) = nvind
      satob(iobs,idx_satob%l_ls) = nvind
  end if
     
end do subset_loop

if (lhook) call dr_hook('b2o_convert_satob',1,zhook_handle)

contains

subroutine set_variable(handle, descriptor, varno, obsvalue)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=4), intent(in) :: descriptor
    integer(kind=4), intent(in) :: varno
    real(kind=8), intent(in), optional :: obsvalue
    integer(kind=4) :: vertco_type
    integer(kind=4) :: vertco_desc
    integer(kind=4) :: rdbflag
    real(kind=8) :: press
    real(kind=8) :: obsvalue_
    real(kind=8) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_satob:set_variable", 0, hook_handle)

    jobs = jobs + 1

    rdbflag = 0
    press = 0.0_b2o_double
    obsvalue_ = -nvind

    if (b2o_is_present(handle, 007002)) then
        vertco_type = g_gpheight
        vertco_desc = 007002
    else if (b2o_is_present(handle, 007004)) then
        vertco_type = g_pressure
        vertco_desc = 007004
    else if (b2o_is_present(handle, 010004)) then
        vertco_type = g_pressure
        vertco_desc = 010004
    else
        call b2o_log(handle, B2O_WARNING, "Cannot find vertical coordinate")
        call b2o_exit(2)
    end if

    call b2o_get_rdbflag(handle, vertco_desc, 27, rdbflag)

    if (descriptor /= 0) then
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag)
        if (present(obsvalue)) then
            obsvalue_ = obsvalue
        else
            obsvalue_ = b2o_get_real(handle, descriptor)
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = vertco_type
    body(jobs,j_press) = b2o_get_real(handle, vertco_desc)
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue_

    if (lhook) call dr_hook("b2o_convert_satob:set_variable", 1, hook_handle)

end subroutine

end subroutine b2o_convert_satob
