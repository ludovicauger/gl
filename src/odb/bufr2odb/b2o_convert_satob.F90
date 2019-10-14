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

real(kind=b2o_double) :: obsvalue
real(kind=b2o_double) :: bufrtype, subtype
real(kind=b2o_double) :: ee, freq
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int), parameter :: n_variables = 5
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
character(len=16) :: statid
<<<<<<< HEAD
integer(kind=b2o_int) :: ID_FREQ
integer(kind=b2o_int) :: idataproc
real(kind=b2o_hookt) :: ZHOOK_HANDLE
real(kind=b2o_double) , parameter :: epsilon = 0.00001D+15 ! Hz
=======
integer(kind=b2o_int) :: id_freq
integer(kind=b2o_int) :: dataproc
integer(kind=b2o_int) :: master_table
real(kind=b2o_double) :: zhook_handle
real(b2o_double) , parameter :: epsilon = 0.00001D+15 ! Hz
>>>>>>> mf-CY46T1_bf.02

! External function

real(b2o_double) :: datastream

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

  iobs = iobs + 1

  satid = b2o_get_int(handle, "satelliteIdentifier")
  dataproc = b2o_get_int(handle, "centre", rank=2)

  ! Skew the satid number to 773/774 for CIMSS MODIS WINDS (MCIDAS)
  if ((satid == 783 .or. satid == 784) .and. dataproc == 98) then
    satid = satid - 10
  end if

  statid = ' '
  write (statid, '(i3.3)') satid

  rdbflag = 0

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_lat) = b2o_get_lat(handle, rdbflag)
  hdr(iobs,hdr_lon) = b2o_get_lon(handle, rdbflag)
  hdr(iobs,hdr_report_rdbflag) = rdbflag
  hdr(iobs,hdr_statid) = transfer(statid,to_double)
  hdr(iobs,hdr_numlev) = 1

  if (handle%subtype == 87) then
    select case (satid)
    case (0:99)    ; satinst = 996 ! Eumetsat HD winds
    case (200:299) ; satinst = 998 ! goes HD winds
    case (783)     ; satinst = 997 ! terra satellite modis winds
    case (784)     ; satinst = 995 ! aqua satellite modis winds
    case default   ; satinst = ODB_MISSING_INT
    end select
  end if

  ! Temperature

  if (b2o_is_defined(handle, "airTemperature")) then
    if (handle%subtype == 87) then
      obsvalue = ODB_MISSING_REAL
    else
      obsvalue = b2o_get_real(handle, "airTemperature")
    end if
    call append("airTemperature", g_t, obsvalue=obsvalue)
  else
    call append("", g_t) ! coldest cluster temperature
  end if

  ! Wind direction, speed and (reserved) u/v components

  call append("windDirection", g_dd)
  call append("windSpeed", g_ff)
  call append("", g_u)
  call append("", g_v)

  sat(iobs,sat_satellite_identifier) = b2o_get_int(handle, "satelliteIdentifier")
  sat(iobs,sat_satellite_instrument) = satinst
  sat(iobs,sat_zenith) = b2o_get_real(handle, "satelliteZenithAngle")

  if (b2o_is_defined(handle, "centre")) then
    sat(iobs,sat_gen_centre) = b2o_get_int(handle, "centre")
    call codes_get(handle%bufr_id, "bufrHeaderSubCentre", sat(iobs,sat_gen_subcentre))
  else
  end if

  call codes_get(handle%bufr_id, "dataCategory", bufrtype)
  call codes_get(handle%bufr_id, "dataSubCategory", subtype)
  sat(iobs,sat_datastream) = datastream(bufrtype, subtype, &
   &   sat(iobs,sat_gen_centre),sat(iobs,sat_gen_subcentre),&
   &   sat(iobs,sat_satellite_identifier))

  if (b2o_is_defined(handle, "satelliteDerivedWindComputationMethod")) then
    satob(iobs,satob_comp_method) = b2o_get_int(handle, "satelliteDerivedWindComputationMethod")
    call codes_get(handle%bufr_id, "masterTablesVersionNumber", master_table)
    if (master_table > 6) then
       ! BUFR code table 002023 changed for version of master table > 6
       ! IFS expects old code values.
       if (satob(iobs,satob_comp_method) == 3) then
          satob(iobs,satob_comp_method) = 0
       else if(satob(iobs,satob_comp_method) == 7) then
          satob(iobs,satob_comp_method) = 3
       end if
    end if

    ! Map comp. method=8 (reserved value) to 1 = IR as 3.9um IR winds are meant by NOAA/NESDIS or KMA
    ! satobfreq.F90 is changed:channel number will be added to the computational method
    ! this remapping from 8 --> 1 is only temporarily!! It should be done during acquisition.
    if ((satid == 254 .or. satid == 256 .or. satid == 810 ) .and. &
      (satob(iobs,satob_comp_method) == 8)) then
         satob(iobs,satob_comp_method) = 1
    end if

    if(satid == 471) then
       freq = b2o_get_real(handle, "satelliteChannelCentreFrequency")
       if (freq > 0.4357D14-epsilon .and. freq < 0.4357D14+epsilon) then
          satob(iobs,satob_comp_method) = 3
       elseif (freq > 0.78299D14-epsilon .and. freq < 0.78299D14+epsilon) then
          satob(iobs,satob_comp_method) = 1
       elseif  (freq > 0.277D14-epsilon .and. freq < 0.277D14+epsilon) then
          satob(iobs,satob_comp_method) = 1
       elseif  (freq > 0.4600D15-epsilon .and. freq < 0.4600D15+epsilon) then
          satob(iobs,satob_comp_method) = 2
       endif
    endif

    ! Update of the computational method for satellites with more than one channel per band.
    if (handle%subtype == 87) then
      call satobfreq(satid, b2o_get_real(handle, "satelliteChannelCentreFrequency"), id_freq)
      satob(iobs,satob_comp_method) = satob(iobs,satob_comp_method) + id_freq * 100
    end if
  end if

  ! Make computation method also available in the header
  hdr(iobs,hdr_sensor) = satob(iobs,satob_comp_method)

  if (b2o_is_defined(handle, "satelliteInstrumentDataUsedInProcessing")) then
    satob(iobs,satob_instdata) = b2o_get_int(handle, "satelliteInstrumentDataUsedInProcessing")
  else if (b2o_is_defined(handle, "satelliteInstrumentUsedInDataProcessing")) then
    satob(iobs,satob_instdata) = b2o_get_int(handle, "satelliteInstrumentUsedInDataProcessing")
  end if

  if (handle%subtype == 87) then

      satob(iobs,satob_dataproc) = dataproc ! identification of originating/generating centre

      ! For each centre the order of QI values is different, but should be harmonized here to the following:
      ! QI_fc: Forecast-dependent EUMETSAT QI
      ! RFF: Recursive Filter Flag
      ! QI_nofc: Forecast-independent EUMETSAT QI

      select case (nint(satob(iobs,satob_dataproc)))
      case (254,34,39,40) ! EUMETSAT, JMA, CMA, KMA
         satob(iobs,satob_qi_fc) = b2o_get_int(handle, "windDirection->percentConfidence")
         satob(iobs,satob_qi_nofc) = b2o_get_int_if_defined(handle, "windDirection->percentConfidence->percentConfidence")
      case (160) ! NOAA/NESDIS
         ! The QI_fc, RFF, and QI_nofc is not defined for earlier ECMWF's NPP data
         satob(iobs,satob_qi_fc) = b2o_get_int_if_defined(handle, "windDirection->percentConfidence->percentConfidence->percentConfidence")
         satob(iobs,satob_rff) = b2o_get_int_if_defined(handle, "windDirection->percentConfidence->percentConfidence")
         satob(iobs,satob_qi_nofc) = b2o_get_int_if_defined(handle, "windDirection->percentConfidence")
         ee = b2o_get_real_if_defined(handle, "windDirection->percentConfidence->percentConfidence->percentConfidence->percentConfidence") ! expected error
         if (ee /= ODB_MISSING_REAL) then
           satob(iobs,satob_ee) = (100.0_B2O_DOUBLE - ee) / 10.0_B2O_DOUBLE
         end if
      case (98,173,176) ! CIMSS/WISCONSIN BUFR-ised at ECMWF
         satob(iobs,satob_qi_fc) = b2o_get_int(handle, "windDirection->percentConfidence")
         satob(iobs,satob_rff) = b2o_get_int(handle, "windDirection->percentConfidence->percentConfidence")
      case (28) ! IMD
         satob(iobs,satob_qi_nofc) = b2o_get_int(handle, "windDirection->percentConfidence")
      end select

      satob(iobs,satob_segment_size_x) = b2o_get_real(handle, "segmentSizeAtNadirInXDirection")
      satob(iobs,satob_segment_size_y) = b2o_get_real(handle, "segmentSizeAtNadirInYDirection")
      satob(iobs,satob_tb) = b2o_get_real(handle, "coldestClusterTemperature")
      satob(iobs,satob_chan_freq) = b2o_get_real(handle, "satelliteChannelCentreFrequency")
      satob(iobs,satob_height_assignment_method) = b2o_get_int(handle, "heightAssignmentMethod")
      satob(iobs,satob_tracer_correlation_method) = b2o_get_int(handle, "tracerCorrelationMethod")
      satob(iobs,satob_land_sea) = b2o_get_int(handle, "landOrSeaQualifier")
  end if
     
end do subset_loop

if (lhook) call dr_hook('b2o_convert_satob',1,zhook_handle)

contains

<<<<<<< HEAD
subroutine set_variable(handle, descriptor, varno, obsvalue)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=4), intent(in) :: descriptor
    integer(kind=4), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: obsvalue
    integer(kind=4) :: vertco_type
    integer(kind=4) :: vertco_desc
    integer(kind=4) :: rdbflag
    real(kind=b2o_double) :: press
    real(kind=b2o_double) :: obsvalue_
    real(kind=b2o_hookt) :: hook_handle
=======
subroutine append(key, varno, obsvalue)
>>>>>>> mf-CY46T1_bf.02

    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in) :: varno
    real(b2o_double), intent(in), optional :: obsvalue
    integer(b2o_int) :: vertco_type
    integer(b2o_int) :: rdbflag
    real(b2o_double) :: obsvalue_
    character(len=16) :: k_vertco

    jobs = jobs + 1

    if (b2o_is_defined(handle, "height")) then
        vertco_type = g_gpheight
        k_vertco = "height"
    else if (b2o_is_defined(handle, "pressure")) then
        vertco_type = g_pressure
        k_vertco = "pressure"
    else if (b2o_is_defined(handle, "pressure")) then
        vertco_type = g_pressure
        k_vertco = "pressure"
    else
        call b2o_log(handle, B2O_WARNING, "Cannot find vertical coordinate")
        call b2o_exit(2)
    end if

    rdbflag = b2o_get_rdbflag(handle, k_vertco, 27, 0)
    rdbflag = b2o_get_rdbflag(handle, key, 12, rdbflag)

    if (present(obsvalue)) then
        obsvalue_ = obsvalue
    else
        obsvalue_ = b2o_get_real(handle, key)
    end if

    body(jobs,body_varno) = varno
    body(jobs,body_vertco_type) = vertco_type
    body(jobs,body_vertco_reference_1) = b2o_get_real(handle, k_vertco)
    body(jobs,body_datum_rdbflag) = rdbflag
    body(jobs,body_obsvalue) = obsvalue_

end subroutine

end subroutine b2o_convert_satob
