module L1B_Data_Extraction
  !  #[ Description
  !
  !     a module to define a datastructure and algorithm
  !     that can be used to iterate over individual L1B BRCs
  !     in order to allow decoupling of the interfacing
  !     between the L1B datastructures and the ODB interfacing
  !     needed at ECMWF.
  !     
  !     created by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 15-Dec-2011 J. de Kloe    Initial version
  ! 17-Feb-2014 M. Rennie  Commented out debug prints and
  !                        avoid use of PCD_ADS to save time
  !
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_Geoloc_ADS, only: Geoloc_of_DEM_Intersect_type, &
       Rangebin_Meas_Geoloc_type, Rangebin_Obs_Geoloc_type
  USE L1B_WV_MDS, only: Alt_bin_wind_info_type
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType

  ! support modules
  USE EE_CFI_Datatypes, only: DateTimeType, InitDateTime
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          stop_iteration
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates
  USE AeolusConstants, only: Mie_Channel, Rayleigh_Channel

  !  #]
  !  #[ Parameter and data type definitions
  implicit none

  TYPE L1B_IteratorType
     !  #[ a type to keep track of the wind result iteration status

     integer :: struct_was_properly_initialised

     TYPE(L1B_HDR_DataType), pointer :: L1B_Headers
     TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B

     integer :: channel ! ! Mie or Rayleigh?
     logical :: extract_only_valid_wind_results
     logical :: report_on_measurement_level
     logical :: report_DEM_intersection_only
     integer :: last_reported_BRC
     integer :: last_reported_Measurement
     integer :: last_reported_Rangebin
  END type L1B_IteratorType
     !  #]

  ! define a canary parameter, which helps tracking the mistake
  ! of using an uninitialised profile struct
  integer, parameter :: iterator_canary = 468024579

  TYPE L1B_ResultType
     !  #[ a type to hold pointers to and copies of information
     !     to be exported to the ODB interface

     ! common variables
     type(DateTimeType) :: DateTime
     integer            :: BRC_number
     integer            :: Meas_number
     integer            :: rangebin_number
     type(Geoloc_of_DEM_Intersect_type), pointer :: Geoloc_of_DEM_Intersection

     ! only to be filled in case of extracting Rayleigh winds
     TYPE(Rangebin_Meas_Geoloc_type), pointer :: Rayleigh_Rangebin_Geoloc
     TYPE(Rangebin_Obs_Geoloc_type),  pointer :: Rayleigh_Obs_Rangebin_Geoloc
     TYPE(Alt_bin_wind_info_type),    pointer :: Rayleigh_alt_bin_wind_info
     TYPE(Alt_bin_wind_info_type),    pointer :: Rayleigh_Obs_alt_bin_wind_info

     ! only to be filled in case of extracting Mie winds
     TYPE(Rangebin_Meas_Geoloc_type), pointer :: Mie_Rangebin_Geoloc
     TYPE(Rangebin_Obs_Geoloc_type),  pointer :: Mie_Obs_Rangebin_Geoloc
     TYPE(Alt_bin_wind_info_type),    pointer :: Mie_alt_bin_wind_info
     TYPE(Alt_bin_wind_info_type),    pointer :: Mie_Obs_alt_bin_wind_info

  END type L1B_ResultType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !---------------------------------------------
  subroutine init_L1B_Iterator(L1B_Headers, L1B, channel, &
                  extract_only_valid_wind_results, &
                  report_on_measurement_level, &
                  report_DEM_intersection_only, L1B_Iterator)
    !  #[
    TYPE(L1B_HDR_DataType), target, intent(in) :: L1B_Headers  ! input
    TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B       ! input
    integer, intent(in) :: channel                             ! input
    logical, intent(in) :: extract_only_valid_wind_results     ! input
    logical, intent(in) :: report_on_measurement_level         ! input
    logical, intent(in) :: report_DEM_intersection_only        ! input
    TYPE(L1B_IteratorType), intent(out) :: L1B_Iterator ! result
 
    ! init the counters and switches
    L1B_Iterator%channel = channel ! Mie or Rayleigh?
    L1B_Iterator%extract_only_valid_wind_results = &
         extract_only_valid_wind_results
    L1B_Iterator%report_on_measurement_level = &
         report_on_measurement_level
    L1B_Iterator%report_DEM_intersection_only = &
         report_DEM_intersection_only

    L1B_Iterator%last_reported_BRC         = 0
    L1B_Iterator%last_reported_Measurement = 0
    L1B_Iterator%last_reported_Rangebin    = 0

    ! set pointers to the data
    L1B_Iterator%L1B_Headers => L1B_Headers
    L1B_Iterator%L1B         => L1B

    ! Fill this item with a well defined non-zero value
    ! This will give a good chance of detecting the case where we use
    ! a non-initialised L1B_Iterator, and enables giving a warning
    ! to protect ourselves from programming mistakes ...
    L1B_Iterator%struct_was_properly_initialised = iterator_canary

  end subroutine init_L1B_Iterator
    !  #]
  subroutine rewind_L1B_Iterator(L1B_Iterator, error_flag)
    !  #[
    TYPE(L1B_IteratorType), intent(inout) :: L1B_Iterator ! modified
    integer, intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    ! check the canary !
    if (L1B_Iterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in rewind_L1B_Iterator: "//&
            "L1B_Iterator should be initialised before use!")
       return
    end if

    ! reset the counters and switches
    L1B_Iterator%last_reported_BRC         = 0
    L1B_Iterator%last_reported_Measurement = 0
    L1B_Iterator%last_reported_Rangebin    = 0

  end subroutine rewind_L1B_Iterator
    !  #]
  subroutine get_num_results(L1B_Iterator, num_results, error_flag)
    !  #[
    type(L1B_IteratorType), intent(inout) :: L1B_Iterator ! input
    ! but since I iterate over it, and then reset, the internal state changes
    ! so this should have intent(inout)
    integer, intent(out) :: num_results ! result
    integer, intent(out) :: error_flag  ! output

    ! returns the number of geolocation results (and if desired also wind
    ! results) that can be retrieved by calling the
    ! extract_next_L1B_result subroutine below over and over again.

    ! local variables
    type(L1B_ResultType) :: L1B_Result ! dummy, not used in this subroutine

    ! init
    error_flag = no_error

    ! check the canary !
    if (L1B_Iterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in get_num_results: "//&
            "L1B_Iterator should be initialised before use!")
       return
    end if

    ! fill the result
    num_results = 0

    ! take for now the simple approach:
    ! -rewind the iterator (just to be sure)
    ! -iterate untill stop_iteration encountered to find num-results
    ! -then rewind the iterator again

    call rewind_L1B_Iterator(L1B_Iterator, error_flag)
    if (error_flag .ne. no_error)  return

    count_loop: DO
       call extract_next_L1B_result(L1B_Iterator, L1B_Result, error_flag)
       if (error_flag .eq. stop_iteration) exit count_loop
       if (error_flag .ne. no_error) return
       num_results = num_results + 1
    END DO count_loop

    call rewind_L1B_Iterator(L1B_Iterator, error_flag)
    if (error_flag .ne. no_error)  return

  end subroutine get_num_results
    !  #]
  subroutine extract_next_L1B_result(L1B_Iterator, L1B_Result, error_flag)
    !  #[
    type(L1B_IteratorType), intent(inout) :: L1B_Iterator
    ! iterator must have intent(inout) since its internal state will
    ! change to reflect the iteration progress
    type(L1B_ResultType), intent(out) :: L1B_Result ! output
    integer, intent(out) :: error_flag ! output

    ! returns a structure holding all relevant data for a single
    ! L1B BRC or measurement rangebin (geolocation and wind results)
    ! or only a DEM intersection result

    ! local variables
    integer :: b, m, r, max_b, max_m, max_r
    character(len=35) :: value_txt
    logical :: valid_wind

    ! init
    error_flag = no_error

    ! check the canary !
    if (L1B_Iterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in extract_next_L1B_result: "//&
            "L1B_Iterator should be initialised before use!")
       return
    end if

111 continue

    call init_L1B_Result(L1B_Result)

    ! handle the looping details needed to iterate to the rangebin
    b = L1B_Iterator%last_reported_BRC
    m = L1B_Iterator%last_reported_Measurement
    r = L1B_Iterator%last_reported_Rangebin

    if ((b .eq. 0) .and. (m .eq. 0) .and. (r.eq.0)) then
       ! exception needed during startup of the iteration
       b=1
       m=1
       r=1
    else
       ! step to next rangebin
       r = r + 1 
    end if

    max_b = size(L1B_Iterator%L1B)
    !max_m = L1B_Iterator%L1B(b)%PCD_ADS%nmeas
    !to avoid having to load PCD_ADS if not needed
    max_m=size(L1B_Iterator%L1B(b)%Geoloc_ADS%Meas_AOCS(:))
    max_r = N_range_gates

    if (L1B_Iterator%report_DEM_intersection_only) then
       ! no need to iterate over rangebins in this case
       ! so set r to max_r+1 to force stepping to the next measurement
       if (r .gt. 1) r=max_r+1
    end if

    !if ((b .eq. 1) .and. (m .eq. 1)) &
         ! debug print
         !print *,"b=",b," max_b, max_m, max_r = ",max_b, max_m, max_r

    if ( (r .gt. max_r) .or. (m .gt. max_m) .or. (b .gt. max_b) ) then
       r = 1
       m = m+1

       if (.not. L1B_Iterator%report_on_measurement_level) then
          ! no need to iterate over measurements in this case
          ! so set m to max_m+1 to force stepping to the next BRC
          if (m .gt. 1) m=max_m+1
       end if

       if (m .gt. max_m) then
222       continue
          r = 1
          m = 1
          b = b + 1
          if (b .gt. max_b) then
             error_flag = stop_iteration
             return
          end if
          ! b changed, so max_m may have changed so check for this
          max_m = size(L1B_Iterator%L1B(b)%Geoloc_ADS%Meas_AOCS(:))
          ! debug print
          !print *,"b=",b," max_b, max_m, max_r = ",max_b, max_m, max_r
          ! safety check for cases where max_m=0
          if (m .gt. max_m) goto 222
       end if
    end if

    ! debug print
    !print *,"Using indices: b,m,r = ",b,m,r, &
    !     ' (max_b, max_m, max_r = ',max_b, max_m, max_r,')'

    ! store for use during next call
    L1B_Iterator%last_reported_BRC         = b
    L1B_Iterator%last_reported_Measurement = m
    L1B_Iterator%last_reported_Rangebin    = r
    
    ! start filling the result structure

    ! copy or point to the actual data
    L1B_Result%BRC_number      = b
    L1B_Result%Meas_number     = m
    L1B_Result%rangebin_number = r

    if (L1B_Iterator%report_on_measurement_level) then
       ! report on measurement level
       L1B_Result%DateTime = &
            L1B_Iterator%L1B(b)%Geoloc_ADS%Meas_AOCS(m)%meas_centroid_datetime
       L1B_Result%Geoloc_of_DEM_Intersection => &
            L1B_Iterator%L1B(b)%Geoloc_ADS%Meas_Geoloc(m)%&
            Geoloc_of_DEM_Intersection
    else
       ! report on BRC/Observation level only
       L1B_Result%DateTime = &
            L1B_Iterator%L1B(b)%Geoloc_ADS%Obs_AOCS%obs_centroid_datetime
       L1B_Result%Geoloc_of_DEM_Intersection => &
            L1B_Iterator%L1B(b)%Geoloc_ADS%Obs_Geoloc%&
            Geoloc_of_DEM_Intersection
    end if


    if (.not. L1B_Iterator%report_DEM_intersection_only) then
       !  #[
       select case(L1B_Iterator%channel)
       case(Rayleigh_Channel)
          !  #[
          if (L1B_Iterator%report_on_measurement_level) then
             L1B_Result%Rayleigh_Rangebin_Geoloc => &
                  L1B_Iterator%L1B(b)%Geoloc_ADS%&
                  Meas_Geoloc(m)%Rayleigh_Rangebin_Geoloc(r)
             L1B_Result%Rayleigh_alt_bin_wind_info => &
                  L1B_Iterator%L1B(b)%WV_MDS%&
                  Meas_Wind_Profile(m)%Rayleigh_alt_bin_wind_info(r)
          end if

          L1B_Result%Rayleigh_Obs_Rangebin_Geoloc => &
               L1B_Iterator%L1B(b)%Geoloc_ADS%&
               Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r)
          L1B_Result%Rayleigh_Obs_alt_bin_wind_info => &
               L1B_Iterator%L1B(b)%WV_MDS%&
               Obs_Wind_Profile%Rayleigh_alt_bin_wind_info(r)

          if (L1B_Iterator%report_on_measurement_level) then
             valid_wind = &
                  (L1B_Result%Rayleigh_alt_bin_wind_info%bin_quality_flag &
                  .eq. 0)
          else
             valid_wind = &
                  (L1B_Result%Rayleigh_Obs_alt_bin_wind_info%bin_quality_flag &
                  .eq. 0)
          end if
          !  #]
       case(Mie_Channel)
          !  #[
          if (L1B_Iterator%report_on_measurement_level) then
             L1B_Result%Mie_Rangebin_Geoloc => &
                  L1B_Iterator%L1B(b)%Geoloc_ADS%&
                  Meas_Geoloc(m)%Mie_Rangebin_Geoloc(r)
             L1B_Result%Mie_alt_bin_wind_info => &
                  L1B_Iterator%L1B(b)%WV_MDS%&
                  Meas_Wind_Profile(m)%Mie_alt_bin_wind_info(r)
          end if

          L1B_Result%Mie_Obs_Rangebin_Geoloc => &
               L1B_Iterator%L1B(b)%Geoloc_ADS%&
               Obs_Geoloc%Mie_Rangebin_Geoloc(r)
          L1B_Result%Mie_Obs_alt_bin_wind_info => &
               L1B_Iterator%L1B(b)%WV_MDS%&
               Obs_Wind_Profile%Mie_alt_bin_wind_info(r)

          if (L1B_Iterator%report_on_measurement_level) then
             valid_wind = &
                  (L1B_Result%Mie_alt_bin_wind_info%bin_quality_flag .eq. 0)
          else
             valid_wind = &
                  (L1B_Result%Mie_Obs_alt_bin_wind_info%bin_quality_flag .eq. 0)
          end if
          !  #]
       case default
          write(value_txt,*,err=999) L1B_Iterator%channel
          error_flag = error_programming
          call logmsg(log_error,"ERROR in extract_next_L1B_result: "//&
               "invalid value for L1B_Iterator%channel: "//&
               trim(adjustl(value_txt)))
          return
       end select
       
       if (L1B_Iterator%extract_only_valid_wind_results) then
          if (.not. valid_wind) goto 111 ! step to next result
       end if
       !  #]
    end if

    return

999 call logmsg(log_error,"ERROR in extract_next_L1B_windresult: "//&
            "could not convert integer L1B_Iterator%channel "//&
            "to a string ...")
    error_flag = error_programming
    return

  end subroutine extract_next_L1B_result
    !  #]

  !---------------------------------------------
  subroutine init_L1B_Result(L1B_Result)
    !  #[
    type(L1B_ResultType), intent(out) :: L1B_Result ! output

    call InitDateTime(L1B_Result%DateTime)

    L1B_Result%BRC_number      = 0
    L1B_Result%Meas_number     = 0
    L1B_Result%rangebin_number = 0

    nullify(L1B_Result%Geoloc_of_DEM_Intersection)
    
    nullify(L1B_Result%Rayleigh_Rangebin_Geoloc)
    nullify(L1B_Result%Rayleigh_Obs_Rangebin_Geoloc)
    nullify(L1B_Result%Rayleigh_alt_bin_wind_info)
    nullify(L1B_Result%Rayleigh_Obs_alt_bin_wind_info)

    nullify(L1B_Result%Mie_Rangebin_Geoloc)
    nullify(L1B_Result%Mie_Obs_Rangebin_Geoloc)
    nullify(L1B_Result%Mie_alt_bin_wind_info)
    nullify(L1B_Result%Mie_Obs_alt_bin_wind_info)

  end subroutine init_L1B_Result
    !  #]
  !---------------------------------------------
end module L1B_Data_Extraction
