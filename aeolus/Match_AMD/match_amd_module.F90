module Match_AMD_Module
  !  #[ Description
  !
  !     this module contains the subroutines used to Match the 
  !     BRC locations to the available NWP profiles
  !     
  !     created 10-Nov-2006 by: J. de Kloe
  !
  ! Modifications:
  !   10-Nov-2006 J. de Kloe  defined a new directory for this module
  !   15-Feb-2007 J. de Kloe  fixed a bug for the dummy method
  !   12-Mar-2007 D. Tan      fixed a bug for the dummy method (lt/le)
  !   15-Mar-2007 J. de Kloe  removed some unused lines
  !   17-Apr-2007 D. Tan      Remove use_ECF switches.
  !   24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  !   29-May-2007 D. Tan      Remove some obsolete commented code
  !   28-Aug-2007 D. Tan      Remove references to obsolete routines
  !   03-Sep-2007 P. Poli     Remove references to obsolete routines II
  !   19-Oct-2007 P. Poli     split AMD_DataType in two parts:
  !                           AMD_HDR_DataType and AMD_BRC_DataType
  !   16-Jan-2008 J. de Kloe  phase out integer kind i_
  !   11-Jun-2009 J. de Kloe  bugfix in timediff comparison
  !   24-Aug-2010 D. Tan      Add blanks in two logmsgs
  !   19-Nov-2010 J. de Kloe  add error handling for 2 write statements
  !   20-Jul-2011 J. de Kloe  adapt to the 2 possible latlon-handlers
  !   24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  !   01-Dec-2011 J. de Kloe  adapted to workingdata changes
  !   12-Jan-2012 J. de Kloe  adapted to workingdata changes
  !   26-Jan-2012 J. de Kloe  adapted to workingdata changes
  !   27-Jan-2012 M. Rennie   bugfix in handling of 
  !                           closest_distance_in_timewindow
  !   09-Mar-2012 J. de Kloe  add use of l2b_meas_pcd_ads needed
  !                           for the Matchup_* definitions
  !   20-Jun-2012 J. de Kloe  fix a small typo in Matchup_Failed_timeanddistance
  !   06-Feb-2014 M. Rennie   Control for prints
  !   23-Jul-2015 M. Rennie   Bug fix, Fortran runtime error: End of record
  !   19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  !   09-May-2016 J. de Kloe  bugfix for AE-IPF-274
  !   10-Jun-2016 J. de Kloe  remove excess spaces in warning log msgs
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_DataStructure, only: AMD_BRC_DataType
  USE ReadAMDdata, only: ReadAMDfile
  USE L1B_Geoloc_ADS, only: Rangebin_Meas_Geoloc_type, &
                            Rangebin_Obs_Geoloc_type
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
                            AMD_Matchup_Params_type, &
                            Matchup_Dummy, Matchup_Nearest_Neighbour
  USE L2B_Proc_Settings, only: L2BP_Settings_type, scientific_debug
  USE Working_DataStructure, only: Meas_Level_Data_Type
  USE L2B_Meas_PCD_ADS, only: &
       Matchup_OK, Matchup_Failed_dummyprofnr, Matchup_Failed_timewindow, &
       Matchup_Failed_distance, Matchup_Failed_timeanddistance, &
       Matchup_Failed_invalid_method, Matchup_Undefined
  USE EE_CFI_Datatypes, only: IntAs, IntAuc, IntAl, GetIntAl,&
                              SetFAdoFull_or_Missing, &
                              missing_indicator_FAdoxy, &
                              DateTimeType, get_time_difference
  USE Logging, only: logmsg, log_science_warn, &
                     log_debug,log_info,log_progress,log_warn,log_error

  USE ErrorHandler, only: no_error, error_programming, &
       error_writing_file, error_reading_file, &
       error_opening_file, error_allocate
  USE ReadJobOrderData, only: JobOrderData_type
  USE Screening_L1B_Data, only: Screen_L1B_Data

  ! support modules

  ! define the default integer and real to be used by the program
  USE Numerics, only: r8_, &
                      missing_indicator_real, missing_real
  ! define some parameters for verbosity control
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define error parameters, and a program abort routine
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_opening_file
  USE LunManager, only: get_lun, free_lun
  USE LatLon_Handling, only: get_distance

  !  #]
  !  #[ Variables

  implicit none

  !  #]
contains
  !---------------------------------------------------------
  subroutine calc_timediff_and_distance(Meas_Level_Data, AMD_profile, &
                                        time_diff, distance)
    !  #[
    TYPE(AMD_BRC_DataType),     intent(in)  :: AMD_profile     ! input
    TYPE(Meas_Level_Data_Type), intent(in)  :: Meas_Level_Data ! input
    real(r8_),                  intent(out) :: time_diff       ! result
    real(r8_),                  intent(out) :: distance        ! result

    ! local variables

    ! variables to hold lat, lon, datetime for the L1B data
    real(r8_)          :: L1B_lat, L1B_lon ! in degrees
    TYPE(DateTimeType) :: L1B_datetime     ! struct
    
    ! variables to hold lat, lon, datetime for the AMD data
    real(r8_)          :: AMD_lat, AMD_lon   ! in degrees
    TYPE(DateTimeType) :: AMD_datetime       ! struct

    ! the Mie and Rayleigh channel might differ slightly in location
    ! when they have different rangebin altitudes (due to the 
    ! tilted incidence angle of the laser beam), but the difference
    ! is so small, compared to the BRC size, that I will ignore this
    ! for now. Also locations for upper and lower rangebins
    ! in a measurement differ a bit, but again I will ignore this for now,
    ! so just take a copy of the lat,lon values for a
    ! Mie rangebin halfway the profile
    L1B_lat = Meas_Level_Data%MieMeas%RangeGate(12)%lat
    L1B_lon = Meas_Level_Data%MieMeas%RangeGate(12)%lon
    
    L1B_datetime = Meas_Level_Data%meas_centroid_datetime

    ! calculate the time difference in [s] between
    ! the BRC and this AMD profile
    AMD_datetime = AMD_profile%Geoloc_ADS_off_nadir%DateTime ! [UTC]
    time_diff = get_time_difference(AMD_datetime,L1B_datetime)
    
    ! calculate the distance in [km] between the BRC and this AMD profile
    AMD_lat = AMD_profile%Geoloc_ADS_off_nadir%Latitude * &
                          1.e-6_r8_ ! [convert 10^-6 degN to degN] 
    AMD_lon = AMD_profile%Geoloc_ADS_off_nadir%Longitude * &
                          1.e-6_r8_ ! [convert 10^-6 degE to degE]
    distance = get_distance(L1B_lat,L1B_lon,AMD_lat,AMD_lon)

  end subroutine calc_timediff_and_distance
    !  #]
  subroutine Find_Matching_AMD_Profile(AMD, Meas_Level_Data, &
                  AMD_Matchup_Params, which_AMD_DSR, &
                  error_flag, AMD_DSR_for_dummy_matchup)
    !  #[ select the proper AMD struct for this location
    TYPE(AMD_BRC_DataType), dimension(:), pointer :: AMD      ! input
    TYPE(Meas_Level_Data_Type), intent(inout) :: Meas_Level_Data ! input/output
    TYPE(AMD_Matchup_Params_type), intent(in) :: AMD_Matchup_Params ! input
    integer,           intent(out)        :: which_AMD_DSR ! result    
    integer,           intent(out)        :: error_flag    ! output
    ! for internal tests only
    integer,           intent(in)         :: AMD_DSR_for_dummy_matchup ! input
    
    ! method:
    ! =>take the lat,lon values for the midpoint of the BRC
    ! =>walk along all available NWP profiles to see which one is nearest
    ! =>make sure the timedifference is within the allowed range

    ! REMARK: the iBRC parameter is included for compatibility with the
    ! previous code versions. As soon as a proper matching is implemented
    ! it should be removed from this interface.

    ! This routine combines AMD and L1B data, so hard to tell in which
    ! directory it should be. My preference is to keep it here. JK.

    !  #[ local variables

    ! a parameter that controls how many cases to print in one of
    ! the error messages
    integer, parameter :: max_cases = 10

    ! other variables
    integer        :: AllocStatus, i, count_cases
    integer        :: amd_profile
    integer        :: nr_of_AMD_profiles
    integer        :: closest_AMD_profile
    integer        :: matchup_QC
    real(r8_)      :: distance, closest_distance_all
    real(r8_)      :: closest_distance_in_timewindow
    real(r8_)      :: time_diff, closest_time_diff_all
    real(r8_)      :: closest_time_diff_in_range

    !character(len=maxlen_DateTime_KVT) :: txt_DateTime_KVT
    character(len=50)                  :: txt_val1, txt_val2
    character(len=5000)                :: txt
    character(len=50)                  :: txt_i

    ! some arrays to store the matchup result for each AMD profile
    ! for a given L1B BRC, to allow constructing some fancy
    ! error messages in case of trouble
    logical,   dimension(:), pointer :: profile_in_range
    logical,   dimension(:), pointer :: profile_in_timewindow
    real(r8_), dimension(:), pointer :: profile_time_diff
    real(r8_), dimension(:), pointer :: profile_distance
    !  #]

    !  #[ inits and checks
    error_flag = no_error
    which_AMD_DSR = -1
    nr_of_AMD_profiles = size(AMD)

    ! init the WD outputs
    Meas_Level_Data%AMD_Matchup_Result%matching_AMD_profile = -1
    Meas_Level_Data%AMD_Matchup_Result%distance = missing_indicator_FAdoxy
    Meas_Level_Data%AMD_Matchup_Result%time_difference = &
         missing_indicator_FAdoxy
    Meas_Level_Data%AMD_Matchup_Result%matchup_QC = Matchup_Undefined

    IF ( (AMD_Matchup_Params%Matchup_Method .ne. Matchup_Dummy) .and. &
         (AMD_Matchup_Params%Matchup_Method .ne. Matchup_Nearest_Neighbour)) &
         THEN
       Meas_Level_Data%AMD_Matchup_Result%matchup_QC = &
            Matchup_Failed_invalid_method 
       error_flag = error_reading_file
       call logmsg(log_error,"Error in Find_Matching_AMD_Profile: "//&
            "unknown or undefined Matchup_Method method. ")
       return
    END IF
    !  #]

    IF (AMD_Matchup_Params%Matchup_Method .eq. Matchup_Dummy) THEN
       !  #[ return a dummy result for the selected AMD profile
       IF (AMD_DSR_for_dummy_matchup .le. nr_of_AMD_profiles) THEN
          which_AMD_DSR = AMD_DSR_for_dummy_matchup

          IF (scientific_debug) THEN
            ! a test print
            print *,"Find_Matching_AMD_Profile dummy result; ",&
                 "which_AMD_DSR = ",which_AMD_DSR
          END IF

          call calc_timediff_and_distance(Meas_Level_Data,AMD(which_AMD_DSR), &
                                          time_diff, distance)
          Meas_Level_Data%AMD_Matchup_Result%matching_AMD_profile = &
               which_AMD_DSR
          Meas_Level_Data%AMD_Matchup_Result%matchup_QC = Matchup_OK
          Meas_Level_Data%AMD_Matchup_Result%distance = distance
          Meas_Level_Data%AMD_Matchup_Result%time_difference = time_diff

          return
       ELSE
          Meas_Level_Data%AMD_Matchup_Result%matchup_QC = &
               Matchup_Failed_dummyprofnr
          error_flag = error_reading_file
          call logmsg(log_error,"Error in Find_Matching_AMD_Profile: "//&
               "nr of BRCs exceeds nr of available AMD profiles. "//&
               "No match found for dummy match method.")
          return
       END IF
       !  #]
    END IF

    IF (AMD_Matchup_Params%Matchup_Method .eq. Matchup_Nearest_Neighbour) THEN
       !  #[ use the location+time for this BRC to select the AMD profile

       ! initialise
       closest_AMD_profile = -1
       ! these closest_distance values are positive by convention
       closest_distance_all            = -1._r8_
       closest_distance_in_timewindow  = -1._r8_
       ! these closest_time values are positive by convention
       closest_time_diff_all           = -1._r8_
       closest_time_diff_in_range      = -1._r8_

       nullify(profile_in_range,profile_in_timewindow,&
               profile_time_diff,profile_distance)
       allocate(profile_in_range(nr_of_AMD_profiles),&
                profile_in_timewindow(nr_of_AMD_profiles),&
                profile_time_diff(nr_of_AMD_profiles),&
                profile_distance(nr_of_AMD_profiles),&
                stat=AllocStatus)
       if (AllocStatus .ne. 0) then
          error_flag = error_allocate
          call logmsg(log_error,"Allocation problem "//&
                      "in Find_Matching_AMD_Profile")
          return
       end if

       profile_in_range(:)      = .false.
       profile_in_timewindow(:) = .false.
       profile_time_diff(:)     = missing_indicator_real
       profile_distance(:)      = missing_indicator_real

       AMD_loop: do amd_profile=1,nr_of_AMD_profiles
          !  #[

          ! no missing checks on AMD_lat, AMD_lon, AMD_datetime
          ! have been added yet (do we need them?)

          call calc_timediff_and_distance(Meas_Level_Data,AMD(amd_profile), &
                                          time_diff, distance)

          ! store for later use
          profile_time_diff(amd_profile) = time_diff ! may be negative
          profile_distance( amd_profile) = distance  ! should never be negative!

          ! remember overal closest timestep for all AMD profiles
          ! usefull for composing a logmsg afterwards
          ! when collocation fails
          if ( (abs(time_diff) .lt. closest_time_diff_all) .or. &
               (closest_time_diff_all .lt. 0._r8_)              ) then
             closest_time_diff_all   = abs(time_diff)
          end if
          
          ! remember overal closest location for all AMD profiles
          ! usefull for composing a logmsg afterwards
          ! when collocation fails
          if ( (distance .lt. closest_distance_all) .or. &
               (closest_distance_all .lt. 0._r8_)        ) then
             closest_distance_all = distance
          end if

          ! now only consider AMD profiles inside the allowed range
          if ( distance .le. &
               AMD_Matchup_Params%Max_Allowed_Distance) then

             ! remember that this profile was in range
             profile_in_range(amd_profile) = .true.

             ! remember closest timestep for AMD profiles within range
             ! usefull for composing a logmsg afterwards
             ! when collocation fails
             if ( (abs(time_diff) .lt. closest_time_diff_in_range) .or. &
                  (closest_time_diff_in_range .lt. 0._r8_)              ) then
                closest_time_diff_in_range = abs(time_diff)
             end if
          end if

          ! now only consider AMD profiles inside the allowed timewindow
          if ( abs(time_diff) .le. &
               AMD_Matchup_Params%Max_Allowed_Time_Diff) then

             ! remember that this profile was in the timewindow
             profile_in_timewindow(amd_profile) = .true.

             if ( (distance .lt. closest_distance_in_timewindow) .or. &
                  (closest_distance_in_timewindow .lt. 0._r8_)        ) then
                
                ! Remember overal closest location inside timewindow
                ! even if it is outside AMD_Matchup_Params%Max_Allowed_Distance
                ! This is usefull for composing a logmsg afterwards
                ! when collocation fails
                closest_distance_in_timewindow = distance
                
                if ( distance .le. &
                     AMD_Matchup_Params%Max_Allowed_Distance) then
                   ! remember the closest AMD profile in distance and time,
                   ! but only if both conditions are met
                   !print *,"switching to AMD profile: ",amd_profile
                   closest_AMD_profile = amd_profile
                end if
             end if

          end if

          !  #]
       end do AMD_loop

       IF (scientific_debug) THEN
         print *,"Find_Matching_AMD_Profile result:"
         print *,"closest_AMD_profile = ",closest_AMD_profile
       !print *,"closest_distance_in_timewindow = ",&
       !         closest_distance_in_timewindow
       !print *,"closest_distance_all           = ",&
       !         closest_distance_all
       !print *,"closest_time_diff_in_range     = ",&
       !         closest_time_diff_in_range
       !print *,"closest_time_diff_all          = ",&
       !         closest_time_diff_all

       END IF
       matchup_QC = Matchup_Undefined

       if (closest_AMD_profile .eq. -1) then
          !  #[ compose a proper error message to describe what went wrong
          txt = ""
          IF (scientific_debug) THEN
            print *,"AMD_Matchup_Params%Max_Allowed_Distance = ",&
                     AMD_Matchup_Params%Max_Allowed_Distance
            print *,"AMD_Matchup_Params%Max_Allowed_Time_Diff = ",&
                     AMD_Matchup_Params%Max_Allowed_Time_Diff
          END IF
          if ( closest_distance_all .gt. &
               AMD_Matchup_Params%Max_Allowed_Distance ) then
             call SetFAdoFull_or_Missing(&
                           closest_distance_all,txt_val1,error_flag)
             call SetFAdoFull_or_Missing(&
                           1._r8_*AMD_Matchup_Params%Max_Allowed_Distance,&
                           txt_val2,error_flag)
             txt = trim(txt)//&
                  " Distance criterium failed. Closest found AMD profile"//&
                  " is located at a distance of "//trim(txt_val1)//&
                  " [km] while the maximum allowed distance is "//&
                  trim(txt_val2)//" [km]"
             matchup_QC = Matchup_Failed_distance
          end if

          if ( abs(closest_time_diff_all) .gt. &
               AMD_Matchup_Params%Max_Allowed_Time_Diff) then 
             call SetFAdoFull_or_Missing(&
                           closest_time_diff_all,txt_val1,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(&
                           1._r8_*AMD_Matchup_Params%Max_Allowed_Time_Diff,&
                           txt_val2,error_flag)
             if (error_flag .ne. no_error) return
             txt = trim(txt)//&
                  " Timing criterium failed. AMD profile with smallest"//&
                  " time difference is separated by "//trim(txt_val1)//&
                  " [s] while the maximum allowed separation is "//&
                  trim(txt_val2)//" [s]"
             matchup_QC = Matchup_Failed_timewindow
          end if

          if (len_trim(txt) .eq. 0) then
             ! this may happen when there are some profiles inside the
             ! timewindow and some others inside the allowed range, 
             ! but when they do never occur both for the same profile....
             txt = "Some AMD profiles where within the allowed time window,"//&
                  " and some others where within the allowed range, but not"//&
                  " a single profile matched both conditions !!!!"
             
             txt = trim(txt)//" AMD profiles in range are:"
             count_cases = 0
             rangeloop: do i=1,size(profile_in_range)
                if (profile_in_range(i)) then
                   count_cases = count_cases + 1
                   write(txt_i,*,err=998) i
                   txt = trim(txt)//' '//trim(adjustl(txt_i))
                   call SetFAdoFull_or_Missing(&
                        profile_distance(i),txt_val1,error_flag)
                   txt = trim(txt)//' (dist = '//&
                        trim(adjustl(txt_val1))//' km;'
                   call SetFAdoFull_or_Missing(&
                        profile_time_diff(i),txt_val1,error_flag)
                   txt = trim(txt)//' timediff = '//&
                        trim(adjustl(txt_val1))//' s)'

                   if (count_cases .eq. max_cases) then
                      txt = trim(txt)//&
                           ' [more cases remain, not printing them]'
                      exit rangeloop
                   end if
                end if
             end do rangeloop

             txt = trim(txt)//" AMD profiles in the timewindow are:"
             count_cases = 0
             timewindowloop: do i=1,size(profile_in_timewindow)
                if (profile_in_timewindow(i)) then
                   count_cases = count_cases + 1
                   write(txt_i,*,err=998) i
                   txt = trim(txt)//' '//trim(adjustl(txt_i))
                   call SetFAdoFull_or_Missing(&
                        profile_distance(i),txt_val1,error_flag)
                   txt = trim(txt)//' (dist = '//&
                        trim(adjustl(txt_val1))//' km;'
                   call SetFAdoFull_or_Missing(&
                        profile_time_diff(i),txt_val1,error_flag)
                   txt = trim(txt)//' timediff = '//&
                        trim(adjustl(txt_val1))//' s)'
                   if (count_cases .eq. max_cases) then
                      txt = trim(txt)//&
                           ' [more cases remain, not printing them]'
                      exit timewindowloop
                   end if
                end if
             end do timewindowloop

             matchup_QC = Matchup_Failed_timeanddistance
          end if

          Meas_Level_Data%AMD_Matchup_Result%matchup_QC = matchup_QC

          ! note: the precision is reduced here to REALACC(2)
          ! to allow the test suite to compare the 2 different latlon handlers
          ! that we have implemented. These typically produce differences
          ! in the order of 0.5% so REALACC(2) should cover this.
          call logmsg(log_science_warn, &
               "Warning in Find_Matching_AMD_Profile: "//&
               "Could not find matching AMD profile. "//&
               trim(txt),realacc_precision=2)

          ! clean up
          deallocate(profile_in_range, profile_in_timewindow, &
                     profile_time_diff,profile_distance)

          return
          !  #]
       end if

       ! note the result in WorkingData to enable reporting to the product file
       ! (closest_AMD_profile should never be -1 at this point!)
       Meas_Level_Data%AMD_Matchup_Result%matching_AMD_profile = &
            closest_AMD_profile
       Meas_Level_Data%AMD_Matchup_Result%matchup_QC = Matchup_OK
       Meas_Level_Data%AMD_Matchup_Result%distance = &
            profile_distance(closest_AMD_profile)
       Meas_Level_Data%AMD_Matchup_Result%time_difference = &
            profile_time_diff(closest_AMD_profile)

       ! report the selected AMD profile
       which_AMD_DSR = closest_AMD_profile

       ! clean up
       deallocate(profile_in_range, profile_in_timewindow, &
                  profile_time_diff,profile_distance)
       !  #]
    END IF

    return

    !  #[ error handlers
998 print *,"Find_Matching_AMD_Profile:"
    print *,"Could not convert i to a string, i =  ",i
    error_flag = error_writing_file
    return
    !  #]

  end subroutine Find_Matching_AMD_Profile
    !  #]
  !---------------------------------------------------------
end module Match_AMD_Module
