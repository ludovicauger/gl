module WindResultExtraction
  !  #[ Description
  !
  !     a module to define a datastructure and algorithm
  !     that can be used to iterate over individual L2B wind
  !     results, in order to allow decoupling of the interfacing
  !     between the L2B datastructures and the ODB interfacing
  !     needed at ECMWF.
  !     
  !     created by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 02-Nov-2011 J. de Kloe    Initial version
  ! 24-Nov-2011 J. de Kloe    adapted to l2b_pcd changes
  ! 15-Dec-2011 J. de Kloe    adapted to removal of N_BRC_in_group
  ! 15-Dec-2011 J. de Kloe    correct a few typos
  ! 01-Mar-2012 J. de Kloe    adapt to changes in l2bc_datastructure
  ! 17-Feb-2014 M. Rennie     Remove print
  !
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Geoloc_ADS, only: WindResult_Geolocation_type
  USE L2B_Mie_Wind_PCD_ADS, only: Mie_Wind_QC_Type
  USE L2B_Rayleigh_Wind_PCD_ADS, only: Rayleigh_Wind_QC_Type
  USE L2B_Mie_MDS, only: L2B_MieWindResult_type
  USE L2B_Rayleigh_MDS, only: L2B_RayleighWindResult_type
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType
  USE L2B_parameters, only: Obs_Type_undefined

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

  TYPE WindResultIteratorType
     !  #[ a type to keep track of the wind result iteration status

     integer :: struct_was_properly_initialised

     TYPE(L2BC_HDR_DataType), pointer :: L2BC_Headers
     TYPE(L2BC_BRC_DataType), pointer :: L2B

     integer :: channel ! ! Mie or Rayleigh?
     logical :: extract_only_valid_results
     integer :: last_reported_wind_id

  END type WindResultIteratorType
     !  #]

  ! define a canary parameter, which helps tracking the mistake
  ! of using an uninitialised profile struct
  integer, parameter :: iterator_canary = 468023579

  TYPE WindResultType
     !  #[ a type to hold pointers to and copies of information
     !     to be exported to the ODB interface

     ! common variables
     type(DateTimeType) :: Start_of_Obs_DateTime
     integer            :: Obs_Type ! clear or cloud?
     integer            :: wind_id
     type(WindResult_Geolocation_type), pointer :: Geolocation

     ! only to be filled in case of extracting Rayleigh winds
     type(L2B_RayleighWindResult_type), pointer :: Rayleigh_Wind_Result
     type(Rayleigh_Wind_QC_Type),       pointer :: Rayleigh_Wind_QC

     ! only to be filled in case of extracting Mie winds
     type(L2B_MieWindResult_type), pointer :: Mie_Wind_Result
     type(Mie_Wind_QC_Type),       pointer :: Mie_Wind_QC

  END type WindResultType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module.
  !  #]
contains
  !---------------------------------------------
  subroutine init_WindResultIterator(L2BC_Headers, L2B, channel, &
                  extract_only_valid_results, WindResultIterator)
    !  #[
    TYPE(L2BC_HDR_DataType), target, intent(in) :: L2BC_Headers   ! input
    TYPE(L2BC_BRC_DataType), target, intent(in) :: L2B    ! input
    integer, intent(in) :: channel                        ! input
    logical, intent(in) :: extract_only_valid_results     ! input
    TYPE(WindResultIteratorType), intent(out) :: WindResultIterator ! result
 
    ! init the counters
    WindResultIterator%channel = channel ! Mie or Rayleigh?
    WindResultIterator%extract_only_valid_results = &
         extract_only_valid_results
    WindResultIterator%last_reported_wind_id = 0

    ! set pointers to the data
    WindResultIterator%L2BC_Headers => L2BC_Headers
    WindResultIterator%L2B          => L2B

    ! Fill this item with a well defined non-zero value
    ! This will give a good chance of detecting the case where we use
    ! a non-initialised WindResultIterator, and enables giving a warning
    ! to protect ourselves from programming mistakes ...
    WindResultIterator%struct_was_properly_initialised = iterator_canary

  end subroutine init_WindResultIterator
    !  #]
  subroutine rewind_WindResultIterator(WindResultIterator, error_flag)
    !  #[
    TYPE(WindResultIteratorType), &
         intent(inout) :: WindResultIterator ! modified
    integer, intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    ! check the canary !
    if (WindResultIterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in rewind_WindResultIterator: "//&
            "WindResultIterator should be initialised before use!")
       return
    end if

    ! reset the counter
    WindResultIterator%last_reported_wind_id = 0

  end subroutine rewind_WindResultIterator
    !  #]
  subroutine get_num_wind_results(WindResultIterator, num_winds, error_flag)
    !  #[
    type(WindResultIteratorType), intent(inout) :: WindResultIterator ! input
    ! but since I iterate over it, and then reset, the internal state changes
    ! so this should have intent(inout)
    integer, intent(out) :: num_winds  ! result
    integer, intent(out) :: error_flag ! output

    ! returns the number of wind results that can be retrieved
    ! by calling the extract_next_wind_result subroutine below over
    ! and over again.

    ! init
    error_flag = no_error

    ! check the canary !
    if (WindResultIterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in get_num_wind_results: "//&
            "WindResultIterator should be initialised before use!")
       return
    end if

    ! fill the result
    if (WindResultIterator%channel .eq. Mie_Channel) then
       num_winds = size(WindResultIterator%L2B%Mie_Wind_MDS)
    elseif (WindResultIterator%channel .eq. Rayleigh_Channel) then
       num_winds = size(WindResultIterator%L2B%Rayleigh_Wind_MDS)
    else ! error: report invalid channel
       call report_invalid_channel(WindResultIterator,"get_num_wind_results")
       error_flag = error_programming
       return
    end if

  end subroutine get_num_wind_results
    !  #]
  subroutine extract_next_windresult(WindResultIterator, WindResult, error_flag)
    !  #[
    type(WindResultIteratorType), intent(inout) :: WindResultIterator
    ! iterator must have intent(inout) since its internal state will
    ! change to reflect the iteration progress
    type(WindResultType), intent(out) :: WindResult ! output
    integer, intent(out) :: error_flag ! output

    ! returns a structure holding all relevant data for a single L2B wind 
    ! result, i.e. wind_mds, geolocation and pcd

    ! local variables
    integer :: num_winds, wind_id
    logical :: hlos_wind_valid

    ! init
    error_flag = no_error

    ! check the canary !
    if (WindResultIterator%struct_was_properly_initialised .ne. &
         iterator_canary) then
       error_flag = error_programming
       call logmsg(log_error,"ERROR in extract_next_windresult: "//&
            "WindResultIterator should be initialised before use!")
       return
    end if

111 continue

    call init_WindResult(WindResult)

    ! handle the looping details needed to iterate to the next wind
    wind_id = WindResultIterator%last_reported_wind_id+1

    if (WindResultIterator%channel .eq. Mie_Channel) then
       num_winds = size(WindResultIterator%L2B%Mie_Wind_MDS)
    elseif (WindResultIterator%channel .eq. Rayleigh_Channel) then
       num_winds = size(WindResultIterator%L2B%Rayleigh_Wind_MDS)
    else
       goto 998 ! error: report invalid channel
    end if

    if (wind_id .gt. num_winds) then
       error_flag = stop_iteration
       return
    end if

    !print *,"Using wind_id: = ",wind_id

    ! store for use during next call
    WindResultIterator%last_reported_wind_id = wind_id

    ! copy or point to the actual data
    WindResult%wind_id = wind_id

    select case(WindResultIterator%channel)
    case(Mie_Channel)
       !  #[
       WindResult%Start_of_Obs_DateTime = &
            WindResultIterator%L2B%Mie_Geoloc_ADS(wind_id)%&
            WindResult_Geolocation%DateTime_Start

       WindResult%Obs_Type = &
            WindResultIterator%L2B%Mie_Wind_MDS(wind_id)%&
            WindResult%observation_type

       WindResult%Geolocation => &
            WindResultIterator%L2B%Mie_Geoloc_ADS(wind_id)%&
            WindResult_Geolocation

       WindResult%Mie_Wind_Result => &
            WindResultIterator%L2B%Mie_Wind_MDS(wind_id)%WindResult

       WindResult%Mie_Wind_QC => &
            WindResultIterator%L2B%Mie_Wind_PCD_ADS(wind_id)%Mie_Wind_QC

       hlos_wind_valid = WindResult%Mie_Wind_Result%Validity_Flag
       !  #]
    case(Rayleigh_Channel)
       !  #[
       WindResult%Start_of_Obs_DateTime = &
            WindResultIterator%L2B%Rayleigh_Geoloc_ADS(wind_id)%&
            WindResult_Geolocation%DateTime_Start

       WindResult%Obs_Type = &
            WindResultIterator%L2B%Rayleigh_Wind_MDS(wind_id)%&
            WindResult%observation_type

       WindResult%Geolocation => &
            WindResultIterator%L2B%Rayleigh_Geoloc_ADS(wind_id)%&
            WindResult_Geolocation

       WindResult%Rayleigh_Wind_Result => &
            WindResultIterator%L2B%Rayleigh_Wind_MDS(wind_id)%WindResult
       
       WindResult%Rayleigh_Wind_QC     => &
            WindResultIterator%L2B%Rayleigh_Wind_PCD_ADS(wind_id)%&
            Rayleigh_Wind_QC

       hlos_wind_valid = WindResult%Rayleigh_Wind_Result%Validity_Flag
       !  #]
    case default
       goto 998 ! error: report invalid channel
    end select

    if (WindResultIterator%extract_only_valid_results) then
       if (.not. hlos_wind_valid) goto 111 ! step to next result, if possible
    end if

    return

998 call report_invalid_channel(WindResultIterator,"extract_next_windresult")
    error_flag = error_programming
    return

  end subroutine extract_next_windresult
    !  #]
  !---------------------------------------------
  subroutine init_WindResult(WindResult)
    !  #[
    type(WindResultType), intent(out) :: WindResult ! output

    call InitDateTime(WindResult%Start_of_Obs_DateTime)

    WindResult%Obs_Type = Obs_Type_undefined
    WindResult%wind_id  = 0

    nullify(WindResult%Geolocation)
    nullify(WindResult%Rayleigh_Wind_Result)
    nullify(WindResult%Rayleigh_Wind_QC)
    nullify(WindResult%Mie_Wind_Result)
    nullify(WindResult%Mie_Wind_QC)

  end subroutine init_WindResult
    !  #]
  subroutine report_invalid_channel(WindResultIterator,name)
    !  #[
    ! a little routine to report when a channel setting is invalid
    ! error: report invalid channel
    type(WindResultIteratorType), intent(in) :: WindResultIterator
    character(len=*),             intent(in) :: name

    ! local variables
    character(len=35) :: value_txt

    write(value_txt,*,err=999) WindResultIterator%channel
    call logmsg(log_error,"ERROR in "//trim(name)//": "//&
         "invalid value for WindResultIterator%channel: "//&
         trim(adjustl(value_txt)))
    return

999 call logmsg(log_error,"ERROR in report_invalid_channel: "//&
            "could not convert integer WindResultIterator%channel "//&
            "to a string ...")
    return

  end subroutine report_invalid_channel
    !  #]
  !---------------------------------------------
end module WindResultExtraction
