module Construct_Obs
  !  #[ Description:

  !     A module to
  !     -construct the observations based on the results 
  !      of the classification algorithm
  !
  ! created:       15-Sep-2006, by:
  !                 P. Poli and J. de Kloe (METEO FRANCE and KNMI)
  ! Modifications: 
  !   15-Sep-2006 Paul Poli, Code moved from Classification
  !
  !   06-Oct-2006 J. de Kloe added use of the WorkingDataType
  !   23-Oct-2006 D. Tan     Use of WorkingDataType for old L2B-working
  !   28-Aug-2007 D. Tan     Remove use of old L1B-working
  !   03-Sep-2007 P. Poli    change L2BC_DataType to L2BC_BRC_DataType
  !   05-Oct-2007 J. de Kloe taken out the filling of the weights and moved 
  !                          it to the new Meas_Selection_Weighting module
  !   16-Jan-2008 J. de Kloe phase out integer kind i_
  !   23-Oct-2008 J. de Kloe added some code to fill nr of pulses fields
  !                          in the Mie and Rayleigh MDS
  !   08-Jan-2010 J. de Kloe added filling of backscatter_ratio and
  !                          Applied_ScatRatio_Method in 
  !                          L2B%PCD_ADS%*Classification_QC
  !                          and removed some obsolete code.
  !   09-Feb-2010 C. Payan   intent(inout) fixed for WorkingData in
  !                          Construct_Rayleigh_Obs and Construct_Mie_Obs
  !   27-May-2011 J. de Kloe add filling of the new count fields
  !   27-May-2011 J. de Kloe add a second check on weight>0. for consistency
  !   27-May-2011 J. de Kloe change prints to logmsg calls
  !   01-Sep-2011 J. de Kloe adapted to several interface changes
  !   06-Sep-2011 J. de Kloe corrected typo in filling Mie_MDS%P with missing
  !   07-Sep-2011 J. de Kloe add filling of Which_L1B_Meas_within_this_BRC and
  !                          Which_L1B_BRC fields
  !   14-Nov-2011 J. de Kloe cleanup the printing routine
  !   16-Nov-2011 J. de Kloe change IntAs to IntAus in a number of places, 
  !                          for counters that never can become negative.
  !   24-Nov-2011 J. de Kloe adapted to l2b_pcd changes
  !   02-Dec-2011 J. de Kloe adapted to workingdata changes
  !   12-Dec-2011 J. de Kloe adapted to workingdata changes
  !   03-Jan-2012 J. de Kloe adapted to workingdata changes
  !   10-Jan-2012 J. de Kloe rewrite (simplify) Print_Constr_Obs_*
  !   26-Jan-2012 J. de Kloe adapted to workingdata changes (Mie channel)
  !   02-Feb-2012 J. de Kloe adapted to workingdata changes (Rayl. channel)
  !   28-Feb-2012 J. de Kloe adapt to interface changes
  !   15-Mar-2012 J. de Kloe fix a bug in handling of measurements
  !                          during obs construction
  !   20-Mar-2012 J. de Kloe fix a stupid measurement indexing bug
  !   26-Feb-2015 J. de Kloe add some safety checks for the id counters
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Parameters, only: nr_of_classes, GetClassTypeText
  USE Working_DataStructure, only: WorkingDataType, &
       get_Rayl_nr_of_cloud_points, get_Rayl_nr_of_clear_points, &
       get_Mie_nr_of_cloud_points, get_Mie_nr_of_clear_points, &
       get_Mie_nr_of_missing_points, get_Rayl_nr_of_missing_points, &
       WD_MieRangeGateType      => MieRangeGateType,&
       WD_RayleighRangeGateType => RayleighRangeGateType, &
       MieProfileType, MieWindResultType, &
       RayleighProfileType, RayleighWindResultType, &
       AddMieProfileToGroup, AddMieWindResultToGroup, &
       AddRaylProfileToGroup, AddRaylWindResultToGroup
  USE EE_CFI_Datatypes,  only: IntAuc,IntAc,IntAus, maxval_IntAul, &
                               missing_indicator_IntAus

  !support modules
  USE Numerics, only: r8_, missing_real
  USE ErrorHandler, only: no_error, error_programming, error_program_usage
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates

  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none
  !  #]
  !  #[ Module interface

  ! all routines/functions are public unless stated otherwise below
  private Constr_Rayl_Meas_String, Constr_Mie_Meas_String

  !  #]
contains
  !---------------------------------------------
  ! public subroutines
  !---------------------------------------------
  subroutine Construct_Rayleigh_Obs(WorkingData, rayl_group_nr, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData   ! input/output
    integer,               intent(in)    :: rayl_group_nr ! temporary item
    integer,               intent(out)   :: error_flag    ! output

    ! local variables
    integer :: r,m,class, count
    integer :: nr_cases_of_this_class
    integer :: id, first_meas, last_meas
    character(len=30) :: class_str, profile_id_str, id_str
    TYPE(RayleighProfileType),    pointer :: new_RayleighProfile
    TYPE(RayleighWindResultType), pointer :: new_wind_result

    ! init
    error_flag = no_error
    nullify(new_RayleighProfile)
    nullify(new_wind_result)

    first_meas = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
    last_meas  = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas

    ! Algorithm:
    ! -loop over the possible classes (cloud/no_cloud)
    ! -count if there are any valid measurements in this class (on any level!)
    !  for this group
    ! -if there are some, add a new profile

    loopclasses: DO class = 1,nr_of_classes
       !  #[ count number of occurrences of this class
       nr_cases_of_this_class = 0
       measloop1: DO m = first_meas, last_meas
          rangegateloop1: DO r=1, N_range_gates
             IF (WorkingData%Meas_Level_Data(m)%&
                  RayleighMeas%RangeGate(r)%class .eq. class) THEN
                IF (WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%weight .gt. 0._r8_) &
                     nr_cases_of_this_class = nr_cases_of_this_class + 1
             END IF
          END DO rangegateloop1
       END DO measloop1
       !  #]
       addobs: IF (nr_cases_of_this_class .gt. 0) THEN
          ! OK, measurements of this class are present
          ! on some level and for some measurement, somewhere in this BRC
          ! so create a new profile for it.
          call AddRaylProfileToGroup(&
                  WorkingData%Rayleigh_Group_Results(rayl_group_nr),&
                  new_RayleighProfile,error_flag)
          IF (error_flag .ne. no_error) return

          ! assign a unique id to this profile
          if ( WorkingData%last_used_rayl_profile_id .ge. &
               maxval_IntAul) then
             call logmsg(log_error,"too many Rayleigh profiles have been "//&
                  "generated! The profile_id field can no longer "//&
                  "be updated, and not all results can be stored in "//&
                  "the output product. Probably you are feeding the "//&
                  "processor to much data at once, or you try to use "//&
                  "too small accumulation length. Please select part "//&
                  "of the input data using the timewindow settings "//&
                  "in the joborder file or adjust grouping or other "//&
                  "settings to generate larger accumulations and try "//&
                  "again.")
             error_flag = error_program_usage
             return
          end if
          id = WorkingData%last_used_rayl_profile_id+1
          new_RayleighProfile%profile_id = id
          WorkingData%last_used_rayl_profile_id = id

          write(class_str,*,err=997) class
          write(profile_id_str,*,err=998) new_RayleighProfile%profile_id

          call logmsg(log_info,"Succesfully added a Rayleigh profile for "//&
               "class: "//trim(adjustl(class_str))//&
               " = "//trim(GetClassTypeText(class)))
          call logmsg(log_debug,"profile_id = "//&
               trim(adjustl(profile_id_str)))

          rangegateloop2: DO r=1, N_range_gates
             !  #[
             ! count at each level how many cases we have of this class
             nr_cases_of_this_class = 0
             measloop2: DO m = first_meas, last_meas
                IF (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                     RangeGate(r)%class .eq. class) THEN
                   IF (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                                   RangeGate(r)%weight .gt. 0._r8_) THEN
                      nr_cases_of_this_class = nr_cases_of_this_class + 1
                   END IF ! select weight > 0
                END IF ! select class
             END DO measloop2

             if (nr_cases_of_this_class .gt. 0) then
                ! allocate a new windresult
                call AddRaylWindResultToGroup(&
                           WorkingData%Rayleigh_Group_Results(rayl_group_nr),&
                           new_RayleighProfile,new_wind_result,r,error_flag)
                IF (error_flag .ne. no_error) return
                
                ! remember which class this observation has (cloud/nocloud)
                ! this is needed since only the observation types that
                ! contain data are defined, so the order is not known a priori
                new_wind_result%observation_type = class
                ! is identical to:
                !new_RayleighProfile%wrp(r)%wind_result%observation_type = class

                ! assign a unique id to this bin observation
                if ( WorkingData%last_used_rayl_wind_result_id .ge. &
                     maxval_IntAul) then
                   call logmsg(log_error,"too many Rayleigh winds have been "//&
                        "generated! The wind_result_id field can no longer "//&
                        "be updated, and not all results can be stored in "//&
                        "the output product. Probably you are feeding the "//&
                        "processor to much data at once, or you try to use "//&
                        "too small accumulation length. Please select part "//&
                        "of the input data using the timewindow settings "//&
                        "in the joborder file or adjust grouping or other "//&
                        "settings to generate larger accumulations and try "//&
                        "again.")
                   error_flag = error_program_usage
                   return
                end if
                id = WorkingData%last_used_rayl_wind_result_id+1
                new_wind_result%wind_result_id = id
                WorkingData%last_used_rayl_wind_result_id = id

                ! remember the count for this class in the work structure
                new_wind_result%N_Meas_in_class = &
                     int(nr_cases_of_this_class,IntAus)

                ! define the Map for the Observation for this level
                ! (fill the Which_L2B_wind_result_id field)
                count = 0
                measloop3: DO m = first_meas, last_meas
                   IF (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                        RangeGate(r)%class .eq. class) THEN
                      IF (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                           RangeGate(r)%weight .gt. 0._r8_) THEN
                         WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                              RangeGate(r)%Which_L2B_wind_result_id = id
                         count = count+1
                      END IF ! select weight > 0
                   END IF ! select class
                END DO measloop3

                write(id_str,*,err=996) id
                call logmsg(log_debug,"Added Rayleigh wind_result with "//&
                     "counter set to: "//trim(adjustl(id_str))//&
                     " to Rayleigh profile with id "//&
                     trim(adjustl(profile_id_str)))
             end if
             !  #]
          END DO rangegateloop2

       ELSE
          write(class_str,*,err=997) class
          call logmsg(log_info,"Not added a Rayleigh profile for: "//&
               "class: "//trim(adjustl(class_str))//" = "//&
               trim(GetClassTypeText(class)))
       END IF addobs

    END DO loopclasses

    return

996 call logmsg(log_error,"ERROR in Construct_Rayleigh_Obs: "//&
         "could not convert integer id to string")
    error_flag = error_programming
    return

997 call logmsg(log_error,"ERROR in Construct_Rayleigh_Obs: "//&
         "could not convert integer class to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Construct_Rayleigh_Obs: "//&
         "could not convert integer new_RayleighProfile%profile_id "//&
         "to string")
    error_flag = error_programming
    return

  end subroutine Construct_Rayleigh_Obs
    !  #]
  subroutine Construct_Mie_Obs(WorkingData, mie_group_nr, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData  ! input/output
    integer,               intent(in)    :: mie_group_nr ! temporary item
    integer,               intent(out)   :: error_flag   ! output

    ! local variables
    integer :: r,m,class
    integer :: nr_cases_of_this_class
    integer :: id, first_meas, last_meas
    character(len=35) :: class_str, profile_id_str, id_str
    TYPE(MieProfileType),    pointer :: new_MieProfile
    TYPE(MieWindResultType), pointer :: new_wind_result

    ! init
    error_flag = no_error
    nullify(new_MieProfile)
    nullify(new_wind_result)

    first_meas = WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas
    last_meas  = WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas

    ! algorithm:
    ! -loop over the possible classes (cloud/no_cloud)
    ! -count if there are any valid measurements in this class (on any level!)
    !  for this group
    ! -if there are some, add a new profile

    loopclasses: DO class = 1,nr_of_classes
       !  #[ count number of occurrences of this class
       nr_cases_of_this_class = 0
       measloop1: DO m = first_meas, last_meas
          rangegateloop1: DO r=1, N_range_gates
             IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                  RangeGate(r)%class .eq. class) THEN
                IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                     RangeGate(r)%weight .gt. 0._r8_) &
                     nr_cases_of_this_class = nr_cases_of_this_class + 1
             END IF
          END DO rangegateloop1
       END DO measloop1
       !  #]
       addobs: IF (nr_cases_of_this_class .gt. 0) THEN
          ! OK, measurements of this class are present
          ! on some level and for some measurement, somewhere in this 
          ! group so create a new profile for it.
          call AddMieProfileToGroup(&
                  WorkingData%Mie_Group_Results(mie_group_nr),&
                  new_MieProfile,error_flag)
          IF (error_flag .ne. no_error) return

          ! assign a unique id to this profile
          if ( WorkingData%last_used_mie_profile_id .ge. &
               maxval_IntAul) then
             call logmsg(log_error,"too many Mie profiles have been "//&
                  "generated! The profile_id field can no longer "//&
                  "be updated, and not all results can be stored in "//&
                  "the output product. Probably you are feeding the "//&
                  "processor to much data at once, or you try to use "//&
                  "too small accumulation length. Please select part "//&
                  "of the input data using the timewindow settings "//&
                  "in the joborder file or adjust grouping or other "//&
                  "settings to generate larger accumulations and try "//&
                  "again.")
             error_flag = error_program_usage
             return
          end if
          id = WorkingData%last_used_mie_profile_id+1
          new_MieProfile%profile_id = id
          WorkingData%last_used_mie_profile_id = id

          write(class_str,*,err=997) class
          write(profile_id_str,*,err=998) new_MieProfile%profile_id

          call logmsg(log_info,"Succesfully added a Mie profile for "//&
               "class: "//trim(adjustl(class_str))//&
               " = "//trim(GetClassTypeText(class)))
          call logmsg(log_debug,"profile_id = "//&
               trim(adjustl(profile_id_str)))

          rangegateloop2: DO r=1, N_range_gates
             !  #[
             ! count at each level how many cases we have of this class
             nr_cases_of_this_class = 0
             measloop2: DO m = first_meas, last_meas
                IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                     RangeGate(r)%class .eq. class) THEN
                   IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                                   RangeGate(r)%weight .gt. 0._r8_) THEN
                      nr_cases_of_this_class = nr_cases_of_this_class + 1
                   END IF ! select weight > 0
                END IF ! select class
             END DO measloop2
             
             if (nr_cases_of_this_class .gt. 0) then
                ! allocate a new windresult
                call AddMieWindResultToGroup(&
                           WorkingData%Mie_Group_Results(mie_group_nr),&
                           new_MieProfile,new_wind_result,r,error_flag)
                IF (error_flag .ne. no_error) return
             
                ! remember which class this observation has (cloud/nocloud)
                ! this is needed since only the observation types that
                ! contain data are defined, so the order is not known a priori
                new_wind_result%observation_type = class
                ! is identical to:
                !new_MieProfile%wrp(r)%wind_result%observation_type = class

                ! assign a unique id to this bin observation
                if ( WorkingData%last_used_mie_wind_result_id .ge. &
                     maxval_IntAul) then
                   call logmsg(log_error,"too many Mie winds have been "//&
                        "generated! The wind_result_id field can no longer "//&
                        "be updated, and not all results can be stored in "//&
                        "the output product. Probably you are feeding the "//&
                        "processor to much data at once, or you try to use "//&
                        "too small accumulation length. Please select part "//&
                        "of the input data using the timewindow settings "//&
                        "in the joborder file or adjust grouping or other "//&
                        "settings to generate larger accumulations and try "//&
                        "again.")
                   error_flag = error_program_usage
                   return
                end if
                id = WorkingData%last_used_mie_wind_result_id+1
                new_wind_result%wind_result_id = id
                WorkingData%last_used_mie_wind_result_id = id

                ! remember the count for this class in the work structure
                new_wind_result%N_Meas_in_class = &
                     int(nr_cases_of_this_class,IntAus)

                ! define the Map for the Observation for this level
                ! (fill the Which_L2B_obs field)
                measloop3: DO m = first_meas, last_meas
                   IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                        RangeGate(r)%class .eq. class) THEN
                      IF (WorkingData%Meas_Level_Data(m)%MieMeas%&
                           RangeGate(r)%weight .gt. 0._r8_) THEN
                         WorkingData%Meas_Level_Data(m)%MieMeas%&
                              RangeGate(r)%Which_L2B_wind_result_id = id
                      END IF ! select weight > 0
                   END IF ! select class
                END DO measloop3
                
                write(id_str,*,err=996) id
                call logmsg(log_debug,"Added Mie wind_result with "//&
                     "counter set to: "//trim(adjustl(id_str))//&
                     " to Mie profile with id "//trim(adjustl(profile_id_str)))
             end if
             !  #]
          END DO rangegateloop2

       ELSE
          write(class_str,*,err=997) class
          call logmsg(log_info,"Not added a Mie profile for: "//&
               "class: "//trim(adjustl(class_str))//" = "//&
               trim(GetClassTypeText(class)))
       END IF addobs

    END DO loopclasses

    return

996 call logmsg(log_error,"ERROR in Construct_Mie_Obs: "//&
         "could not convert integer id to string")
    error_flag = error_programming
    return

997 call logmsg(log_error,"ERROR in Construct_Mie_Obs: "//&
         "could not convert integer class to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in Construct_Mie_Obs: "//&
         "could not convert integer new_MieProfile%profile_id "//&
         "to string")
    error_flag = error_programming
    return

  end subroutine Construct_Mie_Obs
    !  #]
  !---------------------------------------------
  ! private helper subroutines
  !---------------------------------------------
  ! 4 helper functions for the Print_Constr_Obs_Matched routine below
  function Constr_Rayl_Meas_String(WorkingData,group_nr,r) result(txt)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData ! input
    integer,               intent(in) :: group_nr ! input
    integer,               intent(in) :: r   ! input
    character(len=14)                 :: txt ! result
 
    ! local variables
    integer :: rayleigh_nr_of_missing_points
    integer :: rayleigh_nr_of_cloud_points
    integer :: rayleigh_nr_of_clear_points 

    rayleigh_nr_of_cloud_points = &
         get_Rayl_nr_of_cloud_points(WorkingData,group_nr,r)
    rayleigh_nr_of_clear_points = &
         get_Rayl_nr_of_clear_points(WorkingData,group_nr,r)
    rayleigh_nr_of_missing_points = &
         get_Rayl_nr_of_missing_points(WorkingData,group_nr,r)

    if ( (rayleigh_nr_of_cloud_points .eq. -1) .or. &
         (rayleigh_nr_of_clear_points .eq. -1) .or. &
         (rayleigh_nr_of_missing_points .eq. -1)    ) then
       ! signal an error
       txt = "ERROR"
       return
    end if
    
    write(txt,"(i4,1x,i4,1x,i4)") rayleigh_nr_of_missing_points, &
                                  rayleigh_nr_of_cloud_points, &
                                  rayleigh_nr_of_clear_points 

  end function Constr_Rayl_Meas_String
  !  #]
  function Constr_Mie_Meas_String(WorkingData,group_nr,r) result(txt)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData ! input
    integer,               intent(in) :: group_nr ! input
    integer,               intent(in) :: r   ! input
    character(len=14)                 :: txt ! result
 
    ! local variables
    integer :: mie_nr_of_missing_points
    integer :: mie_nr_of_cloud_points
    integer :: mie_nr_of_clear_points 

    mie_nr_of_cloud_points = get_Mie_nr_of_cloud_points(WorkingData,group_nr,r)
    mie_nr_of_clear_points = get_Mie_nr_of_clear_points(WorkingData,group_nr,r)
    mie_nr_of_missing_points = &
         get_Mie_nr_of_missing_points(WorkingData,group_nr,r)

    if ( (mie_nr_of_cloud_points .eq. -1) .or. &
         (mie_nr_of_clear_points .eq. -1) .or. &
         (mie_nr_of_missing_points .eq. -1)    ) then
       ! signal an error
       txt = "ERROR"
       return
    end if

    write(txt,"(i4,1x,i4,1x,i4)") mie_nr_of_missing_points, &
                                  mie_nr_of_cloud_points, &
                                  mie_nr_of_clear_points 

  end function Constr_Mie_Meas_String
  !  #]
  !---------------------------------------------
  ! public printing subroutine
  !---------------------------------------------
  subroutine Print_Constr_Obs_Mie(WorkingData,mie_group_nr,error_flag)
    !  #[
    TYPE(WorkingDataType),   intent(in)  :: WorkingData   ! input
    integer,                 intent(in)  :: mie_group_nr  ! input
    integer,                 intent(out) :: error_flag    ! output

    ! local variables
    character(len=14)  :: txt_Mie_Meas
    integer            :: r
    character(len=256) :: textline

    error_flag = no_error

    textline = "Mie Meas"
    call logmsg(log_debug,textline)
    textline = "mi   cl   nc"
    call logmsg(log_debug,textline)

    ! loop along all Mie rangebins
    do r=1,N_range_gates
       txt_Mie_Meas = Constr_Mie_Meas_String(WorkingData,mie_group_nr,r)
       if (trim(txt_Mie_Meas) .eq. "ERROR") goto 888
       write(textline,"(a)",err=999) txt_Mie_Meas
       call logmsg(log_debug,textline)
    end do

    return

    ! error handlers
888 call logmsg(log_error,"ERROR in Print_Constr_Obs_Matched: "//&
                "Constr_Mie_Meas_String could not construct a string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Print_Constr_Obs_Mie: "//&
                          "could not compose string textline")
    error_flag = error_programming
    return

  end subroutine Print_Constr_Obs_Mie
    !  #]
  subroutine Print_Constr_Obs_Rayleigh(WorkingData,rayl_group_nr,error_flag)
    !  #[
    TYPE(WorkingDataType),   intent(in)  :: WorkingData   ! input
    integer,                 intent(in)  :: rayl_group_nr ! input
    integer,                 intent(out) :: error_flag    ! output

    ! local variables
    character(len=14)  :: txt_Rayl_Meas
    integer            :: r
    character(len=256) :: textline

    error_flag = no_error

    textline = "Rayleigh Meas"
    call logmsg(log_debug,textline)
    textline = "mi   cl   nc"
    call logmsg(log_debug,textline)

    ! loop along all Rayleigh rangebins
    do r=1,N_range_gates
       txt_Rayl_Meas = Constr_Rayl_Meas_String(WorkingData,rayl_group_nr,r)
       if (trim(txt_Rayl_Meas) .eq. "ERROR") goto 777
       write(textline,"(a)",err=999) txt_Rayl_Meas
       call logmsg(log_debug,textline)
    end do

    return

    ! error handlers
777 call logmsg(log_error,"ERROR in Print_Constr_Obs_Matched: "//&
                "Constr_Rayl_Meas_String could not construct a string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Print_Constr_Obs_Matched: "//&
         "could not compose string textline")
    error_flag = error_programming
    return

  end subroutine Print_Constr_Obs_Rayleigh
    !  #]
  !------------------------------------------
end module Construct_Obs
