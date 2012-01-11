module Select_And_Weigh_Measurements
  !  #[ Description:

  !     A module to
  !     -select measurements by assigning a weight to them.
  !      Using this method, measurements with problems indicated
  !      by the Bin_QC flag get weight zero and are discarded
  !      by all following routines.
  !     -later we may also vary the weights according to the SNR
  !      ratio reported for each measurement
  !     -note that if any normalisation is needed of these weights
  !      this normalisation should be done just before accumulating
  !      the measurements into an observation.
  !      Reasons for doing it like this are:
  !      ==>normalisation should be done separately for each
  !         observation profile, and the assignment to observations
  !         is only done in Construct_Mie/Rayleigh_Obs which is 
  !         called after this selection module)
  !      ==>we may decide to add switches to allow combining several
  !         classes into one observation, but with different weight,
  !         for example: classified_as_cloud and classified_as_maybe_cloud
  !         (the latter is not yet defined). This combining would also
  !         be done in Construct_Mie/Rayleigh_Obs, so again doing a
  !         normalisation is not possible in this module
  !
  ! created:      04-Oct-2007, by: J. de Kloe (KNMI)
  ! 
  ! Modifications: 
  !   04-Oct-2007 J. de Kloe  initial version, using code removed
  !                           from the Classification module
  !   17-Jul-2008 J. de Kloe  make some conversions to IntAus explicit
  !   17-Jul-2008 J. de Kloe  reject measurements that have used warmup pulses,
  !                           but only if they are below the 
  !                           Warmup_Pulse_Min_Height threshold
  !   08-Sep-2008 J. de Kloe  added subroutines LogWrite_RayleighSelectionMap
  !                           and LogWrite_MieSelectionMap
  !   01-Dec-2008 J. de Kloe  add writing a little legend to the routines
  !                           LogWrite_RayleighSelectionMap and
  !                           LogWrite_MieSelectionMap
  !   29-Jun-2010 J. de Kloe  some small modifications in the LogWrite routines
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2BC_DataStructure, only: L2BC_BRC_DataType
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Class_Backscat_Ratio, &
                                      Scat_Ratio_One_If_No_Mie
  USE Meas_Map, only: Meas_Map_type
  USE Working_DataStructure, only: WorkingDataType
  USE L2B_Parameters, only: no_classification_possible, &
                            classified_as_cloud, classified_as_no_cloud, &
                            not_yet_classified
  USE L2B_PCD_ADS, only: L1B_Rayl_Bin_OK, L1B_Mie_Bin_OK
  USE EE_CFI_Datatypes, only: IntAus, missing_real

  !support modules
  USE Numerics, only: r8_
  USE ErrorHandler, only: no_error, error_programming, error_writing_file
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_Meas_Max
  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none
  !  #]
  !  #[ Module interface

  ! all routines/functions are public unless stated otherwise below
  !private 
  !  #]
contains
  !---------------------------------------------
  ! public subroutines
  !---------------------------------------------
  subroutine Select_And_Weigh_Rayleigh_Meas(WorkingData, L2B, L2B_AuxPar, &
                                            error_flag)
    !  #[
    TYPE(WorkingDataType),   intent(inout) :: WorkingData ! input
    TYPE(L2BC_BRC_DataType), intent(inout) :: L2B         ! input/output
    TYPE(L2B_AuxPar_Type),   intent(in)    :: L2B_AuxPar  ! input
    integer,                 intent(out)   :: error_flag  ! output

    ! local variables
    TYPE(Meas_Map_type),    pointer :: Map
    integer   :: r,m
    real(r8_) :: weight

    ! init
    error_flag = no_error
    ! point to the map for shorter notation
    Map => L2B%Rayleigh_MDS%Map_of_L1B_Measurements_Used

    ! now fill  the weights used for creating the observations
    measloop: DO m=1, WorkingData%nr_of_measurements
       rangegateloop: DO r=1,WorkingData%RayleighMeas(1)%nr_of_range_gates
          !  #[

          ! All measurements get a weight of 1000 for now.
          ! It is foreseen that these weights might be adjusted in
          ! future versions of the L2B Processor, e.g depending on
          ! the SNR of the different measurements.
          weight = 1000._r8_

          ! do not use measurements for which classification
          ! was not possible
          IF ( WorkingData%RayleighMeas(m)%RangeGate(r)%class .eq. &
               no_classification_possible) weight = 0._r8_

          ! a sanity check
          IF ( WorkingData%RayleighMeas(m)%RangeGate(r)%class .eq. &
               not_yet_classified) THEN
             ! this should never happen !
             call logmsg(log_error,"Error in Select_And_Weigh_Rayleigh_Meas: "//&
                  "no classification seems to be performed for this "//&
                  "measurement. This should never happen !")
             error_flag = error_programming
             return
          END IF

          ! reject measurements that have used warmup pulses,
          ! but only if they are below the Warmup_Pulse_Min_Height threshold
          if (WorkingData%RayleighMeas(m)%WarmupPulsesUsed) then
             if ( WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start .lt. &
                  L2B_AuxPar%Data%WVM_Params%Warmup_Pulse_Min_Height ) &
                  weight = 0._r8_
          end if

          ! reject all measurements that have Bin_QC not OK
          IF ( L2B%PCD_ADS%L1B_Input_Screening%Rayl_Meas(m)%&
                   Bin_Screening(r)%Bin_QC .ne. L1B_Rayl_Bin_OK) weight = 0._r8_

          ! copy the weight to the appropriate the L2B element 
          ! see sec. 5.5, table 17, p. 21, of TN2.1, vers. 1.2, 06-09-2005
          ! store for each Bin of a L1B Measurement to how much it 
          ! contributed to the L2B Observation to which it will be assigned, 
          ! This is the weight, and is a value between 0-1000.
          ! (or 0 if it was not assigned)
          Map%Row(m)%Bin(r)%Weight = int(floor(weight),IntAus)
          ! store also the real value, since we cannot be sure yet if 
          ! we can afford the precision loss caused by the above 
          ! floor() statement
          WorkingData%RayleighMeas(m)%RangeGate(r)%weight = weight

          !  #]
       END DO rangegateloop
    END DO measloop

  end subroutine Select_And_Weigh_Rayleigh_Meas
    !  #]
  subroutine LogWrite_RayleighSelectionMap(WorkingData, L2B, L2B_AuxPar, &
                                           prefix,error_flag)
    !  #[
    ! a routine to print a map to the logfile to indicate:
    ! ==>which measurements where not used because the
    !    classification failed
    ! ==>which measurements where not used because they contain
    !    warmup pulses
    ! ==>which measurements where not used because they contain
    !    an invalid L1B scattering ratio
    ! it is similar to LogWrite_Meas_Map/AsciiWrite_Meas_Map defined
    ! in DataStructures/meas_map.F90 but prints a different type of data
    ! it should make clear what selection and weighting decisions have
    ! been taken in the routine Select_And_Weigh_Rayleigh_Meas defined above

    ! interface
    TYPE(WorkingDataType),   intent(in)  :: WorkingData ! input
    TYPE(L2BC_BRC_DataType), intent(in)  :: L2B         ! input
    TYPE(L2B_AuxPar_Type),   intent(in)  :: L2B_AuxPar  ! input
    character(len=*),        intent(in)  :: prefix      ! input
    integer,                 intent(out) :: error_flag  ! output

    ! local variables
    character(len=N_Meas_Max) :: BinRowString
    character(len=N_Meas_Max) :: MeasString1
    character(len=N_Meas_Max) :: MeasString2
    character(len=N_Meas_Max) :: MeasString3
    character(len=1)          :: c
    character(len=2)          :: r_txt
    integer                   :: r,m,a
    integer                   :: N_Meas0
    integer                   :: N_Range_Gates0

    ! init
    error_flag = no_error

    ! print the map in 2 dimensional layout

    ! init
    BinRowString(:)=' '
    MeasString1(:)=' '
    MeasString2(:)=' '
    MeasString3(:)=' '
    N_Meas0        = WorkingData%nr_of_measurements
    N_Range_Gates0 = WorkingData%nr_of_range_gates
    
    ! extra check
    IF (N_Meas0 .gt. N_Meas_Max) THEN
       print *,"ERROR in LogWrite_RayleighSelectionMap():"
       print *,"N_Meas0 in this Map seems larger than ",N_Meas_Max," !!!"
       error_flag = error_programming
       return
    END IF
    
    DO m=1,N_Meas0
       a=m/10
       write(MeasString1(m:m),"(i1)",err=998) a
       a=m-10*a
       write(MeasString2(m:m),"(i1)",err=998) a
       write(MeasString3(m:m),"(a1)",err=998) '-'
    END DO

    ! legend:
    ! "." : measurement is ok, and was used
    ! "1" : scattering has been assumed 1 here
    ! "C" : classification failed on this measurement (no reason given)
    ! "M" : classification failed on this measurement because of 
    !       missing backscatter ratio
    ! "R" : classification failed on this measurement because of 
    !       invalid backscatter ratio (rho_ok flag false)
    ! "W" : warmup pulses are present in this measurement
    !       and the bin is below the threshold Warmup_Pulse_Min_Height
    ! "Q" : bin_QC not ok

    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'.' : measurement is ok, and was used.")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'1' : measurement is ok, but had to assume 1 for scattering ratio")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'C' : classification failed on this measurement (no reason given)")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'M' : classification failed on this measurement because "//&
         "of missing backscatter ratio")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'R' : classification failed on this measurement because "//&
         "of invalid backscatter ratio")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'W' : warmup pulses are present in this measurement "//&
         "and the bin is below the threshold Warmup_Pulse_Min_Height")
    call logmsg(log_debug,trim(prefix)//", Legend Rayleigh selection map: "//&
         "'Q' : bin_QC not ok")

    ! NOTE: the dot is needed in the following string to prevent
    ! the spaces being removed by the adjustl() command inside logmsg()
    call logmsg(log_debug,trim(prefix)//":")
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    call logmsg(log_debug,"Meas:  "//MeasString1(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString2(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    
    DO r=1,N_Range_Gates0
       DO m=1,N_Meas0
          ! print a dot if all is normal
          c="."

          ! indicate when scattering_ratio of 1 was assumed
          if (WorkingData%RayleighMeas(m)%RangeGate(r)%&
                  Applied_ScatRatio_Method == Scat_Ratio_One_If_No_Mie) then
             c="1"
          end if

          ! indicate measurements for which classification
          ! was not possible with "C" or "R"
          IF ( WorkingData%RayleighMeas(m)%RangeGate(r)%class .eq. &
               no_classification_possible) THEN
             c="C"
             IF ( L2B_AuxPar%Data%WVM_Params%Classification_Params%&
                  Classification_Type_Rayleigh .eq. Class_Backscat_Ratio) THEN
                ! indicate missing backscatter_ratio
                ! (this may happen if the field was never filled, because
                !  rho_ok is initialised to true and backscatter_ratio is 
                !  initialised to missing in the working_datastructure.F90 file)
                if (missing_real(WorkingData%RayleighMeas(m)%&
                                 RangeGate(r)%backscatter_ratio)) then
                   c="M"
                end if
                ! indicate invalid backscatter_ratio
                if (.not. WorkingData%RayleighMeas(m)%RangeGate(r)%rho_ok) then
                   c="R"
                end if
             END if
          END if

          ! a sanity check
          IF ( WorkingData%RayleighMeas(m)%RangeGate(r)%class .eq. &
               not_yet_classified) THEN
             ! this should never happen !
             call logmsg(log_error,"Error in LogWrite_RayleighSelectionMap: "//&
                  "no classification seems to be performed for this "//&
                  "measurement. This should never happen! Please call "//&
                  "this printing routine only after classification has "//&
                  "been performed.")
             error_flag = error_programming
             return
          END IF

          ! indicate measurements that have used warmup pulses,
          ! but only if they are below the Warmup_Pulse_Min_Height threshold
          if (WorkingData%RayleighMeas(m)%WarmupPulsesUsed) then
             if ( WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start .lt. &
                  L2B_AuxPar%Data%WVM_Params%Warmup_Pulse_Min_Height ) &
                  c="W"
          end if

          ! indicate all measurements that have Bin_QC not OK
          IF ( L2B%PCD_ADS%L1B_Input_Screening%Rayl_Meas(m)%&
                   Bin_Screening(r)%Bin_QC .ne. L1B_Rayl_Bin_OK) c="Q"

          ! store the character to be printed later, outside this inner DO loop
          BinRowString(m:m) = c
       END DO
       write(r_txt,"(i2)",err=999) r
       call logmsg(log_debug,"bin "//r_txt//":"//BinRowString(1:N_Meas0))
    END DO
    
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    call logmsg(log_debug,"Meas:  "//MeasString1(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString2(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    
    return

998 print *,"conversion error in LogWrite_RayleighSelectionMap:"
    print *,"could not write data to the MeasString variable ..."
    error_flag = error_writing_file
    return

999 print *,"conversion error in LogWrite_RayleighSelectionMap:"
    print *,"could not write r to the r_txt variable ..."
    error_flag = error_writing_file
    return

  end subroutine LogWrite_RayleighSelectionMap
    !  #]
  subroutine Select_And_Weigh_Mie_Meas(WorkingData, L2B, L2B_AuxPar, &
                                       error_flag)
    !  #[
    TYPE(WorkingDataType),   intent(inout) :: WorkingData ! input
    TYPE(L2BC_BRC_DataType), intent(inout) :: L2B         ! input/output
    TYPE(L2B_AuxPar_Type),   intent(in)    :: L2B_AuxPar  ! input
    integer,                 intent(out)   :: error_flag  ! output

    ! local variables
    TYPE(Meas_Map_type),    pointer :: Map
    integer   :: r,m
    real(r8_) :: weight

    ! init
    error_flag = no_error
    ! point to the map for shorter notation
    Map => L2B%Mie_MDS%Map_of_L1B_Measurements_Used
    
    ! now fill  the weights used for creating the observations
    measloop: DO m=1, WorkingData%nr_of_measurements
       rangegateloop: DO r=1,WorkingData%MieMeas(1)%nr_of_range_gates
          !  #[

          ! All measurements get a weight of 1000 for now.
          ! It is foreseen that these weights might be adjusted in
          ! future versions of the L2B Processor, e.g depending on
          ! the SNR of the different measurements.
          weight = 1000._r8_

          ! do not use measurements for which classification
          ! was not possible
          IF ( WorkingData%MieMeas(m)%RangeGate(r)%class .eq. &
               no_classification_possible) weight = 0._r8_

          ! a sanity check
          IF ( WorkingData%MieMeas(m)%RangeGate(r)%class .eq. &
               not_yet_classified) THEN
             ! this should never happen !
             call logmsg(log_error,"Error in Select_And_Weigh_Mie_Meas: "//&
                  "no classification seems to be performed for this "//&
                  "measurement. This should never happen !")
             error_flag = error_programming
             return
          END IF

          ! reject measurements that have used warmup pulses,
          ! but only if they are below the Warmup_Pulse_Min_Height threshold
          if (WorkingData%MieMeas(m)%WarmupPulsesUsed) then
             if ( WorkingData%MieMeas(m)%RangeGate(r)%alt_start .lt. &
                  L2B_AuxPar%Data%WVM_Params%Warmup_Pulse_Min_Height ) &
                  weight = 0._r8_
          end if

          ! reject all measurements that have Bin_QC not OK
          IF ( L2B%PCD_ADS%L1B_Input_Screening%Mie_Meas(m)%&
                   Bin_Screening(r)%Bin_QC .ne. L1B_Mie_Bin_OK) weight = 0._r8_

          ! copy the weight to the appropriate the L2B element 
          ! see sec. 5.5, table 17, p. 21, of TN2.1, vers. 1.2, 06-09-2005
          ! store for each Bin of a L1B Measurement to how much it 
          ! contributed to the L2B Observation to which it will be assigned, 
          ! This is the weight, and is a value between 0-1000.
          ! (or 0 if it was not assigned)
          Map%Row(m)%Bin(r)%Weight = int(floor(weight),IntAus)
          ! store also the real value, since we cannot be sure yet if 
          ! we can afford the precision loss caused by the above 
          ! floor() statement
          WorkingData%MieMeas(m)%RangeGate(r)%weight = weight

          !  #]
       END DO rangegateloop
    END DO measloop

  end subroutine Select_And_Weigh_Mie_Meas

    !  #]
  subroutine LogWrite_MieSelectionMap(WorkingData, L2B, L2B_AuxPar, &
                                      prefix,error_flag)
    !  #[
    ! a routine to print a map to the logfile to indicate:
    ! ==>which measurements where not used because the
    !    classification failed
    ! ==>which measurements where not used because they contain
    !    warmup pulses
    ! ==>which measurements where not used because they contain
    !    an invalid L1B scattering ratio
    ! it is similar to LogWrite_Meas_Map/AsciiWrite_Meas_Map defined
    ! in DataStructures/meas_map.F90 but prints a different type of data
    ! it should make clear what selection and weighting decisions have
    ! been taken in the routine Select_And_Weigh_Mie_Meas defined above

    ! interface
    TYPE(WorkingDataType),   intent(in)  :: WorkingData ! input
    TYPE(L2BC_BRC_DataType), intent(in)  :: L2B         ! input
    TYPE(L2B_AuxPar_Type),   intent(in)  :: L2B_AuxPar  ! input
    character(len=*),        intent(in)  :: prefix      ! input
    integer,                 intent(out) :: error_flag  ! output

    ! local variables
    character(len=N_Meas_Max) :: BinRowString
    character(len=N_Meas_Max) :: MeasString1
    character(len=N_Meas_Max) :: MeasString2
    character(len=N_Meas_Max) :: MeasString3
    character(len=1)          :: c
    character(len=2)          :: r_txt
    integer                   :: r,m,a
    integer                   :: N_Meas0
    integer                   :: N_Range_Gates0

    ! init
    error_flag = no_error

    ! print the map in 2 dimensional layout

    ! init
    BinRowString(:)=' '
    MeasString1(:)=' '
    MeasString2(:)=' '
    MeasString3(:)=' '
    N_Meas0        = WorkingData%nr_of_measurements
    N_Range_Gates0 = WorkingData%nr_of_range_gates
    
    ! extra check
    IF (N_Meas0 .gt. N_Meas_Max) THEN
       print *,"ERROR in LogWrite_MieSelectionMap():"
       print *,"N_Meas0 in this Map seems larger than ",N_Meas_Max," !!!"
       error_flag = error_programming
       return
    END IF
    
    DO m=1,N_Meas0
       a=m/10
       write(MeasString1(m:m),"(i1)",err=998) a
       a=m-10*a
       write(MeasString2(m:m),"(i1)",err=998) a
       write(MeasString3(m:m),"(a1)",err=998) '-'
    END DO

    ! legend:
    ! "." : measurement is ok, and was used
    ! "C" : classification failed on this measurement (no reason given)
    ! "R" : classification failed on this measurement because of 
    !       invalid backscatter ratio
    ! "W" : warmup pulses are present in this measurement
    !       and the bin is below the threshold Warmup_Pulse_Min_Height
    ! "Q" : bin_QC not ok

    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'.' : measurement is ok, and was used.")
    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'C' : classification failed on this measurement (no reason given)")
    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'M' : classification failed on this measurement because "//&
         "of missing backscatter ratio")
    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'R' : classification failed on this measurement because "//&
         "of invalid backscatter ratio")
    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'W' : warmup pulses are present in this measurement "//&
         "and the bin is below the threshold Warmup_Pulse_Min_Height")
    call logmsg(log_debug,trim(prefix)//", Legend Mie selection map: "//&
         "'Q' : bin_QC not ok")

    ! NOTE: the dot is needed in the following string to prevent
    ! the spaces being removed by the adjustl() command inside logmsg()
    call logmsg(log_debug,trim(prefix)//":")
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    call logmsg(log_debug,"Meas:  "//MeasString1(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString2(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    
    DO r=1,N_Range_Gates0
       DO m=1,N_Meas0
          ! print a dot if all is normal
          c="."

          ! indicate measurements for which classification
          ! was not possible with "C" or "R"
          IF ( WorkingData%MieMeas(m)%RangeGate(r)%class .eq. &
               no_classification_possible) THEN
             c="C"
             IF ( L2B_AuxPar%Data%WVM_Params%Classification_Params%&
                  Classification_Type_Mie .eq. Class_Backscat_Ratio) THEN
                ! indicate missing backscatter_ratio
                ! (this may happen if the field was never filled, because
                !  rho_ok is initialised to true and backscatter_ratio is 
                !  initialised to missing in the working_datastructure.F90 file)
                if (missing_real(WorkingData%MieMeas(m)%&
                                 RangeGate(r)%backscatter_ratio)) then
                   c="M"
                end if
                ! indicate invalid backscatter_ratio
                if (.not. WorkingData%MieMeas(m)%RangeGate(r)%rho_ok) THEN
                   c="R"
                END if
             END if
          END if

          ! a sanity check
          IF ( WorkingData%MieMeas(m)%RangeGate(r)%class .eq. &
               not_yet_classified) THEN
             ! this should never happen !
             call logmsg(log_error,"Error in LogWrite_MieSelectionMap: "//&
                  "no classification seems to be performed for this "//&
                  "measurement. This should never happen! Please call "//&
                  "this printing routine only after classification has "//&
                  "been performed.")
             error_flag = error_programming
             return
          END IF

          ! indicate measurements that have used warmup pulses,
          ! but only if they are below the Warmup_Pulse_Min_Height threshold
          if (WorkingData%MieMeas(m)%WarmupPulsesUsed) then
             if ( WorkingData%MieMeas(m)%RangeGate(r)%alt_start .lt. &
                  L2B_AuxPar%Data%WVM_Params%Warmup_Pulse_Min_Height ) &
                  c="W"
          end if

          ! indicate all measurements that have Bin_QC not OK
          IF ( L2B%PCD_ADS%L1B_Input_Screening%Mie_Meas(m)%&
                   Bin_Screening(r)%Bin_QC .ne. L1B_Mie_Bin_OK) c="Q"

          ! store the character to be printed later, outside this inner DO loop
          BinRowString(m:m) = c
       END DO
       write(r_txt,"(i2)",err=999) r
       call logmsg(log_debug,"bin "//r_txt//":"//BinRowString(1:N_Meas0))
    END DO
    
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    call logmsg(log_debug,"Meas:  "//MeasString1(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString2(1:N_Meas0))
    call logmsg(log_debug,".      "//MeasString3(1:N_Meas0))
    
    return

998 print *,"conversion error in LogWrite_MieSelectionMap:"
    print *,"could not write data to the MeasString variable ..."
    error_flag = error_writing_file
    return

999 print *,"conversion error in LogWrite_MieSelectionMap:"
    print *,"could not write r to the r_txt variable ..."
    error_flag = error_writing_file
    return

  end subroutine LogWrite_MieSelectionMap
    !  #]
  !---------------------------------------------
end module Select_And_Weigh_Measurements
