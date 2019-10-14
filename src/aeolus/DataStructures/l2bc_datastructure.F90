module L2BC_DataStructure
  !  #[ Description

  !     a module to define the datastructure used by the L2B processor,
  !     and the routines needed for initialisation, allocation
  !     and deallocation of all data structs inside it.
  !     
  !     created:     22-Apr-2005, by: J. de Kloe, KNMI
  !
  ! Modifications
  !  02-Dec-2005 P. Poli    Added routine Handle_L2BHeaders
  !  11-Jan-2006 J. de Kloe Added the new DateTime type 
  !  22-Feb-2006 J. de Kloe Precision r8_ for lat1, lon1, lat2, lon2
  !  06-Mar-2006 J. de Kloe removed program_abort
  !  27-Jun-2006 D. Tan     More geolocation params in L2B_ObsRangeGateType
  !  23-Oct-2006 D. Tan     Rename to L2BC_DataStructure
  !  24-Oct-2006 D. Tan     Working elements transferred to WorkingDataType
  !  27-Oct-2006 D. Tan     Generalize for L2B/L2C alternatives
  !  17-Nov-2006 J. de Kloe allow initialisation now without
  !                         allocation of datasets
  !  15-Feb-2007 J. de Kloe created Fill_L2B_FH/MPH/SPH as a simplification
  !                         of Handle_L2BHeaders
  !  22-Feb-2007 J. de Kloe added routine Empty_L2BC_BinaryDatasets
  !                         added some AsciiWrite code
  !  02-Mar-2007 J. de Kloe added some parameters to define Num_DSD
  !  15-Mar-2007 J. de Kloe removed use of SummaryVars
  !  15-Mar-2007 J. de Kloe activated AsciiWrite for L2B_PCD
  !  15-Mar-2007 J. de Kloe some tidying (defined GetStatistics)
  !  19-Mar-2007 J. de Kloe activated AsciiWrite for L2C datasets
  !  27-Mar-2007 J. de Kloe change string to use L2C when L2C_flag is used
  !                         in Fill_L2B_SPH, rename Fill_L2B_SPH to 
  !                         Fill_L2BC_SPH, Fill_L2B_FH to Fill_L2BC_FH,
  !                         and Fill_L2B_MPH to Fill_L2BC_MPH
  !  04-Apr-2007 J. de Kloe adapted to use file_type_L2B_N/file_type_L2C_N
  !  24-Apr-2007 D. Tan     Remove L2B_PreProcessedAuxMetDataType.
  !  24-Apr-2007 J. de Kloe phase out the SummaryVars code
  !  27-Jul-2007 J. de Kloe corrected handling of optional switches
  !                         in AsciiWrite_L2BC_DataStructure
  !  30-Jul-2007 J. de Kloe added Init_Headers switch to 
  !                         subroutine Init_L2BC_DataStructure()
  !  30-Jul-2007 J. de Kloe renamed Fill_L2BC_MPH to 
  !                         Fill_Remaining_L2BC_MPH_Items
  !                         and removed L1B dependancy
  !  03-Sep-2007 P. Poli    Introduced L2BC_Headers.
  !                         Modified routines Fill_L2BC_FH, 
  !                         Fill_Remaining_L2BC_MPH_Items, Fill_L2BC_SPH, 
  !                         AsciiWrite_L2BC_DataStructure, 
  !                         Init_L2BC_DataStructure split in two 
  !                         (Init_L2BC_HDR_DataStructure and 
  !                         Init_L2BC_BRC_DataStructure), 
  !                         Delete_L2BC_DataStructure split in two 
  !                         (Delete_L2BC_HDR_DataStructure and 
  !                         Delete_L2BC_BRC_DataStructure). 
  !                         Allocation of FH,MPH,SPH now done in 
  !                         Init_L2BC_HDR_DataStructure, to ensure 
  !                         symmetry with Delete_L2BC_HDR_DataStructure. 
  !                         Added routines Print_L2BC_HDR_DataStructure 
  !                         and Print_L2BC_BRC_DataStructure 
  !                         (replacing Print_L2BC_DataStructure). 
  !                         Split L2BC_DataType in two parts: 
  !                         L2BC_HDR_DataType and L2BC_BRC_DataType
  !  10-Oct-2007 J. de Kloe adapted subroutine Fill_L2BC_FH() to use
  !                         the FH_Default_Fields defined in AuxPar
  !                         and reorganised the print/AsciiWrite routines.
  !  18-Oct-2007 J. de Kloe adapted Fill_Remaining_L2BC_MPH_Items to use
  !                         the MPH_Default_Fields defined in AuxPar
  !  19-Oct-2007 P. Poli    removed FH,MPH,SPH from L2BC_BRC_DataType
  !  06-Dec-2007 J. de Kloe changed systemstr/running_at parameters
  !                         to reflect allowed values, see SPR 28
  !  06-Dec-2007 J. de Kloe changed Fill_Remaining_L2BC_MPH_Items
  !                         to allow also filling of sensing_start/stop
  !                         and to allow filling MPH.Proc_Center with
  !                         the JobOrder.Processing_Station field
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  17-Jan-2008 J. de Kloe removed a last few 64bit incompatibilities
  !  29-May-2008 J. de Kloe adapted GetStatisticsL2BMieDS to fill the 
  !                         field Num_Mie_Prof_Warm_Pulses
  !  30-May-2008 J. de Kloe adapted GetStatisticsL2BRayleighDS to fill the 
  !                         field Num_Rayleigh_Prof_Warm_Pulses
  !  02-Jun-2008 J. de Kloe added a forgotten initialisation
  !  01-Oct-2008 J. de Kloe make a string truncation explicit to prevent
  !                         a warning from the gfortran compiler
  !  08-Jan-2010 J. de Kloe clean-up obsolete code
  !  25-Jun-2010 J. de Kloe clean-up unused variables
  !  06-Apr-2011 J. de Kloe several clean-ups
  !  12-Apr-2011 J. de Kloe adapt to changed interface of Fill_FH_Items
  !  27-May-2011 J. de Kloe remove unused N_Meas fields from L2C datasets
  !  01-Sep-2011 J. de Kloe adapted to interface changes
  !  13-Sep-2011 J. de Kloe adapted to interface changes
  !  21-Sep-2011 J. de Kloe phase out the last few warmup related fields
  !                         and rework M_Meas/N_meas handling
  !  23-Nov-2011 J. de Kloe adapt to changed PCD definition
  !  03-Feb-2012 J. de Kloe small bugfix to let it compile again
  !  15-Feb-2012 J. de Kloe completely restructured
  !  28-Feb-2012 J. de Kloe added profile plotting routines
  !  29-Feb-2012 J. de Kloe make hlos print routine more rebust
  !  01-Mar-2012 J. de Kloe make compatible to 8-byte default integers
  !  15-Mar-2012 J. de Kloe split Fill_L2BC_SPH in Fill_L2B_SPH and Fill_L2C_SPH
  !  22-Mar-2012 J. de Kloe remove some obsolete code
  !                         and fix a small memory leak
  !  18-Apr-2012 J. de Kloe redefine SPH handling
  !  19-Apr-2012 J. de Kloe add handling of Obs_Type_undefined
  !  10-May-2012 J. de Kloe adapt L2C datasets to CM
  !  06-Dec-2012 J. de Kloe fix 2 typos in AsciiWrite_L2BC_BRC_DataStruct
  !  25-Feb-2014 J. de Kloe remove unused variable and add explicit int()
  !  13-May-2014 J. de Kloe ensure input string length is variable
  !  04-Nov-2014 J. de Kloe add baseline field (see AE-IPF-178)
  !  05-Mar-2015 J. de Kloe some extra safety checks on dsr index inputs
  !  12-Mar-2015 J. de Kloe adjust the new safety checks to allow for empty
  !                         datasets (this is a valid condition)
  !  24-Jun-2015 J. de Kloe convert several prints to logmsg calls
  !  12-Jul-2016 M. Rennie  change num_measurements from IntAus to IntAul 
  !  13-Jul-2016 J. de Kloe add range checking to Fill*SPH subroutines
  !  28-Sep-2016 M. Rennie  Range check on NumMeasurements to IntAul
  !  21-Jun-2017 J. de Kloe adapt datatype for *_id to IntAul
  !
  !  #]
  !  #[ modules used

  USE FixedHeader, only: FH_type, Init_FH, Print_FH, Fill_FH_items, &
                         file_type_L2B_N, file_type_L2C_N, AsciiWrite_FH, &
                         maxlen_file_type, maxlen_system, maxlen_creator, &
                         maxlen_creator_version, maxlen_notes, &
                         maxlen_file_version, &
                         maxlen_file_class, maxlen_file_description, &
                         systemstr_ECMWF_IFS,      systemstr_ESRIN_REPR, &
                         systemstr_LOCAL_MET_INST, systemstr_ACMF
  USE MainProductHeader, only: MPH_type, Fill_MPH_items, AsciiWrite_MPH, &
                               Init_MPH, Print_MPH, maxlen_Ref_Doc, &
                               maxlen_Product, maxlen_Proc_Stage, &
                               maxlen_Proc_Center, maxlen_Software_Ver
  USE L2BC_DS_Settings, only: set_L2BC_string
  USE L2BC_SPH, only: L2BC_SPH_type, Init_L2BC_SPH, &
                      Fill_L2B_SPH_items, Fill_L2C_SPH_items, &
                      Delete_L2BC_SPH, AsciiWrite_L2BC_SPH, &
                      Num_DSD_L2B, Num_DSD_L2C, Num_DS_L2B, Num_DS_L2C, &
                      Print_L2BC_SPH
  USE L2B_Meas_Map_ADS, only: L2B_Meas_Map_ADS_type, Init_L2B_Meas_Map_ADS, &
       AsciiWrite_L2B_Meas_Map_ADS
  USE L2B_Grouping_ADS, only: L2B_Grouping_ADS_type, Init_L2B_Grouping_ADS, &
                              AsciiWrite_L2B_Grouping_ADS
  USE L2B_Geoloc_ADS, only: L2B_Geoloc_ADS_type, Init_L2B_Geoloc_ADS, &
                            AsciiWrite_L2B_Geoloc_ADS

  USE L2B_AMD_PCD_ADS, only: L2B_AMD_PCD_ADS_type, &
       L2B_AMD_PCD_ADS_type, Init_L2B_AMD_PCD_ADS, AsciiWrite_L2B_AMD_PCD_ADS

  USE L2B_Meas_PCD_ADS, only: L2B_Meas_PCD_ADS_type, &
       L1B_Mie_Bin_Below_Surface,    L1B_Rayl_Bin_Below_Surface,    &
       L1B_Mie_Below_Surface_DEM,    L1B_Rayl_Below_Surface_DEM,    &
       L1B_Mie_Meas_Screening_Type,  L1B_Rayl_Meas_Screening_Type,  &
       L1B_Mie_Bin_Contains_Surface, L1B_Rayl_Bin_Contains_Surface, &
       L1B_Mie_Contains_Surface_DEM, L1B_Rayl_Contains_Surface_DEM, &
       L2B_Meas_PCD_ADS_type, Init_L2B_Meas_PCD_ADS, &
       AsciiWrite_L2B_Meas_PCD_ADS

  USE L2B_Mie_Wind_PCD_ADS, only: L2B_Mie_Wind_PCD_ADS_type, &
!       SetFlags_Obs_Mie_Bin_QC,      SetFlags_Obs_Rayleigh_Bin_QC,  &
!       GetFlag_Obs_Mie_Bin_QC,       GetFlag_Obs_Rayleigh_Bin_QC,   &
       Init_L2B_Mie_Wind_PCD_ADS, &
       AsciiWrite_L2B_Mie_Wind_PCD_ADS

  USE L2B_Rayleigh_Wind_PCD_ADS, only: L2B_Rayleigh_Wind_PCD_ADS_type, &
!       SetFlags_Obs_Mie_Bin_QC,      SetFlags_Obs_Rayleigh_Bin_QC,  &
!       GetFlag_Obs_Mie_Bin_QC,       GetFlag_Obs_Rayleigh_Bin_QC,   &
       Init_L2B_Rayleigh_Wind_PCD_ADS, &
       AsciiWrite_L2B_RaylWind_PCD_ADS

  USE L2B_Mie_MDS, only: L2B_Mie_MDS_type, Init_L2B_Mie_MDS, &
                         Print_L2B_Mie_MDS, &
                         !AsciiWrite_L2B_Mie_hlos_profile, &
                         AsciiWrite_L2B_Mie_MDS
  USE L2B_Rayleigh_MDS, only: L2B_Rayleigh_MDS_type, Init_L2B_Rayleigh_MDS, &
                         Print_L2B_Rayleigh_MDS,&
                         !AsciiWrite_L2B_Rayl_hlos_prof, &
                         AsciiWrite_L2B_Rayleigh_MDS
  USE L2B_Wind_Profiles_MDS, only: L2B_Wind_Profile_MDS_type, &
       Init_L2B_Wind_Profile_MDS, AsciiWrite_L2B_Wind_Profile_MDS

  ! to be moved into the Rayleigh_MDS and Mie_MDS
  USE L2B_parameters, only: not_yet_classified, Obs_Type_undefined, &
                            Obs_Type_cloudy_returns, Obs_Type_clear_returns

  ! L2C-related modules
  USE L2C_Mie_AssimPCD_ADS, only: &
       L2C_Mie_AssimPCD_ADS_type, Init_L2C_Mie_AssimPCD_ADS, &
       AsciiWrite_L2C_Mie_AssimPCD_ADS!, Print_L2C_Mie_AssimPCD_ADS
  USE L2C_Rayleigh_AssimPCD_ADS, only: &
       L2C_Rayleigh_AssimPCD_ADS_type, Init_L2C_Rayleigh_AssimPCD_ADS, &
       AsciiWrite_L2C_RaylAssimPCD_ADS!, Print_L2C_Rayleigh_AssimPCD_ADS
  USE L2C_MieVec_MDS, only:   L2C_MieVec_MDS_type, Init_L2C_MieVec_MDS, &
                              Print_L2C_MieVec_MDS, &
                              AsciiWrite_L2C_MieVec_MDS
  USE L2C_RayleighVec_MDS, only: L2C_RayleighVec_MDS_type,   &
                                 Init_L2C_RayleighVec_MDS,   &
                                 Print_L2C_RayleighVec_MDS,  &
                                 AsciiWrite_L2C_RaylVec_MDS

  ! support modules
  USE EE_CFI_Datatypes, only: DateTimeType,& 
       InitDateTime, SetDateTime, PrintDateTime, &
       IntAuc, IntAs, IntAd, IntAl, IntAus, IntAul, &
       maxlen_IntAs, SetIntAs_or_missing, do_range_check
  USE numerics, only: r8_, missing_indicator_real
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
       error_reading_file, error_program_usage, error_writing_file, &
       error_out_of_valid_range
  USE Compiler_Features, only: newline
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates
  USE AeolusConstants, only: software_version_L2BP => software_version
  USE LunManager, only: fileunit_stdout

  !  #]
  !  #[ Parameter and data type definitions
  implicit none

  TYPE L2BC_HDR_DataType
     !  #[

     ! datastructures used to construct the L2B output file
     TYPE(FH_type),       pointer :: FH
     TYPE(MPH_type),      pointer :: MPH
     TYPE(L2BC_SPH_type), pointer :: SPH
     !
  END TYPE L2BC_HDR_DataType
     !  #]

! todo: rename to L2BC_DBL_DataType
  TYPE L2BC_BRC_DataType
     !  #[
     !
     ! NOTE: because we now have different number of dataset records for the
     ! different dataset types, we no longer can use an array of L2BC_BRC
     ! structures with size NumBRCs. In stead we have to use a single 
     ! L2BC_BRC structure with inside it arrays of variable length for
     ! each dataset.
     ! (this also allows to merge the L2BC_HDR_DataType and
     !  L2BC_BRC_DataType again, if time permits)
     !
     ! the 11 attached L2B-datasets
! TODO: add 2 new datasets to store the grouping results:
!       Mie_Grouping, Rayleigh_Grouping (using the same structure)
! POSSIBLE TODO: modify Meas_Map_ADS dataset
!       to report on a flat list of measurements (i.e. remove the BRC
!       granularity).
     !
     TYPE(L2B_Meas_Map_ADS_type), & ! array length: NumMeasurements
          dimension(:), pointer :: Meas_Map_ADS
     TYPE(L2B_Grouping_ADS_type), & ! array length: NumMieGroups
          dimension(:), pointer :: Mie_Grouping_ADS
     TYPE(L2B_Grouping_ADS_type), & ! array length: NumRayleighGroups
          dimension(:), pointer :: Rayleigh_Grouping_ADS
     TYPE(L2B_Geoloc_ADS_type), & ! array length: NumMieWindResults
          dimension(:), pointer :: Mie_Geoloc_ADS
     TYPE(L2B_Geoloc_ADS_type), & ! array length: NumRayleighWindResults
          dimension(:), pointer :: Rayleigh_Geoloc_ADS
     TYPE(L2B_AMD_PCD_ADS_type), & ! array length: NumAMDprofiles
          dimension(:), pointer :: AMD_PCD_ADS
     TYPE(L2B_Meas_PCD_ADS_type), & ! array length: NumMeasurements
          dimension(:), pointer :: Meas_PCD_ADS
     TYPE(L2B_Mie_Wind_PCD_ADS_type), & ! array length: NumMieWindResults
          dimension(:), pointer :: Mie_Wind_PCD_ADS
     TYPE(L2B_Rayleigh_Wind_PCD_ADS_type), & ! arr.len.: NumRayleighWindResults
          dimension(:), pointer :: Rayleigh_Wind_PCD_ADS
     TYPE(L2B_Mie_MDS_type), & ! array length: NumMieWindResults
          dimension(:), pointer :: Mie_Wind_MDS
     TYPE(L2B_Rayleigh_MDS_type), & ! array length: NumRayleighWindResults
          dimension(:), pointer :: Rayleigh_Wind_MDS 
     TYPE(L2B_Wind_Profile_MDS_type), & ! array length: NumMieWindProfiles
          dimension(:), pointer :: Mie_Wind_Profile_MDS 
     TYPE(L2B_Wind_Profile_MDS_type), & ! array length: NumRayleighWindProfiles
          dimension(:), pointer :: Rayleigh_Wind_Profile_MDS 
     
     ! the 6 external L2B-references are stored as DSDs only
     !TYPE(L1B_type),              pointer :: Aeolus_Level_1B_Product
     !TYPE(L2B_Met_MDS_type),      pointer :: Aux_Met_Product
     !TYPE(L2B_RBC_ADS_type),      pointer :: Aux_RBC_Product
     !TYPE(L2B_CLM_ADS_type),      pointer :: Aux_CLM_Product
     !TYPE(L2B_CAL_ADS_type),      pointer :: Aux_CAL_Product
     !TYPE(L2B_Param_ADS_type),    pointer :: Level_2B_Proc_Params
     !
     ! DataSets only present for L2C
     !
     ! the 2 external L2C-references are stored as DSDs only
     !TYPE(L2B_type),              pointer :: Aeolus_Level_2B_Product
     !TYPE(L2C_Param_ADS_type),    pointer :: Level_2C_Proc_Params
     !
     ! the 4 attached L2C-datasets
     TYPE(L2C_Mie_AssimPCD_ADS_type), & ! array length: NumMieWindResults
          dimension(:), pointer :: Mie_Assim_PCD_ADS
     TYPE(L2C_Rayleigh_AssimPCD_ADS_type), & ! arr.len.: NumRayleighWindResults
          dimension(:), pointer :: Rayleigh_Assim_PCD_ADS
     TYPE(L2C_MieVec_MDS_type), & ! array length: NumMieWindResults
          dimension(:), pointer :: Mie_VecWind_MDS
     TYPE(L2C_RayleighVec_MDS_type), & ! array length: NumRayleighWindResults
          dimension(:), pointer :: Rayleigh_VecWind_MDS

  END TYPE L2BC_BRC_DataType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !---------------------------------------------
  subroutine Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
    !  #[ allocate and init the header sturctures
    TYPE(L2BC_HDR_DataType),  intent(out) :: L2BC_Headers      ! output
    integer,                  intent(out) :: error_flag        ! output

    ! local variables
    integer :: AllocStatus

    ! USAGE of this init subroutine:
    ! The main L2B_processor should call this init routine only once!

    ! init
    error_flag = no_error

    nullify(L2BC_Headers%FH)
    allocate(L2BC_Headers%FH ,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L2BC_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_FH(L2BC_Headers%FH,error_flag)
    IF (error_flag .ne. no_error) return

    nullify(L2BC_Headers%MPH)
    allocate(L2BC_Headers%MPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L2BC_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_MPH(L2BC_Headers%MPH,error_flag)
    IF (error_flag .ne. no_error) return

    nullify(L2BC_Headers%SPH)
    allocate(L2BC_Headers%SPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L2BC_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_L2BC_SPH(L2BC_Headers%SPH,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Init_L2BC_HDR_DataStructure
    !  #]
  subroutine Delete_L2BC_HDR_DataStructure(L2BC_Headers)
    !  #[
    TYPE(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers ! input/output
    ! (contents will be deallocated after this routine)

    ! clean up the header datastructures

    IF (associated(L2BC_Headers%FH)) THEN
       deallocate(L2BC_Headers%FH )
    ENDIF
    IF (associated(L2BC_Headers%MPH)) THEN
       deallocate(L2BC_Headers%MPH)
    ENDIF
    IF (associated(L2BC_Headers%SPH)) THEN
       call Delete_L2BC_SPH(L2BC_Headers%SPH)
       deallocate(L2BC_Headers%SPH)
    ENDIF

  end subroutine Delete_L2BC_HDR_DataStructure
    !  #]
  subroutine Print_L2BC_HDR_DataStructure(L2BC_Headers, prefix, &
                                          error_flag, L2C_flag)
    !  #[ ascii output to screen
    TYPE(L2BC_HDR_DataType), intent(in)  :: L2BC_Headers  ! input
    character(len=*),        intent(in)  :: prefix        ! input
    integer,                 intent(out) :: error_flag    ! output
    logical,   optional,     intent(in)  :: L2C_flag      ! optional input

    call AsciiWrite_L2BC_HDR_DataStruct(L2BC_Headers, &
                                        fileunit_stdout, prefix, &
                                        error_flag, L2C_flag)

  end subroutine Print_L2BC_HDR_DataStructure
    !  #]
  subroutine AsciiWrite_L2BC_HDR_DataStruct(L2BC_Headers, fileunit, prefix, &
                                            error_flag, L2C_flag)
    !  #[ ascii output to a file
    TYPE(L2BC_HDR_DataType), intent(in)  :: L2BC_Headers  ! input
    integer,             intent(in)  :: fileunit      ! input
    character(len=*),    intent(in)  :: prefix        ! input
    integer,             intent(out) :: error_flag    ! output
    logical,   optional, intent(in)  :: L2C_flag         ! optional input

    ! init
    error_flag = no_error

    call AsciiWrite_FH(L2BC_Headers%FH, fileunit,&
                       prefix=trim(prefix)//"%FH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_MPH(L2BC_Headers%MPH,fileunit,&
                        prefix=trim(prefix)//"%MPH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_L2BC_SPH(L2BC_Headers%SPH,fileunit,&
                             prefix=trim(prefix)//"%SPH",&
                             error_flag=error_flag,L2C_flag=L2C_flag)
    IF(error_flag .ne. no_error) return

  end subroutine AsciiWrite_L2BC_HDR_DataStruct
    !  #]
  !---------------------------------------------
  subroutine Init_L2BC_BRC_DataStructure(L2BC)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(out) :: L2BC ! output

    ! init the module datastructure
    nullify(L2BC%Meas_Map_ADS)
    nullify(L2BC%Mie_Grouping_ADS)
    nullify(L2BC%Rayleigh_Grouping_ADS)
    nullify(L2BC%Mie_Geoloc_ADS)
    nullify(L2BC%Rayleigh_Geoloc_ADS)
    nullify(L2BC%AMD_PCD_ADS)
    nullify(L2BC%Meas_PCD_ADS)
    nullify(L2BC%Mie_Wind_PCD_ADS)
    nullify(L2BC%Rayleigh_Wind_PCD_ADS)
    nullify(L2BC%Mie_Wind_MDS)
    nullify(L2BC%Rayleigh_Wind_MDS)
    nullify(L2BC%Mie_Wind_Profile_MDS)
    nullify(L2BC%Rayleigh_Wind_Profile_MDS)
    nullify(L2BC%Mie_Assim_PCD_ADS)
    nullify(L2BC%Rayleigh_Assim_PCD_ADS)
    nullify(L2BC%Mie_VecWind_MDS)
    nullify(L2BC%Rayleigh_VecWind_MDS)

  end subroutine Init_L2BC_BRC_DataStructure
    !  #]
  subroutine Allocate_L2BC_BRC_DataStructure(L2BC, NumMeasurements, &
              NumMieGroups, NumRayleighGroups, &
              NumMieWindResults, NumRayleighWindResults, &
              NumMieProfiles, NumRayleighProfiles, &
              NumAMDprofiles, error_flag, L2C_flag)
    !  #[
    ! use this routine to allocate the datastructure when creating
    ! a L2B/L2C datastructure from scratch (i.e. when it is not read from file)
    ! note:
    ! make sure the L2BC struct is initialised with Init_L2BC_BRC_DataStructure
    ! before entering this allocation subroutine.
    
    TYPE(L2BC_BRC_DataType), intent(out) :: L2BC    ! output
    integer,         intent(in)  :: NumMeasurements        ! input
    integer,         intent(in)  :: NumMieGroups           ! input
    integer,         intent(in)  :: NumRayleighGroups      ! input
    integer(IntAul), intent(in)  :: NumMieWindResults      ! input
    integer(IntAul), intent(in)  :: NumRayleighWindResults ! input
    integer(IntAul), intent(in)  :: NumMieProfiles         ! input
    integer(IntAul), intent(in)  :: NumRayleighProfiles    ! input
    integer,         intent(in)  :: NumAMDprofiles  ! input
    integer,         intent(out) :: error_flag      ! output
    logical,optional,intent(in)  :: L2C_flag        ! optional input

    ! local variable
    integer(IntAul) :: i
    integer :: AllocStatus
    logical :: L2C_flag_local
    
    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    ! init
    error_flag = no_error

    allocate(L2BC%Meas_Map_ADS(NumMeasurements),&
             L2BC%Mie_Grouping_ADS(NumMieGroups), &
             L2BC%Rayleigh_Grouping_ADS(NumRayleighGroups), &
             L2BC%Mie_Geoloc_ADS(NumMieWindResults), &
             L2BC%Rayleigh_Geoloc_ADS(NumRayleighWindResults), &
             L2BC%AMD_PCD_ADS(NumAMDprofiles), &
             L2BC%Meas_PCD_ADS(NumMeasurements), &
             L2BC%Mie_Wind_PCD_ADS(NumMieWindResults), &
             L2BC%Rayleigh_Wind_PCD_ADS(NumRayleighWindResults), &
             L2BC%Mie_Wind_MDS(NumMieWindResults), &
             L2BC%Rayleigh_Wind_MDS(NumRayleighWindResults),&
             L2BC%Mie_Wind_Profile_MDS(NumMieProfiles),&
             L2BC%Rayleigh_Wind_Profile_MDS(NumRayleighProfiles),&
             stat=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
            "Allocate_L2BC_DataStructure for L2B-datasets")
       error_flag = error_allocate
       return
    ENDIF

    do i=1,NumMeasurements
       call Init_L2B_Meas_Map_ADS(L2BC%Meas_Map_ADS(i))
    end do

    do i=1,NumMieGroups
       call Init_L2B_Grouping_ADS(L2BC%Mie_Grouping_ADS(i))
    end do

    do i=1,NumRayleighGroups
       call Init_L2B_Grouping_ADS(L2BC%Rayleigh_Grouping_ADS(i))
    end do

    do i=1,NumMieWindResults
       call Init_L2B_Geoloc_ADS(L2BC%Mie_Geoloc_ADS(i))
    end do

    do i=1,NumRayleighWindResults
       call Init_L2B_Geoloc_ADS(L2BC%Rayleigh_Geoloc_ADS(i))
    end do

    do i=1,NumAMDprofiles
       call Init_L2B_AMD_PCD_ADS(L2BC%AMD_PCD_ADS(i))
    end do

    do i=1,NumMeasurements
       call Init_L2B_Meas_PCD_ADS(L2BC%Meas_PCD_ADS(i))
    end do

    do i=1,NumMieWindResults
       call Init_L2B_Mie_Wind_PCD_ADS(L2BC%Mie_Wind_PCD_ADS(i))
    end do

    do i=1,NumRayleighWindResults
       call Init_L2B_Rayleigh_Wind_PCD_ADS(L2BC%Rayleigh_Wind_PCD_ADS(i))
    end do

    do i=1,NumMieWindResults
       call Init_L2B_Mie_MDS(L2BC%Mie_Wind_MDS(i))
    end do
    
    do i=1,NumRayleighWindResults
       call Init_L2B_Rayleigh_MDS(L2BC%Rayleigh_Wind_MDS(i))
    end do

    do i=1,NumMieProfiles
       call Init_L2B_Wind_Profile_MDS(L2BC%Mie_Wind_Profile_MDS(i))
    end do

    do i=1,NumRayleighProfiles
       call Init_L2B_Wind_Profile_MDS(L2BC%Rayleigh_Wind_Profile_MDS(i))
    end do

    L2C_Case: IF (L2C_flag_local) THEN
       allocate(L2BC%Mie_Assim_PCD_ADS(NumMieWindResults),       &
                L2BC%Rayleigh_Assim_PCD_ADS(NumRayleighWindResults),       &
                L2BC%Mie_VecWind_MDS(NumMieWindResults),     &
                L2BC%Rayleigh_VecWind_MDS(NumRayleighWindResults),&
                stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error, "Allocation failure in subroutine "//&
               "Allocate_L2BC_DataStructure for L2C-datasets")
          error_flag = error_allocate
          return
       ENDIF
       
       do i=1,NumMieWindResults
          call Init_L2C_Mie_AssimPCD_ADS(L2BC%Mie_Assim_PCD_ADS(i))
       end do

       do i=1,NumRayleighWindResults
          call Init_L2C_Rayleigh_AssimPCD_ADS(L2BC%Rayleigh_Assim_PCD_ADS(i))
       end do

       do i=1,NumMieWindResults
          call Init_L2C_MieVec_MDS(L2BC%Mie_VecWind_MDS(i))
       end do

       do i=1,NumRayleighWindResults
          call Init_L2C_RayleighVec_MDS(L2BC%Rayleigh_VecWind_MDS(i))
       end do

    END IF L2C_Case ! L2C_flag_local

  end subroutine Allocate_L2BC_BRC_DataStructure
    !  #]
  subroutine Delete_L2BC_BRC_DataStructure(L2BC)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(inout) :: L2BC ! input/output
    ! (contents will be deallocated after this routine)

    ! local variables
    !integer :: i

    ! clean up the L2B-related datasets

    ! these 13 have no internal allocated fields, so no delete call needed
    !call Delete_L2B_Meas_Map_ADS(L2BC%Meas_Map_ADS(i))
    !call Delete_L2B_Grouping_ADS(L2BC%Mie_Grouping_ADS(i))
    !call Delete_L2B_Grouping_ADS(L2BC%Rayleigh_Grouping_ADS(i))
    !call Delete_L2B_Geoloc_ADS(L2BC%Mie_Geoloc_ADS(i))
    !call Delete_L2B_Geoloc_ADS(L2BC%Rayleigh_Geoloc_ADS(i))
    !call Delete_L2B_AMD_PCD_ADS(L2BC%AMD_PCD_ADS(i))
    !call Delete_L2B_Meas_PCD_ADS(L2BC%Meas_PCD_ADS(i))
    !call Delete_L2B_Wind_PCD_ADS(L2BC%Mie_Wind_PCD_ADS(i))
    !call Delete_L2B_Wind_PCD_ADS(L2BC%Rayleigh_Wind_PCD_ADS(i))
    !call Delete_L2B_Mie_MDS(L2BC%Mie_Wind_MDS(i))
    !call Delete_L2B_Rayleigh_MDS(L2BC%Rayleigh_Wind_MDS(i))
    !call Delete_L2B_Wind_Profile_MDS(L2BC%Mie_Wind_Profile_MDS)
    !call Delete_L2B_Wind_Profile_MDS(L2BC%Rayleigh_Wind_Profile_MDS)

    ! clean up the L2C-related datasets

    ! these 4 have no internal allocated fields, so no delete call needed
    !call Delete_L2C_AssimPCD_ADS(L2BC%Mie_Assim_PCD_ADS(i))
    !call Delete_L2C_AssimPCD_ADS(L2BC%Rayleigh_Assim_PCD_ADS(i))
    !call Delete_L2C_MieVec_MDS(L2BC%Mie_VecWind_MDS(i))
    !call Delete_L2C_RayleighVec_MDS(L2BC%Rayleigh_VecWind_MDS(i))

    ! deallocate the L2B-related datasets
    IF (associated(L2BC%Meas_Map_ADS)) &
         deallocate(L2BC%Meas_Map_ADS)
    IF (associated(L2BC%Mie_Grouping_ADS)) &
         deallocate(L2BC%Mie_Grouping_ADS)
    IF (associated(L2BC%Rayleigh_Grouping_ADS)) &
         deallocate(L2BC%Rayleigh_Grouping_ADS)
    IF (associated(L2BC%Mie_Geoloc_ADS)) &
         deallocate(L2BC%Mie_Geoloc_ADS)
    IF (associated(L2BC%Rayleigh_Geoloc_ADS)) &
         deallocate(L2BC%Rayleigh_Geoloc_ADS)
    IF (associated(L2BC%AMD_PCD_ADS)) &
         deallocate(L2BC%AMD_PCD_ADS)
    IF (associated(L2BC%Meas_PCD_ADS)) &
         deallocate(L2BC%Meas_PCD_ADS)
    IF (associated(L2BC%Mie_Wind_PCD_ADS)) &
         deallocate(L2BC%Mie_Wind_PCD_ADS)
    IF (associated(L2BC%Rayleigh_Wind_PCD_ADS)) &
         deallocate(L2BC%Rayleigh_Wind_PCD_ADS)
    IF (associated(L2BC%Mie_Wind_MDS)) &
         deallocate(L2BC%Mie_Wind_MDS)
    IF (associated(L2BC%Rayleigh_Wind_MDS)) &
         deallocate(L2BC%Rayleigh_Wind_MDS)
    IF (associated(L2BC%Mie_Wind_Profile_MDS)) &
         deallocate(L2BC%Mie_Wind_Profile_MDS)
    IF (associated(L2BC%Rayleigh_Wind_Profile_MDS)) &
         deallocate(L2BC%Rayleigh_Wind_Profile_MDS)

    ! deallocate the L2C-related datasets
    IF (associated(L2BC%Mie_Assim_PCD_ADS)) &
         deallocate(L2BC%Mie_Assim_PCD_ADS)
    IF (associated(L2BC%Rayleigh_Assim_PCD_ADS)) &
         deallocate(L2BC%Rayleigh_Assim_PCD_ADS)
    IF (associated(L2BC%Mie_VecWind_MDS)) &
         deallocate(L2BC%Mie_VecWind_MDS)
    IF (associated(L2BC%Rayleigh_VecWind_MDS)) &
         deallocate(L2BC%Rayleigh_VecWind_MDS)

  end subroutine Delete_L2BC_BRC_DataStructure
    !  #]
  subroutine Print_L2BC_BRC_DataStructure(L2BC, &
                     start_dsr, stop_dsr, prefix, &
                     PrintAll, PrintAllDSRs, error_flag, &
                     WriteMeasMap, &
                     WriteMieGrouping, WriteRayleighGrouping, &
                     WriteMieGeoloc, WriteRayleighGeoloc,&
                     WriteAMDPCD, WriteMeasPCD, &
                     WriteMieWindPCD, WriteRayleighWindPCD, &
                     WriteMieWinds, WriteRayleighWinds,&
                     WriteMieProfiles, WriteRayleighProfiles,&
                     L2C_flag,&
                     WriteMieAssimPCD, WriteRayleighAssimPCD, &
                     WriteMieVecWind, WriteRayleighVecWind)
    !  #[ ascii output to screen
    TYPE(L2BC_BRC_DataType), intent(in)  :: L2BC ! input
    integer,             intent(in)  :: start_dsr     ! input
    integer,             intent(in)  :: stop_dsr      ! input
    character(len=*),    intent(in)  :: prefix        ! input
    logical,             intent(in)  :: PrintAll      ! input
    logical,             intent(in)  :: PrintAllDSRs  ! input
    integer,             intent(out) :: error_flag    ! output
    logical,             intent(in)  :: WriteMeasMap          ! input
    logical,             intent(in)  :: WriteMieGrouping      ! input
    logical,             intent(in)  :: WriteRayleighGrouping ! input
    logical,             intent(in)  :: WriteMieGeoloc        ! input
    logical,             intent(in)  :: WriteRayleighGeoloc   ! input
    logical,             intent(in)  :: WriteAMDPCD           ! input
    logical,             intent(in)  :: WriteMeasPCD          ! input
    logical,             intent(in)  :: WriteMieWindPCD       ! input
    logical,             intent(in)  :: WriteRayleighWindPCD  ! input
    logical,             intent(in)  :: WriteMieWinds         ! input
    logical,             intent(in)  :: WriteRayleighWinds    ! input
    logical,             intent(in)  :: WriteMieProfiles      ! input
    logical,             intent(in)  :: WriteRayleighProfiles ! input
    logical,   optional, intent(in)  :: L2C_flag              ! optional input
    logical,   optional, intent(in)  :: WriteMieAssimPCD      ! optional input
    logical,   optional, intent(in)  :: WriteRayleighAssimPCD ! optional input
    logical,   optional, intent(in)  :: WriteMieVecWind       ! optional input
    logical,   optional, intent(in)  :: WriteRayleighVecWind  ! optional input
    ! these last 4 optional items are required in case L2C_flag
    ! is present and is set to true!

    call AsciiWrite_L2BC_BRC_DataStruct(L2BC, fileunit_stdout, &
                     start_dsr, stop_dsr, prefix, &
                     PrintAll, PrintAllDSRs, error_flag, &
                     WriteMeasMap, &
                     WriteMieGrouping, WriteRayleighGrouping, &
                     WriteMieGeoloc, WriteRayleighGeoloc,&
                     WriteAMDPCD, WriteMeasPCD, &
                     WriteMieWindPCD, WriteRayleighWindPCD, &
                     WriteMieWinds, WriteRayleighWinds,&
                     WriteMieProfiles, WriteRayleighProfiles,&
                     L2C_flag,&
                     WriteMieAssimPCD, WriteRayleighAssimPCD, &
                     WriteMieVecWind, WriteRayleighVecWind)

  end subroutine Print_L2BC_BRC_DataStructure
    !  #]
  subroutine AsciiWrite_L2BC_BRC_DataStruct(L2BC, fileunit, &
                     start_dsr, stop_dsr, prefix, &
                     PrintAll, PrintAllDSRs, error_flag, &
                     WriteMeasMap, &
                     WriteMieGrouping, WriteRayleighGrouping, &
                     WriteMieGeoloc, WriteRayleighGeoloc,&
                     WriteAMDPCD, WriteMeasPCD, &
                     WriteMieWindPCD, WriteRayleighWindPCD, &
                     WriteMieWinds, WriteRayleighWinds,&
                     WriteMieProfiles, WriteRayleighProfiles,&
                     L2C_flag,&
                     WriteMieAssimPCD, WriteRayleighAssimPCD, &
                     WriteMieVecWind, WriteRayleighVecWind)
    !  #[ ascii output to a file
    TYPE(L2BC_BRC_DataType), intent(in)  :: L2BC ! input
    integer,             intent(in)  :: fileunit      ! input
    integer,             intent(in)  :: start_dsr     ! input
    integer,             intent(in)  :: stop_dsr      ! input
    character(len=*),    intent(in)  :: prefix        ! input
    logical,             intent(in)  :: PrintAll      ! input
    logical,             intent(in)  :: PrintAllDSRs  ! input
    integer,             intent(out) :: error_flag    ! output
    logical,             intent(in)  :: WriteMeasMap          ! input
    logical,             intent(in)  :: WriteMieGrouping      ! input
    logical,             intent(in)  :: WriteRayleighGrouping ! input
    logical,             intent(in)  :: WriteMieGeoloc        ! input
    logical,             intent(in)  :: WriteRayleighGeoloc   ! input
    logical,             intent(in)  :: WriteAMDPCD           ! input
    logical,             intent(in)  :: WriteMeasPCD          ! input
    logical,             intent(in)  :: WriteMieWindPCD       ! input
    logical,             intent(in)  :: WriteRayleighWindPCD  ! input
    logical,             intent(in)  :: WriteMieWinds         ! input
    logical,             intent(in)  :: WriteRayleighWinds    ! input
    logical,             intent(in)  :: WriteMieProfiles      ! input
    logical,             intent(in)  :: WriteRayleighProfiles ! input
    logical,   optional, intent(in)  :: L2C_flag              ! optional input
    logical,   optional, intent(in)  :: WriteMieAssimPCD      ! optional input
    logical,   optional, intent(in)  :: WriteRayleighAssimPCD ! optional input
    logical,   optional, intent(in)  :: WriteMieVecWind       ! optional input
    logical,   optional, intent(in)  :: WriteRayleighVecWind  ! optional input
    ! these last 4 optional items are required in case L2C_flag
    ! is present and is set to true!
    
    ! NOTE that the PrintAll switch is used to decide whether the 
    ! datasets should be printed completely, or just the elements
    ! between start_dsr and stop_dsr.

    ! local variables
    logical :: L2C_flag_local
    logical :: do_WriteMieAssimPCD
    logical :: do_WriteRayleighAssimPCD
    logical :: do_WriteMieVecWind
    logical :: do_WriteRayleighVecWind
    integer :: dsr1, dsr2, dsr, s
    character(len=35) :: text_dsr, text_size

    ! init
    error_flag = no_error

    L2C_flag_local = .false.
    IF (present(L2C_flag)) L2C_flag_local = L2C_flag

    do_WriteMieAssimPCD      = .false.
    do_WriteRayleighAssimPCD = .false.
    do_WriteMieVecWind       = .false.
    do_WriteRayleighVecWind  = .false.
    if (present(WriteMieAssimPCD)) &
         do_WriteMieAssimPCD = WriteMieAssimPCD
    if (present(WriteRayleighAssimPCD)) &
         do_WriteRayleighAssimPCD = WriteRayleighAssimPCD
    if (present(WriteMieVecWind)) &
         do_WriteMieVecWind  = WriteMieVecWind
    if (present(WriteRayleighVecWind)) &
         do_WriteRayleighVecWind = WriteRayleighVecWind

    ! catch some usage errors
    IF (L2C_flag_local) THEN
       !  #[ ensure L2C switches are present if L2C_flag = .true.
       if (.not. present(WriteMieAssimPCD)) then
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteMieAssimPCD must be present when "//&
               "L2C_flag=.true. !!!")
          error_flag = error_programming
          return
       end if
       if (.not. present(WriteRayleighAssimPCD)) then
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteRayleighAssimPCD must be present when "//&
               "L2C_flag=.true. !!!")
          error_flag = error_programming
          return
       end if
       if (.not. present(WriteMieVecWind)) then
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteMieVecWind must be present when "//&
               "L2C_flag=.true. !!!")
          error_flag = error_programming
          return
       end if
       if (.not. present(WriteRayleighVecWind)) then
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteRayleighVecWind must be present when "//&
               "L2C_flag=.true. !!!")
          error_flag = error_programming
          return
       end if
       !  #]
    ELSE 
       !  #[ ensure L2C switches are only used if L2C_flag = .true.
       IF (do_WriteMieAssimPCD) THEN
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteMieAssimPCD=.true. may only be used in "//&
               "combination with L2C_flag=.true., but currently it seems "//&
               "L2C_flag=.false. !!!")
          error_flag = error_programming
          return
       END IF
       IF (do_WriteRayleighAssimPCD) THEN
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteRayleighAssimPCD=.true. may only be used in "//&
               "combination with L2C_flag=.true., but currently it seems "//&
               "L2C_flag=.false. !!!")
          error_flag = error_programming
          return
       END IF
       IF (do_WriteMieVecWind) THEN
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteMieVecWind=.true. may only be used in "//&
               "combination with L2C_flag=.true., but currently it seems "//&
               "L2C_flag=.false. !!!")
          error_flag = error_programming
          return
       END IF
       IF (do_WriteRayleighVecWind) THEN
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_DataStructure: "//&
               " switch WriteRayleighVecWind=.true. may only be used in "//&
               "combination with L2C_flag=.true., but currently it seems "//&
               "L2C_flag=.false. !!!")
          error_flag = error_programming
          return
       END IF
       !  #]
    END IF

    ! the 13 attached L2B datasets

    IF (WriteMeasMap) THEN
       !  #[ 1
       s = size(L2BC%Meas_Map_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMeasMap: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMeasMap: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Meas_Map_ADS(L2BC%Meas_Map_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Meas_Map_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  PrintAll=PrintAll, &
                  error_flag=error_flag)
             IF (error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Meas_Map_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMieGrouping) THEN
       !  #[ 2
       s = size(L2BC%Mie_Grouping_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieGrouping: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieGrouping: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Grouping_ADS(L2BC%Mie_Grouping_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Mie_Grouping_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF (error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_Grouping_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteRayleighGrouping) THEN
       !  #[ 3
       s = size(L2BC%Rayleigh_Grouping_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighGrouping: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighGrouping: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Grouping_ADS(L2BC%Rayleigh_Grouping_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Rayleigh_Grouping_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF (error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_Grouping_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMieGeoloc) THEN
       !  #[ 4
       s = size(L2BC%Mie_Geoloc_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieGeoloc: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieGeoloc: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Geoloc_ADS(L2BC%Mie_Geoloc_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Mie_Geoloc_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF (error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_Geoloc_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteRayleighGeoloc) THEN
       !  #[ 5
       s = size(L2BC%Rayleigh_Geoloc_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighGeoloc: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighGeoloc: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
          
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Geoloc_ADS(L2BC%Rayleigh_Geoloc_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Rayleigh_Geoloc_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF (error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_Geoloc_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteAMDPCD) THEN
       !  #[ 6
       s = size(L2BC%AMD_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteAMDPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteAMDPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_AMD_PCD_ADS(L2BC%AMD_PCD_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%AMD_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%AMD_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMeasPCD) THEN
       !  #[ 7
       s = size(L2BC%Meas_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMeasPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMeasPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Meas_PCD_ADS(L2BC%Meas_PCD_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Meas_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  PrintAll=PrintAll,&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Meas_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMieWindPCD) THEN
       !  #[ 8
       s = size(L2BC%Mie_Wind_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieWindPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieWindPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Mie_Wind_PCD_ADS(L2BC%Mie_Wind_PCD_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Mie_Wind_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_Wind_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteRayleighWindPCD) THEN
       !  #[ 9
       s = size(L2BC%Rayleigh_Wind_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index WriteRayleighWindPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighWindPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             !    1234567890123456789012345678901
             call AsciiWrite_L2B_RaylWind_PCD_ADS(&
                  L2BC%Rayleigh_Wind_PCD_ADS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Rayleigh_Wind_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_Wind_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMieWinds) THEN
       !  #[ 10
       s = size(L2BC%Mie_Wind_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieWinds: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieWinds: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Mie_MDS(L2BC%Mie_Wind_MDS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Mie_Wind_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_Wind_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteRayleighWinds) THEN
       !  #[ 11
       s = size(L2BC%Rayleigh_Wind_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighWinds: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighWinds: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Rayleigh_MDS(L2BC%Rayleigh_Wind_MDS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Rayleigh_Wind_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Rayleigh_Wind_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteMieProfiles) THEN
       !  #[ 12
       s = size(L2BC%Mie_Wind_Profile_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieProfiles: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieProfiles: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Wind_Profile_MDS(&
                  L2BC%Mie_Wind_Profile_MDS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Mie_Wind_Profile_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  PrintAll=PrintAll, error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Mie_Wind_Profile_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (WriteRayleighProfiles) THEN
       !  #[ 13
       s = size(L2BC%Rayleigh_Wind_Profile_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighProfiles: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighProfiles: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2B_Wind_Profile_MDS(&
                  L2BC%Rayleigh_Wind_Profile_MDS(dsr), &
                  fileunit, &
                  prefix=trim(prefix)//"%Rayleigh_Wind_Profile_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  PrintAll=PrintAll, error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_Wind_Profile_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    ! the 4 attached L2C datasets

    IF (do_WriteMieAssimPCD) THEN
       !  #[ 1
       s = size(L2BC%Mie_Assim_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieAssimPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieAssimPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if
       
       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2C_Mie_AssimPCD_ADS(&
                  L2BC%Mie_Assim_PCD_ADS(dsr),&
                  fileunit,&
                  prefix=trim(prefix)//"%Mie_Assim_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_Assim_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (do_WriteRayleighAssimPCD) THEN
       !  #[ 2
       s = size(L2BC%Rayleigh_Assim_PCD_ADS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighAssimPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighAssimPCD: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2C_RaylAssimPCD_ADS(&
                  L2BC%Rayleigh_Assim_PCD_ADS(dsr), fileunit,&
                  prefix=trim(prefix)//"%Rayleigh_Assim_PCD_ADS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_Assim_PCD_ADS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (do_WriteMieVecWind) THEN
       !  #[ 3
       s = size(L2BC%Mie_VecWind_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteMieVecWind: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteMieVecWind: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2C_MieVec_MDS(&
                  L2BC%Mie_VecWind_MDS(dsr),fileunit,&
                  prefix=trim(prefix)//"%Mie_VecWind_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,"cannot print L2BC%Mie_VecWind_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    IF (do_WriteRayleighVecWind) THEN
       !  #[ 4
       s = size(L2BC%Rayleigh_VecWind_MDS)
       dsr1 = start_dsr
       dsr2 = stop_dsr
       if (PrintAllDSRs) then
          dsr1 = 1
          dsr2 = s
       end if

       ! safety checks
       if (s .gt. 0) then
          if ( (dsr1 .lt. 1) .or. (dsr1 .gt. s) ) then
             write(text_dsr,*,err=999) dsr1
             call logmsg(log_error, &
                         'invalid dsr1 index for WriteRayleighVecWind: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
          if ( (dsr2 .lt. 1) .or. (dsr2 .gt. s) ) then
             write(text_dsr,*,err=999) dsr2
             call logmsg(log_error, &
                         'invalid dsr2 index for WriteRayleighVecWind: '//&
                         trim(adjustl(text_dsr)))
             error_flag = error_program_usage
             return
          end if
       end if

       do dsr=dsr1,dsr2
          write(text_dsr,*,err=999) dsr
          if ( (dsr .ge. 1) .or. (dsr .le. s) ) then
             call AsciiWrite_L2C_RaylVec_MDS(&
                  L2BC%Rayleigh_VecWind_MDS(dsr),fileunit,&
                  prefix=trim(prefix)//"%Rayleigh_VecWind_MDS("//&
                  trim(adjustl(text_dsr))//")",&
                  error_flag=error_flag)
             IF(error_flag .ne. no_error) return
          else
             write(text_size,*,err=999) s
             call logmsg(log_warn,&
                  "cannot print L2BC%Rayleigh_VecWind_MDS dsr "//&
                  trim(adjustl(text_dsr))//" since it is out of range! "//&
                  "Available dsr index numbers are 1 upto "//&
                  trim(adjustl(text_size))//"; skipping this dsr")
          end if
       end do
       !  #]
    END IF

    return

999 call logmsg(log_error,"Error in AsciiWrite_L2BC_BRC_DataStruct: "//&
         "could not convert integer to string")
    error_flag = error_programming
    return

  end subroutine AsciiWrite_L2BC_BRC_DataStruct
    !  #]
  subroutine AsciiWrite_L2B_hlos_Data(L2BC, Fileunit, error_flag, &
                                      WriteMie, WriteRayleigh)
    !  #[ ascii output to a file

    ! output from this routine is used to compare the
    ! standalone and Application_Client_Example results with each other

    TYPE(L2BC_BRC_DataType), &
             intent(in)  :: L2BC          ! input
    integer, intent(in)  :: Fileunit      ! input
    integer, intent(out) :: error_flag    ! output
    logical, intent(in)  :: WriteMie      ! input
    logical, intent(in)  :: WriteRayleigh ! input

    ! local variables
    integer            :: i, s

    ! init
    error_flag = no_error

    IF (WriteMie) THEN
       !  #[
       write(Fileunit,*) "================================"
       write(Fileunit,*) "summary of the Mie hlos results:"
       write(Fileunit,*) "================================"

       IF (associated(L2BC%Mie_Wind_MDS)) THEN
          s = size(L2BC%Mie_Wind_MDS)
          do i=1,s
             write(Fileunit,*) &
                  L2BC%Mie_Wind_MDS(i)%WindResult%Mie_Wind_Velocity
          end do
          if (s .eq. 0) write(Fileunit,*) "No Mie hlos results available !"
       ELSE
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_hlos_Data: "//&
                      "the Mie_Wind_MDS seems not associated ...")
          error_flag = error_programming
          return
       END IF

       ! maybe later add printing of profiles
       !call AsciiWrite_L2B_Mie_hlos_profile(L2BC%Mie_Wind_Profile_MDS,&
       !                                     error_flag, o, Fileunit)
       !  #]
    END IF

    IF (WriteRayleigh) THEN
       !  #[
       write(Fileunit,*) "====================================="
       write(Fileunit,*) "summary of the Rayleigh hlos results:"
       write(Fileunit,*) "====================================="

       IF (associated(L2BC%Rayleigh_Wind_MDS)) THEN
          s = size(L2BC%Rayleigh_Wind_MDS)
          do i=1,s
             write(Fileunit,*) &
                  L2BC%Rayleigh_Wind_MDS(i)%WindResult%Rayleigh_Wind_Velocity
          end do
          if (s .eq. 0) write(Fileunit,*) "No Rayleigh hlos results available !"
       ELSE
          call logmsg(log_error,"ERROR in AsciiWrite_L2BC_hlos_Data: "//&
                      "the Rayleigh_MDS seems not associated ...")
          error_flag = error_programming
          return
       END IF

       ! maybe later add printing of profiles
       !call AsciiWrite_L2B_Rayl_hlos_prof(L2BC%Rayleigh_Wind_MDS,&
       !                                   error_flag, o, Fileunit)
       !  #]
    END IF

  end subroutine AsciiWrite_L2B_hlos_Data
  !  #]
  !---------------------------------------------
  subroutine Print_L2B_Mie_hlos_profile(L2BC, L2B_Wind_Profile_MDS, &
                                        error_flag)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(in) :: L2BC   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
              intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer,  intent(out) :: error_flag           ! output

    call AsciiWrite_L2B_Mie_hlos_profile(L2BC, L2B_Wind_Profile_MDS,&
                                         fileunit_stdout, error_flag)

  end subroutine Print_L2B_Mie_hlos_profile
    !  #]
  subroutine AsciiWrite_L2B_Mie_hlos_profile(L2BC, L2B_Wind_Profile_MDS,&
                                             fileunit, error_flag)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(in) :: L2BC   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
              intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer,  intent(in)  :: fileunit             ! input
    integer,  intent(out) :: error_flag           ! output

    ! local variables
    integer(IntAul) :: ds_index
    integer :: wind_id, i, rangebin
    character(len=maxlen_IntAs)  :: str_IntAs
    character(len=1)             :: Validity_Flag
    character(len=50)            :: ds_index_txt, wind_id_txt
    
    error_flag = no_error

    write(Fileunit,*) "Mie hlos-profile with id. ",&
         L2B_Wind_Profile_MDS%L2B_Wind_Profile%profile_id_number

    hlos_prof_loop: DO i=1,size(L2B_Wind_Profile_MDS%&
                                    L2B_Wind_Profile%wind_result_id_number)
       ! assume the id_number equals the index in the dataset
       ds_index = L2B_Wind_Profile_MDS%L2B_Wind_Profile%wind_result_id_number(i)

       if (ds_index .eq. 0) then
          write(Fileunit,*) "no Mie wind result in wind profile, for i= ",i
          cycle hlos_prof_loop
       end if

       wind_id  = int(L2BC%Mie_Wind_MDS(ds_index)%wind_result_id)
       rangebin = int(L2BC%Mie_Wind_MDS(ds_index)%WindResult%which_range_bin)

       ! check the assumption
       if (wind_id .ne. ds_index) then
          write(ds_index_txt,*,err=999) ds_index
          write(wind_id_txt,*,err=999) wind_id
          call logmsg(log_error,"ERROR: index not equal to id_number:"//&
               " ds_index = "//trim(adjustl(ds_index_txt))//&
               " wind_id = "//trim(adjustl(wind_id_txt)))
          error_flag = error_programming
          return
       end if

       call SetIntAs_or_missing(L2BC%Mie_Wind_MDS(ds_index)%&
                     WindResult%Mie_Wind_Velocity, &! IntAs m/s
                     str_IntAs, error_flag)
       if (error_flag .ne. no_error) return

       IF (L2BC%Mie_Wind_MDS(ds_index)%WindResult%Validity_Flag) THEN
          Validity_Flag="1"
       ELSE
          Validity_Flag="0"
       ENDIF

       write(Fileunit,*) "hlos = "//trim(str_IntAs)//"  (valid="//&
            Validity_Flag//") id = ",wind_id," rangebin = ",rangebin
    END DO hlos_prof_loop

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Mie_hlos_profile: "//&
         "could not convert ds_index or wind_id to string.")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_L2B_Mie_hlos_profile
    !  #]
  subroutine Print_L2B_Rayleigh_hlos_profile(L2BC, L2B_Wind_Profile_MDS, &
                                             error_flag)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(in) :: L2BC   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
              intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer,  intent(out) :: error_flag           ! output

    call AsciiWrite_L2B_Rayl_hlos_prof(L2BC, L2B_Wind_Profile_MDS, &
                                       fileunit_stdout, error_flag)

  end subroutine Print_L2B_Rayleigh_hlos_profile
    !  #]
  subroutine AsciiWrite_L2B_Rayl_hlos_prof(L2BC, L2B_Wind_Profile_MDS, &
                                           fileunit, error_flag)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(in) :: L2BC   ! input
    TYPE(L2B_Wind_Profile_MDS_type), &
              intent(in)  :: L2B_Wind_Profile_MDS ! input
    integer,  intent(in)  :: fileunit             ! input
    integer,  intent(out) :: error_flag           ! output

    ! local variables
    integer(IntAul) :: ds_index
    integer :: wind_id, i, rangebin
    character(len=maxlen_IntAs)  :: str_IntAs
    character(len=1)             :: Validity_Flag
    character(len=50)            :: ds_index_txt, wind_id_txt
    
    error_flag = no_error

    write(Fileunit,*) "Rayleigh hlos-profile with id. ",&
         L2B_Wind_Profile_MDS%L2B_Wind_Profile%profile_id_number

    hlos_prof_loop: DO i=1,size(L2B_Wind_Profile_MDS%&
                                   L2B_Wind_Profile%wind_result_id_number)
       ! assume the id_number equals the index in the dataset
       ds_index = L2B_Wind_Profile_MDS%L2B_Wind_Profile%wind_result_id_number(i)

       if (ds_index .eq. 0) then
          write(Fileunit,*) "no Rayleigh wind result in wind profile, for i= ",i
          cycle hlos_prof_loop
       end if

       wind_id  = int(L2BC%Rayleigh_Wind_MDS(ds_index)%wind_result_id)
       rangebin = int(L2BC%Rayleigh_Wind_MDS(ds_index)%&
                           WindResult%which_range_bin)

       ! check the assumption
       if (wind_id .ne. ds_index) then
          write(ds_index_txt,*,err=999) ds_index
          write(wind_id_txt,*,err=999) wind_id
          call logmsg(log_error,"ERROR: index not equal to id_number:"//&
               " ds_index = "//trim(adjustl(ds_index_txt))//&
               " wind_id = "//trim(adjustl(wind_id_txt)))
          error_flag = error_programming
          return
       end if

       call SetIntAs_or_missing(L2BC%Rayleigh_Wind_MDS(ds_index)%&
                     WindResult%Rayleigh_Wind_Velocity, &! IntAs m/s
                     str_IntAs, error_flag)
       if (error_flag .ne. no_error) return

       IF (L2BC%Rayleigh_Wind_MDS(ds_index)%WindResult%Validity_Flag) THEN
          Validity_Flag="1"
       ELSE
          Validity_Flag="0"
       ENDIF

       write(Fileunit,*) "hlos = "//trim(str_IntAs)//"  (valid = "//&
            Validity_Flag//") id = ",wind_id," rangebin = ",rangebin
    END DO hlos_prof_loop

    return
    
999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_Rayl_hlos_profile: "//&
         "could not convert ds_index or wind_id to string.")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_L2B_Rayl_hlos_prof
    !  #]
  !---------------------------------------------
  subroutine GetStatisticsL2BMie(L2B,&
       Num_Valid_Clear_Mie_Profiles, Num_Valid_Cloud_Mie_Profiles, &
       Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Cloud_Mie_Profiles, &
       Num_Profiles_Surface_Mie, Num_Valid_Clear_Winds_L2B_Mie, &
       Num_Valid_Cloud_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Mie, &
       Num_Invalid_Cloud_Winds_L2B_Mie, error_flag)
    !  #[ 
    ! *** gather some statistics from the Mie channel results
    TYPE(L2BC_BRC_DataType) :: L2B ! input
    integer, intent(out) :: Num_Valid_Clear_Mie_Profiles    ! output
    integer, intent(out) :: Num_Valid_Cloud_Mie_Profiles    ! output
    integer, intent(out) :: Num_Invalid_Clear_Mie_Profiles  ! output
    integer, intent(out) :: Num_Invalid_Cloud_Mie_Profiles  ! output
    integer, intent(out) :: Num_Profiles_Surface_Mie        ! output
    integer, intent(out) :: Num_Valid_Clear_Winds_L2B_Mie   ! output
    integer, intent(out) :: Num_Valid_Cloud_Winds_L2B_Mie   ! output
    integer, intent(out) :: Num_Invalid_Clear_Winds_L2B_Mie ! output
    integer, intent(out) :: Num_Invalid_Cloud_Winds_L2B_Mie ! output
    integer, intent(out) :: error_flag  ! output

    ! local variables
    integer :: idsr, Obs_Type, s, r
    integer(IntAul) :: wind_id
    logical :: valid, surface_reached
    logical :: valid_clear_windresult_present
    logical :: valid_cloud_windresult_present

    ! init 
    error_flag = no_error
    
    Num_Valid_Clear_Mie_Profiles    = 0
    Num_Valid_Cloud_Mie_Profiles    = 0
    Num_Invalid_Clear_Mie_Profiles  = 0
    Num_Invalid_Cloud_Mie_Profiles  = 0
    Num_Profiles_Surface_Mie        = 0

    Num_Valid_Clear_Winds_L2B_Mie   = 0
    Num_Valid_Cloud_Winds_L2B_Mie   = 0
    Num_Invalid_Clear_Winds_L2B_Mie = 0
    Num_Invalid_Cloud_Winds_L2B_Mie = 0


    ! loop over the Mie profiles
    s = size(L2B%Mie_Wind_Profile_MDS)
    ProfileLoop: DO idsr=1,s
       !  #[
       valid_cloud_windresult_present = .false.
       valid_clear_windresult_present = .false.
       surface_reached = .false.
       Obs_Type = L2B%Mie_Wind_Profile_MDS(idsr)%L2B_Wind_Profile%Obs_Type
       BinLoop: DO r=1,N_Range_Gates
          wind_id = L2B%Mie_Wind_Profile_MDS(idsr)%&
                        L2B_Wind_Profile%wind_result_id_number(r)
          if (wind_id .gt. 0) then
             valid = L2B%Mie_Wind_MDS(wind_id)%WindResult%Validity_Flag
             if (valid) then
                select case(Obs_Type)
                case(Obs_Type_undefined)
                   continue ! no result present
                   ! this case us used by the testcode in L2BC_file_handling
                case(Obs_Type_clear_returns)
                   valid_clear_windresult_present = .true.
                case(Obs_Type_cloudy_returns)
                   valid_cloud_windresult_present = .true.
                case default
                   call logmsg(log_error,'Error in GetStatisticsL2BMie: '//&
                        'unknown code for ObsType')
                   error_flag = error_programming
                   return
                end select
             end if
             
             ! the L1B data needed to decide whether we have reached the
             ! surface or not is not yet available.
             ! TODO: implement copying this information to workingdata
             ! and then to one of the L2B flags
             
             ! NOTE: this code is broken now and needs to be rewritten:
             !GroundDetLoop: DO m=1,N_Meas
             !  #[
             !IF (Map%Row(m)%Bin(r)%Which_L2B_Wind .eq. o) then
                ! ok, this L1B bin was used, so see if it had
                ! ground in it
                !Bin_QC = L2B%Meas_PCD_ADS(idsr)%L1B_Input_Screening%&
                !             Mie_Meas(m)%Bin_Screening(r)%Bin_QC
                   
                ! WARNING: this will not always work as expected
                ! We fill Bin_QC with the first problem encountered,
                ! so when scat-ratio is bad for example, no information
                ! on ground detection is stored here.
                ! TODO: We should define one of the flags in Bin_QC_Flags
                ! to store the ground detection information:
                !L1B_Mie_Meas_Scr%Bin_Screening(r)%Bin_QC_Flags

! THIS IS NO LONGER TRUE:
! note that the working data is not suitable to store this information because
! is is only kept for the duration of the processing of one BRC, while at
! this point in the code we need the information for all processed BRC's

                !select case (Bin_QC)
                !case(L1B_Mie_Bin_Contains_Surface, &
                !     L1B_Mie_Contains_Surface_DEM, &
                !     L1B_Mie_Bin_Below_Surface,    &
                !     L1B_Mie_Below_Surface_DEM     )
                !   ground_present = .true.
                !   exit GroundDetLoop
                !end select
             !END IF
             !  #]
             !END DO GroundDetLoop

          end if
       END DO BinLoop

       ! remember the result
       if (valid_clear_windresult_present) then
          Num_Valid_Clear_Mie_Profiles = Num_Valid_Clear_Mie_Profiles + 1
       else
          Num_Invalid_Clear_Mie_Profiles = Num_Invalid_Clear_Mie_Profiles + 1
       end if
       
       if (valid_cloud_windresult_present) then
          Num_Valid_Cloud_Mie_Profiles = Num_Valid_Cloud_Mie_Profiles + 1
       else
          Num_Invalid_Cloud_Mie_Profiles = Num_Invalid_Cloud_Mie_Profiles + 1
       end if

       IF (surface_reached) THEN
          Num_Profiles_Surface_Mie = Num_Profiles_Surface_Mie + 1
       END IF

       !  #]
    END DO ProfileLoop

    ! loop over the Mie winds
    s = size(L2B%Mie_Wind_MDS)
    WindLoop: DO idsr=1,s
       !  #[
       Obs_Type = L2B%Mie_Wind_MDS(idsr)%WindResult%observation_type
       valid    = L2B%Mie_Wind_MDS(idsr)%WindResult%Validity_Flag

       select case (Obs_Type)
       case(Obs_Type_undefined)
          continue ! no result present
          ! this case us used by the testcode in L2BC_file_handling
       case(Obs_Type_clear_returns)
          if (valid) then
             Num_Valid_Clear_Winds_L2B_Mie = &
                  Num_Valid_Clear_Winds_L2B_Mie + 1
          else
             Num_Invalid_Clear_Winds_L2B_Mie = &
                  Num_Invalid_Clear_Winds_L2B_Mie + 1
          end if
       case(Obs_Type_cloudy_returns)
          if (valid) then
             Num_Valid_Cloud_Winds_L2B_Mie = &
                  Num_Valid_Cloud_Winds_L2B_Mie + 1
          else
             Num_Invalid_Cloud_Winds_L2B_Mie = &
                  Num_Invalid_Cloud_Winds_L2B_Mie + 1
          end if
       case default
          call logmsg(log_error,'Error in GetStatisticsL2BMie: '//&
                     'unknown code for ObsType')
          error_flag = error_programming
          return
       end select
       !  #]
    END DO WindLoop

  end subroutine GetStatisticsL2BMie
    !  #]
  subroutine GetStatisticsL2BRayleigh(L2B,&
       Num_Valid_Clear_Rayleigh_Prof, Num_Valid_Cloud_Rayleigh_Prof, &
       Num_Invalid_Clear_Rayleigh_Prof, Num_Invalid_Cloud_Rayleigh_Prof, &
       Num_Profiles_Surface_Ray, Num_Valid_Clear_Winds_L2B_Ray, &
       Num_Valid_Cloud_Winds_L2B_Ray, Num_Invalid_Clear_Winds_L2B_Ray, &
       Num_Invalid_Cloud_Winds_L2B_Ray, error_flag)
    !  #[ 
    ! *** gather some statistics from the Rayleigh channel results
    TYPE(L2BC_BRC_DataType) :: L2B ! input
    integer, intent(out) :: Num_Valid_Clear_Rayleigh_Prof   ! output
    integer, intent(out) :: Num_Valid_Cloud_Rayleigh_Prof   ! output
    integer, intent(out) :: Num_Invalid_Clear_Rayleigh_Prof ! output
    integer, intent(out) :: Num_Invalid_Cloud_Rayleigh_Prof ! output
    integer, intent(out) :: Num_Profiles_Surface_Ray        ! output
    integer, intent(out) :: Num_Valid_Clear_Winds_L2B_Ray   ! output
    integer, intent(out) :: Num_Valid_Cloud_Winds_L2B_Ray   ! output
    integer, intent(out) :: Num_Invalid_Clear_Winds_L2B_Ray ! output
    integer, intent(out) :: Num_Invalid_Cloud_Winds_L2B_Ray ! output
    integer, intent(out) :: error_flag  ! output

    ! local variables
    integer :: idsr, Obs_Type, s, r
    integer(IntAul) :: wind_id
    logical :: valid, surface_reached
    logical :: valid_clear_windresult_present
    logical :: valid_cloud_windresult_present

    ! init 
    error_flag = no_error
    
    Num_Valid_Clear_Rayleigh_Prof   = 0
    Num_Valid_Cloud_Rayleigh_Prof   = 0
    Num_Invalid_Clear_Rayleigh_Prof = 0
    Num_Invalid_Cloud_Rayleigh_Prof = 0
    Num_Profiles_Surface_Ray        = 0

    Num_Valid_Clear_Winds_L2B_Ray   = 0
    Num_Valid_Cloud_Winds_L2B_Ray   = 0
    Num_Invalid_Clear_Winds_L2B_Ray = 0
    Num_Invalid_Cloud_Winds_L2B_Ray = 0


    ! loop over the Rayleigh profiles
    s = size(L2B%Rayleigh_Wind_Profile_MDS)
    ProfileLoop: DO idsr=1,s
       !  #[
       valid_cloud_windresult_present = .false.
       valid_clear_windresult_present = .false.
       surface_reached = .false.
       Obs_Type = L2B%Rayleigh_Wind_Profile_MDS(idsr)%L2B_Wind_Profile%Obs_Type
       BinLoop: DO r=1,N_Range_Gates
          wind_id = L2B%Rayleigh_Wind_Profile_MDS(idsr)%&
                        L2B_Wind_Profile%wind_result_id_number(r)
          if (wind_id .gt. 0) then
             valid = L2B%Rayleigh_Wind_MDS(wind_id)%WindResult%Validity_Flag
             if (valid) then
                select case(Obs_Type)
                case(Obs_Type_undefined)
                   continue ! no result present
                   ! this case us used by the testcode in L2BC_file_handling
                case(Obs_Type_clear_returns)
                   valid_clear_windresult_present = .true.
                case(Obs_Type_cloudy_returns)
                   valid_cloud_windresult_present = .true.
                case default
                   call logmsg(log_error,&
                        'Error in GetStatisticsL2BRayleigh: '//&
                        'unknown code for ObsType')
                   error_flag = error_programming
                   return
                end select
             end if
             
             ! the L1B data needed to decide whether we have reached the
             ! surface or not is not yet available.
             ! TODO: implement copying this information to workingdata
             ! and then to one of the L2B flags
             
             ! NOTE: this code is broken now and needs to be rewritten:
             !GroundDetLoop: DO m=1,N_Meas
             !  #[
             
             !IF (Map%Row(m)%Bin(r)%Which_L2B_Wind .eq. o) then
                ! ok, this L1B bin was used, so see if it had
                ! ground in it
                !Bin_QC = L2B%Meas_PCD_ADS(idsr)%L1B_Input_Screening%&
                !             Rayleigh_Meas(m)%Bin_Screening(r)%Bin_QC
                   
                ! WARNING: this will not always work as expected
                ! We fill Bin_QC with the first problem encountered,
                ! so when scat-ratio is bad for example, no information
                ! on ground detection is stored here.
                ! TODO: We should define one of the flags in Bin_QC_Flags
                ! to store the ground detection information:
                !L1B_Rayleigh_Meas_Scr%Bin_Screening(r)%Bin_QC_Flags

! THIS IS NO LONGER TRUE:
! note that the working data is not suitable to store this information because
! is is only kept for the duration of the processing of one BRC, while at
! this point in the code we need the information for all processed BRC's

                !select case (Bin_QC)
                !case(L1B_Rayleigh_Bin_Contains_Surface, &
                !     L1B_Rayleigh_Contains_Surface_DEM, &
                !     L1B_Rayleigh_Bin_Below_Surface,    &
                !     L1B_Rayleigh_Below_Surface_DEM     )
                !   ground_present = .true.
                !   exit GroundDetLoop
                !end select
             !END IF

             !  #]
             !END DO GroundDetLoop

          end if
       END DO BinLoop

       ! remember the result
       if (valid_clear_windresult_present) then
          Num_Valid_Clear_Rayleigh_Prof = Num_Valid_Clear_Rayleigh_Prof + 1
       else
          Num_Invalid_Clear_Rayleigh_Prof = Num_Invalid_Clear_Rayleigh_Prof + 1
       end if
       
       if (valid_cloud_windresult_present) then
          Num_Valid_Cloud_Rayleigh_Prof = Num_Valid_Cloud_Rayleigh_Prof + 1
       else
          Num_Invalid_Cloud_Rayleigh_Prof = Num_Invalid_Cloud_Rayleigh_Prof + 1
       end if

       IF (surface_reached) THEN
          Num_Profiles_Surface_Ray = Num_Profiles_Surface_Ray + 1
       END IF

       !  #]
    END DO ProfileLoop

    ! loop over the Rayleigh winds
    s = size(L2B%Rayleigh_Wind_MDS)
    WindLoop: DO idsr=1,s
       !  #[
       Obs_Type = L2B%Rayleigh_Wind_MDS(idsr)%WindResult%observation_type
       valid    = L2B%Rayleigh_Wind_MDS(idsr)%WindResult%Validity_Flag

       select case (Obs_Type)
       case(Obs_Type_undefined)
          continue ! no result present
          ! this case us used by the testcode in L2BC_file_handling
       case(Obs_Type_clear_returns)
          if (valid) then
             Num_Valid_Clear_Winds_L2B_Ray = &
                  Num_Valid_Clear_Winds_L2B_Ray + 1
          else
             Num_Invalid_Clear_Winds_L2B_Ray = &
                  Num_Invalid_Clear_Winds_L2B_Ray + 1
          end if
       case(Obs_Type_cloudy_returns)
          if (valid) then
             Num_Valid_Cloud_Winds_L2B_Ray = &
                  Num_Valid_Cloud_Winds_L2B_Ray + 1
          else
             Num_Invalid_Cloud_Winds_L2B_Ray = &
                  Num_Invalid_Cloud_Winds_L2B_Ray + 1
          end if
       case default
          call logmsg(log_error,'Error in GetStatisticsL2BRay: '//&
                     'unknown code for ObsType')
          error_flag = error_programming
          return
       end select
       !  #]
    END DO WindLoop

  end subroutine GetStatisticsL2BRayleigh
    !  #]
  subroutine GetStatisticsL2CMie(L2C,&
       Num_Valid_Clear_Winds_L2C_Mie, Num_Valid_Cloud_Winds_L2C_Mie, &
       Num_Invalid_Clear_Winds_L2C_Mie, Num_Invalid_Cloud_Winds_L2C_Mie, &
       error_flag)
    !  #[ 
    ! *** gather some statistics from the Mie channel results
    TYPE(L2BC_BRC_DataType) :: L2C ! input
    integer, intent(out) :: Num_Valid_Clear_Winds_L2C_Mie   ! output
    integer, intent(out) :: Num_Valid_Cloud_Winds_L2C_Mie   ! output
    integer, intent(out) :: Num_Invalid_Clear_Winds_L2C_Mie ! output
    integer, intent(out) :: Num_Invalid_Cloud_Winds_L2C_Mie ! output
    integer, intent(out) :: error_flag  ! output

    ! local variables
    integer :: idsr, Obs_Type, s
    logical :: valid

    ! init 
    error_flag = no_error
    
    Num_Valid_Clear_Winds_L2C_Mie   = 0
    Num_Valid_Cloud_Winds_L2C_Mie   = 0
    Num_Invalid_Clear_Winds_L2C_Mie = 0
    Num_Invalid_Cloud_Winds_L2C_Mie = 0

    ! loop over the Mie winds
    s = size( L2C%Mie_VecWind_MDS)
    WindLoop: DO idsr=1,s
       !  #[
       ! TODO: this MieVec_Profile structure should be removed. 
       !       It seems obsolete by now.
       Obs_Type = L2C%Mie_Wind_MDS(idsr)%WindResult%observation_type
       valid = L2C%Mie_VecWind_MDS(idsr)%Height_Bin_VecWind%Validity_Flag

       select case (Obs_Type)
       case(Obs_Type_undefined)
          continue ! no result present
          ! this case us used by the testcode in L2BC_file_handling
       case(Obs_Type_clear_returns)
          if (valid) then
             Num_Valid_Clear_Winds_L2C_Mie = &
                  Num_Valid_Clear_Winds_L2C_Mie + 1
          else
             Num_Invalid_Clear_Winds_L2C_Mie = &
                  Num_Invalid_Clear_Winds_L2C_Mie + 1
          end if
       case(Obs_Type_cloudy_returns)
          if (valid) then
             Num_Valid_Cloud_Winds_L2C_Mie = &
                  Num_Valid_Cloud_Winds_L2C_Mie + 1
          else
             Num_Invalid_Cloud_Winds_L2C_Mie = &
                  Num_Invalid_Cloud_Winds_L2C_Mie + 1
          end if
       case default
          call logmsg(log_error,'Error in GetStatisticsL2CMie: '//&
                     'unknown code for ObsType')
          error_flag = error_programming
          return
       end select
       !  #]
    END DO WindLoop

  end subroutine GetStatisticsL2CMie
    !  #]
  subroutine GetStatisticsL2CRayleigh(L2C,&
       Num_Valid_Clear_Winds_L2C_Ray, Num_Valid_Cloud_Winds_L2C_Ray, &
       Num_Invalid_Clear_Winds_L2C_Ray, Num_Invalid_Cloud_Winds_L2C_Ray, &
       error_flag)
    !  #[ 
    ! *** gather some statistics from the Rayleigh channel results
    TYPE(L2BC_BRC_DataType) :: L2C ! input
    integer, intent(out) :: Num_Valid_Clear_Winds_L2C_Ray   ! output
    integer, intent(out) :: Num_Valid_Cloud_Winds_L2C_Ray   ! output
    integer, intent(out) :: Num_Invalid_Clear_Winds_L2C_Ray ! output
    integer, intent(out) :: Num_Invalid_Cloud_Winds_L2C_Ray ! output
    integer, intent(out) :: error_flag  ! output

    ! local variables
    integer :: idsr, Obs_Type, s
    logical :: valid

    ! init 
    error_flag = no_error
    
    Num_Valid_Clear_Winds_L2C_Ray   = 0
    Num_Valid_Cloud_Winds_L2C_Ray   = 0
    Num_Invalid_Clear_Winds_L2C_Ray = 0
    Num_Invalid_Cloud_Winds_L2C_Ray = 0

    ! loop over the Ray winds
    s = size( L2C%Rayleigh_VecWind_MDS)
    WindLoop: DO idsr=1,s
       !  #[
       ! TODO: this RayleighVec_Profile structure should be removed. 
       !       It seems obsolete by now.
       Obs_Type = L2C%Rayleigh_Wind_MDS(idsr)%WindResult%observation_type
       valid = L2C%Rayleigh_VecWind_MDS(idsr)%Height_Bin_VecWind%Validity_Flag

       select case (Obs_Type)
       case(Obs_Type_undefined)
          continue ! no result present
          ! this case us used by the testcode in L2BC_file_handling
       case(Obs_Type_clear_returns)
          if (valid) then
             Num_Valid_Clear_Winds_L2C_Ray = &
                  Num_Valid_Clear_Winds_L2C_Ray + 1
          else
             Num_Invalid_Clear_Winds_L2C_Ray = &
                  Num_Invalid_Clear_Winds_L2C_Ray + 1
          end if
       case(Obs_Type_cloudy_returns)
          if (valid) then
             Num_Valid_Cloud_Winds_L2C_Ray = &
                  Num_Valid_Cloud_Winds_L2C_Ray + 1
          else
             Num_Invalid_Cloud_Winds_L2C_Ray = &
                  Num_Invalid_Cloud_Winds_L2C_Ray + 1
          end if
       case default
          call logmsg(log_error,'Error in GetStatisticsL2CRayleigh: '//&
                     'unknown code for ObsType')
          error_flag = error_programming
          return
       end select
       !  #]
    END DO WindLoop
    
  end subroutine GetStatisticsL2CRayleigh
    !  #]
  subroutine Fill_L2BC_FH(L2BC_Headers, File_Description, File_Version, &
                          System, Creator, Creator_Version, &
                          Notes, File_Class, &
                          DateTimeStart, DateTimeStop, &
                          error_flag, L2C_flag)
  !  #[
    TYPE(L2BC_HDR_DataType),      intent(inout) :: L2BC_Headers ! updated
    character(len=maxlen_file_description), &
         intent(in) :: File_Description ! maxlen=32
    character(len=maxlen_file_version), &
         intent(in) :: File_Version ! maxlen=4
    character(len=maxlen_system), intent(in)          :: System    ! maxlen=19
    character(len=maxlen_creator), intent(in)         :: Creator   ! maxlen=40
    character(len=maxlen_creator_version), intent(in) :: Creator_Version ! =12
    character(len=maxlen_notes), intent(in)           :: Notes     ! maxlen=32
    character(len=maxlen_file_class), intent(in)      :: File_Class ! maxlen=4
    TYPE(DateTimeType), intent(in)  :: DateTimeStart ! struct(YYYY,MM,DD)
    TYPE(DateTimeType), intent(in)  :: DateTimeStop  ! struct(YYYY,MM,DD)
    integer,            intent(out) :: error_flag    ! output
    logical,  optional, intent(in)  :: L2C_flag

    ! this routine allocates and fills fixed header
    ! for the first L2BC_Headers datastructure
    
    ! local variables
    logical            :: L2C_flag_local
    integer            :: int_File_Version

    ! used to fill the FH
    character(len=256) :: file_type

    error_flag = no_error
    
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    IF (L2C_flag_local) THEN
       file_type        = file_type_L2C_N ! N=Nominal
    ELSE
       file_type        = file_type_L2B_N ! N=Nominal
    END IF

    ! convert this string to an integer, since the fill routine
    ! needs an integer as input 
    read(File_Version,"(i4)",err=999) int_File_Version

    call  Fill_FH_items(L2BC_Headers%FH, &
              file_description    = File_Description, &
              notes               = Notes, &
              file_class          = File_Class, &
              file_type           = file_type, &
              ValidityPeriodStart = DateTimeStart, &
              ValidityPeriodStop  = DateTimeStop, &
              file_version        = int_File_Version, &
              system              = System, &
              creator             = Creator, &
              creator_version     = Creator_Version, &
              StartStopConvention = .true., &
              error_flag          = error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,'Fill_L2BC_Headers: Filled FH')

    return

999 call logmsg(log_error,"Error in Fill_L2BC_FH: "//&
                "Could not convert File_Version string to an integer")
    error_flag = error_programming
    return

  end subroutine Fill_L2BC_FH
  !  #]
  subroutine Fill_Remaining_L2BC_MPH_Items(MPH, FH, System, &
                                           Ref_Doc, Software_Ver, &
                                           Baseline, &
                                           DateTimeStart, DateTimeStop, &
                                           error_flag, L2C_flag)
  !  #[

    TYPE(MPH_type),     pointer    :: MPH ! struct to be filled
    TYPE(FH_type),      intent(in) :: FH  ! input
    character(len=*),   intent(in) :: System     ! maxlen=19
    character(len=*),   intent(in) :: Ref_Doc ! maxlen=23
    character(len=*),   intent(in) :: Software_Ver ! maxlen=14
    character(len=*),   intent(in) :: Baseline ! maxlen=4
    TYPE(DateTimeType), intent(in) :: DateTimeStart ! struct(YYYY,MM,DD)
    TYPE(DateTimeType), intent(in) :: DateTimeStop  ! struct(YYYY,MM,DD)
    integer,            intent(out) :: error_flag 
    logical,  optional, intent(in) :: L2C_flag

    ! this routine fills the MPH items that have not yet been copied
    ! from the L1B MPH (by subroutine Fill_L2B_MPH_From_L1B_MPH)
    ! for the first L2BC datastructure in the array of L2BC datastructures
    
    ! local variables
    logical            :: L2C_flag_local
    
    ! used to fill the MPH
    character(len=maxlen_Product)      :: product
    character(len=maxlen_Proc_Stage)   :: proc_stage
    character(len=maxlen_Proc_Center)  :: proc_center
    character(len=maxlen_Software_Ver) :: software_version_auxpar
    logical            :: product_err
    integer(IntAd)     :: tot_size
    integer(IntAl)     :: sph_size
    integer(IntAl)     :: num_DSD
    integer(IntAl)     :: num_data_sets
    
    error_flag = no_error
    
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag
   
    product          = FH%File_Name
    proc_stage       = "T"     ! to be moved into L2B_Proc_Settings.F90
    ! proc_stage might be: N (near-real-time), R (reprocessing) or T (test)

    !Acquisition_Station is filled by copying the L1B value
    ! Spare 1

    ! use the JobOrder.Processing_Station field as required by SPR 28
    proc_center             = System(1:maxlen_Proc_Center)
    ! Proc_Time ! is filled using computer clock
    software_version_auxpar = Software_Ver

    ! Spare 2 is replaced by baseline which is an input for this routine
    
    ! Sensing_Start/Stop are copied from the L1B values
    ! but we need to redefine this in case only a selection
    ! of the L1B BRC's is processed.
    
    ! Spare 3

    ! all items between spare 3 and 6 are copied over from L1B

    ! Spare 6

    product_err   = .false. ! assume no errors are reported
! TODO: investigate what type of errors could be reported here
    tot_size      = 0_IntAd ! to be filled later
    sph_size      = 0_IntAl ! to be filled later
    
    ! Pre-set the number of DSDs and attached datasets
    IF (L2C_flag_local) THEN
       num_DSD       = int(Num_DSD_L2C,IntAl)
       ! Dsd_Size is a constant for EE files
       num_data_sets = int(Num_DS_L2C, IntAl)
    ELSE
       num_DSD       = int(Num_DSD_L2B,IntAl)
       ! Dsd_Size is a constant for EE files
       num_data_sets = int(Num_DS_L2B, IntAl)
    ENDIF

    ! double check to make sure the software_version specified in the
    ! Software_Ver input parameter field is equal to
    ! the version defined in AeolusConstants
    if (trim(software_version_auxpar) .ne. trim(software_version_L2BP)) then
       call logmsg(log_warn,"WARNING in Fill_Remaining_L2BC_MPH_Items: "//&
            "the input the software_version in the parameter "//&
            "Software_Ver is "//&
            trim(software_version_auxpar)//" while the current software "//&
            "has version "//trim(software_version_L2BP)//". Ignoring the "//&
            "parameter value, and using "//trim(software_version_L2BP)//&
            " instead")
    end if

    call Fill_MPH_items(MPH, product, proc_stage, ref_doc, proc_center, &
                        software_version_L2BP, Baseline, product_err, &
                        tot_size, sph_size, num_DSD, num_data_sets, &
                        DateTimeStart, DateTimeStop, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,'Fill_L2BC_Headers: Filled MPH')

  end subroutine Fill_Remaining_L2BC_MPH_Items

  !  #]
  subroutine Fill_L2B_SPH(L2BC_Headers, NumMeasurements, &
       NumMieGroups, NumRayleighGroups, NumMieWindResults, &
       NumRayleighWindResults, NumMieProfiles, NumRayleighProfiles, &
       NumAMDprofiles, &
       lat_start, lat_stop, lon_start, lon_stop, &
       Sat_Track, &
       Num_Valid_Clear_Mie_Profiles, Num_Valid_Clear_Rayleigh_Prof, &
       Num_Valid_Cloud_Mie_Profiles, Num_Valid_Cloud_Rayleigh_Prof, &
       Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Clear_Rayleigh_Prof, &
       Num_Invalid_Cloud_Mie_Profiles, Num_Invalid_Cloud_Rayleigh_Prof, &
       Num_Profiles_Surface_Mie, Num_Profiles_Surface_Ray, &
       Num_Valid_Clear_Winds_L2B_Mie, Num_Valid_Clear_Winds_L2B_Ray, &
       Num_Valid_Cloud_Winds_L2B_Mie, Num_Valid_Cloud_Winds_L2B_Ray, &
       Num_Invalid_Clear_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Ray, &
       Num_Invalid_Cloud_Winds_L2B_Mie, Num_Invalid_Cloud_Winds_L2B_Ray, &
       error_flag)
  !  #[
    TYPE(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers  ! input/output
    integer,         intent(in)  :: NumMeasurements        ! input
    integer,         intent(in)  :: NumMieGroups           ! input
    integer,         intent(in)  :: NumRayleighGroups      ! input
    integer(IntAul), intent(in)  :: NumMieWindResults      ! input
    integer(IntAul), intent(in)  :: NumRayleighWindResults ! input
    integer(IntAul), intent(in)  :: NumMieProfiles         ! input
    integer(IntAul), intent(in)  :: NumRayleighProfiles    ! input
    integer,         intent(in)  :: NumAMDprofiles         ! input
    integer(IntAl),  intent(in)  :: lat_start, lat_stop ! input
    integer(IntAl),  intent(in)  :: lon_start, lon_stop ! input
    real(r8_),       intent(in)  :: Sat_Track           ! input
    
    integer,  intent(in)  :: Num_Valid_Clear_Mie_Profiles     ! input
    integer,  intent(in)  :: Num_Valid_Clear_Rayleigh_Prof    ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Mie_Profiles     ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Rayleigh_Prof    ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Mie_Profiles   ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Rayleigh_Prof  ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Mie_Profiles   ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Rayleigh_Prof  ! input

    integer,  intent(in)  :: Num_Profiles_Surface_Mie         ! input
    integer,  intent(in)  :: Num_Profiles_Surface_Ray         ! input

    integer,  intent(in)  :: Num_Valid_Clear_Winds_L2B_Mie    ! input
    integer,  intent(in)  :: Num_Valid_Clear_Winds_L2B_Ray    ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Winds_L2B_Mie    ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Winds_L2B_Ray    ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Winds_L2B_Mie  ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Winds_L2B_Ray  ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Winds_L2B_Mie  ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Winds_L2B_Ray  ! input

    integer,  intent(out) :: error_flag                       ! output

    ! this routine allocates and fills the SPH

    ! todo: rewrite when the code has been adapted to the new CM situation:

    ! The routine loops along this L2BC array to gather some statistical
    ! information to store in the SPH. It also copies some data from one
    ! dataset to some others (i.e. the N_Obs_*_Actual field)
    
    ! note that we should take the possibility into account
    ! that not a single BRC was processed, in which case we
    ! still need to produce a L2BC product with valid headers.
    ! Therefore we need to do associated tests on every dataset
    ! before we can use it.

    ! used to fill the SPH
    character(len=256) :: SPH_Descriptor
    
    ! init
    error_flag = no_error
    SPH_Descriptor = "AEOLUS_L2B_SPECIFIC_HEADER"

    call do_range_check(NumMeasurements, 'NumMeasurements', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(NumMieGroups, 'NumMieGroups', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(NumRayleighGroups, 'NumRayleighGroups', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(int(NumMieWindResults), 'NumMieWindResults', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(int(NumRayleighWindResults), 'NumRayleighWindResults', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(int(NumMieProfiles), 'NumMieProfiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(int(NumRayleighProfiles), 'NumRayleighProfiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(NumAMDprofiles, 'NumAMDprofiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

! lat_start, lon_start: not checked, input must already be IntAl
! lat_stop, lon_stop: not checked, input must already be IntAl
! Sat_Track; not checked, is FAdoxy

    call do_range_check(Num_Valid_Clear_Mie_Profiles, &
                        'Num_Valid_Clear_Mie_Profiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Clear_Rayleigh_Prof, &
                        'Num_Valid_Clear_Rayleigh_Prof', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Cloud_Mie_Profiles, &
                        'Num_Valid_Cloud_Mie_Profiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Cloud_Rayleigh_Prof, &
                        'Num_Valid_Cloud_Rayleigh_Prof', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Clear_Mie_Profiles, &
                        'Num_Invalid_Clear_Mie_Profiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Clear_Rayleigh_Prof, &
                        'Num_Invalid_Clear_Rayleigh_Prof', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Cloud_Mie_Profiles, &
                        'Num_Invalid_Cloud_Mie_Profiles', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Cloud_Rayleigh_Prof, &
                        'Num_Invalid_Cloud_Rayleigh_Prof', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Profiles_Surface_Mie, &
                        'Num_Profiles_Surface_Mie', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Profiles_Surface_Ray, &
                        'Num_Profiles_Surface_Ray', &
                        'IntAus', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Clear_Winds_L2B_Mie, &
                        'Num_Valid_Clear_Winds_L2B_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Clear_Winds_L2B_Ray, &
                        'Num_Valid_Clear_Winds_L2B_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Cloud_Winds_L2B_Mie, &
                        'Num_Valid_Cloud_Winds_L2B_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Valid_Cloud_Winds_L2B_Ray, &
                        'Num_Valid_Cloud_Winds_L2B_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Clear_Winds_L2B_Mie, &
                        'Num_Invalid_Clear_Winds_L2B_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Clear_Winds_L2B_Ray, &
                        'Num_Invalid_Clear_Winds_L2B_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Cloud_Winds_L2B_Mie, &
                        'Num_Invalid_Cloud_Winds_L2B_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call do_range_check(Num_Invalid_Cloud_Winds_L2B_Ray, &
                        'Num_Invalid_Cloud_Winds_L2B_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    call Fill_L2B_SPH_items(L2BC_Headers%SPH, SPH_Descriptor, &
         int(NumMeasurements,IntAul), &
         int(NumMieGroups,IntAus), int(NumRayleighGroups,IntAus), &
         NumMieWindResults, NumRayleighWindResults, &
         int(NumMieProfiles,IntAus), int(NumRayleighProfiles,IntAus), &
         int(NumAMDprofiles,IntAus), &
         lat_start, lon_start, lat_stop, lon_stop, Sat_Track, &
         int(Num_Valid_Clear_Mie_Profiles,IntAus),  &
         int(Num_Valid_Clear_Rayleigh_Prof,IntAus), &
         int(Num_Valid_Cloud_Mie_Profiles,IntAus),  &
         int(Num_Valid_Cloud_Rayleigh_Prof,IntAus), &
         int(Num_Invalid_Clear_Mie_Profiles,IntAus),  &
         int(Num_Invalid_Clear_Rayleigh_Prof,IntAus), &
         int(Num_Invalid_Cloud_Mie_Profiles,IntAus),  &
         int(Num_Invalid_Cloud_Rayleigh_Prof,IntAus), &
         int(Num_Profiles_Surface_Mie,IntAus), &
         int(Num_Profiles_Surface_Ray,IntAus), &
         int(Num_Valid_Clear_Winds_L2B_Mie,IntAul), &
         int(Num_Valid_Clear_Winds_L2B_Ray,IntAul), &
         int(Num_Valid_Cloud_Winds_L2B_Mie,IntAul), &
         int(Num_Valid_Cloud_Winds_L2B_Ray,IntAul), &
         int(Num_Invalid_Clear_Winds_L2B_Mie,IntAul), &
         int(Num_Invalid_Clear_Winds_L2B_Ray,IntAul), &
         int(Num_Invalid_Cloud_Winds_L2B_Mie,IntAul), &
         int(Num_Invalid_Cloud_Winds_L2B_Ray,IntAul), &
         error_flag)

    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,"Fill_L2B_Headers: Filled L2B items in L2BC_SPH")
    return

999 call logmsg(log_error,'ERROR in Fill_L2B_SPH: '//&
         'this data can not be stored in the current L2B file format!')
    return
    
  end subroutine Fill_L2B_SPH
    !  #]
  subroutine Fill_L2C_SPH(L2BC_Headers, &
       Num_Valid_Clear_Winds_L2C_Mie, Num_Valid_Clear_Winds_L2C_Ray, &
       Num_Valid_Cloud_Winds_L2C_Mie, Num_Valid_Cloud_Winds_L2C_Ray, &
       Num_Invalid_Clear_Winds_L2C_Mie, Num_Invalid_Clear_Winds_L2C_Ray, &
       Num_Invalid_Cloud_Winds_L2C_Mie, Num_Invalid_Cloud_Winds_L2C_Ray, &
       error_flag)
    !  #[
    TYPE(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers   ! input/output
    integer,  intent(in)  :: Num_Valid_Clear_Winds_L2C_Mie   ! input
    integer,  intent(in)  :: Num_Valid_Clear_Winds_L2C_Ray   ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Winds_L2C_Mie   ! input
    integer,  intent(in)  :: Num_Valid_Cloud_Winds_L2C_Ray   ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Winds_L2C_Mie ! input
    integer,  intent(in)  :: Num_Invalid_Clear_Winds_L2C_Ray ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Winds_L2C_Mie ! input
    integer,  intent(in)  :: Num_Invalid_Cloud_Winds_L2C_Ray ! input
    integer,  intent(out) :: error_flag                      ! output

    ! this routine allocates and fills the L2C items in the L2BC_SPH

    ! used to fill the SPH
    character(len=256) :: SPH_Descriptor
    
    ! init
    error_flag = no_error

    SPH_Descriptor = "AEOLUS_L2C_SPECIFIC_HEADER"

    call do_range_check(Num_Valid_Clear_Winds_L2C_Mie, &
                        'Num_Valid_Clear_Winds_L2C_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Valid_Clear_Winds_L2C_Ray, &
                        'Num_Valid_Clear_Winds_L2C_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Valid_Cloud_Winds_L2C_Mie, &
                        'Num_Valid_Cloud_Winds_L2C_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Valid_Cloud_Winds_L2C_Ray, &
                        'Num_Valid_Cloud_Winds_L2C_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Invalid_Clear_Winds_L2C_Mie, &
                        'Num_Invalid_Clear_Winds_L2C_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Invalid_Clear_Winds_L2C_Ray, &
                        'Num_Invalid_Clear_Winds_L2C_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Invalid_Cloud_Winds_L2C_Mie, &
                        'Num_Invalid_Cloud_Winds_L2C_Mie', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit
    
    call do_range_check(Num_Invalid_Cloud_Winds_L2C_Ray, &
                        'Num_Invalid_Cloud_Winds_L2C_Ray', &
                        'IntAul', error_flag)
    if (error_flag .ne. no_error) goto 999 ! report the error and exit

    ! there is just one call now for this fill function,
    ! so all optional inputs should be converted back now into
    ! normal input parameters.
    call Fill_L2C_SPH_items(L2BC_Headers%SPH, SPH_Descriptor, &
         int(Num_Valid_Clear_Winds_L2C_Mie,IntAul), &
         int(Num_Valid_Clear_Winds_L2C_Ray,IntAul), &
         int(Num_Valid_Cloud_Winds_L2C_Mie,IntAul), &
         int(Num_Valid_Cloud_Winds_L2C_Ray,IntAul), &
         int(Num_Invalid_Clear_Winds_L2C_Mie,IntAul), &
         int(Num_Invalid_Clear_Winds_L2C_Ray,IntAul), &
         int(Num_Invalid_Cloud_Winds_L2C_Mie,IntAul), &
         int(Num_Invalid_Cloud_Winds_L2C_Ray,IntAul), &
         error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,"Fill_L2B_Headers: Filled L2C items in L2BC_SPH")
    return

999 call logmsg(log_error,'ERROR in Fill_L2C_SPH: '//&
         'this data can not be stored in the current L2C file format!')
    return
    
  end subroutine Fill_L2C_SPH
  !  #]
  !---------------------------------------------
end module L2BC_DataStructure
