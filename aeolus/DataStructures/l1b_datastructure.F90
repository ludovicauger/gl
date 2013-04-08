module L1B_DataStructure
  !  #[ Description
  !     a module to define the datastructure used by the L2B processor,
  !     for reading the L1B data.
  !     NOTE: after reading all data in this struct is to be regarded
  !           as read-only!!!
  !     and the routines needed for initialisation, allocation
  !     and deallocation of all data structs inside it.
  !     
  !     split from the L2B_DataStructur 30-05-2005, by: J. de Kloe, KNMI
  !     last change: 29-09-2005
  !
  ! Modifications:
  !  01-Sep-2005  D. Tan      Add Measurement ADS + Geoid_Model
  !  29-Sep-2005  J. de Kloe  MPH/SPH improvements
  !  11-Jan-2006  J. de Kloe  added initialisation of datetime
  !  12-May-2006  D. Tan      Null use of ParKind1 module
  !  20-Jul-2006  J. de Kloe  updated get_L1B_latlondatetime_range
  !  19-Sep-2006  P. Poli     add flag rho_ok in L1B_MieRangeGateType
  !  05-Oct-2006  J. de Kloe  disabled L1B_MieRangeGateType and
  !                           L1B_RayleighMeasurementType and
  !                           activated the working datastrcucture
  !                           to replace it.
  !  18-Oct-2006  J. de Kloe  moved the flag rho_ok to the working
  !                           data structure.
  !  20-Feb-2006  J. de Kloe  added LatLonRanges handling
  !  30-Jul-2007  J. de Kloe  added DateTimeRange handling
  !                           removed get_L1B_latlondatetime_range
  !  28-Aug-2007  D. Tan      Remove working elements
  !  03-Sep-2007  P. Poli     split Init_L1B_DataStructure and
  !                           Delete_L1B_DataStructure in two
  !                           parts: HDR and BRC 
  !                           Allocation of FH,MPH,SPH now done inside 
  !                           Init_L1B_HDR_DataStructure, to ensure symmetry 
  !                           with Delete_L1B_HDR_DataStructure. 
  !                           Changed routine DetermineLatLonDateTimeRanges.
  !  04-Sep-2007  P. Poli     split L1B_DataType in two parts:
  !                           L1B_HDR_DataType and L1B_BRC_DataType
  !  19-Oct-2007  P. Poli     removed FH,MPH,SPH from L1B_BRC_DataType
  !  03-Jan-2008  J. de Kloe  added nullify statements to make the code
  !                           more robust
  !  16-Jan-2008  J. de Kloe  phase out integer kind i_ 
  !  12-Aug-2008  Tan/Poli    Init with non-zero sizes (optional)
  !  18-Sep-2008  Tan         One more range gate in L1B Geoloc_ADS.
  !  25-Sep-2008  J. de Kloe  some small renames, to enable the L1B 
  !                           structure to be an exact copy of its file
  !  27-Oct-2008  J. de Kloe  adapted to the interface
  !                           of Init_L1B_BRC_DataStructure
  !  16-Apr-2009  J. de Kloe  fixed lat,lon,alt problem with 
  !                           L1B v1.11 and newer
  !  25-Jun-2010  J. de Kloe  added l1b_miecorepars dataset
  !  06-Apr-2011  J. de Kloe  added subroutine Fill_L1B_FH
  !  08-Apr-2011  J. de Kloe  corrected mistake in handling DS with just 1 DSR
  !  16-May-2011  J. de Kloe  add AbsOrbitNumber parameter to Fill_L1B_FH
  !                           subroutine
  !  07-Jul-2011  J. de Kloe  remove workarounds to read old L1B file versions
  !  29-Aug-2011  J. de Kloe  move latlon/datetime start/stop related code
  !                           from l1b_datastructure.F90 to BrcGrouping.F90
  !                           to prevent the DataStructures dir to become
  !                           dependent on the brc_group structure (which 
  !                           would make compilation impossible)
  !  03-Nov-2011  J. de Kloe  remove workarounds
  !  20-Jun_2012  J. de Kloe  make freq. step results more flexible
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, AsciiWrite_FH, Fill_FH_Items, &
                         maxlen_file_description, maxlen_file_version, &
                         maxlen_system, maxlen_notes, maxlen_file_class, &
                         maxlen_creator, maxlen_creator_version, &
                         file_type_L1B_N
  USE MainProductHeader, only: MPH_type, Init_MPH, AsciiWrite_MPH
  USE DataSetDescriptor, only: DSD_type, Init_DSD
  USE L1B_SPH, only: L1B_SPH_type, Init_L1B_SPH, Print_L1B_SPH,&
                     Delete_L1B_SPH, AsciiWrite_L1B_SPH
  USE L1B_Geoloc_ADS, only: L1B_Geoloc_ADS_type, Init_L1B_Geoloc_ADS, &
                            Delete_L1B_Geoloc_ADS, &
                            AsciiWrite_L1B_Geoloc_ADS
  USE L1B_PCD_ADS, only: L1B_PCD_ADS_type, Init_L1B_PCD_ADS, &
                         Delete_L1B_PCD_ADS, AsciiWrite_L1B_PCD_ADS
  USE L1B_GWD_ADS, only: L1B_GWD_ADS_type, Init_L1B_GWD_ADS, &
                         Delete_L1B_GWD_ADS, AsciiWrite_L1B_GWD_ADS
  USE L1B_Meas_ADS,only: L1B_Meas_ADS_type, Init_L1B_Meas_ADS, &
                         Delete_L1B_Meas_ADS, AsciiWrite_L1B_Meas_ADS
  USE L1B_MieCorePars_ADS, only: L1B_MieCorePars_ADS_type, &
                         Init_L1B_MieCorePars_ADS, &
                         AsciiWrite_L1B_MieCorePars_ADS
  USE L1B_Cal_ADS, only: L1B_Cal_ADS_type, Init_L1B_Cal_ADS, &
                         Delete_L1B_Cal_ADS, AsciiWrite_L1B_Cal_ADS
  USE L1B_US_MDS,  only: L1B_US_MDS_type, Init_L1B_US_MDS, &
                         Delete_L1B_US_MDS, AsciiWrite_L1B_US_MDS
  USE L1B_WV_MDS,  only: L1B_WV_MDS_type, Init_L1B_WV_MDS, &
                         Delete_L1B_WV_MDS, AsciiWrite_L1B_WV_MDS
  USE EE_CFI_Datatypes, only: DateTimeType,&
                         IntAl, missing_indicator_intal, &
                         IntAul
  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE numerics, only: r8_, i8_, missing_indicator_real, &
                                missing_indicator_integer
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_writing_file
  USE LunManager, only: fileunit_stdout

  !  #]
  !  #[ Parameter and data type definitions
  implicit none

  ! XML file
  !==>FH_items (XML) (fixed header) (see sec. 3.3.1)
  !==>VH (variable header) 
  !   +->MPH_items (XML) (main product header) (see sec. 3.3.2)
  !   +->SPH (specific product header)
  !      +->SPHD_items (XML) (SPH descriptor)
  !      +->DSD1_items (XML) (data set descriptor) (see sec. 3.3.3)
  !      +->DSD2_items (XML) (data set descriptor)
  !      +->etc...
  !==>DB (data block) (maybe xml for small block or binary for large)
  !   +->DS1 (data set) (3 types: measurement dataset: MDS,
  !      |               annotation dataset: ADS,or global ADS: GADS)
  !      +->DSR1 (XML) (data set record)
  !      +->DSR2 (XML) (data set record)
  !      +->etc...
  !   +->DS2 (XML) (data set)
  !   +->etc...
  !
  ! KVT/bin file
  !==>DBH (datablock header) (KVT/ASCII)
  !   +->MPH_items (KVT) (main product header) (see sec. 3.3.2)
  !   +->SPH (specific product header)
  !      +->SPHD_items (KVT) (SPH descriptor)
  !      +->DSD1_items (KVT) (data set descriptor) (see sec. 3.3.3)
  !      +->DSD2_items (KVT) (data set descriptor)
  !      +->etc... (12 DSD items in total)
  !==>DB (data block) (maybe xml for small block or binary for large)
  !   +->DS1 (data set) (3 types: measurement dataset: MDS,
  !      |               annotation dataset: ADS,or global ADS: GADS)
  !      +->DSR1 (BIN) (data set record)
  !      +->DSR2 (BIN)(data set record)
  !      +->etc...
  !   +->DS2 (data set)
  !   +->etc...
  !==>

  TYPE L1B_HDR_DataType
     !  #[
     ! the L1B headers
     TYPE(FH_type),      pointer :: FH
     TYPE(MPH_type),     pointer :: MPH
     TYPE(L1B_SPH_type), pointer :: SPH
  END TYPE L1B_HDR_DataType
     !  #]

  TYPE L1B_BRC_DataType
     !  #[
     ! the 8 attached datasets 
     TYPE(L1B_Geoloc_ADS_type),      pointer :: Geoloc_ADS
     TYPE(L1B_PCD_ADS_type),         pointer :: PCD_ADS
     TYPE(L1B_GWD_ADS_type),         pointer :: GWD_ADS
     TYPE(L1B_Meas_ADS_type),        pointer :: Meas_ADS
     ! MieCorePars_ADS is introduced in L1B v5.00
     TYPE(L1B_MieCorePars_ADS_type), pointer :: MieCorePars_ADS
     TYPE(L1B_Cal_ADS_type),         pointer :: Cal_ADS
     TYPE(L1B_US_MDS_type),          pointer :: US_MDS
     TYPE(L1B_WV_MDS_type),          pointer :: WV_MDS
     ! the 9 external datasets are only referenced to in the SPH
     ! and are not present in the L1B product file, so will not
     ! be read into memory. (they may not even exist locally when
     ! you try to read a given l1B file !)
     !TYPE(), pointer :: Aeolus_L1A_Product
     !TYPE(), pointer :: Aeolus_MRC
     !TYPE(), pointer :: Aeolus_RRC
     !TYPE(), pointer :: Aeolus_ZWC
     !TYPE(), pointer :: L1B_Proc_Params
     !TYPE(), pointer :: Sat_Characterisation
     !TYPE(), pointer :: Orbit_Scenario_File
     ! this reference DSD is introduced in L1B v1.06
     !TYPE(), pointer :: Digital_Elevation_Model
     !TYPE(), pointer :: Geoid_Model_File
  END TYPE L1B_BRC_DataType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !---------------------------------------------
  subroutine Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
    !  #[ allocate and init the header sturctures
    TYPE(L1B_HDR_DataType), intent(out) :: L1B_Headers ! output
    integer,                intent(out) :: error_flag  ! output

    ! local variables
    integer :: AllocStatus

    ! init
    error_flag = no_error

    !------------------------------
    ! allocate memory to hold the FH elements
    !------------------------------
    nullify(L1B_Headers%FH)
    allocate(L1B_Headers%FH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L1B_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_FH(L1B_Headers%FH,error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! allocate memory to hold the MPH elements
    !------------------------------
    nullify(L1B_Headers%MPH)
    allocate(L1B_Headers%MPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L1B_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_MPH(L1B_Headers%MPH,error_flag)
    IF (error_flag .ne. no_error) return

    !------------------------------
    ! allocate memory to hold the SPH elements
    !------------------------------
    nullify(L1B_Headers%SPH)
    allocate(L1B_Headers%SPH,STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Init_L1B_HDR_DataStructure")
       error_flag = error_allocate
       return
    END IF
    call Init_L1B_SPH(L1B_Headers%SPH,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Init_L1B_HDR_DataStructure
    !  #]
  subroutine Delete_L1B_HDR_DataStructure(L1B_Headers)
    !  #[

    TYPE(L1B_HDR_DataType), intent(inout) :: L1B_Headers ! input/output
    ! (contents will be deallocated after this routine)

    IF (associated(L1B_Headers%SPH)) call Delete_L1B_SPH(L1B_Headers%SPH)

    !------------------------------------------------------
    ! then deallocate all associated pointers
    !------------------------------------------------------
    IF (associated(L1B_Headers%FH)) THEN
       deallocate(L1B_Headers%FH)
       nullify(L1B_Headers%FH)
    END IF

    IF (associated(L1B_Headers%MPH)) THEN
       deallocate(L1B_Headers%MPH)
       nullify(L1B_Headers%MPH)
    END IF

    IF (associated(L1B_Headers%SPH)) THEN
       deallocate(L1B_Headers%SPH)
       nullify(L1B_Headers%SPH)
    END IF

  end subroutine Delete_L1B_HDR_DataStructure
    !  #]
  subroutine Print_L1B_HDR_DataStructure(L1B_Headers, prefix, error_flag)
    !  #[ ascii output to screen
    TYPE(L1B_HDR_DataType), intent(in)  :: L1B_Headers ! input
    character(len=*),       intent(in)  :: prefix      ! input
    integer,                intent(out) :: error_flag  ! output

    call AsciiWrite_L1B_HDR_DataStruct(L1B_Headers, &
                                       fileunit_stdout, prefix, error_flag)

  end subroutine Print_L1B_HDR_DataStructure
    !  #]
  subroutine AsciiWrite_L1B_HDR_DataStruct(L1B_Headers, fileunit, prefix, &
                                           error_flag)
    !  #[ ascii output to a file
    TYPE(L1B_HDR_DataType), intent(in)  :: L1B_Headers ! input
    integer,                intent(in)  :: fileunit    ! input
    character(len=*),       intent(in)  :: prefix      ! input
    integer,                intent(out) :: error_flag  ! output

    ! init
    error_flag = no_error

    call AsciiWrite_FH(L1B_Headers%FH, fileunit,&
                       prefix=trim(prefix)//"%FH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_MPH(L1B_Headers%MPH,fileunit,&
                        prefix=trim(prefix)//"%MPH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_L1B_SPH(L1B_Headers%SPH,fileunit,&
                            trim(prefix)//"%SPH", error_flag)
    IF(error_flag .ne. no_error) return

  end subroutine AsciiWrite_L1B_HDR_DataStruct
    !  #]
  !---------------------------------------------
  subroutine Init_L1B_BRC_DataStructure(L1B)
    !  #[
    TYPE(L1B_BRC_DataType), intent(out) :: L1B ! output

    nullify(L1B%Geoloc_ADS)
    nullify(L1B%PCD_ADS)
    nullify(L1B%GWD_ADS)
    nullify(L1B%Meas_ADS)
    nullify(L1B%MieCorePars_ADS)
    nullify(L1B%Cal_ADS)
    nullify(L1B%US_MDS)
    nullify(L1B%WV_MDS)

  end subroutine Init_L1B_BRC_DataStructure
    !  #]
  subroutine Allocate_L1B_BRC_DataStructure(L1B, &
                      NF_Order, N_meas, N_range_gates, first_brc, &
                      NumFreqStepsMRC, NumFreqStepsRRC, error_flag)
    !  #[
    ! use this routine to allocate the datastructure when creating
    ! a L1B datastructure from scratch (i.e. when it is not read from file)
    ! note:
    ! make sure the L1B struct is initialised with Init_L1B_BRC_DataStructure
    ! before entering this allocation subroutine.

    TYPE(L1B_BRC_DataType), intent(out) :: L1B      ! output
    integer(IntAul),   intent(in)  :: NF_Order      ! input
    integer,           intent(in)  :: N_meas        ! input
    integer,           intent(in)  :: N_range_gates ! input
    logical,           intent(in)  :: first_brc     ! input
    integer,           intent(in)  :: NumFreqStepsMRC ! input
    integer,           intent(in)  :: NumFreqStepsRRC ! input
    integer,           intent(out) :: error_flag    ! output

    ! local variables
    integer :: AllocStatus
    integer :: N_range_gates_geoloc

    ! init
    error_flag = no_error
    N_range_gates_geoloc = N_range_gates + 1

    allocate(L1B%Geoloc_ADS,&
             L1B%PCD_ADS,&
             L1B%GWD_ADS,&
             L1B%Meas_ADS,&
             L1B%US_MDS,&
             L1B%WV_MDS,stat=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in "//&
            "subroutine Allocate_L1B_BRC_DataStructure")
       error_flag = error_allocate
       return
    END IF

    if (first_brc) then
       ! These 2 datasets only have one single DSR
       ! so need only be allocated for the first BRC
       allocate(L1B%MieCorePars_ADS,&
                L1B%Cal_ADS,stat=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Allocate_L1B_BRC_DataStructure")
          error_flag = error_allocate
          return
       END IF
    end if

    call Init_L1B_Geoloc_ADS(L1B%Geoloc_ADS, N_meas, &
                             N_range_gates_geoloc, error_flag)
    IF (error_flag .ne. no_error) return

    call Init_L1B_PCD_ADS(L1B%PCD_ADS, N_meas, N_range_gates, error_flag)
    IF (error_flag .ne. no_error) return

    call Init_L1B_GWD_ADS(L1B%GWD_ADS,N_meas, error_flag)
    IF (error_flag .ne. no_error) return

    call Init_L1B_Meas_ADS(L1B%Meas_ADS,N_meas,N_range_gates,error_flag)
    IF (error_flag .ne. no_error) return

    if (first_brc) then
       call Init_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS,error_flag)
       IF (error_flag .ne. no_error) return
       
       call Init_L1B_Cal_ADS(L1B%Cal_ADS, NF_Order, &
                 NumFreqStepsMRC, NumFreqStepsRRC, error_flag)
       IF (error_flag .ne. no_error) return
    end if

    call Init_L1B_US_MDS(L1B%US_MDS,N_meas,N_range_gates,error_flag)
    IF (error_flag .ne. no_error) return
    
    call Init_L1B_WV_MDS(L1B%WV_MDS,N_meas,N_range_gates,error_flag)
    IF (error_flag .ne. no_error) return       

  end subroutine Allocate_L1B_BRC_DataStructure
    !  #]
  subroutine Delete_L1B_BRC_DataStructure(L1B)
    !  #[

    TYPE(L1B_BRC_DataType), intent(inout) :: L1B ! input/output
    ! (the binary datasets will be deallocated after this routine)

    !------------------------------------------------------
    ! call the delete functions for the structures that contain
    ! pointers, to make sure all substructures are deleted
    !------------------------------------------------------
    IF (associated(L1B%Geoloc_ADS)) call Delete_L1B_Geoloc_ADS(L1B%Geoloc_ADS)
    IF (associated(L1B%PCD_ADS))    call Delete_L1B_PCD_ADS(L1B%PCD_ADS)
    IF (associated(L1B%GWD_ADS))    call Delete_L1B_GWD_ADS(L1B%GWD_ADS)
    IF (associated(L1B%Meas_ADS))   call Delete_L1B_Meas_ADS(L1B%Meas_ADS)
    ! no need for this one, since it does not contain allocated elements
    !IF (associated(L1B%MieCorePars_ADS)) &
    !     call Delete_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS)
    IF (associated(L1B%US_MDS))     call Delete_L1B_US_MDS(L1B%US_MDS)
    IF (associated(L1B%WV_MDS))     call Delete_L1B_WV_MDS(L1B%WV_MDS)
    IF (associated(L1B%Cal_ADS))    call Delete_L1B_Cal_ADS(L1B%Cal_ADS)

    !------------------------------------------------------
    ! then deallocate all associated pointers
    !------------------------------------------------------
    IF (associated(L1B%Geoloc_ADS))      deallocate(L1B%Geoloc_ADS)
    IF (associated(L1B%PCD_ADS))         deallocate(L1B%PCD_ADS)
    IF (associated(L1B%GWD_ADS))         deallocate(L1B%GWD_ADS)
    IF (associated(L1B%Meas_ADS))        deallocate(L1B%Meas_ADS)
    IF (associated(L1B%MieCorePars_ADS)) deallocate(L1B%MieCorePars_ADS)
    IF (associated(L1B%US_MDS))          deallocate(L1B%US_MDS)
    IF (associated(L1B%WV_MDS))          deallocate(L1B%WV_MDS)
    IF (associated(L1B%Cal_ADS))         deallocate(L1B%Cal_ADS)

    nullify(L1B%Geoloc_ADS)
    nullify(L1B%PCD_ADS)
    nullify(L1B%GWD_ADS)
    nullify(L1B%Meas_ADS)
    nullify(L1B%MieCorePars_ADS)
    nullify(L1B%US_MDS)
    nullify(L1B%WV_MDS)
    nullify(L1B%Cal_ADS)

  end subroutine Delete_L1B_BRC_DataStructure
    !  #]
  subroutine Print_L1B_BRC_DataStruct(L1B, prefix, PrintAll,&
                     WriteGeoloc,WritePCD,WriteGWD,WriteMeas,&
                     WriteMieCorePars,WriteCal,WriteUS,WriteWV, &
                     error_flag)
    !  #[ ascii output to screen
    TYPE(L1B_BRC_DataType), intent(in)  :: L1B              ! input
    character(len=*),       intent(in)  :: prefix           ! input
    logical,                intent(in)  :: PrintAll         ! input
    logical,                intent(in)  :: WriteGeoloc      ! input
    logical,                intent(in)  :: WritePCD         ! input
    logical,                intent(in)  :: WriteGWD         ! input
    logical,                intent(in)  :: WriteMeas        ! input
    logical,                intent(in)  :: WriteMieCorePars ! input
    logical,                intent(in)  :: WriteCal         ! input
    logical,                intent(in)  :: WriteUS          ! input
    logical,                intent(in)  :: WriteWV          ! input
    integer,                intent(out) :: error_flag       ! output
    
    call AsciiWrite_L1B_BRC_DataStruct(L1B, fileunit_stdout, prefix, PrintAll,&
                        WriteGeoloc,WritePCD,WriteGWD,WriteMeas,&
                        WriteMieCorePars,WriteCal,WriteUS,WriteWV, &
                        error_flag)
  end subroutine Print_L1B_BRC_DataStruct
    !  #]
  subroutine AsciiWrite_L1B_BRC_DataStruct(L1B, fileunit, prefix, PrintAll,&
                        WriteGeoloc,WritePCD,WriteGWD,WriteMeas,&
                        WriteMieCorePars,WriteCal,WriteUS,WriteWV, &
                        error_flag)
    !  #[ ascii output to a file
    TYPE(L1B_BRC_DataType), intent(in)  :: L1B              ! input
    integer,                intent(in)  :: fileunit         ! input
    character(len=*),       intent(in)  :: prefix           ! input
    logical,                intent(in)  :: PrintAll         ! input
    logical,                intent(in)  :: WriteGeoloc      ! input
    logical,                intent(in)  :: WritePCD         ! input
    logical,                intent(in)  :: WriteGWD         ! input
    logical,                intent(in)  :: WriteMeas        ! input
    logical,                intent(in)  :: WriteMieCorePars ! input
    logical,                intent(in)  :: WriteCal         ! input
    logical,                intent(in)  :: WriteUS          ! input
    logical,                intent(in)  :: WriteWV          ! input
    integer,                intent(out) :: error_flag       ! output

    ! NOTE that the PrintAll switch is used to decide whether the arrays
    ! should be printed completely, or just first and last element.

    ! init
    error_flag = no_error

    IF (WriteGeoloc) THEN
       if (associated(L1B%Geoloc_ADS)) then
          call AsciiWrite_L1B_Geoloc_ADS(L1B%Geoloc_ADS, fileunit, &
                                         trim(prefix)//"%Geoloc_ADS",&
                                         PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%Geoloc_ADS [is not associated]"
       end if
    END IF

    IF (WritePCD) THEN
       if (associated(L1B%PCD_ADS)) then
          call AsciiWrite_L1B_PCD_ADS(L1B%PCD_ADS, &
                                      fileunit, &
                                      trim(prefix)//"%PCD_ADS",&
                                      PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%PCD_ADS [is not associated]"
       end if
    END IF

    IF (WriteGWD) THEN
       if (associated(L1B%GWD_ADS)) then
          call AsciiWrite_L1B_GWD_ADS(L1B%GWD_ADS, &
                                      fileunit, &
                                      trim(prefix)//"%GWD_ADS",&
                                      PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%GWD_ADS [is not associated]"
       end if
    END IF

    IF (WriteMeas) THEN
       if (associated(L1B%Meas_ADS)) then
          call AsciiWrite_L1B_Meas_ADS(L1B%Meas_ADS, &
                                       fileunit, &
                                       trim(prefix)//"%Meas_ADS",&
                                       PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%Meas_ADS [is not associated]"
       end if
    END IF

    IF (WriteMieCorePars) THEN
       if (associated(L1B%MieCorePars_ADS)) then
          call AsciiWrite_L1B_MieCorePars_ADS(L1B%MieCorePars_ADS, &
                                              fileunit, &
                                              trim(prefix)//"%MieCorePars_ADS",&
                                              error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%MieCorePars_ADS [is not associated]"
       end if
    END IF

    IF (WriteCAL) THEN
       if (associated(L1B%Cal_ADS)) then
          call AsciiWrite_L1B_Cal_ADS(L1B%Cal_ADS, &
                                      fileunit, &
                                      trim(prefix)//"%Cal_ADS",&
                                      PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%Cal_ADS [is not associated]"
       end if
    END IF

    IF (WriteUS) THEN
       if (associated(L1B%US_MDS)) then
          call AsciiWrite_L1B_US_MDS(L1B%US_MDS, &
                                     fileunit, &
                                     trim(prefix)//"%US_MDS",&
                                     PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%US_MDS [is not associated]"
       end if
    END IF

    IF (WriteWV) THEN
       if (associated(L1B%WV_MDS)) then
          call AsciiWrite_L1B_WV_MDS(L1B%WV_MDS, &
                                     fileunit, &
                                     trim(prefix)//"%WV_MDS",&
                                     PrintAll, error_flag)
          IF(error_flag .ne. no_error) return
       else
          write(fileunit,*,err=999) &
               trim(prefix)//"%WV_MDS [is not associated]"
       end if
    END IF

    return

999 call logmsg(log_error,"aborting AsciiWrite_L1B_BRC_DataStruct")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_BRC_DataStruct
    !  #]
  !---------------------------------------------
  subroutine Fill_L1B_FH(L1B_Headers, File_Description, File_Version, &
                         System, Creator, Creator_Version, &
                         Notes, File_Class, DateTimeStart, DateTimeStop, &
                         AbsOrbitNumber, error_flag)
  !  #[
    TYPE(L1B_HDR_DataType), intent(inout) :: L1B_Headers ! updated
    character(len=maxlen_file_description), &
         intent(in) :: File_Description ! maxlen=32
    character(len=maxlen_file_version), &
         intent(in) :: File_Version ! maxlen=4
    character(len=maxlen_system), intent(in)          :: System    ! maxlen=19
    character(len=maxlen_creator), intent(in)         :: Creator   ! maxlen=40
    character(len=maxlen_creator_version), intent(in) :: Creator_Version ! =12
    character(len=maxlen_notes), intent(in)           :: Notes     ! maxlen=32
    character(len=maxlen_file_class), intent(in)      :: File_Class ! maxlen=4
    TYPE(DateTimeType), intent(in)  :: DateTimeStart  ! struct(YYYY,MM,DD)
    TYPE(DateTimeType), intent(in)  :: DateTimeStop   ! struct(YYYY,MM,DD)
    character(len=6),   intent(in)  :: AbsOrbitNumber ! 6-digit-integer
    integer,            intent(out) :: error_flag     ! output

    ! this routine allocates and fills fixed header
    ! for the L1B_Headers datastructure
    
    ! local variables
    integer            :: int_File_Version

    error_flag = no_error

    ! convert this string to an integer, since the fill routine
    ! needs an integer as input 
    read(File_Version,"(i4)",err=999) int_File_Version

    call  Fill_FH_items(L1B_Headers%FH, &
              file_description    = File_Description, &
              notes               = Notes, &
              file_class          = File_Class, &
              file_type           = file_type_L1B_N, & ! N=Nominal
              ValidityPeriodStart = DateTimeStart, &
              ValidityPeriodStop  = DateTimeStop, &
              file_version        = int_File_Version, &
              system              = System, &
              creator             = Creator, &
              creator_version     = Creator_Version, &
              StartStopConvention = .false., &
              error_flag          = error_flag, &
              AbsOrbitNumber      = AbsOrbitNumber)
    IF (error_flag .ne. no_error) return

    call logmsg(log_debug,'Fill_L1B_Headers: Filled FH')

    return

999 call logmsg(log_error,"Error in Fill_L1B_FH: "//&
                "Could not convert File_Version string to an integer")
    error_flag = error_programming
    return

  end subroutine Fill_L1B_FH
  !  #]
  !---------------------------------------------
end module L1B_DataStructure
