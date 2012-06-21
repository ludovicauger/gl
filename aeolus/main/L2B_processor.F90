program L2B_processor
  !  #[ Description
  !        a first version of the L2B processor
  !        to be developed into the full L2B processor
  !     
  !     created 08-04-2005 by: J. de Kloe, KNMI, and David Tan, ECMWF
  !        
  !     Modifications:
  !        03-May-2005 D. Tan,     introduce preprocessed met data
  !        30-may-2005 J. de Kloe, split data in L1B, L2B and
  !                                included preprocessed met data in L2B
  !        03-jun-2005 J. de Kloe, added loop on BRC's
  !        26-jul-2005 J. de Kloe, split into primary/preproc/main parts
  !        04-aug-2005 D. Tan,     pass NWPfilename to primary
  !        06-oct-2005 D. Tan,     pass L1Bfilename to primary
  !        16-nov-2005 J. de Kloe, added use of L2B_Proc_Settings module and
  !                                moved commandline option handling to it.
  !        04-Apr-2006 J. de Kloe  added Logging module
  !        11-Apr-2006 P. Poli     added use of RBC file in EE-CFI format
  !        24-Apr-2006 J. de Kloe  added Read_L2B_AuxPar and Read_JobOrderFile
  !        28-Apr-2006 J. de Kloe  added use of some JobOrder settings
  !        12-May-2006 D. Tan      Null use of ParKind1 module
  !        23-May-2006 D. Tan,     Include L2B_AuxPar argument to L2BP_primary
  !        20-Jul-2006 J. de Kloe  big reshuffle of code to create a clear 
  !                                interface to the L2BP_primary subroutine by
  !                                moving all file handling into this main 
  !                                program. (this is also needed to interface
  !                                with the IFS/ODB system)
  !        21-Jul-2006 D. Tan      Pass L1B+L2BAuxPar filenames to WriteL2Bfile
  !        09-Aug-2006 J. de Kloe  changed so it requires use of the JobOrder
  !                                AuxPar files for input now.
  !        31-Aug-2006 J. de Kloe  added log messages in case reading of 
  !                                JobOrder of AuxPar files failed
  !        07-Sep-2006 J. de Kloe  Activated workaround in ReadJobOrderFile()
  !        08-Sep-2006 J. de Kloe  Activated L2Bresultdir setting, and removed
  !                                unwanted exceptions that caused the 
  !                                program to continue in case no JobOrder 
  !                                file is present
  !        25-Oct-2006 J. de Kloe  added call to WriteProductList
  !        10-Nov-2006 J. de Kloe  adapted to some moved code blocks
  !        15-Feb-2007 J. de Kloe  adapted to allow applying a timewindow
  !                                in the JobOrder.
  !        01-Mar-2007 J. de Kloe  added a test call to trigger a log_debug msg
  !        01-Mar-2007 J. de Kloe  removed use of SummaryVars
  !        21-Mar-2007 J. de Kloe  added call to inspect_luns_at_program_end()
  !        27-Mar-2007 J. de Kloe  rename Fill_L2B_SPH to Fill_L2BC_SPH, &
  !                                Fill_L2B_FH to Fill_L2BC_FH, and &
  !                                Fill_L2B_MPH to Fill_L2BC_MPH
  !        13-Jun-2007 J. de Kloe  adapted to changed interface of the
  !                                WriteL2BCfile routine
  !        18-Jul-2007 D. Tan      Move code to new 
  !                                routines aeolus_l2bp_setup and
  !                                aeolus_l2bp_unsetup in l2bp_module.F90
  !        26-Jul-2007 J. de Kloe  adapted to handle multiple AMD input files
  !                                and to use the corresponding timeranges
  !        30-Jul-2007 J. de Kloe  moved Fill_L2BC_FH outside the BRC loop and
  !                                added some code to save and retrieve the
  !                                datetime-range for the processed L1B data
  !        30-Jul-2007 J. de Kloe  adapted the MPH filling code to enable use
  !                                of the filename based on the DateTimeRange
  !                                which can only be composed after all
  !                                L1B processing is done.
  !        30-Jul-2007 P. Poli     Make RBC dataflow explicit
  !                                
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2BP_module, only: L2BP_preprocess, L2BP_primary, &
                         aeolus_l2bp_setup, &
                         aeolus_l2bp_unsetup, &
                         Init_Modules, Close_Modules, &
                         filename_LiteTestData
  USE L2B_Proc_Settings, only: L2BP_Settings_type, &
                               do_preprocessing_step, &
                               do_primary_processing, &
                               use_lite_test_data, &
                               NWPmetadataFilename
  USE MainProductHeader, only: Init_MPH,Fill_L2B_MPH_From_L1B_MPH
  USE ReadAMDdata, only: Load_All_AMD_Profiles
  USE JobOrder_DataStructure, only: JobOrderData_type
  USE ReadL1Bdata, only: ReadL1Bfile
  USE L1B_DataStructure, only: L1B_DataType, Delete_L1B_DataStructure, &
                     Init_L1B_DataStructure, Empty_L1B_BinaryDatasets, &
                     InitLatLonDateTimeRanges, DetermineLatLonDateTimeRanges,&
                     GetLatLonRanges, GetDateTimeRange
  USE L2BC_DataStructure, only: L2BC_DataType, Delete_L2BC_DataStructure, &
                                Init_L2BC_DataStructure, &
                                Fill_L2BC_FH, Fill_Remaining_L2BC_MPH_Items, &
                                Fill_L2BC_SPH, &
                                GetStatisticsL2BMieDS, &
                                GetStatisticsL2BRayleighDS, &
                                AsciiWrite_L2BC_DataStructure!, & ! for testing only
!                                Print_L2BC_DataStructure
  USE WriteL2BCdata, only: WriteL2BCfile, WriteProductList
  USE AMD_DataStructure, only: AMD_DataType, Delete_AMD_DataStructure
  USE RBC_DataStructure, only: RBC_DataType
  USE LiteDataModule, only: Get_Nr_available_BRCs
  USE Classification, only: CloseClassification
  USE EE_CFI_DataTypes, only: DateTime_1_after_or_eq_2, IntAuc, IntAus, &
                              IntAl, GetIntAus, GetIntAuc, CheckWithinTimeRange, &
                              DateTime2String, DateTimeType
  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, program_abort,&
                          error_allocate, error_reading_file
  USE Numerics, only: i_, r8_
  USE LunManager, only: inspect_luns_at_program_end,&
                        fileunit_stdout ! for testing only
  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  integer(i_) :: error_flag, iBRC, Num_BRC, iAMD, AMD_file
  integer(i_) :: nr_Lite_BRCs_available, AllocStatus
  integer(i_) :: L2B_BRC
  logical     :: ProcessBRC,IsWithinTimeRange
  real(r8_)   :: Sat_Track
  integer(IntAus) :: Num_L2B_BRCs
  integer(IntAl)  :: lat_start, lat_stop, lon_start, lon_stop
  integer(IntAuc) :: M_Meas0, N_Meas_to_write
  integer(IntAuc) :: M_Mie0, N_Obs_Mie_to_write
  integer(IntAuc) :: M_Rayleigh0, N_Obs_Rayleigh_to_write
  integer(IntAus) :: Num_Valid_Mie_Profiles, Num_Valid_Rayleigh_Profiles
  integer(IntAus) :: Num_Clear_Mie_Profiles, Num_Clear_Rayleigh_Profiles
  integer(IntAus) :: Num_Cloud_Mie_Profiles, Num_Cloud_Rayleigh_Profiles
  integer(IntAus) :: Num_Mie_Prof_Warm_Pulses, Num_Rayleigh_Prof_Warm_Pulses
  integer(IntAus) :: Num_Profiles_Surface_Mie,      Num_Profiles_Surface_Ray
  integer(IntAus) :: Num_Valid_Obs_Prof_L1B_Mie,    Num_Valid_Obs_Prof_L1B_Ray
  integer(IntAus) :: Num_Valid_Meas_Prof_L1B_Mie,   Num_Valid_Meas_Prof_L1B_Ray
  integer(IntAus) :: Num_Valid_Obs_Bins_L1B_Mie,    Num_Valid_Obs_Bins_L1B_Ray
  integer(IntAus) :: Num_Valid_Meas_Bins_L1B_Mie,   Num_Valid_Meas_Bins_L1B_Ray
  integer(IntAus) :: Num_Invalid_Meas_Prof_L1B_Mie, Num_Invalid_Meas_Prof_L1B_Ray
  integer(IntAus) :: Num_Invalid_Meas_Prof_L2B_Mie, Num_Invalid_Meas_Prof_L2B_Ray
  integer(IntAus) :: Num_Invalid_Meas_Bins_L1B_Mie, Num_Invalid_Meas_Bins_L1B_Ray
  integer(IntAus) :: Num_Invalid_Meas_Bins_L2B_Mie, Num_Invalid_Meas_Bins_L2B_Ray
  integer(IntAus) :: Num_Valid_Obs_L2B_Mie,         Num_Valid_Obs_L2B_Ray

  ! a structure to hold the JobOrder settings
  TYPE(JobOrderData_type) :: JobOrderData
  character(len=256)      :: filename_JobOrder
  character(len=6)        :: iBRC_txt
  character(len=6)        :: L2B_BRC_txt
  type(DateTimeType)      :: DateTimeStart, DateTimeStop

  !character(len=256)      :: txt ! for debugging

  ! a structure to hold all processor settings
  TYPE(L2BP_Settings_type) :: L2BP_Settings
  ! a struct to hold the necessary input data for the processor
  TYPE(L1B_DataType)      :: L1B
  ! a struct to hold all results from the processor
  TYPE(L2BC_DataType), dimension(:), pointer :: L2B
  ! a struct to hold all NWP data
  TYPE(AMD_DataType), dimension(:), pointer :: AMD
  ! a struct to hold all RBC data
  TYPE(RBC_DataType) :: RBC

  logical :: open_fileunit_found
  character(len=256) :: lun_message

  !  #]
  !  #[ Main Program code

  ! TODO (JK 17-05-2006):
  ! let the processor check that all needed files are available, before we 
  ! start doing  some real work (like loading the RBC tables). This would 
  ! prevent waiting a long time while testing, before getting an error 
  ! that a certain file (say AMD or L2B) is missing ... 
  ! At the moment the RBC file is loaded first, which takes a full 2 minutes 
  ! at my system, and only then you notice if you made a typing error in one
  ! of the other filenames ...

  ! init
  error_flag = no_error
  nullify(L2B)
  nullify(AMD)

  call logmsg(log_progress,"Starting L2B-Processor")

  call aeolus_l2bp_setup(filename_JobOrder, &
                         JobOrderData, L2BP_settings, &
                         RBC, &
                         error_flag, standalone_version=.true.)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted aeolus_l2bp_setup")
     call program_abort(error_flag,"aeolus_l2bp_setup")
  END IF

  IF (do_preprocessing_step) THEN
     !  #[

     ! this routine reads the L1B datafile, and produces a small text file
     ! describing the measurement geometry (date,time,lat,lon)
     ! needed to retrieve NWP data 
     call logmsg(log_progress,"Starting preprocessing")
     call L2BP_preprocess(L2BP_Settings%L1Bfile%name,&
                          NWPmetadataFilename,error_flag)
     IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"aborted L2BP_preprocess")
        call program_abort(error_flag,"L2BP_preprocess")
     END IF

     !  #]
  END IF

  ! at this point it is assumed that the needed NWP datafile
  ! is available. So in the IFS the Simulobs2odb routine should be called
  ! between the L2BP_preprocess and the L2BP_primary routine.

  ! Alternatively, a MetCenter may 
  ! -call this main program to do L2BP_preprocess first 
  !  (using the --preprocess or -1 option), 
  ! -then execute some program to get NWP data,
  ! -and then call this main program to do L2BP_primary
  !  (using the --primary or -2 option)
  ! All 3 steps could be packed into a little script for convenience

  IF (do_primary_processing) THEN
     !  #[

     ! this routine does the L2B processing. It reads the L1B datafile,
     ! performs classification, produces the L2B products
     ! and writes them to a L2B datafile
     call logmsg(log_progress,"Starting primary L2B processing")

     ! we agreed to repeat the complete primary processing in a do-loop
     ! when multiple NWP input files are present.
     ! Note that for each NWP file a L2B product file will be generated.
     ! We currently have no other choice, because we have only room to
     ! record one AMD file in the L2B product file.

! remarks/todos:
! make sure the resulting L2B products have different filenames !

     AMD_file_loop: do AMD_file=1,L2BP_Settings%NumNWPfiles

        ! initialize lat-lon and date-time ranges. This needs to be done again for
        ! each L2B product generated, so cannot be done in 
        ! aeolus_l2bp_setup() called above outside the AMD_file_loop
        call InitLatLonDateTimeRanges()

        ! initialise the L1B datastructure, but do not yet allocate its 
        ! substructures, that is only possible after reading the L1B_SPH
        call Init_L1B_DataStructure(L1B, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Init_L1B_DataStructure")
           call program_abort(error_flag,"Init_L1B_DataStructure")
        END IF

        ! read the headers of the L1B file. This is needed to get
        ! the Num_BRC value before entering the BRC loop
        ! (doing this outside the loop is required if you wish
        !  to parallelise this loop on a supercomputer!)
        call ReadL1Bfile(L1B, L2BP_Settings%L1Bfile%name, error_flag, &
                         Which_DSR =  1, ReadHeaders=.true.)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted ReadL1Bfile")
           call program_abort(error_flag,"ReadL1Bfile")
        END IF

        call logmsg(log_progress,"Headers from L1B file: "//&
                    trim(L2BP_Settings%L1Bfile%name)//" loaded")

        ! Set the number of BRCs
        Num_BRC = L1B%SPH%Geolocation_DSD%nr_of_dataset_records
        ! remind that the JobOrder system allows defining a timewindow,
        ! which enables selecting only part of the BRC's available in the
        ! L1B file, so the number of processed BRC's may be less than Num_BRC

        IF (use_lite_test_data) THEN
           call Get_Nr_available_BRCs(filename_LiteTestData,&
                                      nr_Lite_BRCs_available,error_flag)
           IF (error_flag .ne. no_error) THEN
              call logmsg(log_error,"aborted Get_Nr_available_BRCs")
              call program_abort(error_flag,"Get_Nr_available_BRCs")
           END IF
           ! In case of using LiteData, set the number of BRCs. 
           ! Take the minimum of the nr of BRC's
           ! available in the L1B file and the nr available in the Lite 
           ! datafile to make sure that we don't run out of data when 
           ! combining both sources
           Num_BRC = min(nr_Lite_BRCs_available,&
                         L1B%SPH%Geolocation_DSD%nr_of_dataset_records)
        END IF

        ! allocate L2B structure array
        allocate(L2B(Num_BRC),stat=AllocStatus)
        IF (AllocStatus .ne. 0) THEN
           print *,"Allocation problem in L2B_processor()"
           error_flag = error_allocate
           call logmsg(log_error,"L2B_processor: Allocation problem"//&
                " could not get memory to allocate: L2B(Num_BRC)")
           call program_abort(error_flag,"L2B_processor")
        END IF

        ! eventhough some BRCs may not be processed, the L2B struct must
        ! be initialised otherwise the call to Delete_L2BC_DataStructure()
        ! below will crash with a segmentation fault. This next call just 
        ! nullifies all pointers in this struct.
        ! (recall that for processed BRC's this initialisation and allocation
        !  of the datasets is done inside L2BP_primary)
        DO iBRC=1,Num_BRC
           call Init_L2BC_DataStructure(L2B(iBRC), &
                                        0, 0_IntAuc, 0_IntAuc, 0, error_flag)
        END DO

        ! load all AMD profiles into an array of raw profiles
        call Load_All_AMD_Profiles(L2BP_Settings%NWPfile(AMD_file)%name,&
                                   AMD,error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Load_All_AMD_Profiles")
           call program_abort(error_flag,"Load_All_AMD_Profiles")
        END IF

        call logmsg(log_progress,"AMD file: "//&
                    trim(L2BP_Settings%NWPfile(AMD_file)%name)//" loaded")

        ! loop over all BRCs in the L1B file
        L2B_BRC = 0
        brc_loop: DO iBRC=1,Num_BRC
        !  #[

           write(iBRC_txt,"(i6)",err=999) iBRC
           call logmsg(log_progress,"processing BRC nr.: "//&
                trim(adjustl(iBRC_txt)))
           call ReadL1Bfile(L1B, L2BP_Settings%L1Bfile%name, error_flag, &
                Which_DSR =  iBRC, &
                ReadHeaders=.false., ReadGeoloc=.true., ReadPCD=.true., & 
                ReadGWD=.true., ReadMeas=.true., ReadUS=.true., &
                ReadWV=.true., ReadCal=.true.)
           ! TODO:
           !     ReadAll=.true., ReadHeaders=.false.) 
           ! this does not yet work because ReadAll overwrites the ReadHeaders
           ! setting. To fix this the order of the optional argument handling
           ! in ReadL1Bfile needs to be changed.
           IF (error_flag .ne. no_error) THEN
              call logmsg(log_error,"aborted ReadL1Bfile")
              call program_abort(error_flag,"ReadL1Bfile")
           END IF

           call logmsg(log_progress," loaded dsr "//trim(adjustl(iBRC_txt))//&
                " from L1B file: "//trim(L2BP_Settings%L1Bfile%name))
           
           ProcessBRC = .true.

           ! to enable using a timerange in the JobOrder to select
           ! only part of the L1B BRC's to be processed, the following
           ! checks have been added.

           !  #[ check the timerange used on the current L1B file
           call CheckWithinTimeRange(L1B%Geoloc_ADS%start_of_obs_datetime, &
                        L2BP_Settings%L1Bfile%start, L2BP_Settings%L1Bfile%stop, &
                        IsWithinTimeRange, error_flag)
           IF (error_flag .ne. no_error) THEN
              call logmsg(log_error,"aborted L2BP_primary")
              call program_abort(error_flag,"L2B_processor_primary")
           END IF

           IF (.not. IsWithinTimeRange) THEN
              ProcessBRC = .false.
              call logmsg(log_progress,"Skipping L1B BRC nr.: "//&
                   trim(adjustl(iBRC_txt))//&
                   " because it is outside the timewindow"//&
                   " requested on L1B file: "//trim(L2BP_Settings%L1Bfile%name))
!print *,"--------------------------------------------------------------"
!print *,"timerange check for file: "//trim(L2BP_Settings%L1Bfile%name)
!txt = DateTime2String(L1B%Geoloc_ADS%start_of_obs_datetime,"-",":")
!print *,"L1B%Geoloc_ADS%start_of_obs_datetime = ",trim(txt)
!txt = DateTime2String(L2BP_Settings%L1Bfile%start,"-",":")
!print *,"L2BP_Settings%L1Bfile%start          = ",trim(txt)
!txt = DateTime2String(L2BP_Settings%L1Bfile%stop,"-",":")
!print *,"L2BP_Settings%L1Bfile%stop           = ",trim(txt)
!print *,"IsWithinTimeRange                    = ",IsWithinTimeRange
!print *,"--------------------------------------------------------------"
           END IF
           !  #]

           !  #[ check the timerange used on the current AMD file
           call CheckWithinTimeRange(L1B%Geoloc_ADS%start_of_obs_datetime, &
                        L2BP_Settings%NWPfile(AMD_file)%start, &
                        L2BP_Settings%NWPfile(AMD_file)%stop, &
                        IsWithinTimeRange, error_flag)
           IF (error_flag .ne. no_error) THEN
              call logmsg(log_error,"aborted L2BP_primary")
              call program_abort(error_flag,"L2B_processor_primary")
           END IF

           IF (.not. IsWithinTimeRange) THEN
              ProcessBRC = .false.
              call logmsg(log_progress,"Skipping L1B BRC nr.: "//&
                   trim(adjustl(iBRC_txt))//&
                   " because it is outside the timewindow"//&
                   " requested on AMD file: "//&
                   trim(L2BP_Settings%NWPfile(AMD_file)%name))
!print *,"--------------------------------------------------------------"
!print *,"timerange check for file: "//trim(L2BP_Settings%NWPfile(AMD_file)%name)
!txt = DateTime2String(L1B%Geoloc_ADS%start_of_obs_datetime,"-",":")
!print *,"L1B%Geoloc_ADS%start_of_obs_datetime = ",trim(txt)
!txt = DateTime2String(L2BP_Settings%NWPfile(AMD_file)%start,"-",":")
!print *,"L2BP_Settings%NWPfile%start          = ",trim(txt)
!txt = DateTime2String(L2BP_Settings%NWPfile(AMD_file)%stop,"-",":")
!print *,"L2BP_Settings%NWPfile%stop           = ",trim(txt)
!print *,"IsWithinTimeRange                    = ",IsWithinTimeRange
!print *,"--------------------------------------------------------------"
           END IF
           !  #]

           ! TODO:
           ! add similar timerange checks on the other input files:
           ! -AuxPar, AuxClm, AuxCal

           IF (ProcessBRC) THEN
              ! Do the actual L2B processing
              L2B_BRC = L2B_BRC + 1
              write(L2B_BRC_txt,"(i6)",err=999) L2B_BRC
              call logmsg(log_progress,"starting primary processing for "//&
                   "L2B BRC nr.: "//trim(adjustl(L2B_BRC_txt)))

              call L2BP_primary(L1B,L2B(L2B_BRC),AMD,RBC,iBRC,&
                                L2BP_Settings%L2B_Auxpar,error_flag)
              IF (error_flag .ne. no_error) THEN
                 call logmsg(log_error,"aborted L2BP_primary")
                 call program_abort(error_flag,"L2B_processor_primary")
              END IF
              call logmsg(log_progress,"finished primary processing for "//&
                   "L2B BRC nr.: "//trim(adjustl(L2B_BRC_txt)))

              ! determination of intersection lat-lon ranges 
              ! used to fill some SPH elements, and associated DateTime range
              ! used to fill the FH validity elements. It stores values for
              ! lat/lon_start at the first call, and lat/lon_stop for each
              ! call, so in the end the full lat/lon range is available
              ! and may be requested using subroutine GetLatLonRanges()
              ! It also stores min/max values for DateTime of each used L1B BRC
              ! which may be requested using subroutine GetDateTimeRange()
              call DetermineLatLonDateTimeRanges(L1B,error_flag)
              IF (error_flag .ne. no_error) THEN
                 call logmsg(log_error,"aborted DetermineLatLonDateTimeRanges")
                 call program_abort(error_flag,"DetermineLatLonDateTimeRanges")
              END IF

           END IF

           IF (iBRC .eq. 1) THEN

              ! allocate, initialise and fill the L2B MPH, 
              ! which need to copy some L1B data.
              ! This also needs to be done when no L1B data at all
              ! is processed!
              allocate(L2B(1)%MPH,STAT=AllocStatus)
              IF (AllocStatus.ne. 0) THEN
                 call logmsg(log_error,"Allocation problem in: L2B_processor")
                 call program_abort(error_allocate,"L2B_processor")
              END IF

              call Init_MPH(L2B(1)%MPH, error_flag)
              IF (error_flag .ne. no_error) THEN
                 call logmsg(log_error,"aborted Init_MPH")
                 call program_abort(error_flag,"Init_MPH")
              END IF
    
              call Fill_L2B_MPH_From_L1B_MPH(L1B%MPH,L2B(1)%MPH,error_flag)
              IF (error_flag .ne. no_error) THEN
                 call logmsg(log_error,"aborted Fill_L2B_MPH_From_L1B_MPH")
                 call program_abort(error_flag,"Fill_L2B_MPH_From_L1B_MPH")
              END IF

              ! this element is needed when filling the SPH, 
              ! after the looping is done, so save a copy here
              read (L1B%SPH%Sat_Track,*) Sat_Track
              ! save the M_Meas0 value needed to be able to write the output
              ! file and also used for filling the corresponding SPH field
              M_Meas0 = int(L1B%SPH%N_Meas_Max,IntAuc)

           END IF ! iBRC.eq.1

           ! clean up to enable handling the next BRC
        
           ! empty the datasets that were defined inside the call
           ! to ReadL1Bfile(), to trigger the next call to ReadL1Bfile() 
           ! to define them again.
           ! This might be needed if for example the nr. of measurements
           ! varies in a file between the different BRC's (is this possible?)
           call Empty_L1B_BinaryDatasets(L1B)

           !  #]
        END DO brc_loop

        Num_L2B_BRCs = int(L2B_BRC,IntAus)

        ! request lat-lon ranges of all L1B data in the L1B file
        ! this uses some variables, saved inside the l1b_datastructure,
        ! in which the min/max values have been stored
        call GetLatLonRanges(lat_start,lat_stop, &
                             lon_start,lon_stop,error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted GetLatLonRanges")
           call program_abort(error_flag,"GetLatLonRanges")
        END IF

        call GetDateTimeRange(DateTimeStart,DateTimeStop,error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted GetDateTimeRange")
           call program_abort(error_flag,"GetDateTimeRange")
        END IF

        ! allocate, initialise and fill the L2B FH
        call Fill_L2BC_FH(L2B, DateTimeStart, DateTimeStop, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Fill_L2BC_FH")
           call program_abort(error_flag,"Fill_L2BC_FH")
        END IF
  
        ! this routine fills the MPH items that have not yet been copied
        ! from the L1B MPH (by subroutine Fill_L2B_MPH_From_L1B_MPH)
        ! Note the L2BC(1)%FH is an input for Fill_Remaining_L2BC_MPH_Items
        ! so it MUST be called after Fill_L2BC_FH
        call Fill_Remaining_L2BC_MPH_Items(L2B, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Fill_L2BC_MPH")
           call program_abort(error_flag,"Fill_L2BC_MPH")
        END IF
        
        call GetStatisticsL2BMieDS(L2B,Num_L2B_BRCs,     &
                          M_Mie0,                        &
                          Num_Valid_Mie_Profiles,        &
                          Num_Clear_Mie_Profiles,        &
                          Num_Cloud_Mie_Profiles,        &
                          Num_Mie_Prof_Warm_Pulses,      &
                          Num_Profiles_Surface_Mie,      &
                          Num_Invalid_Meas_Prof_L2B_Mie, &
                          Num_Invalid_Meas_Bins_L2B_Mie, &
                          Num_Valid_Obs_L2B_Mie,         &
                          error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted GetStatisticsL2BMieDS")
           call program_abort(error_flag,"GetStatisticsL2BMieDS")
        END IF
     
        call GetStatisticsL2BRayleighDS(L2B,Num_L2B_BRCs,&
                          M_Rayleigh0,                   &
                          Num_Valid_Rayleigh_Profiles,   &
                          Num_Clear_Rayleigh_Profiles,   &
                          Num_Cloud_Rayleigh_Profiles,   &
                          Num_Rayleigh_Prof_Warm_Pulses, &
                          Num_Profiles_Surface_Ray,      &
                          Num_Invalid_Meas_Prof_L2B_Ray, &
                          Num_Invalid_Meas_Bins_L2B_Ray, &
                          Num_Valid_Obs_L2B_Ray,         &
                          error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted GetStatisticsL2BRayleighDS")
           call program_abort(error_flag,"GetStatisticsL2BRayleighDS")
        END IF

        ! to fill (dummy value for now):
        Num_Valid_Obs_Prof_L1B_Mie    = 0_IntAuc
        Num_Valid_Obs_Prof_L1B_Ray    = 0_IntAuc
        Num_Valid_Meas_Prof_L1B_Mie   = 0_IntAuc
        Num_Valid_Meas_Prof_L1B_Ray   = 0_IntAuc
        Num_Valid_Obs_Bins_L1B_Mie    = 0_IntAuc
        Num_Valid_Obs_Bins_L1B_Ray    = 0_IntAuc
        Num_Valid_Meas_Bins_L1B_Mie   = 0_IntAuc
        Num_Valid_Meas_Bins_L1B_Ray   = 0_IntAuc
        Num_Invalid_Meas_Prof_L1B_Mie = 0_IntAuc
        Num_Invalid_Meas_Prof_L1B_Ray = 0_IntAuc
        Num_Invalid_Meas_Bins_L1B_Mie = 0_IntAuc
        Num_Invalid_Meas_Bins_L1B_Ray = 0_IntAuc

        print *,"L2BP_primary: filling L2B(1) SPH"
        ! allocate, initialise and fill the L2B SPH
        call Fill_L2BC_SPH(L2B, Num_L2B_BRCs, &
               lat_start, lat_stop, lon_start, lon_stop, &
               Sat_Track, M_Mie0, M_Rayleigh0, M_Meas0,  &
               Num_Valid_Mie_Profiles,        Num_Valid_Rayleigh_Profiles,   &
               Num_Clear_Mie_Profiles,        Num_Clear_Rayleigh_Profiles,   &
               Num_Cloud_Mie_Profiles,        Num_Cloud_Rayleigh_Profiles,   &
               Num_Mie_Prof_Warm_Pulses,      Num_Rayleigh_Prof_Warm_Pulses, &
               Num_Profiles_Surface_Mie,      Num_Profiles_Surface_Ray,      &
               Num_Valid_Obs_Prof_L1B_Mie,    Num_Valid_Obs_Prof_L1B_Ray,    &
               Num_Valid_Meas_Prof_L1B_Mie,   Num_Valid_Meas_Prof_L1B_Ray,   &
               Num_Valid_Obs_Bins_L1B_Mie,    Num_Valid_Obs_Bins_L1B_Ray,    &
               Num_Valid_Meas_Bins_L1B_Mie,   Num_Valid_Meas_Bins_L1B_Ray,   &
               Num_Invalid_Meas_Prof_L1B_Mie, Num_Invalid_Meas_Prof_L1B_Ray, &
               Num_Invalid_Meas_Prof_L2B_Mie, Num_Invalid_Meas_Prof_L2B_Ray, &
               Num_Invalid_Meas_Bins_L1B_Mie, Num_Invalid_Meas_Bins_L1B_Ray, &
               Num_Invalid_Meas_Bins_L2B_Mie, Num_Invalid_Meas_Bins_L2B_Ray, &
               Num_Valid_Obs_L2B_Mie,         Num_Valid_Obs_L2B_Ray,         &
               error_flag, &
               L2C_flag=.false.)

        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Fill_L2BC_SPH")
           call program_abort(error_flag,"Fill_L2BC_SPH")
        END IF
        
        N_Meas_to_write         = M_Meas0
        N_Obs_Mie_to_write      = M_Mie0
        N_Obs_Rayleigh_to_write = M_Rayleigh0
        
        print *,"=================================="
        print *,"nr of processed BRC's was: ",L2B_BRC
        print *,"=================================="
     
        ! Write out file
        print *,'L2BP_primary: Writing output'

        call WriteL2BCfile(L2B_BRC, L2B, N_Meas_to_write, &
                      N_Obs_Mie_to_write, N_Obs_Rayleigh_to_write, &
                      L2BCresultdir = L2BP_Settings%L2Bresultdir,&
                      L1Bfilename   = L2BP_Settings%L1Bfile%name, &
                      NWPfilename   = L2BP_Settings%NWPfile(AMD_file)%name, &
                      RBCfilename   = L2BP_Settings%RBCfilename, &
                      CLMfilename   = "[Undefined]", & ! TODO
                      CALfilename   = "[Undefined]", & ! TODO
                      ParamFilename = L2BP_Settings%L2BAuxPar_filename, &
                      error_flag    = error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted WriteL2BCfile")
           call program_abort(error_flag,"WriteL2BCfile")
        END IF

        call WriteProductList(L2B(1),filename_JobOrder,error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted WriteProductList")
           call program_abort(error_flag,"WriteProductList")
        END IF

        print *,'Done writing L2B file'

        ! free allocated memory when done with the complete input file
        call Delete_L1B_DataStructure(L1B)
        IF (associated(L2B)) THEN
           DO iBRC = 1, size(L2B) ! Num_BRC
              call Delete_L2BC_DataStructure(L2B(iBRC))
           ENDDO
        END IF

        deallocate(L2B)

        IF (associated(AMD)) THEN
           DO iAMD = 1, size(AMD) ! Num_BRC
              call Delete_AMD_DataStructure(AMD(iAMD))
           ENDDO
        END IF

        deallocate(AMD)
        
     end do AMD_file_loop

     call logmsg(log_progress,"Primary L2B processing finished")
     !  #]
  END IF ! do_primary_processing

  ! clean up, free allocated memory
  call Close_Modules()
  call aeolus_l2bp_unsetup(JobOrderData, L2BP_settings, RBC)
  !IF (error_flag .ne. no_error) THEN
  !   call logmsg(log_error,"aborted aeolus_l2bp_unsetup")
  !   call program_abort(error_flag,"aeolus_l2bp_unsetup")
  !END IF

  !  #]
  !  #[ Error handler
  goto 111

999 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert BRC counter to a 6 digit string")
  call program_abort(error_reading_file,"L2B_processor")

111 continue
  !  #]
  !  #[ Closing
  call inspect_luns_at_program_end(open_fileunit_found,lun_message)
  IF (open_fileunit_found) &
       call logmsg(log_warn,"Warning at end of L2B_Processor: "//&
               trim(lun_message)//". This looks like a programming mistake...")

  call logmsg(log_progress,"Finished L2B-Processor")
  !  #]
end program L2B_processor
