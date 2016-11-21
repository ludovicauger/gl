program Test_Match_AMD
  !  #[ Description
  !        a test program for the match_nwp_module
  !     
  !     created 10-Nov-2006 by: J. de Kloe
  !        
  ! Modifications:
  !  23-Nov-2006 J. de Kloe  bugfix
  !  15-Mar-2007 J. de Kloe  remove unused routine from USE statement
  !  28-Aug-2007 D. Tan      remove references to obsolete routines
  !  03-Sep-2007 P. Poli     Introduced L1B_Headers
  !  04-Sep-2007 P. Poli     change L1B_DataType to L1B_BRC_DataType, 
  !                          change L2BC_DataType to L2BC_BRC_DataType
  !  03-Oct-2007 J. de Kloe  corrected an error string
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_
  !  12-Mar-2008 J. de Kloe  adapt to changed interface of DirectBinaryIO
  !  01-Oct-2008 J. de Kloe  remove a no longer used workaround
  !  23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  !  27-Oct-2008 J. de Kloe  adapted to new interface of 
  !                          Init_L1B_BRC_DataStructure
  !  08-Dec-2008 J. de Kloe  added standalone_version switch
  !                          to Copy_JobOrderData_Items
  !  31-Mar-2010 J. de Kloe  changed parameters in call 
  !                          to Copy_L1B_fields2WorkingArrays()
  !  22-Mar-2011 J. de Kloe  import get_N_Meas_Max from L1B_SPH
  !  24-Mar-2011 J. de Kloe  added a sanity check on N_Meas
  !  28-Mar-2011 J. de Kloe  adapt to changed datasetdescriptor interface
  !  22-Jun-2011 J. de Kloe  add TaskName parameter to ReadJobOrderFile()
  !  29-Aug-2011 J. de Kloe  implemented BRC grouping
  !  01-Sep-2011 J. de Kloe  adapted to interface changes
  !  13-Sep-2011 J. de Kloe  adapted to interface changes
  !  24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  !  01-Dec-2011 J. de Kloe  adapted to workingdata changes
  !  12-Jan-2012 J. de Kloe  adapted to workingdata changes
  !  26-Jan-2012 J. de Kloe  adapted to workingdata changes
  !  14-Nov-2012 J. de Kloe  remove unused use imports
  !  27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !  03-Jun-2015 J. de Kloe  remove last few verbosity switches
  !  07-Jul-2015 J. de Kloe  small bugfix in reading of L1B file
  !
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Match_AMD_Module, only: Find_Matching_AMD_Profile
  USE L2B_Proc_Settings, only: L2BP_Settings_type, &
                               Init_L2B_Proc_Settings, &
                               Delete_L2B_Proc_Settings, &
                               Set_Derived_L2B_Proc_Settings, &
                               Print_L2B_Proc_Settings, &
                               Get_JobOrderName_from_CmdLine, &
                               Get_Additional_Cmdline_Options, &
                               Print_L2B_Proc_Settings, &
                               Copy_JobOrderData_Items
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file
  USE L2B_AuxPar_DataStructure, only: Init_L2B_AuxPar, L2B_AuxPar_Type, &
                                      Print_L2B_AuxPar,  Delete_L2B_AuxPar
  USE ReadL1Bdata, only: InitReadL1BfileModule, ReadL1Bfile
  USE ReadJobOrderData, only: ReadJobOrderFile
  USE JobOrder_DataStructure, only: JobOrderData_type, Print_JobOrderData, &
                                    Init_JobOrderData, Delete_JobOrderData
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Delete_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Init_L1B_HDR_DataStructure
  USE L1B_SPH, only: get_N_Meas_Max
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure
  USE ReadAMDdata, only: InitReadAMDfileModule, Load_All_AMD_Profiles
  USE EE_CFI_Datatypes, only: FAdoxy ! IntAuc, IntAul, IntAus, 
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
                                   DeleteWorkingData, AllocateMeasLevelData
  USE DataSetDescriptor, only: get_nr_of_dataset_records

  ! support modules
  USE Logging, only: init_logging, &
                     logmsg,log_debug,log_progress,log_error
                     ! log_info,log_warn,

  USE ErrorHandler, only: no_error, error_allocate, error_reading_file
  ! request_program_to_stop,&
  USE logging, only: program_abort, catch_error
  USE AeolusConstants, only: software_TaskName_L2BP, N_range_gates

  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  integer :: error_flag, TaskNumber, iBRC, Num_BRC, iAMD
  integer :: AllocStatus, max_num_meas_per_BRC, nmeas_this_brc
  integer :: which_AMD_DSR, imeas, r
  integer :: m, total_num_L1B_meas_to_process, current_meas
  integer :: AMD_DSR_for_dummy_matchup
  character(len=30)       :: iBRC_txt
  logical :: ReadCal, ReadMieCorePars
 
  ! a structure to hold the JobOrder settings
  TYPE(JobOrderData_type) :: JobOrderData
  character(len=256)      :: filename_JobOrder

  ! a structure to hold all processor settings
  TYPE(L2BP_Settings_type) :: L2BP_Settings
  ! a struct to hold the necessary input data for the processor
  TYPE(L1B_BRC_DataType), dimension(:), pointer    :: L1B
  TYPE(L1B_HDR_DataType)                           :: L1B_Headers
  ! a struct to hold all NWP data
  TYPE(AMD_BRC_DataType), dimension(:), pointer :: AMD
  TYPE(AMD_HDR_DataType)                        :: AMD_Headers
  ! the local working datastructure to store temporary processing results
  TYPE(WorkingDataType) :: WorkingData
  !  #]
  !  #[ Program code

  ! init
  error_flag = no_error
  nullify(AMD)

  call logmsg(log_progress,"Starting Test_Match_NWP")

  call Init_L2B_Proc_Settings(L2BP_Settings,error_flag)
  IF (error_flag .ne.  no_error) THEN
     call logmsg(log_error,"aborted Init_L2B_Proc_Settings")
     call program_abort(error_flag,"Init_L2B_Proc_Settings")
  END IF

  !  #[ read the JobOrder file

  call Get_JobOrderName_from_CmdLine(filename_JobOrder,error_flag)
  IF (error_flag .ne.  no_error) THEN
     call logmsg(log_progress,"Reading JobOrder from the commandline failed")
     call program_abort(error_flag,"Get_JobOrderName_from_CmdLine")
  END IF

  print *,"Reading JobOrder file: ",trim(filename_JobOrder)
  ! initialise the JobOrder datastructure
  call Init_JobOrderData(JobOrderData)
  ! load the JobOrder file
  call ReadJobOrderFile(JobOrderData,filename_JobOrder,&
                        software_TaskName_L2BP, TaskNumber,error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_progress,"Loading Joborder file: "//&
                 trim(filename_JobOrder)//" failed")
     call program_abort(error_flag,"ReadJobOrderFile")
  END IF
  call logmsg(log_progress,"Joborder file: "//&
              trim(filename_JobOrder)//" loaded")

  ! copy items from the JobOrderData to the variables in the
  ! L2B_Proc_Settings module, so the test program will use them
  call Copy_JobOrderData_Items(JobOrderData,L2BP_Settings,&
                               standalone_version=.true.,&
                               error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Copy_JobOrderData_Items")

  !  #]

  !  #[ read the AuxPar file
  call Init_L2B_AuxPar(L2BP_Settings%L2B_AuxPar,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2B_AuxPar")
     
  ! load the L2BAuxPar input file
  call InitRead_L2B_AuxPar_fileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitRead_L2B_AuxPar_fileModule")
  call Read_L2B_AuxPar_file(L2BP_Settings%L2B_AuxPar, &
                            L2BP_Settings%L2BAuxParfile%name,error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_progress,"loading L2B_AuxPar file: "//&
              trim(L2BP_Settings%L2BAuxParfile%name)//" failed")
     call program_abort(error_flag,"Read_L2B_AuxPar_file")
  END IF

  call logmsg(log_progress,"L2B_AuxPar file: "//&
              trim(L2BP_Settings%L2BAuxParfile%name)//" loaded")
  !  #]

  ! print the settings defined in Set_L2B_Proc_Settings
  ! and any changes added to them by the command line options
  !call Print_L2B_Proc_Settings(L2BP_Settings,"L2BP_Settings",error_flag)

  !call Init_Logging("DEBUG","NOOP",error_flag)
  call Init_Logging(L2BP_Settings%Stdout_Log_Level,&
                    L2BP_Settings%Stderr_Log_Level,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  call InitReadAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAMDfileModule")

  ! Initialize reading of L1B file (EE-format)
  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  ! initialise the L1B datastructure, but do not yet allocate its 
  ! substructures, that is only possible after reading the L1B_SPH
  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted Init_L1B_HDR_DataStructure")
     call program_abort(error_flag,"Init_L1B_HDR_DataStructure")
  END IF

  ! read the headers of the L1B file. This is needed to get
  ! the Num_BRC value before entering the BRC loop
  ! (doing this outside the loop is required if you wish
  !  to parallelise this loop on a supercomputer!)
  call ReadL1Bfile(L1B_Headers, L2BP_Settings%L1Bfile%name, error_flag, &
                   ReadHeaders=.true.)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted ReadL1Bfile")
     call program_abort(error_flag,"ReadL1Bfile")
  END IF

  ! Set the number of BRCs
  Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)

  ! allocate L1B structure array
  allocate(L1B(Num_BRC),stat=AllocStatus)
  IF (AllocStatus .ne. 0) THEN
     error_flag = error_allocate
     call logmsg(log_error,"Test_Match_AMD_Module: Allocation problem"//&
                 " could not get memory to allocate: L1B(Num_BRC)")
     call program_abort(error_flag,"Test_Match_AMD_Module")
  END IF

  ! import all L1B BRCs
  max_num_meas_per_BRC  = 0
  total_num_L1B_meas_to_process = 0
  ReadCal = .true.
  ReadMieCorePars = .true.
  brc_loop_L1B: DO iBRC=1,Num_BRC
     !  #[
     write(iBRC_txt,*,err=999) iBRC
     call logmsg(log_debug,"loading L1B BRC nr.: "//&
                 trim(adjustl(iBRC_txt)))

     call Init_L1B_BRC_DataStructure(L1B(iBRC))

     if (iBRC .gt. 1) then
        ReadCal = .false.
        ReadMieCorePars = .false.
     end if
     
     call ReadL1Bfile(L1B_Headers, L2BP_Settings%L1Bfile%name, error_flag, &
          L1B = L1B(iBRC), Which_DSR =  iBRC, &
          ReadHeaders=.false., ReadGeoloc=.true., ReadPCD=.true., & 
          ReadGWD=.true., ReadMeas=.true., ReadUS=.true., ReadWV=.true., &
          ReadCal=ReadCal, ReadMieCorePars=ReadMieCorePars)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadL1Bfile")
     
     ! determine max nr of meas in this file
     nmeas_this_brc = size(L1B(iBRC)%Geoloc_ADS%Meas_Geoloc)
     if (nmeas_this_brc .gt. max_num_meas_per_BRC) then
        max_num_meas_per_BRC = nmeas_this_brc
     end if

     total_num_L1B_meas_to_process = &
          total_num_L1B_meas_to_process + nmeas_this_brc

     call logmsg(log_progress," loaded dsr "//trim(adjustl(iBRC_txt))//&
          " from L1B file: "//trim(L2BP_Settings%L1Bfile%name))     
     !  #]
  end DO brc_loop_L1B

  print *,"total_num_L1B_meas_to_process = ",total_num_L1B_meas_to_process

  ! load all AMD profiles into an array of raw profiles
  call Load_All_AMD_Profiles(L2BP_Settings%NWPfile(1)%name,AMD_Headers,&
                             AMD,error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted Load_All_AMD_Profiles")
     call program_abort(error_flag,"Load_All_AMD_Profiles")
  END IF

  ! initialise the WorkingData structure (substructures not yet allocated)
  call InitWorkingData(WorkingData)

  call AllocateMeasLevelData(WorkingData, &
                             total_num_L1B_meas_to_process,error_flag)
  call catch_error(error_flag,"AllocateMeasLevelData")

  print *,"done initialising Working arrays"

  current_meas = 0
  brc_loop1: do iBRC = 1,Num_BRC
     !  #[ copy L1B geolocation data to WorkingData
     meas_loop: DO imeas = 1, L1B(iBRC)%PCD_ADS%nmeas
        ! accumulating counter over all BRCs to be processed
        current_meas = current_meas+1
        
        ! store group properties
        WorkingData%Meas_Level_Data(current_meas)%&
             Which_L1B_BRC                       = iBRC
        WorkingData%Meas_Level_Data(current_meas)%&
             Which_L1B_Meas_within_this_BRC      = imeas
        
        ! this one moved to main/l2bp_module.F90 and therefore
        ! we cannot use it from here since this gives a circular
        ! dependency problem

        !call Copy_L1B_fields_to_WorkingData(L1B(ibrc), &
        !                  WorkingData%Meas_level_data(m), &
        !                  imeas_l1b, ibrc, error_flag)

        ! as alternative, do som manual copying
        WorkingData%Meas_Level_Data(current_meas)%&
             meas_centroid_datetime = &
             L1B(iBRC)%Geoloc_ADS%Meas_AOCS(imeas)%meas_centroid_datetime
        
        rangegate_loop: DO r=1,N_range_gates
           ! copy lat,lon taking the scaling 1.e-6 into account
           WorkingData%Meas_Level_Data(current_meas)%&
                RayleighMeas%RangeGate(r)%lat = &       ! [deg]
                L1B(iBRC)%Geoloc_ADS%Meas_Geoloc(imeas)%&
                Rayleigh_Rangebin_Geoloc(r+1)%lat_of_height_bin * 1.e-6_FAdoxy
           
           WorkingData%Meas_Level_Data(current_meas)%&
                RayleighMeas%RangeGate(r)%lon = &       ! [deg]
                L1B(iBRC)%Geoloc_ADS%Meas_Geoloc(imeas)%&
                Rayleigh_Rangebin_Geoloc(r+1)%lon_of_height_bin * 1.e-6_FAdoxy

           ! copy lat,lon taking the scaling 1.e-6 into account
           WorkingData%Meas_Level_Data(current_meas)%&
                MieMeas%RangeGate(r)%lat = &       ! [deg]
                L1B(iBRC)%Geoloc_ADS%Meas_Geoloc(imeas)%&
                Mie_Rangebin_Geoloc(r+1)%lat_of_height_bin * 1.e-6_FAdoxy
           
           WorkingData%Meas_Level_Data(current_meas)%&
                MieMeas%RangeGate(r)%lon = &       ! [deg]
                L1B(iBRC)%Geoloc_ADS%Meas_Geoloc(imeas)%&
                Mie_Rangebin_Geoloc(r+1)%lon_of_height_bin * 1.e-6_FAdoxy

        end DO rangegate_loop

     end DO meas_loop
     !  #]
  end do brc_loop1

  ! do_matching to select the proper AMD struct
  ! remark: the result may be: which_AMD_DSR=-1 
  !         when no suitable profile was found !
  
  meas_loop2: do m=1,size(WorkingData%Meas_Level_Data)
     AMD_DSR_for_dummy_matchup = &
          WorkingData%Meas_Level_Data(m)%Which_L1B_BRC

     call Find_Matching_AMD_Profile(AMD,WorkingData%Meas_Level_Data(m),&
          L2BP_Settings%L2B_AuxPar%Data%WVM_Params%AMD_Matchup_Params,&
          which_AMD_DSR, error_flag, AMD_DSR_for_dummy_matchup)
     call catch_error(error_flag, "Find_Matching_AMD_Profile")
     
     print *,"Overal measurement counter: ",m,&
          " selected AMD profile nr.: ",which_AMD_DSR
  end do meas_loop2

  print *,"=================================="
  print *,"nr of processed BRC's was: ",Num_BRC
  print *,"=================================="
  
  ! clean up, free allocated memory

  call DeleteWorkingData(WorkingData, error_flag)
  call catch_error(error_flag, "DeleteWorkingData")
  
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  IF (associated(L1B)) THEN
     brc_loop2_L1B: DO iBRC=1,size(L1B)
        call Delete_L1B_BRC_DataStructure(L1B(iBRC))
     end DO brc_loop2_L1B
     deallocate(L1B)
  END IF

  IF (associated(AMD)) THEN
     DO iAMD = 1, size(AMD) ! Num_BRC
        call Delete_AMD_BRC_DataStructure(AMD(iAMD))
     ENDDO
     deallocate(AMD)
  END IF
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  call Delete_L2B_Proc_Settings(L2BP_Settings)
  call Delete_JobOrderData(JobOrderData)

  call logmsg(log_progress,"Finished Test_Match_AMD_Module")
  !  #]
  !  #[ Error handlers
goto 111

999 call logmsg(log_error,"Error in Test_Match_AMD_Module: "//&
                "Could not convert BRC counter to a string")
  call program_abort(error_reading_file,"Test_Match_AMD_Module")
  ! note: this abort call contains a stop 1 command and will stop the program

111 continue

  !  #]
end program Test_Match_AMD
