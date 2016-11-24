program TestBRCgrouping
  !  #[ Documentation
  !
  !     This testprogram demonstrates how the grouping
  !     algorithm can be applied.
  !     It reads a L1B product file, and tries to combine
  !     the measurement level data into groups according to certain
  !     criteria.
  !     The grouping is printed to stdout to allow inspection.
  !     The tool takes a JobOrder file as input and the switches
  !     that control the algorithms implememted here are imported
  !     from the L2B AuxPar settings file.
  !
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  !  22-Jun-2011 J. de Kloe  initial version 
  !                          (based on TestReadAndWriteL1Bdata.F90)
  !  30-Jun-2011 J. de Kloe  implemented find_grouping_possibilities,
  !                          and check_if_merge_is_possible and friends
  !  20-Jul-2011 J. de Kloe  adapt to both possible latlon-handlers
  !  24-Aug-2011 J. de Kloe  moved grouping algorithm to a separate
  !                          module called BrcGrouping
  !  31-Aug-2011 J. de Kloe  remove the L1S file writing code
  !  31-Aug-2011 J. de Kloe  remove ThinLayer interfacing code
  !  03-Nov-2011 J. de Kloe  remove softwareversion workarounds
  !  08-Dec-2011 J. de Kloe  adapted to restructured brcgrouping module
  !  11-jan-2012 J. de Kloe  disable Copy_L1B_fields_to_WorkingData
  !  26-Jan-2012 J. de Kloe  adapted to workingdata changes
  !  27-Feb-2012 J. de Kloe  cleanup L2B_AuxPar usage
  !  20-Mar-2012 J. de Kloe  rename from CreateSuperBRCs to TestBRCgrouping
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !  10-Jun-2015 J. de Kloe  small adaptation of cmdline arg handling
  !  07-Jul-2015 J. de Kloe  bugfix in L1B file handling
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure, &
       AsciiWrite_L1B_BRC_DataStruct, AsciiWrite_L1B_HDR_DataStruct
  USE L1B_Geoloc_ADS, only: Meas_Geolocation_type, Print_L1B_Geoloc_ADS
  USE L1B_SPH, only: get_N_Meas_Max
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Delete_L2B_AuxPar
  !       grouping_method_classic, grouping_method_advanced
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file
  USE EE_CFI_Datatypes, only: FAdoxy, missing_IntAl, missing_real
  ! missing_indicator_FAdoxy, &
  USE BrcGrouping, only: meas_group_type, init_meas_grouping, &
       find_grouping_possibilities_Mie, find_grouping_possibilities_Ray, &
       delete_group_definitions_Mie, delete_group_definitions_Rayl, &
       get_next_Mie_group, get_next_Rayleigh_group
       !Mie_channel, Rayleigh_channel
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
       AllocateMeasLevelData, DeleteWorkingData

  ! support modules
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          request_program_to_stop
  USE Compiler_Features, only: iargc_aeolus, getarg_aeolus, bs
  USE Logging, only: Init_Logging, logmsg, log_info, log_progress,&
       Close_Logging, start_buffering_logmsgs, &
       stop_buffering_logmsgs, program_abort
  !    log_debug, log_error, log_warn,  
  USE AeolusConstants, only: N_range_gates ! software_TaskName_SBRC, 
  USE latlon_handling, only: get_distance
  !  #]
  !  #[ variables
  implicit none
  integer  :: error_flag
  integer  :: iBRC, Num_BRC, R
  integer  :: current_meas, imeas
  integer  :: total_num_L1B_meas_to_process
  integer  :: AllocStatus
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  TYPE(L2B_AuxPar_type) :: L2B_AuxPar
  TYPE(WorkingDataType) :: WorkingData
  character(len=256)      :: filename_auxpar
  character(len=256)      :: filename_L1B
  type(meas_group_type), pointer :: meas_group_Mie
  type(meas_group_type), pointer :: meas_group_Rayleigh
  integer :: mie_group_count, rayleigh_group_count
  integer :: nr_of_arguments
  logical :: ReadCal, ReadMieCorePars
  !  #]
  !  #[ program code

  !  #[ initialisations
  error_flag = no_error
  filename_auxpar(:) = ' '
  filename_L1B(:) = ' '

  ! set the logging levels
  call Init_Logging("DEBUG", "NOOP", error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  call logmsg(log_progress,"Starting test program: TestBRCgrouping")

  ! initialise the module L1B read and write modules
  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  !  #]
  !  #[ commandline handling
  nr_of_arguments = iargc_aeolus()

  IF (nr_of_arguments .lt. 1) THEN
     call print_usage
     call program_abort(error_cmdline_options,'TestBRCgrouping')
  END IF

  ! get the input L1B filename
  call getarg_aeolus(1,filename_L1B)

  if (trim(filename_L1B) .eq. '-h') then
     call print_usage
     call program_abort(request_program_to_stop,'TestBRCgrouping')
  end if

  IF (nr_of_arguments .lt. 2) THEN
     call print_usage
     call program_abort(error_cmdline_options,'TestBRCgrouping')
  END IF

  ! get the L2B auxpar filename                                        
  call getarg_aeolus(2,filename_auxpar)

  !  #]
  !  #[ read the AuxPar file
  
  ! load the L2BAuxPar input file
  call InitRead_L2B_AuxPar_fileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitRead_L2B_AuxPar_fileModule")
  
  call logmsg(log_info,"Reading L2B_AuxPar file: "//&
       trim(filename_auxpar))
  
  call Read_L2B_AuxPar_file(L2B_AuxPar, filename_auxpar, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Read_L2B_AuxPar_file")

  call logmsg(log_progress,"L2B_AuxPar file: "//&
              trim(filename_auxpar)//" loaded")
  !  #]

  ! initialise the module and the header datastructure
  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")  

  ! read the headers to retrieve the nr of BRC's in the file
  call ReadL1Bfile(L1B_Headers, trim(filename_L1B), &
                   error_flag, ReadHeaders=.true.)!,&
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  ! Set the number of BRCs
  Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
  print *,"This L1B file contains: ",Num_BRC," BRC's"

  allocate(L1B(Num_BRC), stat=AllocStatus)
  if (AllocStatus .ne. 0) call program_abort(error_flag,"allocation problem")

  ReadMieCorePars = .true.
  ReadCal = .true.
  
  ! loop over the BRCs and read them from the file 
  total_num_L1B_meas_to_process = 0
  brc_loop: DO iBRC=1, Num_BRC
     !  #[

     ! this call initialises an empty datastructure
     ! and nullifies all pointers in it (actual allocation is done
     ! inside ReadL1Bfile below)
     call Init_L1B_BRC_DataStructure(L1B(iBRC))

     if (iBRC .gt. 1) then
        ReadMieCorePars = .false.
        ReadCal = .false.
     end if
     
     ! read all datablocks
     print *,"Reading L1B file, BRC = ",iBRC
     call ReadL1Bfile(L1B_Headers, trim(filename_L1B), &
                      error_flag, &
                      L1B             = L1B(iBRC),      &
                      Which_DSR       = iBRC,           &
                      ReadHeaders     = .false.,        &
                      ReadGeoloc      = .true., &
                      ReadPCD         = .true., &
                      ReadGWD         = .true., &
                      ReadMeas        = .true., &
                      ReadMieCorePars = ReadMieCorePars, &
                      ReadCal         = ReadCal, &
                      ReadUS          = .true., &
                      ReadWV          = .true.   )
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadL1Bfile")

     total_num_L1B_meas_to_process = &
          total_num_L1B_meas_to_process + L1B(iBRC)%PCD_ADS%nmeas

     !  #]
  END DO brc_loop

  call InitWorkingData(WorkingData)

  call AllocateMeasLevelData(WorkingData, total_num_L1B_meas_to_process, &
                             error_flag)

  current_meas = 0
  brc_loop_L1B_2: DO iBRC=1, num_BRC
     !  #[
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

!        call Copy_L1B_fields_to_WorkingData(&
!                     L1B(iBRC), & ! source
!                     WorkingData%Meas_Level_Data(current_meas),& ! destination
!                     imeas, ibrc, error_flag) 
!        if (error_flag .ne. no_error) then
!           call logmsg(log_error,"aborted Copy_L1B_fields_to_WorkingData")
!           call program_abort(error_flag,"Copy_L1B_fields_to_WorkingData")
!        end if

        ! as alternative, do som manual copying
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
  END DO brc_loop_L1B_2

  call init_meas_grouping(L2B_AuxPar%Data%WVM_Params%brc_grouping_params,&
                          error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"init_meas_grouping")

  call find_grouping_possibilities_Mie(WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"find_grouping_possibilities_Mie")

  call find_grouping_possibilities_Ray(WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"find_grouping_possibilities_Rayl")

  ! loop over the groups as test
  mie_group_count = 0
  call get_next_Mie_group(meas_group_Mie)
  mie_group_loop: do while (associated(meas_group_Mie))
     mie_group_count = mie_group_count+1
     print *,"Mie group: ",mie_group_count
     print *,'first_Meas: ',meas_group_Mie%first_Meas,&
          ' last_Meas: ', meas_group_Mie%last_Meas
     call get_next_Mie_group(meas_group_Mie)
  end do mie_group_loop

  rayleigh_group_count = 0
  call get_next_Rayleigh_group(meas_group_Rayleigh)
  rayl_group_loop: do while (associated(meas_group_Rayleigh))
     rayleigh_group_count = rayleigh_group_count+1
     print *,"Rayleigh group: ",rayleigh_group_count
     print *,'first_Meas: ',meas_group_Rayleigh%first_Meas,&
          ' last_Meas: ',meas_group_Rayleigh%last_Meas
     call get_next_Rayleigh_group(meas_group_Rayleigh)
  end do rayl_group_loop

  ! clean up
  brc_loop4: DO iBRC=1, Num_BRC
     print *,"Deleting L1B binary datasets for BRC ",iBRC
     call Delete_L1B_BRC_DataStructure(L1B(iBRC))     
  end DO brc_loop4
  deallocate(L1B)

  print *,"Deleting L1B Header datastructure"
  call Delete_L1B_HDR_DataStructure(L1B_Headers)

  call Delete_L2B_AuxPar(L2B_AuxPar)

  ! clean merge results
  call delete_group_definitions_Mie()
  call delete_group_definitions_Rayl()

  call DeleteWorkingData(WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"DeleteWorkingData")

  call Close_Logging()

  !  #] end of the main program
contains
  !---------------------
  subroutine print_usage
    !  #[
    ! local variables
    character(len=256) :: executable_name, arg0, exe_path

    call getarg_aeolus(0,arg0)
    call Split_path_and_filename(arg0,exe_path,executable_name)
    
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,trim(executable_name)//" "//bs
    print *,"       <L1B filename[without extension]> "//bs
    print *,"       <L2B_AuxPar filename> "
    print *,"============================================"

  end subroutine print_usage
    !  #]
  !---------------------
end program TestBRCgrouping
