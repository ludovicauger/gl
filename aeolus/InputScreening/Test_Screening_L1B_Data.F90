program Test_Screening_L1B_Data
  !  #[ Documentation
  !     a test program for the screening_l1b_data module
  !     written by: J. de Kloe (KNMI)
  !     based on: ../L1B_file_handling/TestReadL1Bdata.F90
  !
  ! Modifications:
  !    08-Jun-2006  J. de Kloe  initial version
  !    28-Aug-2007  D. Tan      remove reference to obsolete routine
  !    04-Sep-2007  P. Poli     introduced L1B_Headers, change
  !                             L1B_DataType to L1B_BRC_DataType and
  !                             L1B_HDR_DataType
  !    16-Jan-2008  J. de Kloe  phase out integer kind i_
  !    12-Mar-2008  J. de Kloe  adapted to changed interface of 
  !                             DirectBinaryIO
  !    26-Sep-2008  J. de Kloe  phase out use of Verbosity module
  !    23-Oct-2008  J. de Kloe  adapted to changed InitWorkingdata call
  !    27-Oct-2008  J. de Kloe  adapted to new interface 
  !                             of Init_L1B_BRC_DataStructure
  !    22-Jun-2009  J. de Kloe  added workaround to allow reading
  !                             of old L1B fileformats
  !    22-Mar-2011  J. de Kloe  import get_N_Meas_Max from L1B_SPH
  !    23-Mar-2011  J. de Kloe  removed Allow_Old_L1B_FileFormats workaround
  !    24-Mar-2011  J. de Kloe  added a sanity check on N_Meas
  !    01-Sep-2011  J. de Kloe  adapted to interface changes
  !    21-Sep-2011  J. de Kloe  adapted to new grouping scheme
  !    22-Sep-2011  J. de Kloe  move AuxPar reading to before grouping 
  !                             because grouping now uses AuxPar inputs
  !    24-Nov-2011  J. de Kloe  adapted to l2b_pcd changes
  !    01-Dec-2011  J. de Kloe  adapted to workingdata changes
  !    26-Jan-2012  J. de Kloe  adapted to workingdata changes
  !    08-Mar-2012  J. de Kloe  adapted to l2b_pcd changes
  !    14-Nov-2012  J. de Kloe  remove unused use imports
  !    27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  !
  !  #]
  !  #[ Modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Init_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE L1B_SPH, only: get_N_Meas_Max
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar, &
                                      Delete_L2B_AuxPar
  USE Working_DataStructure, only: WorkingDataType,&
       InitWorkingData, DeleteWorkingData, AllocateMeasLevelData
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file

  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE screening_l1b_data, only: screen_l1b_data
  USE EE_CFI_DataTypes, only: IntAus !, IntAul
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_reading_file
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE logging, only: program_abort
  !  #]
  !  #[ variables
  implicit none

  integer            :: error_flag, nr_of_arguments
  character(len=256) :: L1B_Filename        ! without extension
  character(len=256) :: L2B_AuxPar_Filename ! with .EEF extension
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  TYPE(L2B_AuxPar_Type)          :: L2B_AuxPar
  TYPE(WorkingDataType)          :: WorkingData
  integer :: status
  integer :: N_meas
  integer :: m
  !  #]
  !  #[ program code

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 2) THEN
     print *,"Usage: Test_Screening_L1B_Data <L1B_Filename[without extension]>"
     print *,"                               <L2B_AuxPar_Filename[with extension]>"
     call program_abort(error_cmdline_options,"Test_Screening_L1B_Data")
  END IF

  ! get the L1B filename given on the commandline (without extension)
  call getarg_aeolus(1,L1B_Filename)

  ! get the L2B_AuxPar filename given on the commandline (with extension)
  call getarg_aeolus(2,L2B_AuxPar_Filename)

  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")  

  allocate(L1B(1),stat=status)
  if (status .ne. 0) call program_abort(error_flag,"allocation error")
  call Init_L1B_BRC_DataStructure(L1B(1))

  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  ! read all datablocks for DSR=1
  call ReadL1Bfile(L1B_Headers,L1B_Filename,error_flag, &
       L1B=L1B(1),ReadAll=.true.,which_DSR=1)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  N_meas = get_N_Meas_Max(L1B_Headers%SPH)
  if (N_meas .eq. -1) then
     call program_abort(error_reading_file,&
          'Test_Screening_L1B_Data:get_N_Meas_Max')
  end if

  ! init L2B_AuxPars module and datastruct
  call InitRead_L2B_AuxPar_fileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitRead_L2B_AuxPar_fileModule")

  call Init_L2B_AuxPar(L2B_AuxPar,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2B_AuxPar")

  ! read L2B_AuxPars
  call Read_L2B_AuxPar_file(L2B_AuxPar, L2B_AuxPar_Filename, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Read_L2B_AuxPar_file")

  !  print *,"initialising working arrays..."
  call InitWorkingData(WorkingData)

  call AllocateMeasLevelData(WorkingData, N_meas, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"AllocateMeasLevelData")

!  print *,"done initialising working arrays"

  print *,"N_meas = ",N_meas
!  print *,"N_meas = ",L1B%nr_of_measurements

  do m=1,N_meas
     WorkingData%Meas_Level_Data(m)%&
          Which_L1B_BRC = 1
     WorkingData%Meas_Level_Data(m)%&
          Which_L1B_Meas_within_this_BRC = int(m,IntAus)
  end do

  ! change this threshold to force a threshold passed message
  ! (for testing purposes)
  L2B_AuxPar%Data%Screening_Params%L1B_Screening_Params%&
       L1B_Obs_Screening_Params%L1B_Laser_Freq_Unlocked_Thresh = -1

  do m=1,N_meas
     call Screen_L1B_Data(L1B, WorkingData, m, &
                  L2B_AuxPar%Data%Screening_Params%L1B_Screening_Params,&
                  error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Screen_L1B_Data")
  end do

  call DeleteWorkingData(WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag, "DeleteWorkingData")
  call Delete_L2B_AuxPar(L2B_AuxPar)
  call Delete_L1B_BRC_DataStructure(L1B(1))
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  deallocate(L1B)
  !  #]
end program Test_Screening_L1B_Data
