program Test_Screening_AMD_Data
  !  #[ Documentation
  !     a test program for the screening_amd_data module
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  ! 28-Nov-2011  J. de Kloe  initial version
  ! 01-Dec-2011  J. de Kloe  adapted to workingdata changes
  ! 08-Mar-2012  J. de Kloe  adapted to interface changes
  ! 14-Nov-2012  J. de Kloe  remove unused use imports
  ! 27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  ! 13-Nov-2014  M. Rennie   Now reads in Aux_par AMD screening params
  !                          and calls updated Screen_AMD_data
  ! 22-Aug-2016  M. Rennie   Fix issue for checking if nadir/off-nadir available
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure
  USE L2B_AMD_PCD_ADS, only: L2B_AMD_Screening_type, &
       Init_L2B_AMD_Screening
  USE Working_DataStructure, only: WorkingDataType,&
       InitWorkingData, DeleteWorkingData, AllocateAMDinputScreening
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar, &
                                      Delete_L2B_AuxPar
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file

  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE screening_amd_data, only: screen_amd_data

  USE Logging, only: logmsg,log_error,program_abort 
  ! log_warn,log_debug,log_info,log_progress,
  USE EE_CFI_Datatypes, only: IntAl, GetIntAl ! intAus, 
  USE ErrorHandler, only: no_error, error_cmdline_options
  !                        error_reading_file
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  !  #]
  !  #[ variables
  implicit none

  integer            :: error_flag, nr_of_arguments
  character(len=256) :: AMD_Filename        ! without extension
  character(len=256) :: L2B_AuxPar_Filename ! with .EEF extension
  TYPE(AMD_HDR_DataType) :: AMD_Headers
  TYPE(AMD_BRC_DataType), dimension(:), pointer :: AMD
  TYPE(L2B_AuxPar_Type)          :: L2B_AuxPar
  TYPE(WorkingDataType)          :: WorkingData
  integer :: status
  integer :: nr_of_AMD_profiles
  integer :: i, Num_Model_Layers
  integer(IntAl) :: Temp_Num_AMD_BRC_DS1, Temp_Num_AMD_BRC_DS2
  integer :: DSR_info(3)
  !  #]
  !  #[ program code

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 2) THEN
     print *,"Usage: Test_Screening_AMD_Data <AMD_Filename[without extension]>"
     print *,"                               <L2B_AuxPar_Filename[with extension]>"
     call program_abort(error_cmdline_options,"Test_Screening_AMD_Data")
  END IF

  ! get the AMD filename given on the commandline (without extension)
  call getarg_aeolus(1,AMD_Filename)

  ! get the L2B_AuxPar filename given on the commandline (with extension)
  call getarg_aeolus(2,L2B_AuxPar_Filename)

  call InitReadAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  call InitWorkingData(WorkingData)

  !  print *,"done initialising working arrays"

  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")

  ! read the headers of the AMD file.
  call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                   Which_DSR =  1, ReadHeaders=.true.)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted ReadAMDfile")
     call program_abort(error_flag,"ReadAMDfile")
  END IF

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

  ! Set the number of AMD BRCs

  ! retrieve number of off-nadir profiles
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1, &
                Temp_Num_AMD_BRC_DS1, error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"conversion error for "//&
          "AMD_Headers%SPH%Num_Records_in_DS1; "//&
          "Aborted aeolus_l2bp_import_AMD_Headers")
     call program_abort(error_flag,"GetIntAl")
  END IF
  ! retrieve number of nadir profiles
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2, &
                Temp_Num_AMD_BRC_DS2, error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"conversion error for "//&
          "AMD_Headers%SPH%Num_Records_in_DS2; "//&
          "Aborted aeolus_l2bp_import_AMD_Headers")
     call program_abort(error_flag,"GetIntAl")
  END IF

  ! For allocation purposes, use the larger value
  nr_of_AMD_profiles = max( int(Temp_Num_AMD_BRC_DS1), &
                            int(Temp_Num_AMD_BRC_DS2)  )

  print *,"TEST: nr_of_AMD_profiles = ",nr_of_AMD_profiles
  print *,"TEST: Temp_Num_AMD_BRC_DS1 = ",Temp_Num_AMD_BRC_DS1
  print *,"TEST: Temp_Num_AMD_BRC_DS2 = ",Temp_Num_AMD_BRC_DS2

  ! note that each AMD structure actually may hold 2 profiles,
  ! one for off-nadir and one for nadir!
  allocate(AMD(nr_of_AMD_profiles),stat=status)
  if (status .ne. 0) call program_abort(error_flag,"allocation error")

  call AllocateAMDinputScreening(WorkingData,nr_of_AMD_profiles,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"AllocateAMDinputScreening")

  ! fill DSR_info
  DSR_info(1)=nr_of_AMD_profiles
  DSR_info(2)=Temp_Num_AMD_BRC_DS1
  DSR_info(3)=Temp_Num_AMD_BRC_DS2

  do i=1,nr_of_AMD_profiles
     ! init this AMD DSR
     Num_Model_Layers = 0 ! For initialization purposes
     call Init_AMD_BRC_DataStructure(AMD(i), Num_Model_Layers, error_flag)

     ! read this AMD DSR from off-nadir provided within range
     IF ( i .le. Temp_Num_AMD_BRC_DS1 ) THEN
        call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
             AMD = AMD(i), &
             Which_DSR = i,  &
             ReadHeaders=.false.,         &
             ReadGeoloc_offnadir=.true., &
             ReadGeoloc_nadir=.false.,    & 
             ReadMet_offnadir=.true.   , &
             ReadMet_nadir=.false.     )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile off-nadir")

     END IF
   
 
     ! read this AMD DSR from nadir provided within range
     IF ( i .le. Temp_Num_AMD_BRC_DS2 ) THEN
        call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
             AMD = AMD(i), &
             Which_DSR = i,  &
             ReadHeaders=.false.,         &
             ReadGeoloc_offnadir=.false., &
             ReadGeoloc_nadir=.true.,    & 
             ReadMet_offnadir=.false.   , &
             ReadMet_nadir=.true.     )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile nadir")

     END IF

     print *, 'TEST: i',i

     ! call the the AMD screening
     call Screen_AMD_Data(AMD(i), AMD_Headers, &
                          L2B_AuxPar%Data%Screening_Params%L2B_AMD_Screening_Params, &
                          WorkingData%AMD_InputScreening(i), i, DSR_info, error_flag)

  end do

  ! clean up
  call DeleteWorkingData(WorkingData, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"DeleteWorkingData")

  IF (associated(AMD)) THEN
     DO i = 1, size(AMD)
        call Delete_AMD_BRC_DataStructure(AMD(i))
     ENDDO
     deallocate(AMD)
  END IF
  call Delete_AMD_HDR_DataStructure(AMD_Headers)
  call Delete_L2B_AuxPar(L2B_AuxPar)

  !  #]
end program Test_Screening_AMD_Data
