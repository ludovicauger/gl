program TestReadL1Bdata
  !  #[ Documentation
  !     a test program for the ReadL1Bdata module
  !     written by: J. de Kloe (KNMI)
  !
  !     Modifications:
  !        01-Sep-2005  D. Tan      Upgrade to DLR v1.2 TDS.
  !        28-Sep-2005  P. Poli     Compatibility with NAGware Fortran 
  !                                 compile (f95)
  !        26-Oct-2005  J. de Kloe  added test for allocation of working arrays
  !        12-May-2006  D. Tan      Null use of ParKind1 module
  !        23-Nov-2006  J. de Kloe  added loop to read all BRC's in the file
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_DataType, Init_L1B_DataStructure, &
                               Delete_L1B_DataStructure, &
                               Init_L1B_Working_Arrays, &
                               Delete_L1B_Working_Arrays,&
                               Empty_L1B_BinaryDatasets
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport
  USE Numerics, only: i_
  USE ErrorHandler, only: no_error, program_abort, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  !  #]
  !  #[ variables
  implicit none
  integer(i_) :: error_flag, nr_of_arguments
  integer(i_) :: iBRC, Num_BRC
  character(len=256) :: filename ! without extension
  TYPE(L1B_DataType) :: L1B

  ! local variables
  integer(i_) :: N_meas
  integer(i_) :: N_range_gates
  !  #]
  !  #[ program code
  call Init_L1B_DataStructure(L1B, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_DataStructure")  

  call InitReadL1BfileModule(error_flag)!,ChoosenVerbosity=VerbosityReport)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 1) THEN
     print *,"Usage: TestReadL1Bdata <filename[without extension]>"
     call program_abort(error_cmdline_options,"TestReadL1Bdata")
  END IF

  call getarg_aeolus(1,filename)
!  filename = "AE_TEST_ALD_U_N_1B_20071002T000027892_000252016_000000_0000"
!  filename = "AE_TEST_ALD_U_N_1B_20071002T000000049_000252022_000000_0000"

  ! read the headers to retrieve the nr of BRC's in the file
  call ReadL1Bfile(L1B, filename, error_flag, ReadHeaders=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  ! Set the number of BRCs
  Num_BRC = L1B%SPH%Geolocation_DSD%nr_of_dataset_records

  print *,"This L1B file contains: ",Num_BRC," BRC's"
  ! loop over all BRCs in the file
  brc_loop: DO iBRC=1,Num_BRC
     !  #[
     ! read all datablocks, except the PCD ADS because the reading of that
     ! one still has a problem (data does not correspond to format given
     ! in the L1B_iodd documentation)
     print *,"Reading L1B file, BRC = ",iBRC
     call ReadL1Bfile(L1B, filename,error_flag, Which_DSR=iBRC, &
          ReadHeaders=.false., ReadGeoloc=.true., ReadPCD=.true., & 
          ReadGWD=.true., ReadMeas=.true., ReadUS=.true., ReadWV=.true., &
          ReadCal=.true.)
     !     ReadAll=.true., ReadPCD=.false.)
     IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

     print *,"initialising L1B Working arrays..."
     N_meas = L1B%SPH%N_Meas_Max
     N_range_gates = 24
     call Init_L1B_Working_Arrays(L1B, N_meas, N_range_gates, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_L1B_Working_Arrays")
     print *,"done initialising working arrays"
     print *,"N_meas = ",L1B%nr_of_measurements

     print *,"Deleting L1B Working arrays..."
     call Delete_L1B_Working_Arrays(L1B)

     print *,"Emptying L1B binary datasets..."
     call Empty_L1B_BinaryDatasets(L1B)
     !  #]
  END DO brc_loop

  print *,"Deleting L1B datastructure"
  call Delete_L1B_DataStructure(L1B)
  !  #]
end program TestReadL1Bdata
