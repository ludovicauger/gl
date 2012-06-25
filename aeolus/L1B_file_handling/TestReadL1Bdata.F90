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
  !        29-Aug-2007  D. Tan      Phase out L1B-working.
  !        31-Aug-2007  P. Poli     Introduce L1B_Headers
  !        04-Sep-2007  P. Poli     Change L1B_DataType to L1B_BRC_DataType 
  !                                 and L1B_HDR_DataType
  !        16-Jan-2008  J. de Kloe  phase out integer kind i_
  !        25-Jan-2008  J. de Kloe  added a commandline option to reduce
  !                                 number of read BRC's (to reduce runtime
  !                                 and the amount of text output of the
  !                                 test program)
  !        12-Mar-2008 J. de Kloe   adapted to changed interface of 
  !                                 DirectBinaryIO
  !        27-Oct-2008 J. de Kloe   adapted to new interface 
  !                                 of Init_L1B_BRC_DataStructure
  !        16-Apr-2009 J. de Kloe   added some lat,lon debug prints
  !        22-Jun-2009 J. de Kloe   added option -AllowOldL1Bfiles
  !        18-Nov-2010 J. de Kloe   activate reading of l1b_miecorepars_ads
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Init_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Delete_L1B_BRC_DataStructure, &
                               Empty_L1B_BinaryDatasets
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport
  USE ErrorHandler, only: no_error, program_abort, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus 
  USE EE_CFI_Datatypes, only: IntAul
  !  #]
  !  #[ variables
  implicit none
  integer :: error_flag, nr_of_arguments
  integer :: iBRC, Num_BRC, Num_BRC_requested, current_argument_nr
  character(len=256) :: filename ! without extension
  character(len=256) :: current_argument, arg_value
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(L1B_BRC_DataType) :: L1B
  logical :: Allow_Old_L1B_FileFormats
  !  #]
  !  #[ program code
  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")  

  ! this call initialises an empty datastructure
  ! and nullifies all pointers in it (actual allocation is done
  ! inside ReadL1Bfile below)
  call Init_L1B_BRC_DataStructure(L1B, NF_Order=0_IntAul, &
                                  error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_BRC_DataStructure")  

  call InitReadL1BfileModule(standalone_version=.true.,&
                             error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  Allow_Old_L1B_FileFormats = .false.
  Num_BRC_requested         = -1

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     print *,"ERROR: wrong number of commandline arguments."
     print *,"at least one commandline argument giving the L1B product"
     print *,"filename (without extension) should be provided"
     call PrintUsage
     call program_abort(error_cmdline_options,"TestReadL1Bdata")
  END IF

  call getarg_aeolus(1,filename)

  current_argument_nr = 1
  argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments     
     !     but ignore the first one (L1B product file)
     !     which was already handled above
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)

     SELECT CASE (trim(current_argument))
     CASE("-NumBRC") 
        !  #[ read NumBRC from the commandline
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"number is missing after -NumBRC option !!!"
           CALL PrintUsage
           call program_abort(error_cmdline_options,"TestReadL1Bdata")
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        read(arg_value,*,err=999) Num_BRC_requested
        !  #]
     CASE ("-AllowOldL1Bfiles")
        !  #[
        Allow_Old_L1B_FileFormats  = .true.
        print *,"Activating compatibility code to allow older L1B file"
        print *,"formats (older than L1B v5.01, or IODD v3.06)"
        !  #]
     CASE DEFAULT
        !  #[
        print *,"ERROR: invalid commandline argument: "//trim(current_argument)
        call PrintUsage
        call program_abort(error_cmdline_options,"TestReadL1Bdata")
        !  #]
     END SELECT
     !  #]
  END DO argloop

  ! read the headers to retrieve the nr of BRC's in the file
  call ReadL1Bfile(L1B_Headers, filename, error_flag, ReadHeaders=.true.,&
                   Allow_Old_L1B_FileFormats=Allow_Old_L1B_FileFormats)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  ! Set the number of BRCs
  Num_BRC = L1B_Headers%SPH%Geolocation_DSD%nr_of_dataset_records
  print *,"This L1B file contains: ",Num_BRC," BRC's"

  if (Num_BRC_requested .ne. -1) then
     if (Num_BRC_requested .lt. Num_BRC) then
        print *,"Reducing number of read BRC's from ",Num_BRC
        print *,"to ",Num_BRC_requested
        Num_BRC = Num_BRC_requested
     else
        print *,"WARNING: This file only contains ",Num_BRC," BRC's"
        print *,"so I will ignore the request to reduce the nr of BRC's"
        print *,"to ",Num_BRC_requested
     end if
  end if

  ! loop over all BRCs in the file
  brc_loop: DO iBRC=1,Num_BRC
     !  #[

     ! read all datablocks, except the PCD ADS because the reading of that
     ! one still has a problem (data does not correspond to format given
     ! in the L1B_iodd documentation)
     print *,"Reading L1B file, BRC = ",iBRC
     call ReadL1Bfile(L1B_Headers, filename,error_flag, &
          L1B=L1B, Which_DSR=iBRC, &
          ReadHeaders=.false., ReadGeoloc=.true., ReadPCD=.true., & 
          ReadGWD=.true., ReadMeas=.true., ReadMieCorePars=.true.,&
          ReadCal=.true., ReadUS=.true., ReadWV=.true., &
          Allow_Old_L1B_FileFormats=Allow_Old_L1B_FileFormats)
     !     ReadAll=.true., ReadPCD=.false.)
     IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

     print *,"initialising L1B Working arrays..."
     print *,"done initialising working arrays"
     print *,"N_meas = ",L1B_Headers%SPH%N_Meas_Max
     ! TODO: revise these prints when testoutput changes acceptable

     ! TODO: add a proper printing routine for the L1B data
     ! Note that this routine is still missing in l1b_datastructure.F90!!!
     ! This GetFileVersion should be placed outside the BRC loop
     !call GetFileVersion(filename_hdr, Software_Version_String,&
     !     Software_Version_Major_Number, Software_Version_Minor_Number,&
     !     error_flag)
     !IF (error_flag .ne. no_error) return
     !workaround_pre_1_11 = .false.
     !IF ( (Software_Version_Major_Number .eq. 1) .and. &
     !     (Software_Version_Minor_Number .lt. 11)       ) THEN
     !   workaround_pre_1_11 = .true.
     !END IF
     !call Print_L1B_Geoloc_ADS(L1B%Geoloc_ADS,workaround_pre_1_11)

     ! used for L1B v1.10 and before
     print *,"lat,lon: ",&
          L1B%Geoloc_ADS%Obs_Geoloc%lat_of_DEM_intersection,&
          L1B%Geoloc_ADS%Obs_Geoloc%lon_of_DEM_intersection
     ! used for L1B v1.11 and later
     print *,"lat2,lon2: ",&
          L1B%Geoloc_ADS%Obs_Geoloc%Geoloc_of_DEM_Intersection%lat_of_DEM_intersection,&
          L1B%Geoloc_ADS%Obs_Geoloc%Geoloc_of_DEM_Intersection%lon_of_DEM_intersection

     print *,"Deleting L1B Working arrays..."

     print *,"Emptying L1B binary datasets..."

     call Empty_L1B_BinaryDatasets(L1B)

     !  #]
  END DO brc_loop

  print *,"Deleting L1B datastructure"
  call Delete_L1B_HDR_DataStructure(L1B_Headers)
  call Delete_L1B_BRC_DataStructure(L1B)

  goto 111 ! goto the end of the program without using stop
           ! (that messes up our testsuite for certain compilers)

  ! error handler
999 print *,"ERROR: could not convert NumBRC given on the command line"
    print *,"into an integer ...."
    print *,"argument string value is: "//trim(arg_value)
    call PrintUsage
    call program_abort(error_cmdline_options,"TestReadL1Bdata")

111 continue
    ! end of program
  !  #]
contains
  !-------------------
  subroutine PrintUsage
    !  #[
    print *,"Usage: TestReadL1Bdata <filename[without extension]>"
    print *,"                       [optional: -NumBRC <count>]"
    print *,"                       [optional: -AllowOldL1Bfiles]"
  end subroutine PrintUsage
    !  #]
  !-------------------
end program TestReadL1Bdata
