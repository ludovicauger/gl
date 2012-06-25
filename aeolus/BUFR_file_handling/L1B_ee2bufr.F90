program L1B_ee2bufr
  !  #[ Documentation

  !---------------------------------
  ! Description:
  ! - program to convert L1B
  !   from EarthExplorer format 
  !   into BUFR presentation 
  !
  ! - based on
  !   program for the ReadL1Bdata module
  !   written by: J. de Kloe (KNMI)
  !
  ! created    : 24-11-2005 M.Rohn
  !
  ! Modifications:
  !
  !   17-Jan-2006 M.Rohn     adopt single template (OBS+MEAS)
  !                          remove write XML-header
  !   18-Dec-2006 D.Tan      Activate reading of Cal_Char_GADS (via ReadAll)
  !   19-Jan-2007 J. de Kloe Fixed memory leak, and added proper program
  !                          termination when an error occurs
  !   31-May-2007 J. de Kloe reorganised a bit, and interfaced to the 
  !                          new BufrWrapper module.
  !   03-Sep-2007 P. Poli    Introduced L1B_Headers
  !   04-Sep-2007 P. Poli    change L1B_DataType to L1B_HDR_DataType and
  !                          L1B_BRC_DataType
  !   16-Jan-2008 J. de Kloe phase out integer kind i_, added folding marks
  !   21-Feb-2008 J. de Kloe added commandline handling to allow inserting
  !                          a fake datetime
  !   12-Mar-2008 J. de Kloe adapted to changed interface of DirectBinaryIO
  !   09-May-2008 J. de Kloe added an optional FakeDate commandline option
  !   05-Jun-2008 J. de Kloe imported changes from branch nl8_CY32R1_Jun04
  !   17-Jul-2008 J. de Kloe added an initialisation for nobservation, and
  !                          made a conversion to real*8 explicit
  !   27-Oct-2008 J. de Kloe adapted interface to Init_L1B_BRC_DataStructure
  !   08-Dec-2008 J. de Kloe added an optional FakeYear commandline option
  !
  !  #]
  !  #[ Modules used

  ! L2BP datastructures
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Init_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE EE_CFI_DataTypes, only: IntAl, GetIntAl, DateTimeType, &
                              Convert_XML_to_Num_DateTime, &
                              InitDateTime, DateTimeMissing, &
                              IntAul
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule

  ! BUFR related modules
  USE L1B_BufrUtil, only: L1B_bufr_encode, &
                          L1B_bufr_encode_init, &
                          L1B_bufr_encode_finish, &
                          NMAX_OBS_SUBSET, &
                          NOBSERVATION_FOR_DEVELOPMENT
  USE BufrWrapper, only: InitBufrFile, SetBufrFileName, SetBufrFileMode, &
                         BufrFileType, BufrMessageType, mode_write, &
                         OpenBufrFile, WriteBufrMsg, CloseBufrFile !, &
                         ! for debugging:
                         !PrintBufrFileProperties

  ! support modules
  USE ErrorHandler, only: no_error, program_abort, error_cmdline_options, &
                          error_reading_file
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Logging, only: Init_Logging
  USE Numerics, only: r8_

  ! Modules used for testing
  !USE L1B_Geoloc_ADS, only: Print_L1B_Geoloc_ADS
  !USE L1B_PCD_ADS, only: Print_L1B_PCD_ADS
  !USE L1B_GWD_ADS, only: Print_L1B_GWD_ADS
  !USE L1B_Meas_ADS, only: Print_L1B_Meas_ADS
  !USE L1B_US_MDS, only: Print_L1B_US_MDS
  !USE L1B_WV_MDS, only: Print_L1B_WV_MDS
  !USE L1B_Cal_ADS, only: Print_L1B_Cal_ADS

  !  #]
  !  #[ variables
  implicit none

  integer :: error_flag, nr_of_arguments, current_arg_nr

  character(len=256) :: filename        ! without extension
  character(len=256) :: arg_name, arg_value

  TYPE(L1B_BRC_DataType) :: L1B
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(DateTimeType)     :: FakeDateTime
  TYPE(DateTimeType)     :: FakeDate
  integer                :: FakeYear
  TYPE(BufrFileType)     :: BufrFile
  TYPE(BufrMessageType)  :: BufrMsg

  ! BUFR related
  character(len=256) :: filename_bufr   ! with    extension
  integer            :: iobservation, &
                        nmeasurement_max, &
                        nsubset,    isubset, &
                        nbufr_msgs, ibufrmsg, ios
  integer(IntAl)     :: nobservation
  !  #]
  !---------------------------------
  !  #[ init
  !
  ! normal logging
  call Init_Logging(Stdout_Log_Level_txt="INFO",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")

  ! init to missing
  call InitDateTime(FakeDateTime)
  call InitDateTime(FakeDate)
  FakeYear = 0

  ! 1.1 L1B read access
  call InitReadL1BfileModule(standalone_version=.true.,&
                             error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")
  !  #]
  !  #[ fetch the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF ( (nr_of_arguments .ne. 1) .and. &
       (nr_of_arguments .ne. 3) .and. &
       (nr_of_arguments .ne. 5)       ) THEN
     print *,"ERROR: wrong number of commandline arguments."
     print *,"nr_of_arguments = ",nr_of_arguments
     call PrintUsage
     call program_abort(error_cmdline_options,"L1B_ee2bufr")
  END IF

  call getarg_aeolus(1,filename)
  filename_bufr = trim(filename)//".BUFR"
  !  #]
  !  #[ open BUFR file
  call InitBufrFile(BufrFile,error_flag,filename_bufr,mode_write)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitBufrFile")

  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"OpenBufrFile")

  !call PrintBufrFileProperties(BufrFile,"L1B_BufrFile")
  !stop
  !  #]
  !  #[ prepare reading the L1B data and filling the subsets
  !
  call Init_L1B_HDR_DataStructure(L1B_Headers,error_flag )
  IF (error_flag .ne. no_error) &
     call program_abort(error_flag,"Init_L1B_HDR_DataStructure")

  ! Call ReadL1Bfile and only specify to ReadHeaders, no binary DSR.
  ! The optional flags for the binary datasets are false by default.
  ! So no need to update this call when more binary datasets are added.
  call ReadL1Bfile(L1B_Headers, filename, error_flag, ReadHeaders = .true.)
  IF (error_flag .ne. no_error) &
     call program_abort(error_flag,"ReadL1Bfile")  

  ! init (to prevent g95 warnings)
  nobservation = -1

  ! init message dimensions, i.e. get nobservation from 
  ! the L1B_Headers datastructure
  call GetIntAl(L1B_Headers%SPH%TOTAL_NUM_OF_OBSERVATIONS,&
                nobservation,error_flag)
  IF (error_flag .ne. no_error) &
     call program_abort(error_flag,"GetIntAl")  

  ! thanks to the checking above, we know at this point that
  ! the nr of commandline arguments is eaither 1, 3 or 5
  current_arg_nr = 1
  if (nr_of_arguments .gt. 1) then
     argloop: do while (current_arg_nr .lt. nr_of_arguments)
        current_arg_nr = current_arg_nr + 1
        call getarg_aeolus(current_arg_nr,arg_name)
        current_arg_nr = current_arg_nr + 1
        call getarg_aeolus(current_arg_nr,arg_value)
        select case (arg_name)
        case("-NumBRC")
           ! read NumBRC from the commandline and store in nobservation
           print *,"Reducing number of read BRC's from ",nobservation
           read(arg_value,*,err=999) nobservation
           print *,"to ",nobservation
        case("-FakeDateTime")
           ! read a datetime from the commandline and store in FakeDateTime
           print *,"Using fake Datetime: "//trim(arg_value)
           FakeDateTime = Convert_XML_to_Num_DateTime("UTC="//trim(arg_value))
        case("-FakeDate")
           ! read a datetime from the commandline and store in FakeDate
           ! fill the time part with zeros, since that part is not used
           print *,"Using fake Datetime: "//trim(arg_value)
           FakeDate = Convert_XML_to_Num_DateTime(&
                               "UTC="//trim(arg_value)//"T00:00:00.000000")
        case("-FakeYear")
           ! read a year from the commandline and store in FakeYear
           print *,"Using fake DateYear: "//trim(arg_value)
           read(arg_value,*,iostat=ios) FakeYear
           if (ios .ne. 0) then
              print *,"ERROR: could not convert string: ["//trim(arg_value)//&
                   "] to a valid year..."
              call PrintUsage
              call program_abort(error_cmdline_options,"L1B_ee2bufr")
           end if
        case default
           print *,"ERROR: invalid commandline argument: "
           print *,"ERROR: trim(arg_name)  = ["//trim(arg_name)//"]"
           print *,"ERROR: trim(arg_value) = ["//trim(arg_value)//"]"
           call PrintUsage
           call program_abort(error_cmdline_options,"L1B_ee2bufr")
        end select
     end do argloop
  end if

  ! sanity checks
  if ( (.not. DateTimeMissing(FakeDateTime)) .and. &
       (.not. DateTimeMissing(FakeDate)    )       ) then
     print *,"ERROR: the options -FakeDateTime and -FakeDate"
     print *,"ERROR: should NOT be used simultaneously!"
     print *,"ERROR: Please select one of the two only"
     call program_abort(error_cmdline_options,"Init_L1B_BRC_DataStructure")  
  end if

  if ( (.not. DateTimeMissing(FakeDateTime)) .and. &
       (FakeYear .ne. 0) ) then
     print *,"ERROR: the options -FakeDateTime and -FakeYear"
     print *,"ERROR: should NOT be used simultaneously!"
     print *,"ERROR: Please select one of the two only"
     call program_abort(error_cmdline_options,"Init_L1B_BRC_DataStructure")  
  end if

  if ( (.not. DateTimeMissing(FakeDate)) .and. &
       (FakeYear .ne. 0) ) then
     print *,"ERROR: the options -FakeDate and -FakeYear"
     print *,"ERROR: should NOT be used simultaneously!"
     print *,"ERROR: Please select one of the two only"
     call program_abort(error_cmdline_options,"Init_L1B_BRC_DataStructure")  
  end if
  !  #]

  nmeasurement_max = L1B_Headers%SPH%N_Meas_Max
  nbufr_msgs = ceiling(real(nobservation,r8_)/NMAX_OBS_SUBSET)

  bufrmsgloop: do ibufrmsg = 1,nbufr_msgs
     ! build obs message
     nsubset = 0

     ! initialise the next BUFR msg
     call L1B_bufr_encode_init( nmeasurement_max )

     nsubset = NMAX_OBS_SUBSET
     if ((ibufrmsg-1)*NMAX_OBS_SUBSET+nsubset .ge. nobservation) &
          nsubset = nobservation - (ibufrmsg-1)*NMAX_OBS_SUBSET

     subsetloop: do isubset = 1,nsubset
        !  #[
        iobservation = (ibufrmsg-1)*NMAX_OBS_SUBSET+isubset

        ! init before each read
        call Init_L1B_BRC_DataStructure(L1B, NF_Order=0_IntAul, &
                                        error_flag=error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Init_L1B_DataStructure")  
        
        ! Call ReadL1Bfile and now specify to ReadAll.
        ! The optional flags for the binary datasets are automatically updated.
        ! So no need to update this call when more binary datasets are added.
        call ReadL1Bfile(L1B_Headers, filename, error_flag, L1B, &
                         Which_DSR = iobservation, ReadAll = .true.)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadL1Bfile")
     
        ! encode L1B observations
        if ( DateTimeMissing(FakeDateTime) .and. &
             DateTimeMissing(FakeDate)     .and. &
             (FakeYear .eq. 0)                   ) then
           call L1B_bufr_encode( L1B_Headers, L1B, isubset, error_flag, &
                                 workaround=.true.)
        else
           if (.not. DateTimeMissing(FakeDateTime)) then
              call L1B_bufr_encode( L1B_Headers, L1B, isubset, error_flag, &
                                    workaround=.true., FakeDateTime=FakeDateTime)
           end if
           if (.not. DateTimeMissing(FakeDate)) then
              call L1B_bufr_encode( L1B_Headers, L1B, isubset, error_flag, &
                                    workaround=.true., FakeDate=FakeDate)
           end if
           if (FakeYear .ne. 0) then
              call L1B_bufr_encode( L1B_Headers, L1B, isubset, error_flag, &
                                    workaround=.true., FakeYear=FakeYear)
           end if
        end if

        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"L1B_bufr_encode")
        
        ! free L1B structure
        call Delete_L1B_BRC_DataStructure( L1B )

        !  #]
     enddo subsetloop
     !  #[ encode and write message L1B observations
     ! encode message
     call L1B_bufr_encode_finish( nsubset, BufrMsg%Buffer, BufrMsg%SizeWords)
     ! todo: change interface to L1B_bufr_encode_finish
     ! to only have BufrMsg as input, and move the next line
     ! inside this subroutine
     BufrMsg%SizeBytes = BufrMsg%SizeWords*4
     
     ! write message
     call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"WriteBufrMsg")
     !  #]
  end do bufrmsgloop
  !  #[ close BUFR file and free memory

  ! free L1B structure (header only)
  call Delete_L1B_HDR_DataStructure( L1B_Headers )

  ! close BUFR file
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"CloseBufrFile")

  !  #]
  !  #[ error handler
  goto 111 ! goto the end of the program without using stop
           ! (that messes up our testsuite for certain compilers)

999 print *,"ERROR: could not convert NumBRC given on the command line"
    print *,"into an integer ...."
    print *,"argument string value is: "//trim(arg_value)
    call PrintUsage
    call program_abort(error_cmdline_options,"L1B_ee2bufr")

111 continue
  !  #]    
contains
  !-------------------
  subroutine PrintUsage
    !  #[
    print *,"Usage: L1B_ee2bufr <filename[without extension]>"
    print *,"                   [optional: -NumBRC <count>]"
    print *,"                   [optional: -FakeDateTime <DateTime>]"
    print *,"with <DateTime> having the format:"
    print *,"                   <2004-10-02T00:00:00.000000>"
    print *,"                   [optional: -FakeDate <Date>]"
    print *,"with <Date> having the format:"
    print *,"                   <2004-10-02>"
    print *,"                   [optional: -FakeYear <Year>]"
    print *,"with <Year> having the format:"
    print *,"                   <2004>"
    print *,""
  end subroutine PrintUsage
    !  #]
  !-------------------
end program L1B_ee2bufr
