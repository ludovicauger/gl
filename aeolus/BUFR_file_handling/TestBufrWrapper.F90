program TestBufrWrapper
  !  #[ Documentation
  ! A simple test program to test the wrapper module
  ! that we have build around the ECMWF BUFR software.
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 26-Mar-2009 J. de Kloe added tests for decoding/encoding BUFR messages
  ! 02-Apr-2009 J. de Kloe added some REALACC commands
  ! 06-Apr-2009 J. de Kloe reordered REALACC commands to prevent nesting them
  ! 08-Apr-2009 D. Tan     one more REALACC command
  ! 27-Apr-2009 J. de Kloe adapt to 64-bit fixes for linux
  ! 10-Aug-2009 J. de Kloe added tests for textstring encoding and delayed 
  !                        replication
  ! 02-Nov-2012 J. de Kloe remove unused use imports
  ! 01-Apr-2014 J. de Kloe add call to preload subroutine
  ! 11-Jun-2015 J. de Kloe adapt to some renamed descriptors
  ! 12-Aug-2015 J. de Kloe adapt to changed interface
  !
  !  #]
  !  #[ modules used
  use adm_bufr_descr_codes, only: DD_seconds_within_a_minute, &
                                  ADM_height_bin_altitude, &
                                  ADM_D_wind_result, &
                                  ADM_bin_quality_flag, &
                                  ADM_hlos_velocity, &
                                  ADM_product_name, &
                                  Delayed_Descr_Repl_Factor, &
                                  get_replication_code
  use bufrwrapper
  use ErrorHandler, only: no_error
  use logging, only: program_abort
  use Numerics, only : r8_, missing_indicator_real_r8
  !                     missing_indicator_integer_i4_
  !  #]
  !  #[ variables and parameters

  implicit none

  ! constants
  integer, parameter :: BEDITION              =   4
  integer, parameter :: BTABLE_MASTER         =   0
  integer, parameter :: BTABLE_MASTER_VERSION =  15
  integer, parameter :: BTABLE_LOCAL_VERSION  =   1
  integer, parameter :: BCODE_CENTRE      =   98 ! ECMWF
  integer, parameter :: BCODE_SUBCENTRE   =    0 ! L2B processing facility = ? 
  integer, parameter :: BOBSTYPE          =    3 ! sounding
  integer, parameter :: BSUBTYPE_L1B      =  251 ! l1b
!  integer, parameter :: BCOMPRESSION_FLAG =   64 ! 64=compression/0=no compression
  integer, parameter :: BCOMPRESSION_FLAG =   0 ! 64=compression/0=no compression
! WARNING 1:
!            BUFR version 360 has some bugs in handling of character strings.
!            If more character strings are present in a single BUFR message
!            compression may fail when the strings are different.
!            When they are all identical (as we have for ADM products) then
!            compression seems to work okay.
!            Using 2 different text strings inside a single subset seems possible,
!            provided that all subsets use the same 2 strings again and again.
!            Note that some work seems to have been done on this subject
!            for BUFR version 380. (see release note 28-Jul-2009)
! WARNING 2:
!            When compression is switched on, the BUFR library may alter the order
!            of the text strings in the cvals() array !!!
!            These may be different from the order used when filling the cvals() array
!            during the definition of the BUFR message (probably because the BUFR
!            library searches for identical strings and only stores a pointer
!            to the first one if two are identical)
!            Therefore the code given in the values() array really should be unpacked
!            and interpreted to find the correct index in the cvals() array
!            for any given text string during unpacking of BUFR.
! WARNING 3:
!            Use of character strings, combined with delayed replication
!            within the same BUFR message seems buggy, and may cause
!            corruption of the output arrays !!!

  ! needed for filling sec2/key array
  integer, parameter :: RDBTYPE          =    2 ! sounding
  integer, parameter :: BCODE_SATID      =  600 ! ADM

  logical, parameter :: use_section2 = .true.
  !logical, parameter :: use_section2 = .false.

  Type(BufrFileType)    :: BufrFile
  Type(BufrMessageType) :: BufrMsg
  integer               :: error_flag
  integer               :: NrMsgs
  integer               :: index, cvals_index
  real(r8_)             :: val

  real(r8_)             :: key_lat_min, key_lat_max, &
                           key_lon_min, key_lon_max

  ! note that max. allowed value for text items is 80 characters
  ! and this is hardcoded in the BUFR library (in the cvals() definition)
  character(len=max_cvals_string_length) :: textvalue

  ! variables needed for bufr encoding/decoding
  integer :: nsubset, isubset, irepl, repl_factor
  integer, dimension(5) :: delayed_repl_list

  ! NOTE that the BUXDES routine requires the expected number of
  ! expanded descriptors as input, so I added it to the interface
  ! (even though it does not seem to do anything right now)
  integer :: exp_num_of_exp_descr

  ! ECMWF specific key array, needed for filling sec2
  integer, dimension(jkey) :: key

  integer, parameter :: year   = 2009
  integer, parameter :: month  =    3
  integer, parameter :: day    =   26
  integer, parameter :: hour   =   13
  integer, parameter :: minute =   21
  integer, parameter :: second =    0

  !  #]
  !call InitBufrWrapperModule(.false.) ! switch off debugging output
  call InitBufrWrapperModule(.true.) ! switch on debugging output
  !  #[ bufrfile type handling test
  !-------------------------------------------------------
  print *,"---"
  print *,"Test BufrFile type handling"
  call InitBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")  
  call SetBufrFileName(BufrFile,"DummyFileName.BUFR",error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileName")
  call SetBufrFileMode(BufrFile,mode_read,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileMode")

  call PrintBufrFileProperties(BufrFile,"TestBufrFile")

  print *,"GetBufrFileName(BufrFile) = ",trim(GetBufrFileName(BufrFile))
  print *,"GetBufrFileMode(BufrFile) = ",GetBufrFileMode(BufrFile)

  ! try this function on a not existing dummy filename to test its robustness
  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"Dummy file has: ",NrMsgs," BUFR msgs"
  !  #]
  !  #[ bufr reading test
  !-------------------------------------------------------
  print *,"---"
  print *,"start reading test"
  call InitBufrFile(BufrFile,error_flag,"Testfile.BUFR",mode_read)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")

  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"file has: ",NrMsgs," BUFR msgs"

  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")
  print *,"reading 1st msg:"

  ! allocate the needed memory to store the encoded BUFR message
  ! our little test BUFR file is 6600 bytes, so 1650 words would do
  call InitBufrMsg(BufrMsg,error_flag,MaxBufrMsgSizeWords=2000)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrMsg")
  ! optional input: MaxBufrMsgSizeWords=25000 ! words
  ! default for this setting is: 1600000 words

  call ReadNextBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadNextBufrMsg")

  ! debug print
  !call PrintBufrMsgStruct(BufrMsg,error_flag)
     
  ! free the memory used by the encoded BUFR message
  !call DeleteBufrMsg(BufrMsg,error_flag)
  !if (error_flag .ne. no_error) call program_abort(error_flag,"DeleteBufrMsg")
  ! NOTE: don't delete the message yet, because it is used again
  ! in the writing test that follows

  print *,"reading test done"
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")
  !  #]
  !  #[ bufr writing test
  !-------------------------------------------------------
  print *,"---"
  print *,"start writing test"
  call InitBufrFile(BufrFile,error_flag,"Testfile2.BUFR",mode_write)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")
  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")
  print *,"writing 1st msg:"
  call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
  print *,"writing 2nd msg:"
  call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
  print *,"writing test done"

  ! free the memory used by the encoded BUFR message
  call DeleteBufrMsg(BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"DeleteBufrMsg")

  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")

  call SetBufrFileMode(BufrFile,mode_read,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileMode")
  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"file has: ",NrMsgs," BUFR msgs"
  !  #]
  !  #[ bufr encoding test

  !-------------------------------------------------------
  ! construct a simple BUFR message for testing purposes only

  ! allocate the needed memory to store the encoded BUFR message
  ! our little test BUFR file is 6600 bytes, so 1650 words would do
  call InitBufrMsg(BufrMsg,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitBufrMsg")
  ! optional input: MaxBufrMsgSizeWords=25000 ! words
  ! default for this setting is: 1600000 words

  nsubset = 5 ! hardcoded for this test
  delayed_repl_list(1:5) = (/3,3,3,3,3/)
  !delayed_repl_list(1:5) = (/2,3,5,4,1/)

  call FillBufrMsgSections(BufrMsg,BEDITION,&
           BCODE_CENTRE,&
           BOBSTYPE,&
           BSUBTYPE_L1B,&
           BTABLE_LOCAL_VERSION,&
           year,month,day,hour,minute,second,&
           BTABLE_MASTER,&
           BTABLE_MASTER_VERSION,&
           BCODE_SUBCENTRE,&
           nsubset,&
           BCOMPRESSION_FLAG,&
           error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"FillBufrMsgSections")

  call preload_BUFR_tables(BufrMsg, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"preload_BUFR_tables")

  ! declare template (a very simple one with just a few items)
  call AddBufrDescriptor(BufrMsg,DD_seconds_within_a_minute,error_flag) ! 004007
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")

  ! add one table D descriptor to test the expansion of descriptors
  call AddBufrDescriptor(BufrMsg,ADM_D_wind_result,error_flag) ! 331002
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")
  ! ADM_D_wind_result will be expanded into 2 items:
  !    =>ADM_bin_quality_flag
  !    =>ADM_hlos_velocity

  ! add a delayed replication code for the next 1 descriptor
  call AddBufrDescriptor(BufrMsg,int(get_replication_code(1,0)),error_flag) ! 101000
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")
  call AddBufrDescriptor(BufrMsg,Delayed_Descr_Repl_Factor,error_flag) ! 031001
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")
  call AddBufrDescriptor(BufrMsg,ADM_height_bin_altitude,error_flag) ! ! 017010
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")

  ! add a text descriptor
  call AddBufrDescriptor(BufrMsg,ADM_product_name,error_flag) ! 017100
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor")

  ! add a second text descriptor
  call AddBufrDescriptor(BufrMsg,ADM_product_name,error_flag) ! 017100
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AddBufrDescriptor (2)")

  ! this delayed replication factor is used to construct the expanded descriptor list
  ! but needs to be filled for each subset again !!!
  BufrMsg%kdata(1:nsubset)=int(maxval(delayed_repl_list),i4_)

  ! expand the descriptor list (defines BufrMsg%ktdexp_size as well)
  exp_num_of_exp_descr = 11 ! number of expected descriptors after expansion
  call ExpandDescriptorList(BufrMsg,exp_num_of_exp_descr,error_flag,PrintList=.true.)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"ExpandDescriptorList")

  ! check size of expanded list
  if (BufrMsg%ktdexp_size .ne. 6+maxval(delayed_repl_list)) then
     print *,"ERROR: expected an expanded descriptor list size of: ",&
          6+maxval(delayed_repl_list)
     print *,"But the actual size seems to be: ",BufrMsg%ktdexp_size
     call program_abort(error_flag,"expanded descriptor check")
  end if
  
  ! fill the values array with data
  subsetloop: do isubset = 1,nsubset

     ! specify which subset we are filling
     call set_fill_index_to_start_subset(BufrMsg,isubset,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"set_fill_index_to_start_of_subset")

     ! note: these seconds value will be out of range for subset 5
     ! and serve as a testcase for the checks in fill_one_element()
     val   = 15._r8_*isubset   ! seconds

     call fill_one_element(BufrMsg, val, &
                           DD_seconds_within_a_minute, "seconds", error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"fill_one_element")

     print *,"REALACC(12)"
     print *,"seconds       =",val
     print *,"ENDREALACC"

     val   = 0._r8_   ! quality flag
     call fill_one_element(BufrMsg, val, &
                           ADM_bin_quality_flag, "quality flag", error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"fill_one_element")

     print *,"REALACC(12)"
     print *,"quality flag  =",val
     print *,"ENDREALACC"
  
     val   = 1._r8_*isubset   ! hlos velocity
     call fill_one_element(BufrMsg, val, &
                           ADM_hlos_velocity, "hlos velocity", error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"fill_one_element")

     print *,"REALACC(12)"
     print *,"hlos velocity = ",val
     print *,"ENDREALACC"

     ! this replication factor determines the actual number
     ! of values to be stored for this particular subset
     ! even if it is less then the number given in BufrMsg%kdata(1) above !
     val   = real(delayed_repl_list(isubset),r8_) ! delayed replication factor
     call fill_one_element(BufrMsg, val, &
                           Delayed_Descr_Repl_Factor, &
                           "delayed repl. factor", error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"fill_one_element")

     print *,"REALACC(12)"
     print *,"delayed replication factor = ",val
     print *,"ENDREALACC"
     
     alt_loop: do irepl=1,delayed_repl_list(isubset)
        val   = 250._r8_*isubset+irepl*1.5_r8_ ! altitude
        call fill_one_element(BufrMsg, val, &
                              ADM_height_bin_altitude, "altitude", error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"fill_one_element")

        print *,"REALACC(12)"
        print *,"altitude      =",val
        print *,"ENDREALACC"
     end do alt_loop

     ! fill the text field
     write(textvalue,"(i4.4)") isubset
     textvalue = "subset:"//trim(textvalue)//":product_name_test"
     textvalue = "product_name_test"
     call fill_one_string_element(BufrMsg, textvalue, &
                                  ADM_product_name, "product name", error_flag)

     ! fill the 2nd text field with a very long name
     textvalue = "product_name_test"
     call fill_one_string_element(BufrMsg, trim(textvalue)//"1234567890abcdefghij"//&
               "1234567890abcdefghij1234567890abcdefghij1234567890abcdefghij", &
               ADM_product_name, "product name", error_flag)

  enddo subsetloop


  ! set some bufr properties:
  call SetSomeBufrLibProperties(&
       PackOutofRangeAsMissing = .true.,  &
       RecalcPointers          = .false., &
       DontPackEcmwfRdbKey     = .false.   )

  ! section 2
  if (use_section2) then
     ! fill some dummy values for now
     key_lat_min = 50._r8_ ! 50 deg
     key_lat_max = 55._r8_ ! 55 deg
     key_lon_min = -5._r8_ ! -5 deg
     key_lon_max =  5._r8_ !  5 deg

     ! fill the 52 key elements
     call Define_RDB_Key(key, key_lat_min, key_lat_max, &
       key_lon_min, key_lon_max, RDBTYPE, BSUBTYPE_L1B, &
       year, month, day, hour, minute, second, nsubset, &
       BCODE_SATID, error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"Define_RDB_Key")

     ! pack RDB
     call Pack_RDB_Key_In_Section2(BufrMsg,key,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"Pack_RDB_Key_In_Section2")

  end if
  
  ! 3.0 encode message
  exp_num_of_exp_descr = 3 ! number of expected descriptors after expansion
  call EncodeBufrMsg(BufrMsg, exp_num_of_exp_descr, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"EncodeBufrMsg")
  
  print *,"Size of encoded BUFR msg is: ",GetBufrMsgSizeWords(BufrMsg)," words"
  print *,"Size of encoded BUFR msg is: ",GetBufrMsgSizeBytes(BufrMsg)," bytes"

  !  #]
  !  #[ bufr decoding test
  !-------------------------------------------------------
  ! use the above encoded BUFR message for the decoding test
  ! so erase the decoded data in the BufrMsg structure
  call EraseDecodedData(BufrMsg, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"EraseDecodedData")

  call PrintSections0123BufrMsg(BufrMsg, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"PrintSections0123BufrMsg")

  call DecodeBufrMsg(BufrMsg, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"DecodeBufrMsg")

  ! print data
  nsubset = BufrMsg%ksup(6) 
  print*,' Number of subsets decoded : ', nsubset
  !write(*, *) "REALACC(6)"

  print *,"REALACC(12)"
  subsetloop2: do isubset = 1,nsubset
     ! NOTE: for encoding the stepping in the index
     ! is BufrMsg%ktdexp_size per subset, for decoding it is kelem !!!

     index = 1+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"seconds       = ",val," index=",index

     index = 2+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"quality flag  = ",val," index=",index

     index = 3+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"hlos velocity = ",val," index=",index

     index = 4+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"replication factor = ",val," index=",index
     repl_factor = nint(val)

     alt_loop2: do irepl=1,repl_factor
        index = 4+irepl+(isubset-1)*kelem
        val = BufrMsg%values(index) 
        print *,"altitude      = ",val," index=",index
     end do alt_loop2

     index = 4+repl_factor+1+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"cvals code    = ",val," index=",index
     cvals_index = 1+2*(isubset-1)
     print *,"cvals(",cvals_index,") = ["//trim(BufrMsg%cvals(cvals_index))//"]"

     index = 4+repl_factor+2+(isubset-1)*kelem
     val = BufrMsg%values(index) 
     print *,"cvals code    = ",val," index=",index
     cvals_index = 2+2*(isubset-1)
     print *,"cvals(",cvals_index,") = ["//trim(BufrMsg%cvals(cvals_index))//"]"

  enddo subsetloop2
  print *,"ENDREALACC"

  ! free the memory used by the encoded BUFR message
  call DeleteBufrMsg(BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"DeleteBufrMsg")

  !  #]
  !-------------------------------------------------------
  print *,"--- done ---"

end program TestBufrWrapper
