program L2BC_ee2bufr
  !  #[ Documentation
  ! A  program to convert an L2B or L2C file to BUFR
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 03-Aug-2009 J. de Kloe  Initial version, based on a copy of TestBufrWrapper
  ! 06-Aug-2009 J. de Kloe  header items added to BUFR message
  ! 12-Aug-2009 J. de Kloe  Fully implemented now
  ! 22-Mar-2010 J. de Kloe  adapt bufr_fill_l2b_pcd to changed interface
  ! 24-Nov-2011 J. de Kloe  adapt to changed l2b_pcd structure
  ! 06-Jan-2012 J. de Kloe  move program_abort to logging module
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  use adm_bufr_descr_codes, only: DD_seconds_within_a_minute, &
                                  ADM_height_bin_altitude, &
                                  ADM_D_wind_result, &
                                  Delayed_Descr_Repl_Factor, &
                                  get_replication_code
  use bufrwrapper, only: BufrFileType, BufrMessageType, mode_write, &
       InitBufrWrapperModule, ExpandDescriptorList, jkey, &
       InitBufrFile, OpenBufrFile, GetBufrMsgSizeWords, GetBufrMsgSizeBytes, &
       SetSomeBufrLibProperties, InitBufrMsg, DeleteBufrMsg, &
       FillBufrMsgSections, fill_one_element, &
       Define_RDB_Key, Pack_RDB_Key_In_Section2, &
       EncodeBufrMsg, CloseBufrFile, WriteBufrMsg, &
       set_fill_index_to_start_subset
  use bufr_ee_code_tables, only: BCODE_SATID

  use bufr_ee_hdr, only: define_descr_list_EE_HDR, bufr_fill_EE_HDR

  use bufr_l2b_geoloc, only: define_descr_list_l2b_geoloc, &
       bufr_fill_l2b_geoloc, micro_degree_to_degree

  use bufr_l2b_pcd, only: define_descr_list_l2b_pcd, bufr_fill_l2b_pcd

  use bufr_l2b_wind, only: define_descr_list_l2b_wind, bufr_fill_l2b_wind

  use L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Delete_L2BC_BRC_DataStructure, Delete_L2BC_HDR_DataStructure
  use ReadL2BCdata, only: InitReadL2BCfileModule, ReadL2BCfile
  use mainproductheader, only: maxlen_Product

  use EE_CFI_Datatypes, only: DateTimeType, Get_Date_from_DateTime, &
                              Get_Time_from_DateTime, &
                              IntAuc, IntAus, & !IntAs
                              GetIntAus
  use DateTimeMod,  only: date_type, time_type!, string2date 
  use StringTools, only: Split_path_and_filename
  use ErrorHandler, only: no_error, error_cmdline_options, &
                          error_reading_file
  use logging, only: program_abort
  use Compiler_Features, only: iargc_aeolus,getarg_aeolus
!  use Logging, only: Init_Logging
  use Numerics, only : r8_, missing_indicator_real_r8, &
                       missing_indicator_integer_i4_
  use aeolusconstants, only: N_range_gates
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
  integer, parameter :: BSUBTYPE_L2B      =  253 ! l2b
  !integer, parameter :: BSUBTYPE_L2C      =  ??? ! l2c
  integer, parameter :: BCOMPRESSION_FLAG = 64 ! 64=compression/0=no compression

  ! needed for filling sec2/key array
  integer, parameter :: RDBTYPE      =    2 ! sounding
  logical, parameter :: use_section2 = .true.

  ! a local missing value
  integer, parameter :: undefined_NumBRC = -9999

  ! max. allowed number of observation profiles
  integer, parameter :: max_num_profiles = 5
  ! TODO: make this dependant on N_Obs_Max_Mie=2 and N_Obs_Max_Rayleigh=2
  !       as defined in support/aeolusconstants.F90 ?

  ! value imported from support/aeolusconstants.F90 ?
  integer, parameter :: num_rangebins = N_range_gates

  ! variables
  Type(BufrFileType)    :: BufrFile
  Type(BufrMessageType) :: BufrMsg
  integer               :: error_flag
  integer(IntAus)       :: Num_BRC
  integer               :: NrBufrMsgs, BufrMsgNr
  integer               :: start_BRC, end_BRC, iBRC
  !integer               :: index
  !real(r8_)             :: val
  real(r8_)             :: key_lat_min, key_lat_max, &
                           key_lon_min, key_lon_max
  integer               :: nr_of_arguments, current_arg_nr
  integer               :: requested_NumBRC, requested_NumBRC_per_BUFR_msg
  integer               :: num_defined_descr, num_descriptors

  ! NOTE that the BUXDES routine requires the expected number of
  ! expanded descriptors as input, so I added it to the interface
  ! (even though it does not seem to do anything right now)
  integer :: exp_num_of_exp_descr

  character(len=256)    :: path_and_filename, path_and_filename_BUFR
  character(len=256)    :: path, filename
  character(len=256)    :: arg_name, arg_value
  character(len=4)      :: extension
  character(len=2)      :: L2BC_Key
  character(len=maxlen_Product) :: product_name
  logical               :: L2C_flag
  logical               :: Allow_use_of_L2C_file
  logical               :: Verbose

  TYPE(L2BC_HDR_DataType) :: L2BC_Headers
  TYPE(L2BC_BRC_DataType) :: L2BC

  ! variables needed for bufr encoding/decoding
  integer :: nsubset, isubset !, irepl
  integer :: BSUBTYPE

  ! ECMWF specific key array, needed for filling sec2
  integer, dimension(jkey) :: key

  ! date time variables
  Type(date_type) :: date
  Type(time_type) :: time

  ! lat,lon,alt variables
  real(r8_) :: lat_of_DEM_intersection
  real(r8_) :: lon_of_DEM_intersection
  real(r8_) :: alt_of_DEM_intersection

  !  #]
  !  #[ Commandline handling
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     print *,"ERROR in L2BC_ee2bufr:"
     print *,"ERROR: at least one commandline argument holding the input L2B"
     print *,"ERROR: or L2C filename should be supplied !!!"
     print *,"ERROR: nr_of_arguments = ",nr_of_arguments
     call PrintUsage
     call program_abort(error_cmdline_options,"L2BC_ee2bufr")
  END IF

  ! fetch the filename without extension as 1st commandline parameter:
  call getarg_aeolus(1,path_and_filename)
  path_and_filename_bufr = trim(path_and_filename)//".BUFR"

  requested_NumBRC              = undefined_NumBRC
  requested_NumBRC_per_BUFR_msg = undefined_NumBRC
  Allow_use_of_L2C_file         = .false.
  Verbose = .false.

  current_arg_nr = 1
  arg_name  = "[undefined]"
  arg_value = "[undefined]"
  argloop: do while (current_arg_nr .lt. nr_of_arguments)
     current_arg_nr = current_arg_nr + 1
     IF (current_arg_nr .gt. nr_of_arguments) goto 799
     call getarg_aeolus(current_arg_nr,arg_name)

     select case (arg_name)
     case("-NumBRC")
        ! read NumBRC from the commandline and store in requested_NumBRC
        current_arg_nr = current_arg_nr + 1
        IF (current_arg_nr .gt. nr_of_arguments) goto 799
        call getarg_aeolus(current_arg_nr,arg_value)

        read(arg_value,*,err=800,end=800) requested_NumBRC
     case("-NumBRCperBUFRmsg")
        current_arg_nr = current_arg_nr + 1
        IF (current_arg_nr .gt. nr_of_arguments) goto 799
        call getarg_aeolus(current_arg_nr,arg_value)

        ! read NumBRCperBUFRmsg from the commandline and store in 
        ! requested_NumBRC_per_BUFR_msg
        read(arg_value,*,err=801,end=800) requested_NumBRC_per_BUFR_msg
     case("-ForceL2C")
        Allow_use_of_L2C_file = .true.
     case("-Verbose")
        Verbose = .true.
     case default
        print *,"ERROR in L2BC_ee2bufr:"
        print *,"ERROR: invalid commandline argument: "
        goto 802 ! write argname and argvalue, print usage and stop
     end select

     arg_name  = "[undefined]"
     arg_value = "[undefined]"
  end do argloop

  ! sanity checks
  if (requested_NumBRC .ne. undefined_NumBRC) then
     if (requested_NumBRC .lt. 1) then
        print *,"ERROR in L2BC_ee2bufr:"
        print *,"requested_NumBRC should be a positive integer value"
        print *,"but it seems to be: ",requested_NumBRC
        call PrintUsage
        call program_abort(error_cmdline_options,"L2BC_ee2bufr")
     end if
  end if

  if (requested_NumBRC_per_BUFR_msg .ne. undefined_NumBRC) then
     if (requested_NumBRC_per_BUFR_msg .lt. 1) then
        print *,"ERROR in L2BC_ee2bufr:"
        print *,"requested_NumBRC_per_BUFR_msg should be a"//&
             " positive integer value"
        print *,"but it seems to be: ",requested_NumBRC_per_BUFR_msg
        call PrintUsage
        call program_abort(error_cmdline_options,"L2BC_ee2bufr")
     end if
  end if

  if (Verbose) then
     print *,"using these settings:"
     print *,"path_and_filename_bufr        = ["//&
          trim(path_and_filename_bufr)//"]"
     print *,"path_and_filename             = ["//trim(path_and_filename)//"]"
     print *,"requested_NumBRC              = ",requested_NumBRC
     print *,"requested_NumBRC_per_BUFR_msg = ",requested_NumBRC_per_BUFR_msg
     print *,"Allow_use_of_L2C_file         = ",Allow_use_of_L2C_file
  end if
  !  #]
  !  #[ Read the L2BC file headers and fill L2B/L2C switches

  ! see if we have a L2B or L2C file by cutting a few characters
  ! from the filename and inspecting them.
  ! example filenames:
  !   AE_TEST_ALD_U_T_2B_20010312T123456_20010312T123700_0001
  !   AE_TEST_ALD_U_T_2C_20010312T123456_20010312T123700_0001
  !   123456789012345678
  call Split_path_and_filename(path_and_filename,path,filename)
  if (Verbose) then
     print *,"path     = "//trim(path)
     print *,"filename = "//trim(filename)
  end if

  L2BC_Key(:) = ' '
  if (len_trim(filename) .ge. 18) L2BC_Key = filename(17:18)

  if (Verbose) then
     print *,"L2BC_Key = ",L2BC_Key
  end if

  select case(L2BC_Key)
  case("2B")
     L2C_flag = .false.
  case("2C")
     L2C_flag = .true.
  case default
     print *,"ERROR in L2BC_ee2bufr: inputfile name not recognised"
     print *,"could not extract 2B/2C string from it...."
     call program_abort(error_reading_file,"L2BC_ee2bufr")
  end select

  if (Verbose) then
     print *,"L2C_flag = ",L2C_flag
  end if

  if (L2C_flag) then
     if (Allow_use_of_L2C_file) then
        print *,"Encoding L2C Earth-Explorer format to into L2B BUFR format"
     else
        print *,"ERROR in L2BC_ee2bufr: "
        print *,"converting L2C earth explorer to BUFR format is not yet"
        print *,"possible, since a BUFR template for L2C has not yet been"
        print *,"defined."
        print *,"You could use the option -ForceL2C to convert the"
        print *,"L2B datasets of this file to a BUFR message."
        call program_abort(error_reading_file,"L2BC_ee2bufr")
     end if
  end if

  ! extra sanity check
  if (len_trim(filename) .gt. 3) then
     extension = filename(len_trim(filename)-3:len_trim(filename))
     IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
        print *,"ERROR in L2BC_ee2bufr: could not load file"
        print *,"filename seems to end with an extension: "//extension
        print *,"file: "//trim(filename)
        print *,"but this tool requires the filename to be specified"
        print *,"without extension ....."
        call program_abort(error_reading_file,"L2BC_ee2bufr")
     END IF
  else
     print *,"ERROR in L2BC_ee2bufr: could not load file"
     print *,"filename seems too short: "//trim(filename)
     call program_abort(error_reading_file,"L2BC_ee2bufr")
  end if

  ! initialise the module and the datastructure
  call Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2BC_HDR_DataStructure")

  call InitReadL2BCfileModule(standalone_version=.true.,error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL2BCfileModule")

  ! read the headers only, to retrieve the nr of BRC's in this file
  call ReadL2BCfile(L2BC_Headers, filename, error_flag, Which_DSR=1, &
                    L2C_flag=L2C_flag, ReadHeaders=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL2BCfile")

  call GetIntAus(L2BC_Headers%SPH%Num_BRC,Num_BRC,error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"GetIntAus")

  if (Verbose) then
     print *,"The current L"//L2BC_Key//" file contains ",&
          L2BC_Headers%SPH%Num_BRC," BRCs"
     print *,"The numeric value is: ",Num_BRC
  end if

  if (requested_NumBRC .ne. undefined_NumBRC) then
     if (Num_BRC .gt. requested_NumBRC) then
        print *,"Reducing number of BRCs to convert from ",Num_BRC,&
             " to ",requested_NumBRC
        Num_BRC = int(requested_NumBRC,IntAus)
     end if
  end if

  ! get a copy of the product name, to be stored in the header section
  ! of each subset
  product_name = L2BC_Headers%MPH%Product

  !  #]
  !  #[ Init the BUFR handling and open the BUFR output file
  !call InitBufrWrapperModule(debug_in=.true.) ! switch on debugging output
  call InitBufrWrapperModule(debug_in=.false.) ! switch off debugging output

  call InitBufrFile(BufrFile,error_flag,path_and_filename_BUFR,&
                    mode=mode_write)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")

  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")

  if (requested_NumBRC_per_BUFR_msg .eq. undefined_NumBRC) then
     NrBufrMsgs = 1
  else
     NrBufrMsgs = ceiling(real(Num_BRC,r8_)/requested_NumBRC_per_BUFR_msg)
  end if
  print *,"Nr of BUFR Msgs will be: ",NrBufrMsgs

  if (Verbose) then
     ! a little loop in advance to check how the distribution
     ! of BRCs over the BUFR messages will be
     ! (and to check if I got my looping correct)
     ! The same looping is applied in the actual conversion below
     do BufrMsgNr = 1,NrBufrMsgs
        if (requested_NumBRC_per_BUFR_msg .eq. undefined_NumBRC) then
           start_BRC = 1
           end_BRC   = Num_BRC
        else
           start_BRC = 1+(BufrMsgNr-1)*requested_NumBRC_per_BUFR_msg
           end_BRC   =    BufrMsgNr   *requested_NumBRC_per_BUFR_msg
           if (end_BRC .gt. Num_BRC) end_BRC = Num_BRC
        end if
        print *,"BUFR msg nr. ",BufrMsgNr," will contain BRC ",start_BRC,&
             " upto BRC ",end_BRC
     end do
  end if

  if (L2C_flag) then
     ! for now, use L2B as well, since if this point is reached
     ! we are converting L2C EE to L2B BUFR
     BSUBTYPE = BSUBTYPE_L2B
     !BSUBTYPE = BSUBTYPE_L2C
  else
     BSUBTYPE = BSUBTYPE_L2B
  end if
  !  #]

! TODO: change this loop to loop over groups
  bufrmsgloop: do BufrMsgNr = 1,NrBufrMsgs
     !  #[ define the L2BC BRC looping
     if (requested_NumBRC_per_BUFR_msg .eq. undefined_NumBRC) then
        start_BRC = 1
        end_BRC   = Num_BRC
     else
        start_BRC = 1+(BufrMsgNr-1)*requested_NumBRC_per_BUFR_msg
        end_BRC   =    BufrMsgNr   *requested_NumBRC_per_BUFR_msg
        if (end_BRC .gt. Num_BRC) end_BRC = Num_BRC
     end if
     !print *,"BUFR msg nr. ",BufrMsgNr," will contain BRC ",start_BRC,&
     !     " upto BRC ",end_BRC

     nsubset = end_BRC-start_BRC+1
           
     !  #]
     !  #[ allocate and init memory needed for this BUFR msg

     ! allocate the needed memory to store the encoded BUFR message
     ! our little test BUFR file is 6600 bytes, so 1650 words would do
     call InitBufrMsg(BufrMsg,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"InitBufrMsg")
     ! optional input: MaxBufrMsgSizeWords=25000 ! words
     ! default for this setting is: 1600000 words (6.1 MB)
     
     !  #]
     !  #[ define the descriptor list
     ! there are surely more efficient ways to do this, but for
     ! simplicitely, lets do it inside this loop for now

     num_defined_descr = 0

     call define_descr_list_EE_HDR(BufrMsg, num_descriptors, error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"define_descr_list_EE_HDR")

     num_defined_descr = num_defined_descr + num_descriptors

     call define_descr_list_l2b_geoloc(BufrMsg, max_num_profiles,&
                                       num_rangebins, num_descriptors, &
                                       error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"define_descr_list_l2b_geoloc")

     num_defined_descr = num_defined_descr + num_descriptors

     call define_descr_list_l2b_pcd(BufrMsg, max_num_profiles,&
                                    num_rangebins, num_descriptors, &
                                    error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"define_descr_list_l2b_pcd")

     num_defined_descr = num_defined_descr + num_descriptors

     call define_descr_list_l2b_wind(BufrMsg, max_num_profiles,&
                                     num_rangebins, num_descriptors, &
                                     error_flag)

     num_defined_descr = num_defined_descr + num_descriptors

     exp_num_of_exp_descr = num_defined_descr

     ! NOTE: filling sections 0 and 1 is required before calling
     ! any BUFR functions that use BUFR tables (like ExpandDescriptorList)
     ! because section 1 parameters determine the name of the
     ! BUFR tables to be used.
     ! However, since date and time are only available after reading
     ! some real L2BC geolocation datasets, these are filled here
     ! by dummy values, and will be set to proper values inside
     ! the brcloop below.
     call FillBufrMsgSections(BufrMsg,BEDITION,&
                              BCODE_CENTRE,&
                              BOBSTYPE,&
                              BSUBTYPE,&
                              BTABLE_LOCAL_VERSION,&
                              0,0,0,0,0,&
                              BTABLE_MASTER,&
                              BTABLE_MASTER_VERSION,&
                              BCODE_SUBCENTRE,&
                              nsubset,&
                              BCOMPRESSION_FLAG,&
                              error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"FillBufrMsgSections")

     ! expand the descriptor list (defines BufrMsg%ktdexp_size as well)
     call ExpandDescriptorList(BufrMsg,exp_num_of_exp_descr,error_flag,&
                               PrintList=.false.)
     !call ExpandDescriptorList(BufrMsg,exp_num_of_exp_descr,error_flag,&
     !                          PrintList=.true.)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"ExpandDescriptorList")
     
     ! check size of expanded list
     if (BufrMsg%ktdexp_size .ne. num_defined_descr) then
        print *,"ERROR: expected an expanded descriptor list size of: ",&
             num_defined_descr
        print *,"But the actual size seems to be: ",BufrMsg%ktdexp_size
        call program_abort(error_flag,"expanded descriptor check")
     end if

     !  #]

! TODO: change this loop to loop over wind results
     brcloop: do iBRC = start_BRC, end_BRC
        isubset = iBRC-start_BRC+1

        ! set the index right to start filling this subset
        call set_fill_index_to_start_subset(BufrMsg,isubset,error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"fill_one_element")

        !  #[ read the L2BC dataset to be converted
        print *,"Reading all datablocks for BRC ",iBRC

        call Init_L2BC_BRC_DataStructure(L2BC)

        ! read all datablocks
        call ReadL2BCfile(L2BC_Headers, filename, error_flag,&
                          L2BC            = L2BC,         &
                          Which_DSR       = iBRC,         &
                          L2C_flag        = L2C_flag,     &
                          ReadAll         = .true.          )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadL2BCfile")

        ! fill the date-time-DEM_intersection values using start-of-obs
        date = Get_Date_from_DateTime( L2BC%Geoloc_ADS%start_of_obs_datetime )
        time = Get_Time_from_DateTime( L2BC%Geoloc_ADS%start_of_obs_datetime )
        ! use Mie geolocation, since that one is more likely to
        ! intersect with the DEM and thus to be of any use.
        lat_of_DEM_intersection = &
             micro_degree_to_degree * &
             L2BC%Geoloc_ADS%Mie_Geolocation(1)%Lat_of_DEM_Intersection ! [deg]
        lon_of_DEM_intersection =  &
             micro_degree_to_degree * &
             L2BC%Geoloc_ADS%Mie_Geolocation(1)%Lon_of_DEM_Intersection ! [deg]
        alt_of_DEM_intersection =  &
             L2BC%Geoloc_ADS%Mie_Geolocation(1)%Alt_of_DEM_Intersection ! [m]
        !  #]
        if (iBRC .eq. start_BRC) then
           !  #[ fill the header (needs to be done only once per BUFR msg)
           print *,"adding BUFR header: "

           ! fill sections 0,1 again (since only at this point we
           ! know the proper date-time for this bufr msg)
           call FillBufrMsgSections(BufrMsg,BEDITION,&
                                    BCODE_CENTRE,&
                                    BOBSTYPE,&
                                    BSUBTYPE,&
                                    BTABLE_LOCAL_VERSION,&
                                    date%year,date%month,date%day,&
                                    time%hour,time%minute,&
                                    BTABLE_MASTER,&
                                    BTABLE_MASTER_VERSION,&
                                    BCODE_SUBCENTRE,&
                                    nsubset,&
                                    BCOMPRESSION_FLAG,&
                                    error_flag)
           if (error_flag .ne. no_error) &
                call program_abort(error_flag,"FillBufrMsgSections")
           !  #]
        end if
        !  #[ fill the values array with data

        isubset = iBRC-start_BRC+1
        print *,"adding BRC: ",iBRC," as subset: ",isubset

        ! NOTE: even though these are header items, having them in the
        !       descriptor list means you have to fill them for each
        !       and every subset, even if the values never change
        call bufr_fill_EE_HDR(BufrMsg,&
                              BCODE_SATID,BCODE_CENTRE,BCODE_SUBCENTRE,&
                              date,time,lat_of_DEM_intersection,&
                              lon_of_DEM_intersection,&
                              alt_of_DEM_intersection,product_name,&
                              error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"bufr_fill_EE_HDR")

        call bufr_fill_l2b_geoloc(BufrMsg,&
                                  L2BC%Geoloc_ADS,&
                                  max_num_profiles,num_rangebins,error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"bufr_fill_l2b_geoloc")

        call bufr_fill_l2b_pcd(BufrMsg, &
                               L2BC%Wind_PCD_ADS,&
                               L2BC%Mie_MDS,&
                               L2BC%Rayleigh_MDS,&
                               max_num_profiles,num_rangebins,error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"bufr_fill_l2b_pcd")

        call bufr_fill_l2b_wind(BufrMsg, &
                                L2BC%Mie_MDS,&
                                L2BC%Rayleigh_MDS, &
                                max_num_profiles,num_rangebins, error_flag,&
                                workaround_zero_rho=.true.)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"bufr_fill_l2b_wind")

        !  #]
        !  #[ deallocate the no longer needed L2BC data
        call Delete_L2BC_BRC_DataStructure(L2BC)
        !  #]
     end do brcloop
     !  #[ set some additional values and encode the BUFR msg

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
             key_lon_min, key_lon_max, RDBTYPE, BSUBTYPE, &
             date%year, date%month, date%day, &
             time%hour, time%minute, floor(time%second), &
             nsubset, BCODE_SATID, error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"Define_RDB_Key")
        
        ! pack RDB
        call Pack_RDB_Key_In_Section2(BufrMsg,key,error_flag)
        if (error_flag .ne. no_error) &
             call program_abort(error_flag,"Pack_RDB_Key_In_Section2")
        
     end if
     
     ! 3.0 encode message
     call EncodeBufrMsg(BufrMsg, exp_num_of_exp_descr, error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"EncodeBufrMsg")
     
     print *,"Size of encoded BUFR msg is: ",&
          GetBufrMsgSizeWords(BufrMsg)," words"
     print *,"Size of encoded BUFR msg is: ",&
          GetBufrMsgSizeBytes(BufrMsg)," bytes"
     !  #]
     !  #[ write the BUFR msg to file, and cleanup the memory used by it
     print *,"writing BUFR msg nr:",BufrMsgNr
     call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
     if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
     
     ! free the memory used by the encoded BUFR message
     call DeleteBufrMsg(BufrMsg,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"DeleteBufrMsg")
     !  #]
  end do bufrmsgloop
  !  #[ Close the BUFR file and cleanup some more memory
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")

  call Delete_L2BC_HDR_DataStructure(L2BC_Headers)
  !  #]
  print *,"--- done ---"
  !  #[ Error handlers
  goto 101

799 print *,"ERROR: could not read required value after commandline option!"
    goto 802 ! write argname and argvalue, print usage and stop

800 print *,"ERROR: could not convert value NumBRC given on the commandline"
    print *,"       to an integer."
    goto 802 ! write argname and argvalue, print usage and stop

801 print *,"ERROR: could not convert value NumBRC_per_BUFR_msg given on"
    print *,"       the commandline to an integer."
    goto 802 ! write argname and argvalue, print usage and stop

802 print *,"ERROR: trim(arg_name)  = ["//trim(arg_name)//"]"
    print *,"ERROR: trim(arg_value) = ["//trim(arg_value)//"]"
    print *,""
    call PrintUsage
    call program_abort(error_cmdline_options,"L2BC_ee2bufr")

101 continue
  !  #]
  !-------------------
contains
  !-------------------
  subroutine PrintUsage
    !  #[
    print *,"Usage:"
    print *,"  L2BC_ee2bufr <filename[without extension]>"
    print *,"       [optional: -NumBRC <count>]"
    print *,"       [optional: -NumBRCperBUFRmsg <count>]"
    print *,"       [optional: -ForceL2C]"
    print *,""
    print *,"Explanation of possible options:"
    print *,""
    print *,"-NumBRC: specifies how much BRCs will be converted to BUFR"
    print *,"         default is all BRC's, and specifying less is really"
    print *,"         only usefull during testing and development."
    print *,""
    print *,"-NumBRCperBUFRmsg: specifies how many BRCs will be packed in"
    print *,"         a single BUFR message. If the file contains more"
    print *,"         BRCs then multiple BUFR messages will be generated"
    print *,"         and written to the same BUFR output file."
    print *,"         If you have for some historic reason an upper limit"
    print *,"         on the size of the BUFR messages that you may use"
    print *,"         than this option should be used."
    print *,""
    print *,"-ForceL2C: since we have no L2C BUFR template defined yet"
    print *,"         converting an L2C file to BUFR will generate"
    print *,"         an error and abort the program."
    print *,"         If you really need to convert the L2B part of the L2C"
    print *,"         file to BUFR, than you may use this option."
    print *,"         Note that all L2C specific information will be"
    print *,"         lost, and will not be part of the generated BUFR file."
    print *,""
    print *,"-Verbose: print some debugging info"
    print *,""

  end subroutine PrintUsage
    !  #]                     
  !-------------------
end program L2BC_ee2bufr
