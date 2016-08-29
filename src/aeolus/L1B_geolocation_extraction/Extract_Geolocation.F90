program Extract_Geolocation
  !  #[ Description
  !     a standalone tool to extract lat, lon, date and time from 
  !     an L1B product file, and write it to an ascii file for further 
  !     processing
  !
  ! Modifications:
  ! 07-Jun-2011 J. de Kloe 
  ! 07-Jul-2011 J. de Kloe remove workarounds to read old L1B file versions
  ! 14-Nov-2012 J. de Kloe remove unused use imports
  ! 27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  ! 10-Jun-2015 J. de Kloe small adaptation of cmdline arg handling           
  ! 07-Jul-2015 J. de Kloe small bugfix in reading of L1B file
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE EE_CFI_DataTypes, only: DateTime_1_after_or_eq_2, &
        FAdoxy, GetIntAus, GetIntAuc, &
       DateTimeType, DateTime2String, missing_indicator_IntAl, &
       missing_indicator_FAdoxy
  ! IntAl,IntAuc, IntAus, 
  USE L1B_Data_Extraction, only: L1B_IteratorType, L1B_ResultType, &
       init_L1B_Iterator, get_num_results, extract_next_L1B_result

  ! support modules
  USE Logging, only: logmsg,log_info,log_progress,&
                     log_error, program_abort
  ! log_debug,log_warn,&
  USE ErrorHandler, only: no_error, &
       !error_no_data_selected, error_allocate, error_reading_file, 
       error_writing_file, &
       error_opening_file, error_programming, error_cmdline_options, &
       stop_iteration, request_program_to_stop
  USE Numerics, only: r8_
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus, bs
  USE StringTools, only: Split_path_and_filename
  USE AeolusConstants, only: Mie_Channel !, Rayleigh_Channel
  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  character(len=256) :: L1B_filename
  character(len=256) :: NWPmetadataFilename
  integer            :: error_flag, nr_of_arguments

  !  #]
  !  #[ Main Program code

  ! init
  error_flag = no_error
  L1B_filename(:) = ' '
  NWPmetadataFilename(:) = ' '

  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) THEN
     call program_abort(error_cmdline_options,'InitReadL1BfileModule')
  END IF

  ! commandline handling

  ! read the L1B filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()

  IF (nr_of_arguments .lt. 1) THEN
     call print_usage
     call program_abort(error_cmdline_options,'Extract_Geolocation')
  END IF

  ! get the input L1B filename
  call getarg_aeolus(1,L1B_filename)

  if (trim(L1B_filename) .eq. '-h') then
     call print_usage
     call program_abort(request_program_to_stop,'Extract_Geolocation')
  end if

  IF (nr_of_arguments .lt. 2) THEN
     call print_usage
     call program_abort(error_cmdline_options,'Extract_Geolocation')
  END IF

  ! get the output NWP metadata filename
  call getarg_aeolus(2,NWPmetadataFilename)

  ! this routine reads the L1B datafile, and produces a small text file
  ! describing the measurement geometry (date,time,lat,lon)
  ! needed to retrieve NWP data 

  call do_geoloc_extraction(trim(L1B_filename), &
                            trim(NWPmetadataFilename), error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted do_geoloc_extraction")
     call program_abort(error_flag,"do_geoloc_extraction")
  END IF

  !  #]
contains
  !---------------------------------------------------------
  subroutine do_geoloc_extraction(L1Bfilename,NWPmetadataFilename,error_flag)
    !  #[ 
    character(len=*), intent(in)  :: L1Bfilename
    character(len=*), intent(in)  :: NWPmetadataFilename
    integer,          intent(out) :: error_flag

    ! local variables
    integer :: i, Num_BRC, status, num_results
    integer :: fileunit_hdr
    integer :: fileunit_body
    character(len=19)  :: datetime_string
    character(len=256) :: NWPmetadataFilename_hdr
    character(len=256) :: NWPmetadataFilename_body
    character(len=6)   :: iBRC_txt
    real(FAdoxy)       :: lat,lon
    logical :: ReadCal, ReadMieCorePars
    
    ! a struct to hold the necessary input data for the processor
    TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
    TYPE(L1B_HDR_DataType) :: L1B_Headers
    TYPE(L1B_IteratorType) :: L1B_Iterator
    type(L1B_ResultType)   :: L1B_Result
    
    ! init
    call logmsg(log_progress,"start of Geolocation extraction ...")
    error_flag = no_error

    ! initialise the L1B datastructure, but do not yet allocate its 
    ! substructures, that is only possible after reading the L1B_SPH
    call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
    
    ! this read routine will automatically only allocate the
    ! selected dataset (geoloc in this case) so no explicit
    ! call to Allocate_L1B_BRC_DataStructure is needed
    call ReadL1Bfile(L1B_Headers, L1Bfilename, error_flag, &
                     ReadHeaders=.true.)
    IF (error_flag .ne. no_error) return

    Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
    allocate(L1B(Num_BRC), stat=status)
    if (status .ne. 0) return

    ReadMieCorePars = .true.
    ReadCal = .true.
    
    DO i = 1,Num_BRC
       write(iBRC_txt,"(i6)",err=995) i
       call logmsg(log_info,"Reading data from BRC: "//&
                   trim(adjustl(iBRC_txt)))

       call Init_L1B_BRC_DataStructure(L1B(i))

       if (i .gt. 1) then
          ReadMieCorePars = .false.
          ReadCal = .false.
       end if
       
       ! read only the binary Geolocation data for this BRC
       call ReadL1Bfile(L1B_Headers, L1Bfilename, error_flag, &
                        L1B=L1B(i), Which_DSR=i, &
                        ReadGeoloc=.true., ReadPCD=.true.,&
                        ReadGWD =.true., ReadMeas=.true.,&
                        ReadMieCorePars=ReadMieCorePars, &
                        ReadCal=ReadCal,&
                        ReadUS=.true., ReadWV=.true.)
       IF (error_flag .ne. no_error) return
    END DO

    ! extra safety check
    IF (trim(NWPmetadataFilename) .eq. "[undefined]") THEN
       error_flag = error_opening_file
       call logmsg(log_error,"do_geoloc_extraction: "//&
            "no output filename was defined for NWP metadata")
       return
    END IF

    ! create the NWP metadata files
    NWPmetadataFilename_hdr  = trim(NWPmetadataFilename)//".hdr"
    NWPmetadataFilename_body = trim(NWPmetadataFilename)//".body"

    fileunit_hdr = get_lun()
    IF (fileunit_hdr .lt. 0) THEN
       error_flag = error_writing_file
       call logmsg(log_error,"do_geoloc_extraction: "//&
            "no free fileunits seem available when trying to open"//&
            "outfile: "//trim(NWPmetadataFilename_hdr))
       return
    END IF 

    open(unit=fileunit_hdr,file=NWPmetadataFilename_hdr,status="replace",&
         action="write",form="FORMATTED",ERR=996)

    write(fileunit_hdr,'(a)',err=998) " #hdr"
    write(fileunit_hdr,'(a)',err=998) " "
    write(fileunit_hdr,'(a)',err=998) ' statid = "AEOLUS"'
    write(fileunit_hdr,'(a)',err=998) " stalt = NULL"
    write(fileunit_hdr,'(a)',err=998) " obstype = 6"
    write(fileunit_hdr,'(a)',err=998) " codetype = 187"
    write(fileunit_hdr,'(a)',err=998) " sensor = 666"
    write(fileunit_hdr,'(a)',err=998) " areatype = 2"
    write(fileunit_hdr,'(a)',err=998) " sat.len = 1"
    write(fileunit_hdr,'(a)',err=998) " "
    write(fileunit_hdr,'(a)',err=998) &
         "   date   time        lat           lon    body.len   seqno"

    fileunit_body = get_lun()
    IF (fileunit_body .lt. 0) THEN
       error_flag = error_writing_file
       call logmsg(log_error,"do_geoloc_extraction: "//&
            "no free fileunits seem available when trying to open"//&
            "outfile: "//trim(NWPmetadataFilename_body))
       return
    END IF

    open(unit=fileunit_body,file=NWPmetadataFilename_body,status="replace",&
         action="write",form="FORMATTED",ERR=997)
  
    write(fileunit_body,'(a)',err=999) " #body"
    write(fileunit_body,'(a)',err=999) " "
    write(fileunit_body,'(a)',err=999) " an_depar = NULL"
    write(fileunit_body,'(a)',err=999) " fg_depar = NULL"
    write(fileunit_body,'(a)',err=999) " fg_check_1 = NULL"
    write(fileunit_body,'(a)',err=999) " fg_check_2 = NULL"
    write(fileunit_body,'(a)',err=999) " "
    write(fileunit_body,'(a)',err=999) &
         " varno   obsvalue      aux_1      press   entryno"

    ! extra safety check
    IF (.not. associated(L1B_Headers%SPH%Geolocation_DSD)) THEN
       error_flag = error_programming
       call logmsg(log_error,"do_geoloc_extraction: "//&
            "L1B%Geolocation_DSD seems not associated")
       return
    END IF

    ! for our Test_TN3_1_0027_Pauls_4BRC_case test file we have:
    ! for the Mie_channel:
    ! switches: f,f,t gives    4 results
    ! switches: t,f,t gives    4 results
    ! switches: f,t,t gives  120 results (30*4)
    ! switches: t,t,t gives  120 results (30*4)
    ! switches: f,f,f gives   96 results (24*4)
    ! switches: t,f,f gives    0 results
    ! switches: f,t,f gives 2880 results (30*96)
    ! switches: t,t,f gives    0 results
    ! for the Rayleigh_channel:
    ! switches: f,f,t gives    4 results
    ! switches: t,f,t gives    4 results
    ! switches: f,t,t gives  120 results (30*4)
    ! switches: t,t,t gives  120 results (30*4)
    ! switches: f,f,f gives   96 results (24*4)
    ! switches: t,f,f gives   96 results
    ! switches: f,t,f gives 2880 results (30*96)
    ! switches: t,t,f gives 2789 results
    
    call init_L1B_Iterator(L1B_Headers, L1B, Mie_channel, &
                           extract_only_valid_wind_results=.false., &
                           report_on_measurement_level=.false., &
                           report_DEM_intersection_only=.true., &
                           L1B_Iterator=L1B_Iterator)

    call get_num_results(L1B_Iterator, num_results, error_flag)
    print *,"num_results = ",num_results

    ! loop over the BRC's in this L1B file
    call logmsg(log_info,"starting Geolocation extraction")

    i=0
    extract_loop: DO
       call extract_next_L1B_result(L1B_Iterator, L1B_Result, error_flag)
       if (error_flag .eq. stop_iteration) then
          error_flag = no_error
          exit extract_loop
       end if
       if (error_flag .ne. no_error) return
       i = i + 1

       ! use the extracted data
       write(iBRC_txt,"(i6)",err=995) i
       call logmsg(log_info,"Geolocation extracted for BRC: "//&
                   trim(adjustl(iBRC_txt)))

       ! write data to the NWP metadata file
       datetime_string = DateTime2String(L1B_Result%DateTime)
       print *,"datetime: ",datetime_string

       if (L1B_Result%Geoloc_of_DEM_Intersection%&
               lat_of_DEM_intersection .ne. missing_indicator_IntAl) then
          lat = 1.e-6_r8_*L1B_Result%&
               Geoloc_of_DEM_Intersection%lat_of_DEM_intersection
       else
          lat = missing_indicator_FAdoxy
       end if

       if (L1B_Result%Geoloc_of_DEM_Intersection%&
               lon_of_DEM_intersection .ne. missing_indicator_IntAl) then
          lon = 1.e-6_r8_*L1B_Result%&
               Geoloc_of_DEM_Intersection%lon_of_DEM_intersection
       else
          lon = missing_indicator_FAdoxy
       end if

       print *,"REALACC(6)"
       print *,"lat = ",lat," lon = ",lon
       print *,"ENDREALACC"

       write(fileunit_hdr,'(a8,1x,a6,1x,2(f11.6,1x),i6,i6)',err=999) &
            datetime_string(1:8),datetime_string(10:15),&
            lat,lon,&
            1,i
       write(fileunit_body,'(i6,1x,3(f10.1,1x),i6)',err=999) &
            187, 1._r8_, 90._r8_, real(i,r8_), i
    END DO extract_loop

    ! close the NWP metadata files
    close(unit=fileunit_hdr)
    call free_lun(fileunit_hdr)
    close(unit=fileunit_body)
    call free_lun(fileunit_body)

    ! free allocated memory when done with the complete input file
    DO i = 1,Num_BRC
       call Delete_L1B_BRC_DataStructure(L1B(i))
    END DO
    deallocate(L1B)
    
    call Delete_L1B_HDR_DataStructure(L1B_Headers)

    call logmsg(log_progress,"end of Geolocation extraction ...")

    return

995 error_flag = error_programming
    call logmsg(log_error,"Error in do_geoloc_extraction: "//&
                "Could not convert BRC counter to a 6 digit string")
    return

996 error_flag = error_opening_file
    call logmsg(log_error,"do_geoloc_extraction: "//&
         "could not open outputfile: "//trim(NWPmetadataFilename_hdr))
    return

997 error_flag = error_opening_file
    call logmsg(log_error,"do_geoloc_extraction: "//&
         "could not open outputfile: "//trim(NWPmetadataFilename_body))
    return

998 error_flag = error_writing_file
    call logmsg(log_error,"do_geoloc_extraction: "//&
         "could not write to outputfile: "//trim(NWPmetadataFilename_hdr))
    return

999 error_flag = error_writing_file
    call logmsg(log_error,"do_geoloc_extraction: "//&
         "could not write to outputfile: "//trim(NWPmetadataFilename_body))
    return

  end subroutine Do_geoloc_extraction
    !  #]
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
    print *,"       <NWP metadatafilename> "
    print *,"============================================"
    
  end subroutine print_usage
  !  #]
  !---------------------------------------------------------
end program Extract_Geolocation
