module cope_odb_server_mod
 ! Procedures related to the COPE odb server demonstration.

 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module, only : mpl_nproc, mpl_myrank, mpl_barrier, mpl_broadcast
 use yomhook   , only : lhook, dr_hook
 use ifsobs_abort_mod

 implicit none

contains

subroutine cope_read_from_odb_server(out_dbase,an_date,an_time,npools_per_group_per_pe,config_filename)

 implicit none

 class(dbase), intent(inout)       :: out_dbase
 character(len=*), intent(in)      :: an_date
 character(len=*), intent(in)      :: an_time
 integer(kind=jpin), intent(in)    :: npools_per_group_per_pe
 character(len=*), intent(in)      :: config_filename
 integer(kind=jpin)                :: rc
 integer(kind=jpin),allocatable    :: groupids(:),reportypes(:)
 integer(kind=jpin)                :: ngroups
 integer(kind=jpin)                :: npools
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: in_dbase => null()
 type(dbase_view)                  :: view
 integer(kind=jpin)                :: poolid
 integer(kind=jpin)                :: nproc, procid
 integer(kind=jpin)                :: i, j, nrows_tot
 character(len=long_strlen)        :: server_request
 character(len=strlen)             :: database,yyyymmdd,hhmm,expclass,mfbofb,stream,expver
 logical                           :: by_reportype
 real(kind=jprl)                   :: start_time, end_time
 real(kind=jprl)                   :: start_stage, end_stage, stage_time
 real(kind=jprl)                   :: start_convert, end_convert, convert_time
 real(kind=jprl), external         :: util_walltime  ! from ifsaux/support/drhook.c
 real(kind=jprl)                   :: zhook_handle

 if (lhook) call dr_hook('cope_read_from_odb_server',0,zhook_handle)

 nproc  = mpl_nproc()
 procid = mpl_myrank()

 ! Read IFS observation requirements configuration file
 call read_ifs_required_obs_config(config_filename,groupids,reportypes,by_reportype)

 ngroups = size(groupids,dim=1)
 npools = ngroups * npools_per_group_per_pe * nproc

 ! Demo conifguration:  this will already be known inside IFS
 yyyymmdd = trim(an_date)
 hhmm     = trim(an_time)
 expclass = 'RD'
 mfbofb   = 'OFB'
 stream   = 'oper'
 expver   = 'qu12'
 database = 'localhost'
 
 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init("odbserver")
 in_dbase => db_factory%create_dbase(nproc,procid)

 ! Start the timer
 start_time = util_walltime()
 stage_time = 0
 convert_time = 0

 nrows_tot = 0

 ! Loop over groups ! TODO: OMP ON THIS LOOP
 do i=1,ngroups

    if(by_reportype)then 
        server_request = prepare_odb_server_request(groupids(i),expclass,yyyymmdd,hhmm,mfbofb,stream,expver,database,reportypes(i))
    else
        server_request = prepare_odb_server_request(groupids(i),expclass,yyyymmdd,hhmm,mfbofb,stream,expver,database)
    endif
 
    start_stage = util_walltime()

    ! STAGE the odb server for this group   
    rc = in_dbase%open(server_request,"r",npools=npools_per_group_per_pe*nproc)

    end_stage   = util_walltime()
    stage_time = stage_time + (end_stage - start_stage)

    ! Loop over local pools
    do j=1,in_dbase%nlocal_pools
       poolid = in_dbase%local_pool_ids(j)

       ! Retrieve data from the server for this partition
       rc = in_dbase%export(view,poolno=poolid)
   
       start_convert = util_walltime()

       ! Convert into odb1 in-memory
       rc = out_dbase%import(view,poolno=((i-1)*npools_per_group_per_pe*nproc)+poolid)

       ! Timing diagnostics
       end_convert = util_walltime()
       convert_time = convert_time + (end_convert - start_convert)

       nrows_tot = nrows_tot + view%nrows

       call view%destroy()
    enddo   
  
    rc = in_dbase%close()
 enddo

 call mpl_barrier()
 end_time = util_walltime()

 if(procid==1)then
    write(0,*) 'PE ',procid,' :: Processing complete - ',nrows_tot, 'rows of data ingested from odb server into odb1.'
    write(0,*) ' Timing info: '
    write(0,*) '   Staging              : ',stage_time,' secs'
    write(0,*) '   In-memory conversion : ',convert_time, ' secs'
    write(0,*) '   Total time           : ',end_time-start_time, ' secs'
 endif

 ! Tidy up
 call in_dbase%destroy()
 call db_factory%final()

 if(allocated(reportypes)) deallocate(reportypes)
 if(allocated(groupids))   deallocate(groupids)

 if (lhook) call dr_hook('cope_read_from_odb_server',1,zhook_handle)

end subroutine cope_read_from_odb_server

function prepare_odb_server_request(groupid,expclass,yyyymmdd,hhmm, &
                                       mfbofb,stream,expver,database,  &
                                       reportype) result(server_request)

      integer(kind=jpin), intent(in)            :: groupid
      character(len=2),   intent(in)            :: expclass
      character(len=8),   intent(in)            :: yyyymmdd
      character(len=*),   intent(in)            :: hhmm
      character(len=3),   intent(in)            :: mfbofb
      character(len=4),   intent(in)            :: stream
      character(len=4),   intent(in)            :: expver
      character(len=*),   intent(in)            :: database
      integer(kind=jpin), intent(in),optional   :: reportype
      character(len=long_strlen)                :: server_request
      character(len=4)                          :: groupid_str
      character(len=10)                         :: reportype_str

      write (groupid_str, "(I4)") groupid
      groupid_str = adjustl(groupid_str)

      if(present(reportype))then
        write (reportype_str, "(I10)") reportype
        reportype_str = adjustl(reportype_str)
      else
        reportype_str = groupid_str
      endif

      server_request = "local://{verb},class="//expclass//",date="//yyyymmdd//",time="//trim(hhmm)//",type="//mfbofb &
                    & //",obsgroup="//trim(groupid_str)//",stream="//stream//",expver="//expver

      if(present(reportype))  server_request = trim(server_request) // ",reportype="//trim(reportype_str)

      server_request = trim(server_request) // ",odbPathNameSchema='{date}/{time}/{obsgroup}/{reportype}.odb', odbServerRoots='~/data/root',&
                    & partitionsInfo='~/data/partitions_info_"//trim(reportype_str)//".txt'"// &
                    & ",n_parts={n_parts},database="//trim(database)


end function prepare_odb_server_request

                
subroutine read_ifs_required_obs_config(filename,groups,reportypes,by_reportype)

     implicit none

     character(len=*),intent(in)                    :: filename
     integer(kind=jpin), allocatable, intent(inout) :: groups(:)
     integer(kind=jpin), allocatable, intent(inout) :: reportypes(:)
     logical, intent(inout)                         :: by_reportype
     integer(kind=jpin)                             :: file_handle
     integer(kind=jpin)                             :: i,n,n_lines
     integer(kind=jpin)                             :: rc, procid
     character(len=strlen)                          :: line_str
     
     ! Only master task reads file, (results are broadcasts to all other PEs)
     procid = mpl_myrank()

     if(procid == 1)then

         write(0,*) 'Opening IFS observation requirements configuration file : ',trim(filename)
         
         open(newunit=file_handle,file=filename,status="old",iostat=rc)
         if(rc /= 0)then
             write(0,*) 'Problem opening file : ',trim(filename)
             call ifsobs_abort()
         endif

         n_lines = count_content_lines_in_file(file_handle)

         ! Read the header
         read(file_handle,'(a)',iostat = rc) line_str
         if(rc /= 0)then
            write(0,*) 'ERROR: problem reading line from file: ',trim(filename)
            call ifsobs_abort()
         endif

         if(trim(line_str) == "group")then   ! TODO: make less fragile
            by_reportype = .false.
         else
            by_reportype = .true.
         endif

         n = n_lines - 1  ! One header line

         if(n<1)then
            write(0,*) 'Error: IFS observation requirements configuration file is empty : ',trim(filename)
            call ifsobs_abort()
         endif

         allocate(groups(n))
         groups(:) = -1
         if(by_reportype)then
             allocate(reportypes(n))
             reportypes(:) = -1
         endif

         ! Read the content
         i = 0
         do
             read(file_handle,'(a)',iostat=rc) line_str
             if(rc /= 0) exit

             if(trim(line_str) == "") cycle
             i = i + 1

             if(i > n)then
                write(0,*) 'ERROR: something has gone wrong counting the data lines in the config file : ',trim(filename)
                write(0,*) '       Would have tried to write beyond array bounds so aborting.'
                call ifsobs_abort()
             endif

             if(by_reportype)then
                read(line_str,*,iostat=rc) reportypes(i),groups(i)
                if(rc /= 0)then
                    write(0,*) 'ERROR: unexpected format for file: ',trim(filename)
                    write(0,*) '   Entry : ',i
                    write(0,*) trim(line_str)
                    write(0,*) 'Should have format : reportype  group'
                    call ifsobs_abort()
                endif
             else
                read(line_str,*,iostat=rc) groups(i)
                if(rc /= 0)then
                    write(0,*) 'ERROR: unexpected format for file: ',trim(filename)
                    write(0,*) '   Entry : ',i
                    write(0,*) trim(line_str)
                    write(0,*) 'Should have format : group'
                    call ifsobs_abort()
                endif
             endif
         enddo
        
         ! Print which groups/reportypes have been requested
         write(0,*) 'Finished reading IFS observation requirements configuration file : ',trim(filename)
         write(0,*) 'The following observations will be requested from ODB server : '
         if(by_reportype)then
             write(0,*) ' Reportype    Groupid'
         else
             write(0,*) ' Groupid'
         endif

         do i=1,n
             if(by_reportype)then
                write(0,*) reportypes(i), groups(i)
             else
                write(0,*) groups(i)
             endif
         enddo

     endif
   
     call broadcast_results_to_all(by_reportype,groups,reportypes)

end subroutine read_ifs_required_obs_config

subroutine broadcast_results_to_all(by_reportype,groups,reportypes)
        implicit none
        logical, intent(inout)                           :: by_reportype
        integer(kind=jpin), allocatable, intent(inout)   :: groups(:)
        integer(kind=jpin), allocatable, intent(inout)   :: reportypes(:)
        integer(kind=jpin)                               :: procid
        integer(kind=jpin)                               :: ibuf(2)
        integer(kind=jpin)                               :: itag,n

        procid = mpl_myrank()

        ibuf(:) = -1

        ! Prepare the first send buffer
        if(procid == 1)then
             ! Fill buffer with info for broadcast to other PEs  
             ! Whether in reportype or group mode
             ibuf(1) = 0
             if(by_reportype) ibuf(1) = 1

             ! Number of entries
             n = size(groups,dim=1)
             ibuf(2) = n
        endif

        ! Broadcast results to other PEs
        itag=5555
        call mpl_broadcast(   &
           &   ibuf,  &
           &   kroot=1,        &
           &   ktag=itag)

        ! Unpack ibuf (contains by_reportype and n)
        if(procid /= 1)then

            by_reportype = .false.
            if(ibuf(1)==1) by_reportype = .true.

            n = ibuf(2)
            allocate(groups(n))
            groups(:) = -1

            if(by_reportype)then
                allocate(reportypes(n))
                reportypes(:) = -1
            endif
        endif

        itag=5556
        call mpl_broadcast(   &
           &   groups,         &
           &   kroot=1,        &
           &   ktag=itag)

        itag=5557
        if(by_reportype)then
             call mpl_broadcast(   &
               &   reportypes,     &
               &   kroot=1,        &
               &   ktag=itag)
        endif

end subroutine broadcast_results_to_all


function count_content_lines_in_file(file_handle) result(n_lines)
        ! Counts the number of content lines in the file.
        ! Empty lines are skipped.
        implicit none

        integer(kind=jpin), intent(in) :: file_handle
        integer(kind=jpin)             :: rc
        integer(kind=jpin)             :: n_lines
        character(len=strlen)          :: line_str

        n_lines = 0
        do
            read(file_handle,*, iostat = rc) line_str
            if(rc /= 0) exit
            if(trim(line_str) /= "") n_lines = n_lines + 1
        enddo

        rewind(file_handle)

end function count_content_lines_in_file

end module cope_odb_server_mod

