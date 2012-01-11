PROGRAM obstat_add_grib
!
! DESCRIPTION
! -----------
!
! Accumulate non normalised gridded statistics. It updates also the end time
! validity of statistics
! The program input is a single file containing previous non-normalized stats
! concatenated with the statistics to accumulate
! The program starts by browsing the file the know its content (nbr channels, flags, ...)
! Having these info, the program accumulate stats with respect to statistics structure
! Checks are performed to ensure the consistency of metadata associated to statistics to
! accumulate
!
! INTERFACE
! ---------
!  Standalone program obstat_add_grib
!
! EXTERNAL
! --------
!  GRIB_API
!
!
! MODIFICATION
! ------------
!
! M. DAHOUI           ECMWF        2009/01       *Original*
!
use grib_api

implicit none 

integer, parameter  :: iundef=-9999
real, parameter     :: rundef=9999.

integer, parameter  :: &
    maxhours=24      ,&
    maxchan=400      

integer :: nbrpts
integer :: igrib, igrib2,ifile
integer :: idate, iret
integer :: ik, il, ifield, ip, iparam
integer :: yy,mm,dd,hh
integer :: yy_end(maxhours),mm_end(maxhours),dd_end(maxhours),hh_end(maxhours)
integer :: maxch


integer, dimension(maxchan) :: ifiles_out=-1
integer, dimension(maxhours):: idates=-1

integer :: idim1, idim2, idim3, idim4, idim5, idim6, idim7, idim8

! variables used to read grib indexes
integer, allocatable :: ihours(:), iparams(:), iphases(:), &
          ilevels1(:), ilevels2(:), iflags(:), ifovs(:)
integer :: iparams_size, iflags_size, iphases_size, &
           ihours_size, ilevels1_size,ilevels2_size,&
          ifovs_size


integer :: grib_idx


real, allocatable :: &
    array(:,:,:,:,:,:,:)  ,&
    array_num(:,:,:,:,:,:)  ,&
    array2(:)

character (len=240)::file_gr="",&
                     index_file,&
                     file_gr_o="",&
                     file_gr_out=""

character (len=4)  :: clev="_CH_"

logical :: lct, lpress, lsplit=.true., lnormalize=.false.

integer :: tmpl, icodetype, ivarno, igsat, igsensor,idatastream,ifov
real    :: zgrnorth, zgrsouth, zgrwest, zgreast

integer :: tmpl_1, icodetype_1, ivarno_1, igsat_1, igsensor_1, idatastream_1    ,&
           nbrpts_1, nrlat_1 
real    :: zgrnorth_1, zgrsouth_1, zgrwest_1,&
           zgreast_1
character (len=20) :: cgrid,cgrid_1

!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------

 NAMELIST /input/file_gr,file_gr_o,lsplit,lnormalize

 lpress=.false.
 PRINT*,'BEGIN of obstat_add_grib.F90'


 read(*,input)

 if (file_gr_o=="") file_gr_o=trim(file_gr)

 if (TRIM(file_gr) == "" ) then
   PRINT*, "No grib file to add. Abort"
   STOP
 endif

!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------

  index_file=trim(file_gr)//".idx"   ! construct idx file from input grib file
  call grib_index_read(grib_idx,index_file)

  ! Read dimensions and values of indexed grib variables
  ! if the variable has the dimension 1, it's not present in the index. In that case, set the size to 1

  ! hours
    call grib_index_get_size(grib_idx,'dataTime',ihours_size,iret)
    if (iret /= 0 ) ihours_size=1
    allocate(ihours(ihours_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataTime',ihours)

  ! diagnostics
    call grib_index_get_size(grib_idx,'observationDiagnostic',iparams_size,iret)
    if (iret /= 0 ) iparams_size=1
    allocate(iparams(iparams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'observationDiagnostic',iparams)

    ! data selection
    call grib_index_get_size(grib_idx,'dataSelection',iflags_size,iret)
    if (iret /= 0 ) iflags_size=1
    allocate(iflags(iflags_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataSelection',iflags)

    ! phases (Asce/Desce orbits & setting/rising occultations)
    ! if the phases are present and the "full orbit"/"all ocultations" are requested set lmerge_orbit to true
    call grib_index_get_size(grib_idx,'phase',iphases_size,iret)
    if (iret /= 0 ) iphases_size=1
    allocate(iphases(iphases_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'phase',iphases)

    ! Levels/channels. Set llpress to true if the pressure is the vertical coordinate
    call grib_index_get_size(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1_size,iret)
    if (iret /= 0 ) ilevels1_size=1
    allocate(ilevels1(ilevels1_size))
    allocate(ilevels2(ilevels1_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1)
    if (iret == 0 ) ilevels2=ilevels1

    ! Scan positions
    call grib_index_get_size(grib_idx,'scanPosition',ifovs_size,iret)
    if (iret /= 0 ) ifovs_size=1
    allocate(ifovs(ifovs_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scanPosition',ifovs)



  lct=.false.
  loopdim1: do idim1=1, ilevels1_size
    if ( ilevels1_size .gt. 1 ) then
      call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
    endif
    if (lsplit) lct=.false.
    loopdim2: do idim2=1, iphases_size
      if ( iphases_size .gt. 1 ) call grib_index_select(grib_idx,'phase',iphases(idim2))
      loopdim3: do idim3=1, iflags_size
        if ( iflags_size .gt. 1 ) call grib_index_select(grib_idx,'dataSelection',iflags(idim3))
        loopdim4: do idim4=1, iparams_size
         if ( iparams_size .gt. 1 ) call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim4))
         loopdim5: do idim5=1, ifovs_size
          if ( ifovs_size .gt. 1 ) call grib_index_select(grib_idx,'scanPosition', ifovs(idim5))
          loopdim6: do idim6=1, ihours_size
           if ( ihours_size .gt. 1 ) call grib_index_select(grib_idx,'dataTime', ihours(idim6))
             call grib_new_from_index(grib_idx,igrib, iret)
             loopidx: do while (iret /= GRIB_END_OF_INDEX) 
              call grib_get(igrib,'phase', iphases(idim2)) 
              call grib_get(igrib,'dataSelection',iflags(idim3))
              call grib_get(igrib,'observationDiagnostic',iparams(idim4))
              call grib_get(igrib,'scanPosition',ifovs(idim5))
              call grib_get(igrib,'dataTime',ihours(idim6))
              call grib_get(igrib,'dataDate', idate)
              call grib_get(igrib,'yearOfEndOfOverallTimeInterval', yy)
              call grib_get(igrib,'monthOfEndOfOverallTimeInterval', mm)
              call grib_get(igrib,'dayOfEndOfOverallTimeInterval', dd)
              call grib_get(igrib,'hourOfEndOfOverallTimeInterval', hh)
              if (idates(idim6)==-1) then
                 yy_end(idim6)=yy
                 mm_end(idim6)=mm
                 dd_end(idim6)=dd
                 hh_end(idim6)=hh
                 idates(idim6)=idate
              else
                 yy_end(idim6)=max(yy_end(idim6),yy)
                 mm_end(idim6)=max(mm_end(idim6),mm)
                 dd_end(idim6)=max(dd_end(idim6),dd)
                 hh_end(idim6)=max(hh_end(idim6),hh)
                 idates(idim6)=min(idates(idim6),idate)
              endif
              call grib_get(igrib,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
              call grib_get(igrib,'scaledValueOfSecondFixedSurface',ilevels2(idim1))
              if ( ilevels2(idim1) /= -1 ) then
                 lpress=.true.
                 clev='_PR_'
              else
                 ilevels2(idim1)=ilevels1(idim1)
              endif
              if (.not.lct .and. idim3==1) then
               if (lsplit) then
                 write(file_gr_out,'(A,A4,I6.6,A1,I6.6,A1,I4.4,I2.2)') TRIM(file_gr_o),clev,&
                 ilevels1(idim1),'_',ilevels2(idim1),'.',yy,mm
                 call grib_open_file(ifiles_out(idim1),file_gr_out,'w')
               else
                write(file_gr_out,'(A,A4)') TRIM(file_gr_o),'_new'
                call grib_open_file(ifiles_out(1),file_gr_out,'w')
               endif
               lct=.true.
              endif
              if (.not.allocated(array)) then
                call grib_get(igrib,'numberOfDataPoints',nbrpts)
                allocate(array(ihours_size,ifovs_size,iparams_size,iflags_size,iphases_size,1,nbrpts))
                allocate(array2(nbrpts))
                array2=0.
                array=0.
              endif
              call grib_get(igrib,'values',array2)
              where (array2 .ne. rundef) array(idim6,idim5,idim4,idim3,idim2,1,:)=&
                    array(idim6,idim5,idim4,idim3,idim2,1,:)+array2
              call grib_release(igrib)
              call grib_new_from_index(grib_idx,igrib, iret)
             enddo loopidx
          enddo loopdim6
         enddo loopdim5
        enddo loopdim4
      enddo loopdim3
    enddo loopdim2



    if (lnormalize) then
      Print*, 'Normalizing data'
      allocate(array_num(ihours_size,ifovs_size,iflags_size,iphases_size,1,nbrpts))
      do idim4=1, iparams_size
        if (iparams(idim4) == 198) array_num(:,:,:,:,:,:)=array(:,:,idim4,:,:,:,:)
      enddo
      do idim2=1, iphases_size
       do idim3=1, iflags_size
        do idim4=1, iparams_size
         do idim5=1, ifovs_size
          do idim6=1, ihours_size
           do ip=1, nbrpts
            if (array_num(idim6,idim5,idim3,idim2,1,ip) /= 0 ) then
             if ( (iparams(idim4) .ne. 198) .and. mod(iparams(idim4),2) .eq. 0) then
              array(idim6,idim5,idim4,idim3,idim2,1,ip)=array(idim6,idim5,idim4,idim3,idim2,1,ip)&
               /array_num(idim6,idim5,idim3,idim2,1,ip)
             endif
            endif
           enddo
          enddo
         enddo
        enddo
       enddo
      enddo

      do idim2=1, iphases_size
       do idim3=1, iflags_size
        do idim4=1, iparams_size
         do idim5=1, ifovs_size
          do idim6=1, ihours_size
           do ip=1, nbrpts
            if (array_num(idim6,idim5,idim3,idim2,1,ip) /= 0 ) then
             if ( (iparams(idim4) .ne. 198) .and. mod(iparams(idim4),2) .eq. 1) then
              ifield=iparams(idim4)
              ik=-1
              do il=1, iparams_size
               if (iparams(il) == ifield-1) ik=il
              enddo
              if (ik==-1)  STOP
               array(idim6,idim5,idim4,idim3,idim2,1,ip)=array(idim6,idim5,idim4,idim3,idim2,1,ip)&
                   /array_num(idim6,idim5,idim3,idim2,1,ip)-&
                   array(idim6,idim5,ik,idim3,idim2,1,ip)**2
               array(idim6,idim5,idim4,idim3,idim2,1,ip)=sqrt(max(0.,array(idim6,idim5,idim4,idim3,idim2,1,ip)))
             endif
            endif
           enddo
          enddo
         enddo
        enddo
       enddo
      enddo
      deallocate(array_num)
!    else
!      Print*, 'Adding data for flag', iflags(idim3)
    endif

    do idim4=1, iparams_size
      if ( iparams(idim4) .ne. 198 ) then
       where(array(:,:,idim4,:,:,:,:)==0) array(:,:,idim4,:,:,:,:)=rundef
      endif
    enddo

    ! Resulted grib file
    call grib_open_file(ifile,file_gr,'r')
    call grib_new_from_file(ifile,igrib2, iret)
    call grib_close_file(ifile)
  

    do idim2=1, iphases_size
     do idim3=1, iflags_size
      do idim4=1, iparams_size
       do idim5=1, ifovs_size
        do idim6=1, ihours_size
           iparam=iparams(idim4)
           if (iparams(idim4)==198 .and. lnormalize) iparam=197
           call grib_set(igrib2,"dataDate", idates(idim6))
           call grib_set(igrib2,"dataTime", ihours(idim6))
           call grib_set(igrib2,'yearOfEndOfOverallTimeInterval',yy_end(idim6))
           call grib_set(igrib2,'monthOfEndOfOverallTimeInterval',mm_end(idim6))
           call grib_set(igrib2,'dayOfEndOfOverallTimeInterval',dd_end(idim6))
           call grib_set(igrib2,'hourOfEndOfOverallTimeInterval',hh_end(idim6))
           call grib_set(igrib2,"observationDiagnostic",iparam)
           if (lpress) call grib_set(igrib2,"scaledValueOfSecondFixedSurface", ilevels2(idim1))
           call grib_set(igrib2,"scaledValueOfFirstFixedSurface", ilevels1(idim1))
           call grib_set(igrib2,"dataSelection", iflags(idim3))
           call grib_set(igrib2,"scanPosition", ifovs(idim5))
           call grib_set(igrib2,"phase", iphases(idim2))
           call grib_set(igrib2,'values',array(idim6,idim5,idim4,idim3,idim2,1,:))
           if (lsplit) then
             call grib_write(igrib2,ifiles_out(idim1))
           else
             call grib_write(igrib2,ifiles_out(1))
           endif
         enddo
        enddo
       enddo
     enddo
    enddo
    call grib_release(igrib2)

    if (allocated(array)) deallocate(array)
    if (allocated(array2)) deallocate(array2)
 enddo loopdim1
 call grib_index_release(grib_idx)

if (lsplit) then
 do idim1=1, ilevels1_size
  call grib_close_file(ifiles_out(idim1))
 enddo
else
 call grib_close_file(ifiles_out(1))
endif

end
