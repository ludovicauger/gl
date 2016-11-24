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
  !
  ! MODIFICATION
  ! ------------
  !
  ! M. DAHOUI           ECMWF        2009/01       *Original*
  !
  !
  use grib_api

  implicit none 

  integer, parameter  :: iundef=-9999
  real, parameter     :: rundef=9999.

  integer, parameter  :: &
       maxhours=1440    ,&    !(the minimum is 1 minute)
       maxchan=500      

  integer :: nbrpts
  integer :: igrib, igrib2,ifile
  integer :: idate, ihour, iret  
  integer :: ik, il, ifield, ip, iparam, ii, jj, i, j
  integer :: yy,mm,dd,hh,imin
  double precision :: date_lec
  double precision, allocatable :: dd_deb(:,:,:,:,:), dd_end(:,:,:,:,:), hh_deb(:,:,:,:,:), hh_end(:,:,:,:,:)  
  integer :: maxch


  integer, dimension(maxchan)  :: ifiles_out=-1
  integer, dimension(maxhours) :: iyyyymmdd=-1

  integer :: idim1, idim2, idim3, idim4, idim5, idim6, idim7, idim8, idim9

  integer :: nlevels, ilev_idx

  ! variables used to read grib indexes
  integer, allocatable :: ihours(:), idates(:),iparams(:), iphases(:),&
       ilevels1(:), ilevels2(:), iflags(:), ifovs(:), &
       isats(:), isurfs(:)
  integer, allocatable :: mask_lev(:,:)
  integer :: iparams_size, iflags_size, iphases_size, &
       ihours_size, ilevels1_size,ilevels2_size,&
       ifovs_size, isats_size, isurfs_size     ,&
       idates_size

  integer :: grib_idx

  integer :: count_idx


  real, allocatable :: array_num(:,:,:,:,:,:)  ,&
       array2(:)

  character (len=240)::file_gr=""   ,&
       index_file   ,&
       file_gr_o="" ,&
       file_gr_out=""

  character (len=4)  :: clev="_CH_"

  logical :: lpress, lsplit=.true., lnormalize=.false.

  integer :: tmpl, icodetype, ivarno, igsat, igsensor,idatastream,ifov
  real    :: zgrnorth, zgrsouth, zgrwest, zgreast

  integer :: tmpl_1, icodetype_1, ivarno_1, igsat_1, igsensor_1, idatastream_1    ,&
       nbrpts_1, nrlat_1 
  real    :: zgrnorth_1, zgrsouth_1, zgrwest_1,&
       zgreast_1
  real    :: lev2, lev1
  character (len=20) :: cgrid,cgrid_1

  logical :: lupdate_count

  ! array_data is used to hold statistics after GRIB reading
  type statgrid
     real, dimension(:,:,:,:,:,:,:), pointer :: array_data
  end type statgrid

  ! statH holds statistics after reading from grib files. statH2 used to hold the second
  ! orbit statistics
  type(statgrid), allocatable :: statH(:,:)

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

  ! dates
  call grib_index_get_size(grib_idx,'dataDate',idates_size,iret)
  if (iret /= 0 ) idates_size=1
  allocate(idates(idates_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'dataDate',idates)

  ! hours
  call grib_index_get_size(grib_idx,'dataTime',ihours_size,iret)
  if (iret /= 0 ) ihours_size=1
  allocate(ihours(ihours_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'dataTime',ihours)

  ! platforms
  call grib_index_get_size(grib_idx,'platform',isats_size,iret)
  if (iret /= 0 ) isats_size=1
  allocate(isats(isats_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'platform',isats)

  ! surfaces
  call grib_index_get_size(grib_idx,'mask',isurfs_size,iret)
  if (iret /= 0 ) isurfs_size=1
  allocate(isurfs(isurfs_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'mask',isurfs)

  ! diagnostics
  call grib_index_get_size(grib_idx,'observationDiagnostic',iparams_size,iret)
  if (iret /= 0 ) iparams_size=1
  allocate(iparams(iparams_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'observationDiagnostic',iparams)
  if (all(iparams .ne. 198)) then
    print *, "Statistics are already normalised"
    STOP
  endif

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
  if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1)

  ! in case of pressure as level coordinate, read the second coordinate
  call grib_index_get_size(grib_idx,'scaledValueOfSecondFixedSurface',ilevels2_size,iret)
  if (iret==0) allocate(ilevels2(ilevels2_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfSecondFixedSurface',ilevels2)
  if ( iret /= 0) then
   ilevels2_size=1
   allocate(ilevels2(ilevels2_size))
   ilevels2(1)=-1
  endif
  if ( iret == 0 ) lpress=.true.


  allocate(mask_lev(ilevels1_size,ilevels2_size))
  mask_lev=-1

  ! Scan positions
  call grib_index_get_size(grib_idx,'scanPosition',ifovs_size,iret)
  if (iret /= 0 ) ifovs_size=1
  allocate(ifovs(ifovs_size))
  if (iret == 0 ) call grib_index_get(grib_idx,'scanPosition',ifovs)

  allocate(dd_deb(ihours_size,iparams_size,iflags_size,ilevels1_size,ilevels2_size)) 
  allocate(dd_end(ihours_size,iparams_size,iflags_size,ilevels1_size,ilevels2_size)) 
  allocate(hh_deb(ihours_size,iparams_size,iflags_size,ilevels1_size,ilevels2_size)) 
  allocate(hh_end(ihours_size,iparams_size,iflags_size,ilevels1_size,ilevels2_size)) 
  dd_deb=-1
  dd_end=0



  allocate(statH(isats_size,isurfs_size))


  if (lpress)  clev='_PR_'


  nlevels=1
  loopsats: do ii=1, isats_size
   if ( isats_size .gt. 1 ) call grib_index_select(grib_idx,'platform',isats(ii))
   loopsurfs: do jj=1, isurfs_size
    if ( isurfs_size .gt. 1 ) call grib_index_select(grib_idx,'mask',isurfs(jj))
     loopdim1: do idim1=1, ilevels1_size
      if ( ilevels1_size .gt. 1 ) then
       call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
      endif
      loopdim2: do idim2=1, iphases_size
       if ( iphases_size .gt. 1 ) call grib_index_select(grib_idx,'phase',iphases(idim2))
       loopdim3: do idim3=1, iflags_size
        if ( iflags_size .gt. 1 ) call grib_index_select(grib_idx,'dataSelection',iflags(idim3))
        loopdim4: do idim4=1, iparams_size
         if ( iparams_size .gt. 1 ) call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim4))
         if (any(iparams(idim4)==(/197,198,199/))) count_idx=idim4
         loopdim5: do idim5=1, ifovs_size
          if ( ifovs_size .gt. 1 ) call grib_index_select(grib_idx,'scanPosition', ifovs(idim5))
          loopdim6: do idim6=1, ihours_size
           if ( ihours_size .gt. 1 ) call grib_index_select(grib_idx,'dataTime', ihours(idim6))
           loopdim7: do idim7=1, idates_size
           if ( idates_size .gt. 1 ) call grib_index_select(grib_idx,'dataDate', idates(idim7))
           do ik=1, ilevels2_size 
            if ( ilevels2_size .gt. 1 ) then
             call grib_index_select(grib_idx,'scaledValueOfSecondFixedSurface',ilevels2(ik))
            endif
            call grib_new_from_index(grib_idx,igrib, iret)
            loopidx: do while (iret /= GRIB_END_OF_INDEX) 
             call grib_get(igrib,'phase', iphases(idim2)) 
             call grib_get(igrib,'dataSelection',iflags(idim3))
             call grib_get(igrib,'observationDiagnostic',iparams(idim4))
             call grib_get(igrib,'scanPosition',ifovs(idim5))
             call grib_get(igrib,'dataTime',ihour)
             call grib_get(igrib,'dataDate', idate)
             call grib_get(igrib,'yearOfEndOfOverallTimeInterval', yy)
             call grib_get(igrib,'monthOfEndOfOverallTimeInterval', mm)
             call grib_get(igrib,'dayOfEndOfOverallTimeInterval', dd)
             call grib_get(igrib,'hourOfEndOfOverallTimeInterval', hh)
             call grib_get(igrib,'minuteOfEndOfOverallTimeInterval', imin)
             call grib_get(igrib,'mask',isurfs(jj))
             call grib_get(igrib,'platform',isats(ii))

             if (lpress) call grib_get(igrib,'scaledValueOfSecondFixedSurface',ilevels2(ik))
             call grib_get(igrib,'scaledValueOfFirstFixedSurface',ilevels1(idim1))

             if (dd_deb(idim6,idim4,idim3,idim1,ik) == -1) then  
              dd_deb(idim6,idim4,idim3,idim1,ik)=idate  
              hh_deb(idim6,idim4,idim3,idim1,ik)=ihour 
              dd_end(idim6,idim4,idim3,idim1,ik)=yy*10000 + mm*100 + dd  
              hh_end(idim6,idim4,idim3,idim1,ik)=hh*100 + imin  
             endif  
             if (ihour == hh_deb(idim6,idim4,idim3,idim1,ik)) then  
              if (idate < dd_deb(idim6,idim4,idim3,idim1,ik)) dd_deb(idim6,idim4,idim3,idim1,ik)=idate  
              idate=yy*10000 + mm*100 + dd  
              if (idate > dd_end(idim6,idim4,idim3,idim1,ik)) dd_end(idim6,idim4,idim3,idim1,ik)=idate 
             endif  
             if (mask_lev(idim1,ik)==-1) then
              mask_lev(idim1,ik)=nlevels
              ilev_idx=nlevels
              nlevels=nlevels+1
             else
              ilev_idx=mask_lev(idim1,ik)
             endif
             if (lsplit .and. ifiles_out(ilev_idx) == -1) then
              if (lpress) then
                write(file_gr_out,'(A,A4,I6.6,A1,I6.6)') TRIM(file_gr_o),clev,&
                 ilevels1(idim1),'_',ilevels2(ik)
              else
                write(file_gr_out,'(A,A4,I6.6,A1,I6.6)') TRIM(file_gr_o),clev,&
                 ilevels1(idim1),'_',ilevels1(idim1)
              endif
              call grib_open_file(ifiles_out(ilev_idx),file_gr_out,'w')
               elseif (.not.lsplit .and. ifiles_out(1) == -1) then
              write(file_gr_out,'(A,A4)') TRIM(file_gr_o),'_new'
              call grib_open_file(ifiles_out(1),file_gr_out,'w')
             endif
             if (.not.allocated(array2)) then  
              call grib_get(igrib,'numberOfDataPoints',nbrpts)
              do i=1, isats_size
               do j=1, isurfs_size
                if (lpress) then
                 allocate(statH(i,j)%array_data(ihours_size,ifovs_size,iparams_size, &
                  iflags_size,iphases_size,ilevels1_size+4,nbrpts))
                else
                 allocate(statH(i,j)%array_data(ihours_size,ifovs_size,iparams_size, &
                  iflags_size,iphases_size,ilevels1_size,nbrpts))
                endif
                  statH(i,j)%array_data=0.
               enddo
              enddo
              allocate(array2(nbrpts))
              array2=0.
             endif
             call grib_get(igrib,'values',array2)
             where (array2 .ne. rundef) statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,:)=&
               statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,:)+array2
             call grib_release(igrib)
             call grib_new_from_index(grib_idx,igrib, iret)
            enddo loopidx
           enddo
          enddo loopdim7
         enddo loopdim6
        enddo loopdim5
       enddo loopdim4
      enddo loopdim3
     enddo loopdim2
    enddo loopdim1
   enddo loopsurfs
  enddo loopsats
  call grib_index_release(grib_idx)
  nlevels=nlevels-1

  deallocate(array2)

  if (lnormalize) then
   Print*, 'Normalizing data'
   allocate(array_num(ihours_size,ifovs_size,iflags_size,iphases_size,nlevels,nbrpts))
   do ii=1, isats_size
    do jj=1, isurfs_size
     do idim4=1, iparams_size
      if (iparams(idim4) == 198) array_num(:,:,:,:,:,:)=statH(ii,jj)%array_data(:,:,idim4,:,:,:nlevels,:) 
     enddo
     do idim1=1, ilevels1_size
      do idim7=1, ilevels2_size
       if (mask_lev(idim1,idim7)/=-1) then
        ilev_idx=mask_lev(idim1,idim7)
        do idim2=1, iphases_size
         do idim3=1, iflags_size
          do idim4=1, iparams_size
           do idim5=1, ifovs_size
            do idim6=1, ihours_size
             do ip=1, nbrpts
              if (array_num(idim6,idim5,idim3,idim2,ilev_idx,ip) /= 0 ) then
               if ( (iparams(idim4) .ne. 198) .and. mod(iparams(idim4),2) .eq. 0) then
                 statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)=&
                   statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)&
                   /array_num(idim6,idim5,idim3,idim2,ilev_idx,ip)
               endif
              endif
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
       endif
      enddo
     enddo

     do idim1=1, ilevels1_size
      do idim7=1, ilevels2_size
       if (mask_lev(idim1,idim7)/=-1) then
        ilev_idx=mask_lev(idim1,idim7)
        do idim2=1, iphases_size
         do idim3=1, iflags_size
          do idim4=1, iparams_size
           do idim5=1, ifovs_size
            do idim6=1, ihours_size
             do ip=1, nbrpts
              if (array_num(idim6,idim5,idim3,idim2,ilev_idx,ip) /= 0 ) then
               if ( (iparams(idim4) .ne. 198) .and. mod(iparams(idim4),2) .eq. 1) then
                ifield=iparams(idim4)
                ik=-1
                do il=1, iparams_size
                  if (iparams(il) == ifield-1) ik=il
                enddo
                if (ifield == 255 .or. ifield == 256) cycle  !temporary
                if (ik==-1)  STOP
                 statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)=&
                  statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)&
                  /array_num(idim6,idim5,idim3,idim2,ilev_idx,ip)-&
                  statH(ii,jj)%array_data(idim6,idim5,ik,idim3,idim2,ilev_idx,ip)**2
                statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)=&
                   sqrt(max(0.,statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,ip)))
               endif
              endif
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
       endif
      enddo
     enddo
    enddo
   enddo
  else
    Print*, 'Adding data'
  endif

  do idim4=1, iparams_size
   if ( iparams(idim4) .ne. 198 ) then
    do ii=1, isats_size
     do jj=1, isurfs_size
      where(statH(ii,jj)%array_data(:,:,idim4,:,:,:,:)==0) statH(ii,jj)%array_data(:,:,idim4,:,:,:,:)=rundef
     enddo
    enddo
   endif
  enddo

  ! Generation of the resulted grib file
  call grib_open_file(ifile,file_gr,'r')
  call grib_new_from_file(ifile,igrib2, iret)
  call grib_close_file(ifile)

  do ii=1, isats_size
   do jj=1, isurfs_size
    do idim1=1, ilevels1_size
     do idim7=1, ilevels2_size
      if (mask_lev(idim1,idim7)/=-1) then
       ilev_idx=mask_lev(idim1,idim7)
       do idim2=1, iphases_size
        do idim3=1, iflags_size
         do idim4=1, iparams_size
          do idim5=1, ifovs_size
           do idim6=1, ihours_size
            if (dd_deb(idim6,idim4,idim3,idim1,idim7)==-1 .or. dd_deb(idim6,idim4,idim3,idim1,idim7)==0.) then
             dd_deb(idim6,idim4,idim3,idim1,idim7)=maxval(dd_deb(idim6,idim4,:,idim1,idim7))
             hh_deb(idim6,idim4,idim3,idim1,idim7)=maxval(hh_deb(idim6,idim4,:,idim1,idim7))
            endif
            if (dd_end(idim6,idim4,idim3,idim1,idim7)==-1 .or. dd_end(idim6,idim4,idim3,idim1,idim7)==0.) then
             dd_end(idim6,idim4,idim3,idim1,idim7)=maxval(dd_end(idim6,idim4,:,idim1,idim7))
             hh_end(idim6,idim4,idim3,idim1,idim7)=maxval(hh_end(idim6,idim4,:,idim1,idim7))
            endif
            if (sum(statH(ii,jj)%array_data(idim6,idim5,count_idx,idim3,idim2,ilev_idx,:))/=0) then
            yy=dd_end(idim6,idim4,idim3,idim1,idim7)/10000  
            mm=(dd_end(idim6,idim4,idim3,idim1,idim7) - yy*10000)/100  
            dd=dd_end(idim6,idim4,idim3,idim1,idim7) - yy*10000 - mm*100  
            hh=hh_end(idim6,idim4,idim3,idim1,idim7)/100  
            imin=hh_end(idim6,idim4,idim3,idim1,idim7) - hh*100  
            iparam=iparams(idim4)
            if (iparams(idim4)==198 .and. lnormalize) iparam=197  
            call grib_set(igrib2,'dataDate', dd_deb(idim6,idim4,idim3,idim1,idim7))  
            call grib_set(igrib2,'dataTime', hh_deb(idim6,idim4,idim3,idim1,idim7)) 
            call grib_set(igrib2,'yearOfEndOfOverallTimeInterval',yy)  
            call grib_set(igrib2,'monthOfEndOfOverallTimeInterval',mm)  
            call grib_set(igrib2,'dayOfEndOfOverallTimeInterval',dd)  
            call grib_set(igrib2,'hourOfEndOfOverallTimeInterval',hh)  
            call grib_set(igrib2,'minuteOfEndOfOverallTimeInterval',imin)  
            call grib_set(igrib2,'mask',isurfs(jj))
            call grib_set(igrib2,'platform',isats(ii))
            call grib_set(igrib2,'observationDiagnostic',iparam)
            if (lpress) call grib_set(igrib2,'scaledValueOfSecondFixedSurface', ilevels2(idim7))
            call grib_set(igrib2,'scaledValueOfFirstFixedSurface', ilevels1(idim1))
            call grib_set(igrib2,'dataSelection', iflags(idim3))
            call grib_set(igrib2,'bitsPerValue', 32)
            call grib_set(igrib2,'scanPosition', ifovs(idim5))
            call grib_set(igrib2,'phase', iphases(idim2))
            call grib_set(igrib2,'values',statH(ii,jj)%array_data(idim6,idim5,idim4,idim3,idim2,ilev_idx,:))
            if (lsplit) then
             call grib_write(igrib2,ifiles_out(ilev_idx))
            else
             call grib_write(igrib2,ifiles_out(1))
            endif
            endif
           enddo  ! dim6
          enddo  ! fov
         enddo  ! param
        enddo  ! flag
       enddo  ! phase
      endif
     enddo  ! level
    enddo
   enddo
  enddo
  call grib_release(igrib2)
  deallocate(statH)

  if (lsplit) then
    do idim1=1, nlevels
      call grib_close_file(ifiles_out(idim1))
    enddo
  else
    call grib_close_file(ifiles_out(1))
  endif

  deallocate(dd_deb,dd_end,hh_deb,hh_end)

end PROGRAM obstat_add_grib
