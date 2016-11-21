PROGRAM obstat_grib_merge
!
! DESCRIPTION
! -----------
!  merge obstat grib fields according to one or several data selection
!  (stream, time, surface, sensor, channel, satellite, phase, orbit) and 
!  assign the result to a user specified data selection. If the output data selection
!  is not specified, the default will be used
!  stream    : all streams combined
!  phase     : all phases combined (setting/rising RO or ascending/descending orbits)
!  surface   : all surface types
!  satellite : all satellites 
!  sensor    : all sensors
!  time      : all times and dates combined
!  channel   : all channels combined
!
! INTERFACE
! ---------
!  Standalone program using namelist
!
! EXTERNALS
! ---------
!  GRIB_API
!
! MODIFICATION
! ------------
!
! M. DAHOUI        ECMWF         201102          *Original*

  use grib_api

  implicit none

  integer, parameter  :: maxhours=24

! variables used to read grib indexes
  integer, allocatable :: idates(:), itimes(:),iparams(:), iphases(:),& 
         ilevels1(:), ilevels2(:), iflags(:), ifovs(:), isurfaces(:) ,&
         istreams(:), isatellites(:), isensors(:)
  integer :: iparams_size, iflags_size, iphases_size, isurfaces_size ,&
         idates_size, itimes_size, ilevels1_size, ilevels2_size      ,&
         istreams_size, isatellites_size, isensors_size, ifovs_size

  integer :: nphases, nsurfaces, ndates, ntimes, nlevels, nstreams   ,&
             nsensors, nsatellites, nparams,nflags,nfovs

  integer :: iph_idx, is_idx, idt_idx,itm_idx,il_idx,ist_idx,isen_idx,&
             isat_idx, iparam_idx,if_idx,ifv_idx

  integer :: iout_satellite,iout_sensor,iout_channel,iout_surface    ,&
             iout_phase, iout_stream,iout_time,iout_date,iout_fov

  integer :: yy_end(maxhours)=-1,mm_end(maxhours)=-1,&
             dd_end(maxhours)=-1,hh_end(maxhours)=-1

  integer :: yy,mm,dd,hh,iyymmddhh,iyymmddhh_end

  integer :: timeinc=1

  integer :: grib_idx, igrib, igrib2, ifile, ifile_out, iret 
  integer :: i, j, k, il, ip, ifv

  integer :: nbrpts

  integer :: idx_nbr=-1

  integer :: idim1, idim2, idim3, idim4, idim5, idim6,&
             idim7, idim8, idim9, idim10, idim11

  character (len=240)::     &
    mode                   ,&! calling mode / data type
    file_gr                ,&! GRIB2 input file
    file_gr_out            ,&! GRIB2 output file
    index_file               ! grib index file (equal to file_gr + ".dx" extention


! array_data is used to hold statistics after GRIB reading
  type statgrid
     real, dimension(:,:,:,:,:,:,:), pointer :: array_data
  end type statgrid

  real, allocatable :: array(:), znumber(:), zz(:,:), zz1(:), zz2(:)

  real :: zrms

  real :: zlevel2=-1, zp

  real :: grib_missing=9999.  ! grib missing value

  logical :: lsurface,lphase,lstream,lsatellite,lsensor,&
             lchannel,ltime,ldate,lfov

  logical, allocatable :: l_stdv(:), mask_time(:,:), mask_sat(:,:,:,:,:,:)

  integer, allocatable :: ifield_bias(:)

! statH holds statistics after reading from grib files. statH2 used to hold the second 
! orbit statistics
  type(statgrid), allocatable :: statH(:,:,:,:,:),statH2(:,:,:,:,:)

  NAMELIST /input/file_gr
  NAMELIST /selection/lsurface,lphase,lstream,lsatellite,lsensor,&
            lchannel,ltime,ldate,lfov
  NAMELIST /output/iout_satellite,iout_sensor,iout_channel,&
             iout_surface,iout_phase,iout_stream,iout_time,&
             iout_date,iout_fov

!-------------------------------------------------------------------------------
! Begin program obstat_grib_merge
!-------------------------------------------------------------------------------
  write(0,*) 'BEGIN of obstat_grib_merge'
   file_gr=""
  ! initialize merging controls
   lsurface=.false.
   lphase=.false.
   lstream=.false.
   lsatellite=.false.
   lsensor=.false.
   lchannel=.false.
   ltime=.false.
   ldate=.false.
   lfov=.false.
  ! initialize output data set specifications
   iout_satellite=-1
   iout_sensor=-1
   iout_channel=-1
   iout_surface=-1
   iout_phase=-1
   iout_stream=-1
   iout_time=-1
   iout_date=-1
   iout_fov=-1

   read(*,input,end=10)
10 continue

  read(*,selection,end=11)
11 continue

  read(*,output,end=12)
12 continue

  if ( file_gr == '' ) then
    WRITE(*,*)  "The input file is not provided !"
    WRITE(*,*)  "The program will abort"
    STOP
  else
    file_gr_out=trim(file_gr)//"_merged"
  endif
  if (.not.lchannel .and. .not.lsensor .and. .not.lsatellite .and. .not.lphase .and.  &
      .not.lstream .and. .not.ldate .and. .not.ltime) then
    WRITE(*,*)  "No merging criteria provided !"
    WRITE(*,*)  "The program will abort"
    STOP
  endif

  index_file=trim(file_gr)//".idx"   ! construct idx file from input grib file

  call grib_index_read(grib_idx,index_file)

  ! Read dimensions and values of indexed grib variables
  ! if the variable has the dimension 1, it's not present in the index. In that case, set the size to 1

  ! satellites
    call grib_index_get_size(grib_idx,'platform',isatellites_size,iret)
    if (iret == 0 ) allocate(isatellites(isatellites_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'platform',isatellites)
    if (iret /= 0 ) isatellites_size=1
    if (lsatellite) then
       nsatellites=1
    else
       nsatellites=isatellites_size
    endif

  ! sensors
    call grib_index_get_size(grib_idx,'instrument',isensors_size,iret)
    if (iret == 0 ) allocate(isensors(isensors_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'instrument',isensors)
    if (iret /= 0 ) isensors_size=1
    if (lsensor) then
      nsensors=1 
    else
      nsensors=isensors_size
    endif

  ! dates
    call grib_index_get_size(grib_idx,'dataDate',idates_size,iret)
    if (iret == 0 ) allocate(idates(idates_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataDate',idates)
    if (iret /= 0 ) idates_size=1
    if (ldate) then
      ndates=1
    else
      ndates=idates_size
    endif

  ! times
    call grib_index_get_size(grib_idx,'dataTime',itimes_size,iret)
    if (iret == 0 ) allocate(itimes(itimes_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataTime',itimes)
    if (iret /= 0 ) itimes_size=1
    if (ltime) then
      ntimes=1
    else
      ntimes=itimes_size
    endif


    ! surfaces
    call grib_index_get_size(grib_idx,'mask',isurfaces_size,iret)
    if (iret == 0 ) allocate(isurfaces(isurfaces_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'mask',isurfaces)
    if (iret /= 0 ) isurfaces_size=1
    if (lsurface) then
      if (any(isurfaces==4)) then
        WRITE(*,*)  "Trying to merge surfaces but statistics for all surfaces types is available"
        WRITE(*,*)  "Please remove surface from the merging"
        WRITE(*,*)  "This program will abort!"
        STOP
      endif
      nsurfaces=1
    else
      nsurfaces=isurfaces_size
    endif

    ! streams
    call grib_index_get_size(grib_idx,'dataStream',istreams_size,iret)
    if (iret == 0 ) allocate(istreams(istreams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataStream',istreams)
    if (iret /= 0 ) istreams_size=1
    if (lstream) then
      nstreams=1
    else
      nstreams=istreams_size
    endif

    ! data selection
    call grib_index_get_size(grib_idx,'dataSelection',iflags_size,iret)
    if (iret == 0 ) allocate(iflags(iflags_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataSelection',iflags)
    if (iret /= 0 ) iflags_size=1
    nflags=iflags_size

    !FOVs
    call grib_index_get_size(grib_idx,'scanPosition',ifovs_size,iret)
    if (iret == 0 ) allocate(ifovs(ifovs_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scanPosition',ifovs)
    if (iret /= 0 ) ifovs_size=1
    if (lfov) then
      nfovs=1
    else
      nfovs=ifovs_size
    endif

    ! diagnostics
    call grib_index_get_size(grib_idx,'observationDiagnostic',iparams_size,iret)
    if (iret == 0 ) allocate(iparams(iparams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'observationDiagnostic',iparams)
    if (iret /= 0 ) iparams_size=1
    nparams=iparams_size
    allocate(l_stdv(iparams_size))
    allocate(ifield_bias(iparams_size))
    l_stdv=.false.
    do i=1, iparams_size
     if (iparams(i) == 197 .or. iparams(i) == 198 .or. iparams(i) == 199) idx_nbr=i
     ifield_bias(i)=i
     if (mod(iparams(i),2) == 1) then
       l_stdv(i)=.true.  
       do j=1, iparams_size
         if (iparams(i)==iparams(j)+1) ifield_bias(i)=j
       enddo
     endif
    enddo
    if (idx_nbr==-1) then
      WRITE(*,*)  "Data counts are not available!"
      WRITE(*,*)  "The merging cannot be performed"
      WRITE(*,*)  "This program will abort"
      STOP
    endif

    ! phases (Asce/Desce orbits & setting/rising occultations)
    ! if the phases are present and the "full orbit"/"all ocultations" are requested set lmerge_orbit to true
    call grib_index_get_size(grib_idx,'phase',iphases_size,iret)
    if (iret == 0 ) allocate(iphases(iphases_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'phase',iphases)
    if (iret /= 0 ) iphases_size=1
    if (lphase) then
      nphases=1
    else
      nphases=iphases_size
    endif

    ! Levels/channels. Set llpress to true if the pressure is the vertical coordinate
    call grib_index_get_size(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1_size,iret)
    if (iret == 0 ) allocate(ilevels1(ilevels1_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1)
    if (iret /= 0 ) ilevels1_size=1
    if (lchannel) then
      nlevels=1
    else
      nlevels=ilevels1_size
    endif

    allocate(mask_time(idates_size,itimes_size))
    allocate(mask_sat(isatellites_size,isensors_size,istreams_size,iphases_size,iflags_size,iparams_size))
    mask_time=.false.
    mask_sat=.false.

    ! loop over levels (select the requested level/channel)
    loopdim1: do idim1=1, ilevels1_size
     if ( ilevels1_size .gt. 1 ) then
       call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
     endif
     il_idx=min(idim1,nlevels)
     loopdim2: do idim2=1, isurfaces_size
      if ( isurfaces_size .gt. 1 ) then
        call grib_index_select(grib_idx,'mask',isurfaces(idim2))
      endif
      is_idx=min(idim2,nsurfaces)
      loopdim11: do idim11=1, ifovs_size
        if ( ifovs_size .gt. 1 ) then
          call grib_index_select(grib_idx,'scanPosition',ifovs(idim11))
        endif
        ifv_idx=min(idim11,nfovs)
      loopdim3: do idim3=1, iphases_size
       if ( iphases_size .gt. 1 ) then
         call grib_index_select(grib_idx,'phase',iphases(idim3))
       endif
       iph_idx=min(idim3,nphases)
       loopdim4: do idim4=1, iflags_size
        if ( iflags_size .gt. 1 ) then
         call grib_index_select(grib_idx,'dataSelection',iflags(idim4))
        endif
        if_idx=min(idim4,nflags)
        loopdim5: do idim5=1, isensors_size
          if ( isensors_size .gt. 1 ) then
            call grib_index_select(grib_idx,'instrument', isensors(idim5))
          endif
          isen_idx=min(idim5,nsensors)
         loopdim6: do idim6=1, idates_size
          if (idates_size .gt. 1) then
            call grib_index_select(grib_idx,'dataDate',idates(idim6))
          endif
          idt_idx=min(idim6,ndates)
          loopdim7: do idim7=1, itimes_size
           if ( itimes_size .gt. 1) then
             call grib_index_select(grib_idx,'dataTime',itimes(idim7))
           endif
           itm_idx=min(idim7,ntimes)
           loopdim8: do idim8=1, istreams_size
            if ( istreams_size .gt. 1 ) then
               call grib_index_select(grib_idx,'dataStream', istreams(idim8))
            endif
            ist_idx=min(idim8,nstreams)
            loopdim9: do idim9=1, isatellites_size
              if ( isatellites_size .gt. 1 ) then
                call grib_index_select(grib_idx,'platform', isatellites(idim9))
              endif
              isat_idx=min(idim9,nsatellites)
              loopdim10: do idim10=1, iparams_size
               if ( iparams_size .gt. 1 ) then
                 call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim10))
               endif
               call grib_new_from_index(grib_idx,igrib, iret)
               loopidx: do while (iret /= GRIB_END_OF_INDEX)
                  mask_time(idt_idx,itm_idx)=.true.
                  mask_sat(isat_idx,isen_idx,ist_idx,iph_idx,if_idx,idim10)=.true.
                  call grib_get(igrib,'yearOfEndOfOverallTimeInterval', yy)
                  call grib_get(igrib,'monthOfEndOfOverallTimeInterval', mm)
                  call grib_get(igrib,'dayOfEndOfOverallTimeInterval', dd)
                  call grib_get(igrib,'hourOfEndOfOverallTimeInterval', hh)
                  if (yy_end(idim7)==-1) then
                    yy_end(idim7)=yy
                    mm_end(idim7)=mm
                    dd_end(idim7)=dd
                    hh_end(idim7)=hh
                  else
                    iyymmddhh_end=yy_end(idim7)*1000000+mm_end(idim7)*10000+dd_end(idim7)*100+hh_end(idim7)
                    iyymmddhh=yy*1000000+mm*10000+dd*100+hh
                    if ( iyymmddhh .gt. iyymmddhh_end ) then
                      yy_end(idim7)=yy
                      mm_end(idim7)=mm
                      dd_end(idim7)=dd
                      hh_end(idim7)=hh
                    endif
                  endif
                  if (lchannel) then
                    call grib_get(igrib,'scaledValueOfSecondFixedSurface',zp)
                    zlevel2=max(zlevel2,zp)
                  endif
                  if (.not.allocated(znumber)) then
                    call grib_get(igrib,'numberOfDataPoints',nbrpts)            
                    ! allocate the data holder
                    allocate(statH(nsatellites,nsensors,nlevels,nfovs,nflags))
                    allocate(statH2(nsatellites,nsensors,nlevels,nfovs,nflags))
                    ! deassociate the data holder
                    do i=1, nsatellites
                     do j=1, nsensors
                      do k=1, nlevels
                      do ifv=1, nfovs
                      do il=1, nflags
                       allocate(statH(i,j,k,ifv,il)%array_data(nsurfaces,nphases,nstreams,nparams,ndates,ntimes,nbrpts))
                       allocate(statH2(i,j,k,ifv,il)%array_data(nsurfaces,nphases,nstreams,nparams,ndates,ntimes,nbrpts))
                        statH(i,j,k,ifv,il)%array_data=0.
                        statH2(i,j,k,ifv,il)%array_data=0.
                       enddo
                       enddo
                      enddo
                     enddo
                    enddo
                    allocate(znumber(nbrpts))
                    allocate(array(nbrpts))
                    allocate(zz(iparams_size,nbrpts))
                    allocate(zz1(nbrpts))
                    allocate(zz2(nbrpts))
                    call grib_get(igrib,'indicatorOfUnitOfTimeRange',timeinc)
                  endif
                  znumber=0.
                  zz(idim10,:)=grib_missing
                  call grib_get(igrib,'values',array)
                  if (idim10==idx_nbr) znumber=array
                  zz(idim10,:)=array(:)
                  call grib_release(igrib)
                  call grib_new_from_index(grib_idx,igrib, iret)
               enddo  loopidx   ! end loop messages
              enddo loopdim10
              if (allocated(znumber)) then
               loopdim12: do idim10=1, iparams_size
                if ( iparams_size .gt. 1 ) then
                  call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim10))
                endif
                call grib_new_from_index(grib_idx,igrib, iret)
                loopidx2: do while (iret /= GRIB_END_OF_INDEX)
                  zz1(:)=statH(isat_idx,isen_idx,il_idx,ifv_idx,if_idx)%array_data(is_idx,iph_idx,ist_idx,idim10,idt_idx,itm_idx,:)
                  zz2(:)=statH2(isat_idx,isen_idx,il_idx,ifv_idx,if_idx)%array_data(is_idx,iph_idx,ist_idx,idim10,idt_idx,itm_idx,:)
                  looppts:do ip=1, nbrpts
                   if (zz(idim10,ip)==grib_missing .or. znumber(ip)==0.) cycle looppts
                   if (idim10==idx_nbr) then
                     zz1(ip)=zz1(ip)+znumber(ip)
                   elseif (l_stdv(idim10)) then
                     zrms=(zz(idim10,ip)**2)+(zz(ifield_bias(idim10),ip)**2)
                     zrms=zrms*znumber(ip)
                     zz1(ip)=zz1(ip)+zrms
                     zz2(ip)=zz2(ip)+zz(ifield_bias(idim10),ip)*znumber(ip)
                   else
                     zz1(ip)=zz1(ip)+zz(idim10,ip)*znumber(ip)
                   endif
                  enddo looppts
                  statH(isat_idx,isen_idx,il_idx,ifv_idx,if_idx)%array_data(is_idx,iph_idx,ist_idx,idim10,idt_idx,itm_idx,:)=zz1(:)
                  statH2(isat_idx,isen_idx,il_idx,ifv_idx,if_idx)%array_data(is_idx,iph_idx,ist_idx,idim10,idt_idx,itm_idx,:)=zz2(:)
                  call grib_release(igrib)
                  call grib_new_from_index(grib_idx,igrib, iret)
                enddo loopidx2
               enddo loopdim12
              endif
            enddo loopdim9
           enddo loopdim8
          enddo loopdim7
         enddo loopdim6
        enddo loopdim5
       enddo loopdim4
      enddo loopdim3
      enddo loopdim11
     enddo loopdim2
    enddo loopdim1

   call grib_index_release(grib_idx)

! Generation of the resulted grib file
   WRITE(*,*)   "Re-generating and encoding statistics"
   call grib_open_file(ifile_out,file_gr_out,'w')

   call grib_open_file(ifile,file_gr,'r')
   call grib_new_from_file(ifile,igrib2, iret)
   call grib_close_file(ifile)

    do idim1=1, nsatellites
    do idim2=1, nsensors
     do idim3=1, nlevels
      do idim11=1, nfovs
      do idim4=1, nflags
       do idim5=1, nsurfaces
        do idim6=1, nphases
         do idim7=1, nstreams
          do idim8=1, ndates
           do idim9=1, ntimes
            do idim10=1, iparams_size
            if (mask_time(idim8,idim9) .and. mask_sat(idim1,idim2,idim7,idim6,idim4,idim10)) then
             zz1(:)=statH(idim1,idim2,idim3,idim11,idim4)%array_data(idim5,idim6,idim7,idim10,idim8,idim9,:)
             zz2(:)=statH2(idim1,idim2,idim3,idim11,idim4)%array_data(idim5,idim6,idim7,idim10,idim8,idim9,:)
             znumber(:)=statH(idim1,idim2,idim3,idim11,idim4)%array_data(idim5,idim6,idim7,idx_nbr,idim8,idim9,:)
             looppts2:do ip=1, nbrpts
              if (znumber(ip)/=0) then
               if (idim10==idx_nbr) then
                 zz1(ip)=zz1(ip)
               elseif (l_stdv(idim10)) then
                zz2(ip)=zz2(ip)/znumber(ip)
                zz1(ip)=(zz1(ip)/znumber(ip))-(zz2(ip)**2)
                zz1(ip)=sqrt(max(0.,zz1(ip)))
               else
                zz1(ip)=zz1(ip)/znumber(ip) 
               endif
              else
               if (idim10/=idx_nbr) zz1(ip)=grib_missing
              endif
            enddo looppts2
            call grib_set(igrib2,"bitsPerValue", 32)
            call grib_set(igrib2,'values',zz1)
            if (iout_date/=-1 .and. ldate) then
              call grib_set(igrib2,"dataDate", iout_date)
            elseif ( idates_size .gt. 1) then
              call grib_set(igrib2,"dataDate", idates(idim8))
            endif
            if (iout_time/=-1 .and. ltime) then
              call grib_set(igrib2,"dataTime", iout_time)
            elseif (itimes_size .gt. 1) then
              call grib_set(igrib2,"dataTime", itimes(idim9))
            endif
            call grib_set(igrib2,'yearOfEndOfOverallTimeInterval',yy_end(idim9))
            call grib_set(igrib2,'monthOfEndOfOverallTimeInterval',mm_end(idim9))
            call grib_set(igrib2,'dayOfEndOfOverallTimeInterval',dd_end(idim9))
            call grib_set(igrib2,'hourOfEndOfOverallTimeInterval',hh_end(idim9))
            if (ltime) then
              ! if merging of times, the time step becomes 24
              if (timeinc == 0) then
                call grib_set(igrib2,'timeIncrement',1440)
              else
                call grib_set(igrib2,'timeIncrement',24)
              endif
            endif
            call grib_set(igrib2,"observationDiagnostic",iparams(idim10))
            if (iout_channel/=-1 .and. lchannel) then
              call grib_set(igrib2,"scaledValueOfSecondFixedSurface", iout_channel)
              call grib_set(igrib2,"scaledValueOfFirstFixedSurface", iout_channel)
            elseif (ilevels1_size .gt. 1) then
              if (lchannel) call grib_set(igrib2,"scaledValueOfSecondFixedSurface", zlevel2)
              call grib_set(igrib2,"scaledValueOfFirstFixedSurface", ilevels1(idim3))
            endif
            if (iflags_size .gt. 1) then
              call grib_set(igrib2,"dataSelection", iflags(idim4))
            endif
            if (iout_phase/=-1 .and. lphase) then
              call grib_set(igrib2,"phase", iout_phase)
            elseif (lphase) then
              call grib_set(igrib2,"phase", 255)
            elseif (iphases_size .gt. 1) then
              call grib_set(igrib2,"phase", iphases(idim6))
            endif
            if (iout_stream/=-1 .and. lstream) then
              call grib_set(igrib2,"dataStream", iout_stream)
            elseif (lstream) then
              call grib_set(igrib2,"dataStream", 255)
            elseif (istreams_size .gt. 1) then
              call grib_set(igrib2,"dataStream", istreams(idim7))
            endif
            if (iout_fov/=-1 .and. lfov) then
              call grib_set(igrib2,"scanPosition", iout_fov)
            elseif (lfov) then
              call grib_set(igrib2,"scanPosition", 255)
            elseif (ifovs_size .gt. 1) then
              call grib_set(igrib2,"scanPosition", ifovs(idim11))
            endif
            if (iout_satellite/=-1 .and. lsatellite) then
              call grib_set(igrib2,"platform", iout_satellite)
            elseif (lsatellite) then
              call grib_set(igrib2,"platform", 999.)
            elseif (isatellites_size .gt. 1) then
              call grib_set(igrib2,"platform", isatellites(idim1))
            endif
            if (iout_sensor/=-1 .and. lsensor) then
              call grib_set(igrib2,"instrument", iout_sensor)
            elseif (isensors_size .gt. 1) then
              call grib_set(igrib2,"instrument", isensors(idim2))
            endif
            if (iout_surface/=-1 .and. lsurface) then
              call grib_set(igrib2,"mask", iout_surface)
            elseif (lsurface) then
              call grib_set(igrib2,"mask", 4.)
            elseif (isurfaces_size .gt. 1) then
              call grib_set(igrib2,"mask", isurfaces(idim5))
            endif
            call grib_write(igrib2,ifile_out)
           endif
           enddo
           enddo
          enddo
         enddo
        enddo
      enddo
      enddo
     enddo
     enddo
    enddo
    enddo

    call grib_release(igrib2)

    call grib_close_file(ifile_out)

   WRITE(*,*)   "obstat_grib_merge finishes OK"


end program obstat_grib_merge
