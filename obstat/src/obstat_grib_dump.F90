PROGRAM obstat_grib_merge
!
! DESCRIPTION
! -----------
!  Dump obstat grib files means over an area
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
! M. DAHOUI        ECMWF         201105          *Original*

  use grib_api

  implicit none

  integer :: igrib, iret, ifile, grib_idx

  integer :: idim1, idim2, idim3, idim4, idim5, idim6, idim7, idim8, idim9, idim10

  integer :: nrlon, nrlat

  integer :: i, j, idx_nbr, ip

  integer :: ilat, ilon, ilat1, ilat2, ilon1, ilon2

  integer :: nbrpts

  integer :: iflag, ipar, isurf, iphase, ich1, ich2, icodetype
  integer :: isat, isensor, iscan, itime, idate, istream

  integer :: itypv

  integer :: iparams_size, iflags_size, iphases_size, isurfaces_size ,&
             idates_size, itimes_size, ilevels1_size, ilevels2_size  ,& 
             istreams_size,isatellites_size, isensors_size, ifovs_size

  integer, allocatable :: idates(:), itimes(:),iparams(:), iphases(:),&
             ilevels1(:),ilevels2(:), iflags(:),ifovs(:),isurfaces(:),&
             istreams(:),isatellites(:), isensors(:)

  real    :: zgrnorth, zgrsouth, zgrwest, zgreast, zglat, zglon
  real    :: zarea_latnorth, zarea_latsouth, zarea_lonwest, zarea_loneast

  real, allocatable  :: znum(:), zz1(:), zz2(:), zz(:)
  real    :: zrms

  real :: grib_missing=9999.  ! grib missing value
  character (len=240):: file_gr, file_out,index_file

  character(LEN=80)  :: cform

  logical :: lfirst=.true., lheader=.true., linclude=.false.

  logical :: llpress=.false.

  logical, allocatable :: mask_pt(:)

  logical, allocatable :: l_stdv(:)
  integer, allocatable :: ifield_bias(:)

  ! array_data is used to hold statistics after GRIB reading
  type statgrid
     real, dimension(:,:), pointer :: array_data
  end type statgrid

  type(statgrid) :: statH

  NAMELIST /input/file_gr,file_out
  NAMELIST /selection/zarea_latnorth, zarea_latsouth, zarea_lonwest, zarea_loneast

  file_out=''

  read(*,input,end=10)
10 continue

  read(*,selection,end=11)
11 continue

  open(30,file=file_out,ACCESS='SEQUENTIAL',FORM='FORMATTED')
  
  index_file=trim(file_gr)//".idx"   ! construct idx file from input grib file

  call grib_index_read(grib_idx,index_file)

 ! dates
    call grib_index_get_size(grib_idx,'dataDate',idates_size,iret)
    if (iret == 0 ) allocate(idates(idates_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataDate',idates)
    if (iret /= 0 ) idates_size=1

 ! times
    call grib_index_get_size(grib_idx,'dataTime',itimes_size,iret)
    if (iret == 0 ) allocate(itimes(itimes_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataTime',itimes)
    if (iret /= 0 ) itimes_size=1

 ! surfaces
    call grib_index_get_size(grib_idx,'mask',isurfaces_size,iret)
    if (iret == 0 ) allocate(isurfaces(isurfaces_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'mask',isurfaces)
    if (iret /= 0 ) isurfaces_size=1

 ! streams
    call grib_index_get_size(grib_idx,'dataStream',istreams_size,iret)
    if (iret == 0 ) allocate(istreams(istreams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataStream',istreams)
    if (iret /= 0 ) istreams_size=1

 ! data selection
    call grib_index_get_size(grib_idx,'dataSelection',iflags_size,iret)
    if (iret == 0 ) allocate(iflags(iflags_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataSelection',iflags)
    if (iret /= 0 ) then
      iflags_size=1
      allocate(iflags(iflags_size))
    endif
    
 ! Scan position
    call grib_index_get_size(grib_idx,'scanPosition',ifovs_size,iret)
    if (iret == 0 ) allocate(ifovs(ifovs_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scanPosition',ifovs)
    if (iret /= 0 ) ifovs_size=1

 ! diagnostics
    call grib_index_get_size(grib_idx,'observationDiagnostic',iparams_size,iret)
    if (iret == 0 ) allocate(iparams(iparams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'observationDiagnostic',iparams)
    if (iret /= 0 ) iparams_size=1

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
    allocate(zz1(iparams_size))
    allocate(zz2(iparams_size))
 
 ! phase
    call grib_index_get_size(grib_idx,'phase',iphases_size,iret)
    if (iret == 0 ) allocate(iphases(iphases_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'phase',iphases)
    if (iret /= 0 ) iphases_size=1

 ! Levels/channels. 
    call grib_index_get_size(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1_size,iret)
    if (iret == 0 ) allocate(ilevels1(ilevels1_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1)
    if (iret /= 0 ) then
      ilevels1_size=1
      allocate(ilevels1(ilevels1_size))
    endif


    ! loop over levels (select the requested level/channel)
    loopdim1: do idim1=1, ilevels1_size
     if ( ilevels1_size .gt. 1 ) then
       call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
     endif
     loopdim2: do idim2=1, isurfaces_size 
      if ( isurfaces_size .gt. 1 ) then
        call grib_index_select(grib_idx,'mask',isurfaces(idim2))
      endif
      loopdim3: do idim3=1, ifovs_size
        if ( ifovs_size .gt. 1 ) then
          call grib_index_select(grib_idx,'scanPosition',ifovs(idim3))
        endif
        loopdim4: do idim4=1, iphases_size
         if ( iphases_size .gt. 1 ) then
           call grib_index_select(grib_idx,'phase',iphases(idim4))
         endif
         loopdim5: do idim5=1, iflags_size
          if ( iflags_size .gt. 1 ) then
           call grib_index_select(grib_idx,'dataSelection',iflags(idim5))
          endif
          loopdim6: do idim6=1, idates_size
           if (idates_size .gt. 1) then
             call grib_index_select(grib_idx,'dataDate',idates(idim6))
           endif
           loopdim7: do idim7=1, itimes_size
            if ( itimes_size .gt. 1) then
             call grib_index_select(grib_idx,'dataTime',itimes(idim7))
            endif           
            loopdim8: do idim8=1, istreams_size
             if ( istreams_size .gt. 1 ) then
                call grib_index_select(grib_idx,'dataStream', istreams(idim8))
             endif

             if (associated(statH%array_data)) statH%array_data(:,:)=grib_missing
             if (allocated(znum)) znum(:)=0.

             loopdim9: do idim9=1, iparams_size
               if ( iparams_size .gt. 1 ) then
                 call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim9))
               endif
               call grib_new_from_index(grib_idx,igrib, iret)
               linclude=.false.
               loopidx: do while (iret /= GRIB_END_OF_INDEX)
                if (lfirst) then
                  call grib_get(igrib,'latitudeOfFirstGridPointInDegrees',zgrnorth)
                  call grib_get(igrib,'longitudeOfFirstGridPointInDegrees',zgrwest)
                  call grib_get(igrib,'latitudeOfLastGridPointInDegrees',zgrsouth)
                  call grib_get(igrib,'longitudeOfLastGridPointInDegrees',zgreast)
                  call grib_get(igrib,'iDirectionIncrementInDegrees',zglon)
                  call grib_get(igrib,'jDirectionIncrementInDegrees',zglat)
                  call grib_get(igrib,'numberOfPointsAlongAParallel',nrlon)
                  call grib_get(igrib,'numberOfPointsAlongAMeridian',nrlat)
                  call grib_get(igrib,'numberOfDataPoints',nbrpts) 
                  call grib_get(igrib,"typeOfFirstFixedSurface",itypv)
                  if (itypv==100) llpress=.true.
                  call grib_get(igrib,'platform',isat)
                  call grib_get(igrib,'instrument',isensor)
                  call grib_get(igrib,'codeType',icodetype)
                  lfirst=.false.
                  allocate(znum(nbrpts))
                  allocate(mask_pt(nbrpts))
                  allocate(statH%array_data(iparams_size,nbrpts))
                  statH%array_data=grib_missing
                  znum=0.
                  if ( zgrnorth .lt. zarea_latnorth) then
                    if ((zgrnorth+(zglat/2)) .lt. zarea_latnorth) then
                       write(*,*)  "Area requested outside statistics domain! 1", zgrnorth, zarea_latnorth
                    else
                       ilat1=1
                    endif
                  else
                    ilat1=ceiling((zgrnorth+(zglat/2)-zarea_latnorth)/zglat)
                  endif
                  if ( zgrsouth .gt. zarea_latsouth) then
                    if ((zgrsouth-(zglat/2)) .gt. zarea_latsouth) then
                       write(*,*)  "Area requested outside statistics domain! 2", zgrsouth, zarea_latsouth
                    else
                       ilat2=nrlat
                    endif
                  else
                    ilat2=floor(abs((zgrsouth-(zglat/2)-zarea_latsouth))/zglat)
                    ilat2=nrlat-ilat2
                  endif
                  if ( zgrwest .gt. zarea_lonwest ) then
                     if ( (zgrwest-(zglon/2)) .gt. zarea_lonwest ) then
                       write(*,*)  "Area requested outside statistics domain! 3", zgrwest, zarea_lonwest,&
                         (zgrwest-(zglon/2))
                      else
                        ilon1=1
                      endif
                  else
                      ilon1=ceiling((zarea_lonwest-zgrwest+(zglon/2))/zglon)
                  endif
                  if ( zgreast .lt. zarea_loneast ) then
                    if ( (zgreast+(zglon/2)) .lt. zarea_loneast ) then
                      write(*,*)  "Area requested outside statistics domain! 4", zgreast, zarea_loneast
                    else
                      ilon2=nrlon
                    endif
                  else
                    ilon2=floor((zgreast+(zglon/2)-zarea_loneast)/zglon)
                    ilon2=nrlon-ilon2
                  endif
                  mask_pt=.false.
                  do ilat=1, nrlat
                   do ilon=1, nrlon
                     if (ilat .ge. ilat1 .and. ilat .le. ilat2 ) then
                       if (ilon1 .gt. ilon2 .and. (ilon .ge. ilon1 .or. ilon .le. ilon2) ) then
                        ip=(ilat-1)*nrlon+ilon
                        mask_pt(ip)=.true.
                       elseif ( ilon .ge. ilon1 .and. ilon .le. ilon2 ) then
                        ip=(ilat-1)*nrlon+ilon
                        mask_pt(ip)=.true.
                       endif
                     endif
                   enddo
                  enddo
                endif
                call grib_get(igrib,'values',statH%array_data(idim9,:))
                call grib_get(igrib,'dataSelection',iflag)
                call grib_get(igrib,'dataStream',istream)
                call grib_get(igrib,'scanPosition',iscan)
                call grib_get(igrib,'dataTime',itime)
                call grib_get(igrib,'dataDate',idate)
                call grib_get(igrib,'mask',isurf)
                call grib_get(igrib,'phase',iphase)
                call grib_get(igrib,'scaledValueOfFirstFixedSurface',ich1)
                if (llpress) then
                   call grib_get(igrib,'scaledValueOfSecondFixedSurface',ich2)
                else
                   ich2=ich1
                endif
                linclude=.true.
                if (idim9==idx_nbr) znum(:)=statH%array_data(idim9,:)
                call grib_release(igrib)
                call grib_new_from_index(grib_idx,igrib, iret)
              enddo  loopidx   ! end loop messages
            enddo loopdim9
            if (linclude) then
             do idim9=1, iparams_size
              zz1(idim9)=0.
              zz2(idim9)=0.
              looppts:do ip=1, nbrpts
                if (.not.mask_pt(ip) .or. znum(ip)==0. .or. statH%array_data(idim9,ip)==grib_missing) cycle looppts
                if (idim9==idx_nbr) then
                  zz1(idim9)=zz1(idim9)+znum(ip)
                elseif (l_stdv(idim9)) then
                  zrms=(statH%array_data(idim9,ip)**2)+(statH%array_data(ifield_bias(idim9),ip)**2) 
                  zrms=zrms*statH%array_data(idx_nbr,ip)
                  zz1(idim9)=zz1(idim9)+zrms
                  zz2(idim9)=zz2(idim9)+statH%array_data(ifield_bias(idim9),ip)*statH%array_data(idx_nbr,ip)
                else
                  zz1(idim9)=zz1(idim9)+statH%array_data(idim9,ip)*statH%array_data(idx_nbr,ip)
                endif
               enddo looppts
              enddo
              do idim9=1, iparams_size
              if ( zz1(idx_nbr) /= 0) then
                if (idim9==idx_nbr) then
                  zz1(idim9)=zz1(idim9)
                elseif (l_stdv(idim9)) then
                  zz2(idim9)=zz2(idim9)/zz1(idx_nbr)
                  zz1(idim9)=(zz1(idim9)/zz1(idx_nbr))-(zz2(idim9)**2)
                  zz1(idim9)=sqrt(max(0.0,zz1(idim9)))
                else
                  zz1(idim9)=zz1(idim9)/zz1(idx_nbr)
                endif
              endif
             enddo 
             if (lheader) then
               write(30,fmt='(A,1X,12(I3.3,6X))') '# sat ins code phase chan1 chan2 flag ',iparams(:) 
               lheader=.false.
             endif
             write(cform,'(a40,i2,a10,a4)') '(I8.8,I4.4,1X,3(I3,1X),I2,2(1X,I6),I2,1X,',iparams_size,'(F10.3,1X))'
             write(30,fmt=cform) idate, itime,isat,isensor,icodetype,iphase,ich1,ich2,iflag,zz1(:)
            endif
           enddo loopdim8
          enddo loopdim7
         enddo loopdim6
        enddo loopdim5
       enddo loopdim4
      enddo loopdim3
     enddo loopdim2
   enddo loopdim1
   close(30)
END
