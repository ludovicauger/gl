subroutine decodemetieopera(inputfile,loutfile,outputfile,verbosity,conrad_polar)
#ifdef METIE
!----------------------------------------------------------------------
!  this program uses libbufrR64: bufrex
!                                pbopen
!                                pbbufr
!                                bus0123
!                                buukey
!                                busel
!                                bufrex
!                                pbclose
!                                gbytes
!----------------------------------------------------------------------
!   note on bufr:
!         jwork must be >= jelem * nsub_max  (nsub=no. subsets)
!         nsub_max=448
!----------------------------------------------------------------------
!  use conrad i/o stuff
!  use conrad_types,only:conrad_cartesian_meta
  use conrad_types,only:conrad_cartesian_meta,conrad_polar_meta,&
       &conrad_flags
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2
  use conrad,only:conradWrite,&
       &conrad_settings,&
       &conradReport,&
       &conradInit,conradOpenWrite,conradCloseWrite
  use conrad_print,only:printConradProduct
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs
  use conrad_statuscodes        !< for status code constants etc
!----------------------------------------------------------------------
  integer,intent(in)               :: verbosity
  integer                          :: plot = 0

  character(len=255),intent(in)    :: inputfile
  character(len=255),intent(inout) :: outputfile
  logical,intent(in)               :: loutfile
  character(len=16)                :: myname='DecodeMetieOpera'

  type(conrad_polar_meta)          :: conrad_polar
  type(conrad_flags)               :: flag, blankflag
!----------------------------------------------------------------------
  logical lkey
#     include "parameter.h"
  integer kvals_img
  character(len=80) cvals(jelem)
  character(len=64) cnames(jelem), cnames_img(jelem), cnames_meta(jelem)
  character(len=24) cunits(jelem), cunits_img(jelem), cunits_meta(jelem)
  real*8 values(jwork), values_img(500), values_meta(500)
  integer*4 ipixels(jwork)
  integer,allocatable          :: imgdata(:,:,:)
  integer,allocatable          :: slcdata(:,:)
  integer                      :: ibufi(jpbufli)
  integer                      :: kel
  integer                      :: kbufl
  integer                      :: ntdlst(jelem),ntdexp(jelem),ndata(400)
  integer                      :: ntdexl, ntdlen
  integer                      :: ntdexl_meta
  integer                      :: ntdexl_img
  integer                      :: ntdexp_img(jelem)
  integer                      :: ntdexp_meta(jelem)
  integer                      :: ksize_img_bytes, kpixel_size
  integer                      :: nsup(jsup)  ,nsec0(jsec0),nsec1(jsec1)
  integer                      :: nsec2(jsec2),nsec3(jsec3),nsec4(jsec4)
  integer                      :: nkey (jkey)
  integer                      :: notsc2
  integer                      :: nslen
  integer                      :: ilen
  integer                      :: itype
  integer                      :: isubtyp
  integer                      :: isubset
  integer                      :: ident
  integer                      :: mvdim1, nvdim1, mvdim2
  character(len=8) ystat
!------------------------------------------------------------
  integer                      :: slices = 1           !< slices to fill (elevations)
  integer                      :: buffersize
  character(len=3)             :: datatype
  character(len=255)           :: filename
  character(len=255)           :: s
  integer                      :: iret
!------------------------------------------------------------
  real*8                       :: year, mnth, dday, hour, mint
  real*8                       :: hght
  real*8                       :: lat(5),lon(5)
  real*8                       :: rlat,rlon
  real*8                       :: wmob,wmos
  real*8                       :: grid,rbin,ares,bino,azmo
  real*8                       :: pix_x,pix_y
  integer                      :: nrow,ncol !< nrow = ray; ncol = bin
  real*8                       :: dbav,dbbv
  real*8                       :: vrav,vrbv
  real,allocatable             :: anel(:)
!------------------------------------------------------------
  integer                      :: kunit
  integer                      :: ierr
  integer                      :: i,j,k,l
  integer                      :: sliceno
  integer                      :: pixnum
  integer                      :: ltcnt,lncnt
!------------------------------------------------------------
  do i=1,400
    ndata(i)=0
  enddo
  call pbopen(kunit,inputfile,'r',ierr)
  if ( ierr .lt. 0) write(6,*)myname, ': No file. Stopping', ierr
  if ( ierr .lt. 0) stop
!------------------------------------------------------------
  i=0
  notsc2=0
  ierr=0
  nslen=4
  call pbbufr(kunit,ibufi,nslen*jpbufli,ilen,ierr)
  if(ierr.eq.-1)then
    call pbclose(kunit,ierr)
    write(6,*)'################## end ############################'
    stop
  else if(ierr.ne.0)then
    write(6,'('' bufr read error..'')')
    call pbclose(kunit,ierr)
    stop
  endif
  call gbytes(ibufi,kbufl,32,24,0,1)
  ilen=ilen/nslen
  if(ilen.le.8)stop 2   
!----------- get bufr type/subtyp ---------------------------
  ierr=0
  call bus0123(ilen,ibufi,nsup,nsec0,nsec1,nsec2,nsec3,ierr)
  if (ierr.ne.0) then
     write(6,'(''  error in bus0123 ... ierr= '',i12)')ierr
     stop 2
  endif
  kel=jelem/nsec3(3)
  write(6,*)myname, ' : kel = ', kel
  if(kel.gt.jelem) kel=jelem
  if ( verbosity > 5 ) write(6,*)'################## sec 0 ##########################'
  if ( verbosity > 5 ) call buprs0(nsec0)
  itype=nsec1(6)
  isubtyp=nsec1(7)
  if ( verbosity > 5 ) write(6,*)'################## sec 1 ##########################'
  if ( verbosity > 5 ) call buprs1(nsec1)
!----------- optional rdb key -------------------------------
  if(nsec1(5).ne.128)then
    lkey=.false.
    if(notsc2.eq.0)then
      notsc2=1
      if ( verbosity > 2 ) write(6,*)'################## sec 2 ##########################'
      if ( verbosity > 2 ) write(6,'('' bufr section 2 not present'')')
    endif
  else
    lkey=.true.
  endif
  if(lkey)then
    ierr=0
    call buukey(nsec1,nsec2,nkey,nsup,ierr)
    if (ierr.ne.0) then
      write(6,'('' error expanding rdb key'')')
      write(6,'('' ierr            = '',i10)') ierr
      stop
    endif
    if ( verbosity > 5 ) write(6,*)'################## sec 2 ##########################'
    if ( verbosity > 5 ) call buprs2(nsec1,nsec2,nkey,nsup,ierr)
    ystat=' '
    if(itype.le.2.or.itype.eq.4)then
      ident=nkey(15)
      do i=1,8
        ystat(i:i)=char(nkey(15+i))
      enddo
    else
      ident=nkey(15)
      write(ystat,'(i3)')ident
      if(ystat(1:1).eq.' ')ystat(1:1)='0'
      if(ystat(2:2).eq.' ')ystat(2:2)='0'
    endif
  endif
  mvdim2=nsup(6)
  mvdim1=jelem
  nvdim1=mvdim1
  ierr=0
  write(6,*)myname, ': expanding BUFR using bufrex ..............'
  call bufrex(ilen,ibufi,nsup,nsec0,nsec1,nsec2,nsec3, nsec4,mvdim1,cnames,cunits,kel,values,cvals,ierr)
  if (ierr.ne.0) then
    write(6,'(''  error in bufrex..ierr= '',i12)') ierr
    stop 2
  endif
  mvdim1=nsup(5)
  isubset=1
  call busel2(isubset,kel,ntdlen,ntdlst,ntdexl,ntdexp, cnames,cunits,ierr)
  if (ierr.ne.0) then
    write(6,'(''  error in busel2 ..ierr= '',i10)') ierr
    call pbclose(kunit,ierr)
    stop
  endif
  if ( verbosity > 5 ) write(6,*)'################## sec 3 unexpanded ###############'
  if ( verbosity > 5 ) call buprs3(nsec3,ntdlen,ntdlst,ntdexl,ntdexp,jelem,cnames)
  slices=0
  do i=1,ntdlen
    if ( verbosity > 2 ) then
      write(6,*)i, ntdlst(i)
    endif
    if ( ntdlst(i) == 321193 ) slices=slices+1
  enddo
  if ( verbosity > 1 ) write(6,*)'################## get pixel meta data ############'
!     get full image as array of pixel values
  write(6,*)myname, 'retrieving meta data from BUFR message ..............'
  call buget_opera_imeta(ntdexl,ntdexp,cnames,cunits,&
  &                       kel,values,ntdexl_meta,ntdexp_meta,&
  &                       cnames_meta,cunits_meta,values_meta,&
  &                       verbosity)
  if ( verbosity > 1 ) write(6,*)'################## got pixel meta data ############'
  wmob=rmiss   ! 
  wmos=rmiss
  lat(:)= rmiss  ! 
  lon(:)=rmiss
  hght=rmiss
  year=rmiss
  mnth=rmiss
  dday=rmiss
  hour=rmiss
  mint=rmiss
  grid=rmiss
  pix_x=rmiss
  pix_y=rmiss
  nrow=0
  ncol=0
  rbin=rmiss  ! Range-bin size;Meter
  ares=rmiss  ! Azimuthal resolution;Degree
  bino=rmiss  ! Range-bin offset;Meter
  azmo=rmiss  ! Azimuth offset;Degree
  dbav=rmiss  ! dBz-value offset (av);m/s
  dbbv=rmiss  ! dBz-value increment (bv);m/s
  vrav=rmiss  ! V-value offset (av);m/s
  vrbv=rmiss  ! V-value increment (bv);m/s
  allocate(anel(slices))
  anel(:)=rmiss  ! Antenna elevation;Degree
  ltcnt=0
  lncnt=0
  do j=1,ntdexl_meta
    if ( verbosity > 1 ) write(6,*) myname, ': ', j, ntdexp_meta(j), values_meta(j)
    if ( ntdexp_meta(j) ==  1001 ) wmob=values_meta(j)   ! 
    if ( ntdexp_meta(j) ==  1002 ) wmos=values_meta(j)
    if ( ntdexp_meta(j) ==  5002 .or. ntdexp_meta(j) ==  5001 ) then
      ltcnt=ltcnt+1
      lat(ltcnt)=values_meta(j)   ! 
    endif
    if ( ntdexp_meta(j) ==  6002 .or. ntdexp_meta(j) ==  6001 ) then
      lncnt=lncnt+1
      lon(lncnt)=values_meta(j)   ! 
    endif
    if ( ntdexp_meta(j) ==  7001 ) hght=values_meta(j)
    if ( ntdexp_meta(j) ==  4001 ) year=values_meta(j)
    if ( ntdexp_meta(j) ==  4002 ) mnth=values_meta(j)
    if ( ntdexp_meta(j) ==  4003 ) dday=values_meta(j)
    if ( ntdexp_meta(j) ==  4004 ) hour=values_meta(j)
    if ( ntdexp_meta(j) ==  4005 ) mint=values_meta(j)
    if ( ntdexp_meta(j) == 29002 ) grid=values_meta(j)
    if ( ntdexp_meta(j) ==  5033 ) pix_x=values_meta(j)/1000.0
    if ( ntdexp_meta(j) ==  6033 ) pix_y=values_meta(j)/1000.0
    if ( ntdexp_meta(j) == 30022 ) nrow=int(values_meta(j))
    if ( ntdexp_meta(j) == 30021 ) ncol=int(values_meta(j))
    if ( ntdexp_meta(j) == 21201 ) rbin=values_meta(j)  ! Range-bin size;Meter
    if ( ntdexp_meta(j) == 21202 ) ares=values_meta(j)  ! Azimuthal resolution;Degree
    if ( ntdexp_meta(j) == 21203 ) bino=values_meta(j)  ! Range-bin offset;Meter
    if ( ntdexp_meta(j) == 21204 ) azmo=values_meta(j)  ! Azimuth offset;Degree
    if ( ntdexp_meta(j) == 21198 ) dbav=values_meta(j)  ! dBZ-value offset (Alpha);dBZ
    if ( ntdexp_meta(j) == 21199 ) dbbv=values_meta(j)  ! dBZ-value increment (Beta);dBZ
    if ( ntdexp_meta(j) == 21205 ) vrav=values_meta(j)  ! Vr-value offset (Alpha);dBZ
    if ( ntdexp_meta(j) == 21206 ) vrbv=values_meta(j)  ! Vr-value increment (Beta);dBZ
  enddo
  if ( vrav /= rmiss .and. vrbv /= rmiss ) then
    datatype="vr"
  elseif ( dbav /= rmiss .and. dbbv /= rmiss ) then
    datatype="dbz"
  else
    write(6,*)myname, ' : unrecognised datatype in OPERA BUFR file .........'
    stop
  endif
  if (ltcnt.eq.5) then
    rlat=lat(5)
  elseif (ltcnt.eq.1) then
    rlat=lat(1)
  endif
  if (lncnt.eq.5) then
    rlon=lon(5)
  elseif (lncnt.eq.1) then
    rlon=lon(1)
  endif
  if ((abs(rlat - 53.4000) .lt. 0.1001) .and. (abs(rlon + 6.2000 ) .lt. 0.1001) ) then
     write(6,*)myname, ': Dublin Radar', rlat,rlon
     wmob=3
     wmos=962
  elseif ( (abs(rlat - 52.7000 ) .lt. 0.1001) .and. (abs(rlon + 9.0000 ) .lt. 0.1001) ) then
     write(6,*)myname, ': Shannon Radar', rlat,rlon
     wmob=3
     wmos=969
  else
     write(6,*)myname, ': Unknown location. Stopping ...', rlat,rlon
     stop
  endif
  if ( verbosity > 0 ) then
    write(6,*)'############# start diag ##########################'
    write(6,*) myname, ': wmob=',wmob
    write(6,*) myname, ': wmos=',wmos
    write(6,*) myname, ': ltcnt,lncnt=',ltcnt,ltcnt
    write(6,*) myname, ': hght=',hght
    write(6,*) myname, ': year=',year
    write(6,*) myname, ': mnth=',mnth
    write(6,*) myname, ': dday=',dday
    write(6,*) myname, ': hour=',hour
    write(6,*) myname, ': mint=',mint
    write(6,*) myname, ': grid=',grid
    write(6,*) myname, ': pixx=',pix_x
    write(6,*) myname, ': pixy=',pix_y
    write(6,*) myname, ': nrow=',nrow
    write(6,*) myname, ': ncol=',ncol
    write(6,*) myname, ': rbin=',rbin
    write(6,*) myname, ': ares=',ares
    write(6,*) myname, ': bino=',bino
    write(6,*) myname, ': azmo=',azmo
    write(6,*) myname, ': dbav=',dbav
    write(6,*) myname, ': dbbv=',dbbv
    write(6,*) myname, ': vrav=',vrav
    write(6,*) myname, ': vrbv=',vrbv
    write(6,*) myname, ': slices = ', slices
    write(6,*)'###############   end diag ########################'
  endif
  allocate(imgdata(slices,nrow,ncol))
  allocate(slcdata(nrow,ncol))
  if (.not.allocated(conrad_polar%polar%slices)) then
     allocate(conrad_polar%polar%slices(slices),stat=iret)
     if(iret /= 0) then
        write(*,*) myname, "Allocation error: ",&
             &"conrad_polar%polar%slices(slices)",&
             &slices,iret
        stop 1
     endif
  endif
  write(6,*)myname, 'retrieving pixel values from BUFR message ...........'
  call buget_opera_pixel(ntdexl,ntdexp,cnames,cunits,&
 &      anel,&
 &      kel,values,ntdexl_img,ntdexp_img,&
 &      cnames_img,cunits_img,kvals_img,values_img,&
 &      ksize_img_bytes,ipixels,kpixel_size,&
 &      verbosity)
  if ( verbosity > 1 ) write(6,*)'################## got pixel values ###############'
  if ( verbosity > 1 ) write(6,*)'#### ', nrow, ncol
! now put all the pixel values into imgdata array
  do j=1,slices
    do k=1,nrow
      do l=1,ncol
        pixnum=(j-1)*nrow*ncol+(k-1)*ncol+l
        if ( verbosity > 8 ) write(6,*) myname, ': pixnum = ', j,k,l,pixnum
        imgdata(j,k,l)=ipixels(pixnum)
      enddo
    enddo
  enddo
! Dump data in ASCII format for use with gnuplot
  if (plot == 1 ) then
    do j=1,slices
      write(s, '(I2.2,A,I3.3,A,I3.3)' )j,'_',nrow,'_',ncol
      filename='slice'// trim(s) //'.pol'
      open(unit=11,file=filename)
      do k=1,nrow
        do l=1,ncol
          write(11,'(F7.3,X,F7.3,X,I3.3)') k*360.0/nrow,(l*rbin)/1000.0,imgdata(j,k,l)
        enddo
        write(11,*)'        '
      enddo
      close(11)
    enddo
    do j=1,slices
      write(s, '(I2.2,A,I3.3,A,I3.3)' )j,'_',nrow,'_',ncol
      filename='slice'// trim(s) //'.cart'
      open(unit=12,file=filename)
      do k=1,nrow
        do l=1,ncol
          write(12,'(I3.3,X,I3.3,X,I3.3)') k,l,imgdata(j,k,l)
        enddo
        write(12,*)'        '
      enddo
      close(12)
    enddo
  endif
  if ( verbosity > 0 ) write(6,*) myname, ': Images read, write some MF BUFR'
! Print some info
  if ( verbosity > 0 ) call conradReport
  if ( grid == 1 ) then
  buffersize=ncol*nrow
  conrad_polar%file_type                    = "Opera BUFR"
  conrad_polar%file_epoch                   = 0
  conrad_polar%product_epoch                = &
       &datetimeToEpochSecs(&
       &nint(year),&
       &nint(mnth),&
       &nint(dday),&
       &nint(hour),&
       &nint(mint),&
       &0)

  if ( wmos == 969 ) then
    conrad_polar%radarinfo%sitename           =   "Dublin Airport"
    conrad_polar%radarinfo%base_alt           =   hght - 10.
    conrad_polar%radarinfo%antenna_height     =   hght
  elseif ( wmos == 962 ) then
    conrad_polar%radarinfo%sitename           =   "Shannon Airport"
    conrad_polar%radarinfo%base_alt           =   hght - 10.
    conrad_polar%radarinfo%antenna_height     =   hght
  else
    write(6,*)myname, ': how did I get this far? Stopping ...'
    stop
  endif
  conrad_polar%radarinfo%wmoid              =   (wmob*1000)+wmos
  conrad_polar%radarinfo%radar_lat_sphere   =   rlat
  conrad_polar%radarinfo%radar_lon_sphere   =   rlon 
  conrad_polar%polar%scan_start_epoch       =   conrad_polar%product_epoch
  conrad_polar%polar%scan_end_epoch         =   conrad_polar%product_epoch
  conrad_polar%polar%n_of_slices            =   slices
  do sliceno=1,slices
    ! *** Allocate data arrays
    ! Allocate pixel value array
    if ( wmos == 969 ) then
      conrad_polar%polar%slices(sliceno)%radar_constant=-72.22
      conrad_polar%polar%slices(sliceno)%radar_sensibility=-52.0
    elseif ( wmos == 962 ) then
      conrad_polar%polar%slices(sliceno)%radar_constant=-69.56
      conrad_polar%polar%slices(sliceno)%radar_sensibility=-52.0
    else
      write(6,*)myname, ': how did I get this far? Stopping ...'
      stop
    endif
    if(.not.allocated(conrad_polar%polar%slices(sliceno)%buffer)) then
      allocate(conrad_polar%polar%slices(sliceno)%buffer(buffersize),&
             &stat=iret)
      if(iret /= 0) then
        write(*,*) myname, "Allocation error: ",&
        &"conrad_polar%polar%slices(sliceno)%buffer(&
        &buffersize)",slices,iret
        stop 1
      endif
    endif

     ! Allocate flag value array
     if (.not.allocated(conrad_polar%polar%slices(sliceno)%flags)) then
        allocate(conrad_polar%polar%slices(sliceno)%flags(buffersize),&
             &stat=iret)
        if(iret /= 0) then
           write(*,*) myname, "Allocation error: ",&
                &"conrad_polar%polar%slices(sliceno)%flags&
                &(buffersize)",slices,iret
           stop 1
        endif
     endif
     if (size(conrad_polar%polar%slices) /= slices) then
        write(*,*) myname,&
             &"conrad_polar%polar%slices) /= slices"
        write(*,*) myname,"This was not expected."
        stop 1
     endif
     conrad_polar%polar%slices(sliceno)%datatype        =   datatype
     conrad_polar%polar%slices(sliceno)%n_of_bins       =   ncol
     conrad_polar%polar%slices(sliceno)%n_of_rays       =   nrow
     conrad_polar%polar%slices(sliceno)%flags_size      =   &
          &conrad_polar%polar%slices(sliceno)%n_of_bins *   &
          & conrad_polar%polar%slices(sliceno)%n_of_rays
     conrad_polar%polar%slices(sliceno)%buffer_size     =   &
          &conrad_polar%polar%slices(sliceno)%n_of_bins *   &
          & conrad_polar%polar%slices(sliceno)%n_of_rays
     conrad_polar%polar%slices(sliceno)%rangestep       =   rbin ![m]
     conrad_polar%polar%slices(sliceno)%anglestep       =   (360./ncol)/1000. ![deg/1000]
     
     write(*,*) myname,"anel = ", anel(sliceno)
     conrad_polar%polar%slices(sliceno)%elevation_angle =   anel(sliceno)
     conrad_polar%polar%slices(sliceno)%is_doppler_mode =   1
     conrad_polar%polar%slices(sliceno)%beamwidth       =   0.89
     conrad_polar%polar%slices(sliceno)%pix_obs_max = 255
     conrad_polar%polar%slices(sliceno)%pix_obs_min = 1
     if ( datatype == "dbz" ) then
       conrad_polar%polar%slices(sliceno)%alpha           =   dbbv
       conrad_polar%polar%slices(sliceno)%beta            =   dbav
       write(6,*)myname, ' : alpha = ', conrad_polar%polar%slices(sliceno)%alpha
       write(6,*)myname, ' : beta  = ', conrad_polar%polar%slices(sliceno)%beta
     elseif ( datatype =="vr" ) then
       conrad_polar%polar%slices(sliceno)%alpha           =   vrbv
       conrad_polar%polar%slices(sliceno)%beta            =   vrav
       write(6,*)myname, ' : alpha = ', conrad_polar%polar%slices(sliceno)%alpha
       write(6,*)myname, ' : beta  = ', conrad_polar%polar%slices(sliceno)%beta
     else
       write(6,*)myname, ' : unknown data type (', datatype, ') ... stopping'
       stop
     endif
!     conrad_polar%polar%slices(sliceno)%alpha           =   0.5
!     conrad_polar%polar%slices(sliceno)%beta            =   -32.000
     conrad_polar%polar%slices(sliceno)%zr_a            =   rmiss
     conrad_polar%polar%slices(sliceno)%zr_b            =   rmiss
     conrad_polar%polar%slices(sliceno)%start_epoch     =   &
          &datetimeToEpochSecs(&
          &nint(year),&
          &nint(mnth),&
          &nint(dday),&
          &nint(hour),&
          &nint(mint),&
          &1) !start one sec past
    conrad_polar%polar%slices(sliceno)%end_epoch         =   &
          &datetimeToEpochSecs(&
          &nint(year),&
          &nint(mnth),&
          &nint(dday),&
          &nint(hour),&
          &nint(mint),&
          &11)!end eleven secs past

       do j=1,nrow
        do k=1,ncol
           conrad_polar%polar%slices(sliceno)%buffer((j-1)*ncol+k) = imgdata(sliceno,j,k)
           if (verbosity > 8 ) then
             write(*,*) "conrad_polar%polar%slices(",sliceno,")%buffer(",(j-1)*ncol+k,")=", &
             conrad_polar%polar%slices(sliceno)%buffer((j-1)*ncol+k)
           endif
         enddo
       enddo
   do i=1,buffersize
        flag = blankflag
        if(mod(i,16) == 0+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 1+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 2+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 3+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 4+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 5+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 6+(sliceno-1)) flag%is_nodata      = CTRUE
        if(mod(i,16) == 7+(sliceno-1)) flag%is_drizzle     = CTRUE
        if(mod(i,16) == 8+(sliceno-1)) flag%is_rain        = CTRUE
        if(mod(i,16) == 9+(sliceno-1)) flag%is_largedrops  = CTRUE
        if(mod(i,16) ==10+(sliceno-1)) flag%is_rainhail    = CTRUE
        if(mod(i,16) ==11+(sliceno-1)) flag%is_sleet       = CTRUE
        if(mod(i,16) ==12+(sliceno-1)) flag%is_hail        = CTRUE
        if(mod(i,16) ==13+(sliceno-1)) flag%is_drysnow     = CTRUE
        if(mod(i,16) ==14+(sliceno-1)) flag%is_slush       = CTRUE
        if(mod(i,16) ==15+(sliceno-1)) flag%is_crystals    = CTRUE
        conrad_polar%polar%slices(sliceno)%flags(i) = flag
     enddo
  enddo
    if ( verbosity > 0 ) call printConradProduct(conrad_polar)
  else
    write(*,*) myname,"Unknown grid. Stopping ..."
    stop 3
  endif
! Let the conrad module open the file for writing
  if ( .not. loutfile ) then
!    write(outputfile,'(a2,i4.4,i2.2,i2.2,i2.2,i2.2,a1,i2.2,i3.3,a1,a2,a4)')'ob', &
!    int(year),int(mnth),int(dday),int(hour),int(mint),'.',int(wmob),int(wmos),'.',datatype(1:2),'.rad'
    write(outputfile,'(a2,i4.4,i2.2,i2.2,i2.2,a1,i2.2,i3.3,a1,a2,a4)')'ob', &
    int(year),int(mnth),int(dday),int(hour),'.',int(wmob),int(wmos),'.',datatype(1:2),'.rad'
  endif
  end subroutine decodemetieopera
#endif
