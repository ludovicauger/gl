subroutine odbread(kmaxread)


!     Read data from an ODB
!     return useful values for processing.
!     Static version without context as suggested by Sami

!     Method: use ad hoc query obstat.sql to approximate mfbk/rfbk layout:
! real part:
! idtyp is varno@body
! irlat is lat@hdr , converted to degrees
! irlon is lon@hdr , converted to degrees
! idpre is press@body, with some doctoring
! idval is obsvalue@body
! ifgdp is fg_depar@body
! iandp is an_depar@body
! iober is obs_error@errstat
! ifger is fg_error@errstat
! il1dp is lores[1]@update
! ih1dp is hires[1]@update
! il2dp is lores[2]@update
! ipbgr is fg_check_1@update
! ipval is fg_check_2@update
! ibcor is biascorr@body
! istid is statid@hdr (only usable if rfbk is 64-bit)
! ibcctrl is biasctrl@body
! isoe is solar_elevation@reo3  ! Only available in the reo3 sql
! ifov is fov@atovs             ! Only available in the tovs sql
! ian_sens is an_sens_obs 
! integer flag  part:
! irtyp is codetype@hdr
! irins is generated below using codetype@hdr and sensor@hdr
! irtim is time@hdr
! idate is date@hdr
! idsta is status@body , shifted
! irsta is status@hdr  , shifted
! irevt is event1@hdr  , shifted
! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)
! idflg is anflag@body , shifted
! idevt is event1@body , shifted

! chstid is converted from statid@hdr (which is genuine 64-bit data)

!     Made in collaboration between CNRM and ECMWF 2002.

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli            Add support for ASCAT
  ! 20080416 D. Puech           Add support for radar wind

!     Global variables
use msgpass
use globvar
use bufrcodes
use obsdata
use stathard

implicit none

integer, intent(in)  :: kmaxread

!     Local variables
integer jrep,jdat,isatid,ista,iend
integer rc,idim,ipool,nrows,ncols,jj,jlayer,ihandle,ifbkpart
save ihandle
integer indata,inrep,iobscodetype
integer i_twindow, i_refdate, i_reftime, i_refdt(2), i_sign, i_len
logical LL_use_twindow
character(len=10) CL_basedate ! in format YYYYMMDDHH
character(len=8) :: cstatid
character(len=18) :: clodbview
real :: rpi=3.14159265358979
real zrlat,zrlon,zrtim,zdate,zrsta,zrevt
real zoch,zscanline,zradcurv
real zbuf,zu1,zv1,zu2,zv2,zcloud
integer iskip,iinstrbufr,ictypebufr,isatidbufr,iretrtype,ioccult
integer ibody_chunk, ibody_min, ibody_max, ibody_limit, idummy
integer iinstrodb,jpool,iobscount,inbdata,isens,iinst,iprod_type
logical llodbtobufr
real(kind=8), allocatable :: odbdata(:,:)
integer(kind=4), allocatable :: idtfix(:,:)
integer :: fast_physproc, xfast
fast_physproc(xfast) = mod(xfast-1,nproc)+1

! Method: we fit as many whole reports as we can into rfbk,
!         enlarging it if necessary to fit at least one report.

! Open ODB. This will determine the number of pools
 
iobscount=0

ioccult=0

if (trim(ctovsornot)=='tovs' .or. trim(ctovsornot)=='TOVS') then
  clodbview='obstat_tovs'
elseif (trim(ctovsornot)=='reo3' .or. trim(ctovsornot)=='REO3') then
  clodbview='obstat_reo3'
elseif (trim(ctovsornot)=='gpsro' .or. trim(ctovsornot)=='GPSRO') then
  clodbview='obstat_gpsro'
elseif (trim(ctovsornot)=='radwd' .or. trim(ctovsornot)=='RADWD') then
  clodbview='obstat_radwd'
elseif (lera40) then
  clodbview='obstat_era40'
else
  clodbview='obstat'
endif
if (lslimsql) then
  clodbview=trim(clodbview)//'_slim'
endif

ihandle = ODB_open(odbfiletype, 'READONLY', ntotchunk)
print*,'odbread: sql used=',clodbview, '   number of pools=',ntotchunk
!!--call getmemstat(6,'After ODB_open()')
rc=ODB_addview(ihandle, clodbview)

!-- time window definition (if available)
call util_cgetenv('OBSTAT_YYYYMMDDHH', ' ', CL_basedate, i_len) ! Expect format YYYYMMDDHH
if (CL_basedate /= ' ') then
  call util_igetenv('OBSTAT_TWINDOW', 6, i_twindow) ! Time-window around basedate in hours (usually 6)
  i_twindow = i_twindow * 3600 ! Now in seconds
  read(CL_basedate, '(i8)') i_refdate ! Reference date (BASEDATE's yyyymmdd)
  read(CL_basedate, '(8x,i2)')  i_reftime
  i_reftime = i_reftime * 10000         ! Reference time (BASEDATE's hhmmss)
  i_refdt(1) = -i_twindow/2 + 60   ! Left delta margin in secs  (- TWINDOW/2 + 1 minute)
  i_refdt(2) = +i_twindow/2 +  0   ! Right delta margin in secs (+ TWINDOW/2 ... exact)
  do jj=1,size(i_refdt)
    i_sign = 1
    if (i_refdt(jj) < 0) i_sign = -1
    i_refdt(jj) = abs(i_refdt(jj))
    i_refdt(jj) = (i_refdt(jj)/3600) * 10000 + &
                  (mod(i_refdt(jj),3600)/60) * 100 + mod(i_refdt(jj),60)
    i_refdt(jj) = i_refdt(jj) * i_sign ! Now in hhmmss, + or -
  enddo
  rc = ODB_setval(ihandle, '$refdate', i_refdate, viewname=clodbview) ! in yyyymmdd
  rc = ODB_setval(ihandle, '$reftime', i_reftime, viewname=clodbview) ! in hhmmss
  rc = ODB_setval(ihandle, '$refdt_l', i_refdt(1), viewname=clodbview) ! in +/-hhmmss
  rc = ODB_setval(ihandle, '$refdt_r', i_refdt(2), viewname=clodbview) ! in +/-hhmmss
  rc = ODB_setval(ihandle, '$use_twindow', 1, viewname=clodbview)
  LL_use_twindow = .TRUE.
  print '(1x,a,i8.8,1x,i6.6," ",i7.6,a,i8.8,1x,i6.6,"+",i7.6,a)',       &
    'Using time window from [',i_refdate, i_reftime, i_refdt(1),' to ', &
                               i_refdate, i_reftime, i_refdt(2),']'

!-- Since some (notably ATOVS) data may have TIME-seconds still at 60 sec,
!   lets fix them
!   Method used: 
!   - call fix_date_and_time.sql to retrieve erroneous DATE & TIME
!   - substract -1 from TIME and pass back to database (memory only; db=READONLY)

!!  rc=ODB_addview(ihandle, 'fix_date_and_time')
!
!   New method available Jan'05 (for CY30): 
!   - lets twindow()-function (used in SQL) to allow such errors
!   - no need to call ODB_put and ODB_IO_METHOD=5 becomes thus available

  call codb_allow_time_error(1)

else ! disable use of time window altogether
  LL_use_twindow = .FALSE.
  rc = ODB_setval(ihandle, '$use_twindow', 0, viewname=clodbview)
  print *,'Use of time window disabled'
endif

call util_igetenv('OBSTAT_BODY_CHUNK', -1, ibody_chunk) 
if (ibody_chunk <= 0) ibody_chunk = -1 ! i.e. ALL in one go
print *,'OBSTAT_BODY_CHUNK=',ibody_chunk

pool_loop: do jpool=1,ntotchunk
  ibody_max = 0
  if (ibody_chunk > 0) then
    rc = ODB_getsize(ihandle, '@body', ibody_limit, idummy, poolno=jpool)
  endif
  if (iobscount>kmaxread) exit pool_loop

  if (fast_physproc(jpool) /= myproc) cycle pool_loop

  ! Get ODB view.
  
  !print *,'odbread: call ODB_select, pool no.=',jpool

!-- obsolete, since codb_allow_time_error(1) was called
!  if (LL_use_twindow) then
!    rc = ODB_select(ihandle,'fix_date_and_time', nrows, ncols, nra=idim, poolno=jpool)
!    if (nrows > 0 .and. ncols == 2) then
!      allocate(idtfix(idim,0:ncols))
!      rc = ODB_get(ihandle,'fix_date_and_time', idtfix, nrows, ncols, poolno=jpool)
!      do jj=1,nrows
!        if (idtfix(jj,2) >= 60) idtfix(jj,2) = 59 ! A quick fix: force seconds to be 59
!      enddo
!      !-- the following does *NOT* go to disk, but memory, since dbase is READONLY
!      rc = ODB_put(ihandle,'fix_date_and_time', idtfix, nrows, ncols, poolno=jpool)
!      rc = ODB_cancel(ihandle,'fix_date_and_time', poolno=jpool)
!      deallocate(idtfix)
!    endif
!  endif ! if (LL_use_twindow)

 100  continue
  if (ibody_chunk > 0) then
    ibody_min = ibody_max + 1
    if (ibody_min > ibody_limit) goto 999
    ibody_max = min(ibody_max + ibody_chunk, ibody_limit)
    rc = ODB_setval(ihandle, '$body_min', ibody_min, viewname=clodbview)
    rc = ODB_setval(ihandle, '$body_max', ibody_max, viewname=clodbview)
  endif

  rc = ODB_select(ihandle,clodbview, indata, ncols, nra=idim, poolno=jpool)
  print *,'odbread: total number of data/columns for chunk no. ',jpool,&
    '  ',indata,ncols,idim,ibody_min,ibody_max
  if (indata == 0 .and. ibody_chunk == -1) goto 999
  
  ! Prepare mfbk/rfbk arrays, enlarging as required.
  if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:ncols))
  if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
  if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
  if (.not.allocated(chstid)) allocate (chstid(nfbkdim))
  if (indata>nfbkdim) then
    nfbkdim=indata*1.2
    if (jpool>1) print*,'odbread: enlarging mfbk/rfbk/chstid/odbdata to ',nfbkdim
    deallocate(rfbk)
    deallocate(mfbk)
    deallocate(chstid)
    deallocate(odbdata)
    allocate(rfbk(nfbkdim,nbfbk_real))
    allocate(mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
    allocate(chstid(nfbkdim))
    allocate(odbdata(nfbkdim,0:ncols))
  endif
  rfbk(:,:)=rindef
  mfbk(:,:)=nindef
  chstid(:)=' '  ! security

  odbdata(:,:)=0.
  
  ! load odbdata
  rc = ODB_get(ihandle,clodbview, odbdata, indata, poolno=jpool)
  ! close view
  rc = ODB_cancel(ihandle,clodbview, poolno=jpool)

  ! Conversion from ODB to obstat format & units
  
  ! bitmaps require some shifting around to reproduce BUFR practice
  
  odbdata(1:indata,idsta) = ishft(int(odbdata(1:indata,idsta)),1)   ! status@body
  odbdata(1:indata,irsta) = ishft(int(odbdata(1:indata,irsta)),1)   ! status@hdr
  odbdata(1:indata,irevt) = ishft(int(odbdata(1:indata,irevt)),-1)  ! status@hdr  divide by 4 !!
  odbdata(1:indata,idflg) = int(odbdata(1:indata,idflg))            ! anflag@body
  odbdata(1:indata,idevt) = ishft(int(odbdata(1:indata,idevt)),1)   ! event1@body

  
  ! convert lat/lon to degrees
  
  if (.not.lslimsql) then
    odbdata(1:indata,irlat) = odbdata(1:indata,irlat)*180./rpi
    odbdata(1:indata,irlon) = odbdata(1:indata,irlon)*180./rpi
  endif

  
  inbdata=indata
  iskip=1
  
  data_loop: do jj=1,indata

    iobscount=iobscount+1
    if (iobscount>kmaxread) then
      inbdata=iobscount-1
      exit data_loop
    endif
  
    ! crack 'observation characteristics' word obschar@hdr :
    !                              !codetype bit10// OBS. CODE TYPE
    !                              !instype bit10// INS. TYPE
    !                              !retrtype bit6// RETRIEVAL TYPE
!   iobscodetype=ibits(int(odbdata(jj,irtyp)),0,10)   !obstype
    iobscodetype     =odbdata(jj,irtyp)  !obstype
    if (lera40) then
      ! Convert from old codetype numbering convention used for ERA40 to new style naming
      if (iobscodetype==54) iobscodetype=210
    endif
    

!   Auxiliary sql values only used in odbread.F90 are at the end of the request
!   instrument type,  retrieval type, area type and scanline
!   are new words in ODB and will be used here, and only here, as such
    ifbkpart=nbfbk_real+nbfbk_int
    if (trim(ctovsornot)=='tovs' .or. trim(ctovsornot)=='TOVS') then
      zscanline        =odbdata(jj,ifbkpart+1)
    else
      zscanline = 0.
    endif
    if (trim(ctovsornot)=='reo3' .or. trim(ctovsornot)=='REO3') then
      iprod_type =nint(odbdata(jj,ifbkpart+1))
    else
      iprod_type = 0
    endif
    if (trim(ctovsornot)=='gpsro' .or. trim(ctovsornot)=='GPSRO') then
      ! Subtract radius of earth from radio occultation observations
      ! The unit is still changed to nearest km
      zradcurv=odbdata(jj,ifbkpart+1)
      if (abs(zradcurv) <= 0.99*abs(rindef) .and.  &
       &  abs(odbdata(jj,idpre)) <= 0.99*abs(rindef)) then
        odbdata(jj,idpre)=nint((odbdata(jj,idpre)-zradcurv)*0.001)
      else
        odbdata(jj,idpre)=rindef
      endif

      ! Determine if it is a rising or setting occultation
      iretrtype=odbdata(jj,ifbkpart+2)
      if (abs(iretrtype) >= 0.99*abs(rindef) .or. iretrtype == 0 ) then
        ioccult=0
      else
        if (btest(iretrtype,13)) then
          ! Rising occultation
          ioccult=1
        else
          ! Setting occultation
          ioccult=0
        endif
      endif
    endif

    if (iobscodetype.eq.0) iobscodetype=1  !!!GPS related temporary modification!!!
    odbdata(jj,irtyp)=iobscodetype
  
  
    ! station ID string
    chstid(jj)=transfer(odbdata(jj,istid),chstid(jj)(1:8))  !string:statid@hdr
  
    ! convert satellite ID from string to integer
    isatid=-1        ! security, part I
    read(chstid(jj),fmt='(i8)',err=995) isatid
  995 continue
  
    !generate the composite intrument code
  
    if (iobscodetype==212.or.iobscodetype==210..or.iobscodetype==52.or. &
     &  iobscodetype==122.or.iobscodetype==300.or.iobscodetype==301.or. &
     &  iobscodetype==139.or. &
     &  iobscodetype==215.or.iobscodetype==200.or. &
     &  iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90  ) then
      if (isatid<0) then
        call abor1('error: non-numeric satellite ID')
      endif
    endif
  
    iinst=99999  ! means 'no instrument'
    isens=int(odbdata(jj,irins))   ! sensor@hdr  (or satinst@hdr for gpsro)
  
    jlayer=0

    if (iobscodetype==212) then  ! for TOVS/RTOVS
      zcloud=0.
      iinst=100*isatid
    elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
                                   !                and sensor (0=hirs 1=msu 2=ssu 3=amsu-a)
  
      if ( any(isatid==(/52,54,55,56,252,253,254,255,256/)) ) then 
        iinst=isatid
      else
        iinst=100*isatid+isens
        if (zscanline.ge.8000. .and. zscanline.lt.0.99*abs(rindef)) then
          iinst=iinst+100000   ! Graeme: EARS data is detected by scanline>8000
        endif
      endif
    elseif ( any(iobscodetype==(/122,139,300,301,215,200/)) ) then
      iinst=isatid    ! for scat, ssm/i and satem.
    elseif (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90) then 
      if(isens.ge.100) then
!for MSG the computational Method is expanded by indicating the  channel_number
!(=100*channel_number + computational Method)
        iinst=isatid*1000+isens
      else
!same treatement as before
        iinst=isatid*10+isens
      endif
    elseif (iobscodetype==206) then   ! Ozone
      iinst= isatid * 1000000 + isens *1000 + iprod_type
    elseif (iobscodetype==187) then
      iinst= 99 * 1000 + isens  ! for DWL
    elseif (iobscodetype==250) then
!      iinst= isatid * 10000 + isens*10 + ioccult ! for gpsro
      iinst= isatid
    elseif (iobscodetype==2) then
      iinst=isens
    else
      iinst=99999  ! Default value means 'no instrument'.
    endif
  
    odbdata(jj,irins)=iinst
  
    ! Compute the current datum index (used for SATEM indexing) based on lat/lon
  
    jlayer=jlayer+1
    if(jj>1)then
      if ( (odbdata(jj,irlat)/=odbdata(jj-1,irlat)).or. &
           (odbdata(jj,irlat)/=odbdata(jj-1,irlat)) )      jlayer=1
    endif
  
    ! Doctor vertical coordinate for some obstypes
    select case(iobscodetype)
      case(211)    ! RTOVS/AMSU indexed from 28 to 42
        if(isatid==206)  odbdata(jj,idpre) = odbdata(jj,idpre) - 27.
        ! SATEMs are indexed by layer
        if(odbdata(jj,idtyp)==57) odbdata(jj,idpre) = jlayer
      case(86)    ! SATEMs are indexed by layer
        odbdata(jj,idpre) = jlayer
    end select
  
    ! Another dirty trick required! 
    ! TEMP/PILOT lowest level winds may be treated as 10 metre wind in ODB
    ! The variable type is reset to from U10m, V10m to U and V
      
    if (any(iobscodetype==(/32,33,35,36,37,39,40,135/))) then
      if(odbdata(jj,idtyp)==41) odbdata(jj,idtyp) = 3.
      if(odbdata(jj,idtyp)==42) odbdata(jj,idtyp) = 4.
    endif

    ! To avoid problems with station ids that does not fit in 32 bit words
    ! Obstat only uses station ids in odbread and for print out diagnostics

    if (odbdata(jj,istid).gt.huge(rfbk(1,1))) then
      odbdata(jj,istid)=rindef
    endif
  
  enddo data_loop

  call odbscatamb(odbdata,nfbkdim,ncols,inbdata,rindef)

  call odbscaling(odbdata,nfbkdim,ncols,indata,rindef)
  
  ! load mfbk and rfbk

  rfbk(1:indata,1:nbfbk_real)=odbdata(1:indata,1:nbfbk_real)
  mfbk(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int)= &
   & int(odbdata(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int))

  ! update counters

  ictchunk=ictchunk+1    ! number of decoded chunks
  ictrep=ictrep+0    ! number of decoded reports (unknown with ODB)
  ictdata=ictdata+inbdata ! total number of decoded data
  nbdata=inbdata
  
  call updhard
  call updsoft

  if (ibody_chunk > 0) goto 100

 999  continue

  ! close view (just in case; if already "closed", the call would just be a dummy-one)
  rc = ODB_cancel(ihandle, clodbview, poolno=jpool)

!  rc = ODB_swapout(ihandle,'*', save=.FALSE., poolno=jpool)
  rc = ODB_release(ihandle, poolno=jpool)
  
enddo pool_loop

! EOF condition: close ODB neatly.

!!--call getmemstat(6,'Before ODB_close()')
print *,'odbread: call ODB_close'
rc = ODB_close(ihandle)

end subroutine odbread
