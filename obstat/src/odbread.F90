subroutine odbread(kmaxread)

!     Read data from an ODB
!     return useful values for processing.
!     Static version without context as suggested by Sami

!     Method: use ad hoc query obstat.sql to approximate mfbk/rfbk layout:
! real part:
! irtyp is the obstype extracted below from obschar@hdr
! idtyp is varno@body
! irins is generated below using obschar@hdr and sensor@hdr
! irlat is lat@hdr , converted to degrees
! irlon is lon@hdr , converted to degrees
! idpre is press@body, with some doctoring
! irtim is time@hdr, converted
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
! idate is date@hdr
! istid is statid@hdr (only usable if rfbk is 64-bit)
! integer flag  part:
! idsta is status@body , shifted
! irsta is status@hdr  , shifted
! irevt is event1@hdr  , shifted
! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)
! idflg is anflag@body , shifted
! idevt is event1@body , shifted
! chstid is converted from statid@hdr (which is genuine 64-bit data)

!     Made in collaboration between CNRM and ECMWF 2002.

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
integer rc,idim,ipool,nrows,ncols,jj,jlayer,ihandle
save ihandle
integer indata,inrep,iobscodetype
integer i_twindow, i_refdate, i_reftime, i_refdt(2), i_sign, i_len
logical LL_use_twindow
character(len=10) CL_basedate ! in format YYYYMMDDHH
character(len=8) :: cstatid
real :: rpi=3.1415926536
real zrlat,zrlon,zrtim,zdate,zrsta,zrevt
real zsec,zmin,zhms,zretr,zoch,zin,zin_type
real zbuf,zu1,zv1,zu2,zv2,zcloud
integer iskip,iinstrbufr,ictypebufr,isatidbufr
integer iinstrodb,jpool,iobscount,inbdata,isens,iinst
logical llodbtobufr
real(kind=8), allocatable :: odbdata(:,:)
integer(kind=4), allocatable :: idtfix(:,:)
integer :: fast_physproc, xfast
fast_physproc(xfast) = mod(xfast-1,nproc)+1

! Method: we fit as many whole reports as we can into rfbk,
!         enlarging it if necessary to fit at least one report.

! Open ODB. This will determine the number of pools
 
iobscount=0

ihandle = ODB_open(odbfiletype, 'READONLY', ntotchunk)
print*,'odbread: number of pools=',ntotchunk
rc=ODB_addview(ihandle, 'obstat')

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
  rc = ODB_setval(ihandle, '$refdate', i_refdate, viewname='obstat') ! in yyyymmdd
  rc = ODB_setval(ihandle, '$reftime', i_reftime, viewname='obstat') ! in hhmmss
  rc = ODB_setval(ihandle, '$refdt_l', i_refdt(1), viewname='obstat') ! in +/-hhmmss
  rc = ODB_setval(ihandle, '$refdt_r', i_refdt(2), viewname='obstat') ! in +/-hhmmss
  rc = ODB_setval(ihandle, '$use_twindow', 1, viewname='obstat')
  LL_use_twindow = .TRUE.
  print '(1x,a,i8.8,1x,i6.6," ",i7.6,a,i8.8,1x,i6.6,"+",i7.6,a)',       &
    'Using time window from [',i_refdate, i_reftime, i_refdt(1),' to ', &
                               i_refdate, i_reftime, i_refdt(2),']'

!-- Since some (notably ATOVS) data may have TIME-seconds still at 60 sec,
!   lets fix them
!   Method used: 
!   - call fix_date_and_time.sql to retrieve erroneous DATE & TIME
!   - substract -1 from TIME and pass back to database (memory only; db=READONLY)

  rc=ODB_addview(ihandle, 'fix_date_and_time')

else ! disable use of time window altogether
  LL_use_twindow = .FALSE.
  rc = ODB_setval(ihandle, '$use_twindow', 0, viewname='obstat')
  print *,'Use of time window disabled'
endif

pool_loop: do jpool=1,ntotchunk

  if (iobscount>kmaxread) exit pool_loop

  if (fast_physproc(jpool) /= myproc) cycle pool_loop

  ! Get ODB view.
  
  !print *,'odbread: call ODB_select, pool no.=',jpool

  if (LL_use_twindow) then
    rc = ODB_select(ihandle,'fix_date_and_time', nrows, ncols, nra=idim, poolno=jpool)
    if (nrows > 0 .and. ncols == 2) then
      allocate(idtfix(idim,0:ncols))
      rc = ODB_get(ihandle,'fix_date_and_time', idtfix, nrows, ncols, poolno=jpool)
      do jj=1,nrows
        if (idtfix(jj,2) >= 60) idtfix(jj,2) = 59 ! A quick fix: force seconds to be 59
      enddo
      !-- the following does *NOT* go to disk, but memory, since dbase is READONLY
      rc = ODB_put(ihandle,'fix_date_and_time', idtfix, nrows, ncols, poolno=jpool)
      rc = ODB_cancel(ihandle,'fix_date_and_time', poolno=jpool)
      deallocate(idtfix)
    endif
  endif ! if (LL_use_twindow)

  rc = ODB_select(ihandle,'obstat', indata, ncols, nra=idim, poolno=jpool)
  print *,'odbread: total number of data/columns for chunk no. ',jpool,&
    '  ',indata,ncols,idim
  
  ! Prepare mfbk/rfbk arrays, enlarging as required.
  if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:ncols))
  if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
  if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
  if (.not.allocated(chstid)) allocate (chstid(nfbkdim))
  if (indata>nfbkdim) then
    nfbkdim=indata*1.2
    print*,'odbread: enlarging mfbk/rfbk/chstid/odbdata to ',nfbkdim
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
  
  ! load odbdata
  rc = ODB_get(ihandle,'obstat', odbdata, indata, poolno=jpool)
  
  ! Conversion from ODB to obstat format & units
  
  ! bitmaps require some shifting around to reproduce BUFR practice
  
  odbdata(1:indata,idsta) = ishft(int(odbdata(1:indata,idsta)),1)   ! status@body
  odbdata(1:indata,irsta) = ishft(int(odbdata(1:indata,irsta)),1)   ! status@hdr
  odbdata(1:indata,irevt) = ishft(int(odbdata(1:indata,irevt)),-1)  ! status@hdr  divide by 4 !!
  !!!odbdata(1:indata,idflg) = ishft(int(odbdata(1:indata,idflg)),1)   ! rdbflag@body
  odbdata(1:indata,idflg) = int(odbdata(1:indata,ivirt))            ! anflag@body
  odbdata(1:indata,idevt) = ishft(int(odbdata(1:indata,idevt)),1)   ! event1@body

  
  ! convert lat/lon to degrees
  
  odbdata(1:indata,irlat) = odbdata(1:indata,irlat)*180./rpi
  odbdata(1:indata,irlon) = odbdata(1:indata,irlon)*180./rpi

  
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
    !                              !geoarea bit6 // GEOGRAPHICAL AREA
    iobscodetype=ibits(int(odbdata(jj,irtyp)),0,10)   !obstype
    zin  =real(ibits(int(odbdata(jj,irtyp)),10,10)) !instrument type, table 658
    zretr=real(ibits(int(odbdata(jj,irtyp)),20,5))  !retrieval type, table 659
    zin_type=real(ibits(int(odbdata(jj,irtyp)),25,5))  !retrieval type, table 659
    odbdata(jj,irtyp)=real(iobscodetype)
  
    ! convert time into decimal hours
    zhms=odbdata(jj,irtim)
    zsec=mod(zhms,100.)
    zmin=(mod(zhms,10000.)-zsec)/100.
    odbdata(jj,irtim)=float(int(zhms/10000.))+zmin/60.+zsec/3600.
  
    ! station ID string
    chstid(jj)=transfer(odbdata(jj,istid),chstid(jj)(1:8))  !string:statid@hdr
  
    ! convert satellite ID from string to integer
    isatid=-1        ! security, part I
    read(chstid(jj),fmt='(i8)',err=995) isatid
  995 continue
  
    !generate the composite intrument code
  
    if (iobscodetype==212.or.iobscodetype==210..or.iobscodetype==52.or. &
     &  iobscodetype==122.or.iobscodetype==300.or.iobscodetype==301.or. &
     &  iobscodetype==215.or.iobscodetype==200.or. &
     &  iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90  ) then
      if (isatid<0) then
        call abor1('error: non-numeric satellite ID')
      endif
    endif
  
    iinst=99999  ! means 'no instrument'
    isens=int(odbdata(jj,irins))   ! sensor@hdr
  
    if (iobscodetype==212) then  ! for TOVS/RTOVS
      zcloud=0.
      iinst=100*isatid
    elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
                                   !                and sensor (0=hirs 3=amsu-a)
  
      if (isatid==52 .or. isatid==54 .or. isatid==252 .or. isatid==254 .or. isatid==256) then
        iinst=isatid
      else
        iinst=100*isatid+isens
      endif
    elseif (iobscodetype==122.or.iobscodetype==300.or.iobscodetype==301.or. &
            iobscodetype==215.or.iobscodetype==200) then
      iinst=isatid    ! for scat, ssm/i and satem.
    elseif (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90) then    ! SATOB: sat ID and method (1=IR 2=vis 3=VW)
      if (lodbstat) then
        iinst=isatid*100+isens
      else
        llodbtobufr=.true.
        iinstrodb=nint(zin_type)
        call satob_odb_bufr(llodbtobufr,isatid,iinstrodb,iobscodetype, &
        & isatidbufr,iinstrbufr,ictypebufr)
  
        iinst=isatidbufr*10+iinstrbufr
      endif
    else
      iinst=99999  ! Default value means 'no instrument'.
    endif
  
    odbdata(jj,irins)=real(iinst)
  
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
        if(odbdata(jj,idtyp)==57) odbdata(jj,idpre) = real(jlayer)
      case(86)    ! SATEMs are indexed by layer
        odbdata(jj,idpre) = real(jlayer)
    end select
  
    ! Another dirty trick required! 
    ! TEMP/PILOT lowest level winds may be treated as 10 metre wind in ODB
    ! The variable type is reset to from U10m, V10m to U and V
      
    if (any(iobscodetype==(/32,33,35,36,37,39,40,135/))) then
      if(odbdata(jj,idtyp)==41) odbdata(jj,idtyp) = 3.
      if(odbdata(jj,idtyp)==42) odbdata(jj,idtyp) = 4.
    endif
  
  enddo data_loop

  call odbscatamb(odbdata,nfbkdim,ncols,inbdata,rindef)

  call odbscaling(odbdata,nfbkdim,ncols,rindef)
  
  ! load mfbk and rfbk

  rfbk(1:indata,1:nbfbk_real)=odbdata(1:indata,1:nbfbk_real)
  mfbk(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int)= &
     int(odbdata(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int))
  
  ! update counters
  
  ! close view
  rc = ODB_cancel(ihandle,'obstat', poolno=jpool)
!  rc = ODB_swapout(ihandle,'*', save=.FALSE., poolno=jpool)
  rc = ODB_release(ihandle, poolno=jpool)
  
  ictchunk=ictchunk+1    ! number of decoded chunks
  ictrep=ictrep+0    ! number of decoded reports (unknown with ODB)
  ictdata=ictdata+inbdata ! total number of decoded data
  nbdata=inbdata
  
  
  call updhard
  call updsoft

enddo pool_loop

! EOF condition: close ODB neatly.

print *,'odbread: call ODB_close'
rc = ODB_close(ihandle)

end subroutine odbread
 
