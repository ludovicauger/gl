subroutine odbread

!     Read data from an ODB
!     return useful values for processing.
!     Static version without context as suggested by Sami

!     Method: use ad hoc query obstat.sql to approximate zfbk layout:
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
! idsta is status@body , shifted
! irsta is status@hdr
! irevt is event1@hdr
! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)
! idflg is rdbflag@body , shifted
! idevt is event1@body , shifted
! idspe is anflg@body
! ibcor is biascorr@body
! idate is date@hdr
! istid is statid@hdr (only usable if zfbk is 64-bit)
! zstid is converted from statid@hdr (which is genuine 64-bit data)

!     Made in collaboration between CNRM and ECMWF 2002.

!     Global variables
use odb_module
use globvar
use bufrcodes
use obsdata
use stathard

implicit none

!     Local variables
integer info(32)
integer jrep,jdat,isatid,ista,iend
integer rc,idim,ipool,nrows,ncols,jj,jlayer,ihandle
save ihandle
real zinfo
integer indata,inrep
character(len=8) :: cstatid
real :: rpi=3.1415926536
real zrtyp,zrlat,zrlon,zrtim,zinst,zdate,zrsta,zrevt,zsens
real zsec,zmin,zhms,zretr,zoch,zin,zin_type
real zbuf,zu1,zv1,zu2,zv2,zcloud
integer iskip,icodetype,iinstrbufr,ictypebufr,isatidbufr
integer iinstrodb,jpool
logical llodbtobufr
real(kind=8) :: zbu8

! Method: we fit as many whole reports as we can into zfbk,
!         enlarging it if necessary to fit at least one report.

! Open ODB. This will determine the number of pools
 

ihandle = ODB_open(odbfiletype, 'READONLY', ntotchunk)
print*,'iniodb: number of pools=',ntotchunk
rc=ODB_addview(ihandle, 'obstat')

pool_loop: do jpool=1,ntotchunk

  ! Get ODB view.
  
  print *,'odbread: call ODB_select, pool no.=',jpool
  rc = ODB_select(ihandle,'obstat', indata, ncols, nra=idim, poolno=jpool)
  print *,'odbread: total number of data for this chunk=',indata,ncols,idim
  
  ! Prepare zfbk array, enlarging as required.
  if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:ncols))
  if (.not.allocated(zfbk)) allocate (zfbk(nfbkdim,nbfbk))
  if (.not.allocated(zstid)) allocate (zstid(nfbkdim))
  zfbk(:,:)=rindef
  zstid(:)=' '  ! security
  if (indata>nfbkdim) then
    nfbkdim=indata*1.2
    print*,'odbread: enlarging zfbk/zstid/odbdata to ',nfbkdim
    deallocate(zfbk)
    deallocate(zstid)
    deallocate(odbdata)
    allocate(zfbk(nfbkdim,nbfbk))
    allocate(zstid(nfbkdim))
    allocate(odbdata(nfbkdim,0:ncols))
    zfbk(:,:)=rindef
    zstid(:)=' ' ! security
  endif
  
  ! load odbdata
  rc = ODB_get(ihandle,'obstat', odbdata, indata, poolno=jpool)
  
  ! load zfbk
  zfbk(1:indata,1:ncols)=odbdata(1:indata,1:ncols)
  
  
  ! Conversion from ODB to obstat format & units
  
  ! bitmaps require some shifting around to reproduce BUFR practice
  
  zfbk(1:indata,idsta) = real(ishft(int(zfbk(1:indata,idsta)),1))   ! status@body
  zfbk(1:indata,idflg) = real(ishft(int(zfbk(1:indata,idsta)),1))   ! rdbflag@body
  zfbk(1:indata,idevt) = real(ishft(int(zfbk(1:indata,idsta)),1))   ! event1@body
  
  ! convert lat/lon to degrees
  
  zfbk(1:indata,irlat) = zfbk(1:indata,irlat)*180./rpi
  zfbk(1:indata,irlon) = zfbk(1:indata,irlon)*180./rpi
  
  iskip=1
  
  do jj=1,indata
  
    ! crack 'observation characteristics' word obschar@hdr :
    !                              !codetype bit9// OBS. CODE TYPE
    !                              !instype bit10// INS. TYPE
    !                              !retrtype bit6// RETRIEVAL TYPE
    !                              !geoarea bit6 // GEOGRAPHICAL AREA
    zrtyp=real(ibits(int(odbdata(jj,irtyp)),0,9))   !obstype
    zin  =real(ibits(int(odbdata(jj,irtyp)),10,10)) !instrument type, table 658
    zretr=real(ibits(int(odbdata(jj,irtyp)),20,5))  !retrieval type, table 659
    zin_type=real(ibits(int(odbdata(jj,irtyp)),25,5))  !retrieval type, table 659
    zfbk(jj,irtyp)=zrtyp
  
    ! convert time into decimal hours
    zhms=zfbk(jj,irtim)
    zsec=mod(zhms,100.)
    zmin=(mod(zhms,10000.)-zsec)/100.
    zfbk(jj,irtim)=float(int(zhms/10000.))+zmin/60.+zsec/3600.
  
    ! station ID string
    zstid(jj)=transfer(odbdata(jj,istid),zstid(jj)(1:8))  !string:statid@hdr
  
    ! convert satellite ID from string to integer
    isatid=-1        ! security, part I
    read(zstid(jj),fmt='(i8)',err=995) isatid
  995 continue
  
    !generate the composite intrument code
  
    icodetype=int(zrtyp)
    if (icodetype==212.or.icodetype==210..or.icodetype==52.or. &
     &  icodetype==122.or.icodetype==300.or.icodetype==301.or. &
     &  icodetype==215.or.icodetype==200.or. &
     &  icodetype==88 .or. icodetype==89 .or. icodetype==90  ) then
      if (isatid<0) then
        call abor1('error: non-numeric satellite ID')
      endif
    endif
  
    zinst=99999.  ! means 'no instrument'
    zsens=zfbk(jj,irins)   ! sensor@hdr
  
    if (icodetype==212) then  ! for TOVS/RTOVS
      zcloud=0.
      zinst=100.*real(isatid)+zcloud
    elseif (icodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
                                   !                and sensor (0=hirs 3=amsu-a)
  
      if (isatid==52 .or. isatid==54) then
        zinst=real(isatid)
      else
        zinst=100.*real(isatid)+zsens
      endif
    elseif (icodetype==122.or.icodetype==300.or.icodetype==301.or. &
            icodetype==215.or.icodetype==200) then
      zinst=real(isatid)    ! for scat, ssm/i and satem.
    elseif (icodetype==88 .or. icodetype==89 .or. icodetype==90) then    ! SATOB: sat ID and method (1=IR 2=vis 3=VW)
      if (lodbstat) then
        zinst=real(isatid*100)+zsens
      else
        !!iinstrodb=nint(zfbk(jj,irins))
        llodbtobufr=.true.
        iinstrodb=nint(zin_type)
        call satob_odb_bufr(llodbtobufr,isatid,iinstrodb,icodetype, &
        & isatidbufr,iinstrbufr,ictypebufr)
  
        zinst=real(isatidbufr*10+iinstrbufr)
      endif
    else
      zinst=99999.  ! Default value means 'no instrument'.
    endif
  
    zfbk(jj,irins)=zinst
  
    ! Compute the current datum index (used for SATEM indexing) based on lat/lon
  
    jlayer=jlayer+1
    if(jj>1)then
      if ( (zfbk(jj,irlat)/=zfbk(jj-1,irlat)).or. &
           (zfbk(jj,irlat)/=zfbk(jj-1,irlat)) )      jlayer=1
    endif
  
    ! Doctor vertical coordinate for some obstypes
    select case(int(zrtyp))
      case(211)    ! RTOVS/AMSU indexed from 28 to 42
        if(isatid==206)  zfbk(jj,idpre) = zfbk(jj,idpre) - 27.
        ! SATEMs are indexed by layer
        if(zfbk(jj,idtyp)==57.) zfbk(jj,idpre) = real(jlayer)
      case(86)    ! SATEMs are indexed by layer
        zfbk(jj,idpre) = real(jlayer)
    end select
  
    ! Another dirty trick required! 
    ! TEMP/PILOT lowest level winds may be treated as 10 metre wind in ODB
    ! The variable type is reset to from U10m, V10m to U and V
      
    if (any(icodetype==(/32,33,35,36,37,39,40,135/))) then
      if(zfbk(jj,idtyp)==41.) zfbk(jj,idtyp) = 3.
      if(zfbk(jj,idtyp)==42.) zfbk(jj,idtyp) = 4.
    endif
  
  enddo
  
  call odbscatamb(zfbk,nfbkdim,nbfbk,indata,rindef)

  call odbscaling(zfbk,nfbkdim,nbfbk,rindef)
  
  ! update counters
  
  ! close view
  rc = ODB_cancel(ihandle,'obstat', poolno=jpool)
  !!!rc = ODB_swapout(ihandle,'*', save=.FALSE., poolno=jpool)
  rc = ODB_swapout(ihandle,'@hdr', save=.FALSE., poolno=jpool)
  rc = ODB_swapout(ihandle,'@body', save=.FALSE., poolno=jpool)
  rc = ODB_swapout(ihandle,'@errstat', save=.FALSE., poolno=jpool)
  rc = ODB_swapout(ihandle,'@update', save=.FALSE., poolno=jpool)
  !!!rc = ODB_swapout(ihandle,'@update_1', save=.FALSE., poolno=jpool)
  !!!rc = ODB_swapout(ihandle,'@update_2', save=.FALSE., poolno=jpool)
  
  ictchunk=ictchunk+1    ! number of decoded chunks
  ictrep=ictrep+0    ! number of decoded reports (unknown with ODB)
  ictdata=ictdata+indata ! total number of decoded data
  nbdata=indata
  
  
  call updhard
  call updsoft

enddo pool_loop

! EOF condition: close ODB neatly.

print *,'odbread: call ODB_close'
rc = ODB_close(ihandle)

end subroutine odbread
