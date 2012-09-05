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
! ireo3qc is quality_retrieval@reo3  ! Only available in the reo3 sql
! ifov is fov@atovs             ! Only available in the tovs sql
! icldcover is cloudcover@atovs ! Only available in the tovs sql
! iqi1 is qi_1@satob            ! Only available in the satob sql
! iqi3 is qi_3@satob            ! Only available in the satob sql
! press_rl                      ! pclear only available in the geos sql
! isonde_type                   ! Only available in the default sql
! iansens is an_sens_obs 
! integer flag  part:
! irtyp is codetype@hdr
! irins is generated below using codetype@hdr and sensor@hdr
! irtim is time@hdr
! idate is date@hdr
! idatastream is datastream@sat   ! Only available in the tovs/AMV sql
! idsta is status@body , shifted
! irsta is status@hdr  , shifted
! irevt is event1@hdr  , shifted
! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)
! idflg is anflag@body , shifted
! idevt is event1@body , shifted

! chstid is converted from statid@hdr (which is genuine 64-bit data)

!     Made in collaboration between CNRM and ECMWF 2002.
! R. El Khatib 17-Apr-2012 Change funcs into obstat_funcs to avoid confusion with odb funcs

!     Global variables
use msgpass
use globvar
use bufrcodes
use obsdata
use stathard
use statsoft
use obstat_funcs

implicit none

integer, intent(in)  :: kmaxread

!     Local variables
integer jrep,jdat,isatid,ista,iend
integer i, ii
integer rc,idim,ipool,nrows,ncols,jj,jlayer,ihandle,ifbkpart,nc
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
character(len=64), allocatable :: colname(:)
integer(kind=4), allocatable :: idtfix(:,:)
integer(kind=4), allocatable :: iinst_tempo(:)
integer :: fast_physproc, xfast, isqltype, isonde_type, isatinstsql
integer isondesql,iradcurvsql,iretrtypesql,iscanlinesql,icloudcoversql
logical llsonde_type,llradcurv,llretrtype,llscanline,llcloudcover,lsatinst
integer ireo3prodtypesql
logical llreo3prodtype
fast_physproc(xfast) = mod(xfast-1,nproc)+1
integer jk,irows,icols,itovsident,itovssensor,js,istatdeftyp,ji,jsat
integer jjj, imaxcodetype, imincodetype

integer imon1,imon2,iyear1,iyear2,imindiff,iret,itime
integer imin1,imin2,ihour1,ihour2,iday1,iday2

! Method: we fit as many whole reports as we can into rfbk,
!         enlarging it if necessary to fit at least one report.

! Open ODB. This will determine the number of pools
 
iobscount=0

ioccult=0

iyear2 =idatecycle/1000000
imon2  =mod(idatecycle/10000,100)
iday2  =mod(idatecycle/100,100)
ihour2 =mod(idatecycle,100)
imin2  =0

clodbview='obstat_'//trim(ctovsornot)
if (trim(ctovsornot)=='not_tovs') then
  clodbview='obstat'
  isqltype=0
elseif (trim(ctovsornot)=='tovs') then
  isqltype=1
elseif (trim(ctovsornot)=='resat' .or. trim(ctovsornot)=='reo3') then
  isqltype=2
elseif (trim(ctovsornot)=='gpsro') then
  isqltype=3
elseif (trim(ctovsornot)=='satob') then
  isqltype=4
elseif (trim(ctovsornot)=='geos') then
  isqltype=5
elseif (trim(ctovsornot)=='tovs_skin') then
  isqltype=6
elseif (trim(ctovsornot)=='radwd') then
  isqltype=7
elseif (trim(ctovsornot)=='radrefl') then
  isqltype=8
elseif (trim(ctovsornot)=='radhure') then
  isqltype=9
elseif (trim(ctovsornot)=='conv') then
  isqltype=10
elseif (lera40) then
  clodbview='obstat_era40'
  isqltype=99
else
  isqltype=0
endif
if (lslimsql) then
  clodbview=trim(clodbview)//'_slim'
endif

ihandle = ODB_open(odbfiletype, 'READONLY', ntotchunk)
print*,'odbread: sql used=',clodbview, '   number of pools=',ntotchunk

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

nc= ODB_getnames(ihandle,clodbview,'name')
allocate(colname(nc))
colname(:)=' '
nc = ODB_getnames(ihandle,clodbview,'name',colname)

write(6,*) ' '
write(6,*) ' odb sql request for this run:'
llsonde_type=.false.
llradcurv=.false.
llretrtype=.false.
llscanline=.false.
llcloudcover=.false.
llreo3prodtype=.false.
lsatinst=.false.
do jj=1,nc

  select case(trim(colname(jj)))
    case('sonde_type@hdr','sonde_type@conv')
      llsonde_type=.true.
      isondesql=jj
    case('radcurv@hdr','radcurv@gnssro')
      llradcurv=.true.
      iradcurvsql=jj
    case('retrtype@hdr','retrtype@gnssro')
      llretrtype=.true.
      iretrtypesql=jj
    case('scanline@radiance','scanline@atovs')
      llscanline=.true.
      iscanlinesql=jj
    case('cldcover@radiance','cldcover@atovs')
      llcloudcover=.true.
      icloudcoversql=jj
    case('product_type@reo3','product_type@resat')
      llreo3prodtype=.true.
      ireo3prodtypesql=jj
    case('satinst@hdr','satellite_instrument@hdr')
      lsatinst=.true.
      isatinstsql=jj
  end select
enddo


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

 100  continue
  if (ibody_chunk > 0) then
    ibody_min = ibody_max + 1
    if (ibody_min > ibody_limit) goto 999
    ibody_max = min(ibody_max + ibody_chunk, ibody_limit)
    rc = ODB_setval(ihandle, '$body_min', ibody_min, viewname=clodbview)
    rc = ODB_setval(ihandle, '$body_max', ibody_max, viewname=clodbview)
  endif

  rc = ODB_select(ihandle,clodbview, indata, ncols, nra=idim, poolno=jpool)
  write(6,'(A,I4,I10,I3)') 'odbread: number of data/columns for chunk no.',jpool,&
    indata,ncols
  if (indata == 0 .and. ibody_chunk == -1) goto 999

  ! Prepare mfbk/rfbk arrays, enlarging as required.
  if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:ncols))
  if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
  if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
  if (.not.allocated(chstid)) allocate (chstid(nfbkdim))
  if (.not.allocated(iinst_tempo)) allocate (iinst_tempo(nfbkdim))
  if (indata>nfbkdim) then
    nfbkdim=indata*1.2
    if (jpool>1) print*,'odbread: enlarging mfbk/rfbk/chstid/odbdata to ',nfbkdim
    deallocate(rfbk)
    deallocate(mfbk)
    deallocate(chstid)
    deallocate(odbdata)
    deallocate(iinst_tempo)
    allocate(rfbk(nfbkdim,nbfbk_real))
    allocate(mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
    allocate(chstid(nfbkdim))
    allocate(odbdata(nfbkdim,0:ncols))
    allocate(iinst_tempo(nfbkdim))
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
  
  if (idsta/=nindef) odbdata(1:indata,idsta) = ishft(int(odbdata(1:indata,idsta)),1)   ! status@body
  if (irsta/=nindef) odbdata(1:indata,irsta) = ishft(int(odbdata(1:indata,irsta)),1)   ! status@hdr
  if (irevt/=nindef) odbdata(1:indata,irevt) = ishft(int(odbdata(1:indata,irevt)),-1)  ! status@hdr  divide by 4 !!
  if (idflg/=nindef) odbdata(1:indata,idflg) = int(odbdata(1:indata,idflg))            ! anflag@body
  if (idevt/=nindef) odbdata(1:indata,idevt) = ishft(int(odbdata(1:indata,idevt)),1)   ! event1@body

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
    if ( irtyp /= nindef ) then
     iobscodetype=odbdata(jj,irtyp)  !obstype
    elseif ( ireporttype /= nindef ) then ! derive obs type from the report type definition list
     loopreport: do ii=1, size(iireporttype)
      if ( odbdata(jj,ireporttype) == iireporttype(ii) ) then
        iobscodetype=reporttype_codetype(ii)
        exit loopreport
      endif 
     enddo loopreport 
    endif
    if (lera40) then
      ! Convert from old codetype numbering convention used for ERA40 to new style naming
      if (iobscodetype==54) iobscodetype=210
    endif


!   Auxiliary sql values only used in odbread.F90 are at the end of the request
!   instrument type,  retrieval type, area type and scanline
!   are new words in ODB and will be used here, and only here, as such
    ifbkpart=nbfbk_real+nbfbk_int
    ! Only for tovs and CCMA. It is optional: scanline@atovs
    zscanline = 0.
    if (isqltype==1 .or. isqltype==6) then
      if (llscanline) zscanline= odbdata(jj,iscanlinesql)
      if (llcloudcover .and. odbdata(jj,icloudcoversql)> 99.99)  &
        & odbdata(jj,icloudcoversql)=rindef
    endif
    ! Only for reo3
    if (llreo3prodtype .and. iobscodetype == 206) then
      iprod_type =nint(odbdata(jj,ireo3prodtypesql))
    else
      iprod_type = 0
    endif
    ! Sonde type only available for conv and still optional
    if ((isqltype==0 .or. isqltype==10) .and. llsonde_type) then
      isonde_type =nint(odbdata(jj,isondesql))
    else
      isonde_type = 0
    endif
    ! Modify pressure coordinate for gpsro
    if (isqltype==3 .or. iobscodetype==250) then
      ! Subtract radius of earth from radio occultation observations
      ! The unit is converted to unit [km]
      if (llradcurv .and. iobscodetype==250 ) then
        zradcurv=odbdata(jj,iradcurvsql)
      else
        zradcurv=rindef
      endif
      if (abs(zradcurv) <= 0.99*abs(rindef) .and.  &
       &  abs(odbdata(jj,idpre)) <= 0.99*abs(rindef)) then
        odbdata(jj,idpre)=nint((odbdata(jj,idpre)-zradcurv)/gpsvertbin)
      else
        odbdata(jj,idpre)=rindef
      endif

      if (llretrtype) then
        ! Determine if it is a rising or setting occultation
        iretrtype=odbdata(jj,iretrtypesql)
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
      else
        ioccult=0
      endif
    endif

    if (iobscodetype.eq.0) iobscodetype=1  !!!GPS related temporary modification!!!
    if ( irtyp /= nindef) odbdata(jj,irtyp)=iobscodetype
  
  
    ! station ID string
    if (istid /= nindef) then
      chstid(jj)=transfer(odbdata(jj,istid),chstid(jj)(1:8))  !string:statid@hdr
    ! convert satellite ID from string to integer
      isatid=-1        ! security, part I
      read(chstid(jj),fmt='(i8)',err=995) isatid
  995 continue
    elseif (ireporttype /= nindef) then 
      isatid=-1
    else
      call abor1('error: The Satellite ID is not defined')
    endif

    ! Build the instrument code to match the format used in the statistics definition 
    ! If the report type is available in the ODB, the instrument code will be based on it
    ! In case the report type is not available, the instrument code is generated using
    ! the satellite ID, sensor and computation method/gpsro orientation and ozone product type
    if ( ireporttype /= nindef) then
      iinst=0
      !if (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90 .and. icomp_method/=nindef) then
      if (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90 .and. irins_item/=nindef) then
        iinst=odbdata(jj,irins)
      elseif (iobscodetype==250) then
        iinst=ioccult
      elseif (iobscodetype==206) then
        iinst=iprod_type
      endif 
      if ( int(odbdata(jj,ireporttype)) == -1*nindef ) then
         ! there are occasions when a data doesn't contain a valid reportype 
         ! This occurs when the data is new and not yet defined in the report types data base (should not occur normally)
         if (iverb>1) print*, 'The reportype is not set for some data in the ODB. These data will be ignored!'
         iinst=-1
      else
         iinst=odbdata(jj,ireporttype)*10000+iinst
      endif
    else
    !generate the composite intrument code (if report type not defined)
  
      if (iobscodetype==212.or.iobscodetype==210..or.iobscodetype==52.or. &
       &  iobscodetype==122.or.iobscodetype==300.or.iobscodetype==301.or. &
       &  iobscodetype==139.or.iobscodetype==215.or.iobscodetype==200.or. &
       &  iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90.or.&
       &  iobscodetype==302 ) then
        if (isatid<0) then
          isatid=0
          !! call abor1('error: non-numeric satellite ID')
        endif
      endif
  
      iinst=99999  ! means 'no instrument'
      isens=int(odbdata(jj,irins))   ! sensor@hdr  (or satinst@hdr for gpsro)
!      if (abs(isens) == nindef) isens=0
      if (abs(isens) == nindef) isens=99999

      iinst_tempo(jj)=int(odbdata(jj,irins))

  
      jlayer=0

      if (iobscodetype==212) then  ! for TOVS/RTOVS
        zcloud=0.
        iinst=100*isatid
      elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
        if ( any(isatid==(/50,51,52,54,55,56,171,172,252,253,254,255,256,257,258,259/)) ) then
          iinst=isatid
        else
          iinst=100*isatid+isens
            if (.not.ldatastream) then
              if (zscanline.ge.8000. .and. zscanline.lt.0.99*abs(rindef)) then
                iinst=iinst+100000   ! Graeme: EARS data is detected by scanline>8000
            endif
          endif
        endif
      elseif (iobscodetype==215) then   ! All sky microwave imagers
        iinst=1000*isatid+isens
      elseif ( any(iobscodetype==(/122,139,300,301,200,302/)) ) then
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
!        iinst= 99 * 1000 + isens  ! for DWL
        iinst= 99 * 1000 + isonde_type  ! for DWL
      elseif (iobscodetype==250) then
        if (lsatinst) isens=nint(odbdata(jj,isatinstsql))
        iinst= isatid * 10000 + isens*10 + ioccult ! for gpsro
      elseif ( any(iobscodetype==(/35,36,37/)) ) then    ! for TEMP store sondetype
        iinst=isonde_type
        if (abs(iinst) == nindef) iinst=99999
        if (abs(iinst) == 0) iinst=99999
      elseif (iobscodetype==2) then
        iinst=isens
      elseif (iobscodetype==400) then
        iinst=1000*isatid+isens
      elseif (iobscodetype==214) then
        iinst=1000*isatid+isens
      else
        iinst=99999  ! Default value means 'no instrument'.
      endif
    endif

    odbdata(jj,irins)=iinst

    if ( iobscodetype==211 .or. iobscodetype==86) then 
      ! Compute the current datum index (used for SATEM indexing) based on lat/lon
  
      jlayer=jlayer+1
      if(jj>1)then
        if ( (odbdata(jj,irlat)/=odbdata(jj-1,irlat)).or. &
             (odbdata(jj,irlon)/=odbdata(jj-1,irlon)) )      jlayer=1
      endif
  
      ! Doctor vertical coordinate for some obstypes
      select case(iobscodetype)
        case(211)    ! RTOVS/AMSU indexed from 28 to 42
          if(isatid==206)  odbdata(jj,idpre) = odbdata(jj,idpre) - 27.
          ! SATEMs are indexed by layer
          if(odbdata(jj,idtyp)==57) odbdata(jj,idpre) = jlayer  !! Is this in the right place??
        case(86)    ! SATEMs are indexed by layer
          odbdata(jj,idpre) = jlayer
      end select

    endif
  
    ! Another dirty trick required! 
    ! TEMP/PILOT lowest level winds may be treated as 10 metre wind in ODB
    ! The variable type is reset to from U10m, V10m to U and V
      
    if (any(iobscodetype==(/32,33,35,36,37,39,40,135/))) then
      if(odbdata(jj,idtyp)==41) odbdata(jj,idtyp) = 3.
      if(odbdata(jj,idtyp)==42) odbdata(jj,idtyp) = 4.
    endif

    ! To avoid problems with station ids that does not fit in 32 bit words
    ! Obstat only uses station ids in odbread and for print out diagnostics

    if (istid /= nindef) then
      odbdata(jj,istid)=0.
      if (odbdata(jj,istid).gt.huge(rfbk(1,1))) then
        odbdata(jj,istid)=rindef
      endif
     endif

    do js=1, insdef
      if (sta(js)%orbitstat == 'y' .and. sta(js)%instrum(1)==iinst) then
        if ( sta(js)%lstime == -99 ) then
          if (allocated(iorbitsatid)) then
            looporbit:do ii=1, norbits
               if (iorbitsatid(ii) == sta(js)%satellite) then
                 sta(js)%lstime=iorbittime(ii)
                 sta(js)%orbitmode=iorbitmode(ii)
                 exit looporbit
               endif
            enddo looporbit
          endif
          if (sta(js)%lstime == -99) then
            if (abs(odbdata(jj,irlat)) .lt. 60. .and. sta(js)%lstime==99) then
             call utc_to_solartime(int(odbdata(jj,idate)),int(odbdata(jj,irtim)),real(odbdata(jj,irlon)),sta(js)%lstime)
            endif
          endif
        endif
      endif
    enddo

  enddo data_loop


  call odbscatamb(odbdata,nfbkdim,ncols,inbdata,rindef)

  if (lscaling) then
    call odbscaling(odbdata,nfbkdim,ncols,indata,rindef)
  endif

  ! load mfbk and rfbk

  if (lnanqcheck) then
    loopdata:do jj=1, indata
      do ii=1, nbfbk_real
        if (odbdata(jj,ii) .lt. rindef .or. odbdata(jj,ii).gt.-1*rindef) cycle loopdata
      enddo
      rfbk(jj,1:nbfbk_real)=odbdata(jj,1:nbfbk_real)
      mfbk(jj,nbfbk_real+1:nbfbk_real+nbfbk_int)= &
        & int(odbdata(jj,nbfbk_real+1:nbfbk_real+nbfbk_int))
    enddo loopdata
  else
    rfbk(1:indata,1:nbfbk_real)=odbdata(1:indata,1:nbfbk_real)
    mfbk(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int)= &
     & int(odbdata(1:indata,nbfbk_real+1:nbfbk_real+nbfbk_int))
  endif

  if ( lcoverage ) then
    do jj=1, indata

      isonde_type=0
      if (isqltype==0 .and. llsonde_type) then
        if (nint(odbdata(jj,isondesql)) /= -1*nindef) isonde_type=nint(odbdata(jj,isondesql))
      endif
      call outcoverage(jj,iinst_tempo(jj),chstid(jj),isonde_type)
    enddo
  endif

  ! update counters

  ictchunk=ictchunk+1    ! number of decoded chunks
  ictrep=ictrep+0    ! number of decoded reports (unknown with ODB)
  ictdata=ictdata+inbdata ! total number of decoded data
  nbdata=inbdata
  if (lprthard) call updhard
  if (lupdsoft) call updsoft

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

 
