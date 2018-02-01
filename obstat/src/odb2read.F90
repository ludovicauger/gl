subroutine odb2read(kmaxread)
#ifdef ODB_API_SUPPORT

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
!     -------------
!     M. DAHOUI          ECMWF        2011/03   Initial (from odbread.F90) to  handle ODB2 format
!                                               This routine is to be removed from the obstat package when
!                                               obstat is to be used in an environment where ODB2 is not installed
!     R. El Khatib     Meteo-France 17-Apr-2012 use cpp macro ODB_API_SUPPORT to protect ODB-2
!     R. El Khatib     Meteo-France 17-Apr-2012 Change funcs into obstat_funcs to avoid confusion with odb funcs

!     Global variables
use globvar
use bufrcodes
use obsdata
use stathard
use statsoft
use msgpass
use obstat_funcs
use odb_c_binding
use, intrinsic :: iso_c_binding

implicit none

integer, intent(in)  :: kmaxread

 integer, parameter :: max_varlen = 128

!     Local variables
integer jrep,jdat,isatid,ista,iend
integer i, ii, i2
integer rc,idim,ipool,nrows,ncols,jj,jlayer,ihandle,ifbkpart
save ihandle
integer indata,inrep,iobscodetype
integer i_twindow, i_refdate, i_reftime, i_refdt(2), i_sign, i_len
logical LL_use_twindow
character(len=10) CL_basedate ! in format YYYYMMDDHH
character(len=8) :: cstatid
character(len=18) :: clodbview
character(len=64) :: cdummy
real :: rpi=3.14159265358979
real zrlat,zrlon,zrtim,zdate,zrsta,zrevt
real zoch,zscanline,zradcurv
real zbuf,zu1,zv1,zu2,zv2,zcloud
integer iskip,iinstrbufr,ictypebufr,isatidbufr,iretrtype,ioccult
integer ibody_chunk, ibody_min, ibody_max, ibody_limit, idummy
integer iinstrodb,jpool,iobscount,inbdata,isens,iinst,iprod_type
logical llodbtobufr
real(kind=8), allocatable :: odbdata(:,:)
character(len=max_varlen), allocatable :: colname(:)
integer(kind=4), allocatable :: idtfix(:,:)
integer(kind=4), allocatable :: iinst_tempo(:)
integer :: fast_physproc, xfast, isqltype, isonde_type, isatinstsql
integer isondesql,iradcurvsql,iretrtypesql,iscanlinesql,icloudcoversql
logical llsonde_type,llradcurv,llretrtype,llscanline,llcloudcover,lsatinst
integer ireo3prodtypesql
logical llreo3prodtype
integer jk,irows,icols,itovsident,itovssensor,js,istatdeftyp,ji,jsat
logical, allocatable :: lcodetypefound(:)
logical :: lend=.false.
integer jjj, imaxcodetype, imincodetype

integer imon1,imon2,iyear1,iyear2,imindiff,iret,itime
integer imin1,imin2,ihour1,ihour2,iday1,iday2
integer isql, k, j, nb_rows, ierr

integer nbreportypes

integer found_reportypes(100)

integer(kind=C_INT) :: cerr, len_string
integer(kind=C_INT) :: odb2_type = -1
integer(kind=C_INT) :: new_dataset

real(kind=C_DOUBLE), dimension(:), allocatable, target :: data_next

character(kind=C_CHAR, len=max_varlen) :: odb2name
character(kind=C_CHAR, len=max_varlen) :: config = C_NULL_CHAR
character(kind=C_CHAR), dimension(:), pointer  :: odb2_colname
character(len=max_varlen) :: col

type(C_PTR) :: odb2, odb2_it
type(C_PTR) :: tab_ptr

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

if (trim(ctovsornot)=='not_tovs') then
  isqltype=0
elseif (trim(ctovsornot)=='tovs') then
  isqltype=1
elseif (trim(ctovsornot)=='resat' .or. trim(ctovsornot)=='resatak') then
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
elseif (trim(ctovsornot)=='surf') then
  isqltype=8
elseif (lera40) then
  isqltype=99
else
  isqltype=0
endif

! Get column names from the ODB
odb2name = trim(cfbFname)//C_NULL_CHAR
call odb_start()

odb2=odb_read_new(config,cerr)
if (cerr /= 0) then
   print*, "Error ", cerr, " on odb_read_new"
   STOP
end if

odb2_it=odb_read_iterator_new(odb2,odb2name, cerr)
if (cerr /= 0) then
   print*, "Error ", cerr, " on odb_read_iterator_new"
   STOP
end if

cerr=odb_read_get_no_of_columns(odb2_it,ncols)
if (cerr /= 0) then
   print*, "Error ", cerr, " on odb_read_get_no_of_columns"
   STOP
end if
allocate(colname(ncols))
colname(:)=' '

isql=0
do while (isql<ncols)
  cerr = odb_read_get_column_name(odb2_it, isql, tab_ptr, len_string)
  if (cerr /= 0) then
    print*, "Error ", cerr, " on odb_read_get_column_name"
    STOP
  end if
  call C_F_POINTER(CPTR=tab_ptr, FPTR=odb2_colname, shape=(/len_string/))
  k=0
  do j=1, size(odb2_colname)
    k = j+1
    col(j:j)  = odb2_colname(j)
  enddo
  if (k > 1) then
    colname(isql+1)=col(1:k-1)
  else
    colname(isql+1)=''
  endif
  isql=isql+1
enddo

llsonde_type=.false.
llradcurv=.false.
llretrtype=.false.
llscanline=.false.
llcloudcover=.false.
llreo3prodtype=.false.
lsatinst=.false.
do jj=1,odb2sqlnbcol

  select case(trim(odb2sqlcolnames(jj)))
    case('sonde_type@hdr','sonde_type@conv','sonde_type')
      llsonde_type=.true.
      isondesql=jj
    case('radcurv@gnssro','radcurv')
      llradcurv=.true.
      iradcurvsql=jj
    case('retrtype@hdr','retrtype')
      llretrtype=.true.
      iretrtypesql=jj
    case('scanline@atovs','scanline@radiance','scanline')
      llscanline=.true.
      iscanlinesql=jj
    case('cldcover@atovs','cldcover@radiance','cldcover')
      llcloudcover=.true.
      icloudcoversql=jj
    case('product_type@reo3','product_type@resat','product_type')
      llreo3prodtype=.true.
      ireo3prodtypesql=jj
    case('satinst@hdr','satellite_instrument@hdr','satinst','satellite_instrument')
      lsatinst=.true.
      isatinstsql=jj
  end select
enddo

allocate(data_next(0:ncols-1), stat=ierr)
if (ierr /= 0) then
   print*, "Error ", ierr, " cannot allocate data_next array"
   STOP 
end if

! Prepare mfbk/rfbk arrays, enlarging as required.
if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:odb2sqlnbcol))
if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
if (.not.allocated(chstid)) allocate (chstid(nfbkdim))
if (.not.allocated(iinst_tempo)) allocate (iinst_tempo(nfbkdim))

! The data will be subdevised in chunks (each chunck contains a maximum obs of nfbkdim
jpool=0
indata=1
loop_pool: do while (.not.lend)
 lend=(odb_read_get_next_row(odb2_it, ncols, data_next, new_dataset)/=0)
 if (indata <= nfbkdim+1 .and. .not.lend) then
  do k=1, odb2sqlnbcol
   odbdata(indata,k)=data_next(odb2sqlidxcol(k)-1)
  enddo
  indata = indata + 1
 endif
 if (indata >= nfbkdim+1 .or. lend) then
  jpool=jpool+1
  indata=indata-1
  if ((nproc==myproc .and. mod(jpool,nproc)/=0) .or. &
   & (nproc/=myproc .and. mod(jpool,nproc)/=myproc)) then
    indata=1
    cycle loop_pool
  endif
  write(6,'(A,I10,1x,I5)') 'odbread: number of data/columns for chunk no.',indata, jpool
  ! bitmaps require some shifting around to reproduce BUFR practice
  if (idsta/=nindef) odbdata(1:indata,idsta) = ishft(int(odbdata(1:indata,idsta)),1)   ! status@body
  if (irsta/=nindef) odbdata(1:indata,irsta) = ishft(int(odbdata(1:indata,irsta)),1)   ! status@hdr
  if (irevt/=nindef) odbdata(1:indata,irevt) = ishft(int(odbdata(1:indata,irevt)),-1)  ! status@hdr  divide by 4 !!
  if (idflg/=nindef) odbdata(1:indata,idflg) = int(odbdata(1:indata,idflg))            ! anflag@body
  if (idevt/=nindef) odbdata(1:indata,idevt) = ishft(int(odbdata(1:indata,idevt)),1)   ! event1@body

  nbreportypes=1
  found_reportypes(:)=-1
  active_statblocks(:)=-1

  ! convert lat/lon to degrees
  !odbdata(1:indata,irlat) = odbdata(1:indata,irlat)*180./rpi
  !odbdata(1:indata,irlon) = odbdata(1:indata,irlon)*180./rpi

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
    elseif ( ireporttype /= nindef ) then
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
      if (llcloudcover) then
        if (odbdata(jj,icloudcoversql)> 99.99)  &
        & odbdata(jj,icloudcoversql)=rindef
      endif
    endif
    ! Only for reo3
    if (llreo3prodtype .and. iobscodetype == 206) then
      iprod_type =nint(odbdata(jj,ireo3prodtypesql))
    else
      iprod_type = 0
    endif
    ! Sonde type only available for conv and still optional
    if (isqltype==0 .and. llsonde_type) then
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
        if (odbdata(jj,idpre)<0.0) odbdata(jj,idval)=rindef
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
    if (irtyp /= nindef) odbdata(jj,irtyp)=iobscodetype
  
  
    ! station ID string
    if (istid /= nindef) then
      if (trim(ctovsornot)=='conv' .or. trim(ctovsornot)=='surf') then
        chstid(jj)=transfer(odbdata(jj,istid),chstid(jj)(1:8))  !string:statid@hdr
        ! convert string to integer
        isatid=-1        ! security, part I
        read(chstid(jj),fmt='(i8)',err=995) isatid
      else
        isatid=-1        ! security, part I
        isatid=odbdata(jj,istid)
      endif
  995 continue
    elseif (ireporttype /= nindef) then 
      isatid=-1
    else
      call abor1('error: The Satellite ID is not defined')
    endif

  
    if ( ireporttype /= nindef ) then
      iinst=0
      if (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90 .and. icomp_method/=nindef) then
        iinst=odbdata(jj,icomp_method)
      elseif (iobscodetype==250) then
        iinst=ioccult
      elseif (iobscodetype==206) then
        iinst=iprod_type
      elseif ( any(iobscodetype==(/187/) .and. llretrtype) ) then  !To distinguish the different types of
        iinst=int(odbdata(jj,iretrtypesql)/1000000)                !Aeolus wind
      elseif (int(odbdata(jj,ireporttype)) == 25001) then   !Ground Based Radar rain
        iinst=int(odbdata(jj,iretrtypesql))
      endif
      !Save the list of found reportypes
      if (all(found_reportypes/=int(odbdata(jj,ireporttype)))) then
        found_reportypes(nbreportypes)=int(odbdata(jj,ireporttype))
        nbreportypes=nbreportypes+1
      endif
      if ( int(odbdata(jj,ireporttype)) == -1*nindef ) then
         ! there are occasions when a data doesn't contain a valid reportype
         ! This occurs when the data is new and not yet defined in the ODB (should not occur normally)
         if (iverb>1) print*, 'The reportype is not set for some data in the ODB. These data will be ignored!'
         iinst=-1
      else
         iinst=odbdata(jj,ireporttype)*10000+iinst
      endif
     if (irins==nbfbk_real+nbfbk_int+2) then
        iinst_tempo(jj)=99999
      else
        iinst_tempo(jj)=int(odbdata(jj,irins))
        if (abs(iinst_tempo(jj)) == nindef) iinst_tempo(jj)=99999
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

      iinst_tempo(jj)=isens

  
      jlayer=0

      if (iobscodetype==212) then  ! for TOVS/RTOVS
        zcloud=0.
        iinst=100*isatid
      elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
        if ( any(isatid==(/50,51,52,54,55,56,57,171,172,252,253,254,255,256,257,258,259/)) ) then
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

    if (istid /= nindef .and. istid .le. nbfbk_real) then
      odbdata(jj,istid)=0.
      if (odbdata(jj,istid).gt.huge(rfbk(1,1))) then
        odbdata(jj,istid)=rindef
      endif
     endif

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
        if (nint(odbdata(jj,isondesql)) /= nindef) isonde_type=nint(odbdata(jj,isondesql))
      endif
      call outcoverage(jj,iinst_tempo(jj),chstid(jj),isonde_type)
    enddo
  endif

  ! update counters

  ictchunk=ictchunk+1    ! number of decoded chunks
  ictrep=ictrep+0    ! number of decoded reports (unknown with ODB)
  ictdata=ictdata+inbdata ! total number of decoded data
  nbdata=inbdata
  if (.not.lalldata) then
   nbactive_statblocks=0
   do jj=1, insdef
    do i=1, sta(jj)%nbins
     iinst=int(sta(jj)%reportype(i)/10000)
     if ((any(found_reportypes==iinst) .or. sta(jj)%reportype(i)==999 .or. all(found_reportypes==-1)) &
           .and. all(jj/=active_statblocks)) then
       nbactive_statblocks=nbactive_statblocks+1
       active_statblocks(nbactive_statblocks)=jj
     endif
    enddo
   enddo
  endif
  if (lprthard) call updhard
  if (lupdsoft) call updsoft

   odbdata(:,:)=0.
   indata=1
   rfbk(:,:)=rindef
   mfbk(:,:)=nindef
 endif
enddo loop_pool

!!--call getmemstat(6,'Before ODB_close()')
cerr=odb_read_delete(odb2)

! EOF condition: close ODB neatly.

#endif
end subroutine odb2read

 
