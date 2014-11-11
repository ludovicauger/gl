subroutine user_data_read(kmaxread)


!     Read data from an User defioned Binary/ASCII files
!     Adapted from odbread.F90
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
! isoe is solar_elevation@resat  ! Only available in the resat sql
! ireo3qc is quality_retrieval@resat  ! Only available in the resat sql
! ifov is fov@atovs             ! Only available in the tovs sql
! icldcover is cloudcover@atovs ! Only available in the tovs sql
! iqi1@satob                    ! Only available in the satob sql
! iqi3@satob                    ! Only available in the satob sql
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
integer rc,idim,ipool,nrows,ncols,jj,ii,jlayer,ihandle,ifbkpart,nc
save ihandle
integer indata,inrep,iobscodetype
integer i_twindow, i_refdate, i_reftime, i_refdt(2), i_sign, i_len
logical LL_use_twindow
character(len=10) CL_basedate ! in format YYYYMMDDHH
character(len=8) :: statid
character(len=18) :: clodbview
character(len=8) :: cstatid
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
integer :: fast_physproc, xfast, isqltype, isonde_type
integer :: ioerr
integer isondesql,iradcurvsql,iretrtypesql,iscanlinesql,icloudcoversql
logical llsonde_type,llradcurv,llretrtype,llscanline,llcloudcover
integer ireo3prodtypesql
logical llreo3prodtype
logical lend
fast_physproc(xfast) = mod(xfast-1,nproc)+1

! Method: we fit as many whole reports as we can into rfbk,
!         enlarging it if necessary to fit at least one report.

! Open ODB. This will determine the number of pools
 
iobscount=0

ioccult=0

clodbview='obstat_'//trim(ctovsornot)
if (trim(ctovsornot)=='not_tovs') then
  clodbview='obstat'
  isqltype=0
elseif (trim(ctovsornot)=='tovs') then
  isqltype=1
elseif (trim(ctovsornot)=='resat') then
  isqltype=2
elseif (trim(ctovsornot)=='gpsro') then
  isqltype=3
elseif (trim(ctovsornot)=='satob') then
  isqltype=4
elseif (trim(ctovsornot)=='geos') then
  isqltype=5
elseif (trim(ctovsornot)=='tovs_skin') then
  isqltype=6
elseif (trim(ctovsornot)=='radar') then
  isqltype=7
elseif (lera40) then
  clodbview='obstat_era40'
  isqltype=99
else
  isqltype=0
endif
if (lslimsql) then
  clodbview=trim(clodbview)//'_slim'
endif

if ( user_fb_form=='ASCII' .or. user_fb_form=='ascii') then
  open(unit=iunituserinterface,FILE=cuserFname,form='formatted',STATUS='old')
else
  open(unit=iunituserinterface,FILE=cuserFname,form='unformatted',STATUS='old')
endif

ncols=nbfbk_int+nbfbk_real

if (.not.allocated(odbdata)) allocate (odbdata(nfbkdim,0:ncols))
if (.not.allocated(rfbk)) allocate (rfbk(nfbkdim,nbfbk_real))
if (.not.allocated(mfbk)) allocate (mfbk(nfbkdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
if (.not.allocated(chstid)) allocate (chstid(nfbkdim))


odbdata(:,:)=0.
rfbk(:,:)=rindef
mfbk(:,:)=nindef
chstid(:)=' '  ! security

ioerr=0
lend=.false.
indata=1
ii=1
do while (.not.lend)
  read(iunituserinterface,*,iostat=ioerr) odbdata(ii,1:istid-1), cstatid,odbdata(ii,istid+1:ncols)
  if (ioerr /= 0) then
    PRINT *, ioerr, '=err from read @ '
    lend=.true.
    ioerr=1
  else
    isatid=-1
    read(cstatid,fmt=*) isatid 
    odbdata(ii,istid)=isatid
    if ( iproduct_type /= nindef ) iprod_type =nint(odbdata(ii,iproduct_type))
    
    iobscodetype     =odbdata(ii,irtyp)
    !generate the composite intrument code

    if (iobscodetype==212.or.iobscodetype==210..or.iobscodetype==52.or. &
     &  iobscodetype==122.or.iobscodetype==300.or.iobscodetype==301.or. &
     &  iobscodetype==139.or.iobscodetype==215.or.iobscodetype==200.or. &
     &  iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90 &
        .or. iobscodetype==302  ) then
      if (isatid<0) then
        isatid=0
        !! call abor1('error: non-numeric satellite ID')
      endif
    endif

    iinst=99999  ! means 'no instrument'
    isens=int(odbdata(ii,irins))   ! sensor@hdr  (or satinst@hdr for gpsro)
    if (abs(isens) == nindef) isens=0
    jlayer=0

    if (iobscodetype==212) then  ! for TOVS/RTOVS
      zcloud=0.
      iinst=100*isatid
    elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
      if ( any(isatid==(/50,51,52,54,55,56,171,252,253,254,255,256/)) ) then
        iinst=isatid
      else
        iinst=100*isatid+isens
        if (.not.ldatastream) then
          if (zscanline.ge.8000. .and. zscanline.lt.0.99*abs(rindef)) then
            iinst=iinst+100000   ! Graeme: EARS data is detected by scanline>8000
          endif
        endif
      endif
    elseif (iobscodetype==215) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
                                   !                and sensor (0=hirs 1=msu 2=ssu 3=amsu-a)
      if ( any(isatid==(/127/)) ) then
        iinst=isatid
      else
        iinst=1000*isatid+isens
      endif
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
      iinst= 99 * 1000 + isens  ! for DWL
    elseif (iobscodetype==250) then
      iinst= isatid * 10000 + isens*10 + ioccult ! for gpsro
    elseif ( any(iobscodetype==(/35,36,37/)) ) then    ! for TEMP store sondetype
      iinst=isonde_type
      if (abs(iinst) == nindef) iinst=99999
    elseif (iobscodetype==2) then
      iinst=isens
    else
      iinst=99999  ! Default value means 'no instrument'.
    endif

    odbdata(ii,irins)=iinst


    if ( iobscodetype==211 .or. iobscodetype==86) then
      ! Compute the current datum index (used for SATEM indexing) based on lat/lon

      jlayer=jlayer+1
      if(ii>1)then
        if ( (odbdata(ii,irlat)/=odbdata(ii-1,irlat)).or. &
             (odbdata(ii,irlon)/=odbdata(ii-1,irlon)) )      jlayer=1
      endif

      ! Doctor vertical coordinate for some obstypes
      select case(iobscodetype)
        case(211)    ! RTOVS/AMSU indexed from 28 to 42
          if(isatid==206)  odbdata(ii,idpre) = odbdata(ii,idpre) - 27.
          ! SATEMs are indexed by layer
          if(odbdata(ii,idtyp)==57) odbdata(ii,idpre) = jlayer  !! Is this in the right place??
        case(86)    ! SATEMs are indexed by layer
          odbdata(ii,idpre) = jlayer
      end select

    endif
    ! Another dirty trick required!
    ! TEMP/PILOT lowest level winds may be treated as 10 metre wind in ODB
    ! The variable type is reset to from U10m, V10m to U and V

    if (any(iobscodetype==(/32,33,35,36,37,39,40,135/))) then
      if(odbdata(ii,idtyp)==41) odbdata(ii,idtyp) = 3.
      if(odbdata(ii,idtyp)==42) odbdata(ii,idtyp) = 4.
    endif
    
    ! To avoid problems with station ids that does not fit in 32 bit words
    ! Obstat only uses station ids in odbread and for print out diagnostics

    if (odbdata(ii,istid).gt.huge(rfbk(1,1))) then
      odbdata(ii,istid)=rindef
    endif

    if ( ii == nfbkdim .or. lend ) then
      call odbscatamb(odbdata(1:ii,:),ii,ncols,ii,rindef)
      if (lscaling) call odbscaling(odbdata(1:ii,:),ii,ncols,ii,rindef)

        ! load mfbk and rfbk
      rfbk(1:ii,1:nbfbk_real)=odbdata(1:ii,1:nbfbk_real)
      mfbk(1:ii,nbfbk_real+1:nbfbk_real+nbfbk_int)= &
        & int(odbdata(1:ii,nbfbk_real+1:nbfbk_real+nbfbk_int))

      nbdata=ii

      if (lprthard) call updhard
      if (lupdsoft) call updsoft
      ii=1
    else
      ii=ii+1
    endif
    indata=indata+1
  endif
enddo

end
