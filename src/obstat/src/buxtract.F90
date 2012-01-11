subroutine buxtract(isubtyp,icode,zval,ilen,iapp,ibox,iret)

!    Extract useful feedback data from a BUFR box, scanning lines and
!    columns for observed params / feedback attributes and preparing
!    a list of them.
!    The input data is in argument, the output is in module obsdata.
!    Ref: Milan Dragosavac, BUFR user guide and ref manual, Oct 94
!         Drasko Vasiljevic, IFS doc of feedback BUFR data.

!                            F.Bouttier ECMWF Jun 98

use globvar
use stathard
use obsdata   ! this is were mfbk and rfbk(1:nbdata,:) will be
use bufrcodes

implicit none
integer, intent(in) :: isubtyp,ilen,iapp,ibox  ! subtype code and dimensions
integer, intent(in) :: icode(ilen,iapp)   ! bufr box codes
real,    intent(in) :: zval(ilen,iapp)    ! bufr box values
integer, intent(out) :: iret         ! return status code to caller


!  the following param are valid for the whole report, i.e. all data in the box
integer ireptyp                 ! report bufr type
real zrepsta                    ! status bits
real zrepevt,zrepblk,zrepspe    ! report event bits
real zreplat,zreplon            ! report lat, lon
! see module obsdata for the definition of pointers in mfbk/rfbk/mfbmess/rfbmess arrays

! Utility variables
integer :: idxdat(ilen)     ! index of each datum
real    :: zverco(ilen)     ! vertical coordinate of each datum
real zpress,zpress2         ! pressure of datum
integer iexcept,idatapart,ico,iflag,iva,ibadflag,idxdep,iinst
real zrepyea,zrepmon,zrepday,zrephou,zrepmin, &
       zsatid,zsensor,zcloud,zrepsoe,zradcurv,zmethod,zqi,zscanline,zfov
real zacarid,zwmoblk,zstatid    ! used to decode station ID
character(len=10) :: cstatid
real zva,ztyperr,zv5,zv6,zmult
real zu1,zu2,zv1,zv2
integer jj,jk,k1,k2,k3,ioffset,idx,iyyyymmdd
real ztime
logical lera15                    ! if we parse an era15 bufr file
logical llbufr

INTEGER    :: SATID
REAL       :: zfreqchan
INTEGER    :: ID_FREQ

! start timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

! fudge this if you want to print everything.
!if ((ictdata==1445-14).and.(ictrep==199)) iverb=5

!         Preinitialize everything

iret=0
iexcept=0
ireptyp=isubtyp
zrepevt=rindef
zrepblk=rindef
zrepspe=rindef
zrepsta=rindef
zreplat=rindef
zreplon=rindef
zrepmon=rindef
zrepyea=rindef
zscanline=rindef
zrepmon=rindef
zrepday=rindef
zrephou=rindef
zrepmin=rindef
zsatid=rindef
zsensor=rindef
zfreqchan=rindef
zqi=rindef
zcloud=rindef
zrepsoe=rindef
zradcurv=rindef
zfov=rindef
zmethod=rindef
zstatid=rindef
zacarid=rindef
zwmoblk=rindef
idxdat(:)=nindef
lera15=.false.

if (iverb>3) print*,'buread: call buxtract ilen,iapp,ibox=',ilen,iapp,ibox
! Optional dump input data (bufr box) to a file
if (iverb>3) call buprintbox(zval,icode,ilen,iapp,ibox)

!      Find global report info in column 1 and list data indices

nbmess=0
idatapart=0
ioffset=-999
do jj=1,ibox
  ico=icode(jj,1)
  zva=zval(jj,1)
  if (((ico==5001).or.(ico==5002)).and.(zreplat==rindef))  zreplat=zva
  if (((ico==6001).or.(ico==6002)).and.(zreplon==rindef))  zreplon=zva
  if (ico==1007)  zsatid=zva
  if (ico==2048)  zsensor=zva
  if (zsensor==11 .AND. zsatid /= 209)  zsensor=15  ! MHS is 15 in IFS
  if (ico==2019)  zsensor=zva
  if (ico==2197)  zfreqchan=zva
  if (ico==2022)  zcloud=zva
  if (ico==2023)  zmethod=zva
  if (ico==2172)  zmethod=zva
  if ((ico==1011).or.(ico==1005).or.(ico==1007).or. &
      (ico==1194).or.(ico==1195).or.(ico==1002).or. &
      ((ireptyp==145).and.(ico==1008)).or. &
      ((ireptyp/=145).and.(ico==1006))               )  zstatid=zva
  if (ico==1008) zacarid=zva
  if (ico==1001) zwmoblk=zva
  if ((ico==4001).and.(zrepyea==rindef))  zrepyea=zva
  if ((ico==4002).and.(zrepmon==rindef))  zrepmon=zva
  if ((ico==4003).and.(zrepday==rindef))  zrepday=zva
  if ((ico==4004).and.(zrephou==rindef))  zrephou=zva
  if ((ico==4005).and.(zrepmin==rindef))  zrepmin=zva
  if ((ico==5041).and.(zrepmin==rindef))  zscanline=zva
  if (ico==7022) zrepsoe=zva
  if (ico==10035) zradcurv=zva
  !!!LILILI  if (ico==????) zfov=zva
  if ((ico==33220).or.(ico==33200))  zrepevt=zva       ! 33200 for OI
  if (ico==33232)  zrepblk=zva
  if ((ico>=33221).and.(ico<=33230))  zrepspe=zva
  if ((ico==33233).or.(ico==33201))  zrepsta=zva        !33201 for OI
  ! locate the start of 4D- or 3D-Var data part
  if ((ico==1032).and.((zva==65).or.(zva==61))) idatapart=1
  ! era-15 OI case
  if ((ico==1201).and.(zva==32)) then
    lera15=.true.
    idatapart=1
    zrepblk=0.
    zrepspe=0.   ! no blk or type-specific event expected
  endif
  ! locate the first brightness temperature for channel number allocation
  if ((ico==12062).and.(ioffset==-999).and.(idatapart==1)) ioffset=jj-1
  ! AIRS channel number are just before the Tb values (12063 for AIRS)
  if ((ico==12063).and.(ioffset==-999).and.(idatapart==1)) ioffset=1
  ! GPSRO impact height is just before the Bending Angle values (15037)
  if ((ico==15037).and.(ioffset==-999).and.(idatapart==1)) ioffset=1
  ! if a known parameter is found, allocate a list entry for it
  if (any(ico==iparcode(:,ndatabase)).and.(idatapart==1).and.(zva/=rindef)) then
    nbmess=nbmess+1
    idxdat(nbmess)=jj
  endif
enddo
if ((zrepyea/=rindef).and.(zrepmon/=rindef).and.(zrepday/=rindef)) then
  iyyyymmdd=nint(zrepyea)*10000+nint(zrepmon)*100+nint(zrepday)
endif
if (nbmess==0) then               ! exit if report is empty
  if (iverb>1) print*,'buxtract: report without data.'
  ictnobox=ictnobox+1
  return
endif
if ((ireptyp==nindef).or.(zreplat==rindef).or.(zreplon==rindef).or. &
    (zrepevt==rindef).or.(zrepblk==rindef).or.(zrepspe==rindef).or. &
    (zrepsta==rindef)) then
  !buxtract failure because of garbled box column 1: record event and give up
  ictnobox=ictnobox+1
  if (iverb>0) print*,'buxtract: essential missing info in box column 1'
  if (iverb>0) print*,'buxtract: ilem,iapp,typ=',ilen,iapp,ireptyp
  nbmess=0
  !!!!return
endif
if (iverb>2) then
  print*,'buxtract: col1(essential):typ,lat,lon,stat,evt,blk,spe,=', &
                      ireptyp,zreplat,zreplon,zrepsta,zrepevt,zrepblk,zrepspe
  print*,'buxtract: col1(date):year,month,day,hour,min,yyyymmdd=', &
                      zrepyea,zrepmon,zrepday,zrephou,zrepmin,iyyyymmdd
  print*,'buxtract: col1(optional):satid,sensor,freqchan,cloud,zrepsoe,zradcurv,zfov,method,nbmess=', &
                      zsatid,zsensor,zfreqchan,zcloud,zrepsoe,zradcurv,zfov,zmethod,nbmess
  print*,'buxtract: col1 statid=',zstatid
  print*,'buxtract: col1 data offset=',ioffset
  print*,'buxtract: col1 datum indices=',(idxdat(jj),jj=1,nbmess)
  print*,'buxtract: col1 datum codes=',(icode(idxdat(jj),1),jj=1,nbmess)
endif

!     Find vertical coordinate for each datum and delete useless data
if (nbmess.gt.0) then
  call bucoord(ireptyp,icode,zval,ilen,iapp,zverco,idxdat,nbmess,ioffset,iret)
endif

!     Try to find the station ID
call bustatid(ireptyp,zstatid,zacarid,zwmoblk,cstatid)

!     Control of the instrument code

! Instrument codes are available for many observation types, but only
! Those implemented explicitly below are extracted.
! This must be kept consistent with config file bufrcodes.cfg .
iinst=99999            ! Default value means 'no instrument'.
if ((ireptyp==51).or.(ireptyp==53)) then   ! for TOVS/RTOVS and old geostat rads
  if (zsatid==rindef) zsatid=0.  ! security
  if (zcloud==rindef) zcloud=0.  ! security
  iinst=100*nint(zsatid)+nint(zcloud)
  if (iinst==0) iinst=nindef
elseif (any(ireptyp==(/54,55,57,59/))) then  ! for 1C radiances (ATOVS/AIRS)
                                                ! both old&new bufr codes
  if (zsatid==rindef) zsatid=0.   ! security
  if (zsensor==rindef) zsensor=0.   ! security
  if (ireptyp==57) zsensor=11. ! AIRS sensor not defined in BUFR - Dirty fix
  iinst=100*nint(zsatid)+nint(zsensor)
  if (iinst==0) then
    iinst=nindef
  else
    if ((ireptyp.eq.54.or.ireptyp.eq.55).and.zscanline.ge.8000) then
      iinst=iinst+100000   ! Graeme: ears data is detected by scanline>8000
    endif
  endif
elseif (ireptyp==89 .or. ireptyp==189) then                     ! cy21r2 geostat radiances
  iinst=nint(zsatid)
elseif (ireptyp==206) then                     ! resat type o3, q, T retrievals
  iinst=1000000*nint(zsatid)+1000*nint(zsensor)+nint(zmethod)
elseif (ireptyp==250) then
  iinst= 1000.*nint(zsatid) + nint(zsensor)  ! for gpsro
elseif (any(ireptyp==(/122,127,136,137,139,302,65/))) then ! scat,ssm/i,satem
  iinst=nint(zsatid) ! for scat, ssm/i and satem.
elseif (any(ireptyp==(/82,83,85,86,87/))) then ! old-style satobs
  if (zsatid==rindef) zsatid=0.   ! security
  if (zmethod==rindef) zmethod=0. ! security

  SATID=INT(zsatid)
  CALL SATOBFREQ_OBSTAT(SATID,zfreqchan,ID_FREQ)
  zmethod=zmethod+ID_FREQ*100

! combine satellite ID with computational method
  if (zmethod.ge.100.)then
       iinst=1000*SATID+nint(zmethod)
  else
       iinst=10*SATID+nint(zmethod)
  endif

  if (iinst==0) iinst=nindef
  if (ireptyp==87) then           ! satob quality indicator (into word idspe)
    do jj=ibox,8,-1   ! we take the first QI
      if ((icode(jj,1)==11002).and.(icode(jj,2)==33007)) zqi=zval(jj,2)
    enddo
!    if (zqi==rindef) call abor1('buxtract: error, missing satob87 QI info.')
  endif
endif

!       Allocate feedback table
!       Despatch report info, datum type, vertical coordinate

! Enlarge mfbmess/rfbmess if necessary
if (nbmess>nfbmessdim) then
  nfbmessdim=2*nbmess+1
  if (nfbmessdim>jmaxsize) &
           call abor1('buread:Error buxtract: not enough memory for mfbmess/rfbmess')
  print*,'buxtract: enlarging mfbmess/rfbmess to nfbmessdim=',nfbmessdim
  if (allocated(rfbmess)) deallocate(rfbmess)
  if (allocated(mfbmess)) deallocate(mfbmess)
  if (allocated(chstidmess)) deallocate(chstidmess)
  allocate (rfbmess(nfbmessdim,nbfbk_real))
  allocate (mfbmess(nfbmessdim,nbfbk_real+1:nbfbk_real+nbfbk_int))
  allocate (chstidmess(nfbmessdim))
elseif (.not.allocated(mfbmess)) then
  allocate(rfbmess(nfbmessdim,nbfbk_real))   ! security
  allocate(mfbmess(nfbmessdim,nbfbk_real+1:nbfbk_real+nbfbk_int))   ! security
  allocate(chstidmess(nfbmessdim))
endif

rfbmess(:,:)=rindef
mfbmess(:,:)=nindef
chstidmess(:)=' '
do jj=1,nbmess
  mfbmess(jj,irsta)=int(zrepsta)
  mfbmess(jj,irevt)=int(zrepevt)/4+int(zrepblk)*32768
  mfbmess(jj,irspe)=zrepspe
  mfbmess(jj,idflg)=0       ! preset flags to zero

  mfbmess(jj,irtyp)=ireptyp
  rfbmess(jj,idtyp)=real(icode(idxdat(jj),1))
  mfbmess(jj,irins)=iinst
  mfbmess(jj,irtim)=10000*nint(zrephou)+nint(zrepmin)*100+00
  mfbmess(jj,idate)=iyyyymmdd
  rfbmess(jj,istid)=999.
  chstidmess(jj)=cstatid
  !pack 17 report event bits with 15 blkevent bits
  rfbmess(jj,irlat)=zreplat
  rfbmess(jj,irlon)=zreplon
  rfbmess(jj,idval)=zval(idxdat(jj),1)
  ! gpsro: redefine vertical coordinate to kilometre above ground
  if (ireptyp==250 .and. zverco(jj) /= rindef) zverco(jj)=nint((zverco(jj)-zradcurv)*0.001)
  rfbmess(jj,idpre)=zverco(jj)
  if (isoe/=nindef) rfbmess(jj,isoe)=zrepsoe
  rfbmess(jj,ifov)=zfov
  if (rfbmess(jj,idval)==rindef) then
    iret=iret+1
    print*,'buxtract error: missing data value'
  endif
  if (rfbmess(jj,idpre)==rindef) then
    iret=iret+1
    print*,'buxtract error: missing vert.coord'
  endif
enddo


!       Locate feedback information and transfer it for each datum

loopappli : do jk=2,iapp


  ! Analysis flags

  if ((icode(1,jk)==222000).and.(icode(2,jk)==1031).and. &
      (icode(3,jk)==1032).and.((zval(3,jk)==66).or.(zval(3,jk)==62)) ) then
                                     !   4D-Var               3D-Var
    do jj=1,nbmess
      ico=icode(idxdat(jj),jk)
      zva=zval(idxdat(jj),jk)
      if (zva/=rindef) then
        ! a flag can be 0,1,2 or 3. Set a single bit for each of these values,
        ! all in idflg variable (which thus always contains 4 non-zero bits)
        iflag=mfbmess(jj,idflg)
        iva=int(zva)
        ibadflag=0
        if     (ico==33209) then 
          if((zva<0.).or.(zva>3.)) ibadflag=ico
          iflag=ibset(iflag,31-(28+iva))
        elseif (ico==33208) then
          if((zva<0.).or.(zva>3.)) ibadflag=ico
          iflag=ibset(iflag,31-(24+iva))
        elseif (ico==33207) then
          if((zva<0.).or.(zva>3.)) ibadflag=ico
          iflag=ibset(iflag,31-(20+iva))
        elseif (ico==33206) then 
          if((zva<0.).or.(zva>3.)) ibadflag=ico
          iflag=ibset(iflag,31-(16+iva))
        endif
        if (ibadflag/=0) then ! abort this particular box if bad flag value
          if (iverb>0) &
            print*,'buxtract:fail on illegal flag, code=',ibadflag,' val=',zva
          nbmess=0
          ictnobox=ictnobox+1
          return
        endif
        mfbmess(jj,idflg)=iflag
      endif
    enddo

  ! Analysis events and report-specific stuff

  elseif ((icode(1,jk)==222000).and.(icode(2,jk)==1031).and. &
      (icode(3,jk)==1032).and.((zval(3,jk)==67).or.(zval(3,jk)==63)) ) then
                                         ! 4D-Var              3D-Var
    do jj=1,nbmess
      ico=icode(idxdat(jj),jk)
      zva=zval(idxdat(jj),jk)
      if (zva/=rindef) then
        if (ico==33234)  mfbmess(jj,idsta)=int(zva)
        if (ico==33236)  mfbmess(jj,idevt)=int(zva)
      endif
    enddo

  ! Characterization of feedback data
  elseif (((icode(1,jk)==224000).or.(icode(1,jk)==225000).or. &
           (icode(1,jk)==222000))                    .and. &
          (icode(2,jk)==1031).and.(icode(3,jk)==1032).and. &
          ((zval(3,jk)==65).or.(zval(3,jk)==61)) ) then
                    !  4D-Var              3D-Var

    ! Feedback of Error statistics

    if (icode(4,jk)==8023) then
      ztyperr=zval(4,jk)
      do jj=1,nbmess
        ico=icode(idxdat(jj),jk)
        zva=zval(idxdat(jj),jk)
!        if ((ico==224255).and.(zva/=rindef)) then
        if ((zva/=rindef)) then
          if     (ztyperr==35.) then
            rfbmess(jj,iober)=zva
          elseif (ztyperr==32.) then
            rfbmess(jj,ifger)=zva
          endif
        endif
      enddo

    ! Feedback of Departures

    elseif (icode(4,jk)==8024) then
      idxdep=nindef      ! this index value will reflect the type of departure
      if     (zval(4,jk)==32.) then
        idxdep=ifgdp
      elseif (zval(4,jk)==39.) then
        idxdep=ibcor  ! TOVS1C bias correction
      elseif ((zval(4,jk)==33.).and. &
              (icode(5,jk)==33210).and.(icode(6,jk)==33211)) then
        zv5=zval(5,jk)
        zv6=zval(6,jk)
        if     ((zv5==1.).and.(zv6==999.))  then
          idxdep=il1dp
        elseif ((zv5==2.).and.(zv6==1001.)) then
          idxdep=ih1dp
        elseif ((zv5==2.).and.(zv6==999.))  then
          idxdep=il2dp
        elseif ((zv5==9.).and.(zv6==999. )) then
          idxdep=iandp
        endif
      endif
      if (idxdep/=nindef) then
        do jj=1,nbmess
          ico=icode(idxdat(jj),jk)
          zva=zval(idxdat(jj),jk)
!          if ((ico==225255).and.(zva/=rindef)) rfbmess(jj,idxdep)=zva
          if ((zva/=rindef)) rfbmess(jj,idxdep)=zva
        enddo
      endif

    ! Feedback of variational QC info

    else
      do jj=1,nbmess
        ico=icode(idxdat(jj),jk)
        zva=zval(idxdat(jj),jk)
!        if     ((zva/=rindef).and.(ico==33250)) then
        if     ((zva/=rindef)) then
          rfbmess(jj,ipbgr)=zva
!        elseif ((zva/=rindef).and.(ico==33251)) then
        elseif ((zva/=rindef)) then
          rfbmess(jj,ipval)=zva
        endif
      enddo
    endif

    ! Special simplified parsing for era-15 OI feedback bufr

  elseif (lera15) then
    ! departures
    if ( (icode(1,jk)==225000).and.(icode(2,jk)==1031).and. &
         (icode(3,jk)==0).and.(zval(3,jk)==0.).and.(icode(4,jk)==8024) ) then
      if (zval(4,jk)==32.) then       ! OI background departure
        do jj=1,nbmess
          if(icode(idxdat(jj),jk)==225255) rfbmess(jj,ifgdp)=zval(idxdat(jj),jk)
        enddo
      elseif (zval(4,jk)==33.) then       ! OI analysis departure
        do jj=1,nbmess
          if(icode(idxdat(jj),jk)==225255) rfbmess(jj,iandp)=zval(idxdat(jj),jk)
        enddo
      elseif (zval(4,jk)==34.) then ! OI initialized analysis departure
                                    ! stored at 'observation standard error'=11
        do jj=1,nbmess
          if(icode(idxdat(jj),jk)==225255) rfbmess(jj,iober)=zval(idxdat(jj),jk)
        enddo
      endif
    endif
    ! all datum status and events are not available = kept to zero.
    do jj=1,nbmess
      mfbmess(jj,idsta)=0
      mfbmess(jj,idevt)=0
    enddo
    do jj=1,nbmess
      ico=icode(idxdat(jj),jk)
      zva=zval(idxdat(jj),jk)
      if (zva/=rindef) then
        if (ico==33234)  mfbmess(jj,idsta)=int(zva)
        if (ico==33236)  mfbmess(jj,idevt)=int(zva)
      endif
    enddo


  endif  ! end elseif(...) on feedback data
enddo loopappli

    ! Postprocessing of extracted data

! Set an event to mark the best SCAT ambiguous wind.
! Only done if mfbmess is SCAT and contains exactly 2 10-m vector winds with o-a.
llbufr= (cobsformat=='BUFR')
if (.not.llbufr) call abor1( &
 & 'buextract: This routine should only be called if cobsformat==BUFR')

if (nbmess>=4) then               ! expect U1,V1,U2,V2
  if (any(mfbmess(1,irtyp)==(/122,136,137,139,302/))) then    ! with type=SCAT
    if ( (int(rfbmess(1,idtyp))==11192).and.(int(rfbmess(2,idtyp))==11193).and.  &
         (int(rfbmess(3,idtyp))==11192).and.(int(rfbmess(4,idtyp))==11193) ) then
      zu1=rfbmess(1,iandp)
      zv1=rfbmess(2,iandp)
      zu2=rfbmess(3,iandp)
      zv2=rfbmess(4,iandp)
      if ((zu1/=rindef).and.(zv1/=rindef).and. &
          (zu2/=rindef).and.(zv2/=rindef)) then
        if ( (zu1*zu1+zv1*zv1).gt.(zu2*zu2+zv2*zv2) ) then
!         ! wind 2 is best, mark datum flag bit 10 to record it.
          if (iverb>1) print*,'select scat wind 2'
          mfbmess(3,idevt)=ibset( mfbmess(3,idevt),31-10 )
          mfbmess(4,idevt)=ibset( mfbmess(4,idevt),31-10 )
        else
!         ! wind 1 is best, mark datum flag bit 10 to record it.
          if (iverb>2) print*,'select scat wind 1'
          mfbmess(1,idevt)=ibset( mfbmess(1,idevt),31-10 )
          mfbmess(2,idevt)=ibset( mfbmess(2,idevt),31-10 )
        endif
      endif
    endif
  endif
endif

! Optional dump of extracted information
if (iverb>2) then
  do jj=1,nbmess
    print*,'buxtract dump: jj=',jj,' idx=',idxdat(jj)
    do jk=1,nbfbk_real
      print*,'buxtract dump: ',jk,rfbmess(jj,jk)
    enddo
    do jk=nbfbk_real+1,nbfbk_real+nbfbk_int
      print*,'buxtract dump: ',jk,mfbmess(jj,jk)
    enddo
  enddo
endif

ictrep=ictrep+1        ! number of decoded reports in this message
ictdata=ictdata+nbmess ! total number of decoded data
! logfile: iverb=0 -> print rarely.  =1 -> print often.  >1 -> print always
if (iverb==0) then
  if (mod(ictrep,1000)==0) &
    print '(''buxtract:got '',i6,'' data, total data/reports='',2i9)' &
          ,nbmess,ictdata,ictrep
else
  if ((iverb>1).or.(mod(ictrep,100)==0)) &
    print '(''buxtract:got '',i6,'' data, total data/reports='',2i9)' &
          ,nbmess,ictdata,ictrep
endif

! Rescale gpsro measurements by a factor 10^6
if (ireptyp==250) then
  do jj=1,nbmess
    zmult=1000000.
    if (rfbmess(jj,ifgdp)/=rindef) rfbmess(jj,ifgdp)=rfbmess(jj,ifgdp)*zmult
    if (rfbmess(jj,iandp)/=rindef) rfbmess(jj,iandp)=rfbmess(jj,iandp)*zmult
    if (rfbmess(jj,idval)/=rindef) rfbmess(jj,idval)=rfbmess(jj,idval)*zmult
    if (rfbmess(jj,iober)/=rindef) rfbmess(jj,iober)=rfbmess(jj,iober)*zmult
    if (rfbmess(jj,ifger)/=rindef) rfbmess(jj,ifger)=rfbmess(jj,ifger)*zmult
    if (rfbmess(jj,il1dp)/=rindef) rfbmess(jj,il1dp)=rfbmess(jj,il1dp)*zmult
    if (rfbmess(jj,ih1dp)/=rindef) rfbmess(jj,ih1dp)=rfbmess(jj,ih1dp)*zmult
    if (rfbmess(jj,il2dp)/=rindef) rfbmess(jj,il2dp)=rfbmess(jj,il2dp)*zmult
    if (rfbmess(jj,ibcor)/=rindef) rfbmess(jj,ibcor)=rfbmess(jj,ibcor)*zmult
  enddo
endif

!  Here are some snippets of useful debugging hacks
if (1==0) then
  do jj=1,nbmess
    !if (rfbmess(jj,idtyp)==11012) iverb=5
    !if (rfbmess(jj,ifgdp)/=rindef) iverb=5
    if ((abs(rfbmess(jj,irlat)+36.11)<0.2).and. &
       (abs(rfbmess(jj,irlon)-103.79)<0.2)) then
         iverb=7
    endif
    !if((rfbmess(jj,idpre)==9.).and.(rfbmess(jj,iandp)/=rindef)) iverb=5
  enddo
  
  !print *,'buxtract message subtyp,messlen=',mfbmess(1,irtyp),nbmess
  !do jj=1,nbmess
  !  print*,'  datatyp,status=',rfbmess(jj,idtyp),mfbmess(jj,idsta)
    ! Throw an exception if U and V status are different
    !if ((jj==3).and.(mfbmess(1,idsta)/=mfbmess(2,idsta))) iverb=5
  !enddo
endif


!!!!!! put iverb=5 here to activate extensive printouts !!!!!
if ((iverb>3).and.(iverb/=7)) then
  call buprtdebug
  call prtobs(rfbmess,mfbmess,nbmess,nfbmessdim,nbfbk_real,nbfbk_int)
  call buprintbox(zval,icode,ilen,iapp,ibox)
  call abor1('buxtract: abort to avoid huge printout (iverb>4)')
endif
! iverb=7 specifically for fine data monitoring
if (iverb==7) call prtobs(rfbmess,mfbmess,nbmess,nfbmessdim,nbfbk_real,nbfbk_int)

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timdeco=timdeco+ztime-ztprev

return
end
!----------------------------------------------------------------------
