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
use obsdata   ! this is were zfbk(1:nbdata,nbfbk) will be
use bufrcodes

implicit none
integer, intent(in) :: isubtyp,ilen,iapp,ibox  ! subtype code and dimensions
integer, intent(in) :: icode(ilen,iapp)   ! bufr box codes
real,    intent(in) :: zval(ilen,iapp)    ! bufr box values
integer, intent(out) :: iret         ! return status code to caller


!  the following param are valid for the whole report, i.e. all data in the box
real zreptyp,zrepsta            ! report bufr type, status bits
real zrepevt,zrepblk,zrepspe    ! report event bits
real zreplat,zreplon            ! report lat, lon
! see module obsdata for the definition of pointers in zfbk/zfbmess arrays

! Utility variables
integer :: idxdat(ilen)     ! index of each datum
real    :: zverco(ilen)     ! vertical coordinate of each datum
real zpress,zpress2         ! pressure of datum
integer iexcept,idatapart,ico,iflag,iva,ibadflag,idxdep
real zrepyea,zrepmon,zrepday,zrephou,zrepmin, &
       zsatid,zsensor,zinst,zcloud,zmethod,zqi,zyyyymmdd
real zacarid,zwmoblk,zstatid    ! used to decode station ID
character(len=10) :: cstatid
real zva,ztyperr,zv5,zv6
real zu1,zu2,zv1,zv2
integer jj,jk,k1,k2,k3,ireptyp,ioffset,idx
real ztime
logical lera15                    ! if we parse an era15 bufr file
logical llbufr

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
zreptyp=float(isubtyp)
zrepevt=rindef
zrepblk=rindef
zrepspe=rindef
zrepsta=rindef
zreplat=rindef
zreplon=rindef
zrepmon=rindef
zrepyea=rindef
zrepmon=rindef
zrepday=rindef
zrephou=rindef
zrepmin=rindef
zsatid=rindef
zsensor=rindef
zcloud=rindef
zmethod=rindef
zqi=rindef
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
  if (ico==2022)  zcloud=zva
  if (ico==2023)  zmethod=zva
  if ((ico==1011).or.(ico==1005).or.(ico==1007).or. &
      (ico==1194).or.(ico==1195).or.(ico==1002).or. &
      ((zreptyp==145).and.(ico==1008)).or. &
      ((zreptyp/=145).and.(ico==1006))               )  zstatid=zva
  if (ico==1008) zacarid=zva
  if (ico==1001) zwmoblk=zva
  if ((ico==4001).and.(zrepyea==rindef))  zrepyea=zva
  if ((ico==4002).and.(zrepmon==rindef))  zrepmon=zva
  if ((ico==4003).and.(zrepday==rindef))  zrepday=zva
  if ((ico==4004).and.(zrephou==rindef))  zrephou=zva
  if ((ico==4005).and.(zrepmin==rindef))  zrepmin=zva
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
  ! if a known parameter is found, allocate a list entry for it
  if (any(ico==iparcode(:,ndatabase)).and.(idatapart==1).and.(zva/=rindef)) then
    nbmess=nbmess+1
    idxdat(nbmess)=jj
  endif
enddo
if ((zrepyea/=rindef).and.(zrepmon/=rindef).and.(zrepday/=rindef)) then
  zyyyymmdd=zrepyea*10000.+zrepmon*100.+zrepday
endif
if (nbmess==0) then               ! exit if report is empty
  if (iverb>1) print*,'buxtract: report without data.'
  ictnobox=ictnobox+1
  return
endif
if ((zreptyp==rindef).or.(zreplat==rindef).or.(zreplon==rindef).or. &
    (zrepevt==rindef).or.(zrepblk==rindef).or.(zrepspe==rindef).or. &
    (zrepsta==rindef)) then
  !buxtract failure because of garbled box column 1: record event and give up
  ictnobox=ictnobox+1
  if (iverb>0) print*,'buxtract: essential missing info in box column 1'
  if (iverb>0) print*,'buxtract: ilem,iapp,typ=',ilen,iapp,zreptyp
  nbmess=0
  return
endif
if (iverb>2) then
  print*,'buxtract: col1(essential):typ,lat,lon,stat,evt,blk,spe,=', &
                      zreptyp,zreplat,zreplon,zrepsta,zrepevt,zrepblk,zrepspe
  print*,'buxtract: col1(date):year,month,day,hour,min,yyyymmdd=', &
                      zrepyea,zrepmon,zrepday,zrephou,zrepmin,zyyyymmdd
  print*,'buxtract: col1(optional):satid,sensor,cloud,method,nbmess=', &
                      zsatid,zsensor,zcloud,zmethod,nbmess
  print*,'buxtract: col1 statid=',zstatid
  print*,'buxtract: col1 data offset=',ioffset
  print*,'buxtract: col1 datum indices=',(idxdat(jj),jj=1,nbmess)
  print*,'buxtract: col1 datum codes=',(icode(idxdat(jj),1),jj=1,nbmess)
endif

!     Find vertical coordinate for each datum and delete useless data
call bucoord(zreptyp,icode,zval,ilen,iapp,zverco,idxdat,nbmess,ioffset,iret)

!     Try to find the station ID
call bustatid(zreptyp,zstatid,zacarid,zwmoblk,cstatid)

!     Control of the instrument code

! Instrument codes are available for many observation types, but only
! Those implemented explicitly below are extracted.
! This must be kept consistent with config file bufrcodes.cfg .
zinst=99999.            ! Default value means 'no instrument'.
ireptyp=int(zreptyp)
if ((ireptyp==51).or.(ireptyp==53)) then   ! for TOVS/RTOVS and old geostat rads
  if (zsatid==rindef) zsatid=0.  ! security
  if (zcloud==rindef) zcloud=0.  ! security
  zinst=100.*zsatid+zcloud
  if (zinst==0.) zinst=rindef
elseif ((ireptyp==54).or.(ireptyp==55)) then    ! for 1C radiances (ATOVS)
                                                ! both old&new bufr codes
  if (zsatid==rindef) zsatid=0.   ! security
  if (zsensor==rindef) zsensor=0. ! security
  zinst=100.*zsatid+zsensor
  if (zinst==0.) zinst=rindef
elseif (ireptyp==89) then                     ! cy21r2 geostat radiances
  zinst=zsatid
elseif (any(ireptyp==(/122,127,136,137,65/))) then ! scat,ssm/i,satem
  zinst=zsatid ! for scat, ssm/i and satem.
elseif (any(ireptyp==(/82,83,85,86,87/))) then ! old-style satobs
  if (zsatid==rindef) zsatid=0.   ! security
  if (zmethod==rindef) zmethod=0. ! security
  zinst=10.*zsatid+zmethod
  if (zinst==0.) zinst=rindef
  if (ireptyp==87) then           ! satob quality indicator (into word idspe)
    do jj=ibox,8,-1   ! we take the first QI
      if ((icode(jj,1)==11002).and.(icode(jj,2)==33007)) zqi=zval(jj,2)
    enddo
    if (zqi==rindef) call abor1('buxtract: error, missing satob87 QI info.')
  endif
endif

!       Allocate feedback table
!       Despatch report info, datum type, vertical coordinate

! Enlarge zfbmess if necessary
if (nbmess>nfbmessdim) then
  nfbmessdim=2*nbmess+1
  if (nfbmessdim>jmaxsize) &
           call abor1('buread:Error buxtract: not enough memory for zfbmess')
  print*,'buxtract: enlarging zfbmess to nfbmessdim=',nfbmessdim
  if (allocated(zfbmess)) deallocate(zfbmess)
  if (allocated(zstidmess)) deallocate(zstidmess)
  allocate (zfbmess(nfbmessdim,nbfbk))
  allocate (zstidmess(nfbmessdim))
elseif (.not.allocated(zfbmess)) then
  allocate(zfbmess(nfbmessdim,nbfbk))   ! security
  allocate(zstidmess(nfbmessdim))
endif

zfbmess(:,:)=rindef
zstidmess(:)=' '
do jj=1,nbmess
  zfbmess(jj,irtyp)=zreptyp
  zfbmess(jj,irtim)=zrephou+zrepmin/60.
  zfbmess(jj,idate)=zyyyymmdd
  zfbmess(jj,istid)=999.
  zfbmess(jj,irins)=zinst
  zstidmess(jj)=cstatid
  !pack 17 report event bits with 15 blkevent bits
  zfbmess(jj,irevt)=zrepevt/4.+zrepblk*32768. 
  zfbmess(jj,irspe)=zrepspe
  zfbmess(jj,irsta)=zrepsta
  zfbmess(jj,irlat)=zreplat
  zfbmess(jj,irlon)=zreplon
  zfbmess(jj,idtyp)=float(icode(idxdat(jj),1))
  zfbmess(jj,idval)=zval(idxdat(jj),1)
  zfbmess(jj,idpre)=zverco(jj)
  zfbmess(jj,idflg)=0.       ! preset flags to zero
  if (ireptyp==87) zfbmess(jj,idspe)=zqi
  if (zfbmess(jj,idval)==rindef) then
    iret=iret+1
    print*,'buxtract error: missing data value'
  endif
  if (zfbmess(jj,idpre)==rindef) then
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
        iflag=int(zfbmess(jj,idflg))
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
        zfbmess(jj,idflg)=real(iflag)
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
        if (ico==33234)  zfbmess(jj,idsta)=zva
        if (ico==33236)  zfbmess(jj,idevt)=zva
        if ((ico>=33237).and.(ico<=33248).and.(ireptyp/=87)) &
                         zfbmess(jj,idspe)=zva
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
        if ((ico==224255).and.(zva/=rindef)) then
          if     (ztyperr==35.) then
            zfbmess(jj,iober)=zva
          elseif (ztyperr==32.) then
            zfbmess(jj,ifger)=zva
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
          if ((ico==225255).and.(zva/=rindef)) zfbmess(jj,idxdep)=zva
        enddo
      endif

    ! Feedback of variational QC info

    else
      do jj=1,nbmess
        ico=icode(idxdat(jj),jk)
        zva=zval(idxdat(jj),jk)
        if     ((zva/=rindef).and.(ico==33250)) then
          zfbmess(jj,ipbgr)=zva
        elseif ((zva/=rindef).and.(ico==33251)) then
          zfbmess(jj,ipval)=zva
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
          if(icode(idxdat(jj),jk)==225255) zfbmess(jj,ifgdp)=zval(idxdat(jj),jk)
        enddo
      elseif (zval(4,jk)==33.) then       ! OI analysis departure
        do jj=1,nbmess
          if(icode(idxdat(jj),jk)==225255) zfbmess(jj,iandp)=zval(idxdat(jj),jk)
        enddo
      elseif (zval(4,jk)==34.) then ! OI initialized analysis departure
                                    ! stored at 'observation standard error'=11
        do jj=1,nbmess
          if(icode(idxdat(jj),jk)==225255) zfbmess(jj,iober)=zval(idxdat(jj),jk)
        enddo
      endif
    endif
    ! all datum status and events are not available = kept to zero.
    do jj=1,nbmess
      zfbmess(jj,idsta)=0.
      zfbmess(jj,idevt)=0.
      zfbmess(jj,idspe)=0.
    enddo

  endif  ! end elseif(...) on feedback data
enddo loopappli

    ! Postprocessing of extracted data

! Set an event to mark the best SCAT ambiguous wind.
! Only done if zfbmess is SCAT and contains exactly 2 10-m vector winds with o-a.
llbufr= (cobsformat=='BUFR')
if (.not.llbufr) call abor1( &
 & 'buextract: This routine should only be called if cobsformat==BUFR')

if (nbmess>=4) then               ! expect U1,V1,U2,V2
  if (any(nint(zfbmess(1,irtyp))==(/122,136,137/))) then    ! with type=SCAT
    if ( (zfbmess(1,idtyp)==11192).and.(zfbmess(2,idtyp)==11193).and.  &
         (zfbmess(3,idtyp)==11192).and.(zfbmess(4,idtyp)==11193) ) then
      zu1=zfbmess(1,iandp)
      zv1=zfbmess(2,iandp)
      zu2=zfbmess(3,iandp)
      zv2=zfbmess(4,iandp)
      if ((zu1/=rindef).and.(zv1/=rindef).and. &
          (zu2/=rindef).and.(zv2/=rindef)) then
        if ( (zu1*zu1+zv1*zv1).gt.(zu2*zu2+zv2*zv2) ) then
!          ! wind 2 is best, mark datum flag bit 15 to record it.
           if (iverb>1) print*,'select scat wind 2'
!          zfbmess(1,idflg)=real(ibset( int(zfbmess(1,idflg)),31-15 ))
!          zfbmess(2,idflg)=real(ibset( int(zfbmess(2,idflg)),31-15 ))
          zfbmess(1,idsta)=real(ibset( int(zfbmess(1,idsta)),31-28 ))
          zfbmess(2,idsta)=real(ibset( int(zfbmess(2,idsta)),31-28 ))
          zfbmess(1,idsta)=ibclr( int(zfbmess(1,idsta)),31-30 )
          zfbmess(2,idsta)=ibclr( int(zfbmess(2,idsta)),31-30 )
        else
           if (iverb>2) print*,'select scat wind 1'
!          zfbmess(3,idflg)=real(ibset( int(zfbmess(3,idflg)),31-15 ))
!          zfbmess(4,idflg)=real(ibset( int(zfbmess(4,idflg)),31-15 ))
          zfbmess(3,idsta)=real(ibset( int(zfbmess(3,idsta)),31-28 ))
          zfbmess(4,idsta)=real(ibset( int(zfbmess(4,idsta)),31-28 ))
          zfbmess(3,idsta)=ibclr( int(zfbmess(3,idsta)),31-30 )
          zfbmess(4,idsta)=ibclr( int(zfbmess(4,idsta)),31-30 )
        endif
      endif
    endif
  endif
endif

! Optional dump of extracted information
if (iverb>2) then
  do jj=1,nbmess
    print*,'buxtract dump: jj=',jj,' idx=',idxdat(jj)
    do jk=1,nbfbk
      print*,'buxtract dump: ',jk,zfbmess(jj,jk)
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


!  Here are some snippets of useful debugging hacks
if (1==0) then
  do jj=1,nbmess
    !if (zfbmess(jj,idtyp)==11012.) iverb=5
    !if (zfbmess(jj,ifgdp)/=rindef) iverb=5
    if ((abs(zfbmess(jj,irlat)+36.11)<0.2).and. &
       (abs(zfbmess(jj,irlon)-103.79)<0.2)) then
         iverb=7
    endif
    !if((zfbmess(jj,idpre)==9.).and.(zfbmess(jj,iandp)/=rindef)) iverb=5
  enddo
  
  !print *,'buxtract message subtyp,messlen=',zfbmess(1,irtyp),nbmess
  !do jj=1,nbmess
  !  print*,'  datatyp,status=',zfbmess(jj,idtyp),zfbmess(jj,idsta)
    ! Throw an exception if U and V status are different
    !if ((jj==3).and.(zfbmess(1,idsta)/=zfbmess(2,idsta))) iverb=5
  !enddo
endif


!!!!!! put iverb=5 here to activate extensive printouts !!!!!
if ((iverb>3).and.(iverb/=7)) then
  call buprtdebug
  call prtobs(zfbmess,nbmess,nfbmessdim,nbfbk,zstidmess)
  call buprintbox(zval,icode,ilen,iapp,ibox)
  call abor1('buxtract: abort to avoid huge printout (iverb>4)')
endif
! iverb=7 specifically for fine data monitoring
if (iverb==7) call prtobs(zfbmess,nbmess,nfbmessdim,nbfbk,zstidmess)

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
