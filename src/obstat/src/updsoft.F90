subroutine updsoft

!              Update soft statistics according to associated filter

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli            Calculate sigma_o, _b, _a (in % for GPSRO)
  !                             Add support for ASCAT
  !                             Add support for different vertical coordinates
  ! 20080407 P. Poli & P. Brousseau Add support for 3-hour cutoffs
  !                             This possibility is activated via stat.def
  !                             using flagsel=21, 22, ... 31 instead of
  !                             flagsel=1,2,... 11 for default behaviour
  !                             (default = all obs included in statistics)
  !                             See llrestrct_twindow inside this routine.
  ! 20080505 C. Payan           Add support for several ASCAT winds

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none

integer k1,k2,k3,jd,ityp,ipar,iins,istream,iitm,iitmloc,js,istatus,iflag,jj,ibin,ibin2,ibin3,jp,ji,j2
integer ihhmm1,iyyyymmdd1,imin1,imin2,ihour1,ihour2,iday1,iday2,ihhmm
integer imon1,imon2,iyear1,iyear2,imindiff,idatumevent
integer ii,ij,jq,jt,iairschan,iairsarraysize,imethod,iactive,ifgrej,ivarqcrej,iblacklist,iused,ivarqclev,ilayer
integer iqclevel,iqcstatus,iinstr,iret,ibufrtyp,itypwrite,ibufrpar,iodspre,iflagsel_local,iodspres
real zitem,zitem2,zitemwind,zlowinc,zit(10),zrhum(nbfbk_real+nbfbk_int)
real ztime,zlat,zlon,zpre,zreal,zffm,zhmod,zval,zhour,zstid,zobsval
real zvitem(nbfbk_real+nbfbk_int+1:nbfbk_real+nbfbk_int+nvirtual)  !virtual items
real zvitem2(nbfbk_real+nbfbk_int+1:nbfbk_real+nbfbk_int+nvirtual) !virtual items for other wind component
real zfgtemp,zantemp,zfghumi,zanhumi,zobrhum,zfgrhum,zanrhum,relhum,zeps,zfgval,zanval
real zsolarelev, zqi1lim, zqi3lim, zpclear, zpercclear, zauxval
real, save :: zodslat=-999., zodslon=-999.
integer, save :: iodstypwrite=-999,iuniqueid=0,iodstime=999999
character(len=8) :: cstatus  ! clear-text status for obs listing
character*100 cfmt,cstr

logical ltypok,lparok,litmok,lpassive,lactive,lrejected,lbklisted,lundef,ltimok
logical lfgqcflagged, lnotvcons, lfgrejected
logical linstok,lstreamok,lwind,lbestwind,lwildcarded,llbufr
logical loddbin          ! true if the histogram has an odd number of bins
logical llairs           ! true if it is AIRS data
logical ltypeok(-99:1001)
logical llgeos           ! true if GEOS sql is used
logical llreo3           ! true if REO3 sql is used
logical llrestrct_twindow ! true if time window is restricted to +/- 90 minutes

type rh_temp
  integer :: itype
  real :: pres,alat,alon,dval,fgdp,andp
end type rh_temp

type(rh_temp) :: zq(2),zt(2)

if (iverb>1) print*,'updsoft: start'

zeps=1.E-15

! start timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztprev=ztime

llbufr= (cobsformat=='BUFR')
llgeos= (trim(ctovsornot)=='geos')
llreo3= (trim(ctovsornot)=='reo3')

iairsarraysize=size(mairsindex)

ltypeok(:)=.false.
do js=1,insdef
  do jj=1,sta(js)%nbtyp
    if (sta(js)%typ(jj).le.1001) then
      ltypeok(sta(js)%typ(jj))=.true.
    endif
  enddo
  if (sta(js)%typ(1)==999.) then
    ltypeok(:)=.true.
    exit
  endif
enddo
ltypeok(-99:0)=.false.

ii=0
ij=0
zq(:)%itype=-9999
zt(:)%itype= 9999
zq(:)%pres =-9999.
zt(:)%pres = 9999.

loopdata : do jd=1,nbdata

  if (iverb>2) print*,'updsoft: loopdata index=',jd
  lwildcarded=.false.
  ityp=mfbk(jd,irtyp)
  ipar=int(rfbk(jd,idtyp))
  if (.not.ltypeok(ityp)) cycle loopdata
  iins=mfbk(jd,irins)
  zlat=rfbk(jd,irlat)
  zlon=rfbk(jd,irlon)
  zstid=rfbk(jd,istid)
  ihhmm=mfbk(jd,irtim)/100 ! get time in format hhmm
  if (mfbk(jd,idsta)==nindef) then
    lundef=.true.  ! protect against obs that do not have a status
  else
    lundef=.false.
    istatus=mfbk(jd,idsta)
    lactive=  btest(istatus,31-30)
    lpassive= btest(istatus,31-29)
    lrejected=btest(istatus,31-28)
    lbklisted=btest(istatus,31-27)
  endif

  ! for scat select the correct ambiguity

  if (llbufr.and.(ityp==122.or.ityp==136.or.ityp==137.or.ityp==139).or. &
      .not.llbufr.and.(ityp==122.or.ityp==300.or.ityp==301.or.ityp==139)) then 
    if (mfbk(jd,idevt)/=nindef) then
      idatumevent=mfbk(jd,idevt)
      lbestwind=btest(idatumevent,31-10)

      lactive=lactive.and.lbestwind
      lrejected=lrejected.or..not.lbestwind
    endif
  endif

  zrhum(:)=rindef


  loopstat : do js=1,insdef

    if (iverb>2) print*,'updsoft: loopstat index js=',js
    if (sta(js)%kind==7) cycle loopstat  ! no processing for pagebreak

    !    Filter the data

    ! get longitudes into the range from -180. to 180. 
    if (zlon>180.) zlon=zlon-360.
    zlon=min(zlon,180.)
    zlat=min(zlat,90.)
    zlat=max(zlat,-89.9999)
    ! First check if inside/outside radiosonde mask is used
    if (sta(js)%areanumber == 0) then
      if ((zlat>sta(js)%north).or. (zlat<=sta(js)%south)) cycle loopstat
      if (sta(js)%east>sta(js)%west) then
        if ((zlon>sta(js)%east ).or.(zlon<=sta(js)%west .and. &
          sta(js)%east-sta(js)%west<360.)) cycle loopstat
      else  ! if the domain spans the dateline, W>E
        if ((zlon<sta(js)%west).and.(zlon>sta(js)%east)) cycle loopstat
      endif
    elseif (sta(js)%areanumber == 1) then
      if (irsmask(mod(nint(zlon),360)+1,nint(90.-zlat)+1) == 0) cycle loopstat
    elseif(sta(js)%areanumber == 2) then
      if (irsmask(mod(nint(zlon),360)+1,nint(90.-zlat)+1) == 1) cycle loopstat
    else
      call abor1('updsoft: sta(js)%areanumber unknown')
    endif

    if (sta(js)%verifyrs == 'y') then
      ! Check if radiosonde is in verify list
      if (.not. any(nint(zstid) == nverifysonde(:))) cycle loopstat
    endif
 
    if ((sta(js)%obsrange)) then
      ! Limit statistics to observed values in the region from lowerrange to upperrange
      zobsval=rfbk(jd,idval)
      if (zobsval/=rindef .and.  & 
       & (zobsval<sta(js)%lowerrange.or.zobsval>=sta(js)%upperrange)) cycle loopstat
    endif
 
 
    if ((sta(js)%vmin/=-abs(rindef)).and.(sta(js)%vmax/=abs(rindef))) then
      if (sta(js)%coorditem==0) then  
        !the default bin index is the vertcoord itself
        zpre=rfbk(jd,idpre)
      else
        ! the binning is according to parameter sta(js)%coorditem
        iitm=sta(js)%coorditem
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real) then
          zpre=rfbk(jd,iitmloc)
        elseif ((iitmloc>nbfbk_real).and. &
                (iitmloc<=nbfbk_real+nbfbk_int)) then
          zpre=mfbk(jd,iitmloc)
        elseif ((iitmloc>nbfbk_real+nbfbk_int).and. &
                (iitmloc<=nbfbk_real+nbfbk_int+nvirtual)) then
          zpre=zvitem(iitmloc)
        else
          call abor1('Error updsoft:coorditem is out of bounds.')
        endif
      endif
      if (abs(zpre)>=0.99*abs(rindef)) cycle loopstat
      if ((zpre.lt.-1000. .or. zpre .ge. 110000.) .and. &
        & (sta(js)%coorditem==0 .or. sta(js)%coorditem==6) .and. &
        & (ityp/=250) ) then
        write(0,*) 'updsoft: pressure problems - data skipped',zpre
        write(0,*) 'updsoft: js,ityp,ipar,iins ',js,ityp,ipar,iins
        cycle loopstat 
      endif
      if (ibufrtyp==206) then
        ! If required for ozone we use layer number, not pressure value
        satpidloop1: do jj=1,isatpnbids
          if (iins==isatpinstrid(jj) .and. &
              zpre >= satplower(jj) .and. zpre < satpupper(jj) .and. &
              (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999)) then
            zpre=real(isatpbin(jj)) 
            exit satpidloop1
          endif
        enddo satpidloop1
      endif
      if ((zpre<sta(js)%vmin).or.(zpre>=sta(js)%vmax)) cycle loopstat
    endif
 
    
    ! Filter with respect to flag spec
    ! determine if time window needs to be restricted (llrestrct_twindow)
    iflagsel_local=sta(js)%flagsel
    if (iflagsel_local >= 21 .and. iflagsel_local<= 33) then
       llrestrct_twindow=.true.
       iflagsel_local=iflagsel_local-20
    else
       llrestrct_twindow=.false.
    endif
    if (iflagsel_local ==1) then        ! filter active obs only --------
      if (lundef) cycle loopstat
      if (.not.lactive) cycle loopstat
    elseif (iflagsel_local ==2) then    ! accept all obs ----------------
      ! all obs selected, no filtering
    elseif (iflagsel_local ==3) then    ! filter not active obs only ----
      if (lundef) cycle loopstat
      if (lactive) cycle loopstat
    elseif (iflagsel_local ==4) then    ! best active wind --------------
      if (lundef) cycle loopstat
      if (.not.lactive) cycle loopstat
    elseif (sta(js)%flagsel==5) then    ! used obs ----------------------
      if (lundef) cycle loopstat
      if (lpassive) cycle loopstat      ! avoid varbc passive channels
      if (.not.(lactive.and..not.lrejected)) cycle loopstat
    elseif (iflagsel_local ==6) then    ! varqc-rejected obs ------------
      if (lundef) cycle loopstat
      if (.not.(lactive.and.lrejected)) cycle loopstat
    elseif (iflagsel_local ==7) then    ! blacklisted obs ---------------
      if (lundef) cycle loopstat
      if (.not.lbklisted) cycle loopstat
    elseif (iflagsel_local ==8) then    ! failed obs --------------------
      if (lundef) cycle loopstat
      if (.not.(lrejected.and..not.lbklisted)) cycle loopstat
    elseif (iflagsel_local ==9) then    ! obs that passed fg check --------
      if (lundef) cycle loopstat
      if (lpassive) cycle loopstat      ! avoid varbc passive channels
      if (mfbk(jd,idflg)==nindef) cycle loopstat
      iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
      lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                & btest(iflag,31-(24+3)))) .or. &
               (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                  ibits(iflag,31-(24+3),2)==3) )
      if (mfbk(jd,idevt)==nindef) cycle loopstat
      lnotvcons = btest(mfbk(jd,idevt),31-9)
      lfgrejected = lrejected .and. (lfgqcflagged .or. lnotvcons)
      if (lfgrejected) cycle loopstat
    elseif (iflagsel_local ==10) then   ! all non rejected obs ----------
      if (lundef) cycle loopstat
      if (lrejected) cycle loopstat
      if (lpassive) cycle loopstat      ! avoid varbc passive channels
    elseif (iflagsel_local ==11) then   ! only varbc passive channels ---
      if (lundef) cycle loopstat
      if (.not.(lactive.and.lpassive)) cycle loopstat
    elseif (iflagsel_local ==12) then   ! only good reo3 data
      if (lundef) cycle loopstat        ! i.e., quality_retrieval@reo3==0
      if (rfbk(jd,ireo3qc)/=0.) cycle loopstat
    elseif (iflagsel_local ==13) then   ! data failed fg check but
      if (lundef) cycle loopstat        !      is not blacklisted
      if (lpassive) cycle loopstat      ! avoid varbc passive channels
      if (lbklisted) cycle loopstat     ! avoid blacklisted data
      if (mfbk(jd,idflg)==nindef) cycle loopstat
      iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
      lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                & btest(iflag,31-(24+3)))) .or. &
               (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                  ibits(iflag,31-(24+3),2)==3) )
      if (mfbk(jd,idevt)==nindef) cycle loopstat
      lfgrejected = lrejected .and. lfgqcflagged
      if (.not.lfgrejected) cycle loopstat
    endif

    ! Filter with respect to time window, if applicable
    if (llrestrct_twindow) then
      ltimok=.true.
      if ((ihhmm < 300  .and. ihhmm>= 130 ) .or. & ! beyond +1h30 for 00 UTC
        & (ihhmm < 900  .and. ihhmm>= 730 ) .or. & ! beyond +1h30 for 06 UTC
        & (ihhmm < 1500 .and. ihhmm>= 1330) .or. & ! beyond +1h30 for 12 UTC
        & (ihhmm < 2100 .and. ihhmm>= 1930) .or. & ! beyond +1h30 for 18 UTC
        & (ihhmm >=300  .and. ihhmm<  430 ) .or. & ! beyond -1h30 for 00 UTC
        & (ihhmm >=900  .and. ihhmm<  1030) .or. & ! beyond -1h30 for 06 UTC
        & (ihhmm >=1500 .and. ihhmm<  1630) .or. & ! beyond -1h30 for 12 UTC
        & (ihhmm >=2100 .and. ihhmm<  2230)) then  ! beyond -1h30 for 18 UTC
        ltimok=.false.
      endif
      if (.not.(ltimok)) cycle loopstat
    endif

    ! Filter with respect to type, param, inst spec
    ltypok=.false. 
    if (sta(js)%typ(1)==999.) then
      ltypok=.true.
    else
      type_loop:do jj=1,sta(js)%nbtyp
        if (ityp==sta(js)%typ(jj)) then
          ltypok=.true.
          exit type_loop
        endif
      enddo type_loop
      if (.not.ltypok) cycle loopstat
    endif

    !
    lparok=.false.
    if (sta(js)%par(1)==999.) then
      lparok=.true.
    else
      param_loop:do jj=1,sta(js)%nbpar
        if (ipar==sta(js)%par(jj)) then
          lparok=.true.
          exit param_loop
        endif
      enddo param_loop
      if (.not.lparok) cycle loopstat
    endif

    !
    linstok=.false.
    if (sta(js)%instrum(1)==999.) then
      linstok=.true.
    else
      instr_loop:do jj=1,sta(js)%nbins
        if (iins==sta(js)%instrum(jj)) linstok=.true.
      enddo instr_loop
      if (.not.linstok) cycle loopstat
    endif

    !
    if (sta(js)%nbstreams==0) then
      lstreamok=.true.
    else
      lstreamok=.false.
      istream=mfbk(jd,idatastream)
      stream_loop:do jj=1,sta(js)%nbstreams
        if (istream==sta(js)%streams(jj)) lstreamok=.true.
      enddo stream_loop
      if (.not.lstreamok) cycle loopstat
    endif

    ! Wildcard instrument code treatment : instantiate wildcard to
    !   current instrument (remark: this technique will only work for instruments,
    !   because at this point in the code we known all other statspecs match)
    if (lwildcarded) cycle loopstat   ! A datum must not set more than one wildcard.
    if ( (.not.linstok) .and. (sta(js)%instrum(1)==888.) ) then
      sta(js)%instrum(1)=iins
      cstr='??? '
      do jj=1,size(iinstcode)
        if (iinstcode(jj)==iins) cstr=cinstname(jj)
      enddo
      print*,'statsoft: datum=',jd,' sets softstat ',js, &
             ' to instrument ',iins,' meaning=',trim(cstr)
      linstok=.true.
    endif

    if (.not.linstok) cycle loopstat
    if (sta(js)%iswild) lwildcarded=.true.

    ! Check for quality indicator range for SATOB winds if requested

    if (trim(ctovsornot)=='satob') then
      if (sta(js)%qi1limits(1) /= 0. .or. sta(js)%qi1limits(2) /= 100.) then
        zqi1lim=rfbk(jd,iqi1)
        if (iqi1 == nindef .or. zqi1lim==rindef .or.  &
         &  zqi1lim> sta(js)%qi1limits(2) .or. &
         & (zqi1lim<=sta(js)%qi1limits(1) .and. sta(js)%qi1limits(1)>0.)) cycle
      endif
      if (sta(js)%qi3limits(1) /= 0. .or. sta(js)%qi3limits(2) /= 100.) then
        zqi3lim=rfbk(jd,iqi3)
        if (iqi3 == nindef .or. zqi3lim==rindef .or.  &
         &  zqi3lim>sta(js)%qi3limits(2) .or. &
         & (zqi3lim<sta(js)%qi3limits(1) .and. sta(js)%qi3limits(1)>0.)) cycle
      endif
    endif
    
    ! Check for percentage of clear pixels for GEOS radiances if requested

    if (llgeos) then
      if (sta(js)%pclear(1) /= 0. .or. sta(js)%pclear(2) /= 100.) then
        zpclear=rfbk(jd,ipclear)
        if (ipclear==nindef .or. zpclear==rindef .or. &
         &  zpclear> sta(js)%pclear(2) .or. &
         & (zpclear<=sta(js)%pclear(1) .and. sta(js)%pclear(1)>0.)) cycle
      endif
    endif
    




         ! The data has been selected. Prepare for wind processing.
  
    lwind=(sta(js)%ispeed.or.sta(js)%idirec.or.sta(js)%isvect)
    if (lwind) then
      ! prepare for wind processing:
      ! find the other wind component (if not found, abort)
      ! assuming U comes before V  except for scatterometer winds in ODB  !!!
      j2=jd
      if (llbufr.and.ipar==11003.and.rfbk(min(jd+1,nbdata),idtyp)==11004 .or. &
       &  .not.llbufr.and.ipar==3.and.rfbk(min(jd+1,nbdata),idtyp)==4) j2=jd+1
      if (llbufr.and.ipar==11004.and.rfbk(max(jd-1,1)     ,idtyp)==11003 .or. &
       &  .not.llbufr.and.ipar==4.and.rfbk(max(jd-1,1),idtyp)==3) j2=jd-1
      if (llbufr.and.ipar==11192.and.rfbk(min(jd+1,nbdata),idtyp)==11193 .or. &
       &  .not.llbufr.and.ipar==41.and.rfbk(min(jd+1,nbdata),idtyp)==42) j2=jd+1
      if (llbufr.and.ipar==11193.and.rfbk(max(jd-1,1)     ,idtyp)==11192 .or. &
       &  .not.llbufr.and.ipar==42.and.rfbk(max(jd-1,1),   idtyp)==41) j2=jd-1
      if (.not.llbufr.and.ipar==125.and.rfbk(min(jd+1,nbdata),idtyp)==124) j2=jd+1
      if (.not.llbufr.and.ipar==124.and.rfbk(max(jd-1,1),idtyp)==125) j2=jd-1
      j2=min(max(1,j2),nbdata)  ! security
      if (j2==jd) then
        print*,'updsoft error: wind vector processing was requested'
        print*,'               but V does not follow U.'
        print*,'updsoft statindex=',js,' typ=',ityp
        print*,'ipar, rfbk(min(jd+1,nbdata),idtyp)',ipar, rfbk(min(jd+1,nbdata),idtyp)
        print*,'ipar, rfbk(max(jd-1,1),idtyp)',ipar, rfbk(max(jd-1,1),idtyp)
        print*,'llbufr,nbdata,j2,jd ',llbufr,nbdata,j2,jd
        call abor1('updsoft: Error - V does not follow U')
      endif
    endif

         !Generate the virtual items.

    zvitem(:)=rindef
    zvitem2(:)=rindef    ! Security

    ! iubfg=background departure against un-bias-corrected observation
    if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,ibcor)/=rindef)) then
      zvitem(iubfg)=rfbk(jd,ifgdp)+rfbk(jd,ibcor)
      if (lwind) zvitem2(iubfg)=rfbk(j2,ifgdp)+rfbk(j2,ibcor)
    endif

    ! iwind=observed wind speed (same for both components !)
    if (lwind) then
      zvitem(iwind)=sqrt(rfbk(jd,idval)**2+rfbk(j2,idval)**2)
      zvitem2(iwind)=sqrt(rfbk(jd,idval)**2+rfbk(j2,idval)**2)
    endif

    if (.not.(lslimsql.or.lera40)) then
      ! inccv=incremental convergence in 1st inner loop
      ! done only for large enough increments
      !  Encoding precision for bufr feedback was on 990323:
      !  0.1K, 0.1m/s, 1%RH, .1hPa, q<1.e-5kg/kg, gz<1m2s-2
      if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,il1dp)/=rindef).and. &
          (rfbk(jd,ih1dp)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
        zlowinc=(rfbk(jd,ifgdp)-rfbk(jd,il1dp))  ! lores increment 1
        if ((rfbk(jd,iober)>0.).and.(zlowinc>rfbk(jd,iober)/5.)) then
          zvitem(inccv)=(rfbk(jd,ifgdp)-rfbk(jd,ih1dp))/zlowinc
        endif
      endif
  
      if (lwind) then
        if ((rfbk(j2,ifgdp)/=rindef).and.(rfbk(j2,il1dp)/=rindef).and. &
          (rfbk(j2,ih1dp)/=rindef).and.(rfbk(j2,iober)/=rindef)) then
          zlowinc=(rfbk(j2,ifgdp)-rfbk(j2,il1dp))  ! lores increment 1
          if ((rfbk(j2,iober)>0.).and.(zlowinc>rfbk(j2,iober)/5.)) then
            zvitem2(inccv)=(rfbk(j2,ifgdp)-rfbk(j2,ih1dp))/zlowinc
          endif
        endif
      endif
    endif

    ! ibent=Bennett's diagnostic i.e. normalised bg departure
    if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,ifger)/=rindef).and. &
        (rfbk(jd,iober)/=rindef)) then
      if (min(rfbk(jd,ifger),rfbk(jd,iober))>abs(rfbk(jd,ifgdp))/10000.) then
        zvitem(ibent)=rfbk(jd,ifgdp)/sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
      endif
      if (lwind) then
        if (lwind.and.(rfbk(j2,ifgdp)/=rindef).and. &
            min(rfbk(jd,ifger),rfbk(jd,iober))>abs(rfbk(j2,ifgdp))/10000.) then
         zvitem2(ibent)=rfbk(j2,ifgdp)/sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
        endif
      endif
    endif

    ! iafit=normalised analysis fit i.e. an departure div by sigma-o
    if ((rfbk(jd,iandp)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
      if (rfbk(jd,iober)>abs(rfbk(jd,iandp))/10000.) then
        zvitem(iafit)=rfbk(jd,iandp)/rfbk(jd,iober)
        if (lwind) then
          if (rfbk(j2,iandp)/=rindef) then 
            zvitem2(iafit)=rfbk(j2,iandp)/rfbk(jd,iober)
          endif
        endif
      endif
    endif


    ! ihbhr=sqrt(HBH+R), i.e.   sqrt(sigma_b2 + sigma_o2)
    if (rfbk(jd,ifger)/=rindef.and.rfbk(jd,iober)/=rindef) then
      zvitem(ihbhr)=sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
      if (lwind) then
        zvitem2(ihbhr)=sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
      endif
    endif

    ! ibfit=normalised background fit i.e. bg departure div by sigma-o
    if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
      if (rfbk(jd,iober)>abs(rfbk(jd,ifgdp))/10000.) then
        zvitem(ibfit)=rfbk(jd,ifgdp)/rfbk(jd,iober)
        if (lwind) then
          if (rfbk(j2,ifgdp)/=rindef) then 
            zvitem2(ibfit)=rfbk(j2,ifgdp)/rfbk(jd,iober)
          endif
        endif
      endif
    endif

    ! iarfit=relative analysis fit i.e. an departure div by an
    if ((rfbk(jd,iandp)/=rindef).and.(rfbk(jd,idval)/=rindef)) then
      if (abs(rfbk(jd,iandp)-rfbk(jd,idval))>abs(rfbk(jd,iandp))/10000.) then
        zvitem(iarfit)=rfbk(jd,iandp)/(abs(rfbk(jd,iandp)-rfbk(jd,idval))+zeps)
      endif
!     if (lwind .and. rfbk(j2,iandp)/=rindef) then
!       if (abs(rfbk(j2,iandp)-rfbk(j2,idval))>abs(rfbk(j2,iandp))/10000.) then
!         zvitem2(iarfit)=rfbk(j2,iandp)/(rfbk(j2,iandp)-rfbk(j2,idval))
!       endif
!     endif
    endif

    ! ibrfit=relative background fit i.e. bg departure div by bg
    if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,idval)/=rindef)) then
      if (abs(rfbk(jd,ifgdp)-rfbk(jd,idval))>abs(rfbk(jd,ifgdp))/10000.) then
        zvitem(ibrfit)=rfbk(jd,ifgdp)/(abs(rfbk(jd,ifgdp)-rfbk(jd,idval))+zeps)
      endif
!     if (lwind .and. rfbk(j2,ifgdp)/=rindef) then
!       if (abs(rfbk(j2,ifgdp)-rfbk(j2,idval))>abs(rfbk(j2,ifgdp))/10000.) then
!         zvitem2(ibrfit)=rfbk(j2,ifgdp)/(rfbk(j2,ifgdp)-rfbk(j2,idval))
!       endif
!     endif
    endif

    ! isigoest=estimated observation std. error
    ! isigbest=estimated background  std. error
    ! isigaest=estimated analysis    std. error
    if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,iandp)/=rindef)) then
      zvitem(isigoest)=rfbk(jd,iandp)*rfbk(jd,ifgdp)
      zvitem(isigbest)=(rfbk(jd,ifgdp)-rfbk(jd,iandp))*rfbk(jd,ifgdp)
      zvitem(isigaest)=(rfbk(jd,ifgdp)-rfbk(jd,iandp))*rfbk(jd,iandp)

      ! irsigoest=estimated relative observation std. error
      ! irsigbest=estimated relative background  std. error
      ! irsigaest=estimated relative analysis    std. error
      if (rfbk(jd,idval)/=rindef) then
        if (abs(rfbk(jd,idval))>abs(zvitem(isigoest))/10000.) &
          zvitem(irsigoest)=zvitem(isigoest)/(rfbk(jd,idval)**2+zeps)
        if (abs(rfbk(jd,ifgdp)-rfbk(jd,idval))>abs(zvitem(isigbest))/10000.) &
          zvitem(irsigbest)=zvitem(isigbest)/((rfbk(jd,ifgdp)-rfbk(jd,idval))**2+zeps)
        if (abs(rfbk(jd,iandp)-rfbk(jd,idval))>abs(zvitem(isigaest))/10000.) &
          zvitem(irsigaest)=zvitem(isigaest)/((rfbk(jd,iandp)-rfbk(jd,idval))**2+zeps)
      endif
    endif


    if (sta(js)%irhum) then

      if ((llbufr.and.(ityp.ge.101 .and. ityp .le.106)) .or. &
     &    (.not.llbufr.and.(ityp.ge.35.and.ityp.le.40.or.ityp.eq.135))) then
        if ((llbufr.and.ipar.eq.13001).or.(.not.llbufr.and.ipar.eq.7) &
       &    .and. rfbk(jd,idval)/=rindef .and. &
       &    rfbk(jd,ifgdp)/=rindef .and. rfbk(jd,iandp)/=rindef) then
  
          ii=mod(ii,2)+1
          zq(ii)%itype=ityp 
          zq(ii)%pres=rfbk(jd,idpre)
          zq(ii)%alat=rfbk(jd,irlat)
          zq(ii)%alon=rfbk(jd,irlon)
          zq(ii)%dval=rfbk(jd,idval) 
          zq(ii)%fgdp=rfbk(jd,ifgdp) 
          zq(ii)%andp=rfbk(jd,iandp) 
  
          do jt=1,2
            if (ityp.eq.zt(jt)%itype .and. zq(ii)%pres.eq.zt(jt)%pres .and. &
         &  zq(ii)%alat.eq.zt(jt)%alat  .and. zq(ii)%alon.eq.zt(jt)%alon) then

              zfgtemp=zt(jt)%dval-zt(jt)%fgdp
              zantemp=zt(jt)%dval-zt(jt)%andp
              zfghumi=zq(ii)%dval-zq(ii)%fgdp
              zanhumi=zq(ii)%dval-zq(ii)%andp
              zobrhum=relhum(zq(ii)%dval,zt(jt)%dval,zt(jt)%pres)
              zfgrhum=relhum(zfghumi,zfgtemp,zt(jt)%pres)
              zanrhum=relhum(zanhumi,zantemp,zt(jt)%pres)
              zrhum(idval)=zobrhum
              zrhum(ifgdp)=zobrhum-zfgrhum
              zrhum(iandp)=zobrhum-zanrhum

              exit

            endif
          enddo
  
        elseif ((llbufr.and.ipar.eq.12001).or.(.not.llbufr.and.ipar.eq.2) &
       &        .and. rfbk(jd,idval)/=rindef .and. &
       &        rfbk(jd,ifgdp)/=rindef .and. rfbk(jd,iandp)/=rindef) then
  
          ij=mod(ij,2)+1
          zt(ij)%itype=ityp 
          zt(ij)%pres=rfbk(jd,idpre)
          zt(ij)%alat=rfbk(jd,irlat)
          zt(ij)%alon=rfbk(jd,irlon)
          zt(ij)%dval=rfbk(jd,idval) 
          zt(ij)%fgdp=rfbk(jd,ifgdp) 
          zt(ij)%andp=rfbk(jd,iandp) 
  
          do jq=1,2
            if (ityp.eq.zq(jq)%itype .and. zt(ij)%pres.eq.zq(jq)%pres .and. &
         &  zt(ij)%alat .eq.zq(jq)%alat  .and. zt(ij)%alon.eq.zq(jq)%alon) then
  
              zfgtemp=zt(ij)%dval-zt(ij)%fgdp
              zantemp=zt(ij)%dval-zt(ij)%andp
              zfghumi=zq(jq)%dval-zq(jq)%fgdp
              zanhumi=zq(jq)%dval-zq(jq)%andp
              zobrhum=relhum(zq(jq)%dval,zt(ij)%dval,zt(ij)%pres)
              zfgrhum=relhum(zfghumi,zfgtemp,zt(ij)%pres)
              zanrhum=relhum(zanhumi,zantemp,zt(ij)%pres)
              zrhum(idval)=zobrhum
              zrhum(ifgdp)=zobrhum-zfgrhum
              zrhum(iandp)=zobrhum-zanrhum

              exit
  
            endif
          enddo
  
        endif
      endif

    endif

    if (lwrbufrtypes.and..not.llbufr) then
      ibufrtyp=iodb2bufrtyp(ityp)
      ibufrpar=sta(js)%bufrpar(1)
     else
      ibufrtyp=ityp
      ibufrpar=ipar
    endif


    if (sta(js)%kind==1) then

      ! ---- Update classic rms plot stats. ---------------------------

      ! First, locate pressure bin if nbbin=0, otherwise set bin index 
      if (sta(js)%nbbin==0) then  !find pressure bin defined by zrmstop/zrmsbot
        ibin=nindef
        zpre=rfbk(jd,idpre)
        if (zpre.lt.-1000. .or. zpre.gt. 109999. ) then
          write(0,*) 'updsoft: pressure problems',zpre
          write(0,*) 'updsoft: js,ityp,ipar,iins ',js,ityp,ipar,iins
          cycle loopstat
        endif
        if (zpre==rindef) call abor1('updsoft:undefined data pressure')
        zpre=zpre/100. 
        do jp=1,inpress
          ! the inequalitites are chosen to reproduce the rmsstat behaviour
          if ( (zpre>=zrmstop(jp)).and.(zpre<zrmsbot(jp)) ) ibin=jp
        enddo
        if (ibin==nindef) call abor1('updsoft:cannot locate pressure bin')
        if (iverb>2) print*,'updsoft:data ',jd,' selected at p=',zrmspress(ibin)
      else 
        if (sta(js)%coorditem==0) then  
          !the default bin index is the vertcoord itself i.e. the channel index
          llairs=.false.
          if  (iins==78411) then
            llairs=.true.
          endif
          if (llairs) then
            iairschan=int(rfbk(jd,idpre))
            if (iairschan.lt.1 .or. iairschan.gt.iairsarraysize) then
              print*,'upsoft: iairschan: ',iairschan
              call abor1('upsoft: unacceptable AIRS channel number')
            else
              ibin=mairsindex(iairschan)
              if (ibin.lt.0) then
                print*,'upsoft: AIRS channel ',iairschan, &
                 'not expected '
                call abor1('upsoft: unexpected AIRS channel number')
              endif
            endif
          else

            zpre=rfbk(jd,idpre)
            if (ibufrtyp==206) then
              ! If required for ozone we write layer number, not pressure value
              ilayer=0   ! default 
              satpidloop2: do jj=1,isatpnbids
                if (iins==isatpinstrid(jj) .and. &
                    zpre >= satplower(jj) .and. zpre < satpupper(jj) .and. &
                    (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999)) then
                  ilayer=isatpbin(jj) 
                  exit satpidloop2
                endif
              enddo satpidloop2
              ibin=ilayer
            else
              ibin=int(zpre)
            endif

          endif
        else
          ! the binning is according to parameter sta(js)%coorditem
          iitm=sta(js)%coorditem
          iitmloc=ifbkloc(iitm)
          if (iitmloc<=nbfbk_real) then
            zpre=rfbk(jd,iitmloc)
          elseif ((iitmloc>nbfbk_real).and. &
                  (iitmloc<=nbfbk_real+nbfbk_int)) then
            zpre=mfbk(jd,iitmloc)
          elseif ((iitmloc>nbfbk_real+nbfbk_int).and. &
                  (iitmloc<=nbfbk_real+nbfbk_int+nvirtual)) then
            zpre=zvitem(iitmloc)
          else
            call abor1('Error updsoft:coorditem is out of bounds.')
          endif
          zreal=(zpre-sta(js)%refval)/sta(js)%sizebin
          ibin=floor(zreal) + 1

        endif
        ibin=max(1,min(ibin,sta(js)%nbbin))    ! extremal bins catch outsiders 
      endif
      ibin2=1 
      if (sta(js)%coorditem2 .ne. 0) then
        ! the binning is according to parameter sta(js)%coorditem2
        iitm=sta(js)%coorditem2
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real) then
          zpre=rfbk(jd,iitmloc)
        elseif ((iitmloc>nbfbk_real).and. &
                (iitmloc<=nbfbk_real+nbfbk_int)) then
          zpre=mfbk(jd,iitmloc)
        elseif ((iitmloc>nbfbk_real+nbfbk_int).and. &
                (iitmloc<=nbfbk_real+nbfbk_int+nvirtual)) then
          zpre=zvitem(iitmloc)
        else
          call abor1('Error updsoft:coorditem2 is out of bounds.')
        endif
        zreal=(zpre-sta(js)%refval2)/sta(js)%sizebin2
        ibin2=floor(zreal) + 1
        ibin2=max(1,min(ibin2,sta(js)%nbbin2))    ! extremal bins catch outsiders 
      endif
      ibin3=1
      if (sta(js)%nbbin3/=0) then  
        if (sta(js)%coorditem3==0) then  
          !the default bin index is the vertcoord itself i.e. the channel index
          llairs=.false.
          if  (iins==78411) then
            llairs=.true.
          endif
          if (llairs) then
            iairschan=int(rfbk(jd,idpre))
            if (iairschan.lt.1 .or. iairschan.gt.iairsarraysize) then
              print*,'upsoft: iairschan: ',iairschan
              call abor1('upsoft: unacceptable AIRS channel number')
            else
              ibin3=mairsindex(iairschan)-loffset(js)
              if (ibin3.lt.0) then
                print*,'upsoft: ibin3, AIRS channel, index, loffset ', ibin3, iairschan,mairsindex(iairschan),loffset(js), &
                 'not expected '
                call abor1('upsoft: unexpected AIRS channel number')
              endif
            endif
          else
            zpre=rfbk(jd,idpre)
            if (ibufrtyp==206) then
              ! For ozone we write layer number, not pressure value
              ilayer=0   ! default 
              satpidloop3: do jj=1,isatpnbids
                if (iins==isatpinstrid(jj) .and. &
                    zpre >= satplower(jj) .and. zpre < satpupper(jj) .and. &
                    (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999)) then
                  ilayer=isatpbin(jj) 
                  exit satpidloop3
                endif
              enddo satpidloop3
              ibin3=ilayer-loffset(js)
            else
              ibin3=int(zpre)-loffset(js)
            endif
          endif
        else
          ! the binning is according to parameter sta(js)%coorditem3
          iitm=sta(js)%coorditem3
          iitmloc=ifbkloc(iitm)
          if (iitmloc<=nbfbk_real) then
            zpre=rfbk(jd,iitmloc)
          elseif ((iitmloc>nbfbk_real).and. &
                  (iitmloc<=nbfbk_real+nbfbk_int)) then
            zpre=mfbk(jd,iitmloc)
          elseif ((iitmloc>nbfbk_real+nbfbk_int).and. &
                  (iitmloc<=nbfbk_real+nbfbk_int+nvirtual)) then
            zpre=zvitem(iitmloc)
          else
            call abor1('Error updsoft:coorditem is out of bounds.')
          endif
          zreal=(zpre-sta(js)%refval3)/sta(js)%sizebin3
          ibin3=floor(zreal) + 1

        endif
        ibin3=max(1,min(ibin3,sta(js)%nbbin3))    ! extremal bins catch outsiders 
      endif

      ! Then, update the statistics arrays.
      loopitem1: do ji=1,sta(js)%nbitm

        ! Get the item value
        iitm=sta(js)%itm(ji)
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real+nbfbk_int) then
          if (sta(js)%irhum) then
            zitem=zrhum(iitmloc)
          else
            zitem=rfbk(jd,iitmloc)
            if (lwind) zitem2=rfbk(j2,iitmloc)
          endif
        else
          zitem=zvitem(iitmloc)
          if (lwind) zitem2=zvitem2(iitmloc)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem1     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%itm(ji), &
                        rfbk(jd,idval),zitem, &
                        rfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if (zitem/=rindef) then
          sta(js)%stat(ibin,ibin2,ibin3,ji,idxmin)=min(sta(js)%stat(ibin,ibin2,ibin3,ji,idxmin),zitem)
          sta(js)%stat(ibin,ibin2,ibin3,ji,idxmax)=max(sta(js)%stat(ibin,ibin2,ibin3,ji,idxmax),zitem)
          sta(js)%stat(ibin,ibin2,ibin3,ji,idxavg)=sta(js)%stat(ibin,ibin2,ibin3,ji,idxavg)+zitem
          sta(js)%stat(ibin,ibin2,ibin3,ji,idxrms)=sta(js)%stat(ibin,ibin2,ibin3,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,ibin2,ibin3,ji)=sta(js)%pop(ibin,ibin2,ibin3,ji)+1
        endif
      enddo loopitem1

    elseif (sta(js)%kind==2) then

           ! ---- Update classic histogram plot stats. ------------------

      loddbin=.false.
      if (mod(sta(js)%nbbin,2)==1) loddbin=.true.
      loopitem2 : do ji=1,sta(js)%nbitm

        ! Get the item value
        iitm=sta(js)%itm(ji)
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real+nbfbk_int) then
          if (sta(js)%irhum) then
            zitem=zrhum(iitmloc)
          else
            zitem=rfbk(jd,iitmloc)
            if (lwind) zitem2=rfbk(j2,iitmloc)
          endif
        else
          zitem=zvitem(iitmloc)
          if (lwind) zitem2=zvitem2(iitmloc)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem2     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%itm(ji), &
                        rfbk(jd,idval),zitem, &
                        rfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if (zitem/=rindef) then
          ! First, locate histogram bin using magic formulae
          if (loddbin) then    ! odd number of bins: one is around the centre
            zreal=(zitem-sta(js)%refval)/sta(js)%sizebin + 0.5
            ibin=floor(zreal) + (sta(js)%nbbin+1)/2
          else                 ! even number : two have the centre for boundary
            zreal=(zitem-sta(js)%refval)/sta(js)%sizebin
            ibin=floor(zreal) + sta(js)%nbbin/2 + 1
          endif
          ibin=min(ibin,sta(js)%nbbin)
          ibin=max(ibin,1)
          ! Then, update statistics (the real ones don't care for the binning)
          sta(js)%stat(1,1,1,ji,idxmin)=min(sta(js)%stat(1,1,1,ji,idxmin),zitem)
          sta(js)%stat(1,1,1,ji,idxmax)=max(sta(js)%stat(1,1,1,ji,idxmax),zitem)
          sta(js)%stat(1,1,1,ji,idxavg)=sta(js)%stat(1,1,1,ji,idxavg)+zitem
          sta(js)%stat(1,1,1,ji,idxrms)=sta(js)%stat(1,1,1,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,1,1,ji)=sta(js)%pop(ibin,1,1,ji)+1
        endif
      enddo loopitem2

    elseif (sta(js)%kind==3) then

     ! ----- Update simple usage chart. ---------------------------

!      call updsoftuse(jd,j2,js,lundef,lactive,lrejected,lpassive,lbklisted, &
!                      zvitem,zvitem2)
      loopitem : do ji=1,sta(js)%nbitm
        ! Get the item value
        iitm=sta(js)%itm(ji)
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real+nbfbk_int) then
          if (sta(js)%irhum) then
            zitem=zrhum(iitmloc)
          else
            zitem=rfbk(jd,iitmloc)
            if (lwind) zitem2=rfbk(j2,iitmloc)
          endif
        else
          zitem=zvitem(iitmloc)
          if (lwind) zitem2=zvitem2(iitmloc)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%itm(ji), &
                        rfbk(jd,idval),zitem, &
                        rfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if ((zitem/=rindef).and..not.lundef) then
          sta(js)%stat(1,1,1,ji,idxmin)=min(sta(js)%stat(1,1,1,ji,idxmin),zitem)
          sta(js)%stat(1,1,1,ji,idxmax)=max(sta(js)%stat(1,1,1,ji,idxmax),zitem)
          sta(js)%stat(1,1,1,ji,idxavg)=sta(js)%stat(1,1,1,ji,idxavg)+zitem
          sta(js)%stat(1,1,1,ji,idxrms)=sta(js)%stat(1,1,1,ji,idxrms)+zitem**2
          if (lactive.and..not.lrejected) then
            sta(js)%stat(2,1,1,ji,idxmin)=min(sta(js)%stat(2,1,1,ji,idxmin),zitem)
            sta(js)%stat(2,1,1,ji,idxmax)=max(sta(js)%stat(2,1,1,ji,idxmax),zitem)
            sta(js)%stat(2,1,1,ji,idxavg)=sta(js)%stat(2,1,1,ji,idxavg)+zitem
            sta(js)%stat(2,1,1,ji,idxrms)=sta(js)%stat(2,1,1,ji,idxrms)+zitem**2
          endif
          sta(js)%pop(idxtot,1,1,ji)=sta(js)%pop(idxtot,1,1,ji)+1
          if(lpassive)     sta(js)%pop(idxpas,1,1,ji)=sta(js)%pop(idxpas,1,1,ji)+1
          if(lbklisted)    sta(js)%pop(idxblk,1,1,ji)=sta(js)%pop(idxblk,1,1,ji)+1
          if (lrejected.and..not.lbklisted) &
                           sta(js)%pop(idxfai,1,1,ji)=sta(js)%pop(idxfai,1,1,ji)+1
          if (lactive.and..not.lrejected) &
                           sta(js)%pop(idxuse,1,1,ji)=sta(js)%pop(idxuse,1,1,ji)+1
          !from>=CY33, scatt wind sols furthest apart are rejected with an evt.depar2big flag
          if (lactive.and.lrejected) then
            if(mfbk(jd,idevt)/=nindef) then
              if(.not.btest(mfbk(jd,idevt),31-20)) &
                           sta(js)%pop(idxvqc,1,1,ji)=sta(js)%pop(idxvqc,1,1,ji)+1
            else
                           sta(js)%pop(idxvqc,1,1,ji)=sta(js)%pop(idxvqc,1,1,ji)+1
            endif
          endif
        endif
      enddo loopitem


    elseif (sta(js)%kind==4) then

     ! ---- Update obs listing file -------------------------------

      ! we can write one or two items.
      ! The lines are prefixed with the statdef index, it is up to the user
      !  to figure out which is which.
      ! The format is : statindex, lat,lon,vertcoord,time,datumstatus,
      !                 valitem1,[valitem2...],statid
      ! The cstatus string tries to explain what happened to the datum.
      cstatus='unknown'
 
      if (.not.lundef) then    ! protect against undefined datum status
        if (lpassive) then
          cstatus='passive'
        else
          if (lbklisted) then
            if (.not.lactive.and.lrejected)      cstatus='blkbad'
            if (.not.lactive.and..not.lrejected) cstatus='blkgood'
          else
            if (lactive.and..not.lrejected) cstatus='used'
            !from>=CY33, scatt wind sols furthest apart are rejected with an evt.depar2big flag
            if (lactive.and.lrejected) then
              if(mfbk(jd,idevt)/=nindef) then
                 if(.not.btest(mfbk(jd,idevt),31-20)) cstatus='rejvarqc'
              else
                 cstatus='rejvarqc'
              endif
            endif
            if (.not.lactive.and.lrejected) then
              cstatus='rej'
              ! further explanation of rejection of non-blaklisted data
              ! using the datum & report events, the most likely is last
              if (mfbk(jd,idevt)/=nindef) then
                if (btest(mfbk(jd,idevt),31-6 )) cstatus='rejbyT'
                if (btest(mfbk(jd,idevt),31-9 )) cstatus='rejvcons'
                if (btest(mfbk(jd,idevt),31-13)) cstatus='rejdupli'
                if (btest(mfbk(jd,idevt),31-17)) cstatus='rejredlv'
                if (btest(mfbk(jd,idevt),31-21)) cstatus='rejfgchk'
                if (btest(mfbk(jd,idevt),31-27)) cstatus='rejRDB'
                if (btest(mfbk(jd,idevt),31-5 )) cstatus='rejrept'
              endif
              if (mfbk(jd,irevt)/=nindef) then
                if (btest(mfbk(jd,irevt),31-23)) cstatus='rejthin'
              endif
            endif
          endif
        endif
      endif
  
      ! print listing, mimicking Metview geopoints
      cfmt='(i3,''#'',f7.2,f8.2,1x,i7,1x,i8,1x,i4.4,'
      do jj=1,sta(js)%nbitm
        cfmt=trim(cfmt)//'1x,f11.3,'
      enddo
      cfmt=trim(cfmt)//'1x,a8,1x,a10)'
      iyyyymmdd1 =mfbk(jd,idate)
      ihhmm1=mfbk(jd,irtim)/100
      zit(:)=0.
      do ji=1,min(sta(js)%nbitm,10)
        iitm=sta(js)%itm(ji)
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real+nbfbk_int) then
          if (sta(js)%irhum) then
            zit(ji)=zrhum(iitmloc)
          else
            zit(ji)=rfbk(jd,iitmloc)
            if (lwind) zitem2=rfbk(j2,iitmloc)
          endif
        else
          zit(ji)=zvitem(iitmloc)
          if (lwind) zitem2=zvitem2(iitmloc)
        endif
      enddo
      write(igeop,cfmt) js, &
             rfbk(jd,irlat),rfbk(jd,irlon),int(rfbk(jd,idpre)), &
             iyyyymmdd1,ihhmm1, &
             (zit(jj),jj=1,min(sta(js)%nbitm,10) ), &
             cstatus,chstid(jd)

    elseif (sta(js)%kind==5) then

           ! ------ Update time profile stats. ---------------------------

      ! This is an histogram of values as a function of time.
      !  refval is the start of the 1st class.
      !  there are nbbin classes, the two extreme ones have width sizebin/2
      !     in order to mimic the 4D-Var timeslotting practice.
      !  Hence the highest class stops at refval+(nbbin-1)*sizebin
      !  Out of range times are taken modulo (nbbin-1)*sizebin 
      !     with respect to refval.
      !  e.g. 6h-4DVar 3-9UTC time slotting: refval=3 sizebin=1 nbbin=6+1=7

      ! First, locate time bin.


      iyear1 =mfbk(jd,idate)/10000
      imon1  =mod(mfbk(jd,idate)/100,100)
      iday1  =mod(mfbk(jd,idate),100)
      ihour1 =mfbk(jd,irtim)/10000
      imin1  =mod(mfbk(jd,irtim)/100,100)
      
      iyear2 =idatecycle/1000000
      imon2  =mod(idatecycle/10000,100)
      iday2  =mod(idatecycle/100,100)
      ihour2 =mod(idatecycle,100)
      imin2  =0
      
      call mindiff(iyear1,imon1,iday1,ihour1,imin1,&
                &iyear2,imon2,iday2,ihour2,imin2,imindiff,iret)
      if(iret /= 0) then
         write(6,*)iyear1,imon1,iday1,ihour1,imin1,&
        &iyear2,imon2,iday2,ihour2,imin2,imindiff,iret
         call abor1('error in mindiff')
      endif

      !!zhour=real(mfbk(jd,irtim)/10000)+real(mod(mfbk(jd,irtim),10000)/100)/60. + &
         !!&  real(mod(mfbk(jd,irtim),100))/3600.
      !!if ((zhour<0.).or.(zhour>24.)) then
        !!print*,'updsoft error: time of obs (hours)=',zhour
        !!call abor1('Error updsoft: impossible observation time.')
      !!endif
      ! time is counted with respect to refval which is the start of 1st bin.
      ! times out of range are taken modulo nbbin*sizebin.
      if (abs(sta(js)%sizebin)<0.1) &
        call abor1('Error updsoft: too small bin size.')
! This yields homogeneous bins
!      ibin=1+int( modulo(zhour-sta(js)%refval, &
!                         sta(js)%sizebin*sta(js)%nbbin)/sta(js)%sizebin )
! This yields half-sized bins on the edges, like the 4D-Var timeslotting
! We shift the time slightly to ensure the slot end is included
      !!zhmod=modulo(zhour-sta(js)%refval-0.0001, &
      !!             (sta(js)%nbbin-1.)*sta(js)%sizebin)
      !!ibin=int(1.5+zhmod/sta(js)%sizebin)
      ibin=int(1.5+(imindiff/60.-sta(js)%refval-0.0001)/sta(js)%sizebin)
  
      if ((ibin<1).or.(ibin>sta(js)%nbbin)) then
        write(0,*) 'Updsoft error:  ibin=',ibin, ' Expected range 1 to',sta(js)%nbbin
        call abor1('Error updsoft: erroneous internal timebin computation.')
      endif
      !
      ! Then, update the statistics arrays.
      loopitem5 : do ji=1,sta(js)%nbitm
        ! Get the item value
        iitm=sta(js)%itm(ji)
        iitmloc=ifbkloc(iitm)
        if (iitmloc<=nbfbk_real+nbfbk_int) then
          if (sta(js)%irhum) then
            zitem=zrhum(iitmloc)
          else
            zitem=rfbk(jd,iitmloc)
            if (lwind) zitem2=rfbk(j2,iitmloc)
          endif
        else
          zitem=zvitem(iitmloc)
          if (lwind) zitem2=zvitem2(iitmloc)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem5     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%itm(ji), &
                        rfbk(jd,idval),zitem, &
                        rfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if (zitem/=rindef) then
          sta(js)%stat(ibin,1,1,ji,idxmin)=min(sta(js)%stat(ibin,1,1,ji,idxmin),zitem)
          sta(js)%stat(ibin,1,1,ji,idxmax)=max(sta(js)%stat(ibin,1,1,ji,idxmax),zitem)
          sta(js)%stat(ibin,1,1,ji,idxavg)=sta(js)%stat(ibin,1,1,ji,idxavg)+zitem
          sta(js)%stat(ibin,1,1,ji,idxrms)=sta(js)%stat(ibin,1,1,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,1,1,ji)=sta(js)%pop(ibin,1,1,ji)+1
        endif
      enddo loopitem5
!
    elseif (sta(js)%kind==6) then

     ! -------- Update autocovariance stats. ------------------------

     ! not implemented yet, sorry (need to store all relevant data
     ! into a quick-access structure to compute covs between all related
     ! couples)

    endif
    
    if (sta(js)%odswrite=='y') then

     ! ---- Update ods style listing file -----------------------------

      ! The format is : statindex, lat,lon,vertcoord,time,datumstatus,
      !                 valitem1,[valitem2...],statid

      iqcstatus=9
 
      if (.not.lundef) then    ! protect against undefined datum status
        if (lpassive) then
          iqcstatus=2
        else
          if (lbklisted) then
            if (.not.lactive.and.lrejected)      iqcstatus=5
            if (.not.lactive.and..not.lrejected) iqcstatus=6
            iqclevel=3
          else
            if (lactive) then
              if (.not.lrejected) iqcstatus=0
              if (     lrejected) iqcstatus=1
            else
              if (lrejected) then
                iqcstatus=3
                ! further explanation of rejection of non-blaklisted data
                ! using the datum & report events, the most likely is last
                !!if (mfbk(jd,idevt)/=nindef) then
                  !!if (btest(mfbk(jd,idevt),31-6 )) cstatus='rejbyT'
                  !!if (btest(mfbk(jd,idevt),31-9 )) cstatus='rejvcons'
                  !!if (btest(mfbk(jd,idevt),31-13)) cstatus='rejdupli'
                  !!if (btest(mfbk(jd,idevt),31-17)) cstatus='rejredlv'
                  !!if (btest(mfbk(jd,idevt),31-21)) cstatus='rejfgchk'
                  !!if (btest(mfbk(jd,idevt),31-27)) cstatus='rejRDB'
                  !!if (btest(mfbk(jd,idevt),31-5 )) cstatus='rejrept'
                !!endif
                !!if (mfbk(jd,irevt)/=nindef) then
                  !!if (btest(mfbk(jd,irevt),31-23)) cstatus='rejthin'
                !!endif
              else
                iqcstatus=4
              endif
            endif
          endif
        endif
      endif

      if (iqcstatus.gt.0) then
        iqclevel=1
      else
        iqclevel=0
      endif
      
      ! print listing, mimicking ods data layout
      iyear1 =mfbk(jd,idate)/10000
      imon1  =mod(mfbk(jd,idate)/100,100)
      iday1  =mod(mfbk(jd,idate),100)
      ihour1 =mfbk(jd,irtim)/10000
      imin1  =mod(mfbk(jd,irtim)/100,100)
      
      iyear2 =idatecycle/1000000
      imon2  =mod(idatecycle/10000,100)
      iday2  =mod(idatecycle/100,100)
      ihour2 =mod(idatecycle,100)
      imin2  =0
      
      call mindiff(iyear1,imon1,iday1,ihour1,imin1,&
                &iyear2,imon2,iday2,ihour2,imin2,imindiff,iret)
      if(iret /= 0) then
         write(6,*)iyear1,imon1,iday1,ihour1,imin1,&
        &iyear2,imon2,iday2,ihour2,imin2,imindiff,iret
         call abor1('error in mindiff')
      endif
      if (iins==99999) then
         itypwrite=ibufrtyp
      else
         itypwrite=iins
      endif
      
      if (.not. (rfbk(jd,irlat)==zodslat .and. rfbk(jd,irlon)==zodslon .and. itypwrite==iodstypwrite .and. imindiff==iodstime)) then
         iuniqueid=iuniqueid+1
         zodslat=rfbk(jd,irlat)
         zodslon=rfbk(jd,irlon)
         iodstypwrite=itypwrite
         iodstime=imindiff
      endif
      if (abs(rfbk(jd,idpre)) .lt. 999999.) then
        iodspres=int(rfbk(jd,idpre))
      else
        iodspres=999999
      endif      
      if (lscatterwrite) then 
 
        ! Determine ENVISAT and NOAA ozone instruments layers based on
        ! definitions specified in the general.cfg file

        ilayer=0   ! default 
        satpidloops: do jj=1,isatpnbids
          if (iins==isatpinstrid(jj) .and. &
              zpre >= satplower(jj) .and. zpre < satpupper(jj) .and. &
              (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999)) then
            ilayer=isatpbin(jj) 
            exit satpidloops
          endif
        enddo satpidloops

    !    iins is 1000000*nint(zsatid)+1000*nint(zsensor)+nint(zmethod)
         imethod=mod(iins,1000)

         if (llreo3 .and. rfbk(jd,isoe)/=rindef) then
           zsolarelev=rfbk(jd,isoe)
         else
           zsolarelev=-9999.
         endif

         if (llgeos .and. rfbk(jd,ipclear)/=rindef) then
           zpercclear=rfbk(jd,ipclear)
         else
           zpercclear=-9999.
         endif

         if (iqcstatus==0 .or. iqcstatus==1) then
            iactive=1
         else
            iactive=0
         endif

         ! fg-rejection determination
         iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
         lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                  & btest(iflag,31-(24+3)))) .or. &
                 (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                    ibits(iflag,31-(24+3),2)==3) )
         if (mfbk(jd,idevt)==nindef) cycle loopstat
         lnotvcons = btest(mfbk(jd,idevt),31-9)
         lfgrejected = lrejected .and. (lfgqcflagged .or. lnotvcons)
         if (lfgrejected) then
           ifgrej=1
         else
           ifgrej=0
         endif

         if (iqcstatus==1) then
           ivarqcrej=1
         else
           ivarqcrej=0
         endif

         !! Get varqc rejection level from sort_fbfile.F90 line 602 or 
         !! similar to lfgqcflagged above -- for now we set
         ivarqclev=0

         if (lbklisted) then
           iblacklist=1
         else
           iblacklist=0
         endif

         if (iqcstatus==0) then
           iused=1
         else
           iused=0
         endif

         !! Integrated ozone density (kg/m^2) are converted to DU
         !if(ibufrpar == 15020) then
         !  zval=rfbk(jd,idval)*46696.
         !else
         !  zval=rfbk(jd,idval)
         !endif
         zfgval=rfbk(jd,idval)-rfbk(jd,ifgdp)
         zanval=rfbk(jd,idval)-rfbk(jd,iandp)

         if (llgeos) then
           zauxval=zpercclear
         elseif (llreo3) then
           zauxval=zsolarelev
         else
           zauxval=-9999.
         endif

         write(iscatterid,'(i9.9,1x,i2.2,1x,i5,1x,i2.2,1x,i10,1x,f7.3,1x,f8.3,1x,f8.2,1x, &
          &   3(E11.5,1x),I2,1x,I5,1x,I2,1x,I5,1x,I3,1x,6(I1,1x))') &
          &   itypwrite,ilayer,ibufrpar,sta(js)%flagsel,idatecycle,rfbk(jd,irlat),rfbk(jd,irlon), &
          &   zauxval, rfbk(jd,idval),zfgval,zanval,  &
          &   -9, -9999, -9, -9999, &
          &   imethod,iactive,ifgrej,ivarqcrej,ivarqclev,iblacklist,iused
      else  ! lodswrite and not lscatterwrite
          write(iodsstyle,'(i5,1x,i5,1x,i10,1x,f6.2,1x,f7.2,1x,I6,1x,I8,1x, &
          &   E11.5,1x,E10.4,1x,E10.4,1x,I1,1x,I1,1x,A10,1x,I3)') &
          &   itypwrite,ibufrpar,iuniqueid,rfbk(jd,irlat),rfbk(jd,irlon), &
          &   iodspres,imindiff, &
          &   rfbk(jd,idval),rfbk(jd,ifgdp),rfbk(jd,iandp), &
          &   iqclevel,iqcstatus,chstid(jd),987
      endif
    else
       ! print *,'No ODS file needed.'
    endif

  enddo loopstat
enddo loopdata

! stop timer
call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
timsoft=timsoft+ztime-ztprev

if (iverb>1) print*,'updsoft: return'
end
    
