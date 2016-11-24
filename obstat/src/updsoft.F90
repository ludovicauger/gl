#ifdef RS6K
@PROCESS NOCHECK
#endif
subroutine updsoft

!              Update soft statistics according to associated filters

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
  ! 20090101 M. Dahoui          Introduction of gridded and scatter statistics computation (kind=8)
  !                             The production of gridded statistics is optional
  !                             For gridded stats are supported :
  !                                 1) High res grids with user defined resolution and grid type
  !                                 2) Low res grids with user defined resolution 
  !                                 3) Low res grids containing FOV dependent statistics
  !                                 4) Low res grids containing statistics according to the solar time
  !                             Statistics are generated according to user defined time step (Default 12)
  !                             Statistics are generated according to the land-sea mask (except for high res grids)
  !                             Statistics are generated according to different standard or user defined flags
  !                             Statistics are generated for standard or user defined diagnostics
  !                             Statistics are genearted according to the orbit mode (Ascending/Descending)
  !                             Statistics can be generated for all data passing this routine (even not defined in the stat.ref)
  ! 20110301 M. Dahoui          Allow the computation of targeted area statistics
  ! 20111101 M. Dahoui          Add support to NPP/CrIS
  ! 20111101 M. Dahoui          Update ODB flags (bitfields) in the context of ODB cleaning: from 38R1
  ! R. El Khatib 17-Apr-2012 Change funcs into obstat_funcs to avoid confusion with odb funcs

use globvar
use obsdata
use statsoft
use bufrcodes
use general
use dataqc
use obstat_funcs

implicit none

integer k1,k2,k3,jd,ityp,ipar,iins,istream,iitm,iitmloc,js,istatus,iflag,ifac
integer jj,ibin,ibin2,ibinfv,ibin3,nbint,nbintsc,jp,ji,j2,ip
integer ihhmm1,iyyyymmdd1,imin1,imin2,ihour1,ihour2,iday1,iday2,ihhmm,itime,ia,iflag_typ,iflag_pos
integer imon1,imon2,iyear1,iyear2,imindiff,idatumevent
integer ii,ij,jq,jt,jf,iairschan,iairsarraysize,imethod,iactive,ifgrej,ivarqcrej,iblacklist,iused,ivarqclev,ilayer, ilayer1
integer iiasichan, iiasiarraysize
integer icrischan, icrisarraysize
integer iqclevel,iqcstatus,iret,ibufrtyp,itypwrite,ibufrpar,iodspre,iflagsel_local,iodspres
integer iinstr, iinstr2, iinstr3
integer ilat, ilon, jlat, jlon, nparams, ixflag, if, ndgl, nbgrlat, nbgrlon, nbhrlat, nbhrlon
integer nblocrlat,nblocrlon, klat, klon
integer nlevs,nlevs_p,nbsurfs
integer ix,iy,ibinx,ibiny 
integer IGsensor,IGsat,nbchan,iflag_offset,maxflag,nextraflags,iff
integer Is, iss, Isurf, Is_all
integer jl, ik, nscans 
integer stime, iorbit, itime_orbit
integer id1, id2, id3, id4, id5, id6
integer irepdata, irepsoft
integer :: ibint(40)
integer, allocatable :: hsrischannel_temp(:), hsrisindex_temp(:)
integer :: hsrismaxch,imaxchan
integer :: maxlevo3=40
real zitem,zitem2,zitemwind,zlowinc,zit(10),zrhum(nbfbk_real+nbfbk_int)
real ztime,zlat,zlon,zpre,zreal,zffm,zhmod,zval,zhour,zstid,zobsval
real zvitem(nbfbk_real+nbfbk_int+1:nbfbk_real+nbfbk_int+nvirtual)  !virtual items
real zvitem2(nbfbk_real+nbfbk_int+1:nbfbk_real+nbfbk_int+nvirtual) !virtual items for other wind component
real zfgtemp,zantemp,zfghumi,zanhumi,zobrhum,zfgrhum,zanrhum,relhum,zeps,zfgval,zanval
real zsolarelev, zqi1lim, zqi3lim, zpclear, zpercclear, zauxval
real zbinx_min, zbiny_min, zbinx_max,zbiny_max,zx,zy,zx2,zy2
real zsun_elevation
real :: zdp
real, save :: zodslat=-999., zodslon=-999.
real, allocatable :: press_top(:), press_bot(:)
real, allocatable :: press_pre(:),dp(:)          ! used to compute o3 integrated ozone (in DU)
real, allocatable :: zlat_pre(:), zlon_pre(:)    ! used to compute o3 integrated ozone (in DU)
real, allocatable :: hsrisfreq_temp(:)

integer, save :: iodstypwrite=-999,iuniqueid=0,iodstime=999999
character(len=8) :: cstatus  ! clear-text status for obs listing
character*100 cfmt,cstr

logical ltypok,lparok,litmok,lpassive,lactive,lrejected,lbklisted,lundef,ltimok,lsurfok,levels_update
logical lfgqcflagged, lnotvcons, lfgrejected
logical linstok,lstreamok,lwind,lbestwind,lwildcarded,llbufr,lsurfaceOK
logical loddbin          ! true if the histogram has an odd number of bins
logical llairs           ! true if it is AIRS data
logical lliasi           ! true if it is IASI data
logical llcris           ! true if it is CrIS data
logical ltypeok(-99:1001)
logical llgeos           ! true if GEOS sql is used
logical llreo3           ! true if REO3 sql is used
logical llrestrct_twindow ! true if time window is restricted to +/- 90 minutes
logical llnumber
logical lscatx, lscaty
logical llpres
logical lextraflags
logical linclude
logical lnodata
logical lselect
logical lchannel
logical, allocatable :: lnextfov(:,:) ! for ozone to compute the column integrated ozone
                                      ! lnextfov is used to avoid to increment the data counts for the same fov
                                      ! as obs within the same layer should be integrated to get values in DU
logical ldu                           ! for ozone to compute the column integrated ozone  (true only for ozone)
logical llocinclude                   ! .true. if the obs point is within the target sites
logical lscatinclude
logical, allocatable :: lupdatecount(:)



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
llreo3= (trim(ctovsornot)=='reo3' .or. trim(ctovsornot)=='resat')

iairsarraysize=size(mairsindex)
iiasiarraysize=size(miasiindex)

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
  ! Get codetype (needed for some decisions making)
  if ( irtyp /= nindef ) then
    ityp=mfbk(jd,irtyp)
  elseif ( ireporttype /= nindef ) then
   loopreport: do jj=1, size(iireporttype)
    if ( mfbk(jd,ireporttype) == iireporttype(jj) ) then
      ityp=reporttype_codetype(jj)
      exit loopreport
    endif
   enddo loopreport
  endif
  ipar=int(rfbk(jd,idtyp))
  if (ityp==nindef) then
    cycle loopdata
  elseif (.not.ltypeok(ityp) .and. .not.lalldata ) then
    cycle loopdata
  endif
  iins=mfbk(jd,irins)
  llairs=(iins==78411 .or. iins==120010000)
  lliasi=(iins==416 .or. iins==110010000 .or. iins==316 .or. iins==110020000)
  llcris=(iins==22427 .or. iins==360010000)
  zlat=rfbk(jd,irlat)
  zlon=rfbk(jd,irlon)
  if (istid/=nindef) then
    if (istid .gt. nbfbk_real) zstid=mfbk(jd,istid)
    if (istid .le. nbfbk_real) zstid=rfbk(jd,istid)
  else
    zstid=rindef
  endif
  ihhmm=mfbk(jd,irtim)/100 ! get time in format hhmm
  if (cobsformat=='USER') then
    lundef=.false.  ! protect against obs that do not have a status
    lactive=(mfbk(jd,idflag_act)==1)
    lpassive=(mfbk(jd,idflag_pas)==1)
    lrejected=(mfbk(jd,idflag_rej)==1)
    lbklisted=(mfbk(jd,idflag_blk)==1) 
  elseif (mfbk(jd,idsta)==nindef) then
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

  if (llbufr.and.(ityp==122.or.ityp==136.or.ityp==137.or.ityp==139.or.ityp==135).or. &
      .not.llbufr.and.(ityp==122.or.ityp==300.or.ityp==301.or.ityp==139.or.ityp==302)) then 
    if (cobsformat=='USER') then
      lbestwind=(mfbk(jd,idflag_datredu)==1)
      lactive=lactive.and.lbestwind
      lrejected=lrejected.or..not.lbestwind
    elseif (mfbk(jd,idevt)/=nindef) then
      idatumevent=mfbk(jd,idevt)
      lbestwind=.not.btest(idatumevent,31-23)

      lactive=lactive.and.lbestwind
      lrejected=lrejected.or..not.lbestwind
   endif
   if (.not.lbestwind) cycle loopdata
  endif

  zrhum(:)=rindef

! Extend the stat array to cope with data non defined in stat.ref 
  if (lalldata) then
    call addstat(jd,ityp,ipar,iins)
  endif


  loopstat : do js=1,insdef

    if (iverb>2) print*,'updsoft: loopstat index js=',js

    if (sta(js)%kind==7) cycle loopstat  ! no processing for pagebreak

    !    Filter the data
    ! First filter stat blocks not matching the datum instrument/reportype
    linstok=.false.
    if ( ireporttype /= nindef ) then
     if (sta(js)%reportype(1)==999) then
       ! All AMVs available 
       linstok=.true.
     else
       if (any(sta(js)%reportype==iins)) then
        linstok=.true.      !! for cases where particular sensors are requested
       elseif (any(ityp==(/88,89,90/)) .and. sta(js)%sensor==999 .and. irins_item/=nindef) then
         ! All AMVs from a particular satellite (all computation methods combined)
         instr_loop1:do jj=1,sta(js)%nbins
           if (int(iins/10000)==int(sta(js)%reportype(jj)/10000)) linstok=.true.
         enddo instr_loop1
       elseif (any(ityp==(/187/)) .or. int(sta(js)%reportype(1)/10000)==25001) then  !ADM Aeolus && Ground Based Radar rain data
         iinstr=int(iins/10000)
         do jj=1, sta(js)%nbins
           iinstr2=int(sta(js)%reportype(jj)/10000)
           iinstr3=sta(js)%reportype(jj)-10000*iinstr2
           if (iinstr3 == 0 .and. iinstr==iinstr2) linstok=.true.
         enddo
       endif
       if (.not.linstok) cycle loopstat
     endif
    else
     if (sta(js)%instrum(1)==999) then
       ! All AMVs available
       linstok=.true.
     elseif (any(ityp==(/88,89,90/)) .and. sta(js)%sensor == 999) then
       ! All AMVs from a particular satellite (all computation methods combined)
       if (int(iins/10000) .gt. 1) then
         iinstr=int(iins/1000)
       else
         iinstr=int(iins/10)
       endif
       instr_loop3:do jj=1,sta(js)%nbins
         if (iinstr==sta(js)%satellite) linstok=.true.
       enddo instr_loop3
       if (.not.linstok) cycle loopstat
     else
       ! AMVs for a selected computation method
       instr_loop4:do jj=1,sta(js)%nbins
         if (iins==sta(js)%instrum(jj)) linstok=.true.
       enddo instr_loop4
       if (.not.linstok) cycle loopstat
     endif
    endif

    ! get longitudes into the range from -180. to 180. 
    if (zlon>180.) zlon=zlon-360.
    zlon=min(zlon,180.)
    zlat=min(zlat,90.)
    zlat=max(zlat,-89.9999)
    ! First check if inside/outside radiosonde mask is used
    if ( sta(js)%kind .ne. 8 ) then  ! no geographical filtering with kind=8 (production of gridded stats)
       if (sta(js)%areanumber == 0) then
         if ((zlat>sta(js)%north).or. (zlat<=sta(js)%south)) cycle loopstat
         if (sta(js)%east>sta(js)%west) then
           if ((zlon>sta(js)%east ).or.(zlon<=sta(js)%west .and. &
             sta(js)%east-sta(js)%west<360.)) then
                cycle loopstat
           endif
         else  ! if the domain spans the dateline, W>E
           if ((zlon<sta(js)%west).and.(zlon>sta(js)%east)) then
                cycle loopstat
           endif
         endif
       elseif (sta(js)%areanumber == 1) then
         if (irsmask(mod(nint(zlon),360)+1,nint(90.-zlat)+1) == 0) cycle loopstat
       elseif(sta(js)%areanumber == 2) then
         if (irsmask(mod(nint(zlon),360)+1,nint(90.-zlat)+1) == 1) cycle loopstat
       else
         call abor1('updsoft: sta(js)%areanumber unknown')
       endif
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
      if (sta(js)%coorditem==0 .or. sta(js)%kind .eq. 1) then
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
        iinstr=iins
        if (ireporttype/=nindef) iinstr=int(iinstr/10000)
        satpidloop1: do jj=1,isatpnbids
          if (iinstr==isatpinstrid(jj) .and. &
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
    llrestrct_twindow=.false.
    if (sta(js)%kind .ne. 8) then  ! The flag filtering will be done later for kind=8 (production of gridded stats)
       iflagsel_local=sta(js)%flagsel(1)
       if (iflagsel_local >= 21 .and. iflagsel_local<= 33) then
          llrestrct_twindow=.true.
          iflagsel_local=iflagsel_local-20
       else
          llrestrct_twindow=.false.
       endif
       if (iflagsel_local==1) then        ! filter active obs only --------
         if (lundef) cycle loopstat
         if (.not.lactive) cycle loopstat
       elseif (iflagsel_local==2) then    ! accept all obs ----------------
         ! all obs selected, no filtering
       elseif (iflagsel_local==3) then    ! filter not active obs only ----
         if (lundef) cycle loopstat
         if (lactive) cycle loopstat
       elseif (iflagsel_local==4) then    ! best active wind --------------
         if (lundef) cycle loopstat
         if (.not.lactive) cycle loopstat
       elseif (iflagsel_local==5) then    ! used obs ----------------------
         if (lundef) cycle loopstat
         if (lpassive) cycle loopstat      ! avoid varbc passive channels
         if (.not.(lactive.and..not.lrejected)) cycle loopstat
       elseif (iflagsel_local==6) then    ! varqc-rejected obs ------------
         if (lundef) cycle loopstat
         if (.not.(lactive.and.lrejected)) cycle loopstat
       elseif (iflagsel_local==7) then    ! blacklisted obs ---------------
         if (lundef) cycle loopstat
         if (.not.lbklisted) cycle loopstat
       elseif (iflagsel_local==8) then    ! failed obs --------------------
         if (lundef) cycle loopstat
         if (.not.(lrejected.and..not.lbklisted)) cycle loopstat
       elseif (iflagsel_local==9 .and. idflg/=nindef) then    ! obs that passed fg check --------
         if (lundef) cycle loopstat
         if (lpassive) cycle loopstat      ! avoid varbc passive channels
         if (mfbk(jd,idflg)==nindef) cycle loopstat
         iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
         lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                   & btest(iflag,31-(24+3)))) .or. &
                  (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                     ibits(iflag,31-(24+3),2)==3) )
         if (mfbk(jd,idevt)==nindef) cycle loopstat
         lnotvcons = btest(mfbk(jd,idevt),31-14)
         lfgrejected = lrejected .and. (lfgqcflagged .or. lnotvcons)
         if (lfgrejected) cycle loopstat
       elseif (iflagsel_local==10) then   ! all non rejected obs ----------
         if (lundef) cycle loopstat
         if (lrejected) cycle loopstat
         if (lpassive) cycle loopstat      ! avoid varbc passive channels
       elseif (iflagsel_local==11) then   ! only varbc passive channels ---
         if (lundef) cycle loopstat
         if (.not.(lactive.and.lpassive)) cycle loopstat
       elseif (iflagsel_local==12) then   ! only good reo3 data
         if (lundef) cycle loopstat        ! i.e., quality_retrieval@reo3==0
         if (rfbk(jd,ireo3qc)/=0.) cycle loopstat
       elseif (iflagsel_local==13 .and. idflg/=nindef) then   ! data failed fg check but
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
       elseif (iflagsel_local==14) then    ! not blacklisted data
         if (lundef .or. lbklisted) cycle loopstat
       elseif (iflagsel_local==51) then    ! Day time ozone data
         if (lundef) cycle loopstat
         if (isoe==nindef) then
           call solar_elevation(mfbk(jd,idate),mfbk(jd,irtim),zlon,zlat,zsun_elevation)
           if (zsun_elevation .lt. 5.) cycle loopstat
         else
           if (rfbk(jd,isoe) <= 0.) cycle loopstat
         endif
       elseif (iflagsel_local==52) then    ! Night time ozone data
         if (lundef) cycle loopstat
         if (isoe==nindef) then
           call solar_elevation(mfbk(jd,idate),mfbk(jd,irtim),zlon,zlat,zsun_elevation)
           if (zsun_elevation .gt. -5.) cycle loopstat
         else
           if (rfbk(jd,isoe) > 0.) cycle loopstat
         endif
       elseif ( iflagsel_local .ge. 200 ) then    ! User defined data selection criteria
         call flags_check(jd,iflagsel_local,lselect,lextraflags)
         if (.not. lselect) cycle loopstat
       endif
    endif

    ! Filter with respect to time window, if applicable
    ltimok=.true.
    if (llrestrct_twindow) then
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

    ! filter according to the timeslot

    if (sta(js)%nbr_tslot == 1 ) then
     ltimok=.true.
     itime=1
    else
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

     if (lminute) then
       imindiff=imindiff+window_offset_4d
       itime=int(imindiff/(sta(js)%tslot))+1
     else
       imindiff=imindiff+window_offset_4d*60
       itime=int(imindiff/(sta(js)%tslot*60))+1
     endif

     if (sta(js)%timeslot == 999 .or. sta(js)%timeslot == (sta(js)%nbr_tslot-itime)+1) then
       ltimok=.true.
     else
       ltimok=.false.
     endif
    endif
    if (.not.(ltimok)) cycle loopstat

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
    if (sta(js)%nbstreams==0) then
      lstreamok=.true.
    elseif (idatastream == nindef) then
      lstreamok=.true.
      sta(js)%nbstreams=0
      write(*,*)  "The data stream info is not available, all data will be considered instead"
      write(*,*)  "for the instrument :", sta(js)%instrum(1), "(data type :",sta(js)%typ(1),")"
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

!    Check for surface types (1=land, 2=sea, 3=sea-ice, 4=all) from the model land sea mask (lsm@modsurf)
!    Stat kind 8 is not treated here. It's processed later
    lsurfaceOK=.false.
    if ( imodlsm /= nindef .and. sta(js)%kind .ne. 8) then
      if (sta(js)%surfs(1) == 4) then   !ALl surface types
        lsurfaceOK=.true.
      else
        if ( rfbk(jd,imodlsm) == 0. ) then
          isurf=2
        else
          isurf=1
        endif
        do jj=1,sta(js)%nbsurf
          if (isurf==sta(js)%surfs(jj)) then
             lsurfaceOK=.true.
          endif
        enddo
      endif
    else
      lsurfaceOK=.true.
    endif
    if (.not.lsurfaceOK) cycle loopstat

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
      if (j2==jd .and. (odbfiletype=='MFB' .or. odbfiletype=='OFB')) then
        cycle loopdata
      elseif (j2 == jd) then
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
    if (ibcor/=nindef) then
      if ((rfbk(jd,ifgdp)/=rindef).and.(rfbk(jd,ibcor)/=rindef)) then
        zvitem(iubfg)=rfbk(jd,ifgdp)+rfbk(jd,ibcor)
        if (lwind) zvitem2(iubfg)=rfbk(j2,ifgdp)+rfbk(j2,ibcor)
      endif
    endif

    ! iwind=observed wind speed (same for both components !)
    if (lwind) then
      zvitem(iwind)=sqrt(rfbk(jd,idval)**2+rfbk(j2,idval)**2)
      zvitem2(iwind)=sqrt(rfbk(jd,idval)**2+rfbk(j2,idval)**2)
    endif

    if (.not.(lslimsql.or.lera40 .or. il1dp==nindef .or. ih1dp==nindef .or. il2dp==nindef .or. iober==nindef)) then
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
    if (.not.(iober==nindef .or. ifger==nindef)) then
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
    endif


    ! iafit=normalised analysis fit i.e. an departure div by sigma-o
    if (iober/=nindef) then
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
    endif


    ! ihbhr=sqrt(HBH+R), i.e.   sqrt(sigma_b2 + sigma_o2)
    if (iober/=nindef) then
     if (rfbk(jd,ifger)/=rindef.and.rfbk(jd,iober)/=rindef.and.rfbk(jd,idval)/=rindef) then
      zvitem(ihbhr)=sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
      if (lwind) then
        zvitem2(ihbhr)=sqrt(rfbk(jd,ifger)**2+rfbk(jd,iober)**2)
      endif
     endif
    endif


    ! ibfit=normalised background fit i.e. bg departure div by sigma-o
    if (iober/=nindef) then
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
    endif


    ! iobsnorm=normalised observation div by sigma-o
    if (iober/=nindef) then
     if ((rfbk(jd,idval)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
      if (rfbk(jd,iober)>abs(rfbk(jd,idval))/10000.) then
        zvitem(iobsnorm)=rfbk(jd,idval)/rfbk(jd,iober)
        if (lwind) then
          if (rfbk(j2,idval)/=rindef) then
            zvitem2(iobsnorm)=rfbk(j2,idval)/rfbk(jd,iober)
          endif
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

    ! ifc1fit=normalised forecast 1 fit i.e. fc departure div by sigma-o
    if (ifcdp1 /= nindef .and. iober /= nindef) then
     if ((rfbk(jd,ifcdp1)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
      if (rfbk(jd,iober)>abs(rfbk(jd,ifcdp1))/10000.) then
        zvitem(ifc1fit)=rfbk(jd,ifcdp1)/rfbk(jd,iober)
        if (lwind) then
          if (rfbk(j2,ifcdp1)/=rindef) then 
            zvitem2(ifc1fit)=rfbk(j2,ifcdp1)/rfbk(jd,iober)
          endif
        endif
      endif
     endif
    endif

    ! ifc2fit=normalised forecast 2 fit i.e. fc departure div by sigma-o
    if (ifcdp2 /= nindef .and. iober /= nindef) then
     if ((rfbk(jd,ifcdp2)/=rindef).and.(rfbk(jd,iober)/=rindef)) then
      if (rfbk(jd,iober)>abs(rfbk(jd,ifcdp2))/10000.) then
        zvitem(ifc2fit)=rfbk(jd,ifcdp2)/rfbk(jd,iober)
        if (lwind) then
          if (rfbk(j2,ifcdp2)/=rindef) then 
            zvitem2(ifc2fit)=rfbk(j2,ifcdp2)/rfbk(jd,iober)
          endif
        endif
      endif
     endif
    endif

   !ifar false alarm rate (for ims snow cover)
    zvitem(ifar)=rindef
    zvitem(icorn)=rindef
    if ((any(sta(js)%itm==ifar_item) .or. any(sta(js)%itm==icorn_item)) .and. &
         ifgdp /= nindef .and. idval /= nindef) then
      if (rfbk(jd,idval)==0. .and. rfbk(jd,ifgdp) .le. -0.05 .and. rfbk(jd,ifgdp)/=rindef) then
       zvitem(ifar)=1.
       zvitem(icorn)=0.
      elseif (rfbk(jd,idval)==0. .and. rfbk(jd,ifgdp) .gt. -0.05 .and. rfbk(jd,ifgdp)/=rindef) then
       zvitem(ifar)=0.
       zvitem(icorn)=1.
      endif
    endif

    !imiss miss rate (for ims snow cover)
    zvitem(imiss)=rindef
    zvitem(ihits)=rindef
    if ((any(sta(js)%itm==imiss_item) .or. any(sta(js)%itm==ihits_item) ) .and. &
        ifgdp /= nindef .and. idval /= nindef) then
      if (rfbk(jd,idval) .gt. 0. .and. rfbk(jd,ifgdp) .le. 0. .and. rfbk(jd,ifgdp)/=rindef) then
       zvitem(imiss)=0.
       zvitem(ihits)=1.
      elseif (rfbk(jd,idval) .gt. 0. .and. rfbk(jd,ifgdp) .gt. 0 .and. rfbk(jd,ifgdp)/=rindef) then
       zvitem(imiss)=1.
       zvitem(ihits)=0.
      endif
    endif

    if (sta(js)%irhum) then

      if ((llbufr.and.(ityp.ge.101 .and. ityp .le.111)) .or. &
     &    (.not.llbufr.and.((ityp.ge.35.and.ityp.le.40).or.ityp.eq.135.or.ityp.eq.109.or.ityp.eq.111))) then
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

    sta(js)%lldata=.true.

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
              iinstr=iins
              if (ireporttype/=nindef) iinstr=int(iinstr/10000)
              satpidloop2: do jj=1,isatpnbids
                if (iinstr==isatpinstrid(jj) .and. &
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
              iinstr=iins
              if (ireporttype /= nindef) iinstr=int(iinstr/10000)
              satpidloop3: do jj=1,isatpnbids
                if (iinstr==isatpinstrid(jj) .and. &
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
        if ( iitm == 600 .or. iitm == 700 ) then   
         ! special treatment for avergaing kernels (only for ozone)
         if (iitmloc /= nindef ) then
          do ii=1, 50
           zpre=rfbk(jd,idpak(ii))/100. 
           if (zpre/=0) then
             do jp=1,inpress
          ! the inequalitites are chosen to reproduce the rmsstat behaviour
               if ( (zpre>=zrmstop(jp)).and.(zpre<zrmsbot(jp)) ) ibin=jp
             enddo
             if (iitm == 600) zitem=rfbk(jd,idwak(ii))
             if (iitm == 700) zitem=rfbk(jd,idapak(ii))
             if (zitem/=rindef) then
              sta(js)%stat(ibin,1,1,ji,idxmin)=min(sta(js)%stat(ibin,1,1,ji,idxmin),zitem)
              sta(js)%stat(ibin,1,1,ji,idxmax)=max(sta(js)%stat(ibin,1,1,ji,idxmax),zitem)
              sta(js)%stat(ibin,1,1,ji,idxavg)=sta(js)%stat(ibin,1,1,ji,idxavg)+zitem
              sta(js)%stat(ibin,1,1,ji,idxrms)=sta(js)%stat(ibin,1,1,ji,idxrms)+zitem**2
              sta(js)%pop(ibin,1,1,ji)=sta(js)%pop(ibin,1,1,ji)+1
             endif
           endif
          enddo
         endif
        else
         if ( iitm .ge. 100 ) then
          zitem=rindef
          if ( iitmloc /= nindef ) then
            if ( isqlloc(iitmloc) == nindef ) then
               call param_val(jd,iitm,zitem)
            else
               zitem=rfbk(jd,iitmloc)
            endif
          endif
         else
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
         endif
 
         if (zitem/=rindef) then
           sta(js)%stat(ibin,ibin2,ibin3,ji,idxmin)=min(sta(js)%stat(ibin,ibin2,ibin3,ji,idxmin),zitem)
           sta(js)%stat(ibin,ibin2,ibin3,ji,idxmax)=max(sta(js)%stat(ibin,ibin2,ibin3,ji,idxmax),zitem)
           sta(js)%stat(ibin,ibin2,ibin3,ji,idxavg)=sta(js)%stat(ibin,ibin2,ibin3,ji,idxavg)+zitem
           sta(js)%stat(ibin,ibin2,ibin3,ji,idxrms)=sta(js)%stat(ibin,ibin2,ibin3,ji,idxrms)+zitem**2
           sta(js)%pop(ibin,ibin2,ibin3,ji)=sta(js)%pop(ibin,ibin2,ibin3,ji)+1
         endif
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
        if ( iitm .ge. 100 ) then
          zitem=rindef
          if ( iitmloc /= nindef ) then
            if ( isqlloc(iitmloc) == nindef ) then
               call param_val(jd,iitm,zitem)
            else
               zitem=rfbk(jd,iitmloc)
            endif
          endif
        else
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
              if(.not.btest(mfbk(jd,idevt),31-22)) &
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
                 if(btest(mfbk(jd,idevt),31-22)) cstatus='rejvarqc'
              else
                 cstatus='rejvarqc'
              endif
            endif
            if (.not.lactive.and.lrejected) then
              cstatus='rej'
              ! further explanation of rejection of non-blaklisted data
              ! using the datum & report events, the most likely is last
              if (mfbk(jd,idevt)/=nindef) then
                if (btest(mfbk(jd,idevt),31-12 )) cstatus='rejbyT'
                if (btest(mfbk(jd,idevt),31-14 )) cstatus='rejvcons'
                if (btest(mfbk(jd,idevt),31-17)) cstatus='rejdupli'
                if (btest(mfbk(jd,idevt),31-19)) cstatus='rejredlv'
                if (btest(mfbk(jd,idevt),31-23)) cstatus='rejfgchk'
                if (btest(mfbk(jd,idevt),31-27)) cstatus='rejRDB'
                if (btest(mfbk(jd,idevt),31-11 )) cstatus='rejrept'
              endif
              if (mfbk(jd,irevt)/=nindef) then
                if (btest(mfbk(jd,irevt),31-28)) cstatus='rejthin'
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
        if ( iitm .ge. 100 ) then
          zitem=rindef
          if ( iitmloc /= nindef) then
            if ( isqlloc(iitmloc) == nindef ) then
               call param_val(jd,iitm,zitem)
            else
               zitem=rfbk(jd,iitmloc)
            endif
          endif
        else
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

    elseif (sta(js)%kind==8 .and. (sta(js)%highresgrib == 'y' .or. sta(js)%lowresgrib == 'y' &
            .or. sta(js)%scatwrite == 'y' .or. sta(js)%solartimegrib == 'y' &
            .or. sta(js)%fovgrib == 'y' .or. sta(js)%locgrib == 'y')) then


      ! ---- Update gridded stats. ---------------------------

! get the location indexes of the observation within the grid
! depending on the grid type (regular, reggaussian or redgaussian)


!     Derive the solar time
      if ( sta(js)%solartimegrib == 'y' ) then
        call utc_to_solartime(mfbk(jd,idate),mfbk(jd,irtim),zlon,stime)
        stime=stime+1
      endif
!     get the observation longitude into the range from 0. to 360.
      if ( zlon .lt. 0. ) zlon=360+zlon   
      if ( zlon .eq. 360. )  zlon=0.

!     Decide if the current obs is to be included in the targeted sites gridded product
      if (sta(js)%locgrib == 'y') then
       llocinclude=.false.
       looploc: do ia=1, sta(js)%nbrlocareas
        if (zlat.ge.sta(js)%locareassouth(ia) .and. zlat.le.sta(js)%locareasnorth(ia)) then
          if ( sta(js)%locareaswest(ia) .gt. sta(js)%locareaseast(ia) ) then
           if (zlon .ge. sta(js)%locareaswest(ia) .or. zlon .le. sta(js)%locareaseast(ia)) llocinclude=.true.
          else
           if (zlon.ge.sta(js)%locareaswest(ia) .and. zlon.le.sta(js)%locareaseast(ia)) llocinclude=.true.
          endif
        endif
       enddo looploc
      endif

      if ( itime .gt. sta(js)%nbr_tslot ) cycle loopstat

!     For polar orbiting satellites, the difference of the solar time between the ascending 
!     and descending orbits is higher than few hours (except for higly inclined orbit e.g TRMM)
!     The test assumes that observations in the ODB are time sorted (which is generally the case)
!     sta(js)%lstime contains the solar time for the previous observation
      if (sta(js)%orbitstat == 'y') then
        if (sta(js)%lstime == -99 .and. allocated(iorbitsatid)) then
          looporbit:do ii=1, norbits
            if (iorbitsatid(ii)==sta(js)%satellite) then
             sta(js)%lstime=iorbittime(ii)
             sta(js)%orbitmode=iorbitmode(ii)
             exit looporbit
            endif
          enddo looporbit
        endif
        if (sta(js)%lstime == -99 .and. abs(zlat) .lt. 20.) then
         call utc_to_solartime(mfbk(jd,idate),mfbk(jd,irtim),zlon,sta(js)%lstime)
        endif
        iorbit=sta(js)%orbitmode
        if (sta(js)%lstime/=-99) then
          call utc_to_solartime(mfbk(jd,idate),mfbk(jd,irtim),zlon,stime)
          stime=stime+1
          if (abs(stime-sta(js)%lstime) .gt. 7) then
           if (sta(js)%orbitmode == 2) iorbit=1
           if (sta(js)%orbitmode == 1) iorbit=2
          endif
        endif
      endif

! define surface type (1=land, 2=sea, 3=sea-ice, 4=all) from the model land sea mask (modlsm@hdr)
      Is_all=sta(js)%surf_idx_all
      if ( sta(js)%lowresgrib == 'y' .and. imodlsm /= nindef ) then
        isurf=4   ! default
        if ( rfbk(jd,imodlsm) == 0. ) then
          isurf=2
        else
          isurf=1
        endif
  
        Is=Is_all
        surf_loop:do jj=1,sta(js)%nbsurf
          if (isurf==sta(js)%surfs(jj)) then
             Is=jj
             exit surf_loop
          endif
        enddo surf_loop
      else
        is=1
        sta(js)%nbsurf=1
        sta(js)%surfs(1)=4 
        sta(js)%surf_idx_all=1
        Is_all=sta(js)%surf_idx_all
      endif

!     Calculate the position indexes for the current observation
      if (sta(js)%highresgrib == 'y' .or. sta(js)%lowresgrib == 'y' .or. sta(js)%fovgrib == 'y' &
            .or. sta(js)%locgrib == 'y') then
        call gridpos(js,zlat,zlon,nbgrlat,nbgrlon,ilat,ilon,nbhrlat,nbhrlon,jlat,jlon,&
                     &nblocrlat,nblocrlon,klat,klon)
      endif

      nparams=sta(js)%nbitm  ! for each item, calculate mean and stdv. The "number" param is added by default

      if (sta(js)%nbbin==0)  then
         nlevs=inpress
      else
         nlevs=sta(js)%nbbin
         if (llairs .or. lliasi .or. llcris) nlevs=500  ! avoid the resizing of the arrays in case a channel is not defined
      endif
      nbsurfs=sta(js)%nbsurf


!     Memory allocation of High res gridded statistics 
!     Done once for each stat block
      if (.not.allocated(statgridG)) then
        if (.not.lalldata) maxstats=insdef
        allocate(statgridG(maxstats))
      endif

!     As the structures and pointers are used I didn't find another way
!     to not explicitely use the loops and consequently the code is a bit larger
      if (sta(js)%highresgrib == 'y' .and. .not.sta(js)%lhres) then
        sta(js)%lhres=.true.
        nscans=max(1,sta(js)%nbbin2)
        if (sta(js)%fovgrib == 'y') nscans=1
        if (sta(js)%orbitstat == 'y') nscans=2
        allocate(statgridG(js)%StatG(sta(js)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(js)%nbflag))
        do id5=1, sta(js)%nbflag
         do id4=1, 3*nparams+1
          do id3=1, nscans
           do id2=1, nlevs
            do id1=1, sta(js)%nbr_tslot
             allocate(statgridG(js)%StatG(id1,id2,id3,id4,id5)%stat2D(nbgrlat,nbgrlon))
              statgridG(js)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)=grib_missing
              if ( id4 .ge. 2*nparams+1) statgridG(js)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)=0.
            enddo
           enddo
          enddo
         enddo
        enddo
      endif


!     Memory allocation of Low res statistics
!     Done once for each stat block
      if (.not.allocated(statgridH))  then
         allocate(statgridH(maxstats))
      endif

      if (sta(js)%lowresgrib == 'y' .and. .not.sta(js)%lres) then
        sta(js)%lres=.true.
        nscans=max(1,sta(js)%nbbin2)
        if (sta(js)%fovgrib == 'y') nscans=1
        if (sta(js)%orbitstat == 'y') nscans=2
        allocate(statgridH(js)%StatH(sta(js)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(js)%nbflag,nbsurfs))
        do id6=1, nbsurfs
         do id5=1, sta(js)%nbflag
          do id4=1, 3*nparams+1
           do id3=1, nscans
            do id2=1, nlevs
             do id1=1, sta(js)%nbr_tslot
              allocate(statgridH(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(nbhrlat,nbhrlon))
              statgridH(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=grib_missing
              if (id4 .ge. 2*nparams+1) statgridH(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=0.
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
      endif

!     Memory allocation of Field of View (FOV) dependent statistics
!     Done once for each stat block
      if (.not.allocated(statgridFV))  then
        allocate(statgridFV(maxstats))
      endif

      if ( sta(js)%fovgrib == 'y' .and. sta(js)%nbbin2 .gt. 0 .and. .not.sta(js)%lfov ) then
        sta(js)%lfov=.true.
        nscans=max(1,sta(js)%nbbin2)
        allocate(statgridFV(js)%StatFV(sta(js)%nbr_tslot,nlevs,3*nparams+1,sta(js)%nbflag,sta(js)%nbbin2))
        do id5=1,nscans
         do id4=1, sta(js)%nbflag
          do id3=1, 3*nparams+1
           do id2=1, nlevs
            do id1=1, sta(js)%nbr_tslot
             allocate(statgridFV(js)%StatFV(id1,id2,id3,id4,id5)%stat2D(nbhrlat,nbhrlon))
             statgridFV(js)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)=grib_missing
             if ( id3 .ge. 2*nparams+1) statgridFV(js)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)=0.
            enddo
           enddo
          enddo
         enddo
        enddo
      endif

!     Memory allocation of Solar time dependent gridded statistics
!     Done once for each stat block
      if (.not.allocated(statgridSOL))  then
         allocate(statgridSOL(maxstats))
      endif

      if (sta(js)%solartimegrib == 'y' .and. .not.sta(js)%lsol) then
        sta(js)%lsol=.true.
        nscans=max(1,sta(js)%nbbin2)
        if (sta(js)%fovgrib == 'y') nscans=1
        if (sta(js)%orbitstat == 'y') nscans=2
        allocate(statgridSOL(js)%StatH(24,nlevs,nscans,3*nparams+1,sta(js)%nbflag,1))
        do id5=1, sta(js)%nbflag
         do id4=1, 3*nparams+1
          do id3=1, nscans
           do id2=1, nlevs
            do id1=1, 24
             allocate(statgridSOL(js)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1))
             statgridSOL(js)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)=grib_missing
             if (id4 .ge. 2*nparams+1) statgridSOL(js)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)=0.
            enddo
           enddo
          enddo
         enddo
        enddo
      endif

!     Memory allocation of target sites grid
!     Done once for each stat block
      if (.not.allocated(statgridLOC))  then
         allocate(statgridLOC(maxstats))
      endif

      if (sta(js)%locgrib == 'y' .and. .not.sta(js)%lloc .and. llocinclude) then
       sta(js)%lloc=.true.
       nscans=max(1,sta(js)%nbbin2)
       if (sta(js)%fovgrib == 'y') nscans=1
       if (sta(js)%orbitstat == 'y') nscans=2
       allocate(statgridLOC(js)%StatH(sta(js)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(js)%nbflag,nbsurfs))
       do id6=1, nbsurfs
        do id5=1, sta(js)%nbflag
         do id4=1, 3*nparams+1
          do id3=1, nscans
           do id2=1, nlevs
            do id1=1, sta(js)%nbr_tslot
             allocate(statgridLOC(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(nblocrlat,nblocrlon))
             statgridLOC(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=grib_missing
             if (id4 .ge. 2*nparams+1) statgridLOC(js)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=0.
            enddo
           enddo
          enddo
         enddo
        enddo
       enddo
      endif
  
!     Memory allocation for scatter statistics
!     Done once for each block
      if (.not.allocated(statscat)) then
         allocate(statscat(maxstats))
         do ii=1, maxstats
            nullify(statscat(ii)%ScatG)
         enddo
      endif
      if (sta(js)%scatwrite == 'y' .and. .not.sta(js)%lscat) then
        sta(js)%lscat=.true.
        allocate(statscat(js)%ScatG(sta(js)%nbscatareas,nlevs,sta(js)%nbscateritems))
        allocate(sta(js)%lscatitem(nlevs,sta(js)%nbscateritems))
        do id3=1, sta(js)%nbscateritems
         do id2=1,nlevs
          do id1=1, sta(js)%nbscatareas
           nullify(statscat(js)%ScatG(id1,id2,id3)%scat4D)
           nullify(statscat(js)%ScatG(id1,id2,id3)%zbinx)
           nullify(statscat(js)%ScatG(id1,id2,id3)%zbiny)
          enddo
         enddo
        enddo

!       Initialise the scatter stat related variables (see statsoft module)
        call iniscat(js)
      endif

!     Define local variables to be used for the computation of the integrated total column (DU)
!     At the moment, it does not work properly for duplicate observations
!     A duplicate test can be added but the flag is not available for all observation types
      ldu=.false.        ! ldu activated only for ro3
      if ((ityp==206 .and. (ipar==206 .or. ipar==9)) .or. &
          (ibufrtyp==206 .and. (ibufrpar==15020 .or. ibufrpar==13098))) then
       ldu=.true.
       if (.not.allocated(zlat_pre)) then
        if (.not.lalldata) then
          allocate(zlat_pre(insdef))
          allocate(zlon_pre(insdef))
          allocate(press_pre(insdef))
          allocate(lnextfov(insdef,maxlevo3))
        else
          allocate(zlat_pre(maxstats))
          allocate(zlon_pre(maxstats))
          allocate(press_pre(maxstats))
          allocate(lnextfov(maxstats,maxlevo3))
        endif
        allocate(dp(maxlevo3))
        zlat_pre(:)=rindef
        zlon_pre(:)=rindef
        press_pre(:)=rindef
        dp(:)=1.
       endif
       dp(:)=1.
       if (zlat .ne. zlat_pre(js) .or. zlon .ne. zlon_pre(js)) then   ! new field of view
         zlat_pre(js)=zlat
         zlon_pre(js)=zlon
         lnextfov(js,:)=.false.
       endif
      endif

      ! First, locate pressure bin if nbbin=0, otherwise set bin index 
      nbint=0
      if (sta(js)%nbbin==0) then  !find pressure bin defined by zrmstop/zrmsbot
        ibin=nindef
        zpre=rfbk(jd,idpre)
        if (zpre.lt.-1000. .or. zpre.gt. 109999. ) then
          write(0,*) 'updsoft: pressure problems',zpre
          write(0,*) 'updsoft: js,ityp,ipar,iins ',js,ityp,ipar,iins
          cycle loopstat
        endif
        if (zpre==rindef) call abor1('updsoft:undefined data pressure')
        do jp=1,inpress
          ! the inequalitites are chosen to reproduce the rmsstat behaviour
          if ( (zpre>=zrmstop(jp)*100.).and.(zpre<zrmsbot(jp)*100.) ) ibin=jp
        enddo
        if (.not.associated(sta(js)%pres_t)) then
          allocate(sta(js)%pres_t(inpress))
          allocate(sta(js)%pres_b(inpress))
          sta(js)%pres_t(:)=zrmstop(:)*100.
          sta(js)%pres_b(:)=zrmsbot(:)*100.
        endif
        if (ibin==nindef) cycle loopdata
        if (ibin==nindef) call abor1('updsoft:cannot locate pressure bin')
        if (iverb>2) print*,'updsoft:data ',jd,' selected at p=',zrmspress(ibin)
      else 
        !the default bin index is the vertcoord itself i.e. the channel index
        if (llairs) then
          iairschan=int(rfbk(jd,idpre))
          if (iairschan.lt.1 .or. iairschan.gt.iairsarraysize) then
            print*,'upsoft: iairschan: ',iairschan
            call abor1('upsoft: unacceptable AIRS channel number')
          else
            hsrismaxch=size(mairsindex)
            if (hsrismaxch .ge. iairschan) then
              ibin=mairsindex(iairschan)
            else
              ibin=-1
            endif
!           if an AIRS channels is not defined in iasi channels definition file
!           obstat will add it without failing (allow users to flexibily use other channels)
            if (ibin.lt.0) then    
              imaxchan=size(mairschannel)
              if (.not.allocated(hsrischannel_temp)) allocate(hsrischannel_temp(imaxchan))
              if (.not.allocated(hsrisfreq_temp)) allocate(hsrisfreq_temp(imaxchan))

              hsrischannel_temp(1:imaxchan)=mairschannel(1:imaxchan)
              hsrisfreq_temp(1:imaxchan)=airsfreq(1:imaxchan)

              deallocate(mairschannel); allocate(mairschannel(imaxchan+1))
              deallocate(airsfreq); allocate(airsfreq(imaxchan+1))

              mairschannel(1:imaxchan)=hsrischannel_temp(1:imaxchan)
              mairschannel(imaxchan+1)=iairschan
              airsfreq(1:imaxchan)=hsrisfreq_temp(1:imaxchan)
              airsfreq(imaxchan+1)=999.

              hsrismaxch=size(mairschannel)
              if (size(mairsindex) .lt. iairschan) then
                imaxchan=size(mairsindex)
                allocate(hsrisindex_temp(imaxchan))
                hsrisindex_temp(1:imaxchan)=mairsindex(1:imaxchan)
                deallocate(mairsindex); allocate(mairsindex(iairschan))
                mairsindex(:)=-99
                mairsindex(1:imaxchan)=hsrisindex_temp(1:imaxchan)
                mairsindex(iairschan)=hsrismaxch
                deallocate(hsrisindex_temp)
              else
                mairsindex(iairschan)=hsrismaxch
              endif

              deallocate(hsrischannel_temp,hsrisfreq_temp)
              ibin=mairsindex(iairschan)
              print*,'upsoft: AIRS channel ',iairschan, &
               'not expected but being added for this obstat run '
            endif
          endif
        elseif (lliasi) then
          iiasichan=int(rfbk(jd,idpre))
          if (iiasichan.lt.1 .or. iiasichan.gt.8461) then
            print*,'upsoft: iiasichan: ',iiasichan
            call abor1('upsoft: unacceptable IASI channel number')
          else
            hsrismaxch=size(miasiindex)
            if (hsrismaxch .ge. iiasichan) then
              ibin=miasiindex(iiasichan)
            else
              ibin=-1
            endif
!           if an IASI channels is not defined in iasi channels definition file
!           obstat will add it without failing (allow users to flexibily use other channels)
            if (ibin.lt.0) then
              imaxchan=size(miasichannel)
              if (.not.allocated(hsrischannel_temp)) allocate(hsrischannel_temp(imaxchan))
              if (.not.allocated(hsrisfreq_temp)) allocate(hsrisfreq_temp(imaxchan))

              hsrischannel_temp(1:imaxchan)=miasichannel(1:imaxchan)
              hsrisfreq_temp(1:imaxchan)=iasifreq(1:imaxchan)

              deallocate(miasichannel); allocate(miasichannel(imaxchan+1))
              deallocate(iasifreq); allocate(iasifreq(imaxchan+1))

              miasichannel(1:imaxchan)=hsrischannel_temp(1:imaxchan)
              miasichannel(imaxchan+1)=iiasichan


              iasifreq(1:imaxchan)=hsrisfreq_temp(1:imaxchan)
              iasifreq(imaxchan+1)=999.

              hsrismaxch=size(miasichannel)
              if (size(miasiindex) .lt. iiasichan) then
                imaxchan=size(miasiindex)
                allocate(hsrisindex_temp(imaxchan))
                hsrisindex_temp(1:imaxchan)=miasiindex(1:imaxchan)
                deallocate(miasiindex); allocate(miasiindex(iiasichan))
                miasiindex(:)=-99
                miasiindex(1:imaxchan)=hsrisindex_temp(1:imaxchan)
                miasiindex(iiasichan)=hsrismaxch
           
                deallocate(hsrisindex_temp)
              else
                miasiindex(iiasichan)=hsrismaxch
              endif

              ibin=miasiindex(iiasichan)
              deallocate(hsrischannel_temp,hsrisfreq_temp)
              print*,'upsoft: IASI channel ',iiasichan, &
             'not expected but being added for this obstat run '
            endif
          endif
        elseif (llcris) then
          icrischan=int(rfbk(jd,idpre))
          if (icrischan.lt.1 .or. icrischan.gt.1305) then
            print*,'upsoft: icrischan: ',icrischan
            call abor1('upsoft: unacceptable CrIS channel number')
          else
            hsrismaxch=size(mcrisindex)
            if (hsrismaxch .ge. icrischan) then
              ibin=mcrisindex(icrischan)
            else
              ibin=-1
            endif
!           if an CrIS channel is not defined in CrIS channels definition file
!           obstat will add it without failing (allow users to flexibily use other channels)
            if (ibin.lt.0) then
              imaxchan=size(mcrischannel)
              if (.not.allocated(hsrischannel_temp)) allocate(hsrischannel_temp(imaxchan))
              if (.not.allocated(hsrisfreq_temp)) allocate(hsrisfreq_temp(imaxchan))

              hsrischannel_temp(1:imaxchan)=mcrischannel(1:imaxchan)
              hsrisfreq_temp(1:imaxchan)=crisfreq(1:imaxchan)

              deallocate(mcrischannel); allocate(mcrischannel(imaxchan+1))
              deallocate(crisfreq); allocate(crisfreq(imaxchan+1))

              mcrischannel(1:imaxchan)=hsrischannel_temp(1:imaxchan)
              mcrischannel(imaxchan+1)=icrischan


              crisfreq(1:imaxchan)=hsrisfreq_temp(1:imaxchan)
              crisfreq(imaxchan+1)=999.

              hsrismaxch=size(mcrischannel)
              if (size(mcrisindex) .lt. icrischan) then
                imaxchan=size(mcrisindex)
                allocate(hsrisindex_temp(imaxchan))
                hsrisindex_temp(1:imaxchan)=mcrisindex(1:imaxchan)
                deallocate(mcrisindex); allocate(mcrisindex(icrischan))
                mcrisindex(:)=-99
                mcrisindex(1:imaxchan)=hsrisindex_temp(1:imaxchan)
                mcrisindex(icrischan)=hsrismaxch

                deallocate(hsrisindex_temp)
              else
                mcrisindex(icrischan)=hsrismaxch
              endif

              ibin=mcrisindex(icrischan)
              deallocate(hsrischannel_temp,hsrisfreq_temp)
              print*,'upsoft: CrIS channel ',icrischan, &
             'not expected but being added for this obstat run '
            endif
          endif
        else
!         ibint is introduced to allow a flexible of pressure binning including overlapping layers
          ibint=0
          zpre=rfbk(jd,idpre)
          if (.not.sta(js)%llpress) then
            if (ibufrtyp==206  .or. ityp==206) then
            ! If required for ozone we write layer number, not pressure value
            ! If no pressure binning is defined (by default) obstat 
            ! will define a default layer
              ilayer=0   ! default
              iinstr=iins
              if (ireporttype /= nindef) iinstr=int(iinstr/10000)
              if (.not.associated(sta(js)%pres_t)) then
                 do jj=1,isatpnbids
                   if (iinstr==isatpinstrid(jj) .and. isatpparam(jj)==ibufrpar) then
                     ilayer=max(ilayer,isatpbin(jj))
                   endif
                 enddo 
                 if (ilayer .eq. 0 ) then
                  do jj=1,isatpnbids
                   if (iinstr==isatpinstrid(jj) .and. isatpparam(jj)==99999) then      
                     ilayer=max(ilayer,isatpbin(jj))
                   endif
                  enddo 
                 endif
                 if (ilayer .gt. 0) then
                   allocate(sta(js)%pres_t(ilayer))
                   allocate(sta(js)%pres_b(ilayer))
                   ilayer1=0
                   do jj=1,isatpnbids
                     if (iinstr==isatpinstrid(jj) .and. isatpparam(jj)==ibufrpar) then
                      ilayer1=isatpbin(jj)
                      sta(js)%pres_t(ilayer1)=satplower(jj)
                      sta(js)%pres_b(ilayer1)=satpupper(jj)
                      if ( sta(js)%pres_t(ilayer1) .gt. 101325.0 .or. sta(js)%pres_t(ilayer1) .lt. 1. ) sta(js)%pres_t(ilayer1)=0.
                      if ( sta(js)%pres_b(ilayer1) .lt. 1. .or. sta(js)%pres_b(ilayer1) .gt. 101325.0 ) sta(js)%pres_b(ilayer1)=101325.0
                     endif
                   enddo
                   if (ilayer1  .eq. 0 ) then
                    do jj=1,isatpnbids
                     if (iinstr==isatpinstrid(jj) .and. isatpparam(jj)==99999) then
                      ilayer1=isatpbin(jj)
                      sta(js)%pres_t(ilayer1)=satplower(jj)
                      sta(js)%pres_b(ilayer1)=satpupper(jj)
                      if ( sta(js)%pres_t(ilayer1) .gt. 101325.0 .or. sta(js)%pres_t(ilayer1) .lt. 1. ) sta(js)%pres_t(ilayer1)=0.
                      if ( sta(js)%pres_b(ilayer1) .lt. 1. .or. sta(js)%pres_b(ilayer1) .gt. 101325.0 ) sta(js)%pres_b(ilayer1)=101325.0
                     endif
                    enddo
                   endif
                   call enlstatarray(js,ilayer1,nlevs,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon,nblocrlat,nblocrlon)
                   levels_update=.true.
                 else
                   allocate(sta(js)%pres_t(sta(js)%nbbin))
                   allocate(sta(js)%pres_b(sta(js)%nbbin))
                   sta(js)%pres_t(:)=rindef
                   sta(js)%pres_b(:)=rindef
                   sta(js)%pres_t(1)=0.
                   sta(js)%pres_b(1)=101325.0
                 endif
              endif
              satpidloop8: do jj=1,sta(js)%nbbin
                if ( zpre >= sta(js)%pres_t(jj)  .and. zpre < sta(js)%pres_b(jj) ) then
                  ilayer=jj
                  if (ldu) then                  ! for ozone only to compute column integrated ozone
                    if (press_pre(js)==rindef) press_pre(js)=sta(js)%pres_t(ilayer)
                    dp(ilayer)=1.
                    if (zpre == sta(js)%pres_t(ilayer) .or. press_pre(js) .ge. sta(js)%pres_t(ilayer)) then
                      dp(ilayer)=1.
                    elseif (zpre .gt. press_pre(js) .and. press_pre(js).lt.sta(js)%pres_t(ilayer)) then
                      dp(ilayer)=(zpre-sta(js)%pres_t(ilayer))/(zpre-press_pre(js))
                    endif
                  endif
                  exit satpidloop8
                endif
              enddo satpidloop8
              if (ldu) press_pre(js)=zpre
              ibin=ilayer
            elseif (any(sta(js)%typ(1)==(/1,3,9,11,13,14,15,19,21,22,23,24,63,140,165,188,189,400,122,139,300,301,200,302/))) then
              ibin=1                                   ! for conventional observations
              if ((iins == 46018 .or. iins == 180010000) .and. mfbk(jd,ipolarisation) == 1) ibin=2  ! Special treatment for SMOS
            else
              ibin=int(zpre)
            endif
            if (ibin == 0) ibin=1      ! Consider total column instead
          else
            if ( sta(js)%nbbin .ge. 1 ) then    ! treat stat blocks with user defined pressure layers
              llpres=.false.
              satoblayer: do jj=1, sta(js)%nbbin
                if ( zpre >= sta(js)%pres_t(jj)  .and. &
                zpre < sta(js)%pres_b(jj) ) then
                  nbint=nbint+1
                  ibint(nbint)=jj
                  ibin=jj
                  llpres=.true.
                  if (ldu) then   ! for ozone only to compute column integrated ozone
                    if (press_pre(js)==rindef) press_pre(js)=sta(js)%pres_t(ibin)
                    dp(ibin)=1.
                    if (zpre==sta(js)%pres_t(ibin) .or. press_pre(js) .ge. sta(js)%pres_t(ibin)) then
                      dp(ibin)=1.
                    elseif (zpre .gt. press_pre(js) .and. press_pre(js).lt.sta(js)%pres_t(ibin)) then
                      dp(ibin)=(zpre-sta(js)%pres_t(ibin))/(zpre-press_pre(js))
                    endif
                  endif
                endif
              enddo satoblayer
              if (ldu) press_pre(js)=zpre
              if (.not.llpres)  cycle loopstat
            endif
         endif
        endif
      endif

!     to produce fov dependent statistics 
      ibin2=1
      ibinfv=1
        ! the binning is according to parameter sta(js)%coorditem2 
      if (sta(js)%coorditem2 .ne. 0) then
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

        ibinfv=ibin2
        if (sta(js)%fovgrib == 'y') ibin2=1       ! if time averaged scan dependent stats are requested, the scan dimension is set to 1
      endif                                      
      if (sta(js)%orbitstat == 'y') ibin2=iorbit


!     Tests performed in case a subset of channels is requested
      if (sta(js)%nbchannels .gt. 0 ) then
         lchannel=.false.
         if (llairs) then
          lchannel=(ANY(mairsindex(sta(js)%channels(:))==ibin))
         elseif (lliasi) then
          lchannel=(ANY(miasiindex(sta(js)%channels(:))==ibin)) 
         elseif (llcris) then
          lchannel=(ANY(mcrisindex(sta(js)%channels(:))==ibin)) 
         else
          lchannel=(ANY(sta(js)%channels(:)==ibin)) 
         endif

         levels_update=.false.
         if (.not.lchannel)  then
            cycle loopstat
         else
          loop_nbchannels :do ii=1, sta(js)%nbchannels
            if (llairs) then
              if (mairsindex(sta(js)%channels(ii))==ibin) then
                ibin=ii
               exit loop_nbchannels
              endif
            elseif (lliasi) then
              if (miasiindex(sta(js)%channels(ii))==ibin) then
                ibin=ii
                exit loop_nbchannels
              endif
            elseif (llcris) then
              if (mcrisindex(sta(js)%channels(ii))==ibin) then
                ibin=ii
                exit loop_nbchannels
              endif
            else
              if (sta(js)%channels(ii)==ibin) then
                ibin=ii
                exit loop_nbchannels
              endif
            endif
          enddo loop_nbchannels
         endif
      else
!     if ibin is higher than nbbin (specified in stat.ref), enlarge gridded and scatter statistics arrays
!     This allow obstat not to fail is the user specified number of channels/levels is not correct
!     For GPSRO we don't enlarge array for impact heights higher than 50 km.
        if (ibin .gt. nlevs .and. sta(js)%nbbin .ne. 0 ) then
          if ( ityp == 250 ) then
           if (sta(js)%nbbin .lt. 60*gpsvertbin) then      ! keep only data below 50km
             call enlstatarray(js,ibin,nlevs,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon,nblocrlat,nblocrlon)
             levels_update=.true.
           else
             cycle loopstat
           endif
          else
           call enlstatarray(js,ibin,nlevs,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon,nblocrlat,nblocrlon)
           levels_update=.true.
          endif
        endif
      endif

      if (nbint == 0) then
        nbintsc=1
        ibint(1)=ibin
      else
        nbintsc=nbint
      endif

      if (.not.allocated(lupdatecount)) allocate(lupdatecount(nbintsc))
      do ik=1, nbintsc
       lupdatecount(ik)=.true.
       if (ldu) then
         lupdatecount(ik)=.not.lnextfov(js,ibint(ik))
       endif
      enddo

!     For the generation of statistics obstat starts by looping according to the
!     requested flags and then the diagnostics
!     The module datqc is designed to code special data flags
!     Flags are gathered (from 1 to 100) according to the data type

      loopflag8: do if=1, sta(js)%nbflag

        ! Filter with respect to flag spec
          ixflag=0
          iflag_offset=14
          maxflag=10
          nextraflags=5

!         Standard flags
          if (sta(js)%flagsel(if)==1) then        ! filter active obs only --------
             if (.not.lundef .and. lactive) ixflag=if
          elseif (sta(js)%flagsel(if)==2) then    ! accept all obs ----------------
            ! all obs selected, no filtering
             ixflag=if
          elseif (sta(js)%flagsel(if)==3) then    ! filter not active obs only ----
            if (.not.lundef .and. .not.lactive) ixflag=if
          elseif (sta(js)%flagsel(if)==4) then    ! best active wind --------------
            if (.not.lundef .and. lactive) ixflag=if
          elseif (sta(js)%flagsel(if)==5) then    ! used obs ----------------------
            if (.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected)) ixflag=if
          elseif (sta(js)%flagsel(if)==6) then    ! varqc-rejected obs ------------
            if (.not.lundef .and. (lactive.and.lrejected)) ixflag=if
          elseif (sta(js)%flagsel(if)==7) then    ! blacklisted obs ---------------
            if (.not.lundef .and. lbklisted) ixflag=if
          elseif (sta(js)%flagsel(if)==8) then    ! failed obs --------------------
            if (.not.lundef .and. (lrejected.and..not.lbklisted)) ixflag=if
          elseif (sta(js)%flagsel(if)==9 .and. idflg/=nindef) then    ! obs that passed fg check --------
            iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
            lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                      & btest(iflag,31-(24+3)))) .or. &
                     (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                        ibits(iflag,31-(24+3),2)==3) )
            lnotvcons = btest(mfbk(jd,idevt),31-14)
            lfgrejected = lrejected .and. (lfgqcflagged .or. lnotvcons)
            if (.not.lundef .and. .not.lpassive .and. .not.(mfbk(jd,idflg)==nindef) &
                .and. .not.(mfbk(jd,idevt)==nindef) .and. .not.lfgrejected ) ixflag=if
          elseif (sta(js)%flagsel(if)==10) then   ! all non rejected obs ----------
            if (.not.lundef .and. .not.lrejected .and. .not.lpassive) ixflag=if
          elseif (sta(js)%flagsel(if)==11) then   ! only varbc passive channels ---
            if (.not.lundef .and. (lactive.and.lpassive)) ixflag=if
          elseif (sta(js)%flagsel(if)==12 .and. idflg/=nindef) then   ! data failed fg check but
            iflag=mfbk(jd,idflg)              ! check if fg QC flag is 2 or 3
            lfgqcflagged= (llbufr.and. (btest(iflag,31-(24+2)) .or. &
                                      & btest(iflag,31-(24+3)))) .or. &
                     (.not.llbufr.and. (ibits(iflag,31-(24+3),2)==2 .or. &
                                        ibits(iflag,31-(24+3),2)==3) )
            lfgrejected = lrejected .and. lfgqcflagged
            if (.not.lundef .and. .not.lpassive .and. .not.lbklisted &
                .and. .not.(mfbk(jd,idflg)==nindef) .and. .not.(mfbk(jd,idevt)==nindef) &
                .and. lfgrejected) ixflag=if
          elseif (sta(js)%flagsel(if)==14) then    ! not blacklisted data
            if (.not.lundef .and. .not.lbklisted) ixflag=if
          endif

! data selection according to non standard flags (depends on data types)
          if ( sta(js)%instrum(1) /= 999 .and. sta(js)%flagsel(if) .gt. iflag_offset ) then

            iflag_typ=FLOOR(sta(js)%flagsel(if)/10.)
            iflag_pos=MODULO(sta(js)%flagsel(if),10)
            if (sta(js)%flagsel(if) .gt. 200) then
               iflag_pos=iflag_pos+20   !user defined flags
            else
               iflag_pos=iflag_pos+15   !user defined flags
            endif

            nbchan=sta(js)%nbbin
            if (associated(sta(js)%iobs_qi) .and. (ibin==1 .or. levels_update)) then
               nullify(sta(js)%iobs_qi)
               allocate(sta(js)%iobs_qi(nbchan,maxflag))
               sta(js)%iobs_qi(:,:)=-1
               levels_update=.false.
            elseif (.not.associated(sta(js)%iobs_qi)) then
               allocate(sta(js)%iobs_qi(nbchan,maxflag))
               sta(js)%iobs_qi(:,:)=-1
            endif

            IGsensor=sta(js)%sensor
            IGsat=sta(js)%satellite

            lextraflags=.true.
            if ( sta(js)%flagsel(if) .ge. 200 ) then    ! User defined data selection criteria
              call flags_check(jd,sta(js)%flagsel(if),lselect,lextraflags) 
              if (lselect) then
                 sta(js)%iobs_qi(ibin,iflag_pos-iflag_offset)=1
              else
                 sta(js)%iobs_qi(ibin,iflag_pos-iflag_offset)=0
              endif
              if (.not.lextraflags) WRITE(*,*)  "This request flag is not defined:", sta(js)%flagsel(if)
            else                                       ! Basic data selection criteria
              select case (ityp)
               case (210)
                 select case (IGsensor)
                 case (0)
                  if (iflag_typ /= 4) then 
                    WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 40-49)"
                    call abor1('Error updsoft: Use of a non compatible flag')
                  endif
                  if (ibin == 1 .and. sta(js)%iobs_qi(1,1)==-1) then 
                    sta(js)%iobs_qi(:,1:nextraflags)=0
                    call dataqc_hirs(jd,nbchan,sta(js)%iobs_qi)
                  endif
                 case (3,4,15,40,41)     ! AMSUA, AMSUB, MHS
                  if (iflag_typ /= 4) then 
                    WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 40-49)"
                    call abor1('Error updsoft: Use of a non compatible flag')
                  endif
                  sta(js)%iobs_qi(ibin,1:nextraflags)=0
                  if (.not.btest(mfbk(jd,idevt),31-8)) sta(js)%iobs_qi(ibin,1)=1 
                                                              !cloud status is a when datum_event1.contam_cld_flag@body=1
                 case (19)         ! ATMS
                  if (iflag_typ /= 4) then 
                    WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 40-49)"
                    call abor1('Error updsoft: Use of a non compatible flag')
                  endif
                  sta(js)%iobs_qi(ibin,1:nextraflags)=0
                  if (.not.btest(mfbk(jd,idevt),31-8) .and. &
                    .not.btest(mfbk(jd,idevt),31-25)) sta(js)%iobs_qi(ibin,1)=1 
                       ! base on contam_cld_flag and bad_practice
                 case (16,11,27)   ! AIRS , IASI and CrIS
                  if (iflag_typ /= 4) then
                    WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 40-49)"
                    call abor1('Error updsoft: Use of a non compatible flag')
                  endif
                    sta(js)%iobs_qi(ibin,1:nextraflags)=0
                    if (.not.btest(mfbk(jd,idevt),31-8) .and. &
                       .not.btest(mfbk(jd,idevt),31-6)) sta(js)%iobs_qi(ibin,1)=1 
                                                              !cloud status is a when datum_event1.contam_cld_flag@body=1
                 case (50,51,52,53,54,55,56,171,172,250,251,252,253,254,255,256,257,258,259)  ! CSR
                   if (iflag_typ /= 3) then
                     WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 30-39)"
                     call abor1('Error updsoft: Use of a non compatible flag')
                   endif
                   if (ibin == 1 .and. sta(js)%iobs_qi(1,1)==-1) then
                     sta(js)%iobs_qi(:,1:nextraflags)=0
                     if (ipclear_item /= nindef) then
                      if (rfbk(jd,ipclear) == nindef) then
                        lextraflags=.false.
                        WRITE(*,*)  "Warning: Data selection information is not present in your current data set"
                      else
                        call dataqc_csr(IGsensor,jd,nbchan,sta(js)%iobs_qi)
                      endif
                     endif
                   endif
                 end select
               case (215)
                if (iflag_typ /= 4) then
                  WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 40-49)"
                  call abor1('Error updsoft: Use of a non compatible flag')
                endif
                sta(js)%iobs_qi(ibin,1:nextraflags)=0
                call dataqc_mwimg(IGsensor,jd,lundef,lactive,lpassive,lrejected,lbklisted,sta(js)%iobs_qi(ibin,:))
               case (88,89,90)    ! AMVs
                 sta(js)%iobs_qi(ibin,1:nextraflags)=0
                 if (iflag_typ /= 2) then
                   WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 20-29)"
                   call abor1('Error updsoft: Use of a non compatible flag')
                 endif
                 if (iqi1_item == nindef) then
                   lextraflags=.false.
                   WRITE(*,*)  "Warning: Data selection information is not present in you current data set"
                 else
                   call dataqc_amv(IGsensor,jd,sta(js)%iobs_qi(ibin,:))
                 endif
               case (206)   
                 if (iflag_typ /= 5) then
                   WRITE(*,*)  "The flag ", sta(js)%flagsel(if), " is not compatible with these data (compatible range is 50-59)"
                   call abor1('Error updsoft: Use of a non compatible flag')
                 endif
                 if (ibin == 1 .and. sta(js)%iobs_qi(1,1)==-1) then 
                   sta(js)%iobs_qi(:,1:nextraflags)=0
                   if ((sta(js)%flagsel(if)>50 .and. isoe_item==nindef) .or. &
                     & (sta(js)%flagsel(if)==50 .and. ireo3qc_item==nindef)) then
                     lextraflags=.false.
                     WRITE(*,*)  "Warning: Data selection information is not present in your current data set"
                   else
                     call dataqc_o3(jd,nbchan,sta(js)%iobs_qi)
                   endif
                 endif
              end select
              if (iflag_typ == 5 .and. ityp /= 206) then  !day and time flags
                call solar_elevation(mfbk(jd,idate),mfbk(jd,irtim),zlon,zlat,zsun_elevation)
                sta(js)%iobs_qi(ibin,:)=0
                if (zsun_elevation .gt. 5.) then   !some toleranaces are allowed here as the solar elevation computation is not precise
                  sta(js)%iobs_qi(ibin,2)=1
                elseif (zsun_elevation .lt. -5.) then
                  sta(js)%iobs_qi(ibin,3)=1
                endif
              endif
            endif

            do iff=maxflag, 1, -1
              if ( iflag_pos == iflag_offset+iff ) then
               if (lextraflags) then
                 if (.not.lundef .and. sta(js)%iobs_qi(ibin,iff) .eq. 1) ixflag=if
               else
                 ixflag=0
               endif
              endif
            enddo
          endif

          if (ixflag == 0) CYCLE loopflag8

        ! Then, update the statistics arrays.
          lnodata=.false.
          loopitem8: do ji=1,sta(js)%nbitm

        ! Get the item value
            iitm=sta(js)%itm(ji)
            iitmloc=ifbkloc(iitm)
            if (iitmloc == nindef) then
              call abor1('Statistics requested for an undefined item. Check your params.txt and your query')
            endif
            if ( iitm .ge. 100 ) then    ! user defined diagnostics (specified in params.txt)
              zitem=rindef
              if ( iitmloc /= nindef ) then
                if ( isqlloc(iitmloc) == nindef ) then
                   call param_val(jd,iitm,zitem)
                else
                   zitem=rfbk(jd,iitmloc)
                endif
              endif
            else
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
                if (j2<jd) cycle loopstat     ! do not process same vector twice
                call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%itm(ji), &
                              rfbk(jd,idval),zitem, &
                              rfbk(j2,idval),zitem2,zitemwind)
                zitem=zitemwind
              endif
            endif

            if ( ji == 1 .and. zitem == rindef) lnodata=.true.
            if (zitem == rindef) cycle loopitem8
            if (idval_item /= nindef) then 
              if (rfbk(jd,idval) == rindef) cycle loopitem8
            endif
            if (ifcsens_item==iitm .and. (zitem==0. .or. rfbk(jd,iandp)==rindef .or. lpassive)) cycle loopitem8 

            if (ifar_item==iitm .and.  rfbk(jd,idval) .gt. 0.) cycle loopitem8   !filter out events
            if (icorn_item==iitm .and. rfbk(jd,idval).gt.0.) cycle loopitem8   !filter out events
            if (ihits_item==iitm .and. rfbk(jd,idval)==0.) cycle loopitem8   !filter out events
            if (imiss_item==iitm .and. rfbk(jd,idval)==0.) cycle loopitem8    !filter out non events 

            ldu=(ldu .and. (iitm==idval_item .or. iitm==ifgdp_item &     ! the multiplication by the obs weight is to be applied
                     .or. iitm==iandp_item .or. iitm==ibcor_item))       ! only for obs, departures and bcor


!           For each diagnostic, the total number of valid values are computed and used internally 
!           inside obstat to generate valid statistics for each diagnostic


!           Gather statistics for high res gridded stats
            if (sta(js)%highresgrib == 'y') then
             do ik=1, nbintsc
                zdp=1.
                if (ldu) zdp=dp(ibint(ik))
                if (statgridG(js)%StatG(itime,ibint(ik),ibin2,ji,ixflag)%stat2D(ilat,ilon) == grib_missing) then
                  statgridG(js)%StatG(itime,ibint(ik),ibin2,ji,ixflag)%stat2D(ilat,ilon)=0.
                  statgridG(js)%StatG(itime,ibint(ik),ibin2,ji+nparams,ixflag)%stat2D(ilat,ilon)=0.
                endif

                statgridG(js)%StatG(itime,ibint(ik),ibin2,ji,ixflag)%stat2D(ilat,ilon)=&
                   statgridG(js)%StatG(itime,ibint(ik),ibin2,ji,ixflag)%stat2D(ilat,ilon)+zitem*zdp
                statgridG(js)%StatG(itime,ibint(ik),ibin2,ji+nparams,ixflag)%stat2D(ilat,ilon)=&
                   statgridG(js)%StatG(itime,ibint(ik),ibin2,ji+nparams,ixflag)%stat2D(ilat,ilon)+(zitem*zdp)**2
                if (.not.ldu .or. lupdatecount(ik)) then
                  statgridG(js)%StatG(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag)%stat2D(ilat,ilon)=&
                   statgridG(js)%StatG(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag)%stat2D(ilat,ilon)+1
                endif
             enddo
            endif


!           Gather statistics for low res gridded stats
            if (sta(js)%lowresgrib == 'y' .and. is /= -1) then
              do ik=1, nbintsc
                 zdp=1.
                 if (ldu) zdp=dp(ibint(ik))
                 if (statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(jlat,jlon) == grib_missing) then
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(jlat,jlon)=0.
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(jlat,jlon)=0.
                 endif
                 statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(jlat,jlon)=&
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(jlat,jlon)+zitem*zdp
                 statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(jlat,jlon)=&
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(jlat,jlon)+(zitem*zdp)**2
                 if (.not.ldu .or. lupdatecount(ik)) then
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is)%stat2D(jlat,jlon)=&
                     statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is)%stat2D(jlat,jlon)+1
                 endif
                 if ( Is_all /= -1 .and. Is /= Is_all ) then       ! for all surface types if requested
                   if (statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(jlat,jlon) == grib_missing ) then
                    statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(jlat,jlon)=0.
                    statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(jlat,jlon)=0.
                   endif
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(jlat,jlon)=&
                     statgridH(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(jlat,jlon)+zitem*zdp
                   statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(jlat,jlon)=&
                     statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(jlat,jlon)+(zitem*zdp)**2
                   if (.not.ldu .or. lupdatecount(ik)) then
                     statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is_all)%stat2D(jlat,jlon)=&
                       statgridH(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is_all)%stat2D(jlat,jlon)+1
                   endif
                 endif
              enddo
            endif

!           Gather statistics for low res gridded solar time dependent stats
            if (sta(js)%solartimegrib == 'y') then
               if (statgridSOL(js)%StatH(stime,ibin,ibin2,ji,ixflag,1)%stat2D(1,1) == grib_missing) then
                 statgridSOL(js)%StatH(stime,ibin,ibin2,ji,ixflag,1)%stat2D(1,1)=0.
                 statgridSOL(js)%StatH(stime,ibin,ibin2,ji+nparams,ixflag,1)%stat2D(1,1)=0.
               endif
               statgridSOL(js)%StatH(stime,ibin,ibin2,ji,ixflag,1)%stat2D(1,1)=&
                 statgridSOL(js)%StatH(stime,ibin,ibin2,ji,ixflag,1)%stat2D(1,1)+zitem
               statgridSOL(js)%StatH(stime,ibin,ibin2,ji+nparams,ixflag,1)%stat2D(1,1)=&
                 statgridSOL(js)%StatH(stime,ibin,ibin2,ji+nparams,ixflag,1)%stat2D(1,1)+zitem**2
               statgridSOL(js)%StatH(stime,ibin,ibin2,ji+1+2*nparams,ixflag,1)%stat2D(1,1)=&
                 statgridSOL(js)%StatH(stime,ibin,ibin2,ji+1+2*nparams,ixflag,1)%stat2D(1,1)+1
            endif

!           Gather statistics for low res gridded FOV dependent stats
            if (sta(js)%fovgrib == 'y') then
              zdp=1.
              if (ldu) zdp=dp(ibin)
              if (statgridFV(js)%StatFV(itime,ibin,ji,ixflag,ibinfv)%stat2D(jlat,jlon) == grib_missing) then
                statgridFV(js)%StatFV(itime,ibin,ji,ixflag,ibinfv)%stat2D(jlat,jlon)=0.
                statgridFV(js)%StatFV(itime,ibin,ji+nparams,ixflag,ibinfv)%stat2D(jlat,jlon)=0.
              endif
              statgridFV(js)%StatFV(itime,ibin,ji,ixflag,ibinfv)%stat2D(jlat,jlon)=&
                statgridFV(js)%StatFV(itime,ibin,ji,ixflag,ibinfv)%stat2D(jlat,jlon)+zitem*zdp
              statgridFV(js)%StatFV(itime,ibin,ji+nparams,ixflag,ibinfv)%stat2D(jlat,jlon)=&
                statgridFV(js)%StatFV(itime,ibin,ji+nparams,ixflag,ibinfv)%stat2D(jlat,jlon)+(zitem*zdp)**2
              if (.not.ldu .or. lupdatecount(1)) then
                statgridFV(js)%StatFV(itime,ibin,ji+1+2*nparams,ixflag,ibinfv)%stat2D(jlat,jlon)=&
                 statgridFV(js)%StatFV(itime,ibin,ji+1+2*nparams,ixflag,ibinfv)%stat2D(jlat,jlon)+1
              endif
            endif

!           Gather statistics for target sites gridded stats
            if (sta(js)%locgrib == 'y' .and. is /= -1 .and. llocinclude) then
              do ik=1, nbintsc
                 zdp=1.
                 if (ldu) zdp=dp(ibint(ik))
                 if (statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(klat,klon) == grib_missing) then
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(klat,klon)=0.
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(klat,klon)=0.
                 endif
                 statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(klat,klon)=&
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is)%stat2D(klat,klon)+zitem*zdp
                 statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(klat,klon)=&
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is)%stat2D(klat,klon)+(zitem*zdp)**2
                 if (.not.ldu .or. lupdatecount(ik)) then
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is)%stat2D(klat,klon)=&
                     statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is)%stat2D(klat,klon)+1
                 endif
                 if ( Is_all /= -1 .and. Is /= Is_all ) then       ! for all surface types if requested
                   if (statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(klat,klon) == grib_missing ) then
                    statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(klat,klon)=0.
                    statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(klat,klon)=0.
                   endif
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(klat,klon)=&
                     statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji,ixflag,is_all)%stat2D(klat,klon)+zitem*zdp
                   statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(klat,klon)=&
                     statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+nparams,ixflag,is_all)%stat2D(klat,klon)+(zitem*zdp)**2
                   if (.not.ldu .or. lupdatecount(ik)) then
                     statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is_all)%stat2D(klat,klon)=&
                       statgridLOC(js)%StatH(itime,ibint(ik),ibin2,ji+1+2*nparams,ixflag,is_all)%stat2D(klat,klon)+1
                   endif
                 endif
              enddo
            endif
          enddo loopitem8

!         Update the data counts for all gridded stats
          if (sta(js)%highresgrib == 'y' .and. .not.lnodata) then
            do ik=1, nbintsc
             if (.not.ldu .or. lupdatecount(ik)) then
              if ( statgridG(js)%StatG(itime,ibint(ik),ibin2,1,ixflag)%stat2D(ilat,ilon) /= grib_missing   ) then
               statgridG(js)%StatG(itime,ibint(ik),ibin2,2*nparams+1,ixflag)%stat2D(ilat,ilon)=&
               statgridG(js)%StatG(itime,ibint(ik),ibin2,2*nparams+1,ixflag)%stat2D(ilat,ilon)+1
              endif
             endif
            enddo
          endif

          if (sta(js)%lowresgrib == 'y' .and. is /= -1 .and. .not.lnodata) then
            do ik=1, nbintsc
              if (.not.ldu .or. lupdatecount(ik)) then
               if ( statgridH(js)%StatH(itime,ibint(ik),ibin2,1,ixflag,is)%stat2D(jlat,jlon) /= grib_missing) then
                statgridH(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is)%stat2D(jlat,jlon)=&
                statgridH(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is)%stat2D(jlat,jlon)+1
               endif
               if (Is_all /= -1 .and. Is /= Is_all) then    ! for all surface types if requested
                if ( statgridH(js)%StatH(itime,ibint(ik),ibin2,1,ixflag,is_all)%stat2D(jlat,jlon) /= grib_missing) then
                 statgridH(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is_all)%stat2D(jlat,jlon)=&
                 statgridH(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is_all)%stat2D(jlat,jlon)+1
                endif
               endif
              endif
            enddo
          endif

          if (sta(js)%solartimegrib == 'y' .and. .not.lnodata) then
             if (statgridSOL(js)%StatH(stime,ibin,ibin2,1,ixflag,1)%stat2D(1,1) /= grib_missing) then
               statgridSOL(js)%StatH(stime,ibin,ibin2,2*nparams+1,ixflag,1)%stat2D(1,1)=&
               statgridSOL(js)%StatH(stime,ibin,ibin2,2*nparams+1,ixflag,1)%stat2D(1,1)+1
              endif
          endif

          if (sta(js)%fovgrib == 'y' .and. .not.lnodata) then
           do ik=1, nbintsc
            if (.not.ldu .or. lupdatecount(ik)) then
             if (statgridFV(js)%StatFV(itime,ibint(ik),1,ixflag,ibinfv)%stat2D(jlat,jlon) /= grib_missing) then
               statgridFV(js)%StatFV(itime,ibint(ik),2*nparams+1,ixflag,ibinfv)%stat2D(jlat,jlon)=&
               statgridFV(js)%StatFV(itime,ibint(ik),2*nparams+1,ixflag,ibinfv)%stat2D(jlat,jlon)+1
             endif
            endif
           enddo
          endif

          if (sta(js)%locgrib == 'y' .and. is /= -1 .and. .not.lnodata .and. llocinclude) then
            do ik=1, nbintsc
              if (.not.ldu .or. lupdatecount(ik)) then
               if (statgridLOC(js)%StatH(itime,ibint(ik),ibin2,1,ixflag,is)%stat2D(klat,klon) /= grib_missing) then
                statgridLOC(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is)%stat2D(klat,klon)=&
                statgridLOC(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is)%stat2D(klat,klon)+1
               endif
               if (Is_all /= -1 .and. Is /= Is_all) then    ! for all surface types if requested
                if (statgridLOC(js)%StatH(itime,ibint(ik),ibin2,1,ixflag,is_all)%stat2D(klat,klon) /= grib_missing) then
                 statgridLOC(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is_all)%stat2D(klat,klon)=&
                 statgridLOC(js)%StatH(itime,ibint(ik),ibin2,2*nparams+1,ixflag,is_all)%stat2D(klat,klon)+1
                endif
               endif
              endif
            enddo
          endif

!         Gathering of scatter data statistics

          if (sta(js)%scatwrite == 'y' ) then

           loopareas: do ia=1, sta(js)%nbscatareas

            lscatinclude=.false.
            if (sta(js)%scatareas(ia) .ne. 'GLOBE') then
              if (zlat.ge.sta(js)%scatsouth(ia) .and. zlat.le.sta(js)%scatnorth(ia)) then
                if ( sta(js)%scatwest(ia) .gt. sta(js)%scateast(ia) ) then
                 if ( zlon .ge. sta(js)%scatwest(ia) .or. zlon .le. sta(js)%scateast(ia)) lscatinclude=.true.
                else
                 if (zlon.ge.sta(js)%scatwest(ia) .and. zlon.le.sta(js)%scateast(ia)) lscatinclude=.true.
                endif
              endif
            else
              lscatinclude=.true.
            endif

            if (.not.lscatinclude) cycle loopareas


            loopscat: do jj=1, sta(js)%nbscateritems

              do ik=1, nbintsc

                if (sta(js)%lscatitem(ibint(ik),jj) ) then
  
                  iitm=sta(js)%scatitemx(jj)
                  iitmloc=ifbkloc(iitm)
                  if ( iitm .ge. 100 ) then
                    zitem=rindef
                    if ( iitmloc /= nindef ) then
                      if ( isqlloc(iitmloc) == nindef ) then
                         call param_val(jd,iitm,zitem)
                      else
                         zitem=rfbk(jd,iitmloc)
                      endif
                    endif
                    zx=zitem
                  else
                    if (iitm == 80) then      ! FG value
                      zitem=rfbk(jd,ifbkloc(idval_item))-rfbk(jd,ifbkloc(ifgdp_item))
                      if (lwind) zitem2=rfbk(j2,ifbkloc(idval_item))-rfbk(j2,ifbkloc(ifgdp_item))
                    elseif (iitm == 90) then  ! AN value
                      zitem=rfbk(jd,ifbkloc(idval_item))-rfbk(jd,ifbkloc(iandp_item))
                      if (lwind) zitem2=rfbk(j2,ifbkloc(idval_item))-rfbk(j2,ifbkloc(iandp_item))
                    else
                      if (iitmloc<=nbfbk_real+nbfbk_int) then
                         zitem=rfbk(jd,iitmloc)
                         if (lwind) zitem2=rfbk(j2,iitmloc)
                      else
                         zitem=zvitem(iitmloc)
                         if (lwind) zitem2=zvitem2(iitmloc)
                      endif
                    endif
                    if (lwind) then
                      if (j2<jd) cycle loopscat     ! do not process same vector twice
                      call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%scatitemx(jj), &
                          rfbk(jd,idval),zitem, &
                          rfbk(j2,idval),zitem2,zitemwind)
                      zx=zitemwind
                    else
                      zx=zitem
                    endif
                    if (ldu .and. (iitm==idval_item .or. iitm==ifgdp_item &
                     .or. iitm==iandp_item .or. iitm==ibcor_item) .and. zx/=rindef) zx=zx*dp(ibint(ik))
                  endif
  
                  iitm=sta(js)%scatitemy(jj)
                  iitmloc=ifbkloc(iitm)
                  if ( iitm .ge. 100 ) then
                    zitem=rindef
                    if ( iitmloc /= nindef ) then
                      if ( isqlloc(iitmloc) == nindef ) then
                         call param_val(jd,iitm,zitem)
                      else
                         zitem=rfbk(jd,iitmloc)
                      endif
                    endif
                    zy=zitem
                  else
                    if (iitm == 80) then
                      zitem=rfbk(jd,ifbkloc(idval_item))-rfbk(jd,ifbkloc(ifgdp_item))
                      if (lwind) zitem2=rfbk(j2,ifbkloc(idval_item))-rfbk(j2,ifbkloc(ifgdp_item))
                    elseif (iitm == 90) then
                      zitem=rfbk(jd,ifbkloc(idval_item))-rfbk(jd,ifbkloc(iandp_item))
                      if (lwind) zitem2=rfbk(j2,ifbkloc(idval_item))-rfbk(j2,ifbkloc(iandp_item))
                    else
                      if (iitmloc<=nbfbk_real+nbfbk_int) then
                         zitem=rfbk(jd,iitmloc)
                         if (lwind) zitem2=rfbk(j2,iitmloc)
                      else
                         zitem=zvitem(iitmloc)
                         if (lwind) zitem2=zvitem2(iitmloc)
                      endif
                    endif
                    if (lwind) then
                      if (j2<jd) cycle loopscat     ! do not process same vector twice
                      call winditem(sta(js)%ispeed,sta(js)%idirec,sta(js)%isvect,sta(js)%scatitemy(jj), &
                         rfbk(jd,idval),zitem, &
                         rfbk(j2,idval),zitem2,zitemwind)
                      zy=zitemwind
                    else
                      zy=zitem
                    endif
                    if (ldu .and. (iitm==idval_item .or. iitm==ifgdp_item &
                     .or. iitm==iandp_item .or. iitm==ibcor_item) .and. zy/=rindef) zy=zy*dp(ibint(ik))
                  endif
  
                  if ( zy == rindef  .or. zx == rindef )  cycle loopscat
  
                  zbinx_min=statscat(js)%ScatG(ia,ibint(ik),jj)%zbinx(0)
                  zbiny_min=statscat(js)%ScatG(ia,ibint(ik),jj)%zbiny(0)
                  zbinx_max=statscat(js)%ScatG(ia,ibint(ik),jj)%zbinx(statscat(js)%ScatG(ia,ibint(ik),jj)%nxscat)
                  zbiny_max=statscat(js)%ScatG(ia,ibint(ik),jj)%zbiny(statscat(js)%ScatG(ia,ibint(ik),jj)%nyscat)
  
                  if ( zx < zbinx_min .or. zx > zbinx_max .or. &
                     zy < zbiny_min .or. zy > zbiny_max )  cycle loopscat
  
                  ibinx=int((zx-zbinx_min)/statscat(js)%ScatG(ia,ibint(ik),jj)%zincx)+1
                  ibinx=MAX(1,min(statscat(js)%ScatG(ia,ibint(ik),jj)%nxscat,ibinx))
                  ibiny=int((zy-zbiny_min)/statscat(js)%ScatG(ia,ibint(ik),jj)%zincy)+1
                  ibiny=MAX(1,min(statscat(js)%ScatG(ia,ibint(ik),jj)%nyscat,ibiny))
  
                  statscat(js)%ScatG(ia,ibint(ik),jj)%scat4D(ixflag,ibinx,ibiny)=&
                      statscat(js)%ScatG(ia,ibint(ik),jj)%scat4D(ixflag,ibinx,ibiny)+1
  
  
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zmaxx(ixflag)=max(statscat(js)%ScatG(ia,ibint(ik),jj)%zmaxx(ixflag),zx)
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zmaxy(ixflag)=max(statscat(js)%ScatG(ia,ibint(ik),jj)%zmaxy(ixflag),zy)
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zminx(ixflag)=min(statscat(js)%ScatG(ia,ibint(ik),jj)%zminx(ixflag),zx)
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zminy(ixflag)=min(statscat(js)%ScatG(ia,ibint(ik),jj)%zminy(ixflag),zy)
    
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumx(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumx(ixflag)+zx
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumy(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumy(ixflag)+zy
    
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxx(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxx(ixflag)+zx*zx
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumyy(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumyy(ixflag)+zy*zy
  
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxy(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxy(ixflag)+zx*zy
                  statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxy2(ixflag)=statscat(js)%ScatG(ia,ibint(ik),jj)%zsumxy2(ixflag)+&
                             (zy - zx)*(zy - zx)
                 endif
              enddo
            enddo loopscat
           enddo loopareas


          endif

      enddo loopflag8
      if (ldu) then 
        do ik=1, nbintsc
          if (.not.lnextfov(js,ibint(ik))) lnextfov(js,ibint(ik))=.true.
        enddo
      endif
      if (allocated(lupdatecount)) deallocate(lupdatecount)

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
                  !!if (btest(mfbk(jd,idevt),31-12 )) cstatus='rejbyT'
                  !!if (btest(mfbk(jd,idevt),31-14 )) cstatus='rejvcons'
                  !!if (btest(mfbk(jd,idevt),31-17)) cstatus='rejdupli'
                  !!if (btest(mfbk(jd,idevt),31-19)) cstatus='rejredlv'
                  !!if (btest(mfbk(jd,idevt),31-23)) cstatus='rejfgchk'
                  !!if (btest(mfbk(jd,idevt),31-27)) cstatus='rejRDB'
                  !!if (btest(mfbk(jd,idevt),31-11 )) cstatus='rejrept'
                !!endif
                !!if (mfbk(jd,irevt)/=nindef) then
                  !!if (btest(mfbk(jd,irevt),31-28)) cstatus='rejthin'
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
         lnotvcons = btest(mfbk(jd,idevt),31-14)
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

         write(iscatterid,'(i9,1x,i2,1x,i5,1x,i2,1x,i10,1x,f7.3,1x,f8.3,1x,f8.2,1x, &
          &   3(E11.5,1x),I2,1x,I5,1x,I2,1x,I5,1x,I3,1x,6(I1,1x))') &
          &   itypwrite,ilayer,ibufrpar,sta(js)%flagsel(1),idatecycle,rfbk(jd,irlat),rfbk(jd,irlon), &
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
    
