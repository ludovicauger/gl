subroutine updsoft

!              Update soft statistics according to associated filters

use globvar
use obsdata
use statsoft
implicit none
integer k1,k2,k3,jd,ityp,ipar,iins,iitm,js,istatus,iflag,jj,ibin,jp,ji,j2
integer ihhmm
real zitem,zitem2,zitemwind,zlowinc,zit(10)
real ztime,zlat,zlon,zpre,zreal,zffm,zhour,zhmod
real zvitem(nbfbk+1:nbfbk+nvirtual)   !virtual items
real zvitem2(nbfbk+1:nbfbk+nvirtual)   !virtual items for other wind component
character(len=8) :: cstatus  ! clear-text status for obs listing
character*100 cfmt

logical ltypok,lparok,litmok,lpassive,lactive,lbest,lrejected,lbklisted,lundef
logical lfgqcflagged, lnotvcons, lfgrejected
logical linstok,lwind
logical loddbin          ! true if the histogram has an odd number of bins

if (iverb>1) print*,'updsoft: start'

! start timer
call system_clock(k1,k2,k3)
ztime=0. ; if (k3/=0) ztime=float(k1)/float(k2)
ztprev=ztime

loopdata : do jd=1,nbdata
  if (iverb>2) print*,'updsoft: loopdata index=',jd
  ityp=int(zfbk(jd,irtyp))
  ipar=int(zfbk(jd,idtyp))
  iins=int(zfbk(jd,irins))
  zlat=zfbk(jd,irlat) ; zlon=zfbk(jd,irlon)
  if (zfbk(jd,idsta)==rindef) then
    lundef=.true.  ! protect against obs that do not have a status
  else
    lundef=.false.
    istatus=int(zfbk(jd,idsta))
    lactive=  btest(istatus,31-30)
    lpassive= btest(istatus,31-29)
    lrejected=btest(istatus,31-28)
    lbklisted=btest(istatus,31-27)
  endif

  loopstat : do js=1,insdef
    if (iverb>2) print*,'updsoft: loopstat index js=',js
    if (sta(js)%kind==7) cycle loopstat  ! no processing for pagebreak

    !    Filter the data

    if ((zlat>sta(js)%north).or.(zlat<=sta(js)%south)) cycle loopstat
    if (sta(js)%east>sta(js)%west) then
      if ((zlon>sta(js)%east ).or.(zlon<=sta(js)%west )) cycle loopstat
    else  ! if the domain spans the dateline, W>E
      if ((zlon<sta(js)%west).and.(zlon>sta(js)%east)) cycle loopstat
    endif
    if ((sta(js)%vmin/=-rindef).and.(sta(js)%vmax/=rindef)) then
      zpre=zfbk(jd,idpre)
      if ((zpre<sta(js)%vmin).or.(zpre>=sta(js)%vmax)) cycle loopstat
    endif
    
    ! Filter with respect to flag spec
    if (sta(js)%flagsel==1) then        ! filter active obs only --------
      if (lundef) cycle loopstat
      if (.not.lactive) cycle loopstat
    elseif (sta(js)%flagsel==2) then    ! accept all obs ----------------
      ! all obs selected, no filtering
    elseif (sta(js)%flagsel==3) then    ! filter not active obs only ----
      if (lundef) cycle loopstat
      if (lactive) cycle loopstat
    elseif (sta(js)%flagsel==4) then    ! best active wind --------------
      if (lundef) cycle loopstat
      if (.not.lactive) cycle loopstat
      if (zfbk(jd,idflg)==rindef) cycle loopstat
      iflag=int(zfbk(jd,idflg))        ! must be best wind
      lbest=btest(iflag,31-15)
      if (.not.lbest) cycle loopstat
    elseif (sta(js)%flagsel==5) then    ! used obs ----------------------
      if (lundef) cycle loopstat
      if (.not.(lactive.and..not.lrejected)) cycle loopstat
    elseif (sta(js)%flagsel==6) then    ! varqc-rejected obs ------------
      if (lundef) cycle loopstat
      if (.not.(lactive.and.lrejected)) cycle loopstat
    elseif (sta(js)%flagsel==7) then    ! blacklisted obs ---------------
      if (lundef) cycle loopstat
      if (.not.lbklisted) cycle loopstat
    elseif (sta(js)%flagsel==8) then    ! failed obs --------------------
      if (lundef) cycle loopstat
      if (.not.(lrejected.and..not.lbklisted)) cycle loopstat
    elseif (sta(js)%flagsel==9) then    ! not fg-rejected obs --------
      if (lundef) cycle loopstat
      if (zfbk(jd,idflg)==rindef) cycle loopstat
      iflag=int(zfbk(jd,idflg))        ! check if fg QC flag is 2 or 3
      lfgqcflagged= btest(iflag,31-(24+2)) .or. &
                   & btest(iflag,31-(24+3))
      if (zfbk(jd,idevt)==rindef) cycle loopstat
      lnotvcons = btest(int(zfbk(jd,idevt)),31-9)
      lfgrejected = lrejected .and. (lfgqcflagged .or. lnotvcons)
      if (lfgrejected) cycle loopstat
    endif

    ! Filter with respect to type, param, inst spec
    ltypok=.false. 
    if (sta(js)%typ(1)==999.) ltypok=.true.
    do jj=1,sta(js)%nbtyp
      if (ityp==sta(js)%typ(jj)) ltypok=.true.
    enddo 
    if (.not.ltypok) cycle loopstat
    !
    lparok=.false.
    if (sta(js)%par(1)==999.) lparok=.true.
    do jj=1,sta(js)%nbpar
      if (ipar==sta(js)%par(jj)) lparok=.true.
    enddo
    if (.not.lparok) cycle loopstat
    !
    linstok=.false.
    if (sta(js)%instrum(1)==999.) linstok=.true.
    do jj=1,sta(js)%nbins
      if (iins==sta(js)%instrum(jj)) linstok=.true.
    enddo
    if (.not.linstok) cycle loopstat

         ! The data has been selected. Prepare for wind processing.
    !
    lwind=((sta(js)%ispeed).or.(sta(js)%isvect))
    if (lwind) then
      ! prepare for wind processing:
      ! find the other wind component (if not found, abort)
      ! assuming U comes before V
      j2=jd
      if ((ipar==11003).and.zfbk(min(jd+1,nbdata),idtyp)==11004) j2=jd+1
      if ((ipar==11004).and.zfbk(max(jd-1,1)     ,idtyp)==11003) j2=jd-1
      if ((ipar==11192).and.zfbk(min(jd+1,nbdata),idtyp)==11193) j2=jd+1
      if ((ipar==11193).and.zfbk(max(jd-1,1)     ,idtyp)==11192) j2=jd-1
      j2=min(max(1,j2),nbdata)  ! security
      if (j2==jd) then
        print*,'updsoft error: wind vector processing was requested'
        print*,'               but V does not follow U.'
        print*,'updsoft statindex=',js,' typ=',ityp
        call abor1('updsoft: Error - V does not follow U')
      endif
    endif

         !Generate the virtual items.

    zvitem(:)=rindef ; zvitem2(:)=rindef    ! Security
    !
    ! iubfg=background departure against un-bias-corrected observation
    if ((zfbk(jd,ifgdp)/=rindef).and.(zfbk(jd,ibcor)/=rindef)) then
      zvitem(iubfg)=zfbk(jd,ifgdp)+zfbk(jd,ibcor)
      if (lwind) zvitem2(iubfg)=zfbk(j2,ifgdp)+zfbk(j2,ibcor)
    endif
    !
    ! iwind=observed wind speed (same for both components !)
    if (lwind) then
      zvitem(iwind)=sqrt(zfbk(jd,idval)**2+zfbk(j2,idval)**2)
      zvitem2(iwind)=sqrt(zfbk(jd,idval)**2+zfbk(j2,idval)**2)
    endif
    !
    ! inccv=incremental convergence in 1st inner loop
    ! done only for large enough increments
    !  Encoding precision for bufr feedback was on 990323:
    !  0.1K, 0.1m/s, 1%RH, .1hPa, q<1.e-5kg/kg, gz<1m2s-2
    if ((zfbk(jd,ifgdp)/=rindef).and.(zfbk(jd,il1dp)/=rindef).and. &
        (zfbk(jd,ih1dp)/=rindef).and.(zfbk(jd,iober)/=rindef)) then
      zlowinc=(zfbk(jd,ifgdp)-zfbk(jd,il1dp))  ! lores increment 1
      if ((zfbk(jd,iober)>0.).and.(zlowinc>zfbk(jd,iober)/5.)) then
        zvitem(inccv)=(zfbk(jd,ifgdp)-zfbk(jd,ih1dp))/zlowinc
      endif
    endif
    if (lwind) then
      if ((zfbk(j2,ifgdp)/=rindef).and.(zfbk(j2,il1dp)/=rindef).and. &
        (zfbk(j2,ih1dp)/=rindef).and.(zfbk(j2,iober)/=rindef)) then
        zlowinc=(zfbk(j2,ifgdp)-zfbk(j2,il1dp))  ! lores increment 1
        if ((zfbk(j2,iober)>0.).and.(zlowinc>zfbk(j2,iober)/5.)) then
          zvitem2(inccv)=(zfbk(j2,ifgdp)-zfbk(j2,ih1dp))/zlowinc
        endif
      endif
    endif
    !
    ! ibent=Bennett's diagnostic i.e. normalised bg departure
    if ((zfbk(jd,ifgdp)/=rindef).and.(zfbk(jd,ifger)/=rindef).and. &
        (zfbk(jd,iober)/=rindef)) then
      if (min(zfbk(jd,ifger),zfbk(jd,iober))>abs(zfbk(jd,ifgdp))/10000.) then
        zvitem(ibent)=zfbk(jd,ifgdp)/sqrt(zfbk(jd,ifger)**2+zfbk(jd,iober)**2)
      endif
      if (lwind) then
        if (lwind.and.(zfbk(j2,ifgdp)/=rindef).and. &
            min(zfbk(jd,ifger),zfbk(jd,iober))>abs(zfbk(j2,ifgdp))/10000.) then
         zvitem2(ibent)=zfbk(j2,ifgdp)/sqrt(zfbk(jd,ifger)**2+zfbk(jd,iober)**2)
        endif
      endif
    endif
    !
    ! iafit=normalised analysis fit i.e. an departure div by sigma-o
    if ((zfbk(jd,iandp)/=rindef).and.(zfbk(jd,iober)/=rindef)) then
      if (zfbk(jd,iober)>abs(zfbk(jd,iandp))/10000.) then
        zvitem(iafit)=zfbk(jd,iandp)/zfbk(jd,iober)
        if (lwind) then
          if (zfbk(j2,iandp)/=rindef) then 
            zvitem2(iafit)=zfbk(j2,iandp)/zfbk(jd,iober)
          endif
        endif
      endif
    endif
  
    if (sta(js)%kind==1) then

      ! ---- Update classic rms plot stats. ---------------------------

      ! First, locate pressure bin if nbbin=0, otherwise set bin index 
      if (sta(js)%nbbin==0) then  !find pressure bin defined by zrmstop/zrmsbot
        ibin=nindef
        zpre=zfbk(jd,idpre)/100.
        if (zpre==rindef) call abor1('updsoft:undefined data pressure')
        do jp=1,inpress
          ! the inequalitites are chosen to reproduce the rmsstat behaviour
          if ( (zpre>=zrmstop(jp)).and.(zpre<zrmsbot(jp)) ) ibin=jp
        enddo
        if (ibin==nindef) call abor1('updsoft:cannot locate pressure bin')
        if (iverb>2) print*,'updsoft:data ',jd,' selected at p=',zrmspress(ibin)
      else 
        if (sta(js)%coorditem==0) then  
          !the default bin index is the vertcoord itself i.e. the channel index
          ibin=int(zfbk(jd,idpre))
        else
          ! the binning is according to parameter sta(js)%coorditem
          if (sta(js)%coorditem<=nbfbk) then
            zpre=zfbk(jd,sta(js)%coorditem)
          elseif ((sta(js)%coorditem>nbfbk).and. &
                  (sta(js)%coorditem<=nbfbk+nvirtual)) then
            zpre=zvitem(sta(js)%coorditem)
          else
            call abor1('Error updsoft:coorditem is out of bounds.')
          endif
          zreal=(zpre-sta(js)%refval)/sta(js)%sizebin
          ibin=floor(zreal) + 1
        endif
        ibin=max(1,min(ibin,sta(js)%nbbin))    ! extremal bins catch outsiders 
      endif

      ! Then, update the statistics arrays.
      loopitem1: do ji=1,sta(js)%nbitm

        ! Get the item value
        iitm=sta(js)%itm(ji)
        if (iitm<=nbfbk) then
          zitem=zfbk(jd,iitm) ; if (lwind) zitem2=zfbk(j2,iitm)
        else
          zitem=zvitem(iitm) ; if (lwind) zitem2=zvitem2(iitm)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem1     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%isvect,sta(js)%itm(ji), &
                        zfbk(jd,idval),zitem, &
                        zfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if (zitem/=rindef) then
          sta(js)%stat(ibin,ji,idxmin)=min(sta(js)%stat(ibin,ji,idxmin),zitem)
          sta(js)%stat(ibin,ji,idxmax)=max(sta(js)%stat(ibin,ji,idxmax),zitem)
          sta(js)%stat(ibin,ji,idxavg)=sta(js)%stat(ibin,ji,idxavg)+zitem
          sta(js)%stat(ibin,ji,idxrms)=sta(js)%stat(ibin,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,ji)=sta(js)%pop(ibin,ji)+1
        endif
      enddo loopitem1

    elseif (sta(js)%kind==2) then

           ! ---- Update classic histogram plot stats. ------------------

      loddbin=.false.
      if (mod(sta(js)%nbbin,2)==1) loddbin=.true.
      loopitem2 : do ji=1,sta(js)%nbitm

        ! Get the item value
        iitm=sta(js)%itm(ji)
        if (iitm<=nbfbk) then
          zitem=zfbk(jd,iitm) ; if (lwind) zitem2=zfbk(j2,iitm)
        else
          zitem=zvitem(iitm) ; if (lwind) zitem2=zvitem2(iitm)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem2     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%isvect,sta(js)%itm(ji), &
                        zfbk(jd,idval),zitem, &
                        zfbk(j2,idval),zitem2,zitemwind)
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
          sta(js)%stat(1,ji,idxmin)=min(sta(js)%stat(1,ji,idxmin),zitem)
          sta(js)%stat(1,ji,idxmax)=max(sta(js)%stat(1,ji,idxmax),zitem)
          sta(js)%stat(1,ji,idxavg)=sta(js)%stat(1,ji,idxavg)+zitem
          sta(js)%stat(1,ji,idxrms)=sta(js)%stat(1,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,ji)=sta(js)%pop(ibin,ji)+1
        endif
      enddo loopitem2

    elseif (sta(js)%kind==3) then

     ! ----- Update simple usage chart. ---------------------------

!      call updsoftuse(jd,j2,js,lundef,lactive,lrejected,lpassive,lbklisted, &
!                      zvitem,zvitem2)
      loopitem : do ji=1,sta(js)%nbitm
        ! Get the item value
        iitm=sta(js)%itm(ji)
        if (iitm<=nbfbk) then
          zitem=zfbk(jd,iitm) ; if (lwind) zitem2=zfbk(j2,iitm)
        else
          zitem=zvitem(iitm) ; if (lwind) zitem2=zvitem2(iitm)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%isvect,sta(js)%itm(ji), &
                        zfbk(jd,idval),zitem, &
                        zfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if ((zitem/=rindef).and..not.lundef) then
          sta(js)%stat(1,ji,idxmin)=min(sta(js)%stat(1,ji,idxmin),zitem)
          sta(js)%stat(1,ji,idxmax)=max(sta(js)%stat(1,ji,idxmax),zitem)
          sta(js)%stat(1,ji,idxavg)=sta(js)%stat(1,ji,idxavg)+zitem
          sta(js)%stat(1,ji,idxrms)=sta(js)%stat(1,ji,idxrms)+zitem**2
          if (lactive.and..not.lrejected) then
            sta(js)%stat(2,ji,idxmin)=min(sta(js)%stat(2,ji,idxmin),zitem)
            sta(js)%stat(2,ji,idxmax)=max(sta(js)%stat(2,ji,idxmax),zitem)
            sta(js)%stat(2,ji,idxavg)=sta(js)%stat(2,ji,idxavg)+zitem
            sta(js)%stat(2,ji,idxrms)=sta(js)%stat(2,ji,idxrms)+zitem**2
          endif
          sta(js)%pop(idxtot,ji)=sta(js)%pop(idxtot,ji)+1
          if(lpassive)     sta(js)%pop(idxpas,ji)=sta(js)%pop(idxpas,ji)+1
          if(lbklisted)    sta(js)%pop(idxblk,ji)=sta(js)%pop(idxblk,ji)+1
          if (lrejected.and..not.lbklisted) &
                           sta(js)%pop(idxfai,ji)=sta(js)%pop(idxfai,ji)+1
          if (lactive.and..not.lrejected) &
                           sta(js)%pop(idxuse,ji)=sta(js)%pop(idxuse,ji)+1
          if (lactive.and.lrejected) &
                           sta(js)%pop(idxvqc,ji)=sta(js)%pop(idxvqc,ji)+1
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
        if (lpassive) then ; cstatus='passive'
        else
          if (lbklisted) then
            if (.not.lactive.and.lrejected)      cstatus='blkbad'
            if (.not.lactive.and..not.lrejected) cstatus='blkgood'
          else
            if (lactive.and..not.lrejected) cstatus='used'
            if (lactive.and.lrejected)      cstatus='rejvarqc'
            if (.not.lactive.and.lrejected) then
              cstatus='rej'
              ! further explanation of rejection of non-blaklisted data
              ! using the datum & report events, the most likely is last
              if (zfbk(jd,idevt)/=rindef) then
                if (btest(int(zfbk(jd,idevt)),31-6 )) cstatus='rejbyT'
                if (btest(int(zfbk(jd,idevt)),31-9 )) cstatus='rejvcons'
                if (btest(int(zfbk(jd,idevt)),31-13)) cstatus='rejdupli'
                if (btest(int(zfbk(jd,idevt)),31-17)) cstatus='rejredlv'
                if (btest(int(zfbk(jd,idevt)),31-21)) cstatus='rejfgchk'
                if (btest(int(zfbk(jd,idevt)),31-27)) cstatus='rejRDB'
                if (btest(int(zfbk(jd,idevt)),31-5 )) cstatus='rejrept'
              endif
              if (zfbk(jd,irevt)/=rindef) then
                if (btest(int(zfbk(jd,irevt)),31-23)) cstatus='rejthin'
              endif
            endif
          endif
        endif
      endif
  
      ! print listing, mimicking Metview geopoints
      cfmt='(i3,''#'',f7.2,f8.2,x,i7,x,i8,x,i4.4,'
      do jj=1,sta(js)%nbitm
        cfmt=trim(cfmt)//'x,f11.3,'
      enddo
      cfmt=trim(cfmt)//'x,a8,x,a10)'
      ihhmm=100*int(zfbk(jd,irtim))+int(60.*mod(zfbk(jd,irtim),1.))
      zit(:)=0.
      do ji=1,min(sta(js)%nbitm,10)
        iitm=sta(js)%itm(ji)
        if (iitm<=nbfbk) then
          zit(ji)=zfbk(jd,iitm) ; if (lwind) zitem2=zfbk(j2,iitm)
        else
          zit(ji)=zvitem(iitm) ; if (lwind) zitem2=zvitem2(iitm)
        endif
      enddo
      write(igeop,cfmt) js, &
             zfbk(jd,irlat),zfbk(jd,irlon),int(zfbk(jd,idpre)), &
             int(zfbk(jd,idate)),ihhmm,  &
             (zit(jj),jj=1,min(sta(js)%nbitm,10) ), &
             cstatus,zstid(jd)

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
      zhour=zfbk(jd,irtim)
      if ((zhour<0.).or.(zhour>24.)) then
        print*,'updsoft error: time of obs (hours)=',zhour
        call abor1('Error updsoft: impossible observation time.')
      endif
      ! time is counted with respect to refval which is the start of 1st bin.
      ! times out of range are taken modulo nbbin*sizebin.
      if (abs(sta(js)%sizebin)<0.1) &
        call abor1('Error updsoft: too small bin size.')
! This yields homogeneous bins
!      ibin=1+int( modulo(zhour-sta(js)%refval, &
!                         sta(js)%sizebin*sta(js)%nbbin)/sta(js)%sizebin )
! This yields half-sized bins on the edges, like the 4D-Var timeslotting
! We shift the time slightly to ensure the slot end is included
      zhmod=modulo(zhour-sta(js)%refval-0.0001, &
                   (sta(js)%nbbin-1.)*sta(js)%sizebin)
      ibin=int(1.5+zhmod/sta(js)%sizebin)
      if ((ibin<1).or.(ibin>sta(js)%nbbin)) &
        call abor1('Error updsoft: erroneous internal timebin computation.')
      !
      ! Then, update the statistics arrays.
      loopitem5 : do ji=1,sta(js)%nbitm
        ! Get the item value
        iitm=sta(js)%itm(ji)
        if (iitm<=nbfbk) then
          zitem=zfbk(jd,iitm) ; if (lwind) zitem2=zfbk(j2,iitm)
        else
          zitem=zvitem(iitm) ; if (lwind) zitem2=zvitem2(iitm)
        endif
        if (lwind) then  ! vector wind item
          if (j2<jd) cycle loopitem5     ! do not process same vector twice
          call winditem(sta(js)%ispeed,sta(js)%isvect,sta(js)%itm(ji), &
                        zfbk(jd,idval),zitem, &
                        zfbk(j2,idval),zitem2,zitemwind)
          zitem=zitemwind
        endif

        if (zitem/=rindef) then
          sta(js)%stat(ibin,ji,idxmin)=min(sta(js)%stat(ibin,ji,idxmin),zitem)
          sta(js)%stat(ibin,ji,idxmax)=max(sta(js)%stat(ibin,ji,idxmax),zitem)
          sta(js)%stat(ibin,ji,idxavg)=sta(js)%stat(ibin,ji,idxavg)+zitem
          sta(js)%stat(ibin,ji,idxrms)=sta(js)%stat(ibin,ji,idxrms)+zitem**2
          sta(js)%pop(ibin,ji)=sta(js)%pop(ibin,ji)+1
        endif
      enddo loopitem5
!
    elseif (sta(js)%kind==6) then

     ! -------- Update autocovariance stats. ------------------------

     ! not implemented yet, sorry (need to store all relevant data
     ! into a quick-access structure to compute covs between all related
     ! couples)

    endif

  enddo loopstat
enddo loopdata

! stop timer
call system_clock(k1,k2,k3)
ztime=0. ; if (k3/=0) ztime=float(k1)/float(k2)
if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
ztsoft=ztsoft+ztime-ztprev

if (iverb>1) print*,'updsoft: return'
return
end
