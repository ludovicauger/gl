subroutine plotrms(js,js2,xdim,ydim,ctypar,cpif,lpublish,ldairs,ldiasi,ldplotbias)

   ! Generate a classic rms plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli          Add support for plotting sqrt of diagnostics:
  !                           do not plot any RMS results if sqrt is required
  !                           (only the mean makes sense)
  ! 20080214 P. Poli          Fix bug when plotting overlay symbols
  ! 20080416 P. Poli          Add support for RADAR WIND

use globvar
use general
use obsdata
use statsoft
use bufrcodes

implicit none

integer, intent(in) :: js,js2   ! index of soft stat to plot
character (len=*), intent(in) :: ctypar,cpif  !plot title strings summarizing 
                                ! (type,area) and (param,instr,flagselector)
real, intent(in) :: xdim,ydim   ! dimension of allocated plot page
logical, intent(in) :: lpublish ! alters plot for publishing
logical, intent(in) :: ldairs   ! airs data
logical, intent(in) :: ldiasi   ! iasi data
logical, intent(in) :: ldplotbias ! plot bias curves

integer inbin,ityp,ipar      ! actual number of bins, obs type, par
integer inbinpop
integer ileg,itop            ! legend line counter, top press idx
character (len=9), allocatable :: cbin(:) ! pressure or bin name string
character (len=20), allocatable :: cpop(:),cpop2(:)

real, allocatable :: zvalx(:),zvaly(:)
real, allocatable :: ztrimvalx(:),ztrimvaly(:)
real, allocatable :: ztrimvalx2(:),ztrimvaly2(:)
integer itrim, itrim2, iprev
integer, allocatable :: itrimloc(:), itrimloc2(:)

real, parameter :: xamtitle=0.61   ! amount of X space dedicated to title
real, parameter :: yamtitle=0.2     ! amount of Y space dedicated to title
!!real, parameter :: xampop=0.1    ! amount of X space dedicated to population
real, parameter :: xampop=0.13    ! amount of X space dedicated to population
real, parameter :: zgap=0.1       ! amount of x & y space used as margin
                                  ! for axes
                                  ! around 2nd row because of axis overflow
real zval,xmin,xmax,xint,xunit    ! min,max,interval,unit for x-axes
integer, parameter :: itmpop=1     ! item from which the population is printed
character (len=30) :: cleg        ! Magics param name for legend text
integer idxitm                    ! item index in cobit
logical lisol                     ! true if any data is isolated
logical lscale                    ! plot scaled x-units
logical llpreslayer               ! Identify if pressure layer or channel 
character (len=8) :: cscale       ! Text unit for x-axis
integer jp,jp2,jitm,ipop,ipop2,ipb,ipa,ipopb,ipopa,ithick1,ithick2,iins,ival
integer jch,ibot,inumbdiff,itm2loc,istyle,i2style
integer jj, inumticks, ibufrtyp, ibufrpar, isb,ilower,iupper,isum,isum2
character (len=10) :: clplstyle1,clplstyle2 
character (len=15) :: clplcolour1,clplcolour2
real zzz,ztop,zbot,ztick,zbinsize,zmin,zmax,zbin
real, parameter :: zeps=1.E-15
logical lloverlay_save,llbufr,llgps,llnormalized,llsquareroot,llradarwindelvaz,llradarreflelvaz
logical llradarhure
logical, allocatable :: llplotchannel(:) ! selects which channels are plotted
logical, allocatable :: llplotchannel2(:) ! selects which channels are plotted (overlay)
character (len=8) chaxiscolour
real xminactual,xmaxactual

! Hard-coded, observation-specific labels in case of non-pressure binning.
character (len=3) :: ctovs(27)= &                     ! TOVS/RTOVS channels
      (/'H 1','H 2','H 3','H 4','H 5','H 6','H 7', &
        'H 8','H 9','H10','H11','H12','H13','H14', &
        'H15','H16','H17','H18','H19','H20',' M1', &
        ' M2',' M3',' M4',' S1',' S2',' S3'/)
! for retrievals, label with pressure in the middle of the layer.
character (len=4) :: csatem15(15)= &
      (/'925','775','600','450','350','250','150',' 85',' 60',' 40', &
        ' 20','7.5','3.5','1.5','0.7'/)
character (len=4) :: csatem7(7)= &
      (/'850','600','400','200',' 75',' 40',' 20'/)
character (len=4) :: csatem3(3)= (/'850','600','400'/)
character (len=4) :: csatem4(4)= (/'7.5','3.5','1.5','0.7'/)
character (len=4) :: csatem3_odb(3)= &
      (/'700','500','300'/)
character (len=4) :: csatem11_odb(11)= &
      (/'850','700','500','400','300','200','100',' 70',' 50',' 30',' 10'/)

   ! A classic rms plot contains 5 subpages (or text boxes) :
   !          ------------------------------------------
   !          !     Title                  !  Legend   !
   !          ------------------------------------------
   !          !   rmsprofile  ! Poplist ! biasprofile  !
   !          ------------------------------------------

llbufr=(cobsformat=='BUFR')

lloverlay_save=loverlay
loverlay = loverlay .and. js2 > 0

!       1. Title

call psetc('SUBPAGE_FRAME','OFF')
call psetc('TEXT_BORDER','OFF')
call psetc('TEXT_BORDER_COLOUR','GREEN')
call psetc('TEXT_MODE','POSITIONAL')
call psetr('TEXT_BOX_X_POSITION',0.1)
call psetr('TEXT_BOX_X_LENGTH',xdim*xamtitle-0.02)
call psetr('TEXT_BOX_Y_POSITION',ydim*(1.-yamtitle)-0.1 )
call psetr('TEXT_BOX_Y_LENGTH',ydim*yamtitle-0.02 )
call psetc('TEXT_QUALITY','MEDIUM')
call psetc('TEXT_COLOUR','BLACK')
call psetc('TEXT_JUSTIFICATION','LEFT')
call pseti('TEXT_LINE_COUNT',3)
call psetc('TEXT_LINE_1','exp:'//trim(ctitle) )
if (sta(js)%verifyrs == 'y') then
  ! Check if radiosonde is in verify list
  call psetc('TEXT_LINE_2',trim(ctypar) //' from Verify Radiosonde list')
else
  call psetc('TEXT_LINE_2',ctypar)
endif
call psetc('TEXT_LINE_3',cpif)
call ptext


      ! 2. Allocate value arrays and prepare vertical axes labels :
      !               population and pressure or bin tags.

! the bin tags are either the pressures, or the bin index, unless
! there are hard-coded names.
ityp=sta(js)%typ(1)  ! obs type (well, the first in the list, really)
ipar=sta(js)%par(1)  ! parameter type (well, the first in the list, really)
iins=sta(js)%instrum(1) ! instrument type
inbin=sta(js)%nbbin

if (lwrbufrtypes.and..not.llbufr) then
  ibufrtyp=iodb2bufrtyp(ityp)
  ibufrpar=sta(js)%bufrpar(1)
else
  ibufrtyp=ityp
  ibufrpar=ipar
endif

inumticks=15
itrim=0
itrim2=0
if  (ityp==250) then
  llgps=.true.
else
  llgps=.false.
endif 
if (llgps) then
  ztick=2.
elseif (ldiasi) then
  ztick=max(1,inbin/(inumticks-1))
else
  ztick=1.
endif

! radar wind plots: if the quantity is Doppler wind, and
! the vertical coordinate is elevation, and the second
! coordinate is azimuth: average all azimuths before plotting
llradarwindelvaz=trim(ctovsornot)=='radwd' .and. &
& sta(js)%par(1)==195 .and. sta(js)%coorditem==ielev_item .and. sta(js)%coorditem2==iazim_item

llradarreflelvaz=trim(ctovsornot)=='radrefl' .and. &
& sta(js)%par(1)==192 .and. sta(js)%coorditem==ielev_item .and. sta(js)%coorditem2==iazim_item

llradarhure=trim(ctovsornot)=='radhure' .and. &
& sta(js)%par(1)==29 .and. sta(js)%coorditem==ielev_item .and. sta(js)%coorditem2==iazim_item

! The number of items on y-axis is either inpress, or the number of bins.
! Dirty handling of SATEM because they have different vertical coordinate
! in BUFR feedback and ODB
if (sta(js)%nbbin==0) then
  if (.not.llbufr.and.ityp==86.and.ipar==9) then
    inbin=3
  elseif(.not.llbufr.and.ityp==86.and.ipar==57) then
    inbin=11
  else
    inbin=inpress
  endif
endif
if (allocated(cbin)) deallocate(cbin)
allocate(cbin(inbin))
if (ldairs) then
  ztop=maxval(airsfreq(:))
  zbot=float(int(minval(airsfreq(:))))
  zbinsize=1.
  inbinpop=int((ztop+1.)/zbinsize)-int(zbot/zbinsize)+1
elseif (llgps) then
  ztop=inbin
  zbot=1
  zbinsize=2.
  inbinpop=int((ztop+1.)/zbinsize)-int(zbot/zbinsize)
elseif (ldiasi) then
  inbinpop=inumticks
else
  inbinpop=inbin
endif
if (allocated(cpop)) deallocate(cpop)
if (allocated(cpop2)) deallocate(cpop2)
allocate(cpop(inbinpop))
allocate(cpop2(inbinpop))

if (ldairs.or.llgps) then
  call calcairspop(js,js2,itmpop,zbot,ztop,zbinsize,loverlay,inbin, &
                   inbinpop,cpop,cpop2,ldairs)
endif

if (allocated(zvaly)) deallocate(zvaly)
allocate(zvaly(inbin))
if (allocated(zvalx)) deallocate(zvalx)
allocate(zvalx(inbin))
if (allocated(ztrimvaly)) deallocate(ztrimvaly)
allocate(ztrimvaly(inbin))
if (allocated(ztrimvalx)) deallocate(ztrimvalx)
allocate(ztrimvalx(inbin))
if (allocated(ztrimvaly2)) deallocate(ztrimvaly2)
allocate(ztrimvaly2(inbin))
if (allocated(ztrimvalx2)) deallocate(ztrimvalx2)
allocate(ztrimvalx2(inbin))
if (allocated(itrimloc)) deallocate(itrimloc)
allocate(itrimloc(inbin),itrimloc2(inbin))
if (allocated(llplotchannel)) deallocate(llplotchannel)
allocate(llplotchannel(inbin))
if (sta(js)%nbchannels/=0) then
  llplotchannel(:)=sta(js)%channel(:)
else
  llplotchannel(:)=.true.
endif
if (allocated(llplotchannel2)) deallocate(llplotchannel2)
allocate(llplotchannel2(inbin))
if (loverlay) then
  if (sta2(js2)%nbchannels/=0) then
    llplotchannel2(:)=sta2(js2)%channel(:)
  else
    llplotchannel2(:)=.true.
  endif
else
  llplotchannel2(:)=.true.
endif

itop=1
if (sta(js)%nbbin==0 .or. ibufrtyp==206) then   ! pressure binning (upside down)
  if (.not.ldairs) then
    llpreslayer=.false.
    if (ibufrtyp==206) then
      ! If required for ozone we write layer number, not pressure value
      cbin(:)=' '
      do jj=1,isatpnbids
        if (isatpinstrid(jj)==iins) then
          if (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999) then
            llpreslayer=.true.
            isb=isatpbin(jj)
            isb=inbin-isb+1
            if (isb < 1 .or. isb > inbin) call abor1('plotrms: Illegal preslayer bin')
            zbin=satplower(jj)
            if (abs(zbin-nint(zbin))<0.01) then
              write(cbin(isb),'(I6)') nint(satplower(jj))
            else
              write(cbin(isb),'(F8.1)') satplower(jj)
            endif
          endif
        endif
      enddo
    endif
    do jp=1,inbin
      if (.not.llpreslayer) then
        if (rmsp(inbin-jp+1) < 1.0) then
          write(cbin(jp),'(F7.2)') rmsp(inbin-jp+1)
        elseif (rmsp(inbin-jp+1) < 10.0) then
          write(cbin(jp),'(F6.1)') rmsp(inbin-jp+1)
        else
          write(cbin(jp),'(i4)') int(rmsp(inbin-jp+1)+0.5)
        endif
      endif
      write(cpop(jp),'(i10)') sta(js)%pop(inbin-jp+1,1,1,itmpop)
      ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
      if(loverlay) then
        inumbdiff=sta(js)%pop(inbin-jp+1,1,1,itmpop)-sta2(js2)%pop(inbin-jp+1,1,1,itmpop)
        if (inumbdiff > 0) then
          write(cpop2(jp),'(A,sp,i10)') '!CLBLACK!',inumbdiff
        elseif (inumbdiff < 0) then
          write(cpop2(jp),'(A,sp,i10)') '!CLRED!',inumbdiff 
        else
          cpop2(jp)='  '
        endif
      endif
      zvaly(jp)=float(jp)
    enddo
  endif
  ! set plot top to 100hPa if type is SATOB or AIREP
  if (llbufr) then
    if((ityp==142).or.(ityp==143).or.(ityp==144).or.(ityp==145).or. &
      (ityp==82).or.(ityp==83).or.(ityp==85).or.(ityp==86).or.(ityp==87))then
      do jp=1,inbin
        if (rmsp(jp)>=100.) then
          itop=jp
          exit
        endif
      enddo
    endif
  elseif ((cobsformat=='CMA').or.(cobsformat=='ODB')) then
    if((ityp==141).or.(ityp==241).or.(ityp==144).or.(ityp==145).or. &
      (ityp==88).or.(ityp==89).or.(ityp==90)) then
      do jp=1,inbin
        if (rmsp(jp)>=100.) then
          itop=jp
          exit
        endif
      enddo
    endif
  endif
  ! set plot top to humminlev hPa if type is TEMP and param is q or RH
  if (llbufr) then
    if ( humminlev .gt. 0.01 .and. ityp>=101.and.ityp<=106 .and. &
   &     (sta(js)%par(1)==13001.or.sta(js)%irhum) ) then
       do jp=1,inbin
         if (rmsp(jp)>=humminlev) then
           itop=jp
           exit
         endif
       enddo
    endif
  else
    if ( humminlev .gt. 0.01 .and. &
   &     (ityp>=35.and.ityp<=40.or.ityp==135) .and. &
   &     (sta(js)%par(1)==7.or.sta(js)%irhum) ) then
      do jp=1,inbin
        if (rmsp(jp)>=humminlev) then
          itop=jp
          exit
        endif
      enddo
    endif
  endif
else                         ! for arbitrary binning
  do jp=1,inbin
    if (llplotchannel(jp)) then
      if (sta(js)%coorditem==0) then     ! default tag is bin index
        write(cbin(jp),'(3x,i4)') jp  
      else                                ! real values on y-axis
        write(cbin(jp),'(f7.1)') &
          sta(js)%refval+(float(jp)-0.5)*sta(js)%sizebin
      endif  
      if (.not.(ldairs.or.llgps.or.ldiasi.or.llradarwindelvaz.or.&
      &   llradarhure.or.llradarreflelvaz)) then
        write(cpop(jp),'(i10)') sta(js)%pop(jp,1,1,itmpop)
        ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
        if(loverlay) then
          inumbdiff=sta(js)%pop(jp,1,1,itmpop)-sta2(js2)%pop(jp,1,1,itmpop)
          if (inumbdiff > 0) then
            write(cpop2(jp),'(A,sp,i10)') '!CLBLACK!',inumbdiff
          elseif (inumbdiff < 0) then
            write(cpop2(jp),'(A,sp,i10)') '!CLRED!',inumbdiff 
          else
            cpop2(jp)='  '
          endif
        endif
      endif
      if (ldairs) then
        zvaly(jp)=airsfreq(jp)
      elseif (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
        zvaly(jp)=float(jp)
        ipop=0
        DO jp2=1,sta(js)%nbbin2
          IF (sta(js)%pop(jp,jp2,1,itmpop) >= 1) THEN
            ipop=ipop+sta(js)%pop(jp,jp2,1,itmpop)
          ENDIF
        ENDDO
        write(cpop(jp),'(i10)') ipop
        if (loverlay) then
          ipop2=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,itmpop) >= 1) THEN
              ipop2=ipop2+sta2(js2)%pop(jp,jp2,1,itmpop)
            ENDIF
          ENDDO
          inumbdiff=ipop-ipop2
          if (inumbdiff > 0) then
            write(cpop2(jp),'(A,sp,i10)') '!CLBLACK!',inumbdiff
          elseif (inumbdiff < 0) then
            write(cpop2(jp),'(A,sp,i10)') '!CLRED!',inumbdiff 
          else
            cpop2(jp)='  '
          endif
        endif
      else
        zvaly(jp)=float(jp)
      endif
    else
      cbin(jp)=' '
      cpop(jp)=' '
    endif
  enddo
  if (ldiasi) then
    do jp=1,inbinpop
      isum=0
      isum2=0
      ilower=max(1,nint(ztick*(jp-1.5))+1)
      iupper=min(inbin,nint(ztick*(jp-0.5)))
      do jj=ilower,iupper
        isum=isum+sta(js)%pop(jj,1,1,itmpop)
        ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
        if(loverlay) then
          isum2=isum2+sta2(js2)%pop(jj,1,1,itmpop)
        endif
      enddo
      write(cpop(jp),'(i10)') isum
      if (loverlay) then
        inumbdiff=isum-isum2
        if (inumbdiff > 0) then
          write(cpop2(jp),'(A,sp,i10)') '!CLBLACK!',inumbdiff
        elseif (inumbdiff < 0) then
          write(cpop2(jp),'(A,sp,i10)') '!CLRED!',inumbdiff 
        else
          cpop2(jp)='  '
        endif
      endif
    enddo
  endif
  ! French Amsu: plot AMSU only from RTOVS (bins 32-39 if nbbin=39)
  if ((cobsformat=='CMA').or.(cobsformat=='ODB')) then
    if((ityp==211).and.(ipar==119).and.(inbin==39)) then
      itop=32
    endif
  endif

  ! obstype-specific labelling of the y-axis
  if (cobsformat=='BUFR') then
    if ((ityp==51).and.(inbin==27)) cbin(:)=ctovs(1:27) !TOVS
    if ((ityp==53).and.(inbin==27)) cbin(:)=ctovs(1:27) !RTOVS
    if ((ityp==53).and.(inbin==15)) cbin(:)=csatem15(1:15) ! satem 15-layers
    if ((ityp==65).and.(inbin==7))  cbin(:)=csatem7(1:7)   ! satem 7-layers
    if ((ityp==53).and.(inbin==3))  cbin(:)=csatem3(1:3)   ! satem 3-layers
  else
    if ((ityp==211).and.(inbin==27)) cbin(:)=ctovs(1:27) !TOVS
    if ((ityp==211).and.(inbin==15)) cbin(:)=csatem15(1:15) ! satem 15-layers
    if ((ityp==211).and.(inbin==3))  cbin(:)=csatem3(1:3)   ! satem 3-layers
    if ((ityp==211).and.(inbin==4)) cbin(:)=csatem4(1:4) !RTOVS-satem
    if ((ityp==86).and.(inbin==3)) cbin(:)=csatem3_odb(1:3) ! satem 3-layers used by ODB
    if ((ityp==86).and.(inbin==11)) cbin(:)=csatem11_odb(1:11) ! satem 11-layers used by ODB
  endif

endif

     ! 3. Population List

     !    This is actually the left axis of an empty subpage with a tiny width.
     !    A centered X space of xdim*xampop is allocated to the axis labels,
     !    The Y space is shrinked by 2.*ydim*zgap to allow for axis labels.


call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','GREEN')
call psetr('SUBPAGE_X_LENGTH',0.01 )        ! tiny space on right of axis
call psetr('SUBPAGE_X_POSITION',xdim*(1.-xampop)/2.+xdim*xampop )
call psetr('SUBPAGE_Y_LENGTH',ydim*(1.-yamtitle)-2.*ydim*zgap )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')

! Title of population column
call psetc('TEXT_BORDER','OFF')
call psetc('TEXT_BORDER_COLOUR','RED')
call psetc('TEXT_MODE','POSITIONAL')
call psetr('TEXT_BOX_X_POSITION',xdim*(1.-xampop)/2.+xdim*xampop*0.5 )
call psetr('TEXT_BOX_Y_POSITION',ydim*(1.-yamtitle)-ydim*zgap*0.6 )
call psetr('TEXT_BOX_X_LENGTH',xdim/10. )
call psetr('TEXT_BOX_Y_LENGTH',ydim/10. )
call psetc('TEXT_QUALITY','MEDIUM')
call psetc('TEXT_COLOUR','BLACK')
call pseti('TEXT_LINE_COUNT',1)
call psetr('TEXT_REFERENCE_CHARACTER_HEIGHT',ydim*zgap/4.)
call psetc('TEXT_LINE_1','   nobsexp' )
call ptext

call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_LINE','OFF')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_TICK','OFF')
if (ldairs) then
  ztop=maxval(airsfreq(:))
  zbot=float(int(minval(airsfreq(:))))
else
  if (sta(js)%nbbin==0 .or. ibufrtyp==206) then
    ztop=float(itop)
    zbot=float(inbin)
  else
    !!if (sta(js)%nbchannels==0) then
      ztop=float(inbin)
      zbot=float(itop)
    !!else
      !!itop=0 
      !!ibot=inbin
      !!do jch=1,sta(js)%nbchannels
        !!if (sta(js)%channel(jch)) then
          !!itop=max(jch,itop)
          !!ibot=min(jch,ibot)
        !!endif
        !!ztop=float(itop)
        !!zbot=float(ibot)
      !!enddo
    !!endif
  endif
endif
call psetr('AXIS_TICK_INTERVAL',ztick)
!!if (llgps .or. ldiasi) then
if (ldiasi) then
  zbot=zbot-1.
endif
if (llgps) then
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot+int(zbot/ztick))
else
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot)
endif
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
call psetc('AXIS_TICK_LABEL_QUALITY','MEDIUM')
call pset1c('AXIS_TICK_LABEL_LIST',cpop,inbinpop)
call paxis
!                      overlayed pop list if applicable
if (loverlay) then
  call pnew('SUBPAGE')
  call psetr('SUBPAGE_X_POSITION',xdim*(1.-xampop)/2.+xdim*xampop*.5 )

  ! Title of 2nd population column
  call psetc('TEXT_BORDER','OFF')
  call psetc('TEXT_BORDER_COLOUR','RED')
  call psetc('TEXT_MODE','POSITIONAL')
  call psetr('TEXT_BOX_X_POSITION',xdim*(1.-xampop)/2.-xdim*xampop*0.02 )
  call psetr('TEXT_BOX_Y_POSITION',ydim*(1.-yamtitle)-ydim*zgap*0.6 )
  call psetr('TEXT_BOX_X_LENGTH',xdim/10. )
  call psetr('TEXT_BOX_Y_LENGTH',ydim/10. )
  call psetr('TEXT_REFERENCE_CHARACTER_HEIGHT',ydim*zgap/4.)
  CALL PSETC ('TEXT_INSTRUCTION_SHIFT_CHARACTER',   '!')
  call psetc('TEXT_LINE_1',' !CLBLACK!exp - !CLRED!ref' )
  call ptext

  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
  call pset1c('AXIS_TICK_LABEL_LIST',cpop2,inbinpop)
  call paxis
  call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
endif
call psetr('TEXT_REFERENCE_CHARACTER_HEIGHT',2.0)

     ! 4. Prepare graph Legend (will be generated by pgraph's in the next plot)

call psetc('LEGEND','ON')
if (lpublish) call psetc('LEGEND','OFF')
call psetc('LEGEND_BORDER','OFF')
call psetc('LEGEND_BORDER_COLOUR','OCHRE')
call psetc('LEGEND_BOX_MODE','POSITIONAL' )
call psetr('LEGEND_BOX_X_POSITION',xdim*xamtitle )
call psetr('LEGEND_BOX_X_LENGTH',xdim*(1.-xamtitle) )
call psetr('LEGEND_BOX_Y_POSITION',ydim*(1.-yamtitle) )
call psetr('LEGEND_BOX_Y_LENGTH',ydim*yamtitle*0.99 )
call psetc('LEGEND_ENTRY_PLOT_DIRECTION','COLUMN')
call pseti('LEGEND_COLUMN_COUNT',1)
call psetr('LEGEND_ENTRY_MAXIMUM_WIDTH',xdim*(1.-xamtitle)*0.95 )
call psetr('LEGEND_ENTRY_Y_GAP',0.1 )
call psetc('LEGEND_TEXT_COLOUR','BLACK')
call psetc('LEGEND_TEXT_COMPOSITION','USER_TEXT_ONLY')

      ! 4. Profile of rms & legend

! Find absolute min and max values for x-axis definition
! For rms the min is always zero.
xmin=0.
xmax=0.
do jitm=1,sta(js)%nbitm
  if ((sta(js)%itm(jitm)==ibcor_item .or. (sta(js)%itm(jitm)==ibcctrl_item)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==idval_item .and..not.lplotobs) cycle
  llnormalized=(sta(js)%itm(jitm)==32 .or. sta(js)%itm(jitm)==35 .or. &
  & sta(js)%itm(jitm)==36 .or. sta(js)%itm(jitm)==37)
  llsquareroot=(sta(js)%itm(jitm)==isigoest_item  .or. &
             &  sta(js)%itm(jitm)==isigbest_item  .or. &
             &  sta(js)%itm(jitm)==isigaest_item  .or. &
             &  sta(js)%itm(jitm)==irsigoest_item .or. &
             &  sta(js)%itm(jitm)==irsigbest_item .or. &
             &  sta(js)%itm(jitm)==irsigaest_item )
  if (llsquareroot) cycle
  do jp=1,inbin
    ipop=sta(js)%pop(jp,1,1,jitm)
    if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
      ipop=0
      DO jp2=1,sta(js)%nbbin2
        IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
          ipop=ipop+sta(js)%pop(jp,jp2,1,jitm)
        ENDIF
      ENDDO
    endif
    if (ipop>=minpop .and. ipop>0 .and. llplotchannel(jp) ) then
      if (lstdev) then
        zmin=sta(js)%stat(jp,1,1,jitm,idxmin)
        zmax=sta(js)%stat(jp,1,1,jitm,idxmax)
        if ((zmax-zmin)/max(abs(zmin),abs(zmax),zeps)<0.001) then
          zval=0.
        else
          zval=sqrt(max(0., sta(js)%stat(jp,1,1,jitm,idxrms)/float(ipop) &
                    -(sta(js)%stat(jp,1,1,jitm,idxavg)/float(ipop))**2 ))
        endif
      else 
        zval=sqrt(sta(js)%stat(jp,1,1,jitm,idxrms)/float(ipop) )
        if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
          zval=0.
          ival=0
          DO jp2=1,sta(js)%nbbin2
            IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
              zval=zval+sqrt( sta(js)%stat(jp,jp2,1,jitm,idxrms)/float(sta(js)%pop(jp,jp2,1,jitm)) )
              ival=ival+1
            ENDIF
          ENDDO
          if (ival>=1) zval=zval/float(ival)
        endif
      endif
      xmax=max(xmax,zval)
    endif
  enddo
enddo
! If overlay used find min and max of the combined data set
if (loverlay) then
  do jitm=1,sta(js)%nbitm
    itm2loc=sta(js)%itm2loc(jitm)
    if (itm2loc==nindef) cycle
    if ((sta(js)%itm(jitm)==ibcor_item .or. (sta(js)%itm(jitm)==ibcctrl_item)).and..not.ldplotbias) cycle
    if (sta(js)%itm(jitm)==idval_item .and..not.lplotobs) cycle
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,itm2loc)
      if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,itm2loc)
          ENDIF
        ENDDO
      endif
      if (ipop>=minpop .and. ipop>0 .and. llplotchannel2(jp) ) then
        if (lstdev) then
          zmin=sta2(js2)%stat(jp,1,1,itm2loc,idxmin)
          zmax=sta2(js2)%stat(jp,1,1,itm2loc,idxmax)
          if ((zmax-zmin)/max(abs(zmin),abs(zmax),zeps)<0.001) then
            zval=0.
          else
            zval=sqrt(max(0.,sta2(js2)%stat(jp,1,1,itm2loc,idxrms)/float(ipop) &
                      -(sta2(js2)%stat(jp,1,1,itm2loc,idxavg)/float(ipop))**2 ))
          endif
        else 
          zval=sqrt(sta2(js2)%stat(jp,1,1,itm2loc,idxrms)/float(ipop) )
          if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
            zval=0.
            ival=0
            DO jp2=1,sta2(js2)%nbbin2
              IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
                zval=zval+sqrt( sta2(js2)%stat(jp,jp2,1,itm2loc,idxrms)/float(sta2(js2)%pop(jp,jp2,1,itm2loc)) )
                ival=ival+1
              ENDIF
            ENDDO
            if (ival>=1) zval=zval/float(ival)
          endif
        endif
        xmax=max(xmax,zval)
      endif
    enddo
  enddo
endif
if (abs(xmin-xmax)<1.e-20) xmax=xmin+0.9  ! security

xminactual=xmin
xmaxactual=xmax

call defaxis(xmin,xmax,xint,xunit)



  !option to override axes with hard-coded values that depend on obs encoding.

if (lfixaxes) then            ! option to override axes with hard-coded values.
  if (.not.llbufr.and.((sta(js)%par(1)==3).or.(sta(js)%par(1)==4).or. &
     (sta(js)%par(1)==112) ) .or. &
      llbufr.and.((sta(js)%par(1)==11003).or.(sta(js)%par(1)==11004).or.&
        (sta(js)%par(1)==11012)) ) then   ! wind rms
    xmin=0.
    xmax=6.
    xint=2.
  elseif (sta(js)%typ(1)==187) then     ! DWL LOS wind speed
    xmin=0.
    xmax=6.
    xint=2.
  elseif (.not.llbufr.and.sta(js)%par(1)==1 .or. &
          llbufr.and.sta(js)%par(1)==10195) then ! geop rms 
    xmin=0.
    xmax=100.
    xint=20.
  elseif (sta(js)%irhum) then            ! Relative humidity rms [%]
    xmin=0.
    xmax=40.
    xint=10.
  elseif (llgps) then
    xmin=0.
    xmax=0.03
    xint=0.01
  elseif (sta(js)%par(1)==195) then     ! radar wind
    xmin=0.
    xmax=10.
    xint=2.
  elseif (sta(js)%par(1)==192) then     ! radar refl
    xmin=0.
    xmax=10.
    xint=2.
    elseif (sta(js)%par(1)==29) then ! radar hure
    xmin=0.
    xmax=90.
    xint=10.  
  elseif (.not.llbufr.and.sta(js)%par(1)==2 .or. &
          llbufr.and.sta(js)%par(1)==12001) then    ! T rms
    xmin=0.
    xmax=3.
    xint=0.5
  elseif (ldairs) then  ! AIRS Tb rms
    if (MOD(sta(js)%flagsel,20)==5.or.MOD(sta(js)%flagsel,20)==10.or.MOD(sta(js)%flagsel,20)==11) then
      xmin=0.                              ! Used or cloud cleared AIRS
      xmax=2.
      xint=0.5
    elseif (MOD(sta(js)%flagsel,20)==9) then
      xmin=0.                              ! passed first guess check
      xmax=10.
      xint=2.
    else
      xmin=0.                              ! AIRS cloudy data limits
      xmax=25.
      xint=5.0
    endif
  elseif (.not.llbufr.and.sta(js)%par(1)==119 .or. &
          llbufr.and.sta(js)%par(1)==12062) then    ! Tb rms
    if (iins/1000 == 24) then
      xmin=0.                 ! SSM/I's are in the 24x range
      xmax=6. 
      xint=2.
    else
      xmin=0.                              ! NOAA, METEOSAT
      xmax=2.
      xint=0.5
    endif
  elseif (.not.llbufr.and.sta(js)%par(1)==7 .or. &
          llbufr.and.sta(js)%par(1)==13001) then    ! q rms
    xmin=0.
    xmax=0.004
    xint=0.001
  elseif (.not.llbufr.and.(sta(js)%par(1)==29.or.sta(js)%par(1)==58)) then ! RH rms
    xmin=0.
    xmax=0.5
    xint=0.1
  elseif (llbufr.and.(sta(js)%par(1)==13193.or.sta(js)%par(1)==13192)) then    ! RH rms
    xmin=0.
    xmax=50.
    xint=10.
  endif
endif

chaxiscolour='BLACK'

! If some values fall outside the fixed plotting ranges change the
! scale and plot them red to make people aware of this

if (xminactual.lt.xmin .or. xmaxactual.gt.xmax) then
  xmin=xminactual
  xmax=xmaxactual
  call defaxis(xmin,xmax,xint,xunit)
  if (lwarning) chaxiscolour='RED'
endif

!Plot scaled x-variable as default. Ignore if scaling is 1.
!!if (xunit>=1. .and. xunit <=100.) then
if (xunit>=0.1 .and. xunit <=100.) then
  lscale=.false.
  xunit=1.
else
  lscale=.true.
  xmin=xmin/xunit
  xmax=xmax/xunit
  xint=xint/xunit
endif

      !  Shrink X space by a bit more than xdim*zgap, Y space by 2*ydim*zgap .

call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
call psetr('SUBPAGE_X_LENGTH',xdim*(1.-xampop)/2.-1.1*xdim*zgap )
call psetr('SUBPAGE_X_POSITION',xdim*zgap )
call psetr('SUBPAGE_Y_LENGTH',ydim*(1.-yamtitle)-2.*ydim*zgap )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
! horizontal axis = from zero to param value
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',xmin)
call psetr('AXIS_MAX_VALUE',xmax)
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_INTERVAL',xint)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
call psetc('AXIS_LINE_COLOUR',chaxiscolour)
call psetc('AXIS_GRID_COLOUR',chaxiscolour)
call psetc('AXIS_TITLE_COLOUR',chaxiscolour)
call psetc('AXIS_MINOR_TICK_COLOUR',chaxiscolour)
call psetc('AXIS_TICK_LABEL_COLOUR',chaxiscolour)

call paxis
! the graph title is made with an invisible axis at the top
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','TOP')
call psetc('AXIS_TITLE','ON')
call psetc('AXIS_LINE', 'OFF')
call psetc('AXIS_TICK', 'OFF')
call psetc('AXIS_TICK_LABEL','OFF')
call psetr('AXIS_TITLE_HEIGHT',ydim*zgap/3.)
if (lstdev) then
  call psetc('AXIS_TITLE_TEXT','STD.DEV')
elseif (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
  call psetc('AXIS_TITLE_TEXT','Mean RMS')
else
  call psetc('AXIS_TITLE_TEXT','RMS')
endif
call paxis
if (llgps.and. .not.llnormalized) then
  call psetr('TEXT_BOX_X_POSITION',0.20*xdim)
  call psetr('TEXT_BOX_X_LENGTH',xdim*0.10)
  call psetr('TEXT_BOX_Y_POSITION',0.08 )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*0.05 )
  call pseti('TEXT_LINE_COUNT',1)
  call psetc('TEXT_LINE_1','x 1.E6')
  call ptext

  call psetr('TEXT_BOX_X_POSITION',0.60*xdim)
  call psetr('TEXT_BOX_X_LENGTH',xdim*0.10)
  call psetr('TEXT_BOX_Y_POSITION',0.08 )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*0.05 )
  call pseti('TEXT_LINE_COUNT',1)
  call psetc('TEXT_LINE_1','x 1.E6')
  call ptext
endif
if (lscale) then
  if (xunit > 1.  .and. xunit <= 10000. ) then
    write(cscale,'(I5)') nint(xunit)
  elseif (xunit >= 0.01  .and. xunit < 1. ) then
    write(cscale,'(F4.2)') xunit
  elseif (xunit >= 0.001  .and. xunit < 0.01) then
    write(cscale,'(F5.3)') xunit
  elseif (xunit >= 0.0001  .and. xunit < 0.001) then
    write(cscale,'(F6.4)') xunit
  else
    write(cscale,'(e7.1)') xunit
  endif
  call psetr('TEXT_BOX_X_POSITION',0.40*xdim)
  call psetr('TEXT_BOX_X_LENGTH',xdim*0.12)
  call psetr('TEXT_BOX_Y_POSITION',0.08 )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*0.05 )
  call pseti('TEXT_LINE_COUNT',1)
  call psetc('TEXT_LINE_1','x '//cscale)
  call ptext
endif

call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_TITLE','ON')
call psetc ('AXIS_TITLE_COLOUR','BLACK')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
if (ldairs) then
  call psetc('AXIS_TITLE_TEXT','Frequency (microns) ')
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
  call psetc('AXIS_TICK_LABEL_FORMAT','(F4.1)')
elseif (llgps) then
  call psetc('AXIS_TITLE_TEXT','Kilometre ')
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
  call psetc('AXIS_TICK_LABEL_FORMAT','(F5.0)')
else
  call psetc('AXIS_TICK_LABEL_FORMAT','AUTOMATIC')
  if (sta(js)%coorditem==0) then
    if (sta(js)%nbbin==0) then
      call psetc('AXIS_TITLE_TEXT','Pressure (hPa) ')
    elseif (ibufrtyp==206) then
      call psetc('AXIS_TITLE_TEXT','Pressure (Pa) ')
    else
      call psetc('AXIS_TITLE_TEXT','Channel Number ')
    endif
  else
    call psetc('AXIS_TITLE_TEXT',cobit(sta(js)%coorditem))
  endif
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  if (ldiasi) then
    call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
    if (lfrequencyaxis) then
      !!!  num(Cm-1) = 645. + 0.25* (channel_number - 1) 
      call psetc('AXIS_TITLE_TEXT','Frequency (microns) ')
      call psetc('AXIS_TICK_LABEL_FORMAT','(F5.0)')
    else
      call psetc('AXIS_TITLE_TEXT','Channel Number ')
      call psetc('AXIS_TICK_LABEL_FORMAT','(I4)')
    endif
  else
    call pset1c('AXIS_TICK_LABEL_LIST',cbin,inbin)
  endif
endif
!!!!if (.not.loverlay) then
  !!!!if (ldairs) then
    !!!!call psetc('AXIS_TITLE_TEXT','Frequency (microns) ')
  !!!!elseif (sta(js)%coorditem==0) then
    !!!!if (sta(js)%nbbin==0) then
      !!!!call psetc('AXIS_TITLE_TEXT','Pressure (hPa) ')
    !!!!else
      !!!!call psetc('AXIS_TITLE_TEXT','Channel Number ')
    !!!!endif
  !!!!else
    !!!!call psetc('AXIS_TITLE_TEXT',cobit(sta(js)%coorditem))
  !!!!endif
!!!!endif
! vertical axis = pressure classes or obs index (with different ordering)
call psetr('AXIS_TICK_INTERVAL',ztick)
!!if (llgps.or.ldiasi) then
if (llgps) then
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot+int(zbot/ztick))
else
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot)
endif
call paxis
! curve = one per item
ileg=0
istyle=0
i2style=0
do jitm=1,sta(js)%nbitm
  if ((sta(js)%itm(jitm)==ibcor_item .or. (sta(js)%itm(jitm)==ibcctrl_item)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==idval_item .and..not.lplotobs) cycle
  !                    overlayed curves if applicable
  idxitm=sta(js)%itm(jitm)
  call psetc('GRAPH_SYMBOL','OFF')
  itm2loc=sta(js)%itm2loc(jitm)
  if (loverlay .and. itm2loc <= sta2(js2)%nbitm) then
    if (itm2loc==nindef) cycle
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,itm2loc)
      if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,itm2loc)
          ENDIF
        ENDDO
      endif
      zvalx(jp)=zhuge
      if (ipop>=minpop .and. llplotchannel(jp) ) then
        if (lstdev) then
          zmin=sta2(js2)%stat(jp,1,1,itm2loc,idxmin)
          zmax=sta2(js2)%stat(jp,1,1,itm2loc,idxmax)
          if ((zmax-zmin)/max(abs(zmin),abs(zmax),zeps)<0.001) then
            zvalx(jp)=0.
          else
            zvalx(jp)=sqrt(max(0.,sta2(js2)%stat(jp,1,1,itm2loc,idxrms)/float(ipop) &
                         -(sta2(js2)%stat(jp,1,1,itm2loc,idxavg)/float(ipop))**2 )) &
                     &/xunit
          endif
        else
          zvalx(jp)=sqrt(sta2(js2)%stat(jp,1,1,itm2loc,idxrms)/float(ipop) )/xunit
          if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
            zvalx(jp)=0.
            ival=0
            DO jp2=1,sta2(js2)%nbbin2
              IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
                zvalx(jp)=zvalx(jp)+sqrt( sta2(js2)%stat(jp,jp2,1,itm2loc,idxrms)/float(sta2(js2)%pop(jp,jp2,1,itm2loc)) )
                ival=ival+1
              ENDIF
            ENDDO
            if (ival>=1) zvalx(jp)=zvalx(jp)/float(ival)/xunit
          endif
        endif
      endif
    enddo
    i2style=i2style+1
    if (ldairs .or. ldiasi) then
      ithick2    = iplthick_airs(max(1,size(iplthick_airs)-i2style+1))
      clplstyle2 = cplstyle_airs(max(1,size(cplstyle_airs)-i2style+1))
      clplcolour2=cplcolour_airs(max(1,size(cplcolour_airs)-i2style+1 ))
    elseif (llgps) then
      ithick2    = iplthick_gps(max(1,size(iplthick_gps)-i2style+1))
      clplstyle2 = cplstyle_gps(max(1,size(cplstyle_gps)-i2style+1))
      clplcolour2=cplcolour_gps(max(1,size(cplcolour_gps)-i2style+1 ))
    else
      ithick2    = iplthick(max(1,size(iplthick)-i2style+1))
      clplstyle2 = cplstyle(max(1,size(cplstyle)-i2style+1))
      clplcolour2=cplcolour(max(1,size(cplcolour)-i2style+1))
    endif
    call psetc('GRAPH_TYPE','CURVE')
    call psetc('GRAPH_SYMBOL','OFF')
    call psetc('LEGEND','ON')
    call psetc('GRAPH_LINE_STYLE',clplstyle2)
    call pseti('GRAPH_LINE_THICKNESS',ithick2)
    call psetc('GRAPH_LINE_COLOUR',clplcolour2)
    ileg=ileg+1
    if (ileg.le.4) then
      call pseti('LEGEND_COLUMN_COUNT',1)
    else
      call pseti('LEGEND_COLUMN_COUNT',2)
    endif
    if (ileg<10)  write(cleg,'(i1)') ileg
    if (ileg>=10) write(cleg,'(i2)') ileg
    call psetc('LEGEND_USER_TEXT_'//cleg,trim(cobit(idxitm))//'(ref)')

    itrimloc2(:)=-99999
    if (ldiasi) then
      iprev=1
      itrim2=0
      do jj=1,inbin
        if (zvalx(jj)< 99999.) then
          !!if (jj-iprev>25) then
          if (jj-iprev>10000) then
            itrim2=itrim2+1
            itrimloc2(itrim2)=jj
            ztrimvalx2(itrim2)=zhuge
            ztrimvaly2(itrim2)=zhuge
            iprev=jj
          endif
          itrim2=itrim2+1
          itrimloc2(itrim2)=jj
          ztrimvalx2(itrim2)=zvalx(jj)
          ztrimvaly2(itrim2)=zvaly(jj)
        endif
      enddo
      call pset1r('GRAPH_CURVE_X_VALUES',ztrimvalx2,itrim2)
      call pset1r('GRAPH_CURVE_Y_VALUES',ztrimvaly2,itrim2)
    else
      call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
      call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
    endif
    call pgraph
 
    ! Plot symbols at isolated levels if any
    !              overlayed symbols if applicable
    itm2loc=sta(js)%itm2loc(jitm)
    if (loverlay .and. itm2loc <= sta2(js2)%nbitm .and. .not.ldiasi) then
      if (itm2loc==nindef) cycle
      lisol=.false.
      do jp=1,inbin
        if (llplotchannel2(jp)) then
          ipb=jp-1
          if (ipb<1) ipb=2           ! pressure below (except bottom)
          ipa=jp+1
          if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
          ipop=sta2(js2)%pop(jp,1,1,itm2loc)
          ipopb=sta2(js2)%pop(ipb,1,1,itm2loc)
          ipopa=sta2(js2)%pop(ipa,1,1,itm2loc)
          if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop .and. &
           &  itrimloc2(jp)<0  ) then
            lisol=.true.
          else
            zvalx(jp)=1000. !zhuge
          endif
        else
         zvalx(jp)=1000. !zhuge
        endif
      enddo
      if (lisol.and.lplotisol) then
        call psetc('LEGEND','OFF')
        call psetc('GRAPH_SYMBOL','ON')
        call psetc('GRAPH_SYMBOL_COLOUR', clplcolour2)
        call pseti('GRAPH_SYMBOL_MARKER_INDEX',itm2loc+2)
        call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
        call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
        call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
        call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
        if (.false.) call pgraph
      endif
    endif
    !           main symbols
    if (.not.ldiasi) then
    lisol=.false.
    do jp=1,inbin
      if (llplotchannel(jp)) then
        ipb=jp-1
        if (ipb<1) ipb=2           ! pressure below (except bottom)
        ipa=jp+1
        if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
        ipop=sta(js)%pop(jp,1,1,jitm)
        ipopb=sta(js)%pop(ipb,1,1,jitm)
        ipopa=sta(js)%pop(ipa,1,1,jitm)
        !!if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop .and. &
        !! &  itrimloc(jp)<0  ) then
        if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop ) then
          lisol=.true.
        else
          zvalx(jp)=1000. !zhuge
        endif
      else
        zvalx(jp)=1000. !zhuge
      endif
    enddo
    if (lisol.and.lplotisol) then
      call psetc('LEGEND','OFF')
      call psetc('GRAPH_SYMBOL','ON')
      call psetc('GRAPH_SYMBOL_COLOUR',clplcolour1)
      call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
      call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
      call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
      call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
      call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
      if (.true.) call pgraph
    endif
    endif
  endif

  !      main curves
  do jp=1,inbin
    ipop=sta(js)%pop(jp,1,1,jitm)
    if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
      ipop=0
      DO jp2=1,sta(js)%nbbin2
        IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
          ipop=ipop+sta(js)%pop(jp,jp2,1,jitm)
        ENDIF
      ENDDO
    endif
    zvalx(jp)=zhuge
    if (ipop>=minpop .and. llplotchannel(jp) ) then
      if (lstdev) then
        zmin=sta(js)%stat(jp,1,1,jitm,idxmin)
        zmax=sta(js)%stat(jp,1,1,jitm,idxmax)
        if ((zmax-zmin)/max(abs(zmin),abs(zmax),zeps)<0.001) then
          zvalx(jp)=0.
        else
          zvalx(jp)=sqrt(max(0.,sta(js)%stat(jp,1,1,jitm,idxrms)/float(ipop) &
                         -(sta(js)%stat(jp,1,1,jitm,idxavg)/float(ipop))**2 ))&
                   &/xunit
        endif
      else
        zvalx(jp)=sqrt(sta(js)%stat(jp,1,1,jitm,idxrms)/float(ipop) )/xunit
        if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
          zvalx(jp)=0.
          ival=0
          DO jp2=1,sta(js)%nbbin2
            IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
              zvalx(jp)=zvalx(jp)+sqrt( sta(js)%stat(jp,jp2,1,jitm,idxrms)/float(sta(js)%pop(jp,jp2,1,jitm)) )
              ival=ival+1
            ENDIF
          ENDDO
          if (ival>=1) zvalx(jp)=zvalx(jp)/float(ival)/xunit
        endif
      endif
    endif
  enddo
  llsquareroot=(sta(js)%itm(jitm)==isigoest_item  .or. &
             &  sta(js)%itm(jitm)==isigbest_item  .or. &
             &  sta(js)%itm(jitm)==isigaest_item  .or. &
             &  sta(js)%itm(jitm)==irsigoest_item .or. &
             &  sta(js)%itm(jitm)==irsigbest_item .or. &
             &  sta(js)%itm(jitm)==irsigaest_item )
  if (llsquareroot) then
    zvalx(:)=zhuge
  endif
  istyle=istyle+1
  if (ldairs .or. ldiasi) then
    ithick1    = iplthick_airs(min(istyle,size(iplthick_airs)))
    clplstyle1 = cplstyle_airs(min(istyle,size(iplthick_airs)))
    clplcolour1=cplcolour_airs(min(istyle,size(iplthick_airs)))
  elseif (llgps) then
    ithick1    = iplthick_gps(min(istyle,size(iplthick_gps)))
    clplstyle1 = cplstyle_gps(min(istyle,size(iplthick_gps)))
    clplcolour1=cplcolour_gps(min(istyle,size(iplthick_gps)))
  else
    ithick1    = iplthick(min(istyle,size(iplthick)))
    clplstyle1 = cplstyle(min(istyle,size(iplthick)))
    clplcolour1=cplcolour(min(istyle,size(iplthick)))
  endif
  call psetc('GRAPH_TYPE','CURVE')
  call psetc('GRAPH_SYMBOL','OFF')
  call psetc('GRAPH_LINE_STYLE',clplstyle1)
  call pseti('GRAPH_LINE_THICKNESS',ithick1)
  call psetc('GRAPH_LINE_COLOUR',clplcolour1)
  
  ileg=ileg+1
  if (ileg.le.4) then
    call pseti('LEGEND_COLUMN_COUNT',1)
  else
    call pseti('LEGEND_COLUMN_COUNT',2)
  endif
  if (ileg<10)  write(cleg,'(i1)') ileg
  if (ileg>=10) write(cleg,'(i2)') ileg
  call psetc('LEGEND','ON')
  call psetc('LEGEND_USER_TEXT_'//cleg,trim(cobit(idxitm)))
  itrimloc(:)=-99999
  if (ldiasi) then
    iprev=1
    itrim=0
    do jj=1,inbin
      if (zvalx(jj)< 99999.) then
        !!if (jj-iprev>25) then
        if (jj-iprev>10000) then
          itrim=itrim+1
          itrimloc(itrim)=jj
          ztrimvalx(itrim)=zhuge
          ztrimvaly(itrim)=zhuge
          iprev=jj
        endif
        itrim=itrim+1
        itrimloc(itrim)=jj
        ztrimvalx(itrim)=zvalx(jj)
        ztrimvaly(itrim)=zvaly(jj)
      endif
    enddo
    call pset1r('GRAPH_CURVE_X_VALUES',ztrimvalx,itrim)
    call pset1r('GRAPH_CURVE_Y_VALUES',ztrimvaly,itrim)
  else
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  endif
  call pgraph

  !           main symbols
  if (.not.ldiasi) then
  lisol=.false.
  do jp=1,inbin
    if (llplotchannel(jp)) then
      ipb=jp-1
      if (ipb<1) ipb=2           ! pressure below (except bottom)
      ipa=jp+1
      if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
      ipop=sta(js)%pop(jp,1,1,jitm)
      ipopb=sta(js)%pop(ipb,1,1,jitm)
      ipopa=sta(js)%pop(ipa,1,1,jitm)
      if (llradarwindelvaz.or.llradarhure.or.llradarreflelvaz) then
        ipop=0
        ipopb=0
        ipopa=0
        DO jp2=1,sta(js)%nbbin2
          IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) &
            ipop =ipop +sta(js)%pop(jp,jp2,1,jitm)
          IF (sta(js)%pop(ipb,jp2,1,jitm) >= 1) &
            ipopb=ipopb+sta(js)%pop(ipb,jp2,1,jitm)
          IF (sta(js)%pop(ipa,jp2,1,jitm) >= 1) &
            ipopa=ipopa+sta(js)%pop(ipa,jp2,1,jitm)
        ENDDO
      endif
      !!if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop .and. &
      !! &  itrimloc(jp)<0  ) then
      if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop ) then
        lisol=.true.
      else
        zvalx(jp)=1000. !zhuge
      endif
    else
      zvalx(jp)=1000. !zhuge
    endif
  enddo
  if (lisol.and.lplotisol) then
    call psetc('LEGEND','OFF')
    call psetc('GRAPH_SYMBOL','ON')
    call psetc('GRAPH_SYMBOL_COLOUR',clplcolour1)
    call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
    call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
    call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
    if (.true.) call pgraph
  endif
  endif

enddo
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')

      ! 6. Profile of bias (done in a subroutine to reduce the size of this one)

call plotrmsbias(js,js2,inbin,cbin,zvaly,ztop,zbot,ztick,xdim,ydim, &
                 yamtitle,xampop,zgap,ldairs,llgps,ldiasi,llradarwindelvaz, &
                 llradarreflelvaz, llradarhure, &
                 ldplotbias,llplotchannel,llplotchannel2,itrim,itrimloc,itrim2,itrimloc2, &
                 ztrimvaly,ztrimvaly2)

! Reset to default black colour

call psetc('AXIS_LINE_COLOUR','BLACK')
call psetc('AXIS_GRID_COLOUR','BLACK')
call psetc('AXIS_TITLE_COLOUR','BLACK')
call psetc('AXIS_MINOR_TICK_COLOUR','BLACK')
call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
call psetc('AXIS_TICK_LABEL_FORMAT','AUTOMATIC')


end
