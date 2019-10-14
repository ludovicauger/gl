subroutine writesoft(lhuman)

!   Dump or Print soft statistics data
!   argument lhuman : .f. -> raw dump to ascii file
!                     .t. -> beautified printout for human eyes on stdout

use globvar
use obsdata
use statsoft
use bufrcodes
use msgpass

implicit none

logical, intent(in) :: lhuman

integer iout,js,ji,jp,jp2,jp3,jc,idx,ipop,jbin,ibin,ityp,ipar,iins,iins_nf,itypbufr,iparbufr
integer lastitm,lastipar,lastiins_nf,lastflagsel,lastityp,lastjc 
integer ii,jj,jt,jq,jf,iss,nscans
real zpop,zlo,zhi,zlast,zave,zrms,zchan

integer nparams

logical :: llbufr,llairs,lldata
logical loddbin          ! true if the histogram has an odd number of bins


character (len=40)   :: cfmt      ! format string for writing of data

if (myproc > 1) return
if (insdef==0) return
!!print*,'-----------------------------------------------------------------'
!!print*,'--------- OBS SOFT STATISTICS SUMMARY ---------------------------'


if (lhuman) then
  iout=6           ! Fortran unit of stdout
else
  iout=iunit
  if (lwritestat) then
    open(iout,file=cstatoutFname,form='formatted')
    print*,' Writing soft statistics to file : ',trim(cstatoutFname)
    if (lwmobufr) then
      write(iout,'(a)') '#obstat version 3'
    else
      write(iout,'(a)') '#obstat version 2'
    endif
  endif
  if (lgeowrite) then
    open(igeoid,file='geo.list',form='formatted',status='unknown')
    print*,' Writing to file : geo.list'
  endif
endif

llbufr= (cobsformat=='BUFR')

lastitm=huge(lastitm)
lastipar=huge(lastipar)
lastiins_nf=huge(lastiins_nf)
lastflagsel=huge(lastflagsel)
lastityp=huge(lastityp)

loopstat : do js=1,insdef

  !Remove newly created stat blocks (during instrument to reportype conversion) that are empty 
  !Still keep original stat blocks that are empty
  if (sta(js)%lexpended .and. .not.sta(js)%lldata) cycle loopstat
  if (.not.sta(js)%lexpended .and. .not.sta(js)%lldata) then !only remove if data available from similar expended blocks
   do idx=1, insdef
      if (sta(idx)%kind==8) then
        if (sta(idx)%expendedfrom==sta(js)%expendedfrom .and. sta(idx)%lldata) cycle loopstat
      else
        if (sta(idx)%expendedfrom==sta(js)%expendedfrom .and.  &
            sta(idx)%comment==sta(js)%comment .and. &
            sta(idx)%flagsel(1)==sta(js)%flagsel(1) .and. sta(idx)%lldata) cycle loopstat
      endif
   enddo
  endif

  if (.not.lhuman .and. lwritestat .and. .not.(sta(js)%kind == 8)) write(iout,'(''#####################################'')')

      ! Dump the soft stat definition

  if (sta(js)%kind/=8 .or. lwrsoftdefk8) then
   if (.not.lhuman) write(iout,'(''################################################# '')') 
   if (.not.lhuman) write(iout,'(''BEGIN STATDEF '',i3)') js
   call wrsoftdef(iout,lhuman,js)      ! print the stat definition
   if ( sta(js)%kind == 8 ) then
     if (.not.lhuman .and. .not.(sta(js)%scatwrite=='y')) write(iout,'(''END STATDEF'')')
     if (.not.lhuman) write(iout,'(''################################################# '')') 
   else
     if (.not.lhuman) write(iout,'(''END STATDEF'')')
     if (.not.lhuman) write(iout,'(''################################################# '')') 
   endif
  endif

  if (sta(js)%kind==7) cycle loopstat

  ityp=sta(js)%typ(1)  ! obs type (well, the first in the list, really)
  if (llbufr) then
    itypbufr=ityp
  else
    itypbufr=sta(js)%bufrtyp(1)
  endif
 ! parameter type (well, the first in the list, really)
 ! but we take proper account for derived types like wind speed
  ipar=sta(js)%par(1)  ! parameter type (well, the first in the list, really)
  if (sta(js)%ispeed) then
    if (ipar == 3) then
      ipar=1001
    else 
      ipar=1002
    endif
  elseif (sta(js)%idirec) then
    if (ipar == 3) then
      ipar=1003
    else 
      ipar=1004
    endif
    ipar=1002
  elseif (sta(js)%isvect) then
    if (ipar == 3) then
      ipar=1005
    else 
      ipar=1006
    endif
    ipar=1003
  elseif (sta(js)%irhum) then
    ipar=1007
  else
    ipar=sta(js)%par(1)  ! parameter type (well, the first in the list, really)
  endif
  if (llbufr) then
    iparbufr=ipar
  else
    iparbufr=sta(js)%bufrpar(1)
  endif

  iins=sta(js)%instrum(1) ! instrument type

  if  (iins==78411) then
    llairs=.true.
  else
    llairs=.false.
  endif 

  if (lgeowrite) then  
    if (any(itypbufr==(/54,55,57/))) then ! For TOVS, ATOVS and AIRS
      iins_nf=mod(iins,100)*1000+iins/100*1000000
    else
      iins_nf=iins
    endif
  endif

      ! Dump the soft stat contents, one per item.

      ! Print data of classic rms plot

  if (sta(js)%kind==1) then
    do ji=1,sta(js)%nbitm
      lldata=(sum(sta(js)%pop(:,:,:,ji))>0)
      if (.not.lhuman .and. lwritestat) write(iout,'(''BEGIN STATITEM'',i3)') ji
      if (lldata .and. lwritestat) write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
      ! Different prints are required depending on the vertical binning
      if (sta(js)%nbbin2==0) then
        if (sta(js)%nbbin==0) then
          ! Use standard pressure binning
          if (lldata) &
           write(iout,'(a)') '#Pressure    number     min            max' // &
                             '           avg            rms'
          ! we strip the dataless, topmost layers off the human printout.
          do jp=1,inpress
            ipop=sta(js)%pop(jp,1,1,ji)
            if (ipop>0) then
              zave=sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny)
              zrms=max(abs(zave),sqrt(sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny)))
              write(iout,'(f7.1,i9,4(1x,g14.4))') &
                zrmspress(jp),ipop,sta(js)%stat(jp,1,1,ji,idxmin), &
                sta(js)%stat(jp,1,1,ji,idxmax),zave,zrms 
            endif
          enddo
        else
          ! write according to ad hoc binning, without beautification
          if (lldata) &
           write(iout,'(a)') '#index       number       min         max' // &
                             '            avg            rms'
          do jp=1,sta(js)%nbbin
            ipop=sta(js)%pop(jp,1,1,ji)
            if (ipop>0 .and. sta(js)%channel(jp) .and. .not. lhovwrite) then
              zave=sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny)
              zrms=max(abs(zave),sqrt(sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny)))

              ! AIRS frequencies written instead of channel number.
              ! observed values are printed with higher accuracy
              if (llairs) then
                zchan=airsfreq(jp)
                if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
                  cfmt='(f7.4,i9,4(1x,g14.6))'
                else
                  cfmt='(f7.4,i9,4(1x,g14.4))'
                endif
              else
                zchan=float(jp)
                if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
                  cfmt='(f7.1,i9,4(1x,g14.6))'
                else
                  cfmt='(f7.1,i9,4(1x,g14.4))'
                endif
              endif

              write(iout,cfmt) zchan,ipop, sta(js)%stat(jp,1,1,ji,idxmin), &
                 sta(js)%stat(jp,1,1,ji,idxmax),zave,zrms
            endif
            if (lhovwrite) then !to print out the bins even if there are no data
              ! observed values are printed with higher accuracy
              zave=sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny)
              zrms=max(abs(zave),sqrt(sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny)))

              if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
                cfmt='(f7.1,i9,4(1x,g14.6))'
              else
                cfmt='(f7.1,i9,4(1x,g14.4))'
              endif
              if (ipop /= 0) then
                write(iout,cfmt) float(jp),ipop,sta(js)%stat(jp,1,1,ji,idxmin), &
                 sta(js)%stat(jp,1,1,ji,idxmax),zave,zrms
              else
                write(iout,'(f7.1,i9,4(9x,f6.0))') float(jp), ipop, &
                 -9999.,-9999., -9999., -9999.
              endif
            endif
          enddo
        endif
      else
        if (sta(js)%nbbin3 == 0) then
          write(iout,'(a)') '#bin1  bin2     number       min            max' // &
                            '            avg            rms'
        else
          write(iout,'(a)') '#bin1  bin2  chan     number       min            max' // &
                            '            avg            rms'
        endif
        lastjc=huge(lastjc)
        do jp3=1,max(1,sta(js)%nbbin3)
          if (llairs) then
            jc=mairschannel(jp3+loffset(js))
          else
            jc=jp3+loffset(js)
          endif
          do jp=1,sta(js)%nbbin
            do jp2=1,sta(js)%nbbin2
              ipop=sta(js)%pop(jp,jp2,jp3,ji)
              if (ipop>0) then
                zave=sta(js)%stat(jp,jp2,jp3,ji,idxavg)/(float(ipop)+ztiny)
                zrms=max(abs(zave),sqrt(sta(js)%stat(jp,jp2,jp3,ji,idxrms)/(float(ipop)+ztiny)))
                if (lgeowrite) then  
                  if (sta(js)%itm(ji).ne.lastitm .or. ipar.ne.lastipar .or. &
                    &  iins_nf.ne.lastiins_nf .or. jc.ne.lastjc .or. &
                    &  sta(js)%flagsel(1).ne.lastflagsel .or. ityp.ne.lastityp) then
                     write(igeoid,'(a,i5,1x,i5,1x,i10.10,1x,i10,1x,i2,1x,i3,2F6.2)') &
                       ' Data follows for ', &
                       sta(js)%itm(ji),ipar,iins_nf,jc,sta(js)%flagsel(1),ityp, &
                       sta(js)%sizebin,sta(js)%sizebin2
                     lastitm=sta(js)%itm(ji)
                     lastipar=ipar
                     lastiins_nf=iins_nf
                     lastflagsel=sta(js)%flagsel(1)
                     lastityp=ityp
                     lastjc=jc
                  endif
                  write(igeoid,'(2(1x,i3),1x,i9,1x,g14.6,1x,g14.6)') jp2,jp,ipop,zave,zrms

                endif
                if (lwritestat) then
                   zave=sta(js)%stat(jp,jp2,jp3,ji,idxavg)/(float(ipop)+ztiny)
                   if (sta(js)%nbbin3 == 0) then
                     write(iout,'(2(1x,f5.0),1x,i9,4(1x,g14.6))') &
                      real(jp),real(jp2),ipop, &
                      sta(js)%stat(jp,jp2,jp3,ji,idxmin),sta(js)%stat(jp,jp2,jp3,ji,idxmax),   &
                      zave, zrms
                   else 
                     write(iout,'(2(1x,f5.0),1x,f7.0,1x,i9,4(1x,g14.6))') &
                      real(jp),real(jp2),real(jc),ipop, &
                      sta(js)%stat(jp,jp2,jp3,ji,idxmin),sta(js)%stat(jp,jp2,jp3,ji,idxmax),   &
                      zave, zrms
                   endif
                endif
              endif
            enddo
          enddo
        enddo
      endif
      if (.not.lhuman .and. lwritestat) write(iout,'(''END STATITEM'',i3)') ji
      if (lhuman) write(iout,'(1x)')
    enddo

     ! Print data of classic histogram plot

  elseif (sta(js)%kind==2) then
    loddbin=.false.
    if (mod(sta(js)%nbbin,2)==1) loddbin=.true.
    do ji=1,sta(js)%nbitm
      lldata=(sum(sta(js)%pop(:,:,:,ji))>0)
      if (.not.lhuman) write(iout,'(''BEGIN STATITEM'',i3)') ji
      if (lldata) write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
      zpop=float(sum(sta(js)%pop(:,:,:,ji)))
      zpop=max(zpop,ztiny)    ! security
      zave=sta(js)%stat(1,1,1,ji,idxavg)/zpop
      zrms=max(abs(zave),sqrt(sta(js)%stat(1,1,1,ji,idxrms)/zpop))
      if (lhuman) then
        write(iout,'(''total population='',i12)') int(zpop)
        write(iout,'('' min='',g14.3,''    max='',g14.3)')  &
          sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax)
        write(iout,'(''mean='',g14.3,''    rms='',g14.3)')  zave,zrms
      else             ! machines don't like pretty printouts 
        if (lldata) then
          write(iout,'(a)') &
            '#                pop      min        max        mean        rms'
          ! observed values are printed with higher accuracy
          if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
            write(iout,'(i12,4(1x,g14.6))') int(zpop), &
             sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax),  &
             zave,zrms
          else
            write(iout,'(i12,4(1x,g14.3))') int(zpop), &
             sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax),  &
             zave,zrms
          endif
        endif
      endif

      if (lldata) write(iout,'(a)') '#bin   population     minvalue    maxvalue'
      do jbin=1,sta(js)%nbbin
        ibin=jbin
        ! Invert magic formulae to find the bin boundaries
        if (loddbin) then
          zlo=sta(js)%sizebin*( float(ibin-(sta(js)%nbbin+1)/2) - 0.5 ) &
              + sta(js)%refval
        else
          zlo=sta(js)%sizebin*  float(ibin-sta(js)%nbbin/2-1) &
              + sta(js)%refval
        endif
        zhi=zlo+sta(js)%sizebin
        if (jbin==1) zlo=-0.999e9
        if (jbin==sta(js)%nbbin) zhi=0.999e9

        if (sta(js)%pop(jbin,1,1,ji)>0) &
         write(iout,'(i3,1x,i12,2(1x,g14.4))') jbin,sta(js)%pop(jbin,1,1,ji),zlo,zhi
      enddo
      if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
      if (lhuman) write(iout,'(1x)')
    enddo

      ! Print data of usage chart

  elseif (sta(js)%kind==3) then
    do ji=1,sta(js)%nbitm
      if (.not.lhuman) write(iout,'(''BEGIN STATITEM'',i3)') ji
      write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
      write(iout,'(a)') '#       total      passive  blacklisted' // &
                        '       failed         used varQC-rejected'
      write(iout,'(6(1x,i12))') sta(js)%pop(idxtot,1,1,ji), &
        sta(js)%pop(idxpas,1,1,ji),sta(js)%pop(idxblk,1,1,ji), &
        sta(js)%pop(idxfai,1,1,ji),sta(js)%pop(idxuse,1,1,ji), &
        sta(js)%pop(idxvqc,1,1,ji)
      ipop=sta(js)%pop(idxtot,1,1,ji)
      write(iout,'(a)') '#      min            max' // &
                        '           average         rms'
      zave=sta(js)%stat(1,1,1,ji,idxavg)/(float(ipop)+ztiny)
      zrms=max(abs(zave),sqrt(sta(js)%stat(1,1,1,ji,idxrms)/(float(ipop)+ztiny)))
      write(iout,'(4(1x,g14.3))') &
         sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax),zave,zrms 
      ipop=sta(js)%pop(idxuse,1,1,ji)
      write(iout,'(a)') '#used: min            max' // &
                        '           average         rms'

      zave=sta(js)%stat(2,1,1,ji,idxavg)/(float(ipop)+ztiny)
      zrms=max(abs(zave),sqrt(sta(js)%stat(2,1,1,ji,idxrms)/(float(ipop)+ztiny)))
      write(iout,'(4(1x,g14.3))') &
         sta(js)%stat(2,1,1,ji,idxmin),sta(js)%stat(2,1,1,ji,idxmax),zave,zrms
      if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
      if (lhuman) write(iout,'(1x)')
    enddo

      ! no printout of obs listing

  elseif (sta(js)%kind==4) then

      ! Print data of time profile

  elseif (sta(js)%kind==5) then
    do ji=1,sta(js)%nbitm
      if (.not.lhuman) write(iout,'(''BEGIN STATITEM'',i3)') ji
      write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
      write(iout,'(a)') '#timeindex   number       min         max' // &
                        '            avg            rms'
      do jp=1,sta(js)%nbbin
        ipop=sta(js)%pop(jp,1,1,ji)
        zave=sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny)
        zrms=max(abs(zave),sqrt(sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny)))
        write(iout,'(2i9,4(1x,g14.4))') &
            jp,ipop, &
            sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),zave,zrms
      enddo
    if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
    if (lhuman) write(iout,'(1x)')
    enddo

      ! Print data of autocovariance

  elseif (sta(js)%kind==6) then
    do ji=1,sta(js)%nbitm
      if (.not.lhuman) write(iout,'(''BEGIN STATITEM'',i3)') ji
      write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
      write(iout,'(a)') '#distindex   number       min         max' // &
                        '            avg            rms'
      do jp=1,sta(js)%nbbin
        ipop=sta(js)%pop(jp,1,1,ji)
        zave=sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny)
        zrms=max(abs(zave),sqrt(sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny)))
        write(iout,'(2i9,4(1x,g14.4))') &
            jp,ipop, &
            sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),zave,zrms
      enddo
    if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
    if (lhuman) write(iout,'(1x)')
    enddo

  elseif (sta(js)%kind==8) then

    if (sta(js)%nbbin==0)  sta(js)%nbbin=inpress

    if (sta(js)%alarm=='y' .and. sta(js)%lres) then
      call writealarm(js)
    endif

    if ( sta(js)%instrum(1) /= 77777 .and.  (sta(js)%lowresgrib == 'y' &
     .or. sta(js)%highresgrib == 'y' .or. sta(js)%solartimegrib == 'y' &
     .or. sta(js)%fovgrib == 'y' .or. sta(js)%locgrib == 'y') ) then
      nparams=sta(js)%nbitm
      nscans=max(1,sta(js)%nbbin2)
      if (sta(js)%fovgrib == 'y') nscans=1
      if (sta(js)%orbitstat == 'y') nscans=2
      if (allocated(statgridH) .or. allocated(statgridG) .or. allocated(statgridSOL) .or. &
          allocated(statgridFV) .or. allocated(statgridloc)) then
        if (sta(js)%lhres .or. sta(js)%lres .or. sta(js)%lsol .or. sta(js)%lfov .or. sta(js)%lloc ) then
          call writegridstats(js)
          do ii=1, sta(js)%nbr_tslot
            do jj=1, sta(js)%nbbin
             do jf=1, sta(js)%nbflag
               do jt= 1, 3*nparams+1
                 do jq=1, sta(js)%nbbin2
                  if (sta(js)%lfov) deallocate(statgridFV(js)%StatFV(ii,jj,jt,jf,jq)%stat2D)
                  if (sta(js)%lhres .and. jq .le. nscans) deallocate(statgridG(js)%StatG(ii,jj,jq,jt,jf)%stat2D)
                  if (sta(js)%lsol .and. jq .le. nscans) deallocate(statgridSOL(js)%StatH(ii,jj,jq,jt,jf,1)%stat2D)
                  do iss=1, sta(js)%nbsurf
                    if (sta(js)%lres .and. jq .le. nscans) deallocate(statgridH(js)%StatH(ii,jj,jq,jt,jf,iss)%stat2D)
                    if (sta(js)%lloc .and. jq .le. nscans) deallocate(statgridloc(js)%StatH(ii,jj,jq,jt,jf,iss)%stat2D)
                  enddo
                 enddo
               enddo
             enddo
            enddo
          enddo
          if (sta(js)%lhres) deallocate(statgridG(js)%StatG)
          if (sta(js)%lsol) deallocate(statgridSOL(js)%StatH)
          if (sta(js)%lfov) deallocate(statgridFV(js)%StatFV)
          if (sta(js)%lres) deallocate(statgridH(js)%StatH)
          if (sta(js)%lloc) deallocate(statgridloc(js)%StatH)
          if (allocated(gaussgrid)) then
            if (associated(gaussgrid(js)%zlatedge)) deallocate(gaussgrid(js)%zlatedge)
            if (associated(gaussgrid(js)%zlonedge)) deallocate(gaussgrid(js)%zlonedge)
            if (associated(gaussgrid(js)%nlatpts)) deallocate(gaussgrid(js)%nlatpts)
            if (associated(gaussgrid(js)%zgauslat)) deallocate(gaussgrid(js)%zgauslat)
          endif
        else
          WRITE(*,*)  "Warning: there is no data for the following data selection:" 
          if (associated (sta(js)%streams) .and. sta(js)%nbstreams .gt. 0) then
             WRITE(*,*)  "Instrument:", sta(js)%instrum(1), "datastream:", sta(js)%streams(1)
          else
             WRITE(*,*)  "Instrument:", sta(js)%instrum(1)
          endif
          WRITE(*,*)  "No grib file will be produced"
         endif
      else
          WRITE(*,*)  "Warning: there is no data in all stat blocks:"
          WRITE(*,*)  "No gribs will be produced"
      endif
    endif
    if ( sta(js)%scatwrite == 'y' .and. sta(js)%lscat ) then
      call writescat(js)
      deallocate(statscat(js)%ScatG)
    endif

  endif

enddo loopstat
if (.not.lhuman) close(iout)
if (.not.lhuman) close(igeoid)
  
return
end
