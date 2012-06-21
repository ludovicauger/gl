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

integer iout,js,ji,jp,jp2,jp3,ipop,jbin,ibin,ityp,ipar,iins,iins_nf,itypbufr,iparbufr
real zpop,zlo,zhi

logical :: llbufr,llairs,lldata
logical loddbin          ! true if the histogram has an odd number of bins


if (myproc > 1) return
if (insdef==0) return
print*,'-----------------------------------------------------------------'
print*,'--------- OBS SOFT STATISTICS SUMMARY ---------------------------'
if (lhuman) then
  iout=6           ! Fortran unit of stdout
else
  print*,' Writing to file : ',trim(cstatoutFname)
  iout=iunit
  open(iout,file=cstatoutFname,form='formatted')
  if (lwmobufr) then
    write(iout,'(a)') '#obstat version 3'
  else
    write(iout,'(a)') '#obstat version 2'
  endif
endif

llbufr= (cobsformat=='BUFR')

loopstat : do js=1,insdef
  if (.not.lhuman) write(iout,'(''#####################################'')')

      ! Dump the soft stat definition

  if (.not.lhuman) write(iout,'(''BEGIN STATDEF '',i3)') js
  call wrsoftdef(iout,lhuman,js)      ! print the stat definition
  if (.not.lhuman) write(iout,'(''END STATDEF'')')

  if (sta(js)%kind==7) cycle loopstat

  ityp=sta(js)%typ(1)  ! obs type (well, the first in the list, really)
  if (llbufr) then
    itypbufr=ityp
  else
    itypbufr=sta(js)%bufrtyp(1)
  endif
  ipar=sta(js)%par(1)  ! parameter type (well, the first in the list, really)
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


      ! Dump the soft stat contents, one per item.

      ! Print data of classic rms plot

  if (sta(js)%kind==1) then
    do ji=1,sta(js)%nbitm
      lldata=(sum(sta(js)%pop(:,:,:,ji))>0)
      if (.not.lhuman) write(iout,'(''BEGIN STATITEM'',i3)') ji
      if (lldata) write(iout,'(a)') '#item: ' // cobit(sta(js)%itm(ji))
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
              write(iout,'(f7.1,i9,4(1x,g14.4))') &
                zrmspress(jp),ipop, &
                sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
            endif
          enddo
        else
          ! write according to ad hoc binning, without beautification
          if (lldata) &
           write(iout,'(a)') '#index       number       min         max' // &
                             '            avg            rms'
          do jp=1,sta(js)%nbbin
            ipop=sta(js)%pop(jp,1,1,ji)
            if (ipop>0 .and. .not. lhovwrite) then
              if (llairs) then
                write(iout,'(f7.4,i9,4(1x,g14.4))') airsfreq(jp),ipop, &
                 sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                 sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                 sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
              else
                ! observed values are printed with higher accuracy
                if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
                  write(iout,'(f7.1,i9,4(1x,g14.6))') float(jp),ipop, &
                   sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                   sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                   sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
                else
                  write(iout,'(f7.1,i9,4(1x,g14.4))') float(jp),ipop, &
                   sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                   sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                   sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
                endif
              endif
            endif
            if (lhovwrite) then !to print out the bins even if there are no data
              if (llairs) then
                write(iout,'(f7.4,i9,4(1x,g14.4))') airsfreq(jp),ipop, &
                 sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                 sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                 sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
              else
                ! observed values are printed with higher accuracy
                if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
                  if(ipop /= 0) then
                    write(iout,'(f7.1,i9,4(1x,g14.6))') float(jp),ipop, &
                     sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                     sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                     sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
                  else
                    write(iout,'(f7.1,i9,4(5x,f6.0))') float(jp),-9999, &
                     -9999.,-9999., -9999., -9999.
                  endif
                else
                  if(ipop /= 0) then
                    write(iout,'(f7.1,i9,4(1x,g14.4))') float(jp),ipop, &
                     sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
                     sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
                     sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
                  else
                    write(iout,'(f7.1,i9,4(5x,f6.0))') float(jp),-9999, &
                     -9999.,-9999., -9999., -9999.
                  endif
                endif
              endif
            endif
          enddo
        endif
      else
        write(iout,'(a)') '#bin1 bin2 bin3   number       min         max' // &
                             '            avg            rms'
        do jp3=1,sta(js)%nbbin3
          do jp=1,sta(js)%nbbin
            do jp2=1,sta(js)%nbbin2
              ipop=sta(js)%pop(jp,jp2,jp3,ji)
              if (ipop>0) then
                 write(iout,'(3(1x,f4.0),1x,i9,4(1x,g14.6))') &
                  real(jp),real(jp2),real(jp3),ipop, &
                  sta(js)%stat(jp,jp2,jp3,ji,idxmin),sta(js)%stat(jp,jp2,jp3,ji,idxmax),   &
                  sta(js)%stat(jp,jp2,jp3,ji,idxavg)/(float(ipop)+ztiny), &
                  sqrt(sta(js)%stat(jp,jp2,jp3,ji,idxrms)/(float(ipop)+ztiny) )
                if (lgeowrite) then
                  if (any(itypbufr==(/54,55/))) then ! For TOVS and ATOVS
                     iins_nf=mod(iins,100)*1000+iins/100*1000000
                  else
                     iins_nf=iins
                  endif
                  write(igeoid,'(2(1x,i3),1x,i9,1x,g14.6,1x,i2,1x,i5,1x,i10.10,1x,i3,1x,i2,1x,i3)') jp2,jp, &
                       ipop, sta(js)%stat(jp,jp2,jp3,ji,idxavg)/(float(ipop)+ztiny), &
                       sta(js)%itm(ji),ipar,iins_nf,jp3,sta(js)%flagsel,ityp
                endif
              endif
            enddo
          enddo
        enddo
      endif
      if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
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
      if (lhuman) then
        write(iout,'(''total population='',i12)') int(zpop)
        write(iout,'('' min='',g14.3,''    max='',g14.3)')  &
          sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax)
        write(iout,'(''mean='',g14.3,''    rms='',g14.3)')  &
          sta(js)%stat(1,1,1,ji,idxavg)/zpop,sqrt(sta(js)%stat(1,1,1,ji,idxrms)/zpop)
      else             ! machines don't like pretty printouts 
        if (lldata) then
          write(iout,'(a)') &
            '#                pop      min        max        mean        rms'
          ! observed values are printed with higher accuracy
          if (trim(cobit(sta(js)%itm(ji)))=='datum observed value') then
            write(iout,'(i12,4(1x,g14.6))') int(zpop), &
             sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax),  &
             sta(js)%stat(1,1,1,ji,idxavg)/zpop,sqrt(sta(js)%stat(1,1,1,ji,idxrms)/zpop)
          else
            write(iout,'(i12,4(1x,g14.3))') int(zpop), &
             sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax),  &
             sta(js)%stat(1,1,1,ji,idxavg)/zpop,sqrt(sta(js)%stat(1,1,1,ji,idxrms)/zpop)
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
         write(iout,'(i2,1x,i12,2(1x,g14.4))') jbin,sta(js)%pop(jbin,1,1,ji),zlo,zhi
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
      write(iout,'(4(1x,g14.3))') &
         sta(js)%stat(1,1,1,ji,idxmin),sta(js)%stat(1,1,1,ji,idxmax), &
         sta(js)%stat(1,1,1,ji,idxavg)/(float(ipop)+ztiny), &
         sqrt( sta(js)%stat(1,1,1,ji,idxrms)/(float(ipop)+ztiny) )
      ipop=sta(js)%pop(idxuse,1,1,ji)
      write(iout,'(a)') '#used: min            max' // &
                        '           average         rms'
      write(iout,'(4(1x,g14.3))') &
         sta(js)%stat(2,1,1,ji,idxmin),sta(js)%stat(2,1,1,ji,idxmax), &
         sta(js)%stat(2,1,1,ji,idxavg)/(float(ipop)+ztiny), &
         sqrt( sta(js)%stat(2,1,1,ji,idxrms)/(float(ipop)+ztiny) )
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
        write(iout,'(2i9,4(1x,g14.4))') &
            jp,ipop, &
            sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
            sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
            sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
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
        write(iout,'(2i9,4(1x,g14.4))') &
            jp,ipop, &
            sta(js)%stat(jp,1,1,ji,idxmin),sta(js)%stat(jp,1,1,ji,idxmax),   &
            sta(js)%stat(jp,1,1,ji,idxavg)/(float(ipop)+ztiny),      &
            sqrt( sta(js)%stat(jp,1,1,ji,idxrms)/(float(ipop)+ztiny) )
      enddo
    if (.not.lhuman) write(iout,'(''END STATITEM'',i3)') ji
    if (lhuman) write(iout,'(1x)')
    enddo



  endif

enddo loopstat
if (.not.lhuman) close(iout)
    
  
return
end
