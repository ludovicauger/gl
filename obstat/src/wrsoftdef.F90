subroutine wrsoftdef(iout,lhuman,idx)

! Low-level routines to print the definition of a soft statistics

!   argument lhuman : .f. -> raw dump to ascii file
!                     .t. -> beautified printout for human eyes on stdout
!            iout = logical unit
!   argument idx = index of statdef in structure sta (see module statsoft)

use globvar
use obsdata
use statsoft
use bufrcodes

implicit none

integer ilen,jj,ik,jk,ins

integer, intent(in) :: iout,idx
logical, intent(in) :: lhuman

character ctyp*50,cpar*50,citm*50,cins*50
logical llbufr
integer ii

llbufr= (cobsformat=='BUFR')

! Dump the soft stat definition
! The format for lhuman=.false. must match exactly the inisoftdef routine.

ilen=len_trim(sta(idx)%comment)
write(iout,'(''comment= '',a)') ''''//sta(idx)%comment(1:ilen)//''''
if (lhuman) then
  if (sta(idx)%kind==1) write(iout,*) 'statkind= 1  (rms profile)'
  if (sta(idx)%kind==2) write(iout,*) 'statkind= 2  (histogram)'
  if (sta(idx)%kind==3) write(iout,*) 'statkind= 3  (usage chart)'
  if (sta(idx)%kind==4) write(iout,*) 'statkind= 4  (geopoints)'
  if (sta(idx)%kind==5) write(iout,*) 'statkind= 5  (time profile)'
  if (sta(idx)%kind==6) write(iout,*) 'statkind= 6  (autocovariances)'
  if (sta(idx)%kind==7) write(iout,*) 'statkind= 7  (pagebreak)'
  if (sta(idx)%kind==8) write(iout,*) 'statkind= 8  (grib production)'
else
  write(iout,'(''statkind='',i2)') sta(idx)%kind
endif

if (sta(idx)%kind==7) return

if (sta(idx)%kind==8) then
    if (sta(idx)%highresgrib=='y') write(iout,'(''highresgrib= '',a)') sta(idx)%highresgrib
    if (sta(idx)%lowresgrib=='y') write(iout,'(''lowresgrib= '',a)') sta(idx)%lowresgrib
    if (sta(idx)%fovgrib=='y') write(iout,'(''fovgrib= '',a)') sta(idx)%fovgrib
    if (sta(idx)%solartimegrib=='y') write(iout,'(''solartimegrib= '',a)') sta(idx)%solartimegrib
    if (sta(idx)%orbitstat=='y') write(iout,'(''orbitstat= '',a)') sta(idx)%orbitstat
    if (sta(idx)%locgrib=='y') write(iout,'(''locgrib= '',a)') sta(idx)%locgrib
endif

! Write area name if available, else bounds.
! Write layer only if non-default.

if (sta(idx)%areatag/='??? ') then
  if ((sta(idx)%vmin/=-abs(rindef)).and. &
 &      (sta(idx)%vmax/=+abs(rindef))) then
    write(iout,'(''areaNSEW= '',a,2(2x,f10.1))') &
      sta(idx)%areatag,sta(idx)%vmin,sta(idx)%vmax
  else
    write(iout,'(''areaNSEW= '',a)') trim(sta(idx)%areatag)
  endif
else
  if ((sta(idx)%vmin/=-abs(rindef)).and. &
&     (sta(idx)%vmax/=abs(rindef))) then
    write(iout,'(''areaNSEW= '',4(f10.1),2(2x,f10.1))') &
     sta(idx)%north,sta(idx)%south,sta(idx)%east,sta(idx)%west, &
     sta(idx)%vmin,sta(idx)%vmax
  else
    write(iout,'(''areaNSEW= '',4(f10.1),a1)') &
     sta(idx)%north,sta(idx)%south,sta(idx)%east,sta(idx)%west
  endif
endif

if (sta(idx)%kind==8) then
  write(iout,'(''grid= '',a,1x,f5.1,2(1x,f6.1))') sta(idx)%gridtyp, sta(idx)%resol,sta(idx)%zhlon,sta(idx)%zhlat
   if (sta(idx)%locgrib == 'y') then
     write(iout,'(''locareas= '',30(a9,1x))') (sta(idx)%locareas(jk),jk=1,sta(idx)%nbrlocareas)
   endif
endif
if (sta(idx)%nbsurf .gt. 1 .or. sta(idx)%surfs(1)/=4) &
  & write(iout,'(''surfaces= '', 4(I1,1X))') (sta(idx)%surfs(jk),jk=1,sta(idx)%nbsurf)
if (sta(idx)%nbr_tslot .gt. 1) write(iout,'(''tslot= '',I3)') sta(idx)%tslot
if (sta(idx)%nbr_tslot .gt. 1 .and. sta(idx)%nbr_tslot /= 999 ) write(iout,'(''timeslot= '',I3)') sta(idx)%timeslot

! Humans do not need to know how long the typ,par,itm arrays are.
! but they like to know all the names of typ,par,ins.

if (.not.lhuman) write(iout,'(''nbtypparitm='',3(i10))') &
        sta(idx)%nbtyp,sta(idx)%nbpar,sta(idx)%nbitm

if (lwrbufrtypes.and..not.llbufr) then
  write(iout,'(''types='',10(i6))')  &
   (sta(idx)%bufrtyp(jj),jj=1,sta(idx)%nbbufrtyp)
else
  write(iout,'(''types='',10(i6))')  &
   (sta(idx)%typ(jj),jj=1,sta(idx)%nbtyp)
endif

if (lhuman) then
  ctyp='(unknown type)'
  if (lwrbufrtypes.and..not.llbufr) then
    do jj=1,sta(idx)%nbbufrtyp
      do jk=1,size(isubtypcode,dim=1)
        if (isubtypcode(jk,1)==sta(idx)%bufrtyp(jj)) ctyp=csubtypname(jk)
      enddo
      write(iout,*) '  (',trim(ctyp),')'
    enddo
  else
    do jj=1,sta(idx)%nbtyp
      do jk=1,size(isubtypcode,dim=1)
        if (isubtypcode(jk,2)==sta(idx)%typ(jj)) ctyp=csubtypname(jk)
      enddo
      write(iout,*) '  (',trim(ctyp),')'
    enddo
  endif
endif

if (lwrbufrtypes.and..not.llbufr) then
  write(iout,'(''params='',10(i6))') &
   (sta(idx)%bufrpar(jj),jj=1,sta(idx)%nbpar)
else
  write(iout,'(''params='',10(i6))') &
   (sta(idx)%par(jj),jj=1,sta(idx)%nbpar)
endif

if (lhuman) then
  cpar='(unknown param)'
  do jj=1,sta(idx)%nbpar
    do jk=1,size(iparcode,dim=1)
      if (iparcode(jk,ndatabase)==sta(idx)%par(jj)) cpar=cparname(jk)
    enddo
    write(iout,*) '  (',trim(cpar),')'
  enddo
endif

write(iout,'(''items='',20(i6))')  (sta(idx)%itm(jj),jj=1,sta(idx)%nbitm)
if (lhuman) then
  do jj=1,sta(idx)%nbitm
    citm=cobit(sta(idx)%itm(jj))
    write(iout,*) '  (',trim(citm),')'
  enddo
endif

if (all(sta(idx)%instrum/=-1)) then   ! Use instrument=
  if (maxval(sta(idx)%instrum(:))< 1000) then
    write(iout,'(''instrument='',25(i4))') &
      (sta(idx)%instrum(jj),jj=1,sta(idx)%nbins)
  else
    write(iout,'(''instrument='',10(i10))') &
      (sta(idx)%instrum(jj),jj=1,sta(idx)%nbins)
  endif
else                                  ! Use reportype=
  if (maxval(sta(idx)%reportype(:))< 1000) then
    write(iout,'(''reportype='',25(i4))') &
      (sta(idx)%reportype(jj),jj=1,sta(idx)%nbins)
  else
    write(iout,'(''reportype='',10(i10))') &
      (sta(idx)%reportype(jj),jj=1,sta(idx)%nbins)
  endif
endif

if (sta(idx)%iswild) then
  write(iout,'(''wildcard= '',a3)') 'yes'
endif

if (sta(idx)%nbstreams>0) then
  write(iout,'(''datastream='',25(i4))') &
    (sta(idx)%streams(jj),jj=1,sta(idx)%nbstreams)
endif

if (lhuman) then
  if (sta(idx)%instrum(1)==999.) then
    write(iout,*) '  (any instrument)'
  else
    cins='(unknown instrument)'
    do jj=1,sta(idx)%nbins
      do jk=1,size(iinstcode)
        if (iinstcode(jk)==sta(idx)%instrum(jj)) cins=cinstname(jk)
      enddo
      write(iout,*) '  (',trim(cins),')'
    enddo
  endif
endif

if (lhuman) then
  if (sta(idx)%flagsel(1)==1) write(iout,*) 'flagfilter=1 (active data only)'
  if (sta(idx)%flagsel(1)==2) write(iout,*) 'flagfilter=2 (all data with fbk)'
  if (sta(idx)%flagsel(1)==3) write(iout,*) 'flagfilter=3 (not active data only)'
  if (sta(idx)%flagsel(1)==4) write(iout,*) 'flagfilter=4(best active data only)'
  if (sta(idx)%flagsel(1)==5) write(iout,*) 'flagfilter=5 (used data only)'
  if (sta(idx)%flagsel(1)==6) write(iout,*) 'flagfilter=6 (varqc-rejected data)'
  if (sta(idx)%flagsel(1)==7) write(iout,*) 'flagfilter=7 (blacklisted data)'
  if (sta(idx)%flagsel(1)==8) write(iout,*) 'flagfilter=8 (failed data only)'
  if (sta(idx)%flagsel(1)==9) write(iout,*) 'flagfilter=9 (data passed fg check)'
  if (sta(idx)%flagsel(1)==10) write(iout,*) 'flagfilter=10 (not rejected data)'
  if (sta(idx)%flagsel(1)==11) write(iout,*) 'flagfilter=11 (active and passive)'
  if (sta(idx)%flagsel(1)==12) write(iout,*) 'flagfilter=12 (good reo3 data)'
  if (sta(idx)%flagsel(1)==13) write(iout,*) 'flagfilter=13 (fg rejected data)'
  if (sta(idx)%flagsel(1)==14) write(iout,*) 'flagfilter=14 (not blacklisted data)'
else
  if (sta(idx)%kind==8) then
    write(iout,'(''flagfilter= '',10(I3,1X))') (sta(idx)%flagsel(jk),jk=1,sta(idx)%nbflag)
  else
    write(iout,'(''flagfilter= '',i3)') sta(idx)%flagsel(1)
  endif
endif

if (sta(idx)%qi1limits(1)/=0. .or. sta(idx)%qi1limits(2)/=100.) then
  write(iout,'(''qi1limits='',2F6.1)') sta(idx)%qi1limits(1:2)
endif
if (sta(idx)%qi3limits(1)/=0. .or. sta(idx)%qi3limits(2)/=100.) then
  write(iout,'(''qi3limits='',2F6.1)') sta(idx)%qi3limits(1:2)
endif
if (sta(idx)%pclear(1)/=0. .or. sta(idx)%pclear(2)/=100.) then
  write(iout,'(''pclear='',2F6.1)') sta(idx)%pclear(1:2)
endif
if (sta(idx)%sizebin/=0) &
  write(iout,'(''sizebin='',g15.3)') sta(idx)%sizebin
if (sta(idx)%refval/=0) &
  write(iout,'(''refval='',g15.3)') sta(idx)%refval
if (sta(idx)%nbbin/=0) &
  write(iout,'(''nbbin='',i6)') sta(idx)%nbbin
if (sta(idx)%kind==8) then
  if (sta(idx)%llpress) then
    write(iout,'(''pres_t= '', 25(F7.0,1X))') sta(idx)%pres_t(:)
    write(iout,'(''pres_b= '', 25(F7.0,1X))') sta(idx)%pres_b(:)
  endif
endif
if (sta(idx)%nbchannels/=0) then
  write(iout,'(''channels='',25(i5))')  (sta(idx)%channels(jj),jj=1,sta(idx)%nbchannels)
endif
if (sta(idx)%coorditem/=0) &
  write(iout,'(''coorditem='',i6)') sta(idx)%coorditem

if (sta(idx)%sizebin2/=0) &
  write(iout,'(''sizebin2='',g15.3)') sta(idx)%sizebin2
!if (sta(idx)%refval2/=0) &
if (sta(idx)%sizebin2/=0 .and. sta(idx)%nbbin2/=0 .and. sta(idx)%coorditem2/=0) &
  write(iout,'(''refval2='',g15.3)') sta(idx)%refval2
if (sta(idx)%nbbin2/=0) &
  write(iout,'(''nbbin2='',i6)') sta(idx)%nbbin2
if (sta(idx)%coorditem2/=0) &
  write(iout,'(''coorditem2='',i6)') sta(idx)%coorditem2

if (sta(idx)%sizebin3/=0) &
  write(iout,'(''sizebin3='',g15.3)') sta(idx)%sizebin3
if (sta(idx)%sizebin3/=0 .and. sta(idx)%nbbin3/=0) &
  write(iout,'(''refval3='',g15.3)') sta(idx)%refval3
if (sta(idx)%nbbin3/=0) &
  write(iout,'(''nbbin3='',i6)') sta(idx)%nbbin3
if (sta(idx)%sizebin3/=0 .and. sta(idx)%nbbin3/=0) &
  write(iout,'(''coorditem3='',i6)') sta(idx)%coorditem3

if (sta(idx)%obsrange) then
  write(iout,'(''obsrange= '',2g15.6)') sta(idx)%lowerrange,sta(idx)%upperrange
endif

if (sta(idx)%verifyrs=='y') then
  write(iout,'(''verifyRS= '',a1)') sta(idx)%verifyrs
endif

if (lhuman) then
  if (sta(idx)%odswrite=='y') write(iout,*) 'odswrite=y (create ODS input file)'
  if (sta(idx)%odswrite=='n') write(iout,*) 'odswrite=n (do not create ODS input file)'
  if (sta(idx)%odswrite=='o') write(iout,*) 'odswrite=o (make obstatplot for ODS region, but do not create ODS input file)'
else
  write(iout,'(''odswrite= '',a1)') sta(idx)%odswrite
endif

if (sta(idx)%kind==8) then
  if ( sta(idx)%scatwrite=='y' ) then
     write(iout,'(''scatwrite= '',a1)') sta(idx)%scatwrite
     write(iout,'(''scatitems= '',18(I3.3,1X,I3.3,1X))') (sta(idx)%scatitemy(jk),sta(idx)%scatitemx(jk),jk=1,sta(idx)%nbscateritems)
     if ( sta(idx)%nbscatareas > 0 ) then
        write(iout,'(''scatareas= '',5A)') (sta(idx)%scatareas(jk),jk=1,sta(idx)%nbscatareas)
     endif
     write(iout, '(2A)')   'END STATDEF'
     do ik=1, sta(idx)%nbscateritems
       if (sta(idx)%scat_bin_x(1,1,ik) /= -99 ) then
        write(iout, '(A,2X,I3.3)')   'BEGIN SCATITEM ', sta(idx)%scatitemx(ik)
         do jk=1, sta(idx)%nbbin
           write(iout,'(I3,1X,3(F10.3))') jk,sta(idx)%scat_bin_x(jk,1:3,ik)
         enddo
        write(iout, '(A,2X,I3.3)')   'END SCATITEM ', sta(idx)%scatitemx(ik)
       endif
       if (sta(idx)%scat_bin_y(1,1,ik) /= -99 ) then
        write(iout, '(A,2X,I3.3)')   'BEGIN SCATITEM ', sta(idx)%scatitemy(ik)
         do jk=1, sta(idx)%nbbin
           write(iout,'(I3,1X,3(F10.3))') jk,sta(idx)%scat_bin_y(jk,1:3,ik)
         enddo
        write(iout, '(A,2X,I3.3)')   'END SCATITEM ', sta(idx)%scatitemy(ik)
       endif
     enddo
  endif
endif

if (lhuman.and.sta(idx)%ispeed) &
  write(iout,*) 'ispeed=true (data processed as vector norms)'
if (lhuman.and.sta(idx)%idirec) &
  write(iout,*) 'idirec=true (data processed as vector angle diffs)'
if (lhuman.and.sta(idx)%isvect) &
  write(iout,*) 'isvect=true (data processed as vector diffs)'

end
