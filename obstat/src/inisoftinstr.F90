subroutine inisoftinstr

!     Check for statkind=8 if multiple instruments are specified and no wildcard. If yes, reallocate the sta structure,
!     expanding the instruments into softdefs 
!     and resetting the corresponding statistics.
!
!     Initial : 201001 Mohamed DAHOUI

use globvar
use general
use obsdata
use statsoft
use bufrcodes
implicit none

logical lneedxpand  ! true if sta needs expansion
logical lfound      ! true if area name found
integer js,ix,ix1,ix2,jx
integer iins, jk

integer,allocatable :: iinstr(:)   ! if >0, tells the index of expanded instr
integer,allocatable :: ireports(:) ! if >0, tells the index of expanded instr

! First, see if there is any multiple instruments, return otherwise.

lneedxpand=.false.
insdefx=0
do js=1,insdef
  insdefx=insdefx+1
  if (sta(js)%nbins .gt. 1 .and. .not.sta(js)%iswild) then
    lneedxpand=.true.
    insdefx=insdefx+sta(js)%nbins-1
  endif
enddo
if (.not.lneedxpand) return
if (iverb>0) print*,'inisoftinstr: expanding ',insdef,' instrum to ',insdefx


! Expand sta into stax.
allocate(stax(insdefx))
allocate(iinstr(insdefx))
if (allocated(iireporttype)) allocate(ireports(insdefx))
ix=0
do js=1,insdef
  ix=ix+1
  stax(ix)=sta(js)  ! this copies everything, but not pointer arrays
  if (sta(js)%nbins .gt. 1 .and. .not.sta(js)%iswild) then
    ix1=ix
    ix2=ix+sta(js)%nbins-1  ! loopbounds
    ix=ix+sta(js)%nbins-1
    if (iverb>1) print*,'inisoftinstr: expanding instruments at ',ix,' from ',js
  else
    ix1=ix
    ix2=ix    ! loopbounds
  endif

  ! make copie(s) of stax(ix), reallocate and copy all arrays
  loopstat1:do jx=ix1,ix2
    if (ix2>ix1) then
      iinstr(jx)=sta(js)%instrum(jx-ix1+1)    ! index of new instrument
      if (allocated(iireporttype)) ireports(jx)=sta(js)%reportype(jx-ix1+1)
    else
      iinstr(jx)=sta(js)%instrum(1)    ! no expansion for this one
      if (allocated(iireporttype)) ireports(jx)=sta(js)%reportype(1)
    endif
    stax(jx)=sta(js)
    if ( sta(js)%kind == 7 ) cycle loopstat1
    if (.not.sta(js)%iswild) stax(jx)%nbins=1
    ! Pointer security (in case some association has been copied from sta)
    nullify(stax(jx)%typ,stax(jx)%par,stax(jx)%itm,stax(jx)%stat,stax(jx)%pop)
    allocate(stax(jx)%typ(stax(jx)%nbtyp))
    allocate(stax(jx)%par(stax(jx)%nbpar))
    allocate(stax(jx)%itm(stax(jx)%nbitm))
    allocate(stax(jx)%bufrtyp(stax(jx)%nbbufrtyp))
    allocate(stax(jx)%bufrpar(stax(jx)%nbpar))
    allocate(stax(jx)%flagsel(stax(jx)%nbflag))
    allocate(stax(jx)%channels(stax(jx)%nbchannels))
    allocate(stax(jx)%channel(stax(jx)%nbbin)) 
    allocate(stax(jx)%instrum(stax(jx)%nbins))
    if (allocated(iireporttype)) allocate(stax(jx)%reportype(stax(jx)%nbins))
    if (stax(jx)%kind==8) then
      allocate(stax(jx)%surfs(stax(jx)%nbsurf))
      allocate(stax(jx)%times(stax(jx)%nbr_tslot))
      if (stax(jx)%scatwrite=='y') then
          allocate(stax(jx)%scatitemx(stax(jx)%nbscateritems))
          allocate(stax(jx)%scatitemy(stax(jx)%nbscateritems))
          allocate(stax(jx)%scatareas(stax(jx)%nbscatareas))
          allocate(stax(jx)%scat_bin_x(stax(jx)%nbbin,3,stax(jx)%nbscateritems))
          allocate(stax(jx)%scat_bin_y(stax(jx)%nbbin,3,stax(jx)%nbscateritems))
      endif
      if (stax(jx)%llpress) then
        allocate(stax(jx)%pres_t(stax(jx)%nbbin))
        allocate(stax(jx)%pres_b(stax(jx)%nbbin))
      endif
    endif
    if (iverb>1) print*,'inisoftinstr: allocating softstat storage stax'
    call allocsoft(jx,'stax')
    stax(jx)%typ(:)=sta(js)%typ(:)
    stax(jx)%par(:)=sta(js)%par(:)
    stax(jx)%itm(:)=sta(js)%itm(:)
    stax(jx)%bufrtyp(1:sta(js)%nbbufrtyp)=sta(js)%bufrtyp(1:sta(js)%nbbufrtyp)
    stax(jx)%bufrpar(1:sta(js)%nbpar)=sta(js)%bufrpar(1:sta(js)%nbpar)
    stax(jx)%flagsel(:)=sta(js)%flagsel(:)
    stax(jx)%channel(1:stax(jx)%nbbin)=sta(js)%channel(1:stax(jx)%nbbin)
    stax(jx)%channels(:)=sta(js)%channels(:)
    if (stax(jx)%kind == 8) then
      stax(jx)%surfs(:)=sta(js)%surfs(:)
      stax(jx)%times(:)=sta(js)%times(:)
      if (stax(jx)%llpress) then
         stax(jx)%pres_t(:)=sta(js)%pres_t(:)
         stax(jx)%pres_b(:)=sta(js)%pres_b(:)
      endif
      if (stax(jx)%scatwrite=='y') then
         stax(jx)%scatitemx(:)=sta(js)%scatitemx(:)
         stax(jx)%scatitemy(:)=sta(js)%scatitemy(:)
         stax(jx)%scatareas(:)=sta(js)%scatareas(:)
         stax(jx)%scat_bin_x(:,:,:)=sta(js)%scat_bin_x(:,:,:)
         stax(jx)%scat_bin_y(:,:,:)=sta(js)%scat_bin_y(:,:,:)
      endif
    else
      stax(jx)%stat(:,:,:,:,:)=sta(js)%stat(:,:,:,:,:)
      stax(jx)%pop(:,:,:,:)=sta(js)%pop(:,:,:,:)
    endif
    if (.not.sta(js)%iswild) then
       stax(jx)%instrum(1)=iinstr(jx)
       if (allocated(iireporttype)) stax(jx)%reportype(1)=ireports(jx)
    else
       stax(jx)%instrum(1:stax(jx)%nbins)=sta(js)%instrum(1:stax(js)%nbins)
       if (allocated(iireporttype)) stax(jx)%reportype(1:stax(jx)%nbins)=sta(js)%reportype(1:stax(js)%nbins)
    endif
    stax(jx)%expendedfrom=js
    if (jx>ix1 .and. stax(jx)%instrum(1)/=-1) stax(jx)%lexpended=.true.
    if (iverb>3) print*,'inisoftinstr: transferred stat arrays to index ',jx
  enddo loopstat1
enddo 
if (ix/=insdefx) call abor1('inisoftinstr error: loop index mismatch.')

! deallocate sta, releasing all space allocated with it.
loopstat2:do js=1,insdef
  if (sta(js)%kind == 7) cycle loopstat2 
  if (associated (sta(js)%typ)) nullify(sta(js)%typ)
  if (associated (sta(js)%par)) nullify(sta(js)%par)
  if (associated (sta(js)%itm)) nullify(sta(js)%itm)
  if (associated (sta(js)%stat)) nullify(sta(js)%stat)
  if (associated (sta(js)%pop)) nullify(sta(js)%pop)
  if (associated (sta(js)%instrum)) nullify(sta(js)%instrum)
  if (associated (sta(js)%reportype)) nullify(sta(js)%reportype)
  if (associated (sta(js)%bufrtyp)) nullify(sta(js)%bufrtyp)
  if (associated (sta(js)%bufrpar)) nullify(sta(js)%bufrpar)
  if (associated (sta(js)%flagsel)) nullify(sta(js)%flagsel)
  if (associated (sta(js)%pres_t)) nullify(sta(js)%pres_t)
  if (associated (sta(js)%pres_b)) nullify(sta(js)%pres_b)
  if (associated (sta(js)%scatitemx)) nullify(sta(js)%scatitemx)
  if (associated (sta(js)%scatitemy)) nullify(sta(js)%scatitemy)
  if (associated (sta(js)%scatareas)) nullify(sta(js)%scatareas)
  if (associated (sta(js)%surfs)) nullify(sta(js)%surfs)
  if (associated (sta(js)%channel)) nullify(sta(js)%channel)
  if (associated (sta(js)%channels)) nullify(sta(js)%channels)
  if (associated (sta(js)%times)) nullify(sta(js)%times)
enddo loopstat2
deallocate(sta)

! reallocate sta and copy stax into it
insdef=insdefx
if (lalldata) then
  allocate(sta(maxstats))
else
  allocate(sta(insdef))
endif
loopstat3:do jx=1,insdef
  sta(jx)=stax(jx)  ! this copies everything, but not pointer arrays (f90 bug?)
  if (sta(jx)%kind == 7) cycle loopstat3
  if (.not.sta(jx)%iswild) sta(jx)%nbins=1
  ! Security
  nullify(sta(jx)%typ,sta(jx)%par,sta(jx)%itm,sta(jx)%stat,sta(jx)%pop)
  allocate(sta(jx)%typ(sta(jx)%nbtyp))
  allocate(sta(jx)%par(sta(jx)%nbpar))
  allocate(sta(jx)%itm(sta(jx)%nbitm))
  allocate(sta(jx)%bufrtyp(sta(jx)%nbbufrtyp))
  allocate(sta(jx)%bufrpar(sta(jx)%nbpar))
  allocate(sta(jx)%flagsel(sta(jx)%nbflag))
  allocate(sta(jx)%channels(sta(jx)%nbchannels))
  allocate(sta(jx)%channel(sta(jx)%nbbin))
  allocate(sta(jx)%instrum(sta(jx)%nbins))
  if (allocated(iireporttype)) allocate(sta(jx)%reportype(sta(jx)%nbins))
  if (stax(jx)%kind==8) then
    allocate(sta(jx)%surfs(sta(jx)%nbsurf))
    allocate(sta(jx)%times(sta(jx)%nbr_tslot))
    if (sta(jx)%llpress) then
      allocate(sta(jx)%pres_t(sta(jx)%nbbin))
      allocate(sta(jx)%pres_b(sta(jx)%nbbin))
    endif
    if (stax(jx)%scatwrite=='y') then
      allocate(sta(jx)%scatitemx(sta(jx)%nbscateritems))
      allocate(sta(jx)%scatitemy(sta(jx)%nbscateritems))
      allocate(sta(jx)%scatareas(sta(jx)%nbscatareas))
    endif
  endif
  if (iverb>1) print*,'inisoftinstr: allocating softstat storage sta'
  call allocsoft(jx,'sta')
  sta(jx)%typ(:)=stax(jx)%typ(:)
  sta(jx)%par(:)=stax(jx)%par(:)
  sta(jx)%itm(:)=stax(jx)%itm(:)
  sta(jx)%bufrtyp(:)=stax(jx)%bufrtyp(:)
  sta(jx)%bufrpar(:)=stax(jx)%bufrpar(:)
  sta(jx)%flagsel(:)=stax(jx)%flagsel(:)
  sta(jx)%channel(:)=stax(jx)%channel(:)
  sta(jx)%channels(:)=stax(jx)%channels(:)
  sta(jx)%instrum(1:sta(jx)%nbins)=stax(jx)%instrum(1:stax(jx)%nbins)
  if (allocated(iireporttype)) sta(jx)%reportype(1:sta(jx)%nbins)=stax(jx)%reportype(1:stax(jx)%nbins)
  if (sta(jx)%kind == 8) then
    sta(jx)%surfs(:)=stax(jx)%surfs(:)
    sta(jx)%times(:)=stax(jx)%times(:)
    if (stax(jx)%llpress) then
       sta(jx)%pres_t(:)=stax(jx)%pres_t(:)
       sta(jx)%pres_b(:)=stax(jx)%pres_b(:)
    endif
    if (sta(jx)%scatwrite=='y') then
       sta(jx)%scatitemx(:)=stax(jx)%scatitemx(:)
       sta(jx)%scatitemy(:)=stax(jx)%scatitemy(:)
       sta(jx)%scatareas(:)=stax(jx)%scatareas(:)
    endif
  else
    sta(jx)%stat(:,:,:,:,:)=stax(jx)%stat(:,:,:,:,:)
    sta(jx)%pop(:,:,:,:)=stax(jx)%pop(:,:,:,:)
  endif
  if (iverb>3) print*,'inisoftinstr: transferred stat arrays back to index ',jx
enddo loopstat3


! Release space allocated for stax
loopstat4:do js=1,insdef
  if (sta(js)%kind == 7) cycle loopstat4
  if ( sta(js)%instrum(1) /= -1 ) then
   sta(js)%satellite=sta(js)%instrum(1)
   sta(js)%sensor=sta(js)%instrum(1)
   call defsensor(js,sta(js)%satellite,sta(js)%sensor,sta(js)%typ(1))
  elseif ( sta(js)%reportype(1) /= -1) then
   loopreport:do jk=1, size(iireporttype)
    iins=int(sta(js)%reportype(1)/10000)
    if (iins == iireporttype(jk) ) then
      sta(js)%satellite=reporttype_satid(jk)
      sta(js)%sensor=reporttype_sensor(jk)
      exit loopreport
    endif
   enddo loopreport
  endif
  sta(js)%iswild=.false.
  if (sta(js)%nbins .gt. 1) sta(js)%iswild=.true.
  if (sta(js)%iswild .and. sta(js)%nbins .gt. 1) sta(js)%satellite=999
  if (associated (stax(js)%typ)) nullify(stax(js)%typ)
  if (associated (stax(js)%par)) nullify(stax(js)%par)
  if (associated (stax(js)%itm)) nullify(stax(js)%itm)
  if (associated (stax(js)%stat)) nullify(stax(js)%stat)
  if (associated (stax(js)%pop)) nullify(stax(js)%pop)
enddo loopstat4
deallocate(stax)

return
end
