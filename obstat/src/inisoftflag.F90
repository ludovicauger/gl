subroutine inisoftflag

!     Check for statkind!=8 if multiple flags are specified. If yes, reallocate the sta structure,
!     expanding the flags into softdefs 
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

integer, allocatable :: iflags(:)   ! if >0, tells the index of expanded flags

! First, see if there is any multiple flags, return otherwise.

lneedxpand=.false.
insdefx=0
do js=1,insdef
  insdefx=insdefx+1
  if (sta(js)%nbflag .gt. 1 .and. sta(js)%kind .ne. 8) then
    lneedxpand=.true.
    insdefx=insdefx+sta(js)%nbflag-1
  endif
enddo
if (.not.lneedxpand) return
if (iverb>0) print*,'inisoftflag: expanding ',insdef,' flags to ',insdefx


! Expand sta into stax.
allocate(stax(insdefx))
allocate(iflags(insdefx))
ix=0
do js=1,insdef
  ix=ix+1
  stax(ix)=sta(js)  ! this copies everything, but not pointer arrays
  if (sta(js)%nbflag .gt. 1 .and. sta(js)%kind .ne. 8) then
    ix1=ix
    ix2=ix+sta(js)%nbflag-1  ! loopbounds
    ix=ix+sta(js)%nbflag-1
    if (iverb>1) print*,'inisoftflag: expanding flags at ',ix,' from ',js
  else
    ix1=ix
    ix2=ix    ! loopbounds
  endif

  ! make copie(s) of stax(ix), reallocate and copy all arrays
  loopstat1:do jx=ix1,ix2
    if (ix2>ix1) then
      iflags(jx)=sta(js)%flagsel(jx-ix1+1)    ! index of new flag
    else
      iflags(jx)=sta(js)%flagsel(1)    ! no expansion for this one
    endif
    stax(jx)=sta(js)
    if (sta(js)%kind == 7) cycle loopstat1
    stax(jx)%nbflag=sta(js)%nbflag
    if (sta(js)%kind .ne. 8) stax(jx)%nbflag=1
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
    if (iverb>1) print*,'inisoftflag: allocating softstat storage stax'
    call allocsoft(jx,'stax')
    stax(jx)%typ(:)=sta(js)%typ(:)
    stax(jx)%par(:)=sta(js)%par(:)
    stax(jx)%itm(:)=sta(js)%itm(:)
    stax(jx)%bufrtyp(:)=sta(js)%bufrtyp(:)
    stax(jx)%bufrpar(1:stax(jx)%nbpar)=sta(js)%bufrpar(1:stax(jx)%nbpar)
    stax(jx)%channel(1:stax(jx)%nbbin)=sta(js)%channel(1:stax(jx)%nbbin)
    stax(jx)%channels(:)=sta(js)%channels(:)
    stax(jx)%instrum(:)=sta(js)%instrum(:)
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
    if (sta(js)%kind .ne. 8) then
       stax(jx)%flagsel(1)=iflags(jx)
    else
       stax(jx)%flagsel(1:sta(js)%nbflag)=sta(js)%flagsel(1:sta(js)%nbflag)
    endif
    if (iverb>3) print*,'inisoftflag: transferred stat arrays to index ',jx
  enddo loopstat1
enddo
if (ix/=insdefx) call abor1('inisoftflag error: loop index mismatch.')

! deallocate sta, releasing all space allocated with it.
loopstat2:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat2
  if (associated (sta(js)%typ)) nullify(sta(js)%typ)
  if (associated (sta(js)%par)) nullify(sta(js)%par)
  if (associated (sta(js)%itm)) nullify(sta(js)%itm)
  if (associated (sta(js)%stat)) nullify(sta(js)%stat)
  if (associated (sta(js)%pop)) nullify(sta(js)%pop)
  if (associated (sta(js)%instrum)) nullify(sta(js)%instrum)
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
  if (sta(jx)%kind==7) cycle loopstat3
  if (sta(jx)%kind .ne. 8) sta(jx)%nbflag=1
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
  if (iverb>1) print*,'inisoftflag: allocating softstat storage sta'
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
  if (iverb>3) print*,'inisoftflag: transferred stat arrays back to index ',jx
enddo loopstat3

! Release space allocated for stax
loopstat4:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat4
  if (sta(js)%instrum(1) /= -1 ) then
    sta(js)%satellite=sta(js)%instrum(1)
    sta(js)%sensor=sta(js)%instrum(1)
    call defsensor(js,sta(js)%satellite,sta(js)%sensor,sta(js)%typ(1))
  endif
  if (sta(js)%iswild .and. sta(js)%nbins .gt. 1) sta(js)%satellite=999
  if (associated (stax(js)%typ)) nullify(stax(js)%typ)
  if (associated (stax(js)%itm)) nullify(stax(js)%itm)
  if (associated (stax(js)%stat)) nullify(stax(js)%stat)
  if (associated (stax(js)%pop)) nullify(stax(js)%pop)
  if (associated (stax(js)%par)) nullify(stax(js)%par)
enddo loopstat4
deallocate(stax)

return
end
