subroutine inisoftstream

!     Check for statkind=8 if multiple datastreams are specified. If yes, reallocate the sta structure,
!     expanding the datastreams into softdefs 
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

integer,allocatable :: iststrm(:)   ! if >0, tells the index of expanded datastreams

! First, see if there is any multiple datastreams, return otherwise.

lneedxpand=.false.
insdefx=0
do js=1,insdef
  insdefx=insdefx+1
  if (sta(js)%nbstreams .gt. 1 .and. sta(js)%kind==8) then
    lneedxpand=.true.
    insdefx=insdefx+sta(js)%nbstreams-1
  endif
enddo
if (.not.lneedxpand) return
if (iverb>0) print*,'inisoftarea: expanding ',insdef,' areas to ',insdefx


! Expand sta into stax.
allocate(stax(insdefx))
allocate(iststrm(insdefx))
ix=0
do js=1,insdef
  ix=ix+1
  stax(ix)=sta(js)  ! this copies everything, but not pointer arrays
  if (sta(js)%nbstreams .gt. 1 .and. sta(js)%kind == 8) then
    ix1=ix
    ix2=ix+sta(js)%nbstreams-1  ! loopbounds
    ix=ix+sta(js)%nbstreams-1
    if (iverb>1) print*,'inisoftstream: expanding datastreams at ',ix,' from ',js
  else
    ix1=ix
    ix2=ix    ! loopbounds
  endif

  ! make copie(s) of stax(ix), reallocate and copy all arrays
  loopstat1:do jx=ix1,ix2
    if (ix2>ix1) then
      iststrm(jx)=sta(js)%streams(jx-ix1+1)    ! index of new datastreams
    elseif (sta(js)%nbstreams .gt. 0) then
      iststrm(jx)=sta(js)%streams(1) ! no expansion for this one
    elseif (sta(js)%nbstreams == 0) then
      iststrm(jx)=-1
    endif
    stax(jx)=sta(js)
    if (stax(jx)%kind==7) cycle loopstat1
    if (stax(jx)%kind==8) stax(jx)%nbstreams=1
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
    allocate(stax(jx)%streams(stax(jx)%nbstreams))
    if (stax(jx)%kind==8) then
      allocate(stax(jx)%surfs(stax(jx)%nbsurf))
      allocate(stax(jx)%times(stax(jx)%nbr_tslot))
      if (stax(jx)%llpress) then
        allocate(stax(jx)%pres_t(stax(jx)%nbbin))
        allocate(stax(jx)%pres_b(stax(jx)%nbbin))
      endif
      if (stax(jx)%scatwrite=='y') then
        allocate(stax(jx)%scatitemx(stax(jx)%nbscateritems))
        allocate(stax(jx)%scatitemy(stax(jx)%nbscateritems))
        allocate(stax(jx)%scatareas(stax(jx)%nbscatareas))
        allocate(stax(jx)%scat_bin_x(stax(jx)%nbbin,3,stax(jx)%nbscateritems))
        allocate(stax(jx)%scat_bin_y(stax(jx)%nbbin,3,stax(jx)%nbscateritems))
      endif
    endif
    if (iverb>1) print*,'inisoftstream: allocating softstat storage stax'
    call allocsoft(jx,'stax')
    stax(jx)%typ(:)=sta(js)%typ(:)
    stax(jx)%par(:)=sta(js)%par(:)
    stax(jx)%itm(:)=sta(js)%itm(:)
    stax(jx)%bufrtyp(:)=sta(js)%bufrtyp(:)
    stax(jx)%bufrpar(:)=sta(js)%bufrpar(:)
    stax(jx)%flagsel(:)=sta(js)%flagsel(:)
    stax(jx)%channel(1:stax(jx)%nbbin)=sta(js)%channel(1:stax(jx)%nbbin)
    stax(jx)%channels(:)=sta(js)%channels(:)
    stax(jx)%instrum(:)=sta(js)%instrum(:)
    if (sta(js)%kind==8) then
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
    if (sta(js)%kind==8) then
       if ( sta(js)%nbstreams .gt. 0) stax(jx)%streams(1)=iststrm(jx)
    else
       stax(jx)%streams(1:stax(jx)%nbstreams)=sta(js)%streams(1:stax(js)%nbstreams)
    endif
    if (iverb>3) print*,'inisoftstream: transferred stat arrays to index ',jx
  enddo loopstat1
enddo
if (ix/=insdefx) call abor1('inisoftstream error: loop index mismatch.')

! deallocate sta, releasing all space allocated with it.
loopstat2:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat2
  deallocate(sta(js)%typ,sta(js)%par,sta(js)%itm)
  if (associated (sta(js)%instrum)) nullify(sta(js)%instrum)
  if (associated (sta(js)%bufrtyp)) nullify(sta(js)%bufrtyp)
  if (associated (sta(js)%bufrpar)) nullify(sta(js)%bufrpar)
  if (associated (sta(js)%flagsel)) nullify(sta(js)%flagsel)
  if (associated (sta(js)%stat)) nullify(sta(js)%stat)
  if (associated (sta(js)%pop)) nullify(sta(js)%pop)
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
  if (stax(jx)%kind==8) then
     sta(jx)%nbstreams=1
     if (iststrm(jx) == -1) sta(jx)%nbstreams=0
  endif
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
  allocate(sta(jx)%streams(sta(jx)%nbstreams))
  allocate(sta(jx)%instrum(sta(jx)%nbins))
  if (sta(jx)%kind==8) then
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
  if (iverb>1) print*,'inisoftstream: allocating softstat storage sta'
  call allocsoft(jx,'sta')
  sta(jx)%typ(:)=stax(jx)%typ(:)
  sta(jx)%par(:)=stax(jx)%par(:)
  sta(jx)%itm(:)=stax(jx)%itm(:)
  sta(jx)%bufrtyp(:)=stax(jx)%bufrtyp(:)
  sta(jx)%bufrpar(:)=stax(jx)%bufrpar(:)
  sta(jx)%flagsel(:)=stax(jx)%flagsel(:)
  sta(jx)%channel(:)=stax(jx)%channel(:)
  sta(jx)%channels(:)=stax(jx)%channels(:)
  sta(jx)%instrum(:)=stax(jx)%instrum(:)
  if (stax(jx)%kind == 8) then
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
  if (sta(jx)%nbstreams .gt. 0) sta(jx)%streams(1:sta(jx)%nbstreams)=stax(jx)%streams(1:stax(jx)%nbstreams)
  if (iverb>3) print*,'inisoftstream: transferred stat arrays back to index ',jx
enddo loopstat3

! Release space allocated for stax
loopstat4:do js=1,insdef
  if (stax(js)%kind == 7) cycle loopstat4
  if (associated (stax(js)%typ)) nullify(stax(js)%typ)
  if (associated (stax(js)%par)) nullify(stax(js)%par)
  if (associated (stax(js)%itm)) nullify(stax(js)%itm)
  if (associated (stax(js)%stat)) nullify(stax(js)%stat)
  if (associated (stax(js)%pop)) nullify(stax(js)%pop)
enddo loopstat4
deallocate(stax)

return
end
    
    
  
  

