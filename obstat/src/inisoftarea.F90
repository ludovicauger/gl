subroutine inisoftarea

!     Check if any meta-area is specified. If yes, reallocate the sta structure,
!     expanding the areas into softdefs 
!     and resetting the corresponding statistics.

use globvar
use general
use obsdata
use statsoft
implicit none

logical lneedxpand  ! true if sta needs expansion
logical lfound      ! true if area name found
integer js,ix,ix1,ix2,jx

integer,allocatable :: iareax(:)   ! if >0, tells the index of expanded area

! First, see if there is any meta area, return otherwise.

! The meta area names are hard-coded.
! Count the required new sta dimension, too.
lneedxpand=.false.
insdefx=0
do js=1,insdef
  insdefx=insdefx+1
  if (sta(js)%areatag=='NH.Tr.SH') then
    lneedxpand=.true.
    if (laddglobal) then
      insdefx=insdefx+3   ! assuming 4 areas per meta-area (also global statistics)
    else
      insdefx=insdefx+2   ! assuming 3 areas per meta-area.
    endif
  endif
enddo
if (.not.lneedxpand) return
if (iverb>0) print*,'inisoftarea: expanding ',insdef,' areas to ',insdefx

! Expand sta into stax.
allocate(stax(insdefx))
allocate(iareax(insdefx))
ix=0
do js=1,insdef
  ix=ix+1
  stax(ix)=sta(js)  ! this copies everything, but not pointer arrays
  if (stax(ix)%areatag=='NH.Tr.SH') then
    ix1=ix
    if (laddglobal) then
      ix2=ix+3  ! loopbounds. Include space for global statistics
      ix=ix+3
    else
      ix2=ix+2  ! loopbounds
      ix=ix+2
    endif
    if (iverb>1) print*,'inisoftarea: expanding NH.Tr.SH at ',ix,' from ',js
  else
    ix1=ix
    ix2=ix    ! loopbounds
  endif

  ! make copie(s) of stax(ix), reallocate and copy all arrays
  loopstat1:do jx=ix1,ix2
    if (ix2>ix1) then
      iareax(jx)=jx-ix1+1    ! index of new area
    else
      iareax(jx)=0          ! no expansion for this one
    endif
    stax(jx)=sta(js)
    if (sta(js)%kind==7) cycle loopstat1
    ! Pointer security (in case some association has been copied from sta)
    nullify(stax(jx)%typ,stax(jx)%par,stax(jx)%itm,stax(jx)%stat,stax(jx)%pop)
    allocate(stax(jx)%typ(stax(jx)%nbtyp))
    allocate(stax(jx)%par(stax(jx)%nbpar))
    allocate(stax(jx)%itm(stax(jx)%nbitm))
    if (iverb>1) print*,'inisoftarea: allocating softstat storage stax'
    call allocsoft(jx,'stax')
    stax(jx)%typ(:)=sta(js)%typ(:)
    stax(jx)%par(:)=sta(js)%par(:)
    stax(jx)%itm(:)=sta(js)%itm(:)
    stax(jx)%stat(:,:,:,:,:)=sta(js)%stat(:,:,:,:,:)
    stax(jx)%pop(:,:,:,:)=sta(js)%pop(:,:,:,:)
    if (iverb>3) print*,'inisoftarea: transferred stat arrays to index ',jx
  enddo loopstat1
enddo
if (ix/=insdefx) call abor1('inisoftarea error: loop index mismatch.')

! deallocate sta, releasing all space allocated with it.
loopstat2:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat2
  deallocate(sta(js)%typ,sta(js)%par,sta(js)%itm,sta(js)%stat,sta(js)%pop)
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
  ! Security
  nullify(sta(jx)%typ,sta(jx)%par,sta(jx)%itm,sta(jx)%stat,sta(jx)%pop)
  allocate(sta(jx)%typ(sta(jx)%nbtyp))
  allocate(sta(jx)%par(sta(jx)%nbpar))
  allocate(sta(jx)%itm(sta(jx)%nbitm))
  if (iverb>1) print*,'inisoftarea: allocating softstat storage sta'
  call allocsoft(jx,'sta')
  sta(jx)%typ(:)=stax(jx)%typ(:)
  sta(jx)%par(:)=stax(jx)%par(:)
  sta(jx)%itm(:)=stax(jx)%itm(:)
  sta(jx)%stat(:,:,:,:,:)=stax(jx)%stat(:,:,:,:,:)
  sta(jx)%pop(:,:,:,:)=stax(jx)%pop(:,:,:,:)
  if (iverb>3) print*,'inisoftarea: transferred stat arrays back to index ',jx
enddo loopstat3

! correct area limits & names, and reset stats
loopstat4:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat4
  if (iareax(js)==1) then
    call matcharea('N.Hemis', &
        sta(js)%north,sta(js)%south,sta(js)%east,sta(js)%west,lfound)
    sta(js)%areatag='N.Hemis'
    if (.not.lfound) call abor1('inisoftarea error: unknown area name 1.')
  elseif (iareax(js)==2) then
    call matcharea('Tropics', &
        sta(js)%north,sta(js)%south,sta(js)%east,sta(js)%west,lfound)
    sta(js)%areatag='Tropics'
    if (.not.lfound) call abor1('inisoftarea error: unknown area name 2.')
  elseif (iareax(js)==3) then
    call matcharea('S.Hemis', &
         sta(js)%north,sta(js)%south,sta(js)%east,sta(js)%west,lfound)
    sta(js)%areatag='S.Hemis'
    if (.not.lfound) call abor1('inisoftarea error: unknown area name 3.')
  elseif (iareax(js)==4) then
    call matcharea('GLOBE', &
         sta(js)%north,sta(js)%south,sta(js)%east,sta(js)%west,lfound)
    sta(js)%areatag='GLOBE'
    if (.not.lfound) call abor1('inisoftarea error: unknown area name 4.')
  endif
enddo loopstat4

! Release space allocated for stax
loopstat5:do js=1,insdef
  if (sta(js)%kind==7) cycle loopstat5
   sta(js)%satellite=sta(js)%instrum(1)
  deallocate(stax(js)%typ,stax(js)%par,stax(js)%itm,stax(js)%stat,stax(js)%pop)
enddo loopstat5
deallocate(stax)

return
end
    
    
  
  

