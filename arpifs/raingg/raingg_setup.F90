subroutine raingg_setup

!**** Set up constants for rain gauge assimilation

!     P. Lopez   ECMWF    August 2012

!     RAINGG_SETUP is called from SUOBS

!     Modifications:

!**** Modules

!* kind     
use parkind1, only : jpim, jprb

!* others
use yomhook , only : lhook,   dr_hook
use yomraingg, only : rlimit_sd, rr_min, repslog, traj_raingg_rr, traj_raingg_rr2, &
                   & nacclx, kaccl, kacclt, naccp, naccst, naccend, nacctot, &
                   & kreptyp, raccpr3
use yomdyn  , only : tstep
use yomlun  , only : nulout
use yomdim  , only : nproma, ngpblks
use yomct0  , only : nstop

implicit none      

integer (kind=jpim) :: iacc, iaccl, iaccp, itconv, iwindow_4d

real (kind=jprb) :: zhook_handle

!===============================================================================

if (lhook) call dr_hook ('RAINGG_SETUP',0,zhook_handle)

!* Set default constants
rlimit_sd = 10000.0_JPRB  !  Grid point to obs maximum distance
rr_min    = 0.001_JPRB    !  Precipitation minimum threshold for screening
repslog   = 1.0_JPRB      !  Constant offset in precip logarithmic transform
 
write (nulout,*) ' RAINGG set-up'
write (nulout,*) ' Grid point-Obs. max. dist. [m]     :  ', rlimit_sd                   
write (nulout,*) ' Precipitation Threshold [mm/h]     :  ', rr_min                     
write (nulout,*) ' Offset in RR log transform         :  ', repslog                   
  
! Accumulation lengths to be considered (in hours).
kaccl = (/6, 12, 24/)
! Corresponding report types (to be used in SQL requests).
kreptyp = (/39003, 39004, 39005/)

! Definition of precipitation accumulation periods for each accumulation length.
nacctot=0
naccp(:)=0
! Length of 4D-Var window (in hours)
iwindow_4d = nstop * int(tstep) / 3600
do iaccl=1,nacclx
  if (kaccl(iaccl) <= iwindow_4d) then
    naccp(iaccl) = kaccl(iaccl) * (iwindow_4d / kaccl(iaccl) - 1) + 1
    nacctot = nacctot + naccp(iaccl)
  endif
enddo
write (nulout,*) 'Total number of accumulation periods:',nacctot
write (nulout,*) 'Number of accumulation periods for each accumulation length:'
do iaccl=1,nacclx
  write (nulout,'(''Accum. length='',i3,''h, NACCP='',i3)') kaccl(iaccl), naccp(iaccl)
enddo

! Determine first and last model time steps and length (in hours) 
! of each rain accumulation period.
itconv=int(3600._JPRB/tstep)
iacc=0
write (nulout,*) '      iacc    naccst   naccend    kacclt'
if (nacctot > 0) then
  allocate(naccst (nacctot))
  allocate(naccend(nacctot))
  allocate(kacclt (nacctot))
  do iaccl=1,nacclx
    do iaccp=1,naccp(iaccl)
      iacc = iacc + 1
      naccst (iacc) = (iaccp-1) * itconv
      naccend(iacc) = naccst(iacc) + kaccl(iaccl) * itconv - 1
      kacclt (iacc) = kaccl(iaccl)
      write (nulout,'(4(6x,i4)))') iacc, naccst(iacc), naccend(iacc), kacclt(iacc)
    enddo
  enddo
endif

! Allocate global array to transfer trajectory accumulated precipitation from TL to AD.
if (.not.allocated(traj_raingg_rr)) then
  allocate(traj_raingg_rr(nproma,ngpblks,nacctot))
  write (nulout,*) 'Allocated array TRAJ_RAINGG_RR ',size(traj_raingg_rr),shape(traj_raingg_rr)
  traj_raingg_rr (:,:,:) = 0.0_JPRB
endif

 ! Allocate global array to transfer trajectory accumulated precipitation from NL to TL & AD.
if (.not.allocated(traj_raingg_rr2)) then
  allocate(traj_raingg_rr2(nproma,ngpblks,nacclx,nstop))
  write (nulout,*) 'Allocated array TRAJ_RAINGG_RR2 ',size(traj_raingg_rr2),shape(traj_raingg_rr2)
  traj_raingg_rr2 (:,:,:,:) = 0.0_JPRB
endif

! Allocate global array for precipitation accumulations in NL 
! and their associated perturbations in TL & AD.
if (.not.allocated(raccpr3)) then
  allocate(raccpr3(nproma,nacctot,ngpblks))
  write (nulout,*) 'Allocated array RACCPR3 ',size(raccpr3),shape(raccpr3)
  raccpr3 (:,:,:) = 0.0_JPRB
endif

if (lhook) call dr_hook ('RAINGG_SETUP',1,zhook_handle)

end subroutine raingg_setup
