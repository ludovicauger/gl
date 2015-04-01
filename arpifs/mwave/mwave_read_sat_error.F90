subroutine mwave_read_sat_error(yd_mwaveid, kfile_id)

! This IFS subroutine will read in the observation errors 
! for the all-sky assimilation of mwave imagers, for a 
! specific sensor.

! Original Code: 13/10/2006  Chris O'Dell

! Modifications:

! 24-Aug-2007   Alan Geer   Read a channel/sat dependent departure threshold
! 15-Apr-2008   Alan Geer   Modified to use in the 4D-Var code 
! 23-Sep-2008   Alan Geer   Read channel for adjoint sensitivity test
! 10-Jun-2009   Alan Geer   Read parameters for FG error estimation for BGQC
! 22-sep-2010   Alan Geer   Generic "cloud proxy" variable; channel type indicator
! 01-dec-2014   John Hague  Only ask zero reads mwave data

!**** Modules
use parkind1  , only: jpim, jprb
use yomhook   , only: lhook,   dr_hook
use yommwave  , only: mwave_ids
use yomlun    , only: nulerr

USE yommp0  , ONLY : MYPROC
USE MPL_BROADCAST_MOD, ONLY : MPL_BROADCAST

implicit none

! In/Out Variables
type (mwave_ids), intent(inout)           :: yd_mwaveid ! struct containing sat id's for a single sensor
Integer(Kind=jpim), Optional, Intent (in) :: kfile_id   ! file logical unit number

! local variables
Character (len=256):: clerrname  ! file name 
integer(kind=jpim) :: ioerr, ifileid, ichannel_number, instrument(3), ichan
real(kind=jprb)    :: zhook_handle

if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR',0,zhook_handle)

ifileid = 10
if (present(kfile_id)) ifileid = kfile_id

!* Construct file name.
instrument(1) = yd_mwaveid % satseries
instrument(2) = yd_mwaveid % satid 
instrument(3) = yd_mwaveid % sensid
call mwave_get_file_name( ioerr, instrument, clerrname )
If ( ioerr /= 0 ) Then
  write (nulerr,*) ' Error in constructing Satellite Error File Name!'
  call abor1 ('MWAVE_READ_SAT_ERROR: Error making filename')
  IF (LHOOK) CALL DR_HOOK('MWAVE_READ_SAT_ERROR',1,ZHOOK_HANDLE)
  Return
Endif

!* Open file
if(myproc.eq.1) then
  ioerr = 0
  ! if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR:open',0,zhook_handle.open)
  open (ifileid, file = trim(clerrname), status = 'old', iostat = ioerr)
  ! if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR:open',1,zhook_handle.open)
  if (ioerr /= 0) then
    write (nulerr,*) ' No observation error file ' // trim(clerrname) // ' found!'
    call abor1 ('MWAVE_READ_SAT_ERROR: mwave observation error file missing')
    if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR',1,zhook_handle)
    return
  endif
endif

!* if sensor allow obs over land 
if (yd_mwaveid % obs_over_land) then

  if(myproc.eq.1) then
    read (ifileid,*) ! read header line
    read (ifileid,*) ! read header line
    ! write(0,*) "JJJ ",myproc,"MWAVE_READ_SAT_ERROR: obs_over_land,yd_nchannels=",yd_mwaveid%obs_over_land,yd_mwaveid%nchannels 
    do ichan = 1, yd_mwaveid % nchannels
      read (ifileid,*) ichannel_number, &
         & yd_mwaveid % rtot_err_clr (ichan), &
         & yd_mwaveid % rtot_err_cld (ichan), &
         & yd_mwaveid % rtot_err_si_clr (ichan), &   
         & yd_mwaveid % rtot_err_si_cld (ichan), &   
         & yd_mwaveid % rfg_err_clr (ichan),  &   ! FG error used in BGQC
         & yd_mwaveid % rcprox_clr (ichan),   &   ! FG error used in BGQC
         & yd_mwaveid % rcprox_cld (ichan),   &   ! FG error used in BGQC
         & yd_mwaveid % si_clr (ichan),       &   
         & yd_mwaveid % si_cld (ichan),       &   
         & yd_mwaveid % beta_sea (ichan),     &
         & yd_mwaveid % beta_land (ichan),     &
         & yd_mwaveid % chantype   (ichan)
    enddo
  endif
  call mpl_broadcast(ichannel_number,KTAG=1,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_clr   (1:yd_mwaveid%nchannels),KTAG=3,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_cld   (1:yd_mwaveid%nchannels),KTAG=4,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_si_clr(1:yd_mwaveid%nchannels),KTAG=5,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_si_cld(1:yd_mwaveid%nchannels),KTAG=6,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rfg_err_clr    (1:yd_mwaveid%nchannels),KTAG=7,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rcprox_clr     (1:yd_mwaveid%nchannels),KTAG=8,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rcprox_cld     (1:yd_mwaveid%nchannels),KTAG=9,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%si_clr         (1:yd_mwaveid%nchannels),KTAG=10,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%si_cld         (1:yd_mwaveid%nchannels),KTAG=11,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%beta_sea       (1:yd_mwaveid%nchannels),KTAG=12,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%beta_land      (1:yd_mwaveid%nchannels),KTAG=13,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%chantype       (1:yd_mwaveid%nchannels),KTAG=14,CDSTRING='mwave_read_sat_error')
else
  if(myproc.eq.1) then
    !* Read error and FG departure thresholds
    read (ifileid,*) ! read header line
    read (ifileid,*) ! read header line
    ! write(0,*) "JJJ ",myproc,"MWAVE_READ_SAT_ERROR: obs_over_land,nchannels=",yd_mwaveid%obs_over_land,yd_mwaveid%nchannels 
    do ichan = 1, yd_mwaveid % nchannels
      read (ifileid,*) ichannel_number, &
         & yd_mwaveid % rtot_err_clr (ichan), &
         & yd_mwaveid % rtot_err_cld (ichan), &
         & yd_mwaveid % rfg_err_clr (ichan),  &   ! FG error used in BGQC
         & yd_mwaveid % rcprox_clr (ichan),   &   ! FG error used in BGQC
         & yd_mwaveid % rcprox_cld (ichan),   &   ! FG error used in BGQC
         & yd_mwaveid % beta_sea (ichan),     &
         & yd_mwaveid % beta_land (ichan),     &
         & yd_mwaveid % chantype   (ichan)
    enddo
  endif
  call mpl_broadcast(ichannel_number,KTAG=1,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_clr   (1:yd_mwaveid%nchannels),KTAG=3,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rtot_err_cld   (1:yd_mwaveid%nchannels),KTAG=4,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rfg_err_clr    (1:yd_mwaveid%nchannels),KTAG=7,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rcprox_clr     (1:yd_mwaveid%nchannels),KTAG=8,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%rcprox_cld     (1:yd_mwaveid%nchannels),KTAG=9,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%beta_sea       (1:yd_mwaveid%nchannels),KTAG=12,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%beta_land      (1:yd_mwaveid%nchannels),KTAG=13,CDSTRING='mwave_read_sat_error')
  call mpl_broadcast(yd_mwaveid%chantype       (1:yd_mwaveid%nchannels),KTAG=14,CDSTRING='mwave_read_sat_error')

endif

if(myproc.eq.1) close (ifileid)

if (lhook) call dr_hook ('MWAVE_READ_SAT_ERROR',1,zhook_handle)

end subroutine mwave_read_sat_error
