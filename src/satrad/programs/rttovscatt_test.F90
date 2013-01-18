!
! Top level control of the RTTOV-SCATT test routines
!
!       2005   Peter Bauer    First version
! 13/12/2007   Alan Geer      RTTOV9 version
!
!-------------------------------------------------------

program rttovscatt_test

use parkind1, only: jpim  ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
Use rttov_types, only : rttov_coef, rttov_scatt_coef, rttov_coef_scatt_ir, rttov_optpar_ir 
Use rttov_const, only : inst_id_ssmi, inst_id_amsua, inst_id_amsub

use mod_rttovscatt_test, only: kproma, ioin, inproc, imyproc, iioproc, zenangle, ioout

#ifdef NECSX
use rttov_options_default_mod
#endif

implicit none  
   
#include "rttov_readcoeffs.h"	
#include "rttov_readscattcoeffs.h"
#include "rttov_initcoeffs.h"
#include "rttov_scatt_setupindex.h"
#include "rttovscatt_test_one.h"

integer (kind=jpim) :: nfrequencies, nchannels, n_chan 
real    (kind=jprb), allocatable :: emissivity    (:), surfem (:)
integer (kind=jpim), allocatable :: channels      (:)
integer (kind=jpim), allocatable :: frequencies   (:)
integer (kind=jpim), allocatable :: lprofiles     (:)
  
type (rttov_coef      ) :: coef_rttov        
type (rttov_scatt_coef) :: coef_scatt
      
type( rttov_coef_scatt_ir) :: coef_scatt_ir  ! Not required here but needed for rttov_readcoeffs
type( rttov_optpar_ir)     :: optp           ! Not required here but needed for rttov_readcoeffs

logical :: aerosol, cloudy_ir

integer (kind=jpim) :: errorstatus, instrument (3), i
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

!* Read satellite/instrument ID's
IF (LHOOK) CALL DR_HOOK('RTTOVSCATT_TEST',0_jpim,ZHOOK_HANDLE)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

read (*,*) instrument (1)
read (*,*) instrument (2)
read (*,*) instrument (3)
read (*,*) zenangle
  
!* Read coefficients
aerosol = .false.
cloudy_ir = .false.

call rttov_readcoeffs (errorstatus, aerosol, cloudy_ir, &
  & coef_rttov, coef_scatt_ir, optp, instrument, &
  & imyproc, iioproc, file_id = ioin)
						
call rttov_initcoeffs      (errorstatus, aerosol, cloudy_ir, &
  & coef_rttov, coef_scatt_ir, optp, inproc, imyproc, iioproc)

call rttov_readscattcoeffs (errorstatus, coef_rttov, coef_scatt, &
                             & imyproc, inproc, iioproc)
  
n_chan=coef_rttov%fmv_chn   ! channels on  instrument
nchannels = kproma * n_chan ! total channels to simulate

allocate (lprofiles    (nchannels))
allocate (channels     (nchannels))
allocate (frequencies  (nchannels))
allocate (emissivity   (nchannels))
allocate (surfem       (nchannels))

surfem (:) = 0.0_JPRB
emissivity = 0.0_JPRB

call rttov_scatt_setupindex ( kproma, &  ! in  
	& n_chan,       & ! in 
	& coef_rttov,   & ! in
	& nchannels,   & ! in
	& channels,    & ! out
	& lprofiles,   & ! out
	& frequencies)   ! out

open (ioout, file='outputscatt.ascii',form='formatted')

! Run tests with and without totalice
  call rttovscatt_test_one ( nchannels,   &
	  & coef_rttov, coef_scatt         , &
	  & lprofiles                      ,  &
	  & channels                       ,  &
	  & frequencies                    ,  &
	  & emissivity, .FALSE. )        
  call rttovscatt_test_one ( nchannels,   &
	  & coef_rttov, coef_scatt         , &
	  & lprofiles                      ,  &
	  & channels                       ,  &
	  & frequencies                    ,  &
	  & emissivity, .TRUE. )        

close (ioout)
	
IF (LHOOK) CALL DR_HOOK('RTTOVSCATT_TEST',1_jpim,ZHOOK_HANDLE)
 
end program rttovscatt_test



