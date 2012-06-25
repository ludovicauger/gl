program rttovscatt_test
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Top level control of the RTTOV-SCATT test routines
!
!       2005   Peter Bauer        First version
! 13/12/2007   Alan Geer          RTTOV9 version
!
!-------------------------------------------------------
use parkind1, only: jpim, jprb, jplm
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
Use rttov_types, only : rttov_coefs, rttov_scatt_coef, rttov_options, rttov_chanprof 
Use rttov_const, only : inst_id_ssmi, inst_id_amsua, inst_id_amsub

use mod_rttovscatt_test, only: kproma, ioin, inproc, imyproc, iioproc, zenangle, ioout, ioout2

#ifdef NECSX
use rttov_options_default_mod
#endif

implicit none  
   
#include "rttov_read_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"
#include "rttov_read_scattcoeffs.intfb.h"
#include "rttov_dealloc_scattcoeffs.intfb.h"
#include "rttov_init_coefs.intfb.h"
#include "rttov_scatt_setupindex.intfb.h"
#include "rttovscatt_test_one.intfb.h"

integer (kind=jpim) :: nchannels,n_chan 
real    (kind=jprb), allocatable :: emissivity    (:), surfem (:)
integer (kind=jpim), allocatable :: frequencies   (:)
Type(rttov_chanprof), allocatable :: chanprof(:) ! Channel and profile indices
 
type (rttov_coefs     ) :: coef_rttov        
type (rttov_scatt_coef) :: coef_scatt
      
Type(rttov_options)  :: opts ! defaults to everything off

integer (kind=jpim) :: errorstatus, instrument (3)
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
call rttov_read_coefs (errorstatus,coef_rttov, opts, instrument=instrument)

call rttov_init_coefs  (errorstatus, opts, coef_rttov)

call rttov_read_scattcoeffs (errorstatus, coef_rttov%coef, coef_scatt)
  
n_chan=coef_rttov%coef%fmv_chn   ! channels on  instrument
nchannels = kproma * n_chan ! total channels to simulate

allocate (chanprof     (nchannels))
allocate (frequencies  (nchannels))
allocate (emissivity   (nchannels))
allocate (surfem       (nchannels))

surfem (:) = 0.0_JPRB
emissivity = 0.0_JPRB

call rttov_scatt_setupindex ( kproma, &  ! in  
        & n_chan,       & ! in 
        & coef_rttov%coef,   & ! in
        & nchannels,   & ! in
        & chanprof,    & ! out
        & frequencies)   ! out

open (ioout, file='outputscatt_full.ascii',form='formatted')
open (ioout2, file='outputscatt.ascii',form='formatted')

! Run tests with new cloud, with and without totalice 
call rttovscatt_test_one ( nchannels,         &
          & coef_rttov, coef_scatt         ,  &
          & chanprof                       ,  &
          & frequencies                    ,  &
          & emissivity, .FALSE._jplm, .TRUE._jplm, .FALSE._jplm )     
   
call rttovscatt_test_one ( nchannels,         &
          & coef_rttov, coef_scatt         ,  &
          & chanprof                       ,  &
          & frequencies                    ,  &
          & emissivity, .TRUE._jplm, .TRUE._jplm, .FALSE._jplm )        

! Test with old cloud 
call rttovscatt_test_one ( nchannels,         &
          & coef_rttov, coef_scatt         ,  &
          & chanprof                       ,  &
          & frequencies                    ,  &
          & emissivity, .FALSE._jplm, .FALSE._jplm, .FALSE._jplm )     

! Test with new cloud and with imposed cloud fraction   
call rttovscatt_test_one ( nchannels,         &
          & coef_rttov, coef_scatt         ,  &
          & chanprof                       ,  &
          & frequencies                    ,  &
          & emissivity, .FALSE._jplm, .TRUE._jplm, .TRUE._jplm  )        

close (ioout)
close (ioout2)

Call rttov_dealloc_coefs( errorstatus, coef_rttov )
Call rttov_dealloc_scattcoeffs( coef_scatt )

IF (LHOOK) CALL DR_HOOK('RTTOVSCATT_TEST',1_jpim,ZHOOK_HANDLE)
 
end program rttovscatt_test
