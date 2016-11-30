subroutine rttov_read_coefs( err, coefs, opts,  &
                             channels,          &
                             channels_rec,      &
                             form_coef,         &
                             form_scaer,        &
                             form_sccld,        &
                             form_pccoef,       &
                             file_coef,         &
                             file_scaer,        &
                             file_sccld,        &
                             file_pccoef,       &
                             file_id_coef,      &
                             file_id_scaer,     &
                             file_id_sccld,     &
                             file_id_pccoef,    &
                             instrument)
! Description:
!   Read coefficients structure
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
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
! 2011/11 Introduced PC multiple band and cloudy computations, Marco Matricardi, ECMWF
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
#include "throw.h"

Use rttov_types, Only : rttov_coefs, rttov_options
Use parkind1, Only : jpim

!INTF_OFF
Use parkind1, Only : jprb, jplm
use rttov_coef_io_mod, Only : getlun, closelun
use rttov_const, Only : inst_name
use yomhook, Only : LHOOK, DR_HOOK
!INTF_ON


Implicit None

Integer(Kind=jpim), Intent(out) :: err
Type(rttov_coefs),  Intent(out) :: coefs
Type(rttov_options),Intent(in)  :: opts
Integer(Kind=jpim), Intent(in), Optional :: channels(:)
Integer(Kind=jpim), Intent(in), Optional :: channels_rec(:)
Character(len=*),   Intent(in), Optional :: form_coef
Character(len=*),   Intent(in), Optional :: form_scaer
Character(len=*),   Intent(in), Optional :: form_sccld
Character(len=*),   Intent(in), Optional :: form_pccoef
Character(len=*),   Intent(in), Optional :: file_coef
Character(len=*),   Intent(in), Optional :: file_scaer
Character(len=*),   Intent(in), Optional :: file_sccld
Character(len=*),   Intent(in), Optional :: file_pccoef
Integer(Kind=jpim), Intent(in), Optional :: file_id_coef
Integer(Kind=jpim), Intent(in), Optional :: file_id_scaer
Integer(Kind=jpim), Intent(in), Optional :: file_id_sccld
Integer(Kind=jpim), Intent(in), Optional :: file_id_pccoef
Integer(Kind=jpim), Intent(in), Optional :: instrument(3)

!INTF_END

#include "rttov_errorreport.intfb.h"
#include "rttov_cmpuc.intfb.h"

#include "rttov_read_ascii_coef.intfb.h"
#include "rttov_read_ascii_pccoef.intfb.h"
#include "rttov_read_ascii_scaercoef.intfb.h"
#include "rttov_read_ascii_sccldcoef.intfb.h"

#include "rttov_read_binary_coef.intfb.h"
#include "rttov_read_binary_pccoef.intfb.h"
#include "rttov_read_binary_scaercoef.intfb.h"
#include "rttov_read_binary_sccldcoef.intfb.h"

#include "rttov_init_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"

#include "rttov_nullify_coef.intfb.h"
#include "rttov_nullify_coef_pccomp.intfb.h"
#include "rttov_nullify_coef_scatt_ir.intfb.h"
#include "rttov_nullify_optpar_ir.intfb.h"

#ifdef _RTTOV_HDF
!#include "rttov_hdf_load.intfb.h"
#endif

Integer(Kind=jpim) :: file_id_coef1
Integer(Kind=jpim) :: file_id_scaer1
Integer(Kind=jpim) :: file_id_sccld1
Integer(Kind=jpim) :: file_id_pccoef1

Character(len=256)  :: file_coef1
Character(len=256)  :: file_scaer1
Character(len=256)  :: file_sccld1
Character(len=256)  :: file_pccoef1

character(len=32) :: form_coef1
character(len=32) :: form_scaer1
character(len=32) :: form_sccld1
character(len=32) :: form_pccoef1

Integer(Kind=jpim) :: i
Integer(Kind=jpim) :: err2

character(len=200) :: zeemanmsg
real(kind=jprb)    :: ZHOOK_HANDLE
TRY

!

IF (LHOOK) CALL DR_HOOK('RTTOV_READ_COEFS', 0_jpim, ZHOOK_HANDLE)

call rttov_nullify_coef(coefs%coef)
call rttov_nullify_coef_pccomp(coefs%coef_pccomp)
call rttov_nullify_coef_scatt_ir(coefs%coef_scatt_ir)
call rttov_nullify_optpar_ir(coefs%optp)


call getlun(err, file_id_coef1, file_coef1, form_coef1, .false._jplm, "rtcoef", &
               & file_id_coef, file_coef, form_coef, instrument )
THROW(err.ne.0)

if (rttov_cmpuc(form_coef1,"unformatted")) then
  call rttov_read_binary_coef (err, coefs%coef, file_id_coef1, channels)
  THROW(err.ne.0)
  call closelun(err, file_id_coef1, file_id_coef)
  THROW(err.ne.0)
else if (rttov_cmpuc(form_coef1,"formatted")) then
  call rttov_read_ascii_coef (err, coefs%coef, file_id_coef1, channels)
  THROW(err.ne.0)
  call closelun(err, file_id_coef1, file_id_coef)
  THROW(err.ne.0)
else if (rttov_cmpuc(form_coef1,"hdf5")) then
#ifndef _RTTOV_HDF
  err =errorstatus_fatal
  THROWM(err.ne.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else 
  if( present( channels ) .and. opts%rt_ir%pc%addpc) then
    err = errorstatus_fatal
    THROWM(err.ne.0,"Read HDF5 coefficient file does not allow channel selection with PCcoefs")
  endif

  !CALL RTTOV_HDF_LOAD( ERR, file_coef1, "/COEF", COEF=coefs%coef)
  THROW(err.ne.0)
  ! Allow the use of the optional argument channels
  ! ONLY if that list is strictly the same as the full
  ! set of channels stored in the file
  ! This is in particular the case for the rttov_test suite
  ! when extraction of channels is set
  if( present( channels ) ) then
    if( size(channels) .ne. coefs%coef%fmv_chn ) then
      err = errorstatus_fatal
    else
      do i = 1, coefs%coef%fmv_chn
        if( channels(i) .ne. i) then
          err = errorstatus_fatal
          exit
        endif
      enddo
    endif
    if( err .eq. errorstatus_fatal ) then
      call rttov_dealloc_coefs(  ERR2, coefs )
    endif
    THROWM(err.ne.0,"Read HDF5 coefficient file does not allow channel selection")
  endif
#endif
else
  err = errorstatus_fatal
  THROWM(err.ne.0,"Unknown format "//Trim(form_coef1))
endif


if( coefs%coef%fmv_chn .le. 0_jpim ) err = errorstatus_fatal
THROWM(err.ne.0,"File does not contain RTTOV coefficients")

if (coefs%coef%inczeeman .and. opts%config%verbose) then
  write (zeemanmsg,"(a,i3,a)") "Zeeman coefficient file for "// &
    trim(inst_name(coefs%coef%id_inst))//" with ",coefs%coef%fmv_var(1)," predictors"
  INFO(zeemanmsg)
end if


!

if (opts%rt_ir%addaerosl .and. .not. opts%rt_ir%user_aer_opt_param) then

  call getlun(err, file_id_scaer1, file_scaer1, form_scaer1, .false._jplm, "scaercoef", &
                &  file_id_scaer,  file_scaer, form_scaer, instrument )
  THROW(err.ne.0)
  if (rttov_cmpuc(form_scaer1,"unformatted")) then
    call rttov_read_binary_scaercoef (err, coefs%coef, coefs%coef_scatt_ir, &
                                      coefs%optp, file_id_scaer1, channels)
    THROW(err.ne.0)
    call closelun(err, file_id_scaer1, file_id_scaer)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_scaer1,"formatted")) then
    call rttov_read_ascii_scaercoef (err, coefs%coef, coefs%coef_scatt_ir, &
                                     coefs%optp, file_id_scaer1, channels)
    THROW(err.ne.0)
    call closelun(err, file_id_scaer1, file_id_scaer)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_scaer1,"hdf5")) then
#ifndef _RTTOV_HDF
  err =errorstatus_fatal
  THROWM(err.ne.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
    !CALL RTTOV_HDF_LOAD( ERR, file_scaer1, "/SCAER", &
    !          & SCAERCOEF = COEFS%COEF_SCATT_IR, &
    !          & OPTP=COEFS%OPTP, COEF=COEFS%COEF)
    THROW(err.ne.0)
#endif
  else
    err = errorstatus_fatal
    THROWM(err.ne.0,"Unknown format "//Trim(form_scaer1))
  endif

endif

!

if (opts%rt_ir%addclouds .and. .not. opts%rt_ir%user_cld_opt_param) then

  call getlun(err, file_id_sccld1, file_sccld1, form_sccld1, .false._jplm, "sccldcoef", &
                & file_id_sccld, file_sccld, form_sccld, instrument )
  THROW(err.ne.0)
  if (rttov_cmpuc(form_sccld1,"unformatted")) then
    call rttov_read_binary_sccldcoef (err, coefs%coef, coefs%coef_scatt_ir, &
                                      coefs%optp, file_id_sccld1, channels)
    THROW(err.ne.0)
    call closelun(err, file_id_sccld1, file_id_sccld)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_sccld1,"formatted")) then
    call rttov_read_ascii_sccldcoef (err, coefs%coef, coefs%coef_scatt_ir, &
                                     coefs%optp, file_id_sccld1, channels)
    THROW(err.ne.0)       
    call closelun(err, file_id_sccld1, file_id_sccld)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_sccld1,"hdf5")) then
#ifndef _RTTOV_HDF
  err =errorstatus_fatal
  THROWM(err.ne.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
    !CALL RTTOV_HDF_LOAD( ERR, file_sccld1, "/SCCLD", &
    !          & SCCLDCOEF = COEFS%COEF_SCATT_IR, &
    !          & OPTP=COEFS%OPTP, COEF=COEFS%COEF)
      THROW(err.ne.0)
#endif
  else
    err = errorstatus_fatal
    THROWM(err.ne.0,"Unknown format "//Trim(form_sccld1))
  endif

endif

!

if (opts%rt_ir%pc%addpc) then

  if (opts%rt_ir%addclouds) then
    call getlun(err, file_id_pccoef1, file_pccoef1, form_pccoef1, .false._jplm, "pccoefcld", &
                   & file_id_pccoef, file_pccoef, form_pccoef, instrument )
  else
    call getlun(err, file_id_pccoef1, file_pccoef1, form_pccoef1, .false._jplm, "pccoef", &
                   & file_id_pccoef, file_pccoef, form_pccoef, instrument )
  endif
  THROW(err.ne.0)
  if (rttov_cmpuc(form_pccoef1,"unformatted")) then
    if (opts%rt_ir%pc%addradrec) then
      call rttov_read_binary_pccoef (err, opts, coefs%coef, coefs%coef_pccomp, &
                                     file_id_pccoef1, channels, channels_rec)
      THROW(err.ne.0)
    else
      call rttov_read_binary_pccoef (err, opts, coefs%coef, coefs%coef_pccomp, &
                                     file_id_pccoef1, channels)
      THROW(err.ne.0)
    endif
    call closelun(err, file_id_pccoef1, file_id_pccoef)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_pccoef1,"formatted")) then
    if (opts%rt_ir%pc%addradrec) then
      call rttov_read_ascii_pccoef (err, opts, coefs%coef, coefs%coef_pccomp, &
                                    file_id_pccoef1, channels, channels_rec)
      THROW(err.ne.0)
    else
      call rttov_read_ascii_pccoef (err, opts, coefs%coef, coefs%coef_pccomp, &
                                    file_id_pccoef1, channels)
      THROW(err.ne.0)
    endif
    call closelun(err, file_id_pccoef1, file_id_pccoef)
    THROW(err.ne.0)
  else if (rttov_cmpuc(form_pccoef1,"hdf5")) then
#ifndef _RTTOV_HDF
  err =errorstatus_fatal
  THROWM(err.ne.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
    !CALL RTTOV_HDF_LOAD( ERR, file_pccoef1, "/PC", PCCOEF = coefs%coef_pccomp, COEF=coefs%coef)
    THROW(err.ne.0)
#endif
  else
    err = errorstatus_fatal
    THROWM(err.ne.0,"Unknown format "//Trim(form_pccoef1))
  endif

endif


call rttov_init_coefs(err, opts, coefs)
THROWM(err.ne.0,"Failed to initialise coefficients")


IF (LHOOK) CALL DR_HOOK('RTTOV_READ_COEFS', 1_jpim, ZHOOK_HANDLE)
CATCH
IF (LHOOK) CALL DR_HOOK('RTTOV_READ_COEFS', 1_jpim, ZHOOK_HANDLE)
end subroutine
