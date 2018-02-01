! Description:
!> @file
!!   Write coefficient file(s) from RTTOV coefficients structure.
!
!> @brief
!!   Write coefficient file(s) from RTTOV coefficients structure.
!!
!! @details
!!   This is called by the coefficient generation software and the
!!   coefficient conversion and other similar subroutines.
!!
!!   Coefficients can be written by specifying the filename(s)
!!   explicitly, by passing in pre-opened logical unit(s) or by
!!   specifying the instrument triplet in which case RTTOV constructs
!!   the filename(s) automatically from the platform and instrument
!!   names in rttov_const.F90.
!!
!!   You can read files either by specifying filenames explicitly
!!   (the recommended method), by opening the file(s) and passing the
!!   relevant logical unit number(s), or by specifying the instrument
!!   ID triplet so that RTTOV can construct the filenames (see
!!   rttov_const.F90 for the platform and instrument IDs).
!!
!!   The output format(s) must be specified for each type of file
!!   being written.
!!
!!   Cloud coefficient (sccldcoef) files will only be written if the
!!   addclouds option is true and the user_cld_opt_param option is false.
!!
!!   Aerosol coefficient (scaercoef) files will only be written if the
!!   addaerosl option is true and the user_aer_opt_param option is false.
!!
!!   PC coefficient (pccoef) files will only be written if the addpc option
!!   is true.
!!
!!   All coefficient files being read must be in the same format.
!!
!! @param[out]    err             status on exit
!! @param[in,out] coefs           RTTOV coefs structure
!! @param[in]     opts            options to configure the simulations
!! @param[in]     form_coef       format of rtcoef file, optional
!! @param[in]     form_scaer      format of IR aerosol scaer file, optional
!! @param[in]     form_sccld      format of IR cloud scaer file, optional
!! @param[in]     form_pccoef     format of PC-RTTOV pccoef file, optional
!! @param[in]     file_coef       file name of rtcoef file, optional
!! @param[in]     file_scaer      file name of IR aerosol scaer file, optional
!! @param[in]     file_sccld      file name of IR cloud scaer file, optional
!! @param[in]     file_pccoef     file name of PC-RTTOV pccoef file, optional
!! @param[in]     file_id_coef    logical unit for rtcoef file, optional
!! @param[in]     file_id_scaer   logical unit for IR aerosol scaer file, optional
!! @param[in]     file_id_sccld   logical unit for IR cloud scaer file, optional
!! @param[in]     file_id_pccoef  logical unit for PC-RTTOV pccoef file, optional
!! @param[in]     instrument      (platform,satellite,instrument) ID triplet, optional
!! @param[in]     compress        HDF5 only: if true larger data sets will be compressed, optional
!! @param[in]     force_double    HDF5 only: if true large real data sets to be written as 64-bit,
!!                                if false they will be written as 32-bit,
!!                                if omitted the real kind specified when the HDF5 lib was opened is used, optional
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
!    Copyright 2016, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_write_coefs(err, coefs, opts, &
                             form_coef,     &
                             form_scaer,    &
                             form_sccld,    &
                             form_pccoef,   &
                             file_coef,     &
                             file_scaer,    &
                             file_sccld,    &
                             file_pccoef,   &
                             file_id_coef,  &
                             file_id_scaer, &
                             file_id_sccld, &
                             file_id_pccoef,&
                             instrument,    &
                             compress,      &
                             force_double)
!INTF_OFF
#include "throw.h"
!INTF_ON
  USE rttov_types, ONLY : rttov_coefs, rttov_options
  USE parkind1, ONLY : jpim
!INTF_OFF
  USE parkind1, ONLY : jprb, jplm
  USE rttov_coef_io_mod, ONLY : getlun, closelun
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON

  IMPLICIT NONE

  INTEGER(KIND=jpim), INTENT(OUT) :: err
  TYPE(rttov_coefs),  INTENT(IN)  :: coefs
  TYPE(rttov_options),INTENT(IN)  :: opts
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: form_coef
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: form_scaer
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: form_sccld
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: form_pccoef
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: file_coef
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: file_scaer
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: file_sccld
  CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: file_pccoef
  INTEGER(KIND=jpim), INTENT(IN), OPTIONAL :: file_id_coef
  INTEGER(KIND=jpim), INTENT(IN), OPTIONAL :: file_id_scaer
  INTEGER(KIND=jpim), INTENT(IN), OPTIONAL :: file_id_sccld
  INTEGER(KIND=jpim), INTENT(IN), OPTIONAL :: file_id_pccoef
  INTEGER(KIND=jpim), INTENT(IN), OPTIONAL :: instrument(3)
  LOGICAL,            INTENT(IN), OPTIONAL :: compress
  LOGICAL,            INTENT(IN), OPTIONAL :: force_double
!INTF_END

#include "rttov_errorreport.intfb.h"
#include "rttov_cmpuc.intfb.h"

#include "rttov_write_ascii_coef.intfb.h"
#include "rttov_write_ascii_pccoef.intfb.h"
#include "rttov_write_ascii_scaercoef.intfb.h"
#include "rttov_write_ascii_sccldcoef.intfb.h"
#include "rttov_write_binary_coef.intfb.h"
#include "rttov_write_binary_pccoef.intfb.h"
#include "rttov_write_binary_scaercoef.intfb.h"
#include "rttov_write_binary_sccldcoef.intfb.h"

#ifdef _RTTOV_HDF
#include "rttov_hdf_save.intfb.h"
#endif

  INTEGER(KIND=jpim) :: file_id_coef1
  INTEGER(KIND=jpim) :: file_id_scaer1
  INTEGER(KIND=jpim) :: file_id_sccld1
  INTEGER(KIND=jpim) :: file_id_pccoef1

  CHARACTER(LEN=256) :: file_coef1
  CHARACTER(LEN=256) :: file_scaer1
  CHARACTER(LEN=256) :: file_sccld1
  CHARACTER(LEN=256) :: file_pccoef1

  character(LEN=32) :: form_coef1
  character(LEN=32) :: form_scaer1
  character(LEN=32) :: form_sccld1
  character(LEN=32) :: form_pccoef1

  LOGICAL :: create
  REAL(KIND=jprb)   :: ZHOOK_HANDLE

  TRY

  IF (LHOOK) CALL DR_HOOK('RTTOV_WRITE_COEFS', 0_jpim, ZHOOK_HANDLE)

  CALL getlun(err, file_id_coef1, file_coef1, form_coef1, .TRUE._jplm, "rtcoef", &
                   file_id_coef, file_coef, form_coef, instrument )
  THROW(err.NE.0)

  IF (rttov_cmpuc(form_coef1,"unformatted")) THEN
    CALL rttov_write_binary_coef(err, coefs%coef, file_id_coef1, opts%config%verbose)
    THROW(err.NE.0)
    CALL closelun(err, file_id_coef1, file_id_coef)
    THROW(err.NE.0)
  ELSE IF (rttov_cmpuc(form_coef1,"formatted")) THEN
    CALL rttov_write_ascii_coef(err, coefs%coef, file_id_coef1, opts%config%verbose)
    THROW(err.NE.0)
    CALL closelun(err, file_id_coef1, file_id_coef)
    THROW(err.NE.0)
  ELSE IF (rttov_cmpuc(form_coef1,"hdf5")) THEN
#ifndef _RTTOV_HDF
    err = errorstatus_fatal
    THROWM(err.NE.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
    CALL rttov_hdf_save(err, file_coef1, "/COEF", CREATE=.TRUE., COEF=coefs%coef, COMPRESS=compress, FORCE_DOUBLE=force_double)
    THROW(err.NE.0)
#endif
  ELSE
    err = errorstatus_fatal
    THROWM(err.NE.0,"Unknown format "//TRIM(form_coef1))
  ENDIF

  IF (opts%rt_ir%addaerosl .AND. .NOT. opts%rt_ir%user_aer_opt_param) THEN

    CALL getlun(err, file_id_scaer1, file_scaer1, form_scaer1, .TRUE._jplm, "scaercoef", &
                     file_id_scaer, file_scaer, form_scaer, instrument )
    THROW(err.NE.0)
    IF (rttov_cmpuc(form_scaer1,"unformatted")) THEN
      CALL rttov_write_binary_scaercoef(err, coefs%coef, coefs%coef_scatt_ir, &
                                        coefs%optp, file_id_scaer1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_scaer1, file_id_scaer)
      THROW(err.NE.0)
    ELSE IF (rttov_cmpuc(form_scaer1,"formatted")) THEN
      CALL rttov_write_ascii_scaercoef(err, coefs%coef, coefs%coef_scatt_ir, &
                                       coefs%optp, file_id_scaer1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_scaer1, file_id_scaer)
      THROW(err.NE.0)
    ELSE IF (rttov_cmpuc(form_coef1,"hdf5")) THEN
#ifndef _RTTOV_HDF
      err = errorstatus_fatal
      THROWM(err.NE.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
      create = .NOT. (TRIM(file_coef) .EQ. TRIM(file_scaer) .AND. TRIM(file_coef) .NE. "")
      CALL rttov_hdf_save(err, file_scaer, "/SCAER", CREATE=create, &
                  SCAERCOEF=coefs%coef_scatt_ir, &
                  OPTP=coefs%optp, COMPRESS=compress, FORCE_DOUBLE=force_double)
      THROW(err.NE.0)
#endif
    ELSE
      err = errorstatus_fatal
      THROWM(err.NE.0,"Unknown format "//TRIM(form_scaer1))
    ENDIF
  ENDIF

  IF (opts%rt_ir%addclouds .AND. .NOT. opts%rt_ir%user_cld_opt_param) THEN
    CALL getlun(err, file_id_sccld1, file_sccld1, form_sccld1, .TRUE._jplm, "sccldcoef", &
                     file_id_sccld, file_sccld, form_sccld, instrument)
    THROW(err.NE.0)
    IF (rttov_cmpuc(form_sccld1,"unformatted")) THEN
      CALL rttov_write_binary_sccldcoef(err, coefs%coef, coefs%coef_scatt_ir, &
                                        coefs%optp, file_id_sccld1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_sccld1, file_id_sccld)
      THROW(err.NE.0)
    ELSE IF (rttov_cmpuc(form_sccld1,"formatted")) THEN
      CALL rttov_write_ascii_sccldcoef(err, coefs%coef, coefs%coef_scatt_ir, &
                                       coefs%optp, file_id_sccld1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_sccld1, file_id_sccld)
      THROW(err.NE.0)
  ELSE IF (rttov_cmpuc(form_coef1,"hdf5")) THEN
#ifndef _RTTOV_HDF
      err = errorstatus_fatal
      THROWM(err.NE.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
      create = .NOT. (TRIM(file_coef) .EQ. TRIM(file_sccld) .AND. TRIM(file_coef) .NE. "")
      CALL rttov_hdf_save(err, file_sccld, "/SCCLD", CREATE=create, &
                  SCCLDCOEF=coefs%coef_scatt_ir, &
                  OPTP=coefs%optp, COMPRESS=compress, FORCE_DOUBLE=force_double)
      THROW(err.NE.0)
#endif
    ELSE
      err = errorstatus_fatal
      THROWM(err.NE.0,"Unknown format "//TRIM(form_sccld1))
    ENDIF
  ENDIF

  IF (opts%rt_ir%pc%addpc) THEN
    CALL getlun(err, file_id_pccoef1, file_pccoef1, form_pccoef1, .TRUE._jplm, "pccoef", &
                     file_id_pccoef, file_pccoef, form_pccoef, instrument)
    THROW(err.NE.0)
    IF (rttov_cmpuc(form_pccoef1,"unformatted")) THEN
      CALL rttov_write_binary_pccoef(err, coefs%coef_pccomp, file_id_pccoef1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_pccoef1, file_id_pccoef)
      THROW(err.NE.0)
    ELSE IF (rttov_cmpuc(form_pccoef1,"formatted")) THEN
      CALL rttov_write_ascii_pccoef(err,  coefs%coef_pccomp, file_id_pccoef1, opts%config%verbose)
      THROW(err.NE.0)
      CALL closelun(err, file_id_pccoef1, file_id_pccoef)
      THROW(err.NE.0)
    ELSE IF (rttov_cmpuc(form_coef1,"hdf5")) THEN
#ifndef _RTTOV_HDF
      err = errorstatus_fatal
      THROWM(err.NE.0,"This program is not compiled with HDF5 capability; use RTTOV_HDF=1 with Makefile.PL")
#else
      create = .NOT. (TRIM(file_coef) .EQ. TRIM(file_pccoef) .AND. TRIM(file_coef) .NE. "")
      CALL rttov_hdf_save(err, file_pccoef, "/PC", CREATE=create, &
                  PCCOEF=coefs%coef_pccomp, COMPRESS=compress, FORCE_DOUBLE=force_double)
      THROW(err.NE.0)
#endif
    ELSE
      err = errorstatus_fatal
      THROWM(err.NE.0,"Unknown format "//TRIM(form_pccoef1))
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_WRITE_COEFS', 1_jpim, ZHOOK_HANDLE)
  CATCH
  IF (LHOOK) CALL DR_HOOK('RTTOV_WRITE_COEFS', 1_jpim, ZHOOK_HANDLE)

END SUBROUTINE
