Interface
!+ routine to read Mie coeficient file
!
Subroutine rttov_readscattcoeffs  (&
     & errorstatus,  & ! out
     & coef_rttov,   & ! in
     & coef_scatt,   & ! inout
     & kmyproc,       &! my proc
     & knproc,        &! number of processors
     & kioproc,       &! proc for io
     & file_id       ) ! in 

  !
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Description:
  ! to initialise Mie look-up table
  !
  ! Method:
  !
  ! Current code owner: saf nwp
  !
  ! History:
  ! version   date        comment
  ! -------   ----        -------
  !   1.0    09/2002      RTTOV7 compatible  (ECMWF)
  !   1.1    05/2003      RTTOV7.3 compatible (ECMWF)

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       rttov_coef, &
       rttov_scatt_coef

  Use rttov_const, Only :   &
       inst_name           ,&
       platform_name       ,&
       errorstatus_info    ,&
       errorstatus_success ,&
       errorstatus_fatal    

  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_errorreport.h"

  ! subroutine arguments
  ! scalar arguments with intent(in):
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: knproc   ! Number of processors
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! processor  dedicated for io
  Integer(Kind=jpim), Intent (in)  :: file_id               ! file logical unit number

  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out) :: errorstatus                    ! return code

  ! array arguments with intent(in):
  Type( rttov_coef ), Intent (in) :: coef_rttov                 ! clear-sky coefficients

  ! array arguments with intent(inout):
  Type( rttov_scatt_coef ), Intent (inout) :: coef_scatt        ! coefficients
  End Subroutine rttov_readscattcoeffs
 End Interface
