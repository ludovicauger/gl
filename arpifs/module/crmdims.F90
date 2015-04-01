module crmdims

!************* LICENSE START *****************
!
! Copyright 2015 Marat Khairoutdinov 
! School of Marine & Atmospheric Sciences
! Stony Brook University
! This software is distributed under the terms of
! the Apache License version 2.0.
!
!************** LICENSE END ******************

USE PARKIND1  ,ONLY : JPIM, JPRB

implicit none

integer(KIND=JPIM), parameter :: yes3dval = 0
integer(KIND=JPIM), parameter :: ncycle_max = 12  ! maximum number of time-step subcycling
real(KIND=JPRB), parameter :: w_limit_crm = 5.
real(KIND=JPRB), parameter :: w_limit_les = 5.
real(KIND=JPRB), parameter :: crm_dx=4000., crm_dy=crm_dx, crm_dt=20.
#ifdef SPCRM
  integer(KIND=JPIM), parameter :: crm_nx=32, crm_ny=1, crm_nz=108
  integer(KIND=JPIM), parameter :: crmvars = 7  ! number of prognostic CRM fields 
  integer(KIND=JPIM), parameter :: radvars = 3  ! number of saved CRM fields for radiation computations
  integer(KIND=JPIM), parameter :: crmbufsize = crm_nx*crm_ny*crmvars+radvars
#else
  ! minimum set to keep memory low
  integer(KIND=JPIM), parameter :: crm_nx=1, crm_ny=1, crm_nz=74
  integer(KIND=JPIM), parameter :: crmvars = 0  ! number of prognostic CRM fields 
  integer(KIND=JPIM), parameter :: radvars = 0  ! number of saved CRM fields for radiation computations
  integer(KIND=JPIM), parameter :: crmbufsize = crm_nx*crm_ny*crmvars+radvars
#endif

end module crmdims
