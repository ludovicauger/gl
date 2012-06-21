MODULE YOMGMV

! Module containing t,t-dt,t+dt gridpoint arrays (apart from GFL) for dynamics
! and all "pointers" for accesssing elements in the arrays
! GMV and GMVS are permenantly allocated, GMVT1 and GMVT1S temporary
!
! Modifications:
! 03/07/16 C. Fischer - add Aladin NHS auxiliary array

!-------------------------------------------------------------------------

#include "tsmbkind.h"

USE TYPE_GMVS, ONLY : TYPE_T0,TYPE_T9,TYPE_T1,TYPE_PH9,TYPE_AUX

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------

REAL_B,ALLOCATABLE :: GMV   (:,:,:,:) ! Multilevel fields at t and t-dt
REAL_B,ALLOCATABLE :: GMVS  (:,:,:)   ! Single level fields at t snd t-dt
REAL_B,ALLOCATABLE :: GMVT1 (:,:,:,:) ! Multilevel fields at t+dt
REAL_B,ALLOCATABLE :: GMVT1S(:,:,:)   ! Single level fields at t+dt 
REAL_B,ALLOCATABLE :: GMV5  (:,:,:,:) ! Multilevel fields trajectory
REAL_B,ALLOCATABLE :: GMV5S (:,:,:)   ! Single level fields trajectory 
! The following two fields are for 3-D FGAT (LIDMODEL)
REAL_B,ALLOCATABLE :: GMV_DEPART (:,:,:,:)  ! Multilevel fields departure
REAL_B,ALLOCATABLE :: GMVS_DEPART (:,:,:)   ! Single level fields departure

INTEGER_M :: NDIMGMV ! Third dim. of GMV "(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)"
INTEGER_M :: NDIMGMVS ! Second dim. GMVS "(NPROMA,NDIMGMVS,NGPBLKS)"

!-------------------------------------------------------------------------

TYPE(TYPE_T0)  :: YT0  ! Pointers to time t quantities
TYPE(TYPE_T9)  :: YT9  ! Pointers to time t-dt quantities
TYPE(TYPE_T1)  :: YT1  ! Pointers to time t+dt quantities
TYPE(TYPE_PH9) :: YPH9 ! Pointers to physics time t-dt quantities
TYPE(TYPE_T0)  :: YT5  ! Pointers to trajectory quantities
TYPE(TYPE_AUX) :: YAUX ! Pointers to auxiliary SI-related quantities (NHS model)

!-------------------------------------------------------------------------

END MODULE YOMGMV


  
  
  


