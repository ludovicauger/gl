MODULE YOMPONG

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!===========   SPONGE FUNCTION  ==========================

!  REPONGH(0:NFLEVG) : SPONGE FUNCTION AT HALF LEVELS
!  REPONGF(  NFLEVG) : SPONGE FUNCTION AT FULL LEVELS

!===========   BACKGROUND FIELDS =========================

!  RT_SPNG(NFLEVG)   : BACKGROUND TEMPERATURE PROFILE
!  RU_SPNG(NFLEVG)   : BACKGROUND U-WIND PROFILE
!  RV_SPNG(NFLEVG)   : BACKGROUND V-WIND PROFILE

!  RT00              : BACKGROUND TEMPERATURE FOR OLD SPONGE
!  RU00              : BACKGROUND U-WIND FOR OLD SPONGE
!  RV00              : BACKGROUND V-WIND FOR OLD SPONGE

!===========   SPONGE COEFFICIENTS =======================

!  REPONBT           : BOTTOM OF THE SPONGE LAYER [m]
!  REPONTP           : TOP OF THE SPONGE LAYER    [m]
!  REPONTAU          : TIME SCALE OF ABSORPTION   [s]

!===========   SPONGE ACTIVATION =========================

!  NSPONGE           : TYPE OF SPONGE:
!                        0 - SPONGE IS OFF
!                        1 - OLD SPONGE
!                        2 - NEW SPONGE
!=========================================================

INTEGER_M :: NSPONGE

REAL_B :: REPONBT, REPONTP, REPONTAU, RT00, RU00, RV00

REAL_B, ALLOCATABLE :: REPONGH(:)
REAL_B, ALLOCATABLE :: REPONGF(:)
REAL_B, ALLOCATABLE :: RT_SPNG(:)
REAL_B, ALLOCATABLE :: RU_SPNG(:)
REAL_B, ALLOCATABLE :: RV_SPNG(:)

!=========================================================

END MODULE YOMPONG

