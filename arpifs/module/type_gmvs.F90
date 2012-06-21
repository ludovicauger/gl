MODULE TYPE_GMVS

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

!--------------------------------------------------------------------
! Type declarations used for GMV (see yomgmv.F90)
!
! Modifications:
! 03/07/16 C. Fischer - add Aladin NHS auxiliary array
!--------------------------------------------------------------------

TYPE TYPE_T0
! Pointers to arrays at time t and some dimensions
  INTEGER_M :: NDIM
  INTEGER_M :: NDIMS
  INTEGER_M :: NDIMUV
! Field pointers in GMV
  INTEGER_M :: MU
  INTEGER_M :: MV
  INTEGER_M :: MT
  INTEGER_M :: MTL
  INTEGER_M :: MTM
  INTEGER_M :: MDIV
  INTEGER_M :: MVOR
  INTEGER_M :: MUL
  INTEGER_M :: MVL
  INTEGER_M :: MSPD
  INTEGER_M :: MSPDL
  INTEGER_M :: MSPDM
  INTEGER_M :: MSVD
  INTEGER_M :: MSVDL
  INTEGER_M :: MSVDM
  INTEGER_M :: MEDOT
! Field pointers in GMVS
  INTEGER_M :: MSP
  INTEGER_M :: MSPL
  INTEGER_M :: MSPM
END TYPE TYPE_T0
!-------------------------------------------------------------------------
TYPE TYPE_T9
! Pointers to arrays at time t-dt and some dimensions
  INTEGER_M :: NDIM
  INTEGER_M :: NDIMS
! Field pointers in GMV
  INTEGER_M :: MU
  INTEGER_M :: MV
  INTEGER_M :: MT
  INTEGER_M :: MTL
  INTEGER_M :: MTM
  INTEGER_M :: MEDOT
  INTEGER_M :: MUNL
  INTEGER_M :: MVNL
  INTEGER_M :: MTNL
  INTEGER_M :: MSPNL
  INTEGER_M :: MVCASRS
  INTEGER_M :: MVWVNL
  INTEGER_M :: MSPDNL
  INTEGER_M :: MYNL
  INTEGER_M :: MDIV
  INTEGER_M :: MVOR
  INTEGER_M :: MUL
  INTEGER_M :: MVL
  INTEGER_M :: MSPD
  INTEGER_M :: MSPDL
  INTEGER_M :: MSPDM
  INTEGER_M :: MSVD
  INTEGER_M :: MSVDL
  INTEGER_M :: MSVDM
  INTEGER_M :: MSVDAUX
  INTEGER_M :: MCUNL
  INTEGER_M :: MCVNL
  INTEGER_M :: MCTNL
  INTEGER_M :: MCSPNL
  INTEGER_M :: MCVWVNL
  INTEGER_M :: MCSVDAUX
  INTEGER_M :: MCSPDNL
  INTEGER_M :: MNHX
  INTEGER_M :: MDPHI
  INTEGER_M :: MCDBBC
  INTEGER_M :: MCDPHI

! Field pointers in GMVS
  INTEGER_M :: MSP
  INTEGER_M :: MSPL
  INTEGER_M :: MSPM
  INTEGER_M :: MVWVTOPNL
  INTEGER_M :: MCVWVTOPNL
  INTEGER_M :: MDBBC
  INTEGER_M :: MGWS

END TYPE TYPE_T9
!-------------------------------------------------------------------------
TYPE TYPE_T1
! Pointers to arrays at time t+dt and some dimensions
  INTEGER_M :: NDIM
  INTEGER_M :: NDIMS
! Field pointers in GMVT1
  INTEGER_M :: MU
  INTEGER_M :: MV
  INTEGER_M :: MT
  INTEGER_M :: MSPD
  INTEGER_M :: MSVD
  INTEGER_M :: MVOR
  INTEGER_M :: MDIV
! MSVDAUX    - pointer to d3 at time "t+dt" in ZGT1AUX
  INTEGER_M :: MSVDAUX
! Field pointers in GMVT1S
  INTEGER_M :: MSP
  INTEGER_M :: MVWVTOP
END TYPE TYPE_T1
!-------------------------------------------------------------------------
TYPE TYPE_PH9
! Pointers to arrays at time "t-dt" for ECMWF physics
! Field pointers in GMV
  INTEGER_M :: MU
  INTEGER_M :: MV
  INTEGER_M :: MT
! Field pointers in GMVS
  INTEGER_M :: MSP
END TYPE TYPE_PH9
!-------------------------------------------------------------------------
TYPE TYPE_AUX
! Pointers to arrays for the NHS LAM auxiliary quantities - dimensions
  INTEGER_M :: NDIM
! Field pointers in GMV
! MSVDAUX    - pointer to d3 at time "t" in ZGPINAUX
  INTEGER_M :: MSVDAUX
! MSVDAUXL   - pointer to zonal der. of d3 at time "t" in ZGPINAUX
  INTEGER_M :: MSVDAUXL
! MSVDAUXM   - pointer to merid.der. of d3 at time "t" in ZGPINAUX
  INTEGER_M :: MSVDAUXM
END TYPE TYPE_AUX
!-------------------------------------------------------------------------
END MODULE TYPE_GMVS
