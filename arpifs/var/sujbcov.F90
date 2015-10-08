SUBROUTINE SUJBCOV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_BG,YD_JB_STRUCT)

!**** *SUJBCOV* - Setup of the background error constraint Jb

!     Purpose. Set up the error covariance model.
!     --------

!     Interface. CALL SUJBCOV
!     ----------

!     Implicit arguments : parameters in common YOMJG (already set up in SUJB)
!     -------------------- and Jb-related files.

!     Method.
!     -------
!        Read data from specific files.
!        Apply compact support to files if required.
!        Build error covariance operator or its inverse, including
!         spectral and gridpoint correlations, gridpoint variances,
!         mapping from model to error variables (e.g. balance).
!        Initialize Jb operator.
!        Diagnose the implied variances and/or structure functions.

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF* 96-02-07
!     --------

!     Modifications :
!     ---------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      M.Fisher      15-Feb-2013 Move call to SUJBEST up a level
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMTRAJ  , ONLY : TRAJ_TYPE

IMPLICIT NONE

!       Type of Jb setup (use it to maintain self-consistent options !)
!       Shall depend only on namelist variables
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(TRAJ_TYPE), INTENT(INOUT)   :: YD_BG
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

CHARACTER :: CLJBTYPE*10
!       Covariance matrices for each parameter :
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVTPS(:,:,:)    ! (T,Ps) for diagnostics
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVP(:,:,:)      ! Balanced mass
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVU(:,:,:)      ! Unbalanced mass
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVD(:,:,:)      ! Divergence
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVQ(:,:,:)      ! Specific humidity
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVO3 (:,:,:)    ! Ozone mass mixing ratio
CHARACTER (LEN = 35) ::  CLINE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "sujbcor.intfb.h"
#include "sujbdat.intfb.h"
#include "sujbstd.intfb.h"

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBCOV',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG)
CLINE='----------------------------------'

!        1. Set up parameters and data

!     (namelist NAMJG has already been set up in SUJB under SU0YOMA)

!           1.1 Select and describe type of Jb configuration

IF (YD_JB_STRUCT%CONFIG%LJBENER) THEN
  CLJBTYPE='TOTENRGY'
  WRITE(NULOUT,*) ' Using a total energy formulation ',CLJBTYPE
  WRITE(NULOUT,*) ' to simulate a scaled energy inner product ',&
   & ' (J. Barkmeijer, F. Bouttier ECMWF 1996)'  
ELSE
  CLJBTYPE='STABAL96'
  WRITE(NULOUT,*) ' Using stat balance formulation ',CLJBTYPE
  WRITE(NULOUT,*) ' developed at ECMWF in 1996 ','by J. Derber'
ENDIF

!     Insert above your favourite Jb configuration

!          1.2 Allocate work arrays

IF ((CLJBTYPE == 'STABAL96').OR.(&
   & CLJBTYPE == 'TOTENRGY')    ) THEN  
!       covariances are function of total wavenumber n
  ALLOCATE (ZCOVTPS(NFLEVG+1,NFLEVG+1,0:NSMAX))
  ALLOCATE (ZCOVP  (NFLEVG,  NFLEVG,  0:NSMAX))
  ALLOCATE (ZCOVU  (NFLEVG,  NFLEVG,  0:NSMAX))
  ALLOCATE (ZCOVD  (NFLEVG,  NFLEVG,  0:NSMAX))
  ALLOCATE (ZCOVQ  (NFLEVG,  NFLEVG,  0:NSMAX))
  ALLOCATE (ZCOVO3 (NFLEVG,  NFLEVG,  0:NSMAX))
ELSE
  CALL ABOR1('SUJBCOV:BAD CLJBTYPE FOR ARRAY ALLOCATION')
ENDIF

!     Read data from ad hoc files for model geometry & variables
!     Also compute the P->(T,Ps) operator when converting covTPs into covP
IF (CLJBTYPE == 'STABAL96') THEN
  CALL SUJBDAT(YDGEOMETRY,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,&
   & ZCOVQ,ZCOVO3,SIZE(ZCOVP,1),SIZE(ZCOVP,3),YD_JB_STRUCT)
ENDIF

!        2. Set up error covariance operator

!     Set up main correlation operator (spectral)
CALL SUJBCOR(YDGEOMETRY,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,&
 & ZCOVQ,ZCOVO3,SIZE(ZCOVP,1),SIZE(ZCOVP,3),YD_JB_STRUCT)
!     Set up standard error profiles
CALL SUJBSTD(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVD,ZCOVQ,&
 & ZCOVO3,YD_BG,SIZE(ZCOVP,1),SIZE(ZCOVP,3),YD_JB_STRUCT)

!        3. Postprocessing


IF ((CLJBTYPE == 'STABAL96').OR.(&
   & CLJBTYPE == 'TOTENRGY')    ) THEN  
  DEALLOCATE (ZCOVTPS)
  DEALLOCATE (ZCOVP)
  DEALLOCATE (ZCOVU)
  DEALLOCATE (ZCOVD)
  DEALLOCATE (ZCOVQ)
  DEALLOCATE (ZCOVO3)
ENDIF

WRITE(NULOUT,*) 'Jb covariances have been set up now'
WRITE(NULOUT,*) ' '

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBCOV',1,ZHOOK_HANDLE)
END SUBROUTINE SUJBCOV
