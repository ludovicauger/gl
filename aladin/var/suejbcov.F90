SUBROUTINE SUEJBCOV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_JB_STRUCT)

!**** *SUEJBCOV* - Setup of the background error constraint Jb for ALADIN

!     Purpose. Set up the error covariance model.
!     --------

!     Interface. CALL SUEJBCOV
!     ----------

!     Implicit arguments : parameters in common YOMJG (already set up in SUJB)
!     -------------------- and Jb-related files.

!     Method.
!     -------
!        Read data from specific files.
!        Build error covariance operator or its inverse, including
!         spectral and gridpoint correlations, gridpoint variances,
!         mapping from model to error variables (e.g. balance).
!        Initialize Jb operator.
!        Diagnose the implied variances and/or structure functions.

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT* (based on SUJBCOV)
!     --------
!      97-11-?? Original

!     Modifications :
!     ---------------
!      01-03-16 : C. Fischer: SUEJBBAL and SUJBWAVELET now called directly from SU0YOMB.
!      02-03-26 : M. Jerczynski : removal of LNONSEP
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      T. Montmerle: May 2011      oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG, ONLY : TYPE_JB_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

!       Type of Jb setup (use it to maintain self-consistent options !)
!       Shall depend only on namelist variables
TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

CHARACTER :: CLJBTYPE*10
!       Covariance matrices for each parameter :
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVTPS(:,:,:)    ! (T,Ps)
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVP(:,:,:)      ! Vorticity
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVD(:,:,:)      ! Divergence
REAL(KIND=JPRB),ALLOCATABLE :: ZCOVQ(:,:,:)      ! Specific humidity
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suejbcor.intfb.h"
#include "suejbdat96.intfb.h"
#include "suejbstd.intfb.h"
!#include "suejbtest.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEJBCOV',0,ZHOOK_HANDLE)

ASSOCIATE(NSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------

!        1. Set up parameters and data

!     (namelist NAMJG has already been set up in SUJB under SU0YOMA)

!           1.1 Select and describe type of Jb configuration

CALL GSTATS(1887,0)
CLJBTYPE='STABAL96'
WRITE(NULOUT,*) ' Using stat balance formulation ',CLJBTYPE
WRITE(NULOUT,*) ' developed at ECMWF in 1996 ','by J. Derber'
WRITE (NULOUT,*)&
 & ' REMARK: THIS IS THE ONLY VALID OPTION FOR Jb IN THE ALADIN'  

!     Insert above your favourite Jb configuration

!          1.2 Allocate work arrays

IF (CLJBTYPE == 'STABAL96') THEN
!       covariances are function of total wavenumber n
!        they are function of efficient wavenumber k*
  ALLOCATE (ZCOVTPS(NFLEVG+1,NFLEVG+1,0:NSMAX))
  ALLOCATE (ZCOVP(NFLEVG,NFLEVG,0:NSMAX))
  ALLOCATE (ZCOVD(NFLEVG,NFLEVG,0:NSMAX))
  ALLOCATE (ZCOVQ(NFLEVG,NFLEVG,0:NSMAX))
ELSE
  CALL ABOR1('SUEJBCOV:BAD CLJBTYPE FOR ARRAY ALLOCATION')
ENDIF
CALL GSTATS(1887,1)

!     Read data from ad hoc files for model geometry & variables
!     Also compute the P->(T,Ps) operator when converting covTPs into covP

IF (CLJBTYPE == 'STABAL96') THEN
  CALL SUEJBDAT96(YDGEOMETRY,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVD,&
   & ZCOVQ,SIZE(ZCOVP,1),SIZE(ZCOVP,3),YD_JB_STRUCT)  
ENDIF

!        2. Set up error covariance operator

!     Set up main correlation operator (spectral)
CALL SUEJBCOR(YDGEOMETRY,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVD,ZCOVQ,&
 & SIZE(ZCOVP,1),SIZE(ZCOVP,3))  
!     Set up standard error profiles
CALL SUEJBSTD(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLJBTYPE,YD_JB_STRUCT%CONFIG%NJBVERB,ZCOVTPS,ZCOVP,ZCOVD,ZCOVQ,&
 & SIZE(ZCOVP,1),SIZE(ZCOVP,3))  

!  4 routines bellow are NOT DEVELOPPED for ALADIN yet !
!                                  (jun 1998  M. Siroka)

!     Set up mapping between model and error space
!ms      CALL SUEJBMAP

!        3. Postprocessing

!     Statistics to update the covariances
!ms      CALL SUEJBSTAT
!     Rewrite useful data files
!ms      CALL SUEJBWRIT

IF ((CLJBTYPE == 'STABAL96')    ) THEN
  DEALLOCATE (ZCOVTPS)
  DEALLOCATE (ZCOVP)
  DEALLOCATE (ZCOVD)
  DEALLOCATE (ZCOVQ)
ENDIF

WRITE(NULOUT,*) 'Jb covariances have been set up now'
WRITE(NULOUT,*) ' '

!        4. Debugging
!     Test the correctness of Jb code (activate by hand)

CALL ABOR1('SUEJBCOV : Test the correctness of Jb code disabled. Do we really need it ? REK')
!IF (YD_JB_STRUCT%CONFIG%LJBTEST) CALL SUEJBTEST(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,&
!    & YD_JB_STRUCT%CONFIG%NJBVERB,YDVARBC)

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SUEJBCOV',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBCOV
