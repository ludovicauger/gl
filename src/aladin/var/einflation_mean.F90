<<<<<<< HEAD
SUBROUTINE EINFLATION_MEAN(YDGEOMETRY,YDGFL,YDGFL5,YDGMV,YDGMV5,YDSURF)
=======
SUBROUTINE EINFLATION_MEAN(YDGEOMETRY,YDGFL,YDGFL5,YDGMV,YDGMV5,YDSURF,YDSP, &
                &          YDCFU, YDXFU, YDMODEL)
>>>>>>> mf-CY46T1_bf.02

!**** *EINFLATION_MEAN*

!     Purpose.
!     --------
<<<<<<< HEAD
!        Compute ensemble mean
=======
!        Calculate ensemble mean
>>>>>>> mf-CY46T1_bf.02

!     Interface
!     ----------
!        *CALL* EINFLATION_MEAN

!     Explicit arguments
!     ------------------

!     Implicit arguments
!     ------------------

!     Method
!     ------
!        Calculate ensemble mean for all variables (to possibly extend inflation)
!        
!     Externals
!     ---------

!     Reference
!     ---------

!     Author
!     ------
!     Y. Michel, 10-19-2015.

!     Modifications.
!     --------------
!     Y. Michel, 11-27-2015 : deal with famous LSPRT key (T<->Tv conversion)
!     Y. Michel, 02-03-2016 : phasing to cy41, then to cy43 (geometry and setup refactoring)
<<<<<<< HEAD
!     -------------------------------------------------------------------------
=======
!     A. Ambar, Feb-2018: CY46, PPFLUSH and PPCLOSE removed, YOMGRIB replaced by YOM_GRIB_CODES
!     ---------------------------------------------------------------------------------------
USE TYPE_MODEL   , ONLY : MODEL
>>>>>>> mf-CY46T1_bf.02
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM,JPRB
USE YOMHOOK  , ONLY : LHOOK,DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : LSPRT,LINFLF1
<<<<<<< HEAD
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSP    , ONLY : SPA3
USE YOMGFL   , ONLY : TGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : TGMV
USE YOMVAR   , ONLY : LWRIBVEC,MBGVEC
USE YOMJG    , ONLY : JB_STRUCT
USE YOMGRIB  , ONLY : NGRBVO,NGRBD,NGRBT,NGRBLNSP
=======
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE YOMVAR   , ONLY : LWRIBVEC,MBGVEC
USE YOMJG    , ONLY : JB_STRUCT
USE YOM_GRIB_CODES  , ONLY : NGRBVO,NGRBD,NGRBT,NGRBLNSP
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
>>>>>>> mf-CY46T1_bf.02
!   ---------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL),     INTENT(INOUT) :: YDGFL
TYPE(TGFL),     INTENT(INOUT) :: YDGFL5
TYPE(TGMV),     INTENT(INOUT) :: YDGMV
TYPE(TGMV),     INTENT(INOUT) :: YDGMV5
TYPE(TSURF),    INTENT(INOUT) :: YDSURF
<<<<<<< HEAD
=======
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
TYPE(TCFU)          , INTENT(INOUT) :: YDCFU
TYPE(TXFU)          , INTENT(INOUT) :: YDXFU
TYPE(MODEL)    ,INTENT(INOUT) :: YDMODEL
>>>>>>> mf-CY46T1_bf.02

!   ---------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

<<<<<<< HEAD
=======
REAL(KIND=JPRB), ALLOCATABLE :: ZAPA1(:,:),ZAPA2(:,:),ZAPA3(:,:,:)
>>>>>>> mf-CY46T1_bf.02
REAL(KIND=JPRB), ALLOCATABLE :: ZAGFL(:,:,:,:),ZAGMV(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAVG_PA1(:,:),ZAVG_PA2(:,:),ZAVG_PA3(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAVG_GFL(:,:,:,:),ZAVG_GMV(:,:,:,:)

INTEGER(KIND=JPIM) :: JLEV,JMEMBER,JFIELD,IPTJB
INTEGER(KIND=JPIM) :: JGFL,JMV

LOGICAL            :: LLEXIST

REAL(KIND=JPRB), ALLOCATABLE :: ZINFL(:,:)
REAL(KIND=JPRB) :: ZINFL_LNPS
REAL(KIND=JPRB) :: ZBGMEMBERS

<<<<<<< HEAD
CHARACTER (LEN = 25) ::  clfile

#include "sueinif.intfb.h"
#include "wrmlpp.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
=======
CHARACTER (LEN = 25) ::  CLFILE

#include "sueinif.intfb.h"
#include "wrmlpp.intfb.h"
>>>>>>> mf-CY46T1_bf.02
#include "especrt.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EINFLATION_MEAN',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
<<<<<<< HEAD
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NFLEVL=>YDDIMV%NFLEVL,NFLSUR=>YDDIMV%NFLSUR,&
     & NPROMA=>YDDIM%NPROMA,NSPEC2=>YDDIM%NSPEC2,NGPBLKS=>YDDIM%NGPBLKS,&
     & NS3D=>YRDIMF%NS3D,NS2D=>YRDIMF%NS2D,&
=======
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
  & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF,YGFL=>YDMODEL%YRML_GCONF%YGFL)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NFLEVL=>YDDIMV%NFLEVL,NFLSUR=>YDDIMV%NFLSUR,&
     & NPROMA=>YDDIM%NPROMA,NSPEC2=>YDDIM%NSPEC2,NGPBLKS=>YDDIM%NGPBLKS,&
     & NS3D=>YDDIMF%NS3D,NS2D=>YDDIMF%NS2D,&
>>>>>>> mf-CY46T1_bf.02
     & GFL=>YDGFL%GFL,YQ=>YGFL%YQ,YCOMP=>YGFL%YCOMP,&
     & GMV=>YDGMV%GMV,NDIMGMV=>YDGMV%NDIMGMV,&
     & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------
! SIMPLE ALIAS
ZBGMEMBERS = REAL(JB_STRUCT%WJBCONF%N_BGMEMBERS,JPRB)

! Allocate and initialize ensemble mean arrays
ALLOCATE(ZAVG_PA3(NFLSUR,NSPEC2,NS3D))
ALLOCATE(ZAVG_PA2(NSPEC2,NS2D))
ALLOCATE(ZAVG_PA1(NFLEVL,2))
ALLOCATE(ZAVG_GFL(NPROMA,NFLEVG,YGFL%NUMFLDS,NGPBLKS))
ALLOCATE(ZAVG_GMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)) 
ZAVG_PA3 = 0.0_JPRB
ZAVG_PA2 = 0.0_JPRB
ZAVG_PA1 = 0.0_JPRB
ZAVG_GFL  = 0.0_JPRB
ZAVG_GMV  = 0.0_JPRB

!*    2.    CALCULATE ENSEMBLE MEAN
!           ------------------------------------------

!*    2.1   COMPUTE ENSEMBLE MEAN (SPx,GFL,GMV)
DO JMEMBER=1,JB_STRUCT%WJBCONF%N_BGMEMBERS
   !   read a background state
   WRITE (NULOUT,*) 'EINFLATION_MEAN:: READING MEMBER ',JMEMBER
<<<<<<< HEAD
   CALL SUEINIF(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,JMEMBER+1,.FALSE.,SPA3) 
   !*   Convert TV to T if necessary.
   IF (LSPRT) CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,1)
   !  compute ensemble mean
   ZAVG_PA3(:,:,:) = ZAVG_PA3(:,:,:)+SPA3%SP3D(:,:,:)/ZBGMEMBERS
   IF (NPSP == 1) ZAVG_PA2(:,:) = ZAVG_PA2(:,:)+SPA3%SP2D(:,:)/ZBGMEMBERS
   ZAVG_PA1(:,:) = ZAVG_PA1(:,:)+SPA3%SP1D(:,:)/ZBGMEMBERS
=======
   CALL SUEINIF(YDGEOMETRY,YDGFL,YDSURF,YDMODEL,JMEMBER+1,.FALSE.,YDSP,YDCFU,YDXFU)
   !*   Convert TV to T if necessary.
   IF (LSPRT) CALL ESPECRT(YDGEOMETRY,YDGFL,YGFL,1,YDSP)
   !  compute ensemble mean
   ZAVG_PA3(:,:,:) = ZAVG_PA3(:,:,:)+YDSP%SP3D(:,:,:)/ZBGMEMBERS
   IF (NPSP == 1) ZAVG_PA2(:,:) = ZAVG_PA2(:,:)+YDSP%SP2D(:,:)/ZBGMEMBERS
   ZAVG_PA1(:,:) = ZAVG_PA1(:,:)+YDSP%SP1D(:,:)/ZBGMEMBERS
>>>>>>> mf-CY46T1_bf.02
   DO JGFL=1,YGFL%NUMFLDS
      IF(YCOMP(JGFL)%LGP.AND.(YCOMP(JGFL)%NREQIN==1)) THEN
         ZAVG_GFL(:,:,JGFL,:)=ZAVG_GFL(:,:,JGFL,:)+GFL(:,:,YCOMP(JGFL)%MP,:)/ZBGMEMBERS
      ENDIF
   ENDDO
   DO JMV=1,NDIMGMV
      ZAVG_GMV(:,:,JMV,:) = ZAVG_GMV(:,:,JMV,:)+GMV(:,:,JMV,:)/ZBGMEMBERS
   ENDDO
ENDDO !members
   
!*   2.2   PUT ENSEMBLE MEAN IN ADEQUATE ARRAYS (SPx,GFL,GMV)
<<<<<<< HEAD
SPA3%SP3D(:,:,:) = ZAVG_PA3(:,:,:)
IF (NPSP == 1) SPA3%SP2D(:,:)=ZAVG_PA2(:,:)
SPA3%SP1D(:,:) = ZAVG_PA1(:,:)
=======
YDSP%SP3D(:,:,:) = ZAVG_PA3(:,:,:)
IF (NPSP == 1) YDSP%SP2D(:,:)=ZAVG_PA2(:,:)
YDSP%SP1D(:,:) = ZAVG_PA1(:,:)
>>>>>>> mf-CY46T1_bf.02
DO JGFL=1,YGFL%NUMFLDS
   IF(YCOMP(JGFL)%LGP.AND.(YCOMP(JGFL)%NREQIN==1)) THEN
      GFL(:,:,YCOMP(JGFL)%MP,:) = ZAVG_GFL(:,:,JGFL,:)
   ENDIF
ENDDO
DO JMV=1,NDIMGMV
   GMV(:,:,JMV,:)=ZAVG_GMV(:,:,JMV,:)
ENDDO

!*   2.3   WRITE ENSEMBLE MEAN 
!*   Convert T to TV if necessary
<<<<<<< HEAD
IF (LSPRT) CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,0)
IF (LWRIBVEC) THEN
   MBGVEC=0
   CALL WRMLPP(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,'A',SPA3)
   CALL PPFLUSH
   CALL PPCLOSE
ENDIF

=======
IF (LSPRT) CALL ESPECRT(YDGEOMETRY,YDGFL,YGFL,0,YDSP)
IF (LWRIBVEC) THEN
   MBGVEC=0
   CALL WRMLPP(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,YDSP,YDCFU,YDXFU,YDMODEL,'A')
ENDIF

!* Free
>>>>>>> mf-CY46T1_bf.02
DEALLOCATE(ZAVG_PA3)
DEALLOCATE(ZAVG_PA2)
DEALLOCATE(ZAVG_PA1)
DEALLOCATE(ZAVG_GFL)
DEALLOCATE(ZAVG_GMV)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EINFLATION_MEAN',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE EINFLATION_MEAN
