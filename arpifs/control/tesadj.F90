SUBROUTINE TESADJ(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *TESADJ*  - Routine which test the adjoint

!     Purpose.
!     --------
!           Verify the adjoint of the tangent linear model

!**   Interface.
!     ----------
!        *CALL* *TESADJ

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SU2YOM - initialize level 2 commons
!     ----------   SUALLT - allocate space for trajectory
!                  CNT3   - controls direct integration
!                  SUPERT - initialize perturbation
!                  CAIN   - canonical injection
!                  CNT3TL - controls tangent linear integration
!                  CAININ - inverse of the Canonical injection
!                  SCAAS  - scalar product
!                  CAININAD - adjoint of inverse Canonical injection
!                  CNT3AD - controls adjoint integration
!                  CAINAD - adjoint of Canonical injection
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified by R. El Khatib  : 01-05-09 reset yomct2 after changing NSTOP
!      Modified by Y.Tremolet    : 02-08-08 use control_vectors
!      Modified by M.Janiskova   : 03-07-01 using 2 spectral intervals for sw
!      Modified by C. Fischer    : 03-09-30 remove call to suellt
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janiskova:  14-Dec-2005 Set cloud related perturbations to zero
!      M.Janiskova:  12-Mar-2009 Initialize switch for grid-point cloud diag.
!      M.Fisher      15-Feb-013 Introduce CVA_STRUCT
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LECMWF
USE YOMRIP   , ONLY : YRRIP
USE YOMCT1   , ONLY : N1HIS, N1GDI
USE YOMCVA   , ONLY : CVA_STRUCT
USE YOMLCZ   , ONLY : LOCNORM
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOMPHY   , ONLY : YRPHY
USE YOMPHY0  , ONLY : YRPHY0
USE YOMPHY2  , ONLY : YRPHY2
USE YOMRCOEF , ONLY : YRRCOEF
USE YOERAD   , ONLY : YRERAD
USE YOPHNC   , ONLY : YRPHNC
USE YOEPHY   , ONLY : YREPHY
USE CONTROL_VECTORS
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL
USE YOM_YGFL , ONLY : YGFL
USE VARBC_CLASS,ONLY: CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

TYPE(CONTROL_VECTOR) :: YL_ZVATRA

REAL(KIND=JPRB) :: ZPS01, ZPS02, ZZ

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(ZZ)

INTEGER(KIND=JPIM) :: ISTOP, IDUM
INTEGER(KIND=JPIM) :: ISW, I1GDI

LOGICAL :: LLSWR2, LLDIAG
LOGICAL :: LLSIMPH
LOGICAL :: LLTRAJPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "cainad.intfb.h"
#include "cainin.intfb.h"
#include "cnt3.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "lcnorad.intfb.h"
#include "lcnortl.intfb.h"
#include "scaas.intfb.h"
#include "su2yom.intfb.h"
#include "suaersn.intfb.h"
#include "suallt.intfb.h"
#include "suclopn.intfb.h"
#include "sulcz.intfb.h"
#include "supert.intfb.h"
#include "suswn.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TESADJ',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LEPCLD=>YREPHY%LEPCLD, &
 & NSW=>YRERAD%NSW, NTSW=>YRERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LENCLD2=>YRPHNC%LENCLD2, LERADSW2=>YRPHNC%LERADSW2, &
 & LRCOEF=>YRRCOEF%LRCOEF, LTLADDIA=>YRRCOEF%LTLADDIA, &
 & NSTOP=>YRRIP%NSTOP, LCVPP=>YRPHY%LCVPP, &
 & LMPHYS=>YRPHY%LMPHYS, ECMNP=>YRPHY0%ECMNP, &
 & XMULAF=>YRPHY2%XMULAF, LRAYSP=>YRSIMPHL%LRAYSP, &
 & LSIMPH=>YRSIMPHL%LSIMPH, LTRAJPS=>YRSIMPHL%LTRAJPS)

!     ------------------------------------------------------------------

!*       1.    Initializations.
!              ----------------

LLSWR2=.FALSE.
LLDIAG=.FALSE.

CALL ALLOCATE_CTLVEC(YL_ZVATRA)
IDUM=-999

!*       1.1   Initialize YOMCT2

CALL SU2YOM

IF(LOCNORM) CALL SULCZ(YDGEOMETRY,YDFIELDS,YDMTRAJ,.FALSE.,CVA_STRUCT%YVAZX%NSIZEG,YDVARBC)

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

CALL SUALLT(YDGEOMETRY,YDMTRAJ,YDGMV,YDSURF)

!*       1.3   INITIALIZATION OF THE TWO PERTURBATIONS

CALL SUPERT(YDGEOMETRY,CVA_STRUCT%YVAZX,1.0_JPRB)
CALL SUPERT(YDGEOMETRY,CVA_STRUCT%YVAZG,1.0_JPRB)

!*       1.4   COMPUTATION OF THE TRAJECTORY

!*       1.4.1 Computation of the radiation coefficients

IF (LTLADDIA .AND. .NOT.LMPHYS) THEN
  IF (LRCOEF.AND.LRAYSP) THEN

!         Storage of the basic state

    CALL CAININ(YDGEOMETRY,YDGFL,YL_ZVATRA,YDVARBC)

    LLSIMPH=LSIMPH
    LLTRAJPS=LTRAJPS
    LMPHYS=.TRUE.
    LSIMPH=.FALSE.
    LTRAJPS=.FALSE.
    ISTOP=NSTOP
    NSTOP=2
    CALL SU2YOM

    N1HIS=1
    CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

    LTRAJPS=LLTRAJPS
    LMPHYS=.FALSE.
    LSIMPH=LLSIMPH
    NSTOP=ISTOP
    CALL SU2YOM

!         Re-covering the initial state

    CALL CAIN(YDGEOMETRY,YDGFL,YL_ZVATRA,YDVARBC)

  ENDIF
ENDIF

IF (LECMWF .AND. (LEPCLD .OR. LENCLD2)) THEN
  LLDIAG=.TRUE.
  I1GDI = N1GDI
  N1GDI = 1
ENDIF

N1HIS=1
CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

IF (LLDIAG) THEN
  N1GDI = I1GDI
  LLDIAG=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       2.    CALCULATION OF < CNT3TL.CVA_STRUCT%YVAZX , CVA_STRUCT%YVAZG >.
!              --------------------------------------

! Prescribe parameter values as in configuration 131

IF (.NOT.LECMWF) THEN

  CALL DEACT_CLOUD_GFL(YDDIMV)

  LMPHYS=.FALSE.
  IF (LTRAJPS) THEN
    LSIMPH=.TRUE.
    LCVPP=.FALSE.
    ECMNP=7000._JPRB
    XMULAF=0.0_JPRB
  ENDIF
ENDIF

! Change to just 2 spectral intervals for shortwave radiation

IF (LERADSW2 .AND. NSW > 2) THEN
  LLSWR2=.TRUE.

  ISW=NSW
  NSW=2
  CALL SUSWN   (NTSW, NSW)
  CALL SUCLOPN (NTSW, NSW,NFLEVG)
  CALL SUAERSN (NTSW, NSW)
ENDIF

! Put perturbation of cloud variables to zero

IF (LENCLD2) THEN
  CALL DEACT_CLOUD_GFL(YDDIMV)
  GFL(:,:,YA%MP,:) = 0.0_JPRB
  GFL(:,:,YL%MP,:) = 0.0_JPRB
  GFL(:,:,YI%MP,:) = 0.0_JPRB
  GFL(:,:,YR%MP,:) = 0.0_JPRB
  GFL(:,:,YS%MP,:) = 0.0_JPRB

  N1GDI = 1
ENDIF

CALL CAIN(YDGEOMETRY,YDGFL,CVA_STRUCT%YVAZX,YDVARBC)
N1HIS=0
CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
N1HIS=1

!     - Call operator to localize the output field into a defined area
!       in gg space

IF(LOCNORM) CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

YL_ZVATRA=0.0_JPRB
CALL CAINAD(YDGEOMETRY,YDGFL,YL_ZVATRA,YDVARBC)
CALL SCAAS(IDUM,YL_ZVATRA,CVA_STRUCT%YVAZG,ZPS01)
!     ------------------------------------------------------------------

!*       3.    CALCULATION OF < CVA_STRUCT%YVAZX , CNT3AD.CVA_STRUCT%YVAZG >.
!              --------------------------------------

CALL CAIN(YDGEOMETRY,YDGFL,CVA_STRUCT%YVAZG,YDVARBC)

!     - Adj of localization operator

IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

N1HIS=0
CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
N1HIS=1
YL_ZVATRA=0.0_JPRB
CALL CAINAD(YDGEOMETRY,YDGFL,YL_ZVATRA,YDVARBC)
CALL SCAAS(IDUM,YL_ZVATRA,CVA_STRUCT%YVAZX,ZPS02)

! Change back to original number of spectral intervals for sw

IF (LLSWR2) THEN
  NSW=ISW
  CALL SUSWN   (NTSW, NSW)
  CALL SUCLOPN (NTSW, NSW,NFLEVG)
  CALL SUAERSN (NTSW, NSW)
ENDIF

!     ------------------------------------------------------------------

!*       4.    PRINT OF THE TWO SCALAR PRODUCTS.
!              ---------------------------------

WRITE(UNIT=NULOUT,FMT='('' TEST OF THE ADJOINT '')')
WRITE(UNIT=NULOUT,FMT='(''                 '',''  12345678901234567890'')')
WRITE(UNIT=NULOUT,FMT='('' < F(X) , Y >  = '',E26.20)') ZPS01
WRITE(UNIT=NULOUT,FMT='('' < X , F*(Y) > = '',E26.20)') ZPS02
IF(ZPS01 == 0.0_JPRB)THEN
  ZZ=1.0_JPRB
ELSE
  ZZ=ZPS01
ENDIF
WRITE(UNIT=NULOUT,FMT='('' THE DIFFERENCE IS '',F9.3,&
 & '' TIMES THE ZERO OF THE MACHINE '')')&
 & ABS(REAL(REAL(ZPS01,JPKS)-REAL(ZPS02,JPKS),JPKS)/EPSILON(ZZ)/ZZ)  

CALL DEALLOCATE_CTLVEC(YL_ZVATRA)
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TESADJ',1,ZHOOK_HANDLE)
END SUBROUTINE TESADJ
