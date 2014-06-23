SUBROUTINE CGR1

!**** *CGR1*  - Controls the sensitivity job at level 1.

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Sensitivity to boundary conditions (orography)

!**   Interface.
!     ----------
!        *CALL* *CGR1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------     SU1YOM - initialize level 1 commons
!                    SIM4D  - Computes gradient
!                    SCAAS  - Scalar product
!                    GRTEST - Test of the gradient
!                    M1QN3  - Minimisation routine

!     Reference.
!     ----------
!        ...

!     Author.
!     -------
!      Laurent LABBE *CNRM/GMAP*
!      Original : 93-01-25 (from routine CVA1)

!     Modifications.
!     --------------
!      Modified : 02-08-08 by Y.Tremolet (use control_vectors)
!      Modified : 03-09-30 by C. Fischer remove calls to suellt, suellt7
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!      F. Vana, R. Brozkova 13-Jan-2009 : switching off physics and GFL
!                                         advection after NL M-F integration
!      M.Fisher 15-Feb-2013 : YVAZX etc. are now in CVA_STRUCT
!     --------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMCVA   , ONLY : CVA_STRUCT
USE YOMCT1   , ONLY : N1POS, N1GDI, N1SDI
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : RDX      ,LTEST    ,LWREINI
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOPHNC   , ONLY : LETRAJP, LERADSW2 ,LENCLD2
USE YOERAD   , ONLY : NTSW, NSW
USE YOMDIMV  , ONLY : YRDIMV
USE CONTROL_VECTORS
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(control_vector) :: YLVAZX2,YLVAZG2,YL_ZD

INTEGER(KIND=JPIM) :: INDIC, IDUM, IVADIM

REAL(KIND=JPRB) :: ZF, ZFI, ZGI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ewreini.intfb.h"
#include "grtest.intfb.h"
#include "scaas.intfb.h"
#include "sim4d.intfb.h"
#include "su1yom.intfb.h"
#include "suallt.intfb.h"
#include "suslb.intfb.h"
#include "suswn.intfb.h"
#include "suclopn.intfb.h"
#include "suaersn.intfb.h"

!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1 and control variable
!              --------------------------------------

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, &
 & GFL=>YRGFL%GFL)
IF (LHOOK) CALL DR_HOOK('CGR1',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YLVAZX2)
CALL ALLOCATE_CTLVEC(YLVAZG2)
CALL ALLOCATE_CTLVEC(YL_ZD)
CALL SU1YOM
IF (NCONF /= 801) THEN
  N1POS=0
ENDIF
N1GDI=0
N1SDI=1
IDUM=-999
IVADIM=CVA_STRUCT%YVAZX%NSIZEG

!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------


IF (LETRAJP) THEN
!  LSPHLC=.FALSE.
  LEPHYS=.TRUE.
  LAGPHY=.TRUE.
  CALL SUSLB   !! (recompute semi-Lagrangian buffer pointers for TL/AD)
  IF (LERADSW2 .AND. NSW > 2) THEN
    !       use only 2 spectral intervals for linearized sw
    WRITE(NULOUT,*) 'USING 2 SPEC.INTERVALS FOR LINEARIZED SW'
    NSW=2
    CALL SUSWN   (NTSW, NSW)
    CALL SUCLOPN (NTSW, NSW, NFLEVG)
    CALL SUAERSN (NTSW, NSW)
  ENDIF

! Put perturbation of cloud variables to zero
  IF (LENCLD2) THEN
    GFL(:,:,YA%MP,:) = 0.0_JPRB
    GFL(:,:,YL%MP,:) = 0.0_JPRB
    GFL(:,:,YI%MP,:) = 0.0_JPRB
  ENDIF
ENDIF

!*       2.2  First call to simulator
!             -----------------------
!!
IF (LELAM) THEN
  CALL SUALLT
ENDIF
!!
ZF=0.0_JPRB
INDIC=4
CALL SIM4D(INDIC,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,0)
ZFI=ZF

ZGI=0.0_JPRB
CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZGI)
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED :''&
 & ,E14.7,''COST FUNCTION : '',E14.7)')&
 & ZGI,ZF  
!      ------------------------------------------------------------------

!*       3.    Test of the gradient.
!              ---------------------
IF(LTEST)THEN
  CALL GRTEST(SIM4D,SCAAS,CVA_STRUCT%YVAZX,RDX,15,NULOUT)
ELSEIF(LELAM .AND. LWREINI) THEN

!        3.1   Write perturbed initial file for Aladin 
!              --------------------------------------
  CALL EWREINI(SIM4D,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,RDX)
ENDIF


CALL DEALLOCATE_CTLVEC(YLVAZX2)
CALL DEALLOCATE_CTLVEC(YLVAZG2)
CALL DEALLOCATE_CTLVEC(YL_ZD)
!      ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CGR1',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CGR1
