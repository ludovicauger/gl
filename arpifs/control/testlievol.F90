SUBROUTINE TESTLIEVOL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)

!**** *TESTLIEVOL*  - Computation of the direct model/tangent 
!                     linear model
 
!     PURPOSE.
!     --------
!           Computation of evolution of the perturbation using
!           two nonlinear integrations (direct model) from different
!           initial states and the tangent linear integration with
!           initial state equal to analysis increment

!**   INTERFACE.
!     ----------
!        *CALL* *TESTLIEVOL*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.   SU2YOM - INITIALIZE LEVEL 2 COMMONS
!     ----------   SUALLT - ALLOCATE SPACE FOR TRAJECTORY
!                  CNT3   - CONTROLS DIRECT INTEGRATION
!                  SUPERT - INITIALIZE PERTURBATION
!                  CAIN   - CANONICAL INJECTION
!                  CNT3TL - CONTROLS TANGENT LINEAR INTEGRATION
!                  CAININ - INVERSE OF THE CANONICAL INJECTION
!                  SCAAS  - SCALAR PRODUCT
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        M. Janiskova  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-06-01 - based on testli.F90
!        Y.Tremolet : 02-10-01 Use control_vectors.
!        M.Janiskova: 03-05    lphylin=false for NL computation
!        C. Fischer : 03-09-30 remove call to suellt
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Hamrud      01-Dec-2005 Generalized IO scheme
!        M.Janiskova:  14-Dec-2005 Set cloud related perturbations to zero
!        M.Janiskova:  12-Mar-2009 Initialize switch for grid-point cloud diag.
!        R. El Khatib  26-Nov-2008  Cleaning
!        F. Vana    :  14-Aug-2012 Phasing with CY38R1
!        M.Fisher      15-Feb-2013 Introduce CVA_STRUCT
!        F. Vana       14-Feb-2014  fixed setup of NL model after TL
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        M. Janiskova  14-Mar-2016 Changes for TL using 4D-Var fields
!        O. Marsden    August 2016 Removed use of SPA3
!        M. Janiskova  11-Oct-2016 Using model error in TL

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMLUN       , ONLY : NULOUT
USE YOMCT0       , ONLY : LECMWF, LSLPHY
USE YOMCT1       , ONLY : N1HIS, N1GDI 
USE YOMCVA       , ONLY : CVA_STRUCT, SCALP_STRUCT
USE YOMVAR       , ONLY : NSIM4D, LMODERR
USE YOETLDIAG    , ONLY : LTL4DREP
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL, REACT_CLOUD_GFL
USE VARBC_CLASS  , ONLY : CLASS_VARBC
USE CONTROL_VECTORS

!     ------------------------------------------------------------------

IMPLICIT NONE

! * LOCAL TYPE "control_vector" VARIABLES:
TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to CNT3
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC

TYPE(CONTROL_VECTOR) :: YL_ZVATRA(8)

INTEGER(KIND=JPIM) ::  JJ, JLAMDA
INTEGER(KIND=JPIM) ::  ISW, I1GDI

LOGICAL :: LLSPOR, LLPCLD, LLSWR2, LLDIAG
LOGICAL :: LLPHYLIN

REAL(KIND=JPRB) :: ZVALU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "cnt3.intfb.h"
#include "cnt3tl.intfb.h"
#include "spnorm.intfb.h"
#include "su2yom.intfb.h"
#include "suaersn.intfb.h"
#include "suclopn.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "supert.intfb.h"
#include "suspec.intfb.h"
#include "suswn.intfb.h"
#include "sugfl3.intfb.h"
#include "sugridug.intfb.h"
#include "suinimoderr.intfb.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------
 
IF (LHOOK) CALL DR_HOOK('TESTLIEVOL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL, YDSURF=>YDFIELDS%YRSURF, YDSPEC=>YDFIELDS%YRSPEC, YDDIMV=>YDGEOMETRY%YRDIMV, &
 &  YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI, &
 & YDPHNC=>YDMODEL%YRML_PHY_SLIN%YRPHNC,YDERAD=>YDMODEL%YRML_PHY_RAD%YRERAD,YGFL=>YDMODEL%YRML_GCONF%YGFL, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)

ASSOCIATE(NDIMSLP=>YGFL%NDIMSLP, NUMFLDSPHY=>YGFL%NUMFLDSPHY, &
 & NUMFLDS_SL1=>YGFL%NUMFLDS_SL1, YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, &
 & YR=>YGFL%YR, YS=>YGFL%YS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LPHYLIN=>YDEPHLI%LPHYLIN, &
 & LEPCLD=>YDEPHY%LEPCLD, &
 & NSW=>YDERAD%NSW, NTSW=>YDERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LENCLD2=>YDPHNC%LENCLD2, LERADSW2=>YDPHNC%LERADSW2)
LLPCLD=.FALSE.
LLSWR2=.FALSE.
LLDIAG=.FALSE.

DO JJ=1,8
  CALL ALLOCATE_CTLVEC(YL_ZVATRA(JJ))
ENDDO

!*       1.1   INITIALIZE YOMCT2

CALL SU2YOM(YDMODEL%YRML_GCONF%YRRIP)

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

ZVALU=1.0_JPRB
CALL SUPERT(YDGEOMETRY,CVA_STRUCT%YVAZX,SCALP_STRUCT,ZVALU)

!*       1.4   STORAGE OF THE BASIC STATE

CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(5),YDVARBC)

!*       1.5   COMPUTATION OF THE TRAJECTORY

CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(5),YDVARBC)

N1HIS=1
NSIM4D=10
WRITE (NULOUT,*) 'NORM BEFORE CNT3 - FIRST GUESS'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
 
IF (LEPCLD) THEN
  CALL SUGRIDU(YDGEOMETRY,YDEPHLI,YDMODEL%YRML_GCONF,YDMODEL%YRML_LBC,YDSPEC,YDGFL,0)
ENDIF

IF (LECMWF .AND. (LEPCLD .OR. LENCLD2)) THEN
  LLDIAG=.TRUE.
  I1GDI = N1GDI
  N1GDI = 1
ENDIF

CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(1),YDVARBC)

IF (LLDIAG) THEN
  N1GDI = I1GDI
  LLDIAG=.FALSE.
ENDIF

!*       1.6   COMPUTATION OF THE PERTURBATION

LLSPOR=.FALSE.
CALL SUSPEC(YDGEOMETRY,YDGFL,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_LBC,YDFIELDS%YRSPEC,KFILE=2)

LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.
IF (LTL4DREP) THEN
! obtaining grid-point q increments
  CALL SUGRIDUG(YDGEOMETRY,YDGFL,YDEPHLI,YGFL,2)
ENDIF
LPHYLIN=LLPHYLIN

WRITE (NULOUT,*) 'NORM AFTER SUSPEC - ANALYSIS'
WRITE(0,*) 'NORM AFTER SUSPEC - ANALYSIS -mj'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
IF (LMODERR) CALL SUINIMODERR(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP)
CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,CVA_STRUCT%YVAZX,YDVARBC)
IF (LTL4DREP) THEN
! 4D-Var provides increments directly
  IF (LMODERR) THEN
    YL_ZVATRA(2) = CVA_STRUCT%YVAZX
  ELSE
    YL_ZVATRA(2)%DATA = CVA_STRUCT%YVAZX%DATA
  ENDIF
ELSE
  YL_ZVATRA(2)%DATA = CVA_STRUCT%YVAZX%DATA - YL_ZVATRA(5)%DATA
ENDIF

!     ------------------------------------------------------------------

!*       2.  TANGENT-LINEAR EVOLUTION
!            ------------------------

!*       2.1  CHANGE OF CLOUD SCHEME

! Switch-off prognostic cloud scheme

IF (LEPCLD) THEN
  LEPCLD=.FALSE.
  LLPCLD=.TRUE.
  CALL DEACT_CLOUD_GFL(YDDIMV,YDMODEL)
ENDIF

! Put perturbation of cloud variables to zero

IF (LENCLD2) THEN
  GFL(:,:,YA%MP,:) = 0.0_JPRB
  GFL(:,:,YL%MP,:) = 0.0_JPRB
  GFL(:,:,YI%MP,:) = 0.0_JPRB
  GFL(:,:,YR%MP,:) = 0.0_JPRB
  GFL(:,:,YS%MP,:) = 0.0_JPRB

  N1GDI = 1
ENDIF

! Change to just 2 spectral intervals for shortwave radiation

IF (LERADSW2 .AND. NSW > 2) THEN
  LLSWR2=.TRUE.
  
  ISW=NSW
  NSW=2
  CALL SUSWN(YDERAD,NTSW,NSW)
  CALL SUCLOPN(YDERAD,NTSW,NSW,NFLEVG)
  CALL SUAERSN (NTSW, NSW)
ENDIF

!*       2.2  COMPUTATION OF CNT3TL * PERT

CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(2),YDVARBC)

N1HIS=0
NSIM4D=40
WRITE (NULOUT,*) 'NORM BEFORE CNT3TL- PERTURB'
WRITE(0,*) 'NORM BEFORE CNT3TL- PERTURB -mj'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
N1HIS=1
CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(3),YDVARBC)

!     ------------------------------------------------------------------

!*       3.    LOOP OVER LAMBDA ( PERT. = LAMBDA * BASIC PERT. )
!              -------------------------------------------------

IF (.NOT.LTL4DREP) THEN

!*       3.1  CHANGE OF CLOUD SCHEME

! Switch-on prognostic cloud scheme

  IF (LLPCLD) THEN
    LEPCLD=.TRUE.
    CALL REACT_CLOUD_GFL(YDDIMV,YDMODEL)
    ! finish the GFL initialization
    NUMFLDS_SL1=0
  ENDIF
  IF (LSLPHY) THEN
    NUMFLDS_SL1=0
    NUMFLDSPHY=0
    NDIMSLP=1
  ENDIF
  IF (LSLPHY.OR.LLPCLD)  CALL SUGFL3(YDDIMV,YDMODEL)

! Change back to original number of spectral intervals for sw

  IF (LLSWR2) THEN
    NSW=ISW
    CALL SUSWN(YDERAD,NTSW,NSW)
    CALL SUCLOPN(YDERAD,NTSW,NSW,NFLEVG)
    CALL SUAERSN (NTSW, NSW)
  ENDIF

  LPHYLIN=.FALSE.

!     DO JLAMDA=10,0,-1
  JLAMDA=0

!*       3.2   COMPUTATION OF ( STATE + PERT )

  IF (LEPCLD .OR. LENCLD2) THEN
    N1GDI = 1
    CALL SUGRIDU(YDGEOMETRY,YDEPHLI,YDMODEL%YRML_GCONF,YDMODEL%YRML_LBC,YDSPEC,YDGFL,0)
  ENDIF

  YL_ZVATRA(4)%DATA = YL_ZVATRA(5)%DATA + YL_ZVATRA(2)%DATA * 10._JPRB**(-JLAMDA)

!*       3.3   COMPUTATION OF CNT3 ( STATE + PERT )

  CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(4),YDVARBC)

  N1HIS=0
  NSIM4D=20+JLAMDA
  WRITE (NULOUT,*) 'NORM BEFORE CNT3 FOR JLAMDA=',JLAMDA
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
  CALL SUGRIDF(YDGEOMETRY,YDSURF,YDMODEL,1,YDFIELDS%YRSPEC%OROG,LLSPOR)
  CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
  N1HIS=1
  CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVATRA(6),YDVARBC)

ENDIF

DO JJ=1,8
  CALL DEALLOCATE_CTLVEC(YL_ZVATRA(JJ))
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TESTLIEVOL',1,ZHOOK_HANDLE)
END SUBROUTINE TESTLIEVOL
