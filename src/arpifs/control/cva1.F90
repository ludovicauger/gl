SUBROUTINE CVA1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV_BGC,YDODB)

!     *CVA1*  - Controls variational assimilation job at level 1.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 1.

!     Interface.
!     ----------
!        *CALL* *CVA1

!     Externals.   SU1YOM - initialize level 1 commons
!     ----------   SUSPEC - initialize initial conditions
!                  CNT2   - control integration of model at level 2
!                  SUOBS  - Initialize obs. processing
!                  CVA2   - Minimization
!                  TEST_VAR        - Test variational subroutines
!                  FORECAST_ERROR  - Forecast error computation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      C. Loo      : 03-12-03 - changed set-up of MF simplified physics 
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Bouteloup : 28-Jan-2005 - Add the call to DEACT_CLOUD_GFL when french prognostic
!                                  microphysics is used
!      M.Janiskova : 14-Dec-2005 - Set cloud related perturbations to zero 
!      C. Fischer  : 24-Nov-2005 - Do not DEACT_CLOUD_GFL if 3DVAR FGAT for ARP/ALD
!      F. Bouyssel : 30-10-06 - changed set-up of MF simplified physics for GWD
!      Y.Tremolet  : 17-Feb-2009 - Call SUVAZX inside SU1YOM
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!      O.Riviere (Feb 2011) settings of RHCRIT1/2 for simp. phys
!      K. Yessad (July 2014): Move some variables.
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!      A. Geer      11-Feb-2016 Supergom object for model<->observation space interpolation
!      N. Gustafsson Enable running change resolution of control
!                    vector, transform to increment and add to bg (HIRLAM)
!      P. Lean      22-Mar-2017 OOPS cleaning: Jo-table by argument
!     ------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD  , ONLY : JO_TABLE
USE YOMVAR        , ONLY : LAVCGL, L3DFGAT, LFCOBS, LMPCGL, &
                         & LCHRESINCR, LBGPERT,LTOVSCV
USE YOMVCGL       , ONLY : NVCGLPC
USE YOMCT0        , ONLY : NCONF, LOBS, LOBSREF, LECMWF, LELAM, LBACKG
USE YOMDIMO       , ONLY : NOBTOT, NACTIM, NOBPROF, NOBPROFG
USE YOMCT1        , ONLY : N1POS    ,LRFILAF
USE YOMLUN        , ONLY : NULOUT
USE YOMECTAB      , ONLY : MTSLOTNO
USE YOMVRTL       , ONLY : L131TL, LDRYTL
USE YOMCST        , ONLY : RV, RD
USE TRAJECTORY_MOD, ONLY : LTRAJSAVE, LPRTTRAJ
USE GFL_SUBS_MOD  , ONLY : DEACT_CLOUD_GFL
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV,CREATE_TOVSCV
USE TOVSCV_BGC_MOD ,ONLY : TOVSCV_BGC
USE YOMSPJB       , ONLY : BACKGROUND
USE YOMTRAJ       , ONLY : TRAJEC
USE YOMLOCS       , ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD     , ONLY : DBASE
USE YOMJG         , ONLY : JB_STRUCT
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to CNT
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV_BGC) ,INTENT(INOUT) :: YDTCV_BGC
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB

TYPE(CLASS_SUPERGOM) :: YGOM
TYPE(CLASS_SUPERGOM) :: YGOM5
TYPE(TOVSCV)      :: YLTCV
TYPE(TOVSCV)      :: YLTCV5
TYPE(TOBSLOCS) :: YOBSLOCS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cnt2.intfb.h"
#include "cva2.intfb.h"
#include "forecast_error.intfb.h"
#include "su1yom.intfb.h"
#include "suaersn.intfb.h"
#include "suclopn.intfb.h"
#include "sucos.intfb.h"
#include "suobs.intfb.h"
#include "suobs_legacy.intfb.h"
#include "suobsb.intfb.h"
#include "suswn.intfb.h"
#include "cfcsens2obs.intfb.h"
#include "preppcm.intfb.h"
#include "bgpert.intfb.h"
#include "wrchres.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CVA1',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5,YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 &  YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 &  YDMP=>YDGEOMETRY%YRMP, YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, &
 & YDPHNC=>YDMODEL%YRML_PHY_SLIN%YRPHNC,YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YDERAD=>YDMODEL%YRML_PHY_RAD%YRERAD,YDSIMPHL=>YDMODEL%YRML_PHY_MF%YRSIMPHL, &
 & YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,YDPHY0=>YDMODEL%YRML_PHY_MF%YRPHY0, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDPHLC=>YDMODEL%YRML_PHY_SLIN%YRPHLC)

ASSOCIATE(YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LAGPHY=>YDEPHY%LAGPHY, LEPHYS=>YDEPHY%LEPHYS, &
 & NSW=>YDERAD%NSW, NTSW=>YDERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LKEXP=>YDPHLC%LKEXP, LSDRLC=>YDPHLC%LSDRLC, LSPHLC=>YDPHLC%LSPHLC, &
 & LVDFLC=>YDPHLC%LVDFLC, LZMCON=>YDPHLC%LZMCON, &
 & LENCLD2=>YDPHNC%LENCLD2, LERADSW2=>YDPHNC%LERADSW2, &
 & LETRAJP=>YDPHNC%LETRAJP, NSTOP=>YDRIP%NSTOP, &
 & LSTRASP=>YDSIMPHL%LSTRASP, LSTRASPN=>YDSIMPHL%LSTRASPN, &
 & RHCRIT1S=>YDSIMPHL%RHCRIT1S, LSIMPH=>YDSIMPHL%LSIMPH, &
 & LTRAJPS=>YDSIMPHL%LTRAJPS, RHCRIT2S=>YDSIMPHL%RHCRIT2S, &
 & LNEBCO=>YDPHY%LNEBCO, LNEIGE=>YDPHY%LNEIGE, LNEBN=>YDPHY%LNEBN, &
 & LMPHYS=>YDPHY%LMPHYS, LVDIF=>YDPHY%LVDIF, LCONDWT=>YDPHY%LCONDWT, &
 & LHMTO=>YDPHY%LHMTO, LSTRA=>YDPHY%LSTRA, LSFHYD=>YDPHY%LSFHYD, &
 & LRAY=>YDPHY%LRAY, LCVRA=>YDPHY%LCVRA, LGWD=>YDPHY%LGWD, LCVPP=>YDPHY%LCVPP, &
 & LTHERMO=>YDPHY%LTHERMO, ECMNP=>YDPHY0%ECMNP, GWDCD=>YDPHY0%GWDCD, &
 & GWDSE=>YDPHY0%GWDSE, RHCRIT1=>YDPHY0%RHCRIT1, &
 & RHCRIT2=>YDPHY0%RHCRIT2, XMULAF=>YDPHY2%XMULAF)
!     ------------------------------------------------------------------

!     Note : the call to bgvecs has been moved to su0yomb
!     ------------------------------------------------------------------

!        1.    Initialize level 1 commons.
!              ---------------------------

CALL GSTATS(20,0)

!     ------------------------------------------------------------------

!        3.       REAL OBSERVATIONS
!                 -----------------

WRITE(NULOUT,*) '--- Variational job : setup observations ',&
 & '----------------------------------'  

!       Define time slot
IF((NCONF == 131.AND.NSTOP == 0))    THEN
  MTSLOTNO=1
ENDIF
!        Initialise observation processing for Jo cost-function
IF (LOBS) THEN
  CALL SUOBS(YDGEOMETRY,YDODB,YDJOT)
  CALL SUOBS_LEGACY(YDGEOMETRY,YDEPHY,YDMODEL%YRML_PHY_AER%YREAERLID,YDMODEL%YRML_GCONF,YDPHY2,YDODB)

  CALL OBSLOCS_CREATE(YOBSLOCS,YDGEOMETRY,NACTIM,NOBPROF,NOBPROFG,NOBTOT)

  ! Make the GOM arrays (model-to-observation space interpolation)
  CALL YGOM5%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.FALSE.)
  CALL YGOM%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.TRUE.)

  IF(LTOVSCV) THEN
    CALL CREATE_TOVSCV(YLTCV)
    CALL CREATE_TOVSCV(YLTCV5)
  ENDIF
  CALL SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDRIP,YDVARBC,YLTCV5,YDTCV_BGC)

 ENDIF
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- Variational job : setup initial fields ',&
 & '----------------------------'  

CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YLTCV,YDTCV_BGC)

!     ------------------------------------------------------------------

!        4.       TRAJECTORY FOR LINEARIZATION
!                 ----------------------------

IF(NCONF == 131 .AND. .NOT. (LELAM .AND. JB_STRUCT%CONFIG%LINFLATCALC)) THEN
  WRITE(NULOUT,*) '--- Variational job : setup linearization ',&
   & 'trajectory -----------------------'  

  IF (LOBS) THEN
    LOBSREF=.TRUE.
  ELSE
    LOBSREF=.FALSE.
  ENDIF
  LRFILAF=.FALSE.
  N1POS=0
  IF(.NOT.LECMWF) CALL SUCOS(YDMP,YDMODEL%YRML_GCONF%YRDIMF,YDJOT)

  LPRTTRAJ=.TRUE.
  IF (.NOT. (LELAM .AND. LBACKG .AND. LCHRESINCR))&
     & CALL CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
  LPRTTRAJ=.FALSE.

  LTRAJSAVE=.FALSE.

!       switch off brake for adjoint whatever the setup is

  N1POS=1
  LOBSREF=.FALSE.
  IF(L131TL) THEN
    IF (LDRYTL) THEN
      WRITE(NULOUT,*) ' *** Using dry R in TL/AD model ***'
      ! This is dirty. Constants should never be modified.
      ! To be cleaned when we understand the problem.../FB
      RV=RD
      !RCPV=RCPD   ! to be tested later
    ENDIF
    IF (LECMWF) THEN
      IF (LETRAJP.AND.LSPHLC) THEN
        WRITE(NULOUT,*)&
         & ' LINEAR PHYSICS ACTIVATED ',&
         & ' ==> SIMPLIFIED VERTICAL DIFFUSION SET TO FALSE '  
      ENDIF

      IF (LETRAJP) THEN
        LEPHYS=.TRUE.
        LAGPHY=.TRUE.
        LSPHLC=.FALSE.
        
        IF (LERADSW2 .AND. NSW > 2) THEN
!       use only 2 spectral intervals for linearized sw
          WRITE(NULOUT,*) 'USING 2 SPEC.INTERVALS FOR LINEARIZED SW'
          NSW=2
          CALL SUSWN(YDERAD,NTSW,NSW)
          CALL SUCLOPN(YDERAD,NTSW,NSW,NFLEVG)
          CALL SUAERSN (NTSW, NSW)
        ENDIF
      ENDIF

    ELSE
      LMPHYS=.FALSE.
      LCVPP=.FALSE.
      LTHERMO=.FALSE.
      LVDIF=.FALSE.
      LRAY=.FALSE.
      LGWD=.FALSE.
      LCVRA=.FALSE.
      LSTRA=.FALSE.
      LSFHYD=.FALSE.
      LNEBCO=.FALSE.
      LNEBN=.FALSE.
      LNEIGE=.FALSE.
      LHMTO=.FALSE.

      IF (LTRAJPS) THEN
        LSIMPH=.TRUE.
        LNEIGE=.TRUE.
        LSPHLC=.FALSE.
        ECMNP=7000._JPRB
        GWDCD=6._JPRB
        GWDSE=3.5E-03_JPRB
        XMULAF=0.0_JPRB
       IF(LSTRASP) LCONDWT=.FALSE.
       IF(LSTRASPN) THEN
         LCONDWT=.TRUE.
         RHCRIT1=RHCRIT1S
         RHCRIT2=RHCRIT2S
       ENDIF

      ELSE
        LSPHLC=.TRUE.
        LVDFLC=.TRUE.
        LSDRLC=.TRUE.
        LZMCON=.TRUE.
        LKEXP =.TRUE.
      ENDIF
    ENDIF

  ENDIF
  IF(LECMWF.OR.(.NOT.L3DFGAT))THEN
    ! TL and AD models do not support cloud fields. yet.
    CALL DEACT_CLOUD_GFL(YDDIMV,YDMODEL)
  ENDIF
  IF (LENCLD2) THEN
    ! Put perturbation of cloud variables to zero
    GFL(:,:,YA%MP,:) = 0.0_JPRB
    GFL(:,:,YL%MP,:) = 0.0_JPRB
    GFL(:,:,YI%MP,:) = 0.0_JPRB
    GFL(:,:,YR%MP,:) = 0.0_JPRB
    GFL(:,:,YS%MP,:) = 0.0_JPRB
  ENDIF

ENDIF
!     Preconditioner for minimization, etc.

NVCGLPC=0
IF (LMPCGL) THEN
  WRITE(NULOUT,*) '---- Set up Preconditioner Matrix ---'
  CALL PREPPCM(YDGEOMETRY,YDFIELDS,YDMTRAJ%YRGMV5,YDMODEL,YDVARBC,YLTCV,YDTCV_BGC)
ENDIF

!     ------------------------------------------------------------------

!      5.  Do the job
!          ----------

IF (LAVCGL) THEN
  CALL FORECAST_ERROR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,BACKGROUND,TRAJEC(0),YDJOT,YDVARBC,YLTCV5,YDTCV_BGC,YGOM,YGOM5,YDODB)
ELSEIF (LFCOBS) THEN
  WRITE(NULOUT,*) '--- CVA1 call cfcsens2obs 0.0-------------------'
  CALL CFCSENS2OBS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,BACKGROUND,TRAJEC(0),YDJOT,YDVARBC,YLTCV5,YGOM,YGOM5,YLTCV,YDTCV_BGC,YDODB)
ELSEIF (LBGPERT.AND.LELAM) THEN
  CALL BGPERT(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,BACKGROUND,TRAJEC(0),YDVARBC,YDTCV_BGC)
ELSEIF (LCHRESINCR) THEN
  CALL WRCHRES(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,BACKGROUND,TRAJEC(0),YDVARBC)
ELSE
  CALL CVA2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,BACKGROUND,TRAJEC(0),YDJOT,YDVARBC,YLTCV5,YGOM,YLTCV,YDTCV_BGC,YGOM5,YDODB)
ENDIF

IF (LOBS) CALL OBSLOCS_DESTROY(YOBSLOCS)

!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- End of variational job.-------------------'
CALL GSTATS(20,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVA1',1,ZHOOK_HANDLE)
END SUBROUTINE CVA1
