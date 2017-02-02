SUBROUTINE CVA1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,YDODB)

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
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : LAVCGL, L3DFGAT, LFCOBS, LMPCGL, &
                    & LCHRESINCR, LBGPERT
USE YOMVCGL  , ONLY : NVCGLPC
USE YOMCT0   , ONLY : NCONF, LOBS, LOBSREF, LECMWF, LELAM, LBACKG
USE YOMDIMO  , ONLY : NOBTOT, NACTIM, NOBPROF, NOBPROFG
USE YOMRIP   , ONLY : YRRIP
USE YOMCT1   , ONLY : N1POS    ,LRFILAF
USE YOMLUN   , ONLY : NULOUT
USE YOMECTAB , ONLY : YECVAR, MTSLOTNO
USE YOMCMA   , ONLY : LECFIO
USE YOEPHY   , ONLY : YREPHY
USE YOPHLC   , ONLY : YRPHLC
USE YOPHNC   , ONLY : YRPHNC
USE YOMVRTL  , ONLY : L131TL, LDRYTL, LOBSTL
USE YOMPHY   , ONLY : YRPHY
USE YOMPHY0  , ONLY : YRPHY0
USE YOMPHY2  , ONLY : YRPHY2
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOMCST   , ONLY : RV, RD
USE YOERAD   , ONLY : YRERAD
USE YOM_YGFL , ONLY : YGFL
USE TRAJECTORY_MOD,ONLY : LTRAJSAVE, LPRTTRAJ
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE YOMSPJB  , ONLY : BACKGROUND
USE YOMTRAJ  , ONLY : TRAJEC
USE YOMLOCS, ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD, ONLY : DBASE
USE YOMJG    , ONLY : JB_STRUCT
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to CNT
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB

TYPE(CLASS_SUPERGOM) :: YGOM
TYPE(CLASS_SUPERGOM) :: YGOM5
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
#include "suobsb.intfb.h"
#include "suswn.intfb.h"
#include "cfcsens2obs.intfb.h"
#include "preppcm.intfb.h"
#include "bgpert.intfb.h"
#include "wrchres.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CVA1',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5,&
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(YA=>YGFL%YA, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LAGPHY=>YREPHY%LAGPHY, LEPHYS=>YREPHY%LEPHYS, &
 & NSW=>YRERAD%NSW, NTSW=>YRERAD%NTSW, &
 & GFL=>YDGFL%GFL, &
 & LKEXP=>YRPHLC%LKEXP, LSDRLC=>YRPHLC%LSDRLC, LSPHLC=>YRPHLC%LSPHLC, &
 & LVDFLC=>YRPHLC%LVDFLC, LZMCON=>YRPHLC%LZMCON, &
 & LENCLD2=>YRPHNC%LENCLD2, LERADSW2=>YRPHNC%LERADSW2, &
 & LETRAJP=>YRPHNC%LETRAJP, NSTOP=>YRRIP%NSTOP, &
 & LSTRASP=>YRSIMPHL%LSTRASP, LSTRASPN=>YRSIMPHL%LSTRASPN, &
 & RHCRIT1S=>YRSIMPHL%RHCRIT1S, LSIMPH=>YRSIMPHL%LSIMPH, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS, RHCRIT2S=>YRSIMPHL%RHCRIT2S, &
 & LNEBCO=>YRPHY%LNEBCO, LNEIGE=>YRPHY%LNEIGE, LNEBN=>YRPHY%LNEBN, &
 & LMPHYS=>YRPHY%LMPHYS, LVDIF=>YRPHY%LVDIF, LCONDWT=>YRPHY%LCONDWT, &
 & LHMTO=>YRPHY%LHMTO, LSTRA=>YRPHY%LSTRA, LSFHYD=>YRPHY%LSFHYD, &
 & LRAY=>YRPHY%LRAY, LCVRA=>YRPHY%LCVRA, LGWD=>YRPHY%LGWD, LCVPP=>YRPHY%LCVPP, &
 & LTHERMO=>YRPHY%LTHERMO, ECMNP=>YRPHY0%ECMNP, GWDCD=>YRPHY0%GWDCD, &
 & GWDSE=>YRPHY0%GWDSE, RHCRIT1=>YRPHY0%RHCRIT1, &
 & RHCRIT2=>YRPHY0%RHCRIT2, XMULAF=>YRPHY2%XMULAF)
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
  CALL SUOBS(YDGEOMETRY,YDODB)

  CALL OBSLOCS_CREATE(YOBSLOCS,YDGEOMETRY,NACTIM,NOBPROF,NOBPROFG,NOBTOT)

  ! Make the GOM arrays (model-to-observation space interpolation)
  IF (LECFIO) THEN
    CALL YGOM5%CREATE(YDGEOMETRY,YOBSLOCS,.FALSE.) ! TL (Min) setup everything, traj
    CALL YGOM%CREATE(YDGEOMETRY,YOBSLOCS,.TRUE.)   ! TL (Min) setup partial, TL/AD
  ENDIF

  CALL SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
ENDIF
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- Variational job : setup initial fields ',&
 & '----------------------------'  

CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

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
  IF(.NOT.LECMWF) CALL SUCOS(YDMP)

  LPRTTRAJ=.TRUE.
  IF (.NOT. (LELAM .AND. LBACKG .AND. LCHRESINCR)) &
     & CALL CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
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
          CALL SUSWN   (NTSW, NSW)
          CALL SUCLOPN (NTSW, NSW,NFLEVG)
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
    CALL DEACT_CLOUD_GFL(YDDIMV)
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
  CALL PREPPCM(YDGEOMETRY,YDFIELDS,YDMTRAJ%YRGMV5,YDVARBC)
ENDIF

!     ------------------------------------------------------------------

!      5.  Do the job
!          ----------

IF (LAVCGL) THEN
  CALL FORECAST_ERROR(YDGEOMETRY,YDFIELDS,YDMTRAJ,BACKGROUND,TRAJEC(0),YDVARBC,YGOM,YGOM5,YDODB)
ELSEIF (LFCOBS) THEN
  WRITE(NULOUT,*) '--- CVA1 call cfcsens2obs 0.0-------------------'
  CALL CFCSENS2OBS(YDGEOMETRY,YDFIELDS,YDMTRAJ,BACKGROUND,TRAJEC(0),YDVARBC,YGOM,YGOM5,YDODB)
ELSEIF (LBGPERT.and.LELAM) THEN
  CALL BGPERT(YDGEOMETRY, YDFIELDS, YDMTRAJ, BACKGROUND, TRAJEC(0), YDVARBC)
ELSEIF (LCHRESINCR) THEN
  CALL WRCHRES(YDGEOMETRY,YDFIELDS,YDMTRAJ,BACKGROUND,TRAJEC(0),YDVARBC)
ELSE
  CALL CVA2(YDGEOMETRY,YDFIELDS,YDMTRAJ,BACKGROUND,TRAJEC(0),YDVARBC,YGOM,YGOM5,YDODB)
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
