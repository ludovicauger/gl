SUBROUTINE SUOBS_LEGACY(YDGEOMETRY,YDEPHY,YDEAERLID,YDML_GCONF,YDPHY2,YDODB)

!**** SUBROUTINE SUOBS_LEGACY - SET-UP OBSERVATION PROCESSING

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------

!        ALL NECESSARY FORMATRS ARE SET FIRST, AND THEN THE READ
!     OF DATA IN MEMORY IS DONE.

!*    EXTERNALS
!     ---------

!        SUOBS_LEGACY IS CALLED BY SUBROUTINE CVA1

!*    EXTERNALS
!     ---------

!        SUANCT        - ANALYSIS NUMERICAL CONSTANTS
!        DEFRUN        - DEFINE RUN CONTROL PARAMETERS
!        SUSCRE0       - SET UP SCREENING
!        SUOBSORT      - SET UP ROBSERVATION SORTING
!        DEPERERR      - DEFINE OBS. PERSISTENCE ERRORS (COH-Lib)
!        PREAMB        - RUN DESCRIPTION
!        IYMD2CD       - YYYYMMDD to Centurey Date (ECLIB)
!        OBATABS       - OBSERVATION TABLES
!        SUSTDO        - SET OBS SDT ERRORS
!        SURAD         - SPECIAL SET UPS FOR TOVS RADIANCES
!        SUERCOOB      - R/S VERTICAL OBSERVATION ERROR CORRELATIONS
!        SETTC         - SYNOP/DRIBU TEMPORAL CORRELATION
!        SUREO3        - Setup bias correction fields for REO3
!        GET_RS_T_BIAS - Get RS T BIAS

!*    MODIFICATIONS
!     -------------
!     N. Bormann 21/09/2001 : Introduce call to SUAMV to set up AMV/SATOBs
!     A. Dethof  24/04/2003 : Introduce call to SUREO3 
!     N. Bormann 23/12/2004 : Introduce call to SULIMB to set up LIMB obs
!     G. Radnoti 20060320   : Introduec SUOBSCOR to set up obs error correlation
!     C. Payan   13/04/2007 : LMKCMARPL becomes a 2D array
!     R. El Khatib 31-Aug-2007 : initialize NVCGLPC
!     K. Scipal  10/04/2008 : Introduce call to ASCATSM_CDFPAR to set up ASCAT soil moisture obs.
!     Tan/Poli   20080812   : Introduce call to SUAEOLUS
!     P. Lopez   06/08/2010 : Introduce call to GBRAD_SETUP (ground-based radars).
!     J. Hague   12/08/2011 : RPAROB1*, NLINTOB1*, YOBB1* ptrs filled in YGOM, YGOM5
!     A, Geer    13/01/2012 : Configurable TL/AD interpolation: NLINTOB1_TLAD
!     A. Geer    23/03/2012 : GOM simplification
!     J Hague    02/05/2012 : Updated for new_gom TL
!     G. De Chiara 22/02/2012:Introduce call to SUSCAT 
!     M. Rennie  13/04/2012 : Remove SUAEOLUS call
!     P. Lopez   17/08/2012 : Introduce call to RAINGG_SETUP (rain gauges).
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     Y.Tremolet 13/10/2014 : Split into SUOBS and SUOBSB
!     P. Lean    17/08/2016 : Add ODB dbase object 
!     A. Geer    28-Dec-2016  Standardised varnos; cleaned useless old CMA setups
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOEAERLID              , ONLY : TEAERLID
USE YOMPHY2                , ONLY : TPHY2
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMDIMO                , ONLY : NACTIM
USE YOMLUN                 , ONLY : NULOUT   
USE YOMCT0                 , ONLY : LCANARI, LSCREEN
USE YOEPHY                 , ONLY : TEPHY
USE YOMRAINGG              , ONLY : RACCPR3
USE YOMECTAB               , ONLY : YECVAR, NTSLVSTST
USE ENKF_MIX               , ONLY : LENKF,NOFFSET_OBS
USE YOMDB
USE DBASE_MOD              , ONLY : DBASE

IMPLICIT NONE

TYPE(GEOMETRY)               ,INTENT(IN)    :: YDGEOMETRY
TYPE(TEAERLID)               ,INTENT(INOUT) :: YDEAERLID
TYPE(TEPHY)                  ,INTENT(INOUT) :: YDEPHY
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT) :: YDML_GCONF
TYPE(TPHY2)                  ,INTENT(INOUT) :: YDPHY2
CLASS(DBASE)                 ,INTENT(INOUT) :: YDODB
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "gbrad_setup.intfb.h"
#include "raingg_setup.intfb.h"

#include "tslvstst.intfb.h"
#include "aerlid_setup.intfb.h"
#include "smos_obsop_setup.intfb.h"
#include "openmp_obs.h"

!     ------------------------------------------------------------------
!*       1.       PRE-SET OBSERVATION PROCESSING
!                 ------------------------------

IF (LHOOK) CALL DR_HOOK('SUOBS_LEGACY',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDSTA=>YDGEOMETRY%YRSTA)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, &
 & NSTART=>YDML_GCONF%YRRIP%NSTART, NSTOP=>YDML_GCONF%YRRIP%NSTOP, TSTEP=>YDML_GCONF%YRRIP%TSTEP, &
 & LEGBRAD=>YDEPHY%LEGBRAD, LERAINGG=>YDEPHY%LERAINGG,LESMOS=>YDEPHY%LESMOS)

 
! BEN - call setup routine for lidar backscattering

IF (.NOT.LCANARI)    CALL AERLID_SETUP(YDEAERLID)


!*          1.16   TIMESLOT VS TIMESTEP (FROM defrun)

NTSLVSTST(:) = -9999
IF (LCANARI) THEN
  YECVAR%NTSLOTNOS=1
  YECVAR%NTSLOTNOE=1
ELSEIF ( NSTOP == 0 ) THEN ! case 3dvar, no need to call tslvstst
  NTSLVSTST(1) = 0
ELSE    ! case 4dvar, call tslvstst to compute ntslvstst
  NTSLVSTST(:) = 0
  IF(LENKF) THEN
    CALL TSLVSTST(NOFFSET_OBS,NSTOP,TSTEP,NACTIM,NTSLVSTST)
  ELSE
    CALL TSLVSTST(NSTART,NSTOP,TSTEP,NACTIM,NTSLVSTST)
  ENDIF
ENDIF


!*       2.9     Set-up for ground-based radars

IF (LEGBRAD) CALL GBRAD_SETUP(YDEPHY,YDPHY2)

!*       2.10     Set-up for rain gauges

IF (LERAINGG) THEN
  CALL RAINGG_SETUP(YDGEOMETRY%YRDIM,YDML_GCONF%YRRIP)
ELSE
  ALLOCATE(RACCPR3(1,1,NGPBLKS))
ENDIF

 ! Setup radiative transfer code for L-band
 IF (LSCREEN) THEN
    IF (LESMOS) THEN
         CALL SMOS_OBSOP_SETUP
         WRITE(NULOUT,*) 'SURAD: setting up CMEM rad transfer'
    ENDIF
 ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUOBS_LEGACY',1,ZHOOK_HANDLE)

END SUBROUTINE SUOBS_LEGACY
