SUBROUTINE HOP(YDGP5,YDODB,YDJOT,YDVARBC,YDTCV5,YDSET,PHOFX,PBIAS,PNDBIAS,YDPHY,YDGP_TL,&
             & YDGP_AD,YDTCV_TL,YDTCV_AD,PHOFX_FLAT,NOTVAR,YDHOP_RESULTS)

!**** *HOP* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, UPPERAIR, SURFACEO and SATEM

!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : Layer-mean operator for AMV/SATOBs  
!     A. Dethof       02/07/02 : Disable layer check for PWC from ozone bufr
!     D. Dee          03/10/22 : Variational bias correction
!     E. Andersson    04/11/02 : Introduce ground-based GPS
!     S. Healy        04/10/27 : Add call for GPSRO operator 
!     C. Payan        04/06/23 : use of MDBALT for fixing land/sea flag for AMV
!     P.Burton        14/10/04 : Added YDSET%ID arg to radtrb
!     A. Benedetti    05/03/31 : Add AEROSOL OPTICAL DEPTH dummy operator  
!     N. Bormann      04/12/23 : Call RTLIMB for limb rad.; RARAD becomes LIMB 
!        Y.Tremolet    18-Feb-2005 Jo for active data only in twin experiment
!     A. Benedetti    05/08/15 : AEROSOL OPTICAL DEPTH operator
!     C. Payan        05/02/22 : land/sea value in MDBALT for AMV and SCATT
!     Y. Bouteloup    05/01/13 : Introduction of cloud condensate liquid and ice
!                                  in the call to ppobsap (like ppobsa)
!     A. Dethof       20-Feb-06: USe of averaging kernels for reo3 data
!     T. Auligne      05/12/09 : Added nadir viewing angle in VarBC and special
!                                  handling of RMDI
!     S. Healy        05/12/08 : 2d operator for GPSRO
!     N. Bormann      05/12/08 : 2d operator for limb radiances
!     T. Auligne      10/01/07 : old scan correction no longer added to VarBC
!     R. El Khatib & NEC 01-Aug-2006 Vectorization
!     D. Tan          07/03/02 : Add HLoS wind, azimuth retrieved from Aux(1)@body
!     P. Poli         07/03/07 : Extra outputs for GPSRO obs operator at MF
!     K. Scipal       08/04/10 : introduced scat soil moisture (#4.5.12)
!     P. Bauer        08/01/03 : Add Envisat MERIS TCWV
!     N. Bormann      07/11/15 : RTTOV-9
!     V. Guidard      07/08/16 : Modify Call RADTR (after A. Collard)
!     R. Engelen      08/10/22 : Add prior profile to reo3 averaging kernel and 
!                                  generalize AK to GEMS
!     A. Geer         08/09/01 : Rainy radiance assimilation  
!     Y.Tremolet     29-May-2008 Print Jo table by bins
!     H. Hersbach     04/07/08 : Add ocean current and wave Charnock
!     D. Dee          10-Oct-2008 generalise VarBC
!     D. Dee          10-Oct-2008 generalise VarBC
!     P. Bauer        23/01/09 : Add VarBC for TCWV
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Benedetti    09/03/11 : Add AEROSOL REFLECTANCE OPERATOR (AER_REFL_OP)
!     D. Li         05-Dec-2008: Add mode-based VarBC in control variable 
!     A. Inness     19-Aug-2009: Add Varbc for CHEM
!     A.Inness    13-Oct-2009: Include apriori profile for CHEM
!     A.Inness    18-Nov-2009: Averaging kernel operator for MOPITT v4.
!     A. Geer       03-Dec-2008 Solar hour VarBC predictor for TMI
!     V. Guidard    2009/02/24 : CO2-slicing for AIRS  
!     A. Geer       10-Jun-2009 VarBC statistics by channel; All-sky flags change
!     H. Hersbach     04/12/09 : 10-m neutral wind
!     N. Bormann     09/10/09: Boxcar average for AMVs
!     A. Fouilloux   31/03/10: use new codetype for MERIS data
!     J. Munoz Sabater Apr-2010: Add SMOS to store bg departures
!     V. Guidard    02-Mar-2010: Clean up AIRS Neural Network
!     E. Wattrelot  2010/05/25 : Modify PHOFX if value below the radar's noise
!     A. Geer        26-Jul-2010 Separate varbc bias and histogram computation
!     A. Geer       21-Sep-2010: VarBC more flexible, separate all-sky block
!     P. Lopez      07-Oct-2010: Added ground-based radar precipitation composites
!     A. Geer       23-Mar-2011: FG bias correction archived universally 
!     A. Benedetti 23-Aug-2010  : Add LIDAR BACKSCATTERING operator for aerosol (AER_LIDSIMOP)
!     M. Rennie     21-Mar-2011: Use azimuth@sat rather than aux@body for Aeolus
!     P. Poli       03-Mar-2011 VarBC for surface observations (Ps and APD/ZTD)
!     J. Hague      21-Mar-2011: YDGOM Derived type added
!     N. Bormann    08-Mar-2011: RTTOV-10
!     V. Guidard    24-Aug-2011: Modify call to HRADP_ML
!     M. Rennie     03-Jun-2011: Changed DWL from NPILOT to NLIDAR
!     N. Bormann    20-Jul-2011: Update IFS/RTTOV interface
!     A.Inness      22-Sep-2011: Add new observation type (ISAC)
!     A. Geer       14-Dec-2011  All-sky runs here rather than in physics (CALLPAR)
!     A. Geer       30-Mar-2012  GOM modernisation
!     M. Rennie     17-Apr-2012  Write out Aeolus L2C info
!     A. Geer       09-Jul-2012  Reintroduce multipoint ("2D") GOM capability
!     A. Mary       23-Jul-2012: Add PREINTUV (moved from obshor)
!     P. Marguinaud 07-Nov-2012: Fix array bounds
!     A. Geer       13-Nov-2012  Increased GOM privacy (access methods) 
!     P. de Rosnay  24-oct-2012  Fix low values of SM first guess to fix ASCAT SM FG_depar
!     N. Bormann    19-Feb-2013  Screening for clear-sky MW-radiances
!     S. Massart    31-Oct-2012  Add new observation type (TANSO/ACOS)
!     A.Inness      02-Jan-2013: Call Averaging kernel operator for MOPITT v5.
!     A. Inness     09-Jan-2013  Add CHEM fields
!     P. Lopez      04-Feb-2013  Added rain gauge data (RAINGG)
!     R. Engelen/A. Geer 18-Mar-2014 Introduced global call to varbc_accum_stats
!     C. Lupu       19 Nov 2014 Updates to sensors and platform lists from rttov_consts
!     H. Lawrence   16 Jan 2014 Add variable AMSU-A observation errors 
!     A. Geer       16 Apr 2015 Pre-OOPS cleaning and restructuring
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer       27 Jul 2015 More OOPS cleaning: YDVARBC, extracted obsop_composition
!     P. Lean       21 Aug 2015 Introduce new ODB view objects
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer       02-Oct-2015 Conventional data removed and obsop_conv created; other obsops too.
!     A. Geer       08-Oct-2015 Move out all "non-HOP" things like departure and Jo calculation
!     T. Montmerle  20 Oct 2015 New versions of HOPTL and HOPAD based on A. Geer's new HOP
!     A. Geer       08-Dec-2015 Combine TL and adjoint into an all-purpose HOP
!     P. Lean       19 Sep 2015 Make use of new odb interface features
!     A. Geer       11-Apr-2016 Improved results output for hop_driver offline test harness + its TL
!     P. Lean       14 Apr 2016 Further updates to odb interface and argument list cleaning
!     N. Bormann     1 Aug 2016 CVarBC
!     F. Suzat       8 Apr 2018 report 43t2 modifs to make canari running again
!     F. Duruisseau 26-sep-2018 Add test with no SATEM for conventional obs (BAYRAD)
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : NUPTRA, LVARBC, MUPTRA, LMONITOR_OBSTATFC
USE YOMCT0   , ONLY : LCANARI, LSCREEN, L_OOPS, LECMWF
USE YOMCST   , ONLY : RG
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCOCTP , ONLY : NTEMP, NSSMI, NAIREP, NGBRAD, NSATEM
USE YOMDB
USE YOMLUN   , ONLY : NULERR 
USE YOMANCS  , ONLY : NMDI, RMDI 
<<<<<<< HEAD
USE TESTVAR_MIX  , ONLY : LGOM_PLUS_DUMP, LHOP_RESULTS
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS,IH,GOM_PLUS_DUMP
USE VARNO_MODULE, ONLY : VARNO
=======
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS,IH
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
>>>>>>> mf-CY46T1_bf.02
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE TOVSCV_MOD,ONLY : TOVSCV
#ifdef __INTEL_COMPILER
USE DBASE_MOD
#else
USE DBASE_MOD, ONLY : DBASE
#endif
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,         ONLY : LL
USE VARBC_PRED, ONLY : TYPE_VARBC_PRED
USE YOEPHY   , ONLY : YREPHY ! AJGDB not OOPS compliant - simplest solution may be just not to check LEGBRAD
USE YOMSATS  , ONLY : SATGRP_TABLE
USE OBSOP_SETS, ONLY : TYPE_SET_INFO
USE YOMHOP_RESULTS, ONLY : THOP_RESULTS

USE YOMPHY   , ONLY : TPHY
!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_GOM_PLUS), INTENT(IN)    :: YDGP5   ! Model trajectory
CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(JO_TABLE),      INTENT(IN)    :: YDJOT   ! Diagnostic Jo-table structure
TYPE(CLASS_VARBC),   INTENT(INOUT) :: YDVARBC ! Access to VarBC
TYPE(TOVSCV),        INTENT(IN)    :: YDTCV5  ! TOVS control variable
TYPE(TYPE_SET_INFO), INTENT(IN)    :: YDSET   ! Information on this set of NDLEN observations
REAL(KIND=JPRB),     INTENT(INOUT) :: PHOFX(YDGP5%NDLEN,YDSET%MXBDY)   ! Obs equivalent (direct/TL/AD)
REAL(KIND=JPRB),     INTENT(INOUT) :: PBIAS(YDGP5%NDLEN,YDSET%MXBDY)   ! Bias correction
REAL(KIND=JPRB),     INTENT(INOUT) :: PNDBIAS(YDGP5%NDLEN,YDSET%MXBDY) ! Normalised departure of bias correction from pre-scribed values (CVarBC)
TYPE(TPHY), INTENT(IN) :: YDPHY
REAL(KIND=JPRB),     INTENT(INOUT), OPTIONAL :: PHOFX_FLAT(:) ! Obs equivalent as contiguous 1D array
INTEGER(KIND=JPIM),  INTENT(IN),    OPTIONAL :: NOTVAR(:,:)    
TYPE(TYPE_GOM_PLUS), INTENT(IN),    OPTIONAL :: YDGP_TL       ! Model pertubation (TL only)
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP_AD       ! Model gradient (adjoint only)
TYPE(TOVSCV),        INTENT(IN),    OPTIONAL :: YDTCV_TL      ! Model pertubation (TL only)
TYPE(TOVSCV),        INTENT(INOUT), OPTIONAL :: YDTCV_AD      ! Model gradient (adjoint only)
TYPE(THOP_RESULTS),  INTENT(INOUT), OPTIONAL :: YDHOP_RESULTS ! For offline test harness use only, basic results

REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZZEANG
REAL(KIND=JPRD), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZVERTP,ZOBSVAL
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: VARNOS_TO_PROCESS
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICMBDY

INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY
INTEGER(KIND=JPIM) :: IBODY,IRET
INTEGER(KIND=JPIM) :: ITSLOT
INTEGER(KIND=JPIM) :: ISENSOR_GETDB
INTEGER(KIND=JPIM) :: IX
INTEGER(KIND=JPIM) :: JOBS,JBODY
INTEGER(KIND=JPIM) :: IDX_HIRES_AT_UPDATE_1
LOGICAL :: LL_MWAVE
TYPE(TYPE_VARBC_PRED) :: YLVARBC_EXTRA_PRED

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IU

TYPE(IFS_DBASE_VIEW)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(LL)              :: WHERE_CONDS
LOGICAL               :: LL_ROBHDR,LL_ROBODY,LL_SATHDR,LL_SATBODY,LL_ROBSU
LOGICAL               :: LLSCREEN
CHARACTER(LEN=128)    :: CL_ROBHDR_SQL,CL_ROBODY_SQL,CL_SATHDR_SQL,CL_SATBODY_SQL,CL_ROBSU_SQL

<<<<<<< HEAD
INTEGER(KIND=JPIM)    :: IHANDLE, IRC, IREQ_INDEX, JVNM, IVARL
CHARACTER(LEN=20)     :: CL_DBNAME
=======
INTEGER(KIND=JPIM)    :: IRC, JVNM, IVARL,IVARNO_INDEX
>>>>>>> mf-CY46T1_bf.02
CHARACTER (LEN = 10)  :: CLV

LOGICAL :: LLTL, LLAD, LLDIRECT, LLFINAL_TRAJ
LOGICAL :: LL_GBRAD, LL_AIREP

!     -------------------------------------------------------------------------

#include "append_num.h"

#include "fcobs.func.h"
#include "getactivedb.func.h"

#include "abortdb.intfb.h"
#include "abor1.intfb.h"
<<<<<<< HEAD
#include "fcobs.func.h"
#include "getactivedb.h"
=======
!#include "calver.intfb.h"
>>>>>>> mf-CY46T1_bf.02
#include "hsatang.intfb.h"
#include "hop_decide_required_sqls.intfb.h"
#include "obsop_rad.intfb.h"
#include "obsop_composition.intfb.h"
#include "obsop_conv.intfb.h"
#include "obsop_radar.intfb.h"
#include "obsop_gpsro.intfb.h"
#include "obsop_limb_rad.intfb.h"
#include "obsop_precip_accum.intfb.h"
#include "obsop_gps_surface.intfb.h"
#include "obsop_varbc.intfb.h"
#include "map_varno_to_nvar.intfb.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP',0,ZHOOK_HANDLE)

LLSCREEN= LSCREEN .AND. .NOT.LMONITOR_OBSTATFC

LLTL=PRESENT(YDGP_TL)
LLAD=PRESENT(YDGP_AD)
LLDIRECT=.NOT.(LLTL.OR.LLAD)

LLFINAL_TRAJ=NUPTRA==MUPTRA.AND.MUPTRA/=0_JPIM !CP LLFINAL_TRAJ no sense in 3DVar (MUPTRA=0 setting)
IF((LSCREEN.OR.LLFINAL_TRAJ).AND.(LLTL.OR.LLAD)) &
  CALL ABOR1('Unexpected options in HOP')

ITSLOT      = YDSET%TSLOT
IOBSTYPE    = YDSET%OBSTYPE
IGRP        = YDSET%GROUP
ICDTYP_TOVS = YDSET%CODETYPE_SAT
ISENSOR_GETDB = YDSET%SENSOR

! Needed only for special VarBC predictors here
LL_AIREP = IOBSTYPE == NAIREP
LL_MWAVE = ICDTYP_TOVS == NSSMI
LL_GBRAD = IOBSTYPE == NGBRAD .AND. YREPHY%LEGBRAD

! Different SQLs are called for different obstype and codetypes;
!  -decide which SQLs need to be run here (code shared with hopad.F90 and hoptl.F90)
CALL HOP_DECIDE_REQUIRED_SQLS(IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB, YDODB%FILENAME,&
    & LL_ROBHDR, LL_ROBODY, LL_SATHDR, LL_SATBODY, LL_ROBSU,&
    & CL_ROBHDR_SQL, CL_ROBODY_SQL, CL_SATHDR_SQL, CL_SATBODY_SQL, CL_ROBSU_SQL)

CALL WHERE_CONDS%APPEND('$kset',     REAL(YDSET%ID,JPRD))

IF (.not.LCANARI) THEN
    CALL WHERE_CONDS%APPEND('$tslot',    REAL(ITSLOT,JPRD))
    CALL WHERE_CONDS%APPEND('$obstype',  REAL(IOBSTYPE,JPRD))
    CALL WHERE_CONDS%APPEND('$codetype', REAL(ICDTYP_TOVS,JPRD))
    CALL WHERE_CONDS%APPEND('$sensor',   REAL(ISENSOR_GETDB,JPRD))
ENDIF

<<<<<<< HEAD
WHERE_CONDS%POOLNO = -1
WHERE_CONDS%KSET = YDSET%ID
IF (LCANARI) THEN
    WHERE_CONDS%TSLOT = -1
    WHERE_CONDS%OBSTYPE = -1
    WHERE_CONDS%CODETYPE = -1
    WHERE_CONDS%SENSOR = -1

    CALL HOP_DECIDE_REQUIRED_SQLS(IOBSTYPE, ICDTYP_TOVS, CL_DBNAME,&
       & LL_ROBHDR, LL_ROBODY, LL_SATHDR, LL_SATBODY, LL_ROBSU,&
       & CL_ROBHDR_SQL, CL_ROBODY_SQL, CL_SATHDR_SQL, CL_SATBODY_SQL, CL_ROBSU_SQL)

   ! Run the required SQLs in ODB and fill the results into ODB view objects
    IF (LL_ROBHDR)  CALL ODB%GET_DATA(TRIM(CL_ROBHDR_SQL),ROBHDR, WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBODY)  CALL ODB%GET_DATA(TRIM(CL_ROBODY_SQL),ROBODY, WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATHDR)  CALL ODB%GET_DATA(TRIM(CL_SATHDR_SQL),SATHDR, WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATBODY) CALL ODB%GET_DATA(TRIM(CL_SATBODY_SQL),SATBODY, WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBSU)   CALL ODB%GET_DATA(TRIM(CL_ROBSU_SQL),ROBSU, WHERE_CONDITIONS=WHERE_CONDS)

ELSE
    WHERE_CONDS%TSLOT = ITSLOT
    WHERE_CONDS%OBSTYPE = IOBSTYPE
    WHERE_CONDS%CODETYPE = ICDTYP_TOVS
    WHERE_CONDS%SENSOR = ISENSOR_GETDB

    ! Different SQLs are called for different obstype and codetypes;
    !  -decide which SQLs need to be run here (code shared with hopad.F90 and hoptl.F90)
    CALL HOP_DECIDE_REQUIRED_SQLS(IOBSTYPE, ICDTYP_TOVS, CL_DBNAME,&
       & LL_ROBHDR, LL_ROBODY, LL_SATHDR, LL_SATBODY, LL_ROBSU,&
       & CL_ROBHDR_SQL, CL_ROBODY_SQL, CL_SATHDR_SQL, CL_SATBODY_SQL, CL_ROBSU_SQL)

    ! Run the required SQLs in ODB and fill the results into ODB view objects
    IF (LL_ROBHDR)  CALL ODB%GET_DATA(TRIM(CL_ROBHDR_SQL),ROBHDR,  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBODY)  CALL ODB%GET_DATA(TRIM(CL_ROBODY_SQL),ROBODY,  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATHDR)  CALL ODB%GET_DATA(TRIM(CL_SATHDR_SQL),SATHDR,  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATBODY) CALL ODB%GET_DATA(TRIM(CL_SATBODY_SQL),SATBODY, WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBSU)   CALL ODB%GET_DATA(TRIM(CL_ROBSU_SQL),ROBSU,   WHERE_CONDITIONS=WHERE_CONDS)
=======
! Run the required SQLs in ODB and fill the results into ODB view objects
IF (LL_ROBHDR)  IRC = YDODB%SELECT(TRIM(CL_ROBHDR_SQL),  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IF (LL_ROBODY)  IRC = YDODB%SELECT(TRIM(CL_ROBODY_SQL),  ROBODY,  PARAMS_LL=WHERE_CONDS)
IF (LL_SATHDR)  IRC = YDODB%SELECT(TRIM(CL_SATHDR_SQL),  SATHDR,  PARAMS_LL=WHERE_CONDS)
IF (LL_SATBODY) IRC = YDODB%SELECT(TRIM(CL_SATBODY_SQL), SATBODY, PARAMS_LL=WHERE_CONDS)
IF (LL_ROBSU)   IRC = YDODB%SELECT(TRIM(CL_ROBSU_SQL),   ROBSU,   PARAMS_LL=WHERE_CONDS)

>>>>>>> mf-CY46T1_bf.02

CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL SATHDR%SETUP_COL_POINTERS()
CALL SATBODY%SETUP_COL_POINTERS()
CALL ROBSU%SETUP_COL_POINTERS()

CALL ROBODY%SETUP_REPORT_INDICES()

IRET = ROBHDR%NROWS

IF (IRET /= YDGP5%NDLEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',YDGP5%NDLEN,', but got =',IRET
  CALL ABORTDB('HOP', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

DO JOBS = 1,YDGP5%NDLEN
  ICMBDY(JOBS)=ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)
ENDDO
IMXBDY=MAXVAL(ICMBDY)

IF(IMXBDY > YDSET%MXBDY) THEN
  WRITE(NULERR,*) 'HOP:IMXBDY > YDSET%MXBDY',IMXBDY,YDSET%MXBDY,YDSET%ID
  CALL ABOR1('HOP:INCONSISTENCY 2')
ENDIF

! Store basic model surface variables in ODB for diagnostic use
IF(LSCREEN) THEN
  DO JOBS= 1, YDGP5%NDLEN
    ROBHDR%MODSURF%OROGRAPHY(JOBS)  = YDGP5%OROG(JOBS,IH)/RG
    ROBHDR%MODSURF%LSM(JOBS)        = YDGP5%LS(JOBS,IH)     
    ROBHDR%MODSURF%TSFC(JOBS)       = YDGP5%TS(JOBS,IH)
    ROBHDR%MODSURF%ALBEDO(JOBS)     = YDGP5%AL(JOBS,IH)
    ROBHDR%MODSURF%SEAICE(JOBS)     = YDGP5%CI(JOBS,IH)
    ROBHDR%MODSURF%SNOW_DEPTH(JOBS) = MIN(YDGP5%SN(JOBS,IH),10._JPRB) !AJGDB should remove min()
    ROBHDR%MODSURF%U10M(JOBS)       = YDGP5%UF(JOBS,YDGP5%NFLEVG,IH)
    ROBHDR%MODSURF%V10M(JOBS)       = YDGP5%VF(JOBS,YDGP5%NFLEVG,IH)
    ROBHDR%MODSURF%WINDSPEED10M(JOBS)&
      & = SQRT(YDGP5%UF(JOBS,YDGP5%NFLEVG,IH)**2 + YDGP5%VF(JOBS,YDGP5%NFLEVG,IH)**2)    
    ROBHDR%MODSURF%T2M(JOBS)        = YDGP5%TF(JOBS,YDGP5%NFLEVG,IH)
  ENDDO
ENDIF

! Extract pressure level at obs location (ZVERTP)
!       and variable number (VARNOS_TO_PROCESS)
VARNOS_TO_PROCESS(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI

<<<<<<< HEAD
CALL ROBODY%FILL_2D_ARRAY(ZVERTP,"vertco_reference_1@body",RMDI=REAL(RMDI,JPRD))
CALL ROBODY%FILL_2D_ARRAY(VARNOS_TO_PROCESS,"varno@body",KMDI=0_JPIM)
CALL ROBODY%FILL_2D_ARRAY(ZOBSVAL,"obsvalue@body",RMDI=REAL(RMDI,JPRD))
WHERE(ZOBSVAL == RMDI) VARNOS_TO_PROCESS = 0

IF(PRESENT(NOTVAR))THEN
  DO JVNM=1,NVNUMAX
    CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
    IF(IVARL/=NMDI)THEN
      IF(NOTVAR(IVARL,IOBSTYPE)==-1)THEN
        WHERE(VARNOS_TO_PROCESS==JVNM) VARNOS_TO_PROCESS=0
      ENDIF
    ENDIF
  ENDDO
=======
CALL ROBODY%FILL_2D(ZVERTP,"vertco_reference_1@body",RMDI=REAL(RMDI,JPRD))
CALL ROBODY%FILL_2D(VARNOS_TO_PROCESS,"varno@body",KMDI=0_JPIM)
CALL ROBODY%FILL_2D(ZOBSVAL,"obsvalue@body",RMDI=REAL(RMDI,JPRD))
WHERE(ZOBSVAL == RMDI) VARNOS_TO_PROCESS = 0

IF (.NOT. LECMWF) THEN
  IF(PRESENT(NOTVAR))THEN
    DO JVNM=1,NVNUMAX
      CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL,IVARNO_INDEX)
      IF(IVARL/=NMDI)THEN
        IF(NOTVAR(IVARL,IOBSTYPE)==-1)THEN
          WHERE(VARNOS_TO_PROCESS==JVNM) VARNOS_TO_PROCESS=0
        ENDIF
      ENDIF
    ENDDO
  ENDIF
ELSE
  !! MAP_VARNO_TO_NVAR was not initialising KVARL, leading to problems
  IF(PRESENT(NOTVAR))THEN
    DO JVNM=1,NVNUMAX
      IF(NOTVAR(JVNM,IOBSTYPE)==-1)THEN
        WHERE(VARNOS_TO_PROCESS==JVNM) VARNOS_TO_PROCESS=0
      ENDIF
    ENDDO
  ENDIF
>>>>>>> mf-CY46T1_bf.02
ENDIF

IF(LLAD) THEN

  ! Expand flat observation equivalents for OOPS (adjoint only)
  IF (PRESENT(PHOFX_FLAT)) THEN
    DO JBODY=1,IMXBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF (JBODY>ICMBDY(JOBS)) CYCLE
        IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
        PHOFX(JOBS,JBODY) = PHOFX_FLAT(IBODY)
      ENDDO
    ENDDO
  ENDIF 
  
  ! Bias correction adjoint
  IF(LVARBC) THEN

    IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAWBT) ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%NVANG,YLVARBC_EXTRA_PRED%SOLZEANG/))
      CALL HSATANG(SATHDR,YDGP5%NDLEN,YDSET%OBSTYPE,YDSET%GROUP,YLVARBC_EXTRA_PRED%VALUE(:,1),ZZEANG)
      DO JOBS = 1,YDGP5%NDLEN
        YLVARBC_EXTRA_PRED%VALUE(JOBS,2) = SATHDR%SAT%SOLAR_ZENITH(JOBS)
      ENDDO

    ELSEIF( LL_AIREP ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%DPDT/))
      DO JOBS = 1,YDGP5%NDLEN
        YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBSU%CONV%FLIGHT_DP_O_DT(JOBS)
      ENDDO

    ELSEIF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LNPRC) .AND. LL_GBRAD ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%PREC_FG,YLVARBC_EXTRA_PRED%PREC_OB/))
      YLVARBC_EXTRA_PRED%VALUE(:,:)=RMDI

      IDX_HIRES_AT_UPDATE_1 = ROBODY%GET_COLUMN_INDEX("hires@update_1")

      DO JBODY=1,ROBODY%MAX_DATUM_PER_REPORT
        DO JOBS = 1,YDGP5%NDLEN
          IF(JBODY > ICMBDY(JOBS)) CYCLE
          IBODY = ROBODY%REPORT_START_ROW(JOBS) + JBODY - 1
          IF(VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%LNPRC) THEN
            IF (ROBODY%BODY%OBSVALUE(IBODY) /= RMDI .AND. &
              & ROBODY%DATA(IBODY,IDX_HIRES_AT_UPDATE_1+NUPTRA) /= RMDI) THEN
              YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBODY%BODY%OBSVALUE(IBODY)&
                & - ROBODY%DATA(IBODY,IDX_HIRES_AT_UPDATE_1+NUPTRA)&
                & - ROBODY%BODY%BIASCORR(IBODY)
            ENDIF
            YLVARBC_EXTRA_PRED%VALUE(JOBS,2)=ROBODY%BODY%OBSVALUE(IBODY)
          ENDIF
        ENDDO
      ENDDO

    ENDIF

    WHERE(PHOFX /= RMDI) PBIAS = PHOFX
    WHERE(PHOFX == RMDI) PBIAS = 0.0_JPRB

    ! Adjoint bias correction (triggered by presence of KSET)
    CALL OBSOP_VARBC(ROBHDR,ROBODY,&
      & YDVARBC,YDGP5,YDSET%MXBDY,PHOFX,YLVARBC_EXTRA_PRED,&
      & LDRSONDE_BODY = (IOBSTYPE==NTEMP) .AND. ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T),&
      & LD_MWAVE=LL_MWAVE,PVERTP=ZVERTP,PBIAS=PBIAS,PNDBIAS=PNDBIAS,KSET=YDSET%ID)

  ENDIF 
ENDIF

! (New) observation operators
! ===========================

! Basic principles:
!   Input  YDGP5 is a gom_plus containing the model state x interpolated to obs locations
!          YDGP_TL (present TL only) is another gom_plus with perturbation around this model state delta(x)
!   In/out  are ODB views 
!   PHOFX is output in nonlinear and TL; input in adjoint 
!   Out     is YDGP_AD (present adjoint only), the gradient of the cost function around state x

! Note for PHOFX: any lower-level operator must allow for the fact that some positions here may be filled by other 
! operators - do not initialise it inside an observation operator, as it is done right here:

IF(LLDIRECT.OR.LLTL) THEN
  ! Preset observation equivalent to missing
  PHOFX(:,:)=RMDI
ENDIF

IF(ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAWBT) .AND. .NOT. LCANARI) THEN

  ! Radiance observations
  CALL OBSOP_RAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
    & YDGP5,YDTCV5,VARNOS_TO_PROCESS,LLSCREEN,LLFINAL_TRAJ,YDSET,PHOFX,YDJOT,YDVARBC,&
    & YLVARBC_EXTRA_PRED,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD,YDTCV_TL=YDTCV_TL,YDTCV_AD=YDTCV_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%REFL) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%DOPP) ) THEN

  CALL OBSOP_RADAR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
     & YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( (ANY(VARNOS_TO_PROCESS(:,:) == VARNO%U)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LOS)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RH)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%FF)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RHLAY)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%PWC)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RR)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%Q)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%Z)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%DZ)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%O3LAY)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SATCL)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%U10M)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SCATU) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T2M)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RH2M)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SCATWS) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%TS)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SFALL)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SOILM)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%PS) ) ) THEN

  ! Conventional observations and satellite retrievals
  CALL OBSOP_CONV(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & LLFINAL_TRAJ,YDPHY,YDSET,PHOFX,YDVARBC,YLVARBC_EXTRA_PRED, &
    & YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%BEND_ANGLE) ) THEN

  ! Radio occultation
  CALL OBSOP_GPSRO(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & YDSET%MXBDY,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LIMB_RADIANCE) ) THEN

  CALL OBSOP_LIMB_RAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LNPRC) ) THEN

!LLL  CALL OBSOP_PRECIP_ACCUM(ROBODY,SATHDR,SATBODY,YDGP5,VARNOS_TO_PROCESS,&
!LLL    & YDSET,PHOFX,YLVARBC_EXTRA_PRED,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)
  CALL OBSOP_PRECIP_ACCUM(ROBHDR,ROBODY,SATHDR,SATBODY,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & YDSET,YREPHY,PHOFX,YLVARBC_EXTRA_PRED,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%APDSS) ) THEN

  CALL OBSOP_GPS_SURFACE(ROBHDR,ROBODY,YDGP5,VARNOS_TO_PROCESS,&
    & LLSCREEN,YDSET%MXBDY,ZVERTP,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%AEROD) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%COD)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RFLTNC).OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%OD)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAO)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LIBKSC).OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM1) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM2) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM3) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM4) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM5) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%GHG1)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%GHG2) ) THEN

  ! Composition observations
  CALL OBSOP_COMPOSITION(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
     & YDGP5,LLSCREEN,LLFINAL_TRAJ,YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF(.NOT.LLAD) THEN

  ! Generic VarBC bias correction 
  PBIAS(:,:)=0.0_JPRB
  PNDBIAS(:,:)=0.0_JPRB
  IF(LVARBC) THEN
  
    CALL OBSOP_VARBC(ROBHDR,ROBODY,&
      & YDVARBC,YDGP5,YDSET%MXBDY,PHOFX,YLVARBC_EXTRA_PRED,&
      & LDRSONDE_BODY = (IOBSTYPE==NTEMP) .AND. ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T),&
      & LD_MWAVE=LL_MWAVE,PVERTP=ZVERTP,PBIAS=PBIAS,PNDBIAS=PNDBIAS,LDTL=LLTL)

  ENDIF

ENDIF

! AJGDB There follow 4 different ways of getting basic output from hop (apart from 
! standard ZHOFX!). Some rationalisation might be in order.
IF(.NOT.LLAD) THEN

  ! Support for HOP_DRIVER external test harness: you can run hop offline, outside IFS, by 
  ! taking just the ODBs and this GOM_PLUS_DUMP as input. The "hop_results" files based on
  ! this output enable you to compare offline to online results. 
  IF(PRESENT(YDHOP_RESULTS)) THEN
    IF(ASSOCIATED(YDHOP_RESULTS%SET)) THEN
      DO JOBS = 1,YDGP5%NDLEN
        DO JBODY=1,IMXBDY
          IF (JBODY>ICMBDY(JOBS)) CYCLE
          IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
          ASSOCIATE(R=>YDHOP_RESULTS%SET(YDSET%ID)%OBS(IBODY))
          R%IOBS   = JOBS
          R%IBODY  = JBODY
          R%ISEQNO = NINT(ROBHDR%HDR%SEQNO(JOBS))
          R%ZVERTCO= ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
          R%IVARNO = NINT(ROBODY%BODY%VARNO(IBODY))
          R%ZOBS   = PHOFX(JOBS,JBODY)
          R%ZBIAS  = PBIAS(JOBS,JBODY)
          END ASSOCIATE
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF(LVARBC .AND. (LLTL .OR. (LLDIRECT .AND. L_OOPS))) THEN
    WHERE(PHOFX /= RMDI) PHOFX = PHOFX + PBIAS
  ENDIF

<<<<<<< HEAD
  IF(LLDIRECT .AND. .NOT.LCANARI) THEN  
=======
  IF(LLDIRECT .AND. .NOT. LCANARI) THEN  
>>>>>>> mf-CY46T1_bf.02

    ! Store bias correction
    DO JBODY=1,ROBODY%MAX_DATUM_PER_REPORT
      DO JOBS = 1,YDGP5%NDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE

        IBODY = ROBODY%REPORT_START_ROW(JOBS) + JBODY - 1

        ! Special case for non-VarBC bias corrected obs
        ! Copy into original biascorr value into biascorr_fg to be used later
        ! In LMONITOR_OBSTATFC overwrting of bias word is usually disallowed,
        ! here it is an exception because of the hack that temporarily replaces biases with zero

        IF((ROBODY%BODY%VARNO(IBODY) == VARNO%PS).OR. &
         & (IOBSTYPE == NTEMP))THEN 
           IF(LSCREEN) ROBODY%BODY%BIASCORR_FG(IBODY) = ROBODY%BODY%BIASCORR(IBODY)
        ELSE
           ! Archive bias correction used in FG
           IF(LSCREEN) ROBODY%BODY%BIASCORR_FG(IBODY) = PBIAS(JOBS,JBODY)
        ENDIF

        IF (.NOT. LMONITOR_OBSTATFC) THEN
          ROBODY%BODY%BIASCORR(IBODY) = PBIAS(JOBS,JBODY)
        ENDIF
        IF (LMONITOR_OBSTATFC) THEN
           IF((ROBODY%BODY%VARNO(IBODY) == VARNO%PS).OR. &
             & (IOBSTYPE == NTEMP))THEN
               ROBODY%BODY%BIASCORR(IBODY) = 0._JPRB
           ENDIF
        ENDIF
      ENDDO
    ENDDO

  ENDIF
  
  ! Flatten observation equivalents for OOPS
  IF (PRESENT(PHOFX_FLAT)) THEN
    DO JBODY=1,IMXBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF (JBODY>ICMBDY(JOBS)) CYCLE
        IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
        PHOFX_FLAT(IBODY)=PHOFX(JOBS,JBODY)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!* Fill ODB arrays
IF(ALLOCATED(ROBHDR%DATA))  IRET = YDODB%PUT(ROBHDR)
IF(ALLOCATED(ROBODY%DATA))  IRET = YDODB%PUT(ROBODY)
IF(ALLOCATED(SATHDR%DATA))  IRET = YDODB%PUT(SATHDR)
IF(ALLOCATED(SATBODY%DATA)) IRET = YDODB%PUT(SATBODY)
IF(ALLOCATED(ROBSU%DATA))   IRET = YDODB%PUT(ROBSU)

CALL WHERE_CONDS%DESTROY()

IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)

END SUBROUTINE HOP
