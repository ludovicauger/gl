SUBROUTINE HRETR_AEOLUS(YDODB,YDGP5,YDSET)

!**** *HRETR_AEOLUS* - Generate the Aeolus AUX_MET product, which is an input 
!                      for the Aeolus L2B processor

!     Original version by B.KRZEMINSKI             ECMWF          15/Oct/2010
!     Based on HRETR from CY36R4

!     PURPOSE
!     -------

!     Extract model profiles at Aeolus pseudo-ob geolocations i.e. geolocation 
!     data from predicted ground-track/or L1B data:
!     1.  Open ODB
!     2.  Compute some extra model fields (RH and 10 m wind)
!     3.  Call AEOLUS_GETAMD to write model profiles to ODB
!     4.  Close ODB
!
!**   INTERFACE
!     ---------
!     *CALL* *HRETR_AEOLUS(YDGP5,YDSET)*
!     WHERE YDGP5 = Model profiles at obs locations 
!           YDSET = Information on this set of NDLEN observations 

!        HRETR_AEOLUS is called from TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        PPNEW  - Equivalents of observed values

!**   MODIFICATIONS
!     -------------
!     Blazej Krzeminski 15-Oct-2010: first version, copied from 36r4 HRETR.F90
!     Alan Geer         23-Mar-2011: Preints interface modified
!     J. Hague:         21-Mar-2011: YDGOM Derived type added
!     Alan Geer         13-Jun-2011: Clean gom/gom5 code duplication
!     M. Rennie         03-Jun-2011: Aeolus now codetype NDWLPCD, in obstype NLIDAR
!     M. Rennie         01-Nov-2011: Tidy-up code
!     Alan Geer         26-Mar-2012: GOM modernisation
!     Alan Geer         09-Jun-2015: Pre-OOPS cleaning - introduce GOM_PLUS
!     Peter Lean        21-Aug-2015: Introduce ODB view objects
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     Alan Geer         12-Oct-2015  Encapsulate observation sets
!     C. Payan          15-Dec-2015: Obs operator oopsification
!     M. Rennie         24-Feb-2016: Bugfix for robhdr sql name and update comments
!     ------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG
USE YOMCOCTP , ONLY : NDWLPCD
USE YOMDB
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD, ONLY    : LL
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE OBSOP_SETS, ONLY : TYPE_SET_INFO

IMPLICIT NONE

CLASS(DBASE),     INTENT(INOUT) :: YDODB
TYPE(TYPE_GOM_PLUS) ,INTENT(IN) :: YDGP5
TYPE(TYPE_SET_INFO) ,INTENT(IN) :: YDSET

!   Model RH at observation points
!   Via post-processed interpolation at full-model level pressures
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDGP5%NFLEVG,1) :: ZRHF5 !1 for model rh

!   ZINTHUV :   Interpolation height, for surface wind data
!   ZUV10M5 :   10-m wind
INTEGER(KIND=JPIM), PARAMETER :: IC=1
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,IC) :: ZINTHUV
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,IC,2) :: ZUV10M5 !2 for model u/v

INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICOUNT

! Other local variables
INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,IGRP,&
 & IRET,ITSLOT,ISENSOR_GETDB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE(IFS_DBASE_VIEW)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(LL)              :: WHERE_CONDS
INTEGER(KIND=JPIM)    :: IRC, IX
CHARACTER(LEN=128)    :: CL_ROBHDR_SQL, CL_AUXMET_SQL

#include "getactivedb.func.h"

#include "abortdb.intfb.h"
#include "aeolus_getamd.intfb.h"
#include "ppnew.intfb.h"

!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',0,ZHOOK_HANDLE)

!*    1.   Parameters of this set
ILEN     = YDSET%LNSET
IOBSTYPE = YDSET%OBSTYPE
IGRP     = YDSET%GROUP
ITSLOT   = YDSET%TSLOT

!    Get actual series and satid number

ISENSOR_GETDB = -1

CALL WHERE_CONDS%APPEND('$kset',     REAL(YDSET%ID,JPRD))
CALL WHERE_CONDS%APPEND('$tslot',    REAL(ITSLOT,JPRD))
CALL WHERE_CONDS%APPEND('$obstype',  REAL(IOBSTYPE,JPRD))
CALL WHERE_CONDS%APPEND('$codetype', REAL(NDWLPCD,JPRD))
CALL WHERE_CONDS%APPEND('$sensor',   REAL(ISENSOR_GETDB,JPRD))

CL_ROBHDR_SQL='robhdr'
CL_AUXMET_SQL='sathdr_screen_aeolus_auxmet'

IRC = YDODB%SELECT(TRIM(CL_ROBHDR_SQL), ROBHDR, PARAMS_LL=WHERE_CONDS)
IRC = YDODB%SELECT(TRIM(CL_AUXMET_SQL), SATHDR, PARAMS_LL=WHERE_CONDS)

CALL ROBHDR%SETUP_COL_POINTERS()
CALL SATHDR%SETUP_COL_POINTERS()

IRET = ROBHDR%NROWS

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HRETR_AEOLUS', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*  2. Some steps to get derived model data
! Compute RH and 10-m wind etc

!   Compute relative humidity
ICOUNT(1:ILEN)=YDGP5%NFLEVG
CALL PPNEW(YDGP5,YDGP5%PRESF(:,:,IH),ICOUNT,ZRHF5,CDPAR='H')

!   Compute 10-m wind

!           Compute interpolation heights
!*          Adapt from From HOP3.5   Surface wind data
ZUV10M5(:,:,:) = RMDI
ZINTHUV(:,:) = 10._JPRB*RG

!*          From HOP4.5.2 Surface operators

ICOUNT(1:ILEN)=IC
CALL PPNEW(YDGP5,ZINTHUV,ICOUNT,ZUV10M5,CDPAR='U10')

!  3.  Write the model profile data at Aeolus-pseudo locations to ODB
!  for later use in AUX_MET product generation
CALL AEOLUS_GETAMD(YDGP5%NFLEVG,ROBHDR,SATHDR,&
    & YDGP5,ZRHF5(:,:,1),ZUV10M5(:,1,:),&
    & ILEN,YDGP5%NDLEN)

!*  4.    Say good-bye to ODB

IRET = YDODB%PUT(ROBHDR)
IRET = YDODB%PUT(SATHDR)

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',1,ZHOOK_HANDLE)

END SUBROUTINE HRETR_AEOLUS
