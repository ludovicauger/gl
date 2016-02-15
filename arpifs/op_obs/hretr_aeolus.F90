SUBROUTINE HRETR_AEOLUS(YDGP5,YDSET)

!**** *HRETR_AEOLUS* - Retrievals from Aeolus L2B Processor

!     B.KRZEMINSKI             ECMWF          15/Oct/2010
!     Based on HRETR from CY36R4

!     PURPOSE
!     -------

!     Treats one set of observations and performs the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Convert height vertical coordinates to pressure
!   3. Check contents of observation array, for consistency, or reject
!   4. Aeolus retrievals
!      4.1 Prepare AUXMET data
!      4.2 Compute L2B retrievals
!      4.3 Store retrievals in ODB

!**   INTERFACE
!     ---------
!     *CALL* *HRETR_AEOLUS(KDLEN,KDBDY,KSET)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)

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
!     ------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG
USE YOMCOCTP , ONLY : NDWLPCD
USE YOMDB
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI
USE ODB_INTERFACE, ONLY: AVIEW, WHERE_CONDITION, DBASE
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE OBSOP_SETS, ONLY : TYPE_SET_INFO

IMPLICIT NONE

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

! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE(DBASE)           :: ODB
TYPE(AVIEW)           :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(WHERE_CONDITION) :: WHERE_CONDS
INTEGER(KIND=JPIM)    :: IHANDLE, IRC, IREQ_INDEX, IX
CHARACTER(LEN=20)     :: CL_DBNAME

#include "abortdb.h"
#include "getactivedb.h"
#include "aeolus_getamd.intfb.h"
#include "ppnew.intfb.h"

!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',0,ZHOOK_HANDLE)

!*          1.0   Parameters of this set
ILEN     = YDSET%LNSET
IOBSTYPE = YDSET%OBSTYPE
IGRP     = YDSET%GROUP
ITSLOT   = YDSET%TSLOT

!           1.0.1 Get actual series and satid number

ISENSOR_GETDB = -1

!*          1.0.2 Initialize ODB

IHANDLE = GETACTIVEDB()
DO IX=1,JPMAXSIMDB
    IF(NHANDLEDB(IX) == IHANDLE) IREQ_INDEX = IX
ENDDO
CL_DBNAME = TRIM(COPENDB(IREQ_INDEX))

CALL ODB%INITIALIZE()
IRC = ODB%USE_EXISTING_DBHANDLE(IHANDLE,CL_DBNAME,"w")

WHERE_CONDS%POOLNO = -1
WHERE_CONDS%KSET = YDSET%ID
WHERE_CONDS%TSLOT = ITSLOT
WHERE_CONDS%OBSTYPE = IOBSTYPE
WHERE_CONDS%CODETYPE = NDWLPCD
WHERE_CONDS%SENSOR = ISENSOR_GETDB

CALL ODB%GET_DATA('robhdr_screen', ROBHDR, WHERE_CONDITIONS=WHERE_CONDS)
CALL ODB%GET_DATA('sathdr_screen_aeolus_auxmet', SATHDR, WHERE_CONDITIONS=WHERE_CONDS)

CALL ROBHDR%COMPATIBILITY_MODE()
CALL SATHDR%COMPATIBILITY_MODE()

IRET = ROBHDR%NROWS

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HRETR_AEOLUS', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.2.4 Aeolus Level-2B processing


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

! Load arrays into odb
CALL AEOLUS_GETAMD(YDGP5%NFLEVG,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
    & YDGP5,ZRHF5(:,:,1),ZUV10M5(:,1,:),&
    & ILEN,YDGP5%NDLEN)

!*         14.2    Say good-bye to ODB

IRET = ODB%PUT_DATA(ROBHDR)
IRET = ODB%PUT_DATA(SATHDR)

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',1,ZHOOK_HANDLE)

END SUBROUTINE HRETR_AEOLUS
