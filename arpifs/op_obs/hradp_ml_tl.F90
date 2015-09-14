SUBROUTINE HRADP_ML_TL(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                     & KDLEN,KLEN,KSET,&
                     & PNVANG,PZEANG,KCOEF,&
                     & PPRESH ,PTF ,PQF,&
                     & PPS ,PTS ,PT2M ,PQ2M ,PCTOP,PCAMT,&
                     & PPRESF5,PPRESH5,PTF5,PQF5,&
                     & PPS5,PTS5,PT2M5,PQ2M5,PCTOP5,PCAMT5,&
 & PO3F,PO3F5,YDGOM)  

!****  HRADP_ML_TL  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP_ML_TL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS
!        IF THE RT INPUT IS ON MODEL LEVELS.

!**   INTERFACE
!     ---------

!        CALL HRADP_ML_TL(...)

!        Where KDLEN   = First dimension (Number of observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              PNVANG  = Nadir viewing angle
!              PZEANG  = Zenith angle
!              KCOEF   = Location of rttov transmittance coeffs, for this sat
!              PPRESF5 = Full-level pressures
!              PPRESH5 = Half-level pressures
!              PTF5    = Model level temperature
!              PQF5    = Model level humidity
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov

!        HRADP_ML_TL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   AUTHOR
!     -------
!     E.Andersson 990104 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann  010622 : Altered call to HSATANG
!     N. Bormann  20071215 : Renamed and revamped for RTTOV-9
!     J. Hague    21-Mar-2011: YDGOM Derived type added
!     V. Guidard  20110824 : Add O3 preparation for MF
!     B. Ruston   28Oct2011: Update Tskin sink variable in ODB
!     J.Hague     02-May-2012: Updated for new_gom
!     A. Geer     28-Feb-2012 Cloud sink protection moved to radtr
!     Antje Inness   Jan 2013 : Introduce option to use MACC ozone in RTTOV
!     H.Lawrence   12-Feb-2014  Bugfix for skintemperature sink variable
!     LF Meunier  14-Apr-2014 : Fix TL of O3 (no impact at ECMWF)
!     LF Meunier  28-Avr-2014 : Remove GOTO
!     LF Meunier  9-May-2014  : Add Full-level pressure and move away O3 interp.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_MOD  , ONLY : TYPE_GOM, GID, GOM_IS_INTERPOLATED
USE YOMCT0   , ONLY : LECMWF
USE YOMSATS  , ONLY : SATGRP_TABLE, TOVSCVX, TOVSCVX5, O3CLRT
USE YOMVAR   , ONLY : LTOVSCV, LCLDSINK, NUPTRA, NSIM4D, NSIM4DL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCOCTP , ONLY : NGTHRB, NSATEM   
USE YOMOBSET , ONLY : MTYPOB
USE YOM_YGFL , ONLY : YGFL
USE TESTVAR_MIX, ONLY : LTESTADJH,LTESTANY
USE ODB_INTERFACE, ONLY: AVIEW

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNVANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZEANG(KDLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCOEF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF(KDLEN,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF(KDLEN,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KDLEN),PCTOP(KDLEN),PCAMT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESF5(KDLEN,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH5(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN),PCTOP5(KDLEN),PCAMT5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3F(KDLEN,0:YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3F5(KDLEN,0:YDDIMV%NFLEVG)
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM

INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,ISERIES
INTEGER(KIND=JPIM) :: ITOV
INTEGER(KIND=JPIM) :: JOBS,IND_GO3,JCHEM

LOGICAL :: LLRAD1C
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "hsatang.intfb.h"
#include "hradp_ml_o3clrt.intfb.h"


! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches

IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM)

!Switch for MACC O3
IND_GO3=-1
IF(NCHEM>0) THEN
  DO JCHEM=1,NCHEM
    IF(YCHEM(JCHEM)%IGRBCODE ==210203) IND_GO3=JCHEM
  ENDDO
ENDIF

IF (KSET >= 0) THEN ! KSET < 0 if called from BGOBS

  IOBSTYPE = MOD(MTYPOB(KSET),100)
  IGRP =MOD(MTYPOB(KSET)/100,100)
  ICDTYP_TOVS = SATGRP_TABLE(IGRP)%CODETYPE
  ISERIES     = SATGRP_TABLE(IGRP)%RTSERIES
  KCOEF       = SATGRP_TABLE(IGRP)%RTCOEF_POS

  LLRAD1C= ICDTYP_TOVS == NGTHRB

!*          1.1   Compute satellite nadir and viewing angles.
  CALL HSATANG(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
             & KDLEN,KLEN,IOBSTYPE,ISERIES,ICDTYP_TOVS,IGRP,PNVANG,PZEANG)

!*          1.2   TOVS control variable, Skin temperature.
  IF(LTOVSCV .AND. LLRAD1C) THEN
  !OCL NOVREC
    DO JOBS = 1,KLEN
      ITOV  = ROBHDR%DATA(JOBS,ROBHDR%MAPTOVSCV_AT_INDEX)
      PTS5(JOBS) = TOVSCVX5(ITOV,1)
      PTS(JOBS)  = TOVSCVX(ITOV,1)
      !*BR Update the Tskin sink variable in ODB
      IF(NSIM4D == NSIM4DL .AND. .NOT. LTESTANY) THEN
        IF(NUPTRA /= NRESUPD) THEN
          SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(NUPTRA+2))=TOVSCVX(ITOV,1)+TOVSCVX5(ITOV,1)
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!*          1.2a   TOVS control variable, cloud sink
  IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN
  !OCL NOVREC
    DO JOBS = 1,KLEN
      ITOV  = ROBHDR%DATA(JOBS,ROBHDR%MAPTOVSCV_AT_INDEX)
        PCTOP5(JOBS)=TOVSCVX5(ITOV,2)
        PCAMT5(JOBS)=TOVSCVX5(ITOV,3)
        PCTOP(JOBS)=TOVSCVX(ITOV,2)
        PCAMT(JOBS)=TOVSCVX(ITOV,3)
!       IF (NUPTRA == NRESUPD-1 .AND. .NOT.LTESTANY) THEN
          ROBSU%DATA(JOBS,ROBSU%CTOPINC_AT_CLOUD_SINK)=TOVSCVX(ITOV,2)+TOVSCVX5(ITOV,2)
          ROBSU%DATA(JOBS,ROBSU%CAMTINC_AT_CLOUD_SINK)=TOVSCVX(ITOV,3)+TOVSCVX5(ITOV,3)
!       ENDIF
    ENDDO
  ENDIF

ELSE ! When called from BGOBS, we don't want to compute angles and to deal
     ! with sink variables

  IOBSTYPE = NSATEM

ENDIF

!*          1.3   Replace ozone with climatology, if not avalable as
!                 model field.
IF(.NOT.GOM_IS_INTERPOLATED(YDGOM,GID%O3,IOBSTYPE).AND.(IND_GO3==-1)) THEN
  IF (LECMWF) THEN
    CALL ABOR1('HRADP_ML_TL: No ozone and internal RTTOV interpolation not implemented')
  ELSE
    CALL HRADP_ML_O3CLRT(KLEN, NFLEVG, PPRESF5(1:KLEN,1:NFLEVG), &
                       & PO3F5(1:KLEN,1:NFLEVG))
    PO3F5(:,0) = O3CLRT(1)
    PO3F = 0.0_JPRB
  ENDIF
ENDIF

!*          1.6   PERFORM THE POST-PROCESSING OF 2M TEMPERATURE AND HUMIDITY.
!                 and surface pressure
!                 WHILE WAITING FOR A MORE POWERFUL PHYSICS:
!                 A)  T2M IS TAKEN EQUAL TO T(NFLEVG): LOWEST MODEL LEVEL,
!                 B) HU2M IS TAKEN EQUAL TO HU(NFLEVG): LOWEST MODEL LEVEL.

PT2M5(1:KLEN)=PTF5(1:KLEN,NFLEVG)
PT2M (1:KLEN)=PTF (1:KLEN,NFLEVG)
PQ2M5(1:KLEN)=PQF5(1:KLEN,NFLEVG)
PQ2M (1:KLEN)=PQF (1:KLEN,NFLEVG)
PPS5(1:KLEN) =PPRESH5(1:KLEN,NFLEVG)
PPS(1:KLEN)  =PPRESH(1:KLEN,NFLEVG)


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',1,ZHOOK_HANDLE)


END SUBROUTINE HRADP_ML_TL
