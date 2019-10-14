SUBROUTINE HRADP_ML_TL(YDGP5,YDTCV5,YDGP_TL,YDTCV_TL,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                     & KDLEN,KSET,KOBSTYPE,KGROUP,KCOEF,&
                     & PPS ,PTS ,PT2M ,PQ2M ,PCTOP,PCAMT,&
                     & PPS5,PTS5,PT2M5,PQ2M5,PCTOP5,PCAMT5,&
                     & PO3F,PO3F5)  

!****  HRADP_ML_TL  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP_ML_TL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS
!        IF THE RT INPUT IS ON MODEL LEVELS.

!**   INTERFACE
!     ---------

!        Where KDLEN   = First dimension (Number of observations)
!              KSET    = Number (numero) of the obs set to be treated
!              KCOEF   = Location of rttov transmittance coeffs, for this sat
!              PPRESF5 = Full-level pressures
!              PPRESH5 = Half-level pressures
!              PTF5    = Model level temperature
!              PQF5    = Model level humidity
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov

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
!     A. Geer     27-Oct-2015  Remove access to global model variables like YGFL
!     A. Geer     04-Aug-2016  Cleaning in context of OOPS refactoring
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE YOMSATS  , ONLY : SATGRP_TABLE, O3CLRT
USE YOMVAR   , ONLY : LTOVSCV, LCLDSINK, NUPTRA, NSIM4D, NSIM4DL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCOCTP , ONLY : NGTHRB
USE TOVSCV_MOD,ONLY : TOVSCV
USE TESTVAR_MIX, ONLY : LTESTANY
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

IMPLICIT NONE

TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE(TOVSCV),        INTENT(IN)  :: YDTCV5    ! TOVS control variable
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP_TL
TYPE(TOVSCV),        INTENT(IN)  :: YDTCV_TL    ! TOVS control variable
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE,KGROUP
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCOEF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KDLEN),PCTOP(KDLEN),PCAMT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN),PCTOP5(KDLEN),PCAMT5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3F(KDLEN,YDGP5%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3F5(KDLEN,YDGP5%NFLEVG)

INTEGER(KIND=JPIM) :: ICDTYP_TOVS,ISERIES
INTEGER(KIND=JPIM) :: ITOV
INTEGER(KIND=JPIM) :: JOBS,JCHEM
INTEGER(KIND=JPIM) :: IDX_SKINTEMP_1
LOGICAL :: LLGO3

LOGICAL :: LLRAD1C
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "hradp_ml_o3clrt.intfb.h"


! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches

IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',0,ZHOOK_HANDLE)

!Check for MACC O3
LLGO3=.FALSE.
DO JCHEM=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JCHEM) == 210203) LLGO3=.TRUE.
ENDDO

IF (KSET >= 0) THEN 

! KSET < 0 if called from BGOBS
! When called from BGOBS, we don't want to compute angles and to deal
! with sink variables. AJGDB Note: in bgobs set KOBSTYPE to NSATEM

  ICDTYP_TOVS = SATGRP_TABLE(KGROUP)%CODETYPE
  ISERIES     = SATGRP_TABLE(KGROUP)%RTSERIES
  KCOEF       = SATGRP_TABLE(KGROUP)%RTCOEF_POS

  LLRAD1C= ICDTYP_TOVS == NGTHRB

!*          1.2   TOVS control variable, Skin temperature.
  IF(LTOVSCV .AND. LLRAD1C) THEN

  IDX_SKINTEMP_1 = SATHDR%GET_COLUMN_INDEX("skintemp_1@radiance")

  !OCL NOVREC
    DO JOBS = 1,KDLEN
      ITOV  = ROBHDR%INDEX%MAPTOVSCV(JOBS)
      PTS5(JOBS) = YDTCV5%TOVSCVX(ITOV,1)
      PTS(JOBS)  = YDTCV_TL%TOVSCVX(ITOV,1)
      !*BR Update the Tskin sink variable in ODB
      IF(NSIM4D == NSIM4DL .AND. .NOT. LTESTANY) THEN
        IF(NUPTRA /= NRESUPD) THEN
          SATHDR%DATA(JOBS,IDX_SKINTEMP_1+(NUPTRA+1))=YDTCV_TL%TOVSCVX(ITOV,1)+YDTCV5%TOVSCVX(ITOV,1)
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!*          1.2a   TOVS control variable, cloud sink
  IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN
  !OCL NOVREC
    DO JOBS = 1,KDLEN
      ITOV  = ROBHDR%INDEX%MAPTOVSCV(JOBS)
        PCTOP5(JOBS)=YDTCV5%TOVSCVX(ITOV,2)
        PCAMT5(JOBS)=YDTCV5%TOVSCVX(ITOV,3)
        PCTOP(JOBS)=YDTCV_TL%TOVSCVX(ITOV,2)
        PCAMT(JOBS)=YDTCV_TL%TOVSCVX(ITOV,3)
!       IF (NUPTRA == NRESUPD-1 .AND. .NOT.LTESTANY) THEN
          ROBSU%CLOUD_SINK%CTOPINC(JOBS)=YDTCV_TL%TOVSCVX(ITOV,2)+YDTCV5%TOVSCVX(ITOV,2)
          ROBSU%CLOUD_SINK%CAMTINC(JOBS)=YDTCV_TL%TOVSCVX(ITOV,3)+YDTCV5%TOVSCVX(ITOV,3)
!       ENDIF
    ENDDO
  ENDIF

ENDIF

!*          1.3   Replace ozone with climatology, if not avalable as
!                 model field.
IF(ANY(PO3F5(:,1) == YDGP5%MISSING_VALUE) .AND..NOT.LLGO3) THEN
  IF (LECMWF) THEN
    CALL ABOR1('HRADP_ML_TL: No ozone and internal RTTOV interpolation not implemented')
  ELSE
    DO JOBS=1, KDLEN
      CALL HRADP_ML_O3CLRT(YDGP5%NFLEVG, YDGP5%PRESF(JOBS,1:YDGP5%NFLEVG,IH), &
                       & PO3F5(JOBS,1:YDGP5%NFLEVG))
    ENDDO
    !PO3F5(:,0) = O3CLRT(1)
    PO3F = 0.0_JPRB
  ENDIF
ENDIF

!*          1.6   PERFORM THE POST-PROCESSING OF 2M TEMPERATURE AND HUMIDITY.
!                 and surface pressure
!                 WHILE WAITING FOR A MORE POWERFUL PHYSICS:
!                 A)  T2M IS TAKEN EQUAL TO T(YDGP5%NFLEVG): LOWEST MODEL LEVEL,
!                 B) HU2M IS TAKEN EQUAL TO HU(YDGP5%NFLEVG): LOWEST MODEL LEVEL.

PT2M5(1:KDLEN)=YDGP5%TF(1:KDLEN,YDGP5%NFLEVG,IH)
PT2M (1:KDLEN)=YDGP_TL%TF(1:KDLEN,YDGP5%NFLEVG,IH)
PQ2M5(1:KDLEN)=YDGP5%QF(1:KDLEN,YDGP5%NFLEVG,IH)
PQ2M (1:KDLEN)=YDGP_TL%QF(1:KDLEN,YDGP5%NFLEVG,IH)
PPS5(1:KDLEN) =YDGP5%PRESH(1:KDLEN,YDGP5%NFLEVG,IH)
PPS(1:KDLEN)  =YDGP_TL%PRESH(1:KDLEN,YDGP5%NFLEVG,IH)

IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',1,ZHOOK_HANDLE)
END SUBROUTINE HRADP_ML_TL
