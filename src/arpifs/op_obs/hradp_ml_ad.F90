SUBROUTINE HRADP_ML_AD(YDGP5,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                     & KDLEN,KSET,KOBSTYPE,KGROUP,&
                     & PPRESH ,PTF ,PQF,&
                     & PPS ,PTS ,PT2M ,PQ2M ,PCTOP , PCAMT)

!****  HRADP_ML_AD  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP_ML_AD PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS
!        IF THE RT INPUT IS ON MODEL LEVELS.

!        Where KDLEN   = First dimension (Number of observations)
!              KSET    = Number (numero) of the obs set to be treated
!              PTF5    = Model level temperature

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     N. Bormann  20071215 : Renamed and revamped for RTTOV-9
!     J. Hague    21-Mar-2011: YDGOM Derived type added
!     V. Guidard  20110824 : Enable AD without model O3 for MF
!     A. Geer     28-May-2012 : GOM rewrite
!     Antje Inness   Jan 2013 : Introduce option to use MACC ozone in RTTOV
!     LF Meunier  28-Avr-2014 : Remove GOTO
!     A. Geer     12-Oct-2015   Encapsulate observation sets
!     A. Geer     27-Oct-2015   Remove global model variable access (YDDIMV, YGFL)
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_MOD  , ONLY : GOM_MISSING_VALUE
USE YOMCT0   , ONLY : LECMWF
USE YOMSATS  , ONLY : SATGRP_TABLE, TOVSCVX
USE YOMVAR   , ONLY : LTOVSCV, LCLDSINK
USE YOMCOCTP , ONLY : NGTHRB   
USE ODB_INTERFACE, ONLY: AVIEW
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

IMPLICIT NONE

TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET, KOBSTYPE, KGROUP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPRESH(KDLEN,0:YDGP5%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF(KDLEN,YDGP5%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQF(KDLEN,YDGP5%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KDLEN),PCTOP(KDLEN),PCAMT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ2M(KDLEN) 

INTEGER(KIND=JPIM) :: ICDTYP_TOVS
INTEGER(KIND=JPIM) :: JOBS,JCHEM
INTEGER(KIND=JPIM) :: ITOV

LOGICAL :: LLFAIL,LLRAD1C
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"


! ---------------------------------------------------------------------
!*          1.1   Initiate, set switches

IF (LHOOK) CALL DR_HOOK('HRADP_ML_AD',0,ZHOOK_HANDLE)

ICDTYP_TOVS=SATGRP_TABLE(KGROUP)%CODETYPE

LLRAD1C= ICDTYP_TOVS == NGTHRB
LLFAIL=.FALSE.

!*          1.6   Perform the post-processing of 2M temperature and humidity
!                 and surface pressure

PTF(1:KDLEN,YDGP5%NFLEVG) = PTF(1:KDLEN,YDGP5%NFLEVG) + PT2M(1:KDLEN)
PQF(1:KDLEN,YDGP5%NFLEVG) = PQF(1:KDLEN,YDGP5%NFLEVG) + PQ2M(1:KDLEN)
PPRESH(1:KDLEN,YDGP5%NFLEVG) = PPRESH(1:KDLEN,YDGP5%NFLEVG) + PPS(1:KDLEN)

IF(.NOT.(LTOVSCV.AND.LLRAD1C)) THEN
  PTS (1:KDLEN)=0.0_JPRB
ENDIF

IF(KSET >= 0) THEN

!*          1.2   Fill the TOVSCVX array with the grad with respect to Ts

  IF(LTOVSCV .AND. LLRAD1C) THEN
    DO JOBS =1,KDLEN
      ITOV  = ROBHDR%DATA(JOBS,ROBHDR%MAPTOVSCV_AT_INDEX)
      TOVSCVX(ITOV,1)=PTS(JOBS)
      PTS(JOBS)=0.0_JPRB
    ENDDO
  ENDIF

!*          1.2a   Fill the TOVSCVX array with the grad with respect to cloud sink

  IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN
    DO JOBS =1,KDLEN
      ITOV  = ROBHDR%DATA(JOBS,ROBHDR%MAPTOVSCV_AT_INDEX)
        TOVSCVX(ITOV,2)=PCTOP(JOBS)
        TOVSCVX(ITOV,3)=PCAMT(JOBS)
        PCTOP(JOBS)=0.0_JPRB
        PCAMT(JOBS)=0.0_JPRB
    ENDDO
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('HRADP_ML_AD',1,ZHOOK_HANDLE)

END SUBROUTINE HRADP_ML_AD
