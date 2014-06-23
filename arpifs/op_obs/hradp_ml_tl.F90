SUBROUTINE HRADP_ML_TL(KDLEN,KLEN,KSET,&
 & PNVANG,PZEANG,KCOEF,&
 & PPRESH ,PTF ,PQF, &
 & PPS ,PTS ,PT2M ,PQ2M ,PCTOP,PCAMT,&
 & PPRESH5,PTF5,PQF5, &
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
!              PPRESH5 = Half-level pressures
!              PPRESF5 = Full-level pressures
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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE GOM_MOD  , ONLY : TYPE_GOM, GID, GOM_IS_INTERPOLATED
USE YOMCT0   , ONLY : LECMWF
USE YOMDIMV  , ONLY : YRDIMV
USE SATS_MIX , ONLY : NLSAT
USE YOMSATS  , ONLY : SATGRP_TABLE, TOVSCVX, TOVSCVX5, O3CLRT, RADPRE  
USE YOMVAR   , ONLY : LTOVSCV, LCLDSINK, NUPTRA, NSIM4D, NSIM4DL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCOCTP , ONLY : NGTHRB, NSATEM   
USE YOMOBSET , ONLY : MTYPOB
USE YOM_YGFL , ONLY : YGFL
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNVANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZEANG(KDLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCOEF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KDLEN),PCTOP(KDLEN),PCAMT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN),PCTOP5(KDLEN),PCAMT5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ2M5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3F(KDLEN,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO3F5(KDLEN,0:YRDIMV%NFLEVG)
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM

INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,ISERIES
INTEGER(KIND=JPIM) :: ITOV
INTEGER(KIND=JPIM) :: JOBS, JLEV, JLEV2, JLEVTOP,JGRG,IND_GO3,JCHEM

LOGICAL :: LLRAD1C
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "hsatang.intfb.h"

#include "openmp_obs.h"

! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NCHEM=>YGFL%NCHEM, YGRG=>YGFL%YGRG, NGRG=>YGFL%NGRG, YCHEM=>YGFL%YCHEM)
IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',0,ZHOOK_HANDLE)
IOBSTYPE = NSATEM ! Used when called from BGOBS
IF(KSET < 0) GOTO 4 ! Call from BGOBS

IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP =MOD(MTYPOB(KSET)/100,100)
ICDTYP_TOVS = SATGRP_TABLE(IGRP)%codetype
ISERIES     = SATGRP_TABLE(IGRP)%rtseries
KCOEF       = SATGRP_TABLE(IGRP)%rtcoef_pos

LLRAD1C= ICDTYP_TOVS == NGTHRB

!Switch for MACC O3
IND_GO3=-1
IF(NGRG > 0 ) THEN
  DO JGRG=1,NGRG
    IF(TRIM(YGRG(JGRG)%CNAME) =='GO3') IND_GO3=JGRG
  ENDDO
ELSEIF(NCHEM>0) THEN
  DO JCHEM=1,NCHEM
    IF(YCHEM(JCHEM)%IGRBCODE ==210203) IND_GO3=JCHEM
  ENDDO
ENDIF

!*          1.1   Compute satellite nadir and viewing angles.
CALL HSATANG(KDLEN,KLEN,IOBSTYPE,ISERIES,ICDTYP_TOVS,IGRP,PNVANG,PZEANG)

!*          1.2   TOVS control variable, Skin temperature.
IF(LTOVSCV .AND. LLRAD1C) THEN
!OCL NOVREC
  DO JOBS = 1,KLEN
    ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
    PTS5(JOBS) = TOVSCVX5(ITOV,1)
    PTS(JOBS)  = TOVSCVX(ITOV,1)
    !*BR Update the Tskin sink variable in ODB
    IF(NSIM4D == NSIM4DL) THEN
      IF(NUPTRA /= NRESUPD) THEN
        SATHDR(JOBS,MDB_SKINTEMP_AT_RADIANCE(NUPTRA+2))=TOVSCVX(ITOV,1)+TOVSCVX5(ITOV,1)
      ENDIF
    ENDIF
  ENDDO
ENDIF

!*          1.2a   TOVS control variable, cloud sink
IF(LTOVSCV .AND. LLRAD1C .AND. LCLDSINK) THEN

!OCL NOVREC
  DO JOBS = 1,KLEN
    ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
      PCTOP5(JOBS)=TOVSCVX5(ITOV,2)
      PCAMT5(JOBS)=TOVSCVX5(ITOV,3)
      PCTOP(JOBS)=TOVSCVX(ITOV,2)
      PCAMT(JOBS)=TOVSCVX(ITOV,3)
!     IF (NUPTRA == NRESUPD-1) THEN
      ROBSU(JOBS,MDB_CTOPINC_AT_CLOUD_SINK)=TOVSCVX(ITOV,2)+TOVSCVX5(ITOV,2)
      ROBSU(JOBS,MDB_CAMTINC_AT_CLOUD_SINK)=TOVSCVX(ITOV,3)+TOVSCVX5(ITOV,3)
!     ENDIF
  ENDDO
ENDIF


!*          1.3   Replace ozone with climatology, if not avalable as
!                 model field.
4 CONTINUE
IF(.NOT.GOM_IS_INTERPOLATED(YDGOM,GID%O3,IOBSTYPE).AND.(IND_GO3==-1)) THEN
  IF (LECMWF) THEN
    CALL ABOR1('HRADP_ML_TL: No ozone and internal RTTOV interpolation not implemented')
  ELSE
    DO JOBS = 1,KLEN
      PO3F5(JOBS,0) = O3CLRT(1)
      DO JLEV = 1, NFLEVG
        IF (PPRESH5(JOBS,JLEV) <= RADPRE(1)) THEN
          PO3F5(JOBS,JLEV) = O3CLRT(1)
        ELSEIF (PPRESH5(JOBS,JLEV) > RADPRE(NLSAT)) THEN
          PO3F5(JOBS,JLEV) = O3CLRT(NLSAT)
        ELSE
          JLEVTOP=1
          DO JLEV2=NLSAT,2,-1
            IF (PPRESH5(JOBS,JLEV) > RADPRE(JLEV2)) THEN
              JLEVTOP=JLEV2
              EXIT
            ENDIF
          ENDDO
          PO3F5(JOBS,JLEV) = 0.5*(O3CLRT(JLEVTOP) + O3CLRT(JLEVTOP+1))
        ENDIF
      ENDDO
    ENDDO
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


IF (LHOOK) CALL DR_HOOK('HRADP_ML_TL',1,ZHOOK_HANDLE)
END ASSOCIATE

#include "openmp_obs_undef.h"

END SUBROUTINE HRADP_ML_TL
