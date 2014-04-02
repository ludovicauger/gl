!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle model configuration for the IFS model

MODULE MODEL_MOD

USE GEOMETRY_MOD, ONLY : GEOMETRY
IMPLICIT NONE
PRIVATE

TYPE, PUBLIC :: MODEL
  TYPE(GEOMETRY) :: GEOM
END TYPE MODEL

PUBLIC :: MODEL_CREATE, MODEL_DELETE, MODEL_INIT, MODEL_STEP, MODEL_STEP_TRAJ, &
 & MODEL_INITTL, MODEL_STEPTL, MODEL_STEPAD, MODEL_INITAD

! ------------------------------------------------------------------------------

CONTAINS

SUBROUTINE MODEL_CREATE(SELF, GEOM, PT)

USE PARKIND1,     ONLY : JPRB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE YOMLUN,       ONLY : NULOUT
USE YOMCT0,       ONLY : NCONF, LR2D !, LOBS
USE YOMDIM,       ONLY : YRDIM
USE YOMLEG,       ONLY : YRCSGLEG
USE YOMGEM,       ONLY : YRGEM
USE YOMLDDH,      ONLY : LSDDH
USE YOMMP0,       ONLY : MY_REGION_NS, MY_REGION_EW
USE YOMMP,        ONLY : YRMP
USE EINT_MOD,     ONLY : YROB
USE YOE_CUCONVCA, ONLY : INI_CUCONVCA
USE GEOMETRY_MOD, ONLY : GEO_SET, GEO_SAVE

IMPLICIT NONE

TYPE(MODEL),     INTENT(INOUT) :: SELF
TYPE(GEOMETRY),  INTENT(INOUT) :: GEOM
REAL(KIND=JPRB), INTENT(IN)    :: PT

CHARACTER (LEN=35) ::  CLINE = '----------------------------------'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sualdyn_ddh.intfb.h"
#include "sualmdh.intfb.h"
#include "sualtdh.intfb.h"
#include "suinterpolator.intfb.h"
#include "sudimf1.intfb.h"
#include "sudimf2.intfb.h"
#include "sugfl.intfb.h"
#include "suafn.intfb.h"
#include "suallo.intfb.h"
#include "sudyn.intfb.h"
#include "sumddh.intfb.h"
#include "sunddh.intfb.h"
#include "suoph.intfb.h"
#include "suphy.intfb.h"
#include "susavtend.intfb.h"
#include "susc2b.intfb.h"
#include "slcset.intfb.h"
#include "sumcclag.intfb.h"
#include "surand1.intfb.h"

ASSOCIATE(NLOENG=>YRGEM%NLOENG, NGPTOT=>YRGEM%NGPTOT, &
 & NDGUXL=>YRDIM%NDGUXL, NDGLG=>YRDIM%NDGLG, NDGSAG=>YRDIM%NDGSAG, &
 & NDLUXG=>YRDIM%NDLUXG, NDGUNG=>YRDIM%NDGUNG, NDGUXG=>YRDIM%NDGUXG, &
 & NDSUR1=>YRDIM%NDSUR1, NDLUNG=>YRDIM%NDLUNG, NDGENL=>YRDIM%NDGENL, &
 & NDGENH=>YRDIM%NDGENH, NDGSAH=>YRDIM%NDGSAH, NDGENG=>YRDIM%NDGENG, &
 & NDGSUR=>YRDIM%NDGSUR, NDLON=>YRDIM%NDLON, NDGSAL=>YRDIM%NDGSAL, &
 & NDLSUR=>YRDIM%NDLSUR, &
 & NPTRFLOFF=>YRMP%NPTRFLOFF, NFRSTLAT=>YRMP%NFRSTLAT, &
 & MYFRSTACTLAT=>YRMP%MYFRSTACTLAT, NONL=>YRMP%NONL, NFRSTLOFF=>YRMP%NFRSTLOFF, &
 & MYLSTACTLAT=>YRMP%MYLSTACTLAT, NSTA=>YRMP%NSTA, &
 & NPTRFRSTLAT=>YRMP%NPTRFRSTLAT, NLSTLAT=>YRMP%NLSTLAT)
IF (LHOOK) CALL DR_HOOK('MODEL_MOD:MODEL_CREATE',0,ZHOOK_HANDLE)

!J---Start--------
write(0,*) "JJJ MODEL_CREATE Start"

SELF%GEOM = GEOM
CALL GEO_SET(GEOM)

!*    Initialize number of fields dimensions (part 2)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 1  ------',CLINE
CALL SUDIMF1

!*    Initialize pointers to save ECMWF physical tendencies
WRITE(NULOUT,*) '------ Set up pointers to save ECMWF physical tendencies ------',CLINE
CALL SUSAVTEND

!*    Set up unified_treatment grid-point fields, from su0yoma:284
WRITE(NULOUT,*) '---- Set up unified_treatment grid-point fields -',CLINE
CALL SUGFL

!*    Initialize vertical interpolator
WRITE(NULOUT,*) '---- Set up vertical interpolator -------',CLINE
CALL SUINTERPOLATOR

!*    Initialize Arpege field names and descriptors, from su0yoma:292
WRITE(NULOUT,*) '--- Set up Arpege file descriptors ',CLINE
CALL SUAFN

!*    Initialize number of fields dimensions (part 2)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 2  ------',CLINE
CALL SUDIMF2

!*    Allocate grid point and spectral arrays, from su0yoma:347
WRITE(NULOUT,*) '------ Set up : array allocations ------',CLINE
CALL SUALLO

!*    Initialize DDH (Horizontal domains diagnostics)
WRITE(NULOUT,*) '------ Set up DDH diagnostics --------',CLINE
CALL SUNDDH ! sets LSDDH to false 

!*    Initialize Dynamics, from su0yomb:569 (necessary for susc2b)
CALL SUDYN(NULOUT)

IF (.NOT.LR2D) THEN
  !*    Initialize Physics
  WRITE(NULOUT,*) '---- Set up model physics -----------',CLINE
  CALL SUPHY(NULOUT)
  !*    Initialize special keys for the climate version 2nd part
  WRITE(NULOUT,*) '---- Set up MCC climate model keys (lagged part) --',CLINE
  CALL SUMCCLAG(NULOUT)
ENDIF

!*    Initialize buffers for gridpoint scanning, part2, from su0yomb:624
WRITE(NULOUT,*) '---- Set up gridpoint scanning, part B ----',CLINE
IF (NCONF /= 901) CALL SUSC2B

!*    Initialize domains and masks for DDH
IF ( LSDDH ) THEN
  CALL SUALMDH

  WRITE(NULOUT,*) '---- Set up DDH diagnostic domains ',CLINE
  CALL SUMDDH

  !*    Memory allocation for cumulated DDH arrays (horizontal domains diags)
  WRITE(NULOUT,*) '---- Set up DDH diags allocation --',CLINE
  CALL SUALTDH

  !*    Memory allocation for dynamical DDH tendencies arrays
  WRITE(NULOUT,*) '---- Set up dynamical DDH arrays allocation --',CLINE
  CALL SUALDYN_DDH
ENDIF

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files : names, FA, FDB --',CLINE
CALL SUOPH

!!IF( LOBS )THEN
!   ideally yrob%nslwide should be computed as a function of nobshor
!   assume nobshor=203 (12 points interp) as this requires the larger halo
  YROB%CVER='OB'
!   NSLWIDE=2 is required for slint and slinttl interpolations
  YROB%NSLWIDE=2
  CALL SLCSET(YROB,MY_REGION_NS,MY_REGION_EW,&
   & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,NDGSAH,NDGENH,&
   & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
   & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
   & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
   & YRCSGLEG%RMU,YRCSGLEG%RSQM2)
! ENDIF

!*    Set up Stochastic Physics
WRITE(NULOUT,*) '--- Set up stochastic physics, SPBS, CABS ',CLINE
CALL INI_CUCONVCA
CALL SURAND1

CALL GEO_SAVE(GEOM)

write(0,*) "JJJ MODEL_CREATE End"
!J------End----------

IF (LHOOK) CALL DR_HOOK('MODEL_MOD:MODEL_CREATE',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE MODEL_CREATE

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_DELETE(SELF)
IMPLICIT NONE
TYPE(MODEL), INTENT(INOUT) :: SELF
END SUBROUTINE MODEL_DELETE

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_STEP(SELF, XX)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMCT0   , ONLY : NCONF   
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP, TDT
USE YOMLUN   , ONLY : NULOUT
!J---Attempt to add Wave model - failed------
! USE YOEWCOU  , ONLY : NSTPW, LWCOU
! USE IOSTREAM_MIX, ONLY : NGRIB_HANDLE_GG  
!J---Wave model addition end------
USE FIELDS_MOD,ONLY : FIELDS, SPEC

IMPLICIT NONE

#include "updtim.intfb.h"
#include "stepo_oops.intfb.h"
#include "spnorm.intfb.h"

TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: XX

CHARACTER*9 :: CC="AAAA00AAA"

! LOGICAL :: LLSTOP, LLSTRC, LLWRRW, LLWRRC, LLWRRE, LLWVTIME
! INTEGER :: JSTEP

write(0,*) "JJJ MODEL_STEP Start: cc,nstep=",cc,nstep
write(NULOUT,*) "JJJ MODEL_STEP Start: cc,nstep=",cc,nstep

CALL FIELDS_SET(XX)

CALL SPNORM(0,ydsp=SPEC)
CALL UPDTIM(NSTEP,TDT,TSTEP,.TRUE.)

CALL STEPO_OOPS(CC,SPEC)

NSTEP=NSTEP+1

!J---Attempt to add Wave model - failed------
! if(nstep==0) NGRIB_HANDLE_GG=1
! write(0,*) "JJJ MODEL_STEP: NSTEP NGRIB_HANDLE_GG",NSTEP,NGRIB_HANDLE_GG
! JSTEP=NSTEP
! LLSTOP=.FALSE.
! LLWRRC=.FALSE.
! LLWVTIME=(MOD(JSTEP,NSTPW) == 0).AND.(NCONF == 1.OR.NCONF == 302)
! IF (LWCOU.AND.LLSTOP) THEN
!   LLSTRC=(MOD(JSTEP-1,NSTPW) == 0).AND.(NCONF == 1.OR.NCONF == 302).AND.LLSTOP &
!    & .AND.JSTEP > NSTPW
! ENDIF
! IF (LLWVTIME) THEN
!   LLWRRW = LWCOU .AND.(LLSTOP .OR. LLWRRC)
!   write(0,*) "JJJ MODEL_STEP Call WVCOUPLE: TSTEP,NSTPW,LLSTOP,LLRRW=",TSTEP,NSTPW,LLSTOP,LLWRRW
!   CALL WVCOUPLE(TSTEP,NSTPW,LLSTOP,LLWRRW)
!   IF (LWCOU .AND. LLWRRW) THEN
!     LLWRRE = .TRUE.
!     LLWRRC = .FALSE.
!   ENDIF
!   LLWRRW =  .FALSE.
! ENDIF
!J---Wave model addition end------

CALL FIELDS_SAVE(XX)

WRITE(0,*) "JJJ MODEL_STEP End"
WRITE(NULOUT,*) "JJJ MODEL_STEP End"

END SUBROUTINE MODEL_STEP

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_INIT(SELF, XX)
USE FIELDS_MOD, ONLY : FIELDS, FIELDS_SET, FIELDS_SAVE
USE YOMCT3, ONLY : NSTEP
IMPLICIT NONE
TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: XX

LOGICAL :: LFIRST=.TRUE.
CHARACTER (LEN = 35) :: CLINE = '----------------------------------'

write(0,*) "JJJ MODEL_INIT Start, NSTEP=",NSTEP

NSTEP=0

write(0,*) "JJJ MODEL_INIT End, NSTEP=",NSTEP

END SUBROUTINE MODEL_INIT
! ------------------------------------------------------------------------------

SUBROUTINE MODEL_STEP_TRAJ(SELF, XX, TRAJ)
USE FIELDS_MOD, ONLY : FIELDS
USE MTRAJ_MOD, ONLY : MTRAJ
IMPLICIT NONE

TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: XX
TYPE(MTRAJ), INTENT(INOUT) :: TRAJ

END SUBROUTINE MODEL_STEP_TRAJ

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_INITTL(SELF, DX, TRAJ)
USE FIELDS_MOD, ONLY : FIELDS
USE MTRAJ_MOD, ONLY : MTRAJ
IMPLICIT NONE
TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: DX
TYPE(MTRAJ), INTENT(IN) :: TRAJ
END SUBROUTINE MODEL_INITTL

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_STEPTL(SELF, DX, TRAJ)
USE FIELDS_MOD, ONLY : FIELDS
USE MTRAJ_MOD, ONLY : MTRAJ
IMPLICIT NONE
TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: DX
TYPE(MTRAJ), INTENT(IN) :: TRAJ
END SUBROUTINE MODEL_STEPTL

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_INITAD(SELF, DX, TRAJ)
USE FIELDS_MOD, ONLY : FIELDS
USE MTRAJ_MOD, ONLY : MTRAJ
IMPLICIT NONE
TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: DX
TYPE(MTRAJ), INTENT(IN) :: TRAJ
END SUBROUTINE MODEL_INITAD

! ------------------------------------------------------------------------------

SUBROUTINE MODEL_STEPAD(SELF, DX, TRAJ)
USE FIELDS_MOD, ONLY : FIELDS
USE MTRAJ_MOD, ONLY : MTRAJ
IMPLICIT NONE
TYPE(MODEL), INTENT(IN) :: SELF
TYPE(FIELDS), INTENT(INOUT) :: DX
TYPE(MTRAJ), INTENT(IN) :: TRAJ
END SUBROUTINE MODEL_STEPAD

! ------------------------------------------------------------------------------

END MODULE MODEL_MOD
