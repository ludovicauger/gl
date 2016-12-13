SUBROUTINE IOPACK(YDGEOMETRY,YDFIELDS,YDGFL5,CDCONF, PTRAJEC)

!**** *IOPACK*  - input/output handling during integration

!     Purpose.
!     --------
!     Write or read the trajectory, write history file ,write out
!     post-processed data or create restart files.

!**   Interface.
!     ----------
!        *CALL* *IOPACK(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      David Dent                         *ECMWF*
!      Original : 88-08-02

!     Modifications.
!     --------------
!      K. YESSAD (10-2002): option lwrtcfou=T: allow to store a temporal
!       average of transmission coefficients.
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-18 Move aladin fullpos computations into stepo.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Seity      11-Jan-2008 add surfex output files (LLS)
!      A.Alias      07-Aug-2009 modify LLA/LLR/LLS for surfex output files ('L'/'Q')
!      K. Yessad: Sep 2010 : simplify organigramme.
!      R. El Khatib : 01-Mar-2012 LFPOS => LECFPOS
!      R. El Khatib 17-Jul-2012 Fullpos move away
!      P.Marguinaud Oct 2013 Move SURFEX IO after model IO
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden  Aug 2016 : Remove use of SPA3
!      R. El Khatib : 23-Aug-2016 lgrbop <=> larpegef
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LARPEGEF, NCONF, LFDBOP, LELAM, LWRTCFOU, LECFPOS
USE YOMRIP   , ONLY : YRRIP
USE YOMCT3   , ONLY : NSTEP
USE YOMVRTL  , ONLY : LTLINT
USE YOMMP0   , ONLY : NOUTTYPE
USE YOMSENS  , ONLY : NJROPT
USE YOMVAR   , ONLY : LTRREF
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to RD801
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL5
CHARACTER(LEN=1)    ,INTENT(IN)    :: CDCONF
TYPE(TRAJ_TYPE), OPTIONAL, INTENT(IN)    :: PTRAJEC
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IOUTTYPE

LOGICAL :: LL801, LLA, LLB, LLFDBOP,&
 & LLI, LLJ, LLL, LLR, LLS, LLT, LLV, LLW 
CHARACTER(LEN=9) :: CLIOPACK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "aro_surf_diagh.h"

#include "abor1.intfb.h"
#include "add3to5.intfb.h"
#include "coptra.intfb.h"
#include "ecoptra.intfb.h"
#include "rd801.intfb.h"
#include "suspe0.intfb.h"
#include "wrmlpp.intfb.h"
#include "wrmlppa.intfb.h"
#include "wrmlpplg.intfb.h"
#include "wrresf.intfb.h"
#include "wrtcfou.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IOPACK',0,ZHOOK_HANDLE)

CLIOPACK='IOPACK<'//CDCONF//'>'
ASSOCIATE(NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & NSTOP=>YRRIP%NSTOP)
!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY.
!              -----------------

CALL GSTATS(11,0)

! 39r1 still unused letters: C,G,H,N,O,P,X
! 40r1 currently unused letters: C,E,G,H,K,M,N,O,P,U,X,Y,Z
IF (.NOT. ANY(SPREAD(CDCONF,1,13)==(/'A','B','D','F','I','J','L','Q','R','S','T','V','W'/))) THEN
  WRITE(0,*) "IOPACK: CDCONF=",CDCONF
  CALL ABOR1(' IOPACK: wrong value for CDCONF ')
ENDIF

LLA  = CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'D'.OR.CDCONF == 'Q'
LLB  = CDCONF == 'B'
LLI  = CDCONF == 'I'
LLJ  = CDCONF == 'J'
LLR  = CDCONF == 'F'.OR.CDCONF == 'R'.OR.CDCONF == 'L'
LLS  = CDCONF == 'S'.OR.CDCONF == 'Q'.OR.CDCONF == 'L'
LLT  = CDCONF == 'T'
LLL  = CDCONF == 'L'
LLV  = CDCONF == 'V'
LLW  = CDCONF == 'W'
LL801=NSTEP == NSTOP.AND.NCONF == 801.AND..NOT.LTLINT

IF(NCONF/100 == 1) THEN
  LLFDBOP=LFDBOP
  LFDBOP=.FALSE.
  IOUTTYPE=NOUTTYPE
  NOUTTYPE=1
ENDIF

IF (LLT) THEN
  CALL COPTRA(CDCONF)
  IF (LELAM) CALL ECOPTRA(YDGEOMETRY%YRDIMV,CDCONF,YDFIELDS%YRSPEC)
ENDIF

!     ------------------------------------------------------------------

!*       2.   READ TRAJECTORY.
!             ----------------

IF (LLT) THEN
! COPTRA doing nothing
  CALL COPTRA(CDCONF)
  IF (LELAM) CALL ECOPTRA(YDGEOMETRY%YRDIMV,CDCONF,YDFIELDS%YRSPEC)
ENDIF

IF(LLB) THEN
  IF (LL801.AND. NJROPT == 1) THEN
    IF (.NOT.LTRREF) THEN
!     COPTRA doing nothing
      CALL COPTRA(CDCONF)
      IF (LELAM) CALL ECOPTRA(YDGEOMETRY%YRDIMV,CDCONF,YDFIELDS%YRSPEC)
    ELSE
      CALL RD801(YDGEOMETRY,YDFIELDS%YRGFL,YDGFL5,YDFIELDS%YRSPEC)
    ENDIF
  ELSE
!   COPTRA doing nothing
    CALL COPTRA(CDCONF)
    IF (LELAM) CALL ECOPTRA(YDGEOMETRY%YRDIMV,CDCONF,YDFIELDS%YRSPEC)
  ENDIF
ENDIF
IF(LLV) THEN
  IF((NCONF == 801).AND.(NJROPT == 1))THEN
    IF(.NOT. LTRREF) THEN
      CALL COPTRA(CDCONF)
      IF (LELAM) THEN
        CALL ECOPTRA(YDGEOMETRY%YRDIMV,CDCONF,YDFIELDS%YRSPEC)
        CALL ADD3TO5(YDGEOMETRY%YRMP,YDFIELDS%YRSPEC)
        CALL SUSPE0(YDGEOMETRY,YDFIELDS%YRSPEC)
        YDFIELDS%YRSPEC%SP2D(1:NFLEVL,1:2)=0.0_JPRB
      ENDIF
    ELSE
      CALL RD801(YDGEOMETRY,YDFIELDS%YRGFL,YDGFL5,YDFIELDS%YRSPEC)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE RESTART FILES
!              -------------------

IF (LLR) THEN
  CALL WRRESF(YDGEOMETRY,YDFIELDS)
ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE MODEL SURFACE DATA.
!              -----------------------

IF (LLS) THEN
   CALL ARO_SURF_DIAGH(YDGEOMETRY,YDFIELDS%YRGFL,YDGFL5,YDFIELDS%YRSURF)
ENDIF

!     ------------------------------------------------------------------

!*       5.    WRITE MODEL LEVEL DATA.
!              -----------------------

IF (LLA) THEN
  IF (LELAM) THEN
    CALL WRMLPPA(YDGEOMETRY,YDFIELDS%YRGFL,YDGFL5,YDFIELDS%YRSURF,CDCONF,YDFIELDS%YRSPEC)  ! Should be also extended by PTRAJEC requred by Tv->T conversion
  ELSE
    CALL WRMLPP(YDGEOMETRY,YDFIELDS%YRGFL,YDGFL5,YDFIELDS%YRSURF,CDCONF, YDFIELDS%YRSPEC, PTRAJEC)
  ENDIF
ENDIF

IF (LLL) THEN
  IF (.NOT.LARPEGEF) THEN
    IF (LECFPOS) THEN
!     CALL WRMLFPL(CDCONF)
      CALL ABOR1('IOPACK : WRMLFPL NO LONGER SUPPORTED')
    ELSE
      CALL WRMLPPLG(YDGEOMETRY,YDFIELDS%YRSURF)
    ENDIF
  ELSE
    CALL ABOR1('IOPACK : CONFIGURATION ''L'' NOT EXPECTED')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       8.    WRITE INCREMENTS
!              -------------------

!IF (LLI) THEN
!  CALL ABOR1('IOPACK : CONFIGURATION ''I'' NOT EXPECTED')
!ENDIF

!     ------------------------------------------------------------------

!*       9.    READ INCREMENTS.
!              ----------------

IF (LLJ) THEN
  CALL ABOR1('IOPACK : CONFIGURATION ''J'' NOT EXPECTED')
ENDIF

!     ------------------------------------------------------------------

IF(NCONF/100 == 1) THEN
  LFDBOP=LLFDBOP
  NOUTTYPE=IOUTTYPE
ENDIF

!     ------------------------------------------------------------------

!*       10.  WRITE DATA FOR SIMPLIFIED RADIATION SCHEME

! * storage in Fourier coefficients.
IF (LWRTCFOU.AND.NSTEP == NSTOP.AND.LLW) THEN
  CALL WRTCFOU(YDGEOMETRY)
  LWRTCFOU=.FALSE.
ENDIF

CALL GSTATS(11,1)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK(CLIOPACK,1,ZHOOK_HANDLE)
END SUBROUTINE IOPACK
