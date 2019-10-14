SUBROUTINE DFI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDTCV,YDJOT,YDGOM5,YDODB)

!**** *DFI*  - Controls integration for digital filter initialization
!                on highest level

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON HIGHEST LEVEL

!**   Interface.
!     ----------
!        *CALL* *DFI

!        Explicit arguments : None
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      Gabor Radnoti GMAP/MICECO
!      Original : 92-12-24

!     Modifications.
!     --------------
!      M.Hamrud   01-Oct-2003 CY28 Cleaning
!      K.Yessad : Sep 2010 : simplify organigramme.
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      F.Suzat    apr2018  YDGOM5 by argument  
!     ------------------------------------------------------------------

USE TYPE_MODEL   ,ONLY : MODEL
USE GEOMETRY_MOD ,ONLY : GEOMETRY
USE FIELDS_MOD   ,ONLY : FIELDS
USE MTRAJ_MOD    ,ONLY : MTRAJ
USE PARKIND1     ,ONLY : JPIM     ,JPRB
USE YOMHOOK      ,ONLY : LHOOK,   DR_HOOK
USE JO_TABLE_MOD ,ONLY : JO_TABLE
USE YOMDFI       ,ONLY : NEDFI    ,NSTDFI   ,NSTDFIA  ,RTDFI    ,RTDFIA   ,LADIFH
USE YOMINI       ,ONLY : LINITER
USE VARBC_CLASS  ,ONLY : CLASS_VARBC
USE SUPERGOM_CLASS     , ONLY : CLASS_SUPERGOM
USE TOVSCV_MOD   ,ONLY : TOVSCV
USE DBASE_MOD, ONLY : DBASE
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for DFI2->SUSPEC
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM), INTENT(INOUT), OPTIONAL :: YDGOM5
CLASS(DBASE), INTENT(INOUT), OPTIONAL         :: YDODB
TYPE(TOVSCV)     ,INTENT(IN),    OPTIONAL :: YDTCV
TYPE(JO_TABLE)   ,INTENT(INOUT), OPTIONAL :: YDJOT
INTEGER(KIND=JPIM) :: IDFITYP, ISTDFI, ISTDFIA
LOGICAL :: LLDIFH, LLDCOR, LLDIAB
REAL(KIND=JPRB) :: ZSTEP, ZSTEPA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "dfi2.intfb.h"
#include "dfi2mod.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DFI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (NEDFI /= 0) THEN

  !* Set up dummy argument values for DFI2 and DFI2MOD
  !  -------------------------------------------------

  IDFITYP= NEDFI
  ISTDFI = NSTDFI
  ZSTEP  = RTDFI
  ISTDFIA= NSTDFIA
  ZSTEPA = RTDFIA
  LLDIFH = LADIFH

  !* Calls to DFI2 or DFI2MOD
  !  ------------------------

  LINITER=.TRUE.

  !  First 3 DFI options: (IDFITYP=1...3)

  IF (IDFITYP <= 3) THEN
    LLDIAB=.TRUE.
    IF (IDFITYP == 1) LLDIAB=.FALSE.
    LLDCOR=.TRUE.
    IF (IDFITYP == 2) LLDCOR=.FALSE.
    CALL DFI2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH,YDVARBC,YDTCV,YDJOT)
  ENDIF

  !  ADFI + DDFI (IDFITYP=4)

  IF (IDFITYP == 4) THEN
    LLDCOR=.TRUE.
    LLDIAB=.FALSE.
    CALL DFI2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH,YDVARBC,YDTCV,YDJOT)
    LLDIAB=.TRUE.
    CALL DFI2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH,YDVARBC,YDTCV,YDJOT)
  ENDIF

  !  Modified DFI (IDFITYP=5)

  IF (IDFITYP == 5) CALL DFI2MOD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH,YDVARBC,YDTCV)

  !  Forward or Backward+Forward DDFI (IDFITYP=6)

  IF (IDFITYP >= 6) THEN
    LLDCOR=.FALSE.
    LLDIAB=.TRUE.
    CALL DFI2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH,YDVARBC,YDTCV,YDJOT,YDGOM5=YDGOM5,YDODB=YDODB)
  ENDIF

  LINITER=.FALSE.

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DFI',1,ZHOOK_HANDLE)
END SUBROUTINE DFI
