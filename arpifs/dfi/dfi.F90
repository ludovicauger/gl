SUBROUTINE DFI(YDFIELDS,YDMTRAJ)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDFI   , ONLY : NEDFI    ,NSTDFI   ,NSTDFIA  ,RTDFI    ,RTDFIA   ,LADIFH
USE YOMINI   , ONLY : LINITER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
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
    CALL DFI2(YDFIELDS,YDMTRAJ,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)
  ENDIF

  !  ADFI + DDFI (IDFITYP=4)

  IF (IDFITYP == 4) THEN
    LLDCOR=.TRUE.
    LLDIAB=.FALSE.
    CALL DFI2(YDFIELDS,YDMTRAJ,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)
    LLDIAB=.TRUE.
    CALL DFI2(YDFIELDS,YDMTRAJ,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)
  ENDIF

  !  Modified DFI (IDFITYP=5)

  IF (IDFITYP == 5) CALL DFI2MOD(YDFIELDS,YDMTRAJ,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)

  !  Forward or Backward+Forward DDFI (IDFITYP=6)

  IF (IDFITYP >= 6) THEN
    LLDCOR=.FALSE.
    LLDIAB=.TRUE.
    CALL DFI2(YDFIELDS,YDMTRAJ,IDFITYP,LLDIAB,LLDCOR,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)
  ENDIF

  LINITER=.FALSE.

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DFI',1,ZHOOK_HANDLE)
END SUBROUTINE DFI
