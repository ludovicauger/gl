SUBROUTINE EDFI1(KDFITYP,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)

#ifdef DOC

!**** *EDFI1*  - Controls integration for digital filter initialization

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON LEVEL 1

!**   Interface.
!     ----------
!        *CALL* *EDFI1(...)*

!        Explicit arguments :
!        --------------------
!        KDFITYP : 1..8: option for type of DFI
!        KSTDFI  : number of diab. DFI integration steps in one direction
!        PSTEP   : diabatic time step for dfi
!        KSTDFIA : number of adiab. DFI integration steps in one direction
!        PSTEPA  : adiabatic time step for dfi
!        LDIFH  : controls horizontal diffusion for adiabatic integrations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!        EDFI2   : next level DFI routine
!        EDFI2MOD:        "              (modified version FOR NEDFI=5)

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO
!       Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 time step as argument ; EINIBACK,EDIACORR,
!                            EINIFIE replaced by ECOPSP and EDIFSP
!        D. Giard : 94-10-18 adiabatic time-step
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        D.Giard, J.Latour : 96-09-20 spectral arrays are no longer arguments 
!        D. Giard : 98-01-29 LDIFH as argument
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDFITYP
INTEGER_M :: KSTDFI
INTEGER_M :: KSTDFIA

!     DUMMY LOGICAL SCALARS
LOGICAL LDIFH

!     DUMMY REAL SCALARS
REAL_B :: PSTEP
REAL_B :: PSTEPA



!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDCOR, LLDIAB

!  First 3 DFI options: (KDFITYP=1...3)

IF (KDFITYP <= 3) THEN
  LLDIAB=.TRUE.
  IF (KDFITYP == 1) LLDIAB=.FALSE.
  LLDCOR=.TRUE.
  IF (KDFITYP == 2) LLDCOR=.FALSE.
  CALL EDFI2(KDFITYP,LLDIAB,LLDCOR,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)
ENDIF

!  ADFI + DDFI (KDFITYP=4)

IF (KDFITYP == 4) THEN
  LLDCOR=.TRUE.
  LLDIAB=.FALSE.
  CALL EDFI2(KDFITYP,LLDIAB,LLDCOR,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)
  LLDIAB=.TRUE.
  CALL EDFI2(KDFITYP,LLDIAB,LLDCOR,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)
ENDIF

!  Modified DFI (KDFITYP=5)

IF (KDFITYP == 5) CALL EDFI2MOD(KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)

!  Forward or Backward+Forward DDFI (KDFITYP=6)

IF (KDFITYP >= 6) THEN
  LLDCOR=.FALSE.
  LLDIAB=.TRUE.
  CALL EDFI2(KDFITYP,LLDIAB,LLDCOR,KSTDFI,PSTEP,KSTDFIA,PSTEPA,LDIFH)
ENDIF

RETURN
END SUBROUTINE EDFI1



