!OCL  NOEVAL
SUBROUTINE GNH_TNDLAGADIAB_GW( &
 ! --- INPUT -----------------------------------------------------------------
 & KFLEV,KPROMA,KSTART,KPROF, &
 & POROGL,POROGM,POROGLM,POROGLL,POROGMM, &
 & PUS,PVS,PTNDUS,PTNDVS, &
 & PDEP,PREF,PREH, &
 ! --- OUTPUT ----------------------------------------------------------------
 & PTNDGWH,PDBBC &
 & )  

!**** *GNH_TNDLAGADIAB_GW* - Computation of the adiabatic contribution of
!                            [D (gw) / Dt] in the NH model.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (gw) / Dt] in the NH model.
!     Upper air and surface [D (gw) / Dt] are computed.

!     Upper air [D (gw) / Dt]:
!      [D (gw) / Dt]_adiab = g**2 ( (d pre/ d prehyd) - 1 )

!     Surface [D (gw) / Dt]:
!      a temporal derivation of the lower boundary condition
!      [gw]_surf = V_surf grad[Phi_surf]
!      is done; that yields:
!      [D [gw]_surf / Dt]_adiab = [D V_surf / Dt] grad[Phi_surf]
!                                 + V_surf . [V_surf . grad[grad[Phi_surf]]]

!     For the finite difference vertical discretisation, the upper air
!      [D (gw) / Dt] is computed at half levels.

!     For the finite element vertical discretisation, the upper air
!      [D (gw) / Dt] is computed at full levels.

!**   Interface.
!     ----------
!        *CALL* *GNH_TNDLAGADIAB_GW(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KFLEV     : number of levels.
!           KPROMA    : horizontal dimension.
!           KSTART    : start of work.
!           KPROF     : working length.
!           POROGL    : zonal comp. of grad(surf orography).
!           POROGM    : merid comp. of grad(surf orography).
!           POROGLM   : -I
!           POROGLL   :  I- second order derivatives of "surf orography".
!           POROGMM   : -I
!           PUS       : surface U wind.
!           PVS       : surface V wind.
!           PTNDUS    : [DU/Dt]_surf.
!           PTNDVS    : [DV/Dt]_surf.
!           PDEP      : (pre - prehyd) at full levels.
!           PREF      : "prehyd" at full levels.
!           PREH      : "prehyd" at half levels.

!         * OUTPUT:
!           PTNDGWH   : [D (gw) / Dt]_adiab at half levels.
!           PDBBC     : (1/g**2) [D (gw)_surf / Dt]_adiab.

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See documentations Arpege about the NH model.

!     Author.
!     -------
!        K. YESSAD (after routine GNHPDVD).

!     Modifications.
!     --------------
!        Original : 08-Dec-2004
!     ------------------------------------------------------------------

USE YOMCST   , ONLY : RG
USE YOMDYNA  , ONLY : LGWADV
USE YOMCVER  , ONLY : LVERTFE
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDUS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDVS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEP(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGWH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC(KPROMA)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZRG2,ZJACOB,ZACUGF,ZACVGF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_GW',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF UPPER AIR [D (gw) / Dt]_adiab
!              --------------------------------------------

ZRG2=RG*RG

IF (LVERTFE) THEN
  ! In this case [D (gw) / Dt]_adiab must be computed at full levels
  ! and the surface boundary condition must appear somewhere.
  ! Not yet coded currently.
  CALL ABOR1(' GNH_TNDLAGADIAB_GW: LVERTFE=T not yet coded')
ENDIF

! * Half levels 1 to nflevg-1.
DO JLEV=1,KFLEV-1
  DO JROF=KSTART,KPROF
    PTNDGWH(JROF,JLEV)=ZRG2* &
     & (PDEP(JROF,JLEV+1)-PDEP(JROF,JLEV))/(PREF(JROF,JLEV+1)-PREF(JROF,JLEV))
  ENDDO
ENDDO

! * Top of the model.
!   [d (pre-prehyd) / d prehyd]_[l=1] is computed by
!   [ (pre-prehyd)_[l=1] ]/[prehyd_[l=1] - prehyd_[top]]
!   and (pre-prehyd)_[top] is assumed to be equal to zero.
DO JROF=KSTART,KPROF
  PTNDGWH(JROF,0)=ZRG2*PDEP(JROF,1)/(PREF(JROF,1)-PREH(JROF,0))
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF [D [gw]_surf / Dt]_adiab
!              ---------------------------------------

IF (.NOT.LGWADV) THEN
  DO JROF=KSTART,KPROF
    ZJACOB=POROGLL(JROF)*PUS(JROF)*PUS(JROF) &
     & + POROGMM(JROF)*PVS(JROF)*PVS(JROF) &
     & + 2.0_JPRB*POROGLM(JROF)*PUS(JROF)*PVS(JROF)
    ZACUGF=PTNDUS(JROF)*POROGL(JROF)
    ZACVGF=PTNDVS(JROF)*POROGM(JROF)
    PTNDGWH(JROF,KFLEV)=ZACUGF+ZACVGF+ZJACOB
    PDBBC(JROF)=-ZACUGF-ZACVGF-ZJACOB
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_GW',1,ZHOOK_HANDLE)
END SUBROUTINE GNH_TNDLAGADIAB_GW
