SUBROUTINE GPGW( &
 ! --- INPUT -----------------------------------------------------------------
 & KFLEV,KPROMA,KSTART,KEND,LDGWF, &
 & POROGL,POROGM,PLNPR,PALPH,PUS,PVS, &
 & PT,PDVER,PRNHPPI, &
 ! --- OUTPUT ----------------------------------------------------------------
 & PGWH,PGWF &
 & )

#ifdef DOC
! GPGW - Diagnoses "gw" from the vertical divergence "dver".

! Purpose
! -------
!   Diagnoses "gw" from the vertical divergence "dver".
!   For the finite element vertical discretization (lvertfe=T), "gw" is
!    computed only at full levels (not yet coded currently).
!   For the finite difference vertical discretization (lvertfe=F), "gw" is
!    computed only at both half and full levels.
!   Calculation is done by vertical integration of the formula:
!    dver = - (g pre)/(Rd T prehyd) (d w / d log(prehyd))
!   with the following bottom condition:
!    w_surf = V_surf grad[Phi_s].

!   This routine can be used in a hydrostatic model: in this case
!   the ratio (prehyd/pre) is equal to 1.

! Interface
! ---------
!   * INPUT:
!   KFLEV   - number of levels.
!   KPROMA  - horizontal dimension.
!   KSTART  - start of work.
!   KEND    - end of work.
!   LDGWF   - calculation of "gw" at full layers asked for
!             if finite difference vertical discretization.
!   POROGL  - zonal component of grad[Phi_s].
!   POROGM  - meridian component of grad[Phi_s].
!   PLNPR   - "delta" at full layers (computed in GPXYB).
!   PALPH   - "alpha" at full layers (computed in GPXYB).
!   PUS     - surface U wind.
!   PVS     - surface V wind.
!   PT      - temperature at full layers.
!   PDVER   - vertical divergence "dver" at full layers.
!   PRNHPPI - (prehyd/pre) at full layers.

!   * OUTPUT:
!   PGWH    - g times vertical velocity w at half layers.
!             (computed only if lvertfe=F)
!   PGWF    - g times vertical velocity w at full layers.

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   K. Yessad, Dec 2004 (after GNHSVD2GW)

! Modifications
! -------------
!------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD     
USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VRDETAH
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
LOGICAL           ,INTENT(IN)    :: LDGWF
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRNHPPI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWF(KPROMA,KFLEV) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZGDW(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZGWH(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZGWS(KPROMA)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

#include "verint.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGW',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

!*      1. COMPUTES "gw"
!       ----------------

! * Transform "dver" into "-g.dw"
DO JLEV=1,KFLEV
  DO JROF=KSTART,KEND
    ZGDW(JROF,JLEV)=PDVER(JROF,JLEV)* &
     & RD*PT(JROF,JLEV)*PLNPR(JROF,JLEV)*PRNHPPI(JROF,JLEV)
  ENDDO
ENDDO

! * Compute "gw" at the surface
DO JROF=KSTART,KEND
  ZGWS(JROF)=PUS(JROF)*POROGL(JROF)+PVS(JROF)*POROGM(JROF)
ENDDO

IF (LVERTFE) THEN

  ! * Compute "gw" at full levels.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KEND
      ZGDW(JROF,JLEV)=-ZGDW(JROF,JLEV)*VRDETAH(JLEV)
    ENDDO
  ENDDO

  CALL VERINT(KPROMA,KSTART,KEND,KFLEV,ZGDW,ZGWH,1)

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KEND
      PGWF(JROF,JLEV)=ZGWH(JROF,JLEV-1)+ZGWS(JROF)
    ENDDO
  ENDDO

ELSE

  ! * Compute "gw" at half levels.

  ! determine gw at surface (free slip boundary condition)
  DO JROF=KSTART,KEND
    PGWH(JROF,KFLEV)=ZGWS(JROF)
  ENDDO

  ! transform -g.dw into gw
  DO JLEV=KFLEV,1,-1
    DO JROF=KSTART,KEND
      PGWH(JROF,JLEV-1)=PGWH(JROF,JLEV)+ZGDW(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Compute "gw" at full levels.

  IF (LDGWF) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KEND
        PGWF(JROF,JLEV)=PGWH(JROF,JLEV)+PDVER(JROF,JLEV)* &
         & RD*PT(JROF,JLEV)*PALPH(JROF,JLEV)*PRNHPPI(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF ! test on LVERTFE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGW',1,ZHOOK_HANDLE)

END SUBROUTINE GPGW

