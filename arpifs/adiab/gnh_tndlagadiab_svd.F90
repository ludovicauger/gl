!OCL  NOEVAL
SUBROUTINE GNH_TNDLAGADIAB_SVD( &
 ! --- INPUT -----------------------------------------------------------------
 & KFLEV,KPROMA,KSTART,KPROF, &
 & PUF,PVF,PUH,PVH,PRDPHI,PGWHL,PGWHM,PDVER,PDIV,P3DIVG,PTNDGWH, &
 ! --- OUTPUT ----------------------------------------------------------------
 & PTNDVD &
 & )  

USE YOMCVER  , ONLY : LVERTFE
USE YOMDYNA  , ONLY : NVDVAR
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

#ifdef DOC
!**** *GNH_TNDLAGADIAB_SVD* - Computation of the adiabatic contribution of
!                             [D (svd) / Dt] in the NH model.
!                             "svd" is the vertical divergence variable.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (svd) / Dt] in the NH model
!     at full levels.
!     For svd=d4 (NVDVAR=4) the lagrangian tendency currently computed
!     is [D (dver) / Dt]_adiab (and not [D (dqua) / Dt]_adiab).

!     For svd=dver, expression of this tendency is:
!      [D (dver) / Dt]_adiab =
!       dver (D-D3)
!       - [pre/(Rd T)] [ d [ [D (gw) / Dt]_adiab ] / d prehyd ]
!       + [pre/(Rd T)] grad(gw).[ d V / d prehyd ]
!     which can be rewritten:
!      [D (dver) / Dt]_adiab =
!       dver (D-D3)
!       - [pre/(Rd T prehyd)] [ d [ [D (gw) / Dt]_adiab ] / d log(prehyd) ]
!       + [pre/(Rd T prehyd)] grad(gw).[ d V / d log(prehyd) ]

!**   Interface.
!     ----------
!        *CALL* *GNH_TNDLAGADIAB_SVD(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KFLEV     : number of levels.
!           KPROMA    : horizontal dimension.
!           KSTART    : start of work.
!           KPROF     : working length.
!           PUF       : U-wind at full levels.
!           PVF       : V-wind at full levels.
!           PUH       : U-wind at half levels.
!           PVH       : V-wind at half levels.
!           PRDPHI    : term "pre / (Rd T prehyd delta)" at full levels.
!           PGWHL     : zonal comp. of grad(gw) at half levels.
!           PGWHM     : merid comp. of grad(gw) at half levels.
!           PDVER     : vertical divergence "dver" at full levels.
!           PDIV      : horizontal divergence at full levels.
!           P3DIVG    : total divergence D3 at full levels.
!           PTNDGWH   : tendency [D (gw) / Dt]_adiab at half levels.

!         * OUTPUT:
!           PTNDVD    : tendency [D (svd) / Dt]_adiab at full levels.

!         Remark: input data PUF to PTNDGWH are at time t.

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
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHL(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGWH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDVD(KPROMA,KFLEV)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZLVGW

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_SVD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF [D (svd) / Dt]_adiab
!              -----------------------------------

IF (LVERTFE) THEN
  ! In this case the input data [D (gw) / Dt]_adiab is computed at full levels
  ! and the way to obtain [ d [ [D (gw) / Dt]_adiab ] / d prehyd ] at full
  ! levels from [D (gw) / Dt]_adiab at full levels remains to be defined.
  ! The same remark also stands for
  ! ZLVGW=[pre/(Rd T)] grad(gw).[ d V / d prehyd ]
  ! because only the full level winds and the full level grad(gw) have to be
  ! used in this case.
  ! Not yet coded currently.
  CALL ABOR1(' GNH_TNDLAGADIAB_SVD: LVERTFE=T not yet coded')
ENDIF

IF (NVDVAR == 3 .OR. NVDVAR == 4) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZLVGW=((PUH(JROF,JLEV)-PUF(JROF,JLEV))*PGWHL(JROF,JLEV)&
       & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PGWHM(JROF,JLEV)&
       & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PGWHL(JROF,JLEV-1)&
       & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PGWHM(JROF,JLEV-1)&
       & )*PRDPHI(JROF,JLEV)
      PTNDVD(JROF,JLEV)=PDVER(JROF,JLEV)*(PDIV(JROF,JLEV)-P3DIVG(JROF,JLEV)) &
        & -PRDPHI(JROF,JLEV)*(PTNDGWH(JROF,JLEV)-PTNDGWH(JROF,JLEV-1))+ZLVGW
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_SVD',1,ZHOOK_HANDLE)
END SUBROUTINE GNH_TNDLAGADIAB_SVD
