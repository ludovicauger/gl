SUBROUTINE LAHAUR(KPROMA,KPROMNH,KSTART,KPROF,KFPASS,KFLEV,&
 &LDSPQ,LDSPO3,LDSPL,LDSPI,LDADVAMV,LDNHDYN,&
 &KLOSP,PCMSLP0,POROGL,POROGM,PTSUR,PVP00,PRD,PCORDIF,&
 &PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,&
 &PLT0L,PIT0L,PSVT0L,PSPDT0L,PSVDT0L,PSPT0L,&
 &PDIVT0,PVORT0,PTT0M,PQT0M,PO3T0M,&
 &PLT0M,PIT0M,PSVT0M,PSPDT0M,PSVDT0M,PSPT0M,&
 &PXUT0L,PXVT0L,PXTT0L,PXQT0L,PXO3T0L,&
 &PXLT0L,PXIT0L,PXSVT0L,PXSPDT0L,PXSVDT0L,PXSPT0L,&
 &PXUT0M,PXVT0M,PXTT0M,PXQT0M,PXO3T0M,&
 &PXLT0M,PXIT0M,PXSVT0M,PXSPDT0M,PXSVDT0M,PXSPT0M)


#ifdef DOC
!**** *LAHAUR - Semi-Lagrangian scheme: fills SLB2-buffers with horizontal
!               derivatives.

!     Purpose.
!     --------

!     Fills the buffers containing horizontal derivatives for
!     option 'lradvtoro' used in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LAHAUR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA    - horizontal dimension.
!          KPROMNH   - horizontal dimension for NH quantities.
!          KSTART    - first element of work in 'nproma'-arrays.
!          KPROF     - last element of work in 'nproma'-arrays.
!          KFPASS    - number of passive scalars in grid-point space.
!          KFLEV     - number of layers.
!          LDSPQ     - .T. if q is treated as spectral variable.
!          LDSPO3    - .T. if O3 is treated as spectral variable.
!          LDSPL     - .T. if liquid water is treated as spectral variable.
!          LDSPI     - .T. if ice is treated as spectral variable.
!          LDADVAMV  - .T. if liquid water and ice are advected.
!          LDNHDYN   - .T./.F.: NH/hydrostatic model.
!          KLOSP     - 0 or 1: ln(ps) or ps as prognostic variable in
!                      continuity equation.
!          PCMSLP0   - Coefficient for new thermodynamic equation.
!          POROGL    - zonal component of the orography gradient.
!          POROGM    - meridian component of the orography gradient.
!          PTSUR     - Reference surface temperature (standard atmosphere).
!          PVP00     - Standard surface pressure.
!          PRD       - Dry air constant.
!          PCORDIF   - Values for the new thermodynamic eq. at full levels.
!          PUT0L     - zonal derivative of U-wind at 't'.
!          PVT0L     - zonal derivative of V-wind at 't'.
!          PTT0L     - zonal derivative of T at 't'.
!          PQT0L     - zonal derivative of q at 't'.
!          PO3T0L    - zonal derivative of O3 at 't'.
!          PLT0L     - zonal derivative of liquid water at 't'.
!          PIT0L     - zonal derivative of ice at 't'.
!          PSVT0L    - zonal derivative of passive scalars at 't'.
!          PSPDT0L   - zonal derivative of Pcha at 't'.
!          PSVDT0L   - zonal derivative of dcha at 't'.
!          PSPT0L    - zonal derivative of ps/ln(ps) at 't'.
!          PDIVT0    - divergence at 't'.
!          PVORT0    - vorticity at 't'.
!          PTT0M     - meridian derivative of T at 't'.
!          PQT0M     - meridian derivative of q at 't'.
!          PO3T0M    - meridian derivative of O3 at 't'.
!          PLT0M     - meridian derivative of liquid water at 't'.
!          PIT0M     - meridian derivative of ice at 't'.
!          PSVT0M    - meridian derivative of passive scalars at 't'.
!          PSPDT0M   - meridian derivative of Pcha at 't'.
!          PSVDT0M   - meridian derivative of dcha at 't'.
!          PSPT0M    - meridian derivative of ps/ln(ps) at 't'.

!        INPUT/OUTPUT:
!          PXUT0L    - SLB2-buffer for first zonal der of U-wind.
!          PXVT0L    - SLB2-buffer for first zonal der of V-wind. 
!          PXTT0L    - SLB2-buffer for first zonal der of T.
!          PXQT0L    - SLB2-buffer for first zonal der of q.
!          PXO3T0L   - SLB2-buffer for first zonal der of O3.
!          PXLT0L    - SLB2-buffer for first zonal der of liquid water.
!          PXIT0L    - SLB2-buffer for first zonal der of ice.
!          PXSVT0L   - SLB2-buffer for first zonal der of passive scalars.
!          PXSPDT0L  - SLB2-buffer for first zonal der of Pcha.
!          PXSVDT0L  - SLB2-buffer for first zonal der of dcha.
!          PXSPT0L   - SLB2-buffer for first zonal der of ps/ln(ps).
!          PXUT0M    - SLB2-buffer for first meridian der of U-wind.
!          PXVT0M    - SLB2-buffer for first meridian der of V-wind.
!          PXTT0M    - SLB2-buffer for first meridian der of T.
!          PXQT0M    - SLB2-buffer for first meridian der of q.
!          PXO3T0M   - SLB2-buffer for first meridian der of O3.
!          PXLT0M    - SLB2-buffer for first meridian der of liquid water.
!          PXIT0M    - SLB2-buffer for first meridian der of ice.
!          PXSVT0M   - SLB2-buffer for first meridian der of passive scalars.
!          PXSPDT0M  - SLB2-buffer for first meridian der of Pcha.
!          PXSVDT0M  - SLB2-buffer for first meridian der of dcha.
!          PXSPT0M   - SLB2-buffer for first meridian der of ps/ln(ps).

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : DEC 1998
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


! * DUMMY:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KPROMNH
INTEGER_M,INTENT(IN) :: KSTART,KPROF
INTEGER_M,INTENT(IN) :: KFPASS
INTEGER_M,INTENT(IN) :: KFLEV
LOGICAL,INTENT(IN) :: LDSPQ
LOGICAL,INTENT(IN) :: LDSPO3
LOGICAL,INTENT(IN) :: LDSPL
LOGICAL,INTENT(IN) :: LDSPI
LOGICAL,INTENT(IN) :: LDADVAMV
LOGICAL,INTENT(IN) :: LDNHDYN
INTEGER_M,INTENT(IN) :: KLOSP
REAL_B,INTENT(IN) :: PCMSLP0
REAL_B,INTENT(IN) :: POROGL(KPROMA),POROGM(KPROMA)
REAL_B,INTENT(IN) :: PTSUR
REAL_B,INTENT(IN) :: PVP00
REAL_B,INTENT(IN) :: PRD
REAL_B,INTENT(IN) :: PCORDIF(KFLEV)
REAL_B,INTENT(IN) :: PUT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PVT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PTT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PQT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PO3T0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PLT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PIT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PSVT0L(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) :: PSPDT0L(KPROMNH,KFLEV)
REAL_B,INTENT(IN) :: PSVDT0L(KPROMNH,KFLEV)
REAL_B,INTENT(IN) :: PSPT0L(KPROMA)
REAL_B,INTENT(IN) :: PDIVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PVORT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PTT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PQT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PO3T0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PLT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PIT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PSVT0M(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) :: PSPDT0M(KPROMNH,KFLEV)
REAL_B,INTENT(IN) :: PSVDT0M(KPROMNH,KFLEV)
REAL_B,INTENT(IN) :: PSPT0M(KPROMA)
REAL_B,INTENT(INOUT) :: PXUT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXVT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXTT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXQT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXO3T0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXLT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXIT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXSVT0L(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(INOUT) :: PXSPDT0L(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) :: PXSVDT0L(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) :: PXSPT0L(KPROMA)
REAL_B,INTENT(INOUT) :: PXUT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXVT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXTT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXQT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXO3T0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXLT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXIT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PXSVT0M(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(INOUT) :: PXSPDT0M(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) :: PXSVDT0M(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) :: PXSPT0M(KPROMA)

! * LOCAL INTEGER:
INTEGER_M :: JLEV

! * LOCAL REAL:
REAL_B :: ZCMSLPC
REAL_B :: ZCMSLPT
REAL_B :: ZUT0M(KPROMA,KFLEV)
REAL_B :: ZVT0M(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*      1. COMPUTE MERIDIAN DERIVATIVES OF WIND.
!       ----------------------------------------

ZUT0M(KSTART:KPROF,1:KFLEV)=&
 &PVT0L(KSTART:KPROF,1:KFLEV)-PVORT0(KSTART:KPROF,1:KFLEV)
ZVT0M(KSTART:KPROF,1:KFLEV)=&
 &-PUT0L(KSTART:KPROF,1:KFLEV)+PDIVT0(KSTART:KPROF,1:KFLEV)

!     ------------------------------------------------------------------

!*      2. COMPUTE ZCMSLPT AND ZCMSLPC.
!       -------------------------------

ZCMSLPT=PCMSLP0/(PRD*PTSUR)
IF (KLOSP == 0) THEN
  ZCMSLPC=PCMSLP0/(PRD*PTSUR)
ELSEIF (KLOSP == 1) THEN
  ZCMSLPC=PCMSLP0*PVP00/(PRD*PTSUR)
ENDIF

!     ------------------------------------------------------------------

!*      3. FILL SLB2 BUFFERS FOR ZONAL DERIVATIVES.
!       -------------------------------------------

PXUT0L(KSTART:KPROF,1:KFLEV)=PXUT0L(KSTART:KPROF,1:KFLEV)+&
 &PUT0L(KSTART:KPROF,1:KFLEV)
PXVT0L(KSTART:KPROF,1:KFLEV)=PXVT0L(KSTART:KPROF,1:KFLEV)+&
 &PVT0L(KSTART:KPROF,1:KFLEV)
DO JLEV=1,KFLEV
  PXTT0L(KSTART:KPROF,JLEV)=PXTT0L(KSTART:KPROF,JLEV)+&
   &PTT0L(KSTART:KPROF,JLEV)&
   &+PCORDIF(JLEV)*ZCMSLPT*POROGL(KSTART:KPROF)
ENDDO
IF (LDSPQ) THEN
  PXQT0L(KSTART:KPROF,1:KFLEV)=PXQT0L(KSTART:KPROF,1:KFLEV)+&
   &PQT0L(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDSPO3) THEN
  PXO3T0L(KSTART:KPROF,1:KFLEV)=PXO3T0L(KSTART:KPROF,1:KFLEV)+&
   &PO3T0L(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDADVAMV.AND.LDSPL) THEN
  PXLT0L(KSTART:KPROF,1:KFLEV)=PXLT0L(KSTART:KPROF,1:KFLEV)+&
   &PLT0L(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDADVAMV.AND.LDSPI) THEN
  PXIT0L(KSTART:KPROF,1:KFLEV)=PXIT0L(KSTART:KPROF,1:KFLEV)+&
   &PIT0L(KSTART:KPROF,1:KFLEV)
ENDIF
PXSVT0L(KSTART:KPROF,1:KFLEV,1:KFPASS)=&
 &PXSVT0L(KSTART:KPROF,1:KFLEV,1:KFPASS)+&
 &PSVT0L(KSTART:KPROF,1:KFLEV,1:KFPASS)
IF (LDNHDYN) THEN
  PXSPDT0L(KSTART:KPROF,1:KFLEV)=PXSPDT0L(KSTART:KPROF,1:KFLEV)+&
   &PSPDT0L(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDNHDYN) THEN
  PXSVDT0L(KSTART:KPROF,1:KFLEV)=PXSVDT0L(KSTART:KPROF,1:KFLEV)+&
   &PSVDT0L(KSTART:KPROF,1:KFLEV)
ENDIF
PXSPT0L(KSTART:KPROF)=PXSPT0L(KSTART:KPROF)+&
 &PSPT0L(KSTART:KPROF)+ZCMSLPC*POROGL(KSTART:KPROF)

!     ------------------------------------------------------------------

!*      4. FILL SLB2 BUFFERS FOR MERIDIAN DERIVATIVES.
!       ----------------------------------------------

PXUT0M(KSTART:KPROF,1:KFLEV)=PXUT0M(KSTART:KPROF,1:KFLEV)+&
 &ZUT0M(KSTART:KPROF,1:KFLEV)
PXVT0M(KSTART:KPROF,1:KFLEV)=PXVT0M(KSTART:KPROF,1:KFLEV)+&
 &ZVT0M(KSTART:KPROF,1:KFLEV)
DO JLEV=1,KFLEV
  PXTT0M(KSTART:KPROF,JLEV)=PXTT0M(KSTART:KPROF,JLEV)+&
   &PTT0M(KSTART:KPROF,JLEV)&
   &+PCORDIF(JLEV)*ZCMSLPT*POROGM(KSTART:KPROF)
ENDDO
IF (LDSPQ) THEN
  PXQT0M(KSTART:KPROF,1:KFLEV)=PXQT0M(KSTART:KPROF,1:KFLEV)+&
   &PQT0M(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDSPO3) THEN
  PXO3T0M(KSTART:KPROF,1:KFLEV)=PXO3T0M(KSTART:KPROF,1:KFLEV)+&
   &PO3T0M(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDADVAMV.AND.LDSPL) THEN
  PXLT0M(KSTART:KPROF,1:KFLEV)=PXLT0M(KSTART:KPROF,1:KFLEV)+&
   &PLT0M(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDADVAMV.AND.LDSPI) THEN
  PXIT0M(KSTART:KPROF,1:KFLEV)=PXIT0M(KSTART:KPROF,1:KFLEV)+&
   &PIT0M(KSTART:KPROF,1:KFLEV)
ENDIF
PXSVT0M(KSTART:KPROF,1:KFLEV,1:KFPASS)=&
 &PXSVT0M(KSTART:KPROF,1:KFLEV,1:KFPASS)+&
 &PSVT0M(KSTART:KPROF,1:KFLEV,1:KFPASS)
IF (LDNHDYN) THEN
  PXSPDT0M(KSTART:KPROF,1:KFLEV)=PXSPDT0M(KSTART:KPROF,1:KFLEV)+&
   &PSPDT0M(KSTART:KPROF,1:KFLEV)
ENDIF
IF (LDNHDYN) THEN
  PXSVDT0M(KSTART:KPROF,1:KFLEV)=PXSVDT0M(KSTART:KPROF,1:KFLEV)+&
   &PSVDT0M(KSTART:KPROF,1:KFLEV)
ENDIF
PXSPT0M(KSTART:KPROF)=PXSPT0M(KSTART:KPROF)+&
 &PSPT0M(KSTART:KPROF)+ZCMSLPC*POROGM(KSTART:KPROF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAHAUR
