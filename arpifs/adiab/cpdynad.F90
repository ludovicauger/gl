SUBROUTINE CPDYNAD(CDCONF &
 &,KPROMA,KSTART,KPROF,KFPASS,PDT &
 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PVORT0,PDIVT0,PSVT0 &
 &,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M &
 &,PSPT0L,PSPT0M,PSVT0L,PSVT0M &
 &,PUT9,PVT9 &
 &,PDIVT9,PTT9L,PTT9M,PSPT9L,PSPT9M &
 &,PRCORI,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL,PSGRTL,PSGRTM &
 &,PRES0,PRDELP,PKAP &
 &,PUT1,PVT1,PTT1,PQT1,PO3T1,PSPT1,PSVT1 &
 &,PUSIC,PVSIC,PTSIC,PSPSIC &
 &,PUT5,PVT5,PTT5,PQT5,PO3T5,PVORT5,PDIVT5,PSVT5 &
 &,PUT5L,PVT5L,PTT5L,PTT5M,PQT5L,PQT5M,PO3T5L,PO3T5M &
 &,PSVT5L,PSVT5M,PSDVBC5,PEVEL5,PVVEL5,PRES5,PRDELP5,PKAP5)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,LGRAQ   ,LSPO3
USE YOMCT0   , ONLY : LSIDG    ,LRFRIC
USE YOMDYN   , ONLY : NLOSP    ,BETADT  ,RKRF    ,LIMPF
USE YOMGEM   , ONLY : RSTRET

#ifdef DOC

!**** *CPDYNAD* - adjoint dynamic grid point calculations.

!     Purpose.
!     --------
!     Adjoint Dynamic computations in grid-point space.

!     The following options present in the direct code are not yet coded in AD:
!     - case LSPRT.
!     - liquid water and ice.
!     - LRUBC and NDPSFI=1.

!**   Interface.
!     ----------
!        *CALL* *CPDYNAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.

!        INPUT/OUTPUT OTHER THAN "...5" VARIABLES (corresponding to
!        INPUT variables in the TL code) + INPUT geometrical variables:
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PO3T0   - thermodynamic ozon at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PSVT0   - passive scalars at t.
!          PUT0L   - zonal derivative of U-wind at t.
!          PVT0L   - zonal derivative of V-wind at t.
!          PTT0L   - zonal derivative of T at t.
!          PTT0M   - meridian derivative of T at t.
!          PQT0L   - zonal derivative of q at t.
!          PQT0M   - meridian derivative of q at t.
!          PO3T0L  - zonal derivative of thermodynamic ozon at t.
!          PO3T0M  - meridian derivative of thermodynamic ozon at t.
!          PSPT0L  - zonal derivative of ps/ln(ps) at t.
!          PSPT0M  - meridian derivative of ps/ln(ps) at t.
!          PSVT0L  - zonal derivative of passive scalars at t.
!          PSVT0M  - meridian derivative of passive scalars at t.
!          PUT9    - U-wind at t-dt.
!          PVT9    - V-wind at t-dt.
!          PDIVT9  - divergence at t-dt.
!          PTT9L   - zonal derivative of the t-dt temperature.
!          PTT9M   - meridian derivative of the t-dt temperature.
!          PSPT9L  - zonal derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M  - meridian derivative of the pressure
!                    prognostic variable at t-dt (ps or ln(ps)).
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          PGM     - mapping factor.
!          PRATATH - curvature term Cy = dm/dy (used when plane).
!          PRATATX - curvature term Cx = dm/dx (used when plane).
!          PSDVBC  - vertical integral of divergence which appears in the RHS
!                    on continuity equation, including the "lrubc" and
!                    "delta m=1" contribution of (ETADOT DP/DETA).
!          PKENE   - cinetic energy.
!          PEVEL   - ETADOT dP/dETA at t.
!          PVVEL   - omega/P a t.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PRES0   - pressure on an interlayer at t.
!          PRDELP  - 1/(pressure depth of layers) at t.
!          PKAP    - R/CP at t.

!        INPUT/OUTPUT (corresponding to INPUT/OUTPUT variables in the TL code):
!          PUT1    - t+dt term for the U-wind equation.
!                    (as input contains the non lagged physics).
!          PVT1    - t+dt term for the V-wind equation.
!                    (as input contains the non lagged physics).
!          PTT1    - t+dt term for the temperature equation.
!                    (as input contains the non lagged physics).
!          PQT1    - t+dt term for the humidity equation.
!                    (as input contains the non lagged physics).
!          PO3T1   - t+dt term for the thermodynamic ozon equation.
!                    (as input contains the non lagged physics).
!          PSPT1   - t+dt term for the continuity equation.
!                    (as input contains the non lagged physics).
!          PSVT1   - t+dt term for the passive scalars equation.
!                    (as input contains the non lagged physics).

!        INPUT/OUTPUT (corresponding to OUTPUT variables in the TL code):
!          PUSIC   - SI correction for U-wind equation.
!          PVSIC   - SI correction for V-wind equation.
!          PTSIC   - SI correction for temperature equation.
!          PSPSIC  - SI correction for continuity equation.

!        INPUT "...5" VARIABLES:
!          PUT5    - U-component of the wind (trajectory).
!          PVT5    - V-component of the wind (trajectory).
!          PTT5    - temperature (trajectory).
!          PQT5    - humidity (trajectory).
!          PO3T5   - thermodynamic ozon (trajectory).
!          PVORT5  - vorticity (trajectory).
!          PDIVT5  - divergence (trajectory).
!          PSVT5   - passive scalars (trajectory).
!          PUT5L   - zonal derivative of U-wind (trajectory).
!          PVT5L   - zonal derivative of V-wind (trajectory).
!          PTT5L   - zonal derivative of T (trajectory).
!          PTT5M   - meridian derivative of T (trajectory).
!          PQT5L   - zonal derivative of q (trajectory).
!          PQT5M   - meridian derivative of q (trajectory).
!          PO3T5L  - zonal derivative of thermodynamic ozon (trajectory).
!          PO3T5M  - meridian derivative of thermodynamic ozon (trajectory).
!          PSVT5L  - zonal derivative of passive scalars (trajectory).
!          PSVT5M  - meridian derivative of passive scalars (trajectory).
!          PSDVBC5 - vertical integral of divergence which appears in the RHS
!                    on continuity equation, including the "lrubc" and
!                    "delta m=1" contribution of (ETADOT DP/DETA).
!          PEVEL5  - ETADOT dP/dETA (trajectory).
!          PVVEL5  - omega/P a t.
!          PRES5   - pressure on an interlayer (trajectory).
!          PRDELP5 - 1/(pressure depth of layers) (trajectory).
!          PKAP5   - R/CP (trajectory).


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-22
!        Modified : 91-11-01 F Rabier (U V formulation)
!        Modified : 92-07-08 V. Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1,KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-20 L. Isaksen (Adapted for Message Passing)
!        Modified : 98-01-08 E. Holm (Ozone included)
!        Modified 99-09-17 by C. Temperton : add LIMPF option
!        Modified 99-11-15 by K. YESSAD:
!         - replace "psdiv" by "psdvbc" already containing the "lrubc"
!           and "delta m=1" contribution for term (ETADOT DP/DETA).
!         - some cleaning (comments, put dummy arguments in a more logical way,
!           remove useless dummy arguments).
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)   :: KPROMA
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFPASS
REAL_B,INTENT(IN)      :: PDT

! * INPUT/OUTPUT OTHER THAN "...5" VARIABLES (corresponding to
!   INPUT variables in the TL code) + INPUT geometrical variables:
REAL_B,INTENT(INOUT)   :: PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)   :: PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT0L(KPROMA)
REAL_B,INTENT(INOUT)   :: PSPT0M(KPROMA)
REAL_B,INTENT(INOUT)   :: PSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)   :: PSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(INOUT)   :: PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT9L(KPROMA)
REAL_B,INTENT(INOUT)   :: PSPT9M(KPROMA)
REAL_B,INTENT(IN)      :: PRCORI(KPROMA)
REAL_B,INTENT(IN)      :: PGM(KPROMA)
REAL_B,INTENT(IN)      :: PRATATH(KPROMA)
REAL_B,INTENT(IN)      :: PRATATX(KPROMA)
REAL_B,INTENT(INOUT)   :: PSDVBC(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)   :: PKENE(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)   :: PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)   :: PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PKAP(KPROMA,NFLEVG)

! * INPUT/OUTPUT (corresponding to INPUT/OUTPUT variables in the TL code):
REAL_B,INTENT(INOUT)   :: PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT1(KPROMA)
REAL_B,INTENT(INOUT)   :: PSVT1(KPROMA,NFLEVG,KFPASS)

! * INPUT/OUTPUT (corresponding to OUTPUT variables in the TL code):
REAL_B,INTENT(INOUT)   :: PUSIC(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVSIC(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTSIC(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPSIC(KPROMA)

! * INPUT "...5" VARIABLES:
REAL_B,INTENT(IN)      :: PUT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVORT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVT5(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PUT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT5M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT5M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T5L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T5M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVT5L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PSVT5M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PSDVBC5(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PEVEL5(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PVVEL5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRES5(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PRDELP5(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PKAP5(KPROMA,NFLEVG)

! * LOCAL REAL ARRAYS:
REAL_B :: ZSID  (KPROMA,NFLEVG)
REAL_B :: ZSIDL (KPROMA,NFLEVG)
REAL_B :: ZSIDM (KPROMA,NFLEVG)
REAL_B :: ZSISP (KPROMA       )
REAL_B :: ZSISPL(KPROMA       )
REAL_B :: ZSISPM(KPROMA       )
REAL_B :: ZSIT  (KPROMA,NFLEVG)
REAL_B :: ZSITL (KPROMA,NFLEVG)
REAL_B :: ZSITM (KPROMA,NFLEVG)

! * LOCAL REAL SCALARS:
REAL_B :: ZBDT, ZED, ZED5

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPROFS, JLEV, JROF, JVAR

!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

ZBDT=_ZERO_
IF(CDCONF == 'A')THEN
  ZBDT=BETADT
ELSEIF(CDCONF == 'E'.OR.CDCONF == 'F') THEN
  ZBDT=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=1,KPROF
    ZSIT (JROF,JLEV)=_ZERO_
    ZSID (JROF,JLEV)=_ZERO_
    ZSITL(JROF,JLEV)=_ZERO_
    ZSIDL(JROF,JLEV)=_ZERO_
    ZSITM(JROF,JLEV)=_ZERO_
    ZSIDM(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

DO JROF=1,KPROF
  ZSISP (JROF)=_ZERO_
  ZSISPL(JROF)=_ZERO_
  ZSISPM(JROF)=_ZERO_
ENDDO

DO JROF=KSTART,KPROF
  ZSISP(JROF)=ZSISP(JROF)-ZBDT*PDT*_HALF_*PSPSIC(JROF)
  PSPSIC(JROF)=_ZERO_
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZSIT (JROF,JLEV)= ZSIT (JROF,JLEV)-ZBDT*PDT*_HALF_*PTSIC(JROF,JLEV)
    PTSIC(JROF,JLEV)= _ZERO_
    ZSIDM(JROF,JLEV)= ZSIDM(JROF,JLEV)-ZBDT*PDT*_HALF_*PVSIC(JROF,JLEV)
    PVSIC(JROF,JLEV)= _ZERO_
    ZSIDL(JROF,JLEV)= ZSIDL(JROF,JLEV)-ZBDT*PDT*_HALF_*PUSIC(JROF,JLEV)
    PUSIC(JROF,JLEV)= _ZERO_
  ENDDO
ENDDO

IF (LIMPF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-_TWO_*PRCORI(JROF)*ZSIDM(JROF,JLEV)
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+_TWO_*PRCORI(JROF)*ZSIDL(JROF,JLEV)
      PUT9(JROF,JLEV)=PUT9(JROF,JLEV)+PRCORI(JROF)*ZSIDM(JROF,JLEV)
      PVT9(JROF,JLEV)=PVT9(JROF,JLEV)-PRCORI(JROF)*ZSIDL(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IPROFS=KPROF-KSTART+1
CALL SIGAMAD(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)
CALL SIGAMAD(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
CALL SITNUAD(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)

DO JROF=KSTART,KPROF
  PSPT9M (JROF)=PSPT9M (JROF)+ZSISPM(JROF)
  PSPT0M  (JROF)=PSPT0M  (JROF)-2*ZSISPM(JROF)
  ZSISPM(JROF)=_ZERO_
  PSPT9L (JROF)=PSPT9L (JROF)+ZSISPL(JROF)
  PSPT0L  (JROF)=PSPT0L  (JROF)-2*ZSISPL(JROF)
  ZSISPL(JROF)=_ZERO_
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PTT9M(JROF,JLEV)=PTT9M(JROF,JLEV)   +ZSITM(JROF,JLEV)
    PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV) -2*ZSITM(JROF,JLEV)
    ZSITM(JROF,JLEV)=_ZERO_
    PTT9L(JROF,JLEV)=PTT9L(JROF,JLEV)   +ZSITL(JROF,JLEV)
    PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV) -2*ZSITL(JROF,JLEV)
    ZSITL(JROF,JLEV)=_ZERO_
    IF (LSIDG) THEN
      PDIVT9(JROF,JLEV)=PDIVT9(JROF,JLEV)+  ZSID(JROF,JLEV)
      PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)-2*ZSID(JROF,JLEV)
    ELSE
      PDIVT9(JROF,JLEV)=PDIVT9(JROF,JLEV)&
       &+RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
      PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)&
       &-2*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF)) *ZSID(JROF,JLEV)
    ENDIF
    ZSID(JROF,JLEV)= _ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSVT0L(JROF,JLEV,JVAR)=PSVT0L(JROF,JLEV,JVAR)&
       &-PDT* PUT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
      PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)&
       &-PDT* PSVT5L(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
      PSVT0M(JROF,JLEV,JVAR)=PSVT0M(JROF,JLEV,JVAR)&
       &-PDT* PVT5(JROF,JLEV) *PSVT1(JROF,JLEV,JVAR)
      PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)&
       &-PDT* PSVT5M(JROF,JLEV,JVAR) *PSVT1(JROF,JLEV,JVAR)
    ENDDO
  ENDDO
ENDDO

! * O3,q,T,V,U:

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    IF (LSPO3) THEN
      PO3T0L(JROF,JLEV)=PO3T0L(JROF,JLEV)&
       &-PDT* PUT5(JROF,JLEV) *PO3T1(JROF,JLEV)
      PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)&
       &-PDT* PO3T5L(JROF,JLEV) *PO3T1(JROF,JLEV)
      PO3T0M(JROF,JLEV)=PO3T0M(JROF,JLEV)&
       &-PDT* PVT5(JROF,JLEV) *PO3T1(JROF,JLEV)
      PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)&
       &-PDT* PO3T5M(JROF,JLEV) *PO3T1(JROF,JLEV)
    ENDIF

    IF (LGRAQ) THEN
      PQT0L(JROF,JLEV)=PQT0L(JROF,JLEV)-PDT* PUT5(JROF,JLEV) *PQT1(JROF,JLEV)
      PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)-PDT* PQT5L(JROF,JLEV) *PQT1(JROF,JLEV)
      PQT0M(JROF,JLEV)=PQT0M(JROF,JLEV)-PDT* PVT5(JROF,JLEV) *PQT1(JROF,JLEV)
      PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)-PDT* PQT5M(JROF,JLEV) *PQT1(JROF,JLEV)
    ENDIF

    PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)-PDT* PUT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PUT0 (JROF,JLEV)=PUT0 (JROF,JLEV)-PDT* PTT5L(JROF,JLEV) *PTT1(JROF,JLEV)
    PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)-PDT* PVT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PVT0 (JROF,JLEV)=PVT0 (JROF,JLEV)-PDT* PTT5M(JROF,JLEV) *PTT1(JROF,JLEV)

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)- PDT* PDIVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)&
     &- PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)- PDT* PRCORI(JROF     ) *PVT1(JROF,JLEV)
    PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)&
     &- PDT* PUT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)- PDT* PVT5L (JROF,JLEV) *PVT1(JROF,JLEV)
    PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)&
     &+ PDT* PVT5(JROF,JLEV) *PVT1(JROF,JLEV)
    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+ PDT* PUT5L (JROF,JLEV) *PVT1(JROF,JLEV)
    PKENE (JROF,JLEV)=PKENE (JROF,JLEV)&
     &- PDT*PRATATH(JROF)*PVT1(JROF,JLEV)&
     &+ PDT*PRATATX(JROF)*PUT1(JROF,JLEV)

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     &+ PDT* (PVORT5(JROF,JLEV)+PRCORI(JROF)) *PUT1(JROF,JLEV)
    PVORT0(JROF,JLEV)=PVORT0(JROF,JLEV)&
     &+ PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)&
     &- PDT* PVT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PVT0  (JROF,JLEV)=PVT0  (JROF,JLEV)&
     &- PDT* PVT5L(JROF,JLEV) *PUT1(JROF,JLEV)
    PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)&
     &- PDT* PUT5(JROF,JLEV) *PUT1(JROF,JLEV)
    PUT0  (JROF,JLEV)=PUT0  (JROF,JLEV)&
     &- PDT* PUT5L(JROF,JLEV) *PUT1(JROF,JLEV)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

IF(NLOSP == 0)THEN
  PSDVBC(KSTART:KPROF,NFLEVG)=PSDVBC(KSTART:KPROF,NFLEVG)&
   &-PDT/PRES5(KSTART:KPROF,NFLEVG)*PSPT1(KSTART:KPROF)
  PRES0(KSTART:KPROF,NFLEVG)=PRES0(KSTART:KPROF,NFLEVG)&
   &+PDT*PSDVBC5(KSTART:KPROF,NFLEVG)&
   &/(PRES5(KSTART:KPROF,NFLEVG)*PRES5(KSTART:KPROF,NFLEVG))*PSPT1(KSTART:KPROF)
ELSEIF(NLOSP == 1)THEN
  PSDVBC(KSTART:KPROF,NFLEVG)=PSDVBC(KSTART:KPROF,NFLEVG)&
   &-PDT*PSPT1(KSTART:KPROF)
ENDIF

! * Rayleigh friction:
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDT*RKRF(JLEV)*PUT1(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PKAP(JROF,JLEV)=PKAP(JROF,JLEV)&
     &+PDT*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)
    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     &+PDT*PKAP5(JROF,JLEV)*PVVEL5(JROF,JLEV) *PTT1(JROF,JLEV)
    PVVEL(JROF,JLEV)=PVVEL(JROF,JLEV)&
     &+PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV) *PTT1(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)

    PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV) -PDT*PVT1(JROF,JLEV)
    PVT1  (JROF,JLEV)= PVT1  (JROF,JLEV)
    PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV) -PDT*PUT1(JROF,JLEV)
    PUT1  (JROF,JLEV)= PUT1  (JROF,JLEV)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * AD not yet coded.

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------


! * Passive scalars.
!   Layers 1 to nflevg-1.

DO JVAR=1,KFPASS
  DO JLEV=NFLEVG-1,1,-1
    DO JROF=KSTART,KPROF
      ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)
      ZED=_ZERO_

      PSVT0(JROF,JLEV,JVAR)=PSVT0(JROF,JLEV,JVAR)&
       &+ZED5*PRDELP5(JROF,JLEV+1)     *PSVT1(JROF,JLEV+1,JVAR)
      PSVT0(JROF,JLEV+1,JVAR)=PSVT0(JROF,JLEV+1,JVAR)&
       &-ZED5*PRDELP5(JROF,JLEV+1)     *PSVT1(JROF,JLEV+1,JVAR)
      ZED=ZED &
       &+(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))&
       &*PRDELP5(JROF,JLEV+1)          *PSVT1(JROF,JLEV+1,JVAR)
      PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
       &+(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED5                          *PSVT1(JROF,JLEV+1,JVAR)

      PSVT0(JROF,JLEV,JVAR)=PSVT0(JROF,JLEV,JVAR)&
       &+ZED5*PRDELP5(JROF,JLEV  )     *PSVT1(JROF,JLEV,JVAR  )
      PSVT0(JROF,JLEV+1,JVAR)=PSVT0(JROF,JLEV+1,JVAR)&
       &-ZED5*PRDELP5(JROF,JLEV  )     *PSVT1(JROF,JLEV,JVAR  )
      ZED=ZED &
       &+(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))&
       &*PRDELP5(JROF,JLEV  )          *PSVT1(JROF,JLEV,JVAR  )
      PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
       &+(PSVT5(JROF,JLEV,JVAR  )-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED5                          *PSVT1(JROF,JLEV,JVAR  )
    ENDDO
  ENDDO
ENDDO

! * O3,q,T,V,U:
!   Bottom layer.
!   The vertical advection at bottom level is not yet modified when NDPSI=1,
!   since Physics outputs are needed.

! * O3,q,T,V,U:
!   Layers 1 to nflevg-1.

DO JLEV=NFLEVG-1,1,-1
  DO JROF=KSTART,KPROF
    ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)
    ZED=_ZERO_

    IF (LSPO3) THEN
      PO3T0(JROF,JLEV)=PO3T0(JROF,JLEV)&
       &+ZED5*PRDELP5(JROF,JLEV+1)     *PO3T1(JROF,JLEV+1)
      PO3T0(JROF,JLEV+1)=PO3T0(JROF,JLEV+1)&
       &-ZED5*PRDELP5(JROF,JLEV+1)     *PO3T1(JROF,JLEV+1)
      ZED=ZED &
       &+(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*PRDELP5(JROF,JLEV+1)          *PO3T1(JROF,JLEV+1)
      PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
       &+(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED5                          *PO3T1(JROF,JLEV+1)

      PO3T0(JROF,JLEV)=PO3T0(JROF,JLEV)&
       &+ZED5*PRDELP5(JROF,JLEV  )     *PO3T1(JROF,JLEV  )
      PO3T0(JROF,JLEV+1)=PO3T0(JROF,JLEV+1)&
       &-ZED5*PRDELP5(JROF,JLEV  )     *PO3T1(JROF,JLEV  )
      ZED=ZED &
       &+(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*PRDELP5(JROF,JLEV  )          *PO3T1(JROF,JLEV  )
      PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
       &+(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED5                          *PO3T1(JROF,JLEV  )
    ENDIF

    PQT0(JROF,JLEV)=PQT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV+1)     *PQT1(JROF,JLEV+1)
    PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV+1)     *PQT1(JROF,JLEV+1)
    ZED=ZED &
     &+(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV+1)          *PQT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     &+(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED5                          *PQT1(JROF,JLEV+1)

    PQT0(JROF,JLEV)=PQT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV  )     *PQT1(JROF,JLEV  )
    PQT0(JROF,JLEV+1)=PQT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV  )     *PQT1(JROF,JLEV  )
    ZED=ZED &
     &+(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV  )          *PQT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     &+(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED5                          *PQT1(JROF,JLEV  )

    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)
    PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV+1)     *PTT1(JROF,JLEV+1)
    ZED=ZED &
     &+(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV+1)          *PTT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     &+(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED5                          *PTT1(JROF,JLEV+1)

    PTT0(JROF,JLEV)=PTT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )
    PTT0(JROF,JLEV+1)=PTT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV  )     *PTT1(JROF,JLEV  )
    ZED=ZED &
     &+(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV  )          *PTT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     &+(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED5                          *PTT1(JROF,JLEV  )

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)
    PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV+1)     *PVT1(JROF,JLEV+1)
    ZED=ZED &
     &+(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV+1)          *PVT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     &+(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED5                          *PVT1(JROF,JLEV+1)

    PVT0(JROF,JLEV)=PVT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )
    PVT0(JROF,JLEV+1)=PVT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV  )     *PVT1(JROF,JLEV  )
    ZED=ZED &
     &+(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV  )          *PVT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     &+(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED5                          *PVT1(JROF,JLEV  )

    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)
    PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV+1)     *PUT1(JROF,JLEV+1)
    ZED=ZED &
     &+(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV+1)          *PUT1(JROF,JLEV+1)
    PRDELP(JROF,JLEV+1)=PRDELP(JROF,JLEV+1)&
     &+(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED5                          *PUT1(JROF,JLEV+1)

    PUT0(JROF,JLEV)=PUT0(JROF,JLEV)&
     &+ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )
    PUT0(JROF,JLEV+1)=PUT0(JROF,JLEV+1)&
     &-ZED5*PRDELP5(JROF,JLEV  )     *PUT1(JROF,JLEV  )
    ZED=ZED &
     &+(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*PRDELP5(JROF,JLEV  )          *PUT1(JROF,JLEV  )
    PRDELP(JROF,JLEV  )=PRDELP(JROF,JLEV  )&
     &+(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED5                          *PUT1(JROF,JLEV  )

    PEVEL(JROF,JLEV)=PEVEL(JROF,JLEV)+PDT*_HALF_*ZED
    ZED=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPDYNAD

