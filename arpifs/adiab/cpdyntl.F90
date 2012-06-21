SUBROUTINE CPDYNTL(CDCONF &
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

!**** *CPDYNTL* - tangent linear dynamic grid point calculations.

!     Purpose.
!     --------
!     Tangent Linear Dynamic computations in grid-point space.

!     The following options present in the direct code are not yet coded in TL:
!     - case LSPRT.
!     - liquid water and ice.
!     - LRUBC and NDPSFI=1. 

!**   Interface.
!     ----------
!        *CALL* *CPDYNTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT (OTHER THAN "...5" VARIABLES):
!          CDCONF  - "stepo" configuration for grid-point calculations.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars.
!          PDT     - SL2TL or first timestep: timestep; otherwise 2*timestep.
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

!        INPUT/OUTPUT:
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

!        OUTPUT:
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
!        Modified : 91-11-01 F Rabier (U V Formulation)
!        Modified : 92-07-08 V.Ducrocq (introduction of a new curvature term
!         in the U equation and KGL1 KGL2 PRATATX in the call)
!        Modified : MARCH 1994 by K. YESSAD: semi-implicit scheme with
!                   not reduced divergence.
!        Modified : 96-02-02 L.Isaksen Message Passing option added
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

! * INPUT (OTHER THAN "...5" VARIABLES):
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)   :: KPROMA
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFPASS
REAL_B,INTENT(IN)      :: PDT
REAL_B,INTENT(IN)      :: PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT0L(KPROMA)
REAL_B,INTENT(IN)      :: PSPT0M(KPROMA)
REAL_B,INTENT(IN)      :: PSVT0L(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PSVT0M(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PUT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT9(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT9L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT9M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT9L(KPROMA)
REAL_B,INTENT(IN)      :: PSPT9M(KPROMA)
REAL_B,INTENT(IN)      :: PRCORI(KPROMA)
REAL_B,INTENT(IN)      :: PGM(KPROMA)
REAL_B,INTENT(IN)      :: PRATATH(KPROMA)
REAL_B,INTENT(IN)      :: PRATATX(KPROMA)
REAL_B,INTENT(IN)      :: PSDVBC(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PKENE(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PEVEL(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PVVEL(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSGRTL(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSGRTM(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PRES0(KPROMA,0:NFLEVG)
REAL_B,INTENT(IN)      :: PRDELP(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PKAP(KPROMA,NFLEVG)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)   :: PUT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PVT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PTT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PQT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PO3T1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT1(KPROMA)
REAL_B,INTENT(INOUT)   :: PSVT1(KPROMA,NFLEVG,KFPASS)

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PUSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PVSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PTSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSPSIC(KPROMA)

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

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,q,O3:
!   Layers 1 to nflevg-1.

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*_HALF_*PEVEL(JROF,JLEV)
    ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)

    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV  )+&
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED*PRDELP5(JROF,JLEV  )+&
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED5*PRDELP(JROF,JLEV  )
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV+1)+&
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED *PRDELP5(JROF,JLEV+1)+&
     &(PUT5(JROF,JLEV  )-PUT5(JROF,JLEV+1))&
     &*ZED5*PRDELP (JROF,JLEV+1)

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV  )+&
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED*PRDELP5(JROF,JLEV  )+&
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED5*PRDELP(JROF,JLEV  )
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV+1)+&
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED *PRDELP5(JROF,JLEV+1)+&
     &(PVT5(JROF,JLEV  )-PVT5(JROF,JLEV+1))&
     &*ZED5*PRDELP (JROF,JLEV+1)

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV  )+&
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED*PRDELP5(JROF,JLEV  )+&
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED5*PRDELP(JROF,JLEV  )
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV+1)+&
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED *PRDELP5(JROF,JLEV+1)+&
     &(PTT5(JROF,JLEV  )-PTT5(JROF,JLEV+1))&
     &*ZED5*PRDELP (JROF,JLEV+1)

    PQT1(JROF,JLEV  )=PQT1(JROF,JLEV  )+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV  )+&
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED*PRDELP5(JROF,JLEV  )+&
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED5*PRDELP(JROF,JLEV  )
    PQT1(JROF,JLEV+1)=PQT1(JROF,JLEV+1)+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED5*PRDELP5(JROF,JLEV+1)+&
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED *PRDELP5(JROF,JLEV+1)+&
     &(PQT5(JROF,JLEV  )-PQT5(JROF,JLEV+1))&
     &*ZED5*PRDELP (JROF,JLEV+1)

    IF (LSPO3) THEN
      PO3T1(JROF,JLEV  )=PO3T1(JROF,JLEV  )+&
       &(PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))&
       &*ZED5*PRDELP5(JROF,JLEV  )+&
       &(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED*PRDELP5(JROF,JLEV  )+&
       &(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED5*PRDELP(JROF,JLEV  )
      PO3T1(JROF,JLEV+1)=PO3T1(JROF,JLEV+1)+&
       &(PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))&
       &*ZED5*PRDELP5(JROF,JLEV+1)+&
       &(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED *PRDELP5(JROF,JLEV+1)+&
       &(PO3T5(JROF,JLEV  )-PO3T5(JROF,JLEV+1))&
       &*ZED5*PRDELP (JROF,JLEV+1)
    ENDIF

  ENDDO
ENDDO

! * U,V,T,q,O3:
!   Bottom layer.
!   The vertical advection at bottom level is not yet modified when NDPSI=1,
!   since Physics outputs are needed.

! * Passive scalars.
!   Layers 1 to nflevg-1.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG-1
    DO JROF=KSTART,KPROF
      ZED=PDT*_HALF_*PEVEL(JROF,JLEV)
      ZED5=PDT*_HALF_*PEVEL5(JROF,JLEV)

      PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)+&
       &(PSVT0(JROF,JLEV,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED5*PRDELP5(JROF,JLEV)+&
       &(PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED*PRDELP5(JROF,JLEV)+&
       &(PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED5*PRDELP(JROF,JLEV)
      PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+&
       &(PSVT0(JROF,JLEV,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED5*PRDELP5(JROF,JLEV+1)+&
       &(PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED *PRDELP5(JROF,JLEV+1)+&
       &(PSVT5(JROF,JLEV,JVAR)-PSVT5(JROF,JLEV+1,JVAR))&
       &*ZED5*PRDELP (JROF,JLEV+1)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * TL not yet coded.

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     &+PDT*PKAP(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     &+PDT*PKAP5(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL5(JROF,JLEV)&
     &+PDT*PKAP5(JROF,JLEV)*PTT5(JROF,JLEV)*PVVEL(JROF,JLEV)
  ENDDO
ENDDO

! * Rayleigh friction:
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF(NLOSP == 0)THEN
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
   &-PDT*PSDVBC (KSTART:KPROF,NFLEVG)/PRES5(KSTART:KPROF,NFLEVG)&
   &+PDT*PSDVBC5(KSTART:KPROF,NFLEVG)*PRES0(KSTART:KPROF,NFLEVG)&
   &/(PRES5(KSTART:KPROF,NFLEVG)*PRES5(KSTART:KPROF,NFLEVG))
ELSEIF(NLOSP == 1)THEN
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)-PDT*PSDVBC(KSTART:KPROF,NFLEVG)
ENDIF

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,q,O3:

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
     &+PDT* ((PVORT5(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
     &+PVORT0(JROF,JLEV)*PVT5(JROF,JLEV)&
     &-PVT5(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &-PVT0(JROF,JLEV)*PVT5L(JROF,JLEV)&
     &-PUT5(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PUT5L(JROF,JLEV)&
     &+PKENE(JROF,JLEV)*PRATATX(JROF)&
     &)

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     &+PDT* (-PDIVT5(JROF,JLEV)*PVT0(JROF,JLEV)&
     &-PDIVT0(JROF,JLEV)*PVT5(JROF,JLEV)&
     &-PRCORI(JROF)*PUT0(JROF,JLEV)&
     &-PUT5(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PVT5L(JROF,JLEV)&
     &+PVT5(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &+PVT0(JROF,JLEV)*PUT5L(JROF,JLEV)&
     &-PKENE(JROF,JLEV)*PRATATH(JROF)&
     &)

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     &-PDT*(PTT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
     &+PTT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &+PTT0M(JROF,JLEV)*PVT5(JROF,JLEV)&
     &+PTT5M(JROF,JLEV)*PVT0(JROF,JLEV))

    IF (LGRAQ) THEN
      PQT1(JROF,JLEV)=PQT1(JROF,JLEV)&
       &-PDT*(PQT0L(JROF,JLEV)*PUT5(JROF,JLEV)&
       &+PQT5L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PQT0M(JROF,JLEV)*PVT5(JROF,JLEV)&
       &+PQT5M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPO3) THEN
      PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)&
       &-PDT*(PO3T0L(JROF,JLEV)*PUT5(JROF,JLEV)&
       &+PO3T5L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PO3T0M(JROF,JLEV)*PVT5(JROF,JLEV)&
       &+PO3T5M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

  ENDDO
ENDDO

! * Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)&
       &-PDT*(PSVT0L(JROF,JLEV,JVAR)*PUT5(JROF,JLEV)&
       &+PSVT5L(JROF,JLEV,JVAR)*PUT0(JROF,JLEV)&
       &+PSVT0M(JROF,JLEV,JVAR)*PVT5(JROF,JLEV)&
       &+PSVT5M(JROF,JLEV,JVAR)*PVT0(JROF,JLEV))
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

ZBDT=_ZERO_
IF(CDCONF == 'A')THEN
  ZBDT=BETADT
ELSEIF(CDCONF == 'E')THEN
  ZBDT=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    IF (LSIDG) THEN
      ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-_TWO_*PDIVT0(JROF,JLEV))
    ELSE
      ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-_TWO_*PDIVT0(JROF,JLEV))&
       &* RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
    ENDIF
    ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2*PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2*PTT0M(JROF,JLEV)
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=PSPT9L(JROF)-2*PSPT0L(JROF)
  ZSISPM(JROF)=PSPT9M(JROF)-2*PSPT0M(JROF)
ENDDO

IPROFS=KPROF-KSTART+1
CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

IF (LIMPF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV) &
       &-PRCORI(JROF)*(PVT9(JROF,JLEV)-_TWO_*PVT0(JROF,JLEV))
      ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV) &
       &+PRCORI(JROF)*(PUT9(JROF,JLEV)-_TWO_*PUT0(JROF,JLEV))
    ENDDO
  ENDDO
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*_HALF_
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*_HALF_
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*_HALF_
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*_HALF_
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPDYNTL


