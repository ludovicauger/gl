SUBROUTINE CPDYN(CDCONF &
 &,KPROMA,KSTART,KPROF,KFPASS,PDT &
 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0,PTSOL,PQSOL &
 &,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M &
 &,PLT0L,PLT0M,PIT0L,PIT0M,PSPT0L,PSPT0M,PSVT0L,PSVT0M &
 &,PUT9,PVT9 &
 &,PDIVT9,PTT9L,PTT9M,PSPT9L,PSPT9M &
 &,PRCORI,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL,PSGRTL,PSGRTM &
 &,PRES0,PRDELP,PKAP &
 &,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPT1,PSVT1 &
 &,PUSIC,PVSIC,PTSIC,PSPSIC)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGRAQ    ,&
            &LGPL     ,LGPI     ,LSPO3    ,LSPL     ,LSPI
USE YOMCST   , ONLY : RD       ,RETV
USE YOMCT0   , ONLY : LSPRT    ,LSIDG    ,LRUBC    ,LRFRIC
USE YOMDYN   , ONLY : NLOSP    ,BETADT   ,LADVAMV  ,RKRF    ,LIMPF
USE YOMGEM   , ONLY : RSTRET
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMVX    , ONLY : VCFL

#ifdef DOC

!**** *CPDYN* - dynamic grid point calculations.

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space.

!**   Interface.
!     ----------
!        *CALL* *CPDYN(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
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
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PVORT0  - vorticity at t.
!          PDIVT0  - divergence at t.
!          PSVT0   - passive scalars at t.
!          PTSOL   - surface temperature.
!          PQSOL   - surface specific humidity.
!          PUT0L   - zonal derivative of U-wind at t.
!          PVT0L   - zonal derivative of V-wind at t.
!          PTT0L   - zonal derivative of T at t.
!          PTT0M   - meridian derivative of T at t.
!          PQT0L   - zonal derivative of q at t.
!          PQT0M   - meridian derivative of q at t.
!          PO3T0L  - zonal derivative of thermodynamic ozon at t.
!          PO3T0M  - meridian derivative of thermodynamic ozon at t.
!          PLT0L   - zonal derivative of liquid water at t.
!          PLT0M   - meridian derivative of liquid water at t.
!          PIT0L   - zonal derivative of ice at t.
!          PIT0M   - meridian derivative of ice at t.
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
!          PLT1    - t+dt term for the liquid water equation.
!                    (as input contains the non lagged physics).
!          PIT1    - t+dt term for the ice equation.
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
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified 91-11-01 by F Rabier (U V formulation)
!        Modified 92-03-25 by V. Ducrocq and L. Spacek (vertical advection)
!        Modified 92-05-25 by D. Giard (no deltam if adiab. NNMI iteration)
!        Modified 92-07-08 by V. Ducrocq (introduction of a curvature term
!         in the U equation, and KGL1,KGL2,PRATATX in the call)
!        Modified 92-09-16 by D. Giard (deltam with NNMI and physics skipped)
!        Modified 92-10-30 by D. Giard (CDCONF='M' for diab. NNMI iteration)
!        Modified 92-11-16 by M. Hamrud ( semi-implicit corr. returned
!                                        separately, PUSIC etc.)
!        Modified 92-12-11 by K. YESSAD (surface specific humidity
!                necessary to compute vertical advection of q in the case
!                "delta m=1" is now an input dummy argument (PQSOL) computed
!                in CPQSOL).
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                                        with not reduced divergence.
!        Modified 93-09-06 by E.Bazile (Liquid Water)
!        Modified 94-05-13 by C. Temperton : spectral RT option
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        Modified 96-02-20 by L. Isaksen (Adapted for Message Passing)
!        Modified 98-01-08 by E. Holm (Ozone included)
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
REAL_B,INTENT(IN)      :: PUT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVORT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PDIVT0(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSVT0(KPROMA,NFLEVG,KFPASS)
REAL_B,INTENT(IN)      :: PTSOL(KPROMA)
REAL_B,INTENT(IN)      :: PQSOL(KPROMA)
REAL_B,INTENT(IN)      :: PUT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PQT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PO3T0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PLT0M(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0L(KPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PIT0M(KPROMA,NFLEVG)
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
REAL_B,INTENT(INOUT)   :: PLT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PIT1(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT)   :: PSPT1(KPROMA)
REAL_B,INTENT(INOUT)   :: PSVT1(KPROMA,NFLEVG,KFPASS)

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PUSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PVSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PTSIC(KPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSPSIC(KPROMA)

! * LOCAL REAL ARRAYS:
REAL_B :: ZR0   (KPROMA,NFLEVG)
REAL_B :: ZSID  (KPROMA,NFLEVG)
REAL_B :: ZSIDL (KPROMA,NFLEVG)
REAL_B :: ZSIDM (KPROMA,NFLEVG)
REAL_B :: ZSISP (KPROMA       )
REAL_B :: ZSISPL(KPROMA       )
REAL_B :: ZSISPM(KPROMA       )
REAL_B :: ZSIT  (KPROMA,NFLEVG)
REAL_B :: ZSITL (KPROMA,NFLEVG)
REAL_B :: ZSITM (KPROMA,NFLEVG)
REAL_B :: ZTT0L (KPROMA,NFLEVG)
REAL_B :: ZTT0M (KPROMA,NFLEVG)

! * LOCAL REAL SCALARS:
REAL_B :: ZBDT, ZED

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPROFS, JLEV, JROF, JVAR


!     ------------------------------------------------------------------

!*       1.    INTERMEDIATE QUANTITIES FOR EQUATIONS RHS
!              -----------------------------------------


!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------

! * U,V,T,q,O3,ql,qi:
!   Layers 1 to nflevg-1.

DO JLEV=1,NFLEVG-1
  DO JROF=KSTART,KPROF
    ZED=PDT*_HALF_*PEVEL(JROF,JLEV)
    VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
    PUT1(JROF,JLEV  )=PUT1(JROF,JLEV  )+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PUT1(JROF,JLEV+1)=PUT1(JROF,JLEV+1)+&
     &(PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PVT1(JROF,JLEV  )=PVT1(JROF,JLEV  )+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PVT1(JROF,JLEV+1)=PVT1(JROF,JLEV+1)+&
     &(PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PTT1(JROF,JLEV  )=PTT1(JROF,JLEV  )+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PTT1(JROF,JLEV+1)=PTT1(JROF,JLEV+1)+&
     &(PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    PQT1(JROF,JLEV  )=PQT1(JROF,JLEV  )+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV  )
    PQT1(JROF,JLEV+1)=PQT1(JROF,JLEV+1)+&
     &(PQT0(JROF,JLEV  )-PQT0(JROF,JLEV+1))&
     &*ZED*PRDELP(JROF,JLEV+1)

    IF (LSPO3) THEN
      PO3T1(JROF,JLEV  )=PO3T1(JROF,JLEV  )+&
       &(PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV  )
      PO3T1(JROF,JLEV+1)=PO3T1(JROF,JLEV+1)+&
       &(PO3T0(JROF,JLEV  )-PO3T0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV+1)
    ENDIF

    IF ((LGPL.OR.LSPL).AND.LADVAMV) THEN
      PLT1(JROF,JLEV  )=PLT1(JROF,JLEV  )+&
       &(PLT0(JROF,JLEV  )-PLT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV  )
      PLT1(JROF,JLEV+1)=PLT1(JROF,JLEV+1)+&
       &(PLT0(JROF,JLEV  )-PLT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV+1)
    ENDIF

    IF ((LGPI.OR.LSPI).AND.LADVAMV) THEN
      PIT1(JROF,JLEV  )=PIT1(JROF,JLEV  )+&
       &(PIT0(JROF,JLEV  )-PIT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV  )
      PIT1(JROF,JLEV+1)=PIT1(JROF,JLEV+1)+&
       &(PIT0(JROF,JLEV  )-PIT0(JROF,JLEV+1))&
       &*ZED*PRDELP(JROF,JLEV+1)

    ENDIF
  ENDDO
ENDDO

! * U,V,T,q,O3,ql,qi:
!   Bottom layer.

IF ((LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY) THEN
  IF ( NDPSFI == 1.AND. CDCONF /= 'E' .AND. CDCONF /= 'F' ) THEN
    DO JROF=KSTART,KPROF
      ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
      PUT1(JROF,NFLEVG) =PUT1(JROF,NFLEVG) + ZED* PUT0(JROF,NFLEVG)
      PVT1(JROF,NFLEVG) =PVT1(JROF,NFLEVG) + ZED* PVT0(JROF,NFLEVG)
      PTT1(JROF,NFLEVG) =PTT1(JROF,NFLEVG) -&
       &ZED* (PTSOL(JROF) - PTT0(JROF,NFLEVG))
      PQT1(JROF,NFLEVG) =PQT1(JROF,NFLEVG) -&
       &ZED* (PQSOL(JROF) - PQT0(JROF,NFLEVG))
      IF (LSPO3) THEN
        PO3T1(JROF,NFLEVG) =PO3T1(JROF,NFLEVG) + ZED*PO3T0(JROF,NFLEVG)
      ENDIF
      IF ((LGPL.OR.LSPL).AND.LADVAMV) THEN
        PLT1(JROF,NFLEVG) =PLT1(JROF,NFLEVG) + ZED*PLT0(JROF,NFLEVG)
      ENDIF
      IF ((LGPI.OR.LSPI).AND.LADVAMV) THEN
        PIT1(JROF,NFLEVG) =PIT1(JROF,NFLEVG) + ZED*PIT0(JROF,NFLEVG)
      ENDIF
    ENDDO

  ENDIF
ENDIF

! * Passive scalars.
!   Layers 1 to nflevg-1.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG-1
    DO JROF=KSTART,KPROF
      ZED=PDT*_HALF_*PEVEL(JROF,JLEV)

      PSVT1(JROF,JLEV  ,JVAR)=PSVT1(JROF,JLEV  ,JVAR)+&
       &(PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED*PRDELP(JROF,JLEV  )
      PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+&
       &(PSVT0(JROF,JLEV  ,JVAR)-PSVT0(JROF,JLEV+1,JVAR))&
       &*ZED*PRDELP(JROF,JLEV+1)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

IF (LSPRT) THEN
  CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PQT0,PIT0,PLT0,ZSITL,ZR0,ZSITM)
! (ZSITL and ZSITM used as scratch space)
  DO JLEV=1,NFLEVG
    IF(LGRAQ) THEN
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         &*PQT0L(JROF,JLEV))/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         &*PQT0M(JROF,JLEV))/ZR0(JROF,JLEV)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    TEMPORAL ADVANCE: ADD EXPLICIT RHS PART OTHER THAN ADVECTION.
!              -------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT*PSGRTL(JROF,JLEV)
    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PDT*PSGRTM(JROF,JLEV)
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     &+PDT*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL(JROF,JLEV)
  ENDDO
ENDDO

! * Rayleigh friction
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PDT* RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF (NLOSP == 0) THEN
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF) &
   & -PDT*PSDVBC(KSTART:KPROF,NFLEVG)/PRES0(KSTART:KPROF,NFLEVG)
ELSE
  PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)-PDT*PSDVBC(KSTART:KPROF,NFLEVG)
ENDIF

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL ADVECTION.
!              ---------------------

! * U,V,T,q,O3,ql,qi:

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF

    PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
     &+PDT* ((PVORT0(JROF,JLEV)+PRCORI(JROF))*PVT0(JROF,JLEV)&
     &-PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &+PKENE(JROF,JLEV)*PRATATX(JROF))

    PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
     &+PDT* (-PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
     &-PRCORI(JROF)*PUT0(JROF,JLEV)&
     &-PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
     &+PVT0(JROF,JLEV)*PUT0L(JROF,JLEV)&
     &-PKENE(JROF,JLEV)*PRATATH(JROF))

    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
     &-PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &+ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))

    IF(LGRAQ) THEN
      PQT1(JROF,JLEV)=PQT1(JROF,JLEV)&
       &-PDT*(PQT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PQT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPO3) THEN
      PO3T1(JROF,JLEV)=PO3T1(JROF,JLEV)&
       &-PDT*(PO3T0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PO3T0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPL.AND.LGRAQ.AND.LADVAMV) THEN
      PLT1(JROF,JLEV)=PLT1(JROF,JLEV)&
       &-PDT*(PLT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PLT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF

    IF (LSPI.AND.LGRAQ.AND.LADVAMV) THEN
      PIT1(JROF,JLEV)=PIT1(JROF,JLEV)&
       &-PDT*(PIT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       &+PIT0M(JROF,JLEV)*PVT0(JROF,JLEV))
    ENDIF
  ENDDO
ENDDO

! * Passive scalars.

DO JVAR=1,KFPASS
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)&
       &-PDT*(PSVT0L(JROF,JLEV,JVAR)*PUT0(JROF,JLEV)&
       &+PSVT0M(JROF,JLEV,JVAR)*PVT0(JROF,JLEV))
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT.
!              --------------

ZBDT=_ZERO_
IF (CDCONF == 'A'.OR.CDCONF == 'B') THEN
  ZBDT=BETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  ZBDT=_ZERO_
ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    IF (LSIDG) THEN
      ZSID(JROF,JLEV)=PDIVT9(JROF,JLEV)-_TWO_*PDIVT0(JROF,JLEV)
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

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPDYN
