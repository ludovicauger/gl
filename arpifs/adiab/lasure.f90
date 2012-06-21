SUBROUTINE LASURE(CDCONF,PBETADT,LDSIDG &
                 &,KPROMA,KSTART,KPROF,KFLEV,PSTRET,PDT,PVESL &
                 &,LDSPL,LDSPI,LDSPA,LDGPL,LDGPI,LDGPA,LDADVAMV &
                 &,LDVENIN,LDVADL,LDVADRES &
                 &,LDEPHYS,LDMPHYS,LDAGPHY,KNDPSFI,LD2TLFF &
                 &,PGM,PVETAH,PVETAF,PRDELP,PRES0,PRES0F &
                 &,PDTS2,PBETA,PBT &
                 &,LDADVL,LDADVI,LDADVA,KDPSFI,LD2TLFF1 &
                 &,PBDT,PREDIV,PESGP,PESGM &
                 &,PUSDE1,PUSDE2,PUSDP1,PUSDP2 &
                 &)

#ifdef DOC
!**** *LASURE*   Semi-Lagrangian scheme.
!                Set-up for other subroutines called by LACDYN.

!     Purpose.
!     --------
!       Computes some intermediate quantities necessary in the other
!       subroutines called by LACDYN.

!**   Interface.
!     ----------
!        *CALL* *LASURE(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - configuration.
!          PBETADT - semi-implicit scheme coefficient.
!          LDSIDG  - .T./.F.: semi-implicit scheme with unreduced/reduced
!                    divergence.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          PSTRET  - stretching coefficient.
!          PDT     - time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; 2*time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PVESL   - uncentering factor.
!          LDSPL   - .T./.F.: Spectral computations/No spectral computations
!                    on liquid water.
!          LDSPI   - .T./.F.: Spectral computations/No spectral computations
!                    on ice.
!          LDSPA   - .T./.F.: Spectral computations/No spectral computations
!                    on cloudiness.
!          LDGPL   - .T./.F.: Grid-pt computations/No grid-pt computations
!                    on liquid water.
!          LDGPI   - .T./.F.: Grid-pt computations/No grid-pt computations
!                    on ice.
!          LDGPA   - .T./.F.: Grid-pt computations/No grid-pt computations
!                    on cloudiness.
!          LDADVAMV- .T./.F.: advection/no advection of liquid water, ice,
!                    cloudiness.
!          LDVENIN - .T./.F.: Vertical non-interpolating/vertical interpolating
!                    SL scheme.
!          LDVADL  - .T./.F.: Residual vertical advections using 
!                    layer/interlayer (delta p) and (delta eta).
!          LDVADRES- .T./.F.: Accurate/Original Ritchie formulation for
!                    vertical residual advections.
!          LDEPHYS - .T./.F.: ECMWF physics/no ECMWF physics activated.
!          LDMPHYS - .T./.F.: MF physics/no MF physics activated.
!          LDAGPHY - .T./.F.: Physics at final/origin point.
!          KNDPSFI - option "delta m = kndpsfi".
!          LD2TLFF - option "refined evaluation of the origin point for
!                    Coriolis term".
!          PGM     - mapping factor.
!          PVETAH  - hybrid vertical coordinate eta on half layers.
!          PVETAF  - hybrid vertical coordinate eta on full layers.
!          PRDELP  - 1/(delta p) on full layers.
!          PRES0   - pressure at time t on half layers.
!          PRES0F  - pressure at time t on full layers.

!        OUTPUT:
!          PDTS2   - 0.5*PDT.
!          PBETA   - PBETADT or zero according to the value of CDCONF.
!          PBT     - PDTS2*PBETA.
!          LDADVL  - advection of liquid water activated.
!          LDADVI  - advection of ice activated.
!          LDADVA  - activation of cloudiness activated.
!          KDPSFI  - option "delta m = 1" activated in computation of
!                    vertical residual advections, according to value of
!                    KNDPSFI, CDCONF and some physics switches.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          PBDT    - PBT or PBT*(c**2/GM**2) according to LDSIDG.
!          PREDIV  - 1. or c**2/GM**2 according to LDSIDG.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PUSDE1  - 1/(delta eta)(l) or 1/(delta eta)(lbar-1) according
!                    to LDVADL.
!          PUSDE2  - 1/(delta eta)(l) or 1/(delta eta)(lbar) according
!                    to LDVADL.
!          PUSDP1  - 1/(delta p)(l) or 1/(delta p)(lbar-1) according to LDVADL.
!          PUSDP2  - 1/(delta p)(l) or 1/(delta p)(lbar) according to LDVADL.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-lagrangian scheme.

!     Externals.
!     ----------
!           none. 
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old part one of LACDYN. 
!        Loops are rewritten according to F90 norms.

!     Modifications.
!     --------------
!        Original : JULY 1995.
!        Clive Temperton 96-03-06 : Time-filtering removed from 2TL scheme
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        K. YESSAD (July 1998): cleaning
!         - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!         - merge of VESLA and VESL into VESL
!         - declare all dummy arguments
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
REAL_B,INTENT(IN) ::  PBETADT
LOGICAL,INTENT(IN) ::  LDSIDG
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
REAL_B,INTENT(IN) ::  PSTRET
REAL_B,INTENT(IN) ::  PDT
REAL_B,INTENT(IN) ::  PVESL
LOGICAL,INTENT(IN) ::  LDSPL
LOGICAL,INTENT(IN) ::  LDSPI
LOGICAL,INTENT(IN) ::  LDSPA
LOGICAL,INTENT(IN) ::  LDGPL
LOGICAL,INTENT(IN) ::  LDGPI
LOGICAL,INTENT(IN) ::  LDGPA
LOGICAL,INTENT(IN) ::  LDADVAMV
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDVADL
LOGICAL,INTENT(IN) ::  LDVADRES
LOGICAL,INTENT(IN) ::  LDEPHYS
LOGICAL,INTENT(IN) ::  LDMPHYS
LOGICAL,INTENT(IN) ::  LDAGPHY
INTEGER_M,INTENT(IN) ::  KNDPSFI
LOGICAL,INTENT(IN) ::  LD2TLFF
REAL_B,INTENT(IN) ::  PGM   (KPROMA)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PRES0F(KPROMA,KFLEV)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PDTS2
REAL_B,INTENT(OUT) ::  PBETA
REAL_B,INTENT(OUT) ::  PBT
LOGICAL,INTENT(OUT) ::  LDADVL
LOGICAL,INTENT(OUT) ::  LDADVI
LOGICAL,INTENT(OUT) ::  LDADVA
INTEGER_M,INTENT(OUT) ::  KDPSFI
LOGICAL,INTENT(OUT) ::  LD2TLFF1
REAL_B,INTENT(OUT) ::  PBDT(KPROMA)
REAL_B,INTENT(OUT) ::  PREDIV(KPROMA)
REAL_B,INTENT(OUT) ::  PESGP
REAL_B,INTENT(OUT) ::  PESGM
REAL_B,INTENT(OUT) ::  PUSDE1(KFLEV)
REAL_B,INTENT(OUT) ::  PUSDE2(KFLEV)
REAL_B,INTENT(OUT) ::  PUSDP1(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PUSDP2(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

!     * Time step.

PDTS2 = _HALF_*PDT
PBETA = _ZERO_
IF (CDCONF == 'A'.OR.CDCONF == 'B') THEN
  PBETA = PBETADT
ELSEIF (CDCONF == 'E'.OR.CDCONF == 'F'.OR.CDCONF == 'M') THEN
  PBETA = _ZERO_
ENDIF
PBT = PDTS2*PBETA

IF (LDSIDG) THEN
  DO JROF=KSTART,KPROF
    PBDT(JROF)  = PBT
    PREDIV(JROF)= _ONE_
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
    PBDT(JROF)  = PBT*PSTRET*PSTRET/(PGM(JROF)*PGM(JROF))
    PREDIV(JROF)= PSTRET*PSTRET/(PGM(JROF)*PGM(JROF))
  ENDDO
ENDIF

!     * ( 1 + uncentering factor ) and other quantities linked with
!       uncentering factor.

PESGP = _ONE_ + PVESL
PESGM = _ONE_ - PVESL

!     * Switches for advection of liquid water, ice and cloudiness.

LDADVL = .FALSE.
LDADVI = .FALSE.
LDADVA = .FALSE.
IF (LDADVAMV) THEN
  IF(LDSPL.OR.LDGPL) LDADVL = .TRUE.
  IF(LDSPI.OR.LDGPI) LDADVI = .TRUE.
  IF(LDSPA.OR.LDGPA) LDADVA = .TRUE.
ENDIF

!     * 1/(delta p) and 1/(delta eta) for vertical non interpolating scheme.

IF (LDVENIN) THEN
  IF (LDVADL) THEN
    DO JLEV=1,KFLEV
      IF (.NOT.LDVADRES) THEN
        PUSDE1(JLEV)=_HALF_/(PVETAH(JLEV)-PVETAH(JLEV-1))
        PUSDE2(JLEV)=_HALF_/(PVETAH(JLEV)-PVETAH(JLEV-1))
      ENDIF
      DO JROF=KSTART,KPROF
        PUSDP1(JROF,JLEV)=PRDELP(JROF,JLEV)
        PUSDP2(JROF,JLEV)=PRDELP(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=2,KFLEV-1
      IF (.NOT.LDVADRES) THEN
        PUSDE1(JLEV)=_HALF_/(PVETAF(JLEV)-PVETAF(JLEV-1))
        PUSDE2(JLEV)=_HALF_/(PVETAF(JLEV+1)-PVETAF(JLEV))
      ENDIF
      DO JROF=KSTART,KPROF
        PUSDP1(JROF,JLEV)=_ONE_/(PRES0F(JROF,JLEV)-PRES0F(JROF,JLEV-1))
        PUSDP2(JROF,JLEV)=_ONE_/(PRES0F(JROF,JLEV+1)-PRES0F(JROF,JLEV))
      ENDDO
    ENDDO
    IF (.NOT.LDVADRES) THEN
      PUSDE1(1)=0.25_JPRB/PVETAF(1)
      PUSDE2(1)=_HALF_/(PVETAF(2)-PVETAF(1))
    ENDIF
    DO JROF=KSTART,KPROF
      PUSDP1(JROF,1)=_HALF_/PRES0F(JROF,1)
      PUSDP2(JROF,1)=_ONE_/(PRES0F(JROF,2)-PRES0F(JROF,1))
    ENDDO
    IF (.NOT.LDVADRES) THEN
      PUSDE1(KFLEV)=_HALF_/(PVETAF(KFLEV)-PVETAF(KFLEV-1))
      PUSDE2(KFLEV)=0.25_JPRB/(_ONE_-PVETAF(KFLEV))
    ENDIF
    DO JROF=KSTART,KPROF
      PUSDP1(JROF,KFLEV)=_ONE_/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))
      PUSDP2(JROF,KFLEV)=_HALF_/(PRES0(JROF,KFLEV)-PRES0F(JROF,KFLEV))
    ENDDO
  ENDIF
ENDIF

!     * Switch to activate option "delta m = 1".

IF (LDEPHYS.OR.LDMPHYS) THEN
  IF (.NOT.LDAGPHY .AND. CDCONF /= 'E' .AND. CDCONF /= 'F') THEN
    KDPSFI = KNDPSFI
  ELSE
    KDPSFI = 0
  ENDIF
ELSE
  KDPSFI = 0
ENDIF

!     * Switch to activate two additional interpolations for refined
!       computation of Coriolis term.

LD2TLFF1=LD2TLFF.AND.(LDMPHYS.OR.LDEPHYS).AND.(.NOT.LDAGPHY)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LASURE
