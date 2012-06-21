SUBROUTINE LAVABO(KPROMA,KPROMNH &
                 &,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KFPASS &
                 &,KLOSP,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG &
                 &,LDDAORG,LDNHDYN,LDVENIN,LDSLPHY,LD2TLFF1 &
                 &,LDADVO3,LDADVL,LDADVI,LDADVA &
                 &,PUL9,PVL9,PTL9,PDATL9,PQL9,PO3L9,PLL9,PIL9,PAL9 &
                 &,PCL9,PDACL9,PSVL9 &
                 &,PSVDL9,PSPDL9,PYL9                           &
                 &,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0 &
                 &,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9 &
                 &,PSVZ9 &
                 &,PURL0,PVRL0,PWRL0,PURL9,PVRL9 &
                 &,PULP9,PVLP9,PTLP9,PQLP9,PO3LP9,PLLP9,PILP9,PALP9)

#ifdef DOC
!**** *LAVABO*   Semi-Lagrangian scheme.
!                VAlues at the BOundaries: Upper and lower extrapolations.

!     Purpose.
!     --------
!          This subroutine do upper and lower extrapolations of
!          semi-lagrangian quantities for extra-levels JLEV=0
!          and JLEV=KFLEV+1.

!**   Interface.
!     ----------
!        *CALL* *LAVABO(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension for NH variables.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - last precomputed level.
!          KFLSA   - first level for dimensioning.
!          KFLEN   - last level for dimensioning.
!          KFPASS  - number of passive scalars.
!          KLOSP   - 0 for ln(ps) and 1 for ps as prognostic variable.
!          KVLAG   - type of discretization of continuity equation.
!          KWLAG   - type of discretization of momentum equations.
!          KTLAG   - type of discretization of temperature equation.
!          KQLAG   - type of discretization of moisture equation.
!          KSVDLAG - type of discretization of vertical divergence equation.
!          KSPDLAG - type of discretization of pressure departure equation.
!          LDDAORG - .T.: doubly sp.averaged orography
!                    .F.: no double sp.averaging of orography.
!          LDNHDYN - Non-hydrostatic dynamics
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LDSLPHY - .T.: split physics tendencies
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDADVO3 - Advection of thermodynamical ozone.
!          LDADVL  - Advection of cloud liquid water.
!          LDADVI  - Advection of cloud ice.
!          LDADVA  - Advection of cloudiness.

!        INPUT/OUTPUT:
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!          PDATL9  - corrective quantity to be interpolated at the
!                    origin point for T-eqn. with doubly sp.averaged orography.
!          PQL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC).
!          PLL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud liquid water.
!          PIL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud ice water.
!          PAL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud fraction.
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!          PDACL9  - 3D corrective quantity to be interpolated at the
!                    origin point for the continuity eqn. with doubly 
!                    sp.averaged orography.
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the vertical divergence equations.
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the pressure departure equations.
!          PYL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for Y-term s.-i. scheme iterations in
!                    non-hydrostatic.
!          PUL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KTLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KTLAG=3,
!                    for the temperature equation.
!          PQL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point for the moisture equation.
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!          PSVDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSVDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSVDLAG=3,
!                    for the vertical divergence equation.
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSPDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSPDLAG=3,
!                    for the pressure departure equation.
!          PUZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KWLAG=2 or 3) or at the medium
!                    point (if KWLAG=1) for the wind equation: U-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PVZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KWLAG=2 or 3) or at the medium
!                    point (if KWLAG=1) for the wind equation: V-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PTZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KTLAG=2 or 3) or at the medium
!                    point (if KTLAG=1) for the temperature equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PQZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KQLAG=2) or at the medium
!                    point (if KQLAG=1) for the humidity equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PO3Z9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC):
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PLZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud liquid water:
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PIZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud ice water:
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PAZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud fraction:
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PSVZ9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PULP9   - additional quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PVLP9   - additional quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PTLP9   - additional quantity in T eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PQLP9   - additional quantity in q eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PO3LP9  - additional quantity in ozone eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PLLP9   - additional quantity in ql eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PILP9   - additional quantity in qi eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).
!          PALP9   - additional quantity in qa eqn for split physics to be
!                    interpolated at the origin point (if LDSLPHY=.T. only).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           None
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation Part I  Chapter 3
!                                  Part II Chapter 5 and 6

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine
!          CPLGDY1 coded by Maurice IMBARD.

!     Modifications.
!     --------------
!        Original : APRIL 1992.
!        Modified by K. YESSAD: NOVEMBER 1992.
!        Modified by K. YESSAD: DECEMBER 1992
!                 (non interpolating vertical scheme).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified in AUGUST 1995 by K. YESSAD:
!           - Accurate formulation for two-time level SL scheme.
!           - Second order uncentering for two-time level SL scheme.
!           - DO loops recoded according to F90 norms.
!        Modified 96-05-24 by R. Bubnova & M. Janousek: non-hydrostatic
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        K. YESSAD 98-05-06: new quantities PURL9 and PVRL9 if LD2TLFF1=.T..
!        K. YESSAD (July 1998): cleaning
!         - F90 writing (for more efficiency and readability).
!         - removal of options requiring an anterior point.
!        Modified 98-05-26 by E. Holm : Order of ozone changed in call
!                                      and inside routine.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-08-16 by C. Temperton: removed KVINTSL (redundant) 
!        Modified 00-02-24 by M. Szczech: ozone - LDGPO3 -> LDADVO3.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT.
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMNH
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KLOSP
INTEGER_M,INTENT(IN) ::  KVLAG
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
INTEGER_M,INTENT(IN) ::  KQLAG
INTEGER_M,INTENT(IN) ::  KSVDLAG
INTEGER_M,INTENT(IN) ::  KSPDLAG
LOGICAL,INTENT(IN) ::  LDDAORG
LOGICAL,INTENT(IN) ::  LDNHDYN
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDSLPHY
LOGICAL,INTENT(IN) ::  LD2TLFF1
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LDADVL
LOGICAL,INTENT(IN) ::  LDADVI
LOGICAL,INTENT(IN) ::  LDADVA

!     INPUT/OUTPUT.
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PDATL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PLL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PIL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PAL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PDACL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PSVDL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSPDL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PYL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PCL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVDL0(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSPDL0(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3Z9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PLZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PIZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PAZ9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVZ9(KPROMA,KFLSA:KFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PURL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PWRL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PURL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVRL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PULP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3LP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PLLP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PILP9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PALP9(KPROMA,KFLSA:KFLEN)

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

!        1.1   U,V,T,q,O3,ql,qi,neb and passive scalars.

  PURL0(KSTART:KPROF,0)=_ZERO_
  PVRL0(KSTART:KPROF,0)=_ZERO_
  PWRL0(KSTART:KPROF,0)=_ZERO_
  PURL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVRL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  PWRL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF (LD2TLFF1) THEN
    PURL9(KSTART:KPROF,0)=_ZERO_
    PVRL9(KSTART:KPROF,0)=_ZERO_
    PURL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PVRL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  ENDIF
  PUL9(KSTART:KPROF,0)=_ZERO_
  PVL9(KSTART:KPROF,0)=_ZERO_
  PTL9(KSTART:KPROF,0)=_ZERO_
  IF (LDDAORG) THEN
    PDATL9(KSTART:KPROF,0)=_ZERO_
  ENDIF
  PQL9(KSTART:KPROF,0)=_ZERO_
  IF(LDADVO3) PO3L9(KSTART:KPROF,0)=_ZERO_
  IF(LDADVL) PLL9(KSTART:KPROF,0)=_ZERO_
  IF(LDADVI) PIL9(KSTART:KPROF,0)=_ZERO_
  IF(LDADVA) PAL9(KSTART:KPROF,0)=_ZERO_
  IF (KWLAG /= 2) THEN
    PUL0(KSTART:KPROF,0)=_ZERO_
    PVL0(KSTART:KPROF,0)=_ZERO_
  ENDIF
  IF (KTLAG /= 2) PTL0(KSTART:KPROF,0)=_ZERO_
  IF (LDVENIN.AND.KQLAG == 1) PQL0(KSTART:KPROF,0)=_ZERO_
  PUL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PVL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  PTL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF (LDDAORG) THEN
    PDATL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  ENDIF
  PQL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF(LDADVO3) PO3L9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF(LDADVL) PLL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF(LDADVI) PIL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF(LDADVA) PAL9(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF (KWLAG /= 2) THEN
    PUL0(KSTART:KPROF,KFLEV+1)=_ZERO_
    PVL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  ENDIF
  IF (KTLAG /= 2) PTL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF (LDVENIN.AND.KQLAG == 1) PQL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  IF (LDNHDYN) THEN
    PSVDL9(KSTART:KPROF,0) = _ZERO_
    PSPDL9(KSTART:KPROF,0) = _ZERO_
    PSVDL9(KSTART:KPROF,KFLEV+1) = _ZERO_
    PSPDL9(KSTART:KPROF,KFLEV+1) = _ZERO_
    IF (KSVDLAG /= 2) THEN
      PSVDL0(KSTART:KPROF,0) = _ZERO_
      PSVDL0(KSTART:KPROF,KFLEV+1) = _ZERO_
    ENDIF
    IF (KSPDLAG /= 2) THEN
      PSPDL0(KSTART:KPROF,0) = _ZERO_
      PSPDL0(KSTART:KPROF,KFLEV+1) = _ZERO_
    ENDIF
    PYL9(KSTART:KPROF,0) = _ZERO_
    PYL9(KSTART:KPROF,KFLEV+1) = _ZERO_
  ENDIF
  PSVL9(KSTART:KPROF,0,1:KFPASS)=_ZERO_
  PSVL9(KSTART:KPROF,KFLEV+1,1:KFPASS)=_ZERO_

  IF( LDSLPHY ) THEN
    PULP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PVLP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PTLP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PQLP9(KSTART:KPROF,KFLEV+1)=_ZERO_

    IF(LDADVO3) PO3LP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVL) PLLP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVI) PILP9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVA) PALP9(KSTART:KPROF,KFLEV+1)=_ZERO_
  ENDIF


  IF (LDVENIN) THEN
    PUZ9(KSTART:KPROF,0)=_ZERO_
    PVZ9(KSTART:KPROF,0)=_ZERO_
    PTZ9(KSTART:KPROF,0)=_ZERO_
    PQZ9(KSTART:KPROF,0)=_ZERO_
    IF(LDADVO3) PO3Z9(KSTART:KPROF,0)=_ZERO_
    IF(LDADVL) PLZ9(KSTART:KPROF,0)=_ZERO_
    IF(LDADVI) PIZ9(KSTART:KPROF,0)=_ZERO_
    IF(LDADVA) PAZ9(KSTART:KPROF,0)=_ZERO_
    PUZ9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PVZ9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PTZ9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PQZ9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVO3) PO3Z9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVL) PLL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVI) PIL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF(LDADVA) PAL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    PSVZ9(KSTART:KPROF,0,1:KFPASS)=_ZERO_
    PSVZ9(KSTART:KPROF,KFLEV+1,1:KFPASS)=_ZERO_
  ENDIF

!        1.2   Continuity equation terms.

  IF (KVLAG == 1) THEN
    PCL0(KSTART:KPROF,0)=_ZERO_
    PCL0(KSTART:KPROF,KFLEV+1)=_ZERO_
  ELSEIF (KVLAG == 2.OR.KVLAG == 3) THEN
    PCL9(KSTART:KPROF,0)=_ZERO_
    PCL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    IF (LDDAORG) THEN
      PDACL9(KSTART:KPROF,0)=_ZERO_
      PDACL9(KSTART:KPROF,KFLEV+1)=_ZERO_
    ENDIF
  ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAVABO



