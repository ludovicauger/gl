      SUBROUTINE LAVABO(KPROMA,KPROMNH
     &                 ,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KFPASS
     &                 ,KLOSP,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG
     &                 ,KVINTSL,LDNHDYN,LDVENIN,LD2TLFF1
     &                 ,LDGPO3,LDADVL,LDADVI,LDADVA
     &                 ,PUL9,PVL9,PTL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PCL9
     &                 ,PSVL9
     &                 ,PSVDL9,PSPDL9,PYL9                           
     &                 ,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0
     &                 ,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9
     &                 ,PSVZ9
     &                 ,PURL0,PVRL0,PWRL0,PURL9,PVRL9)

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
!          KVINTSL - type of vertical extrapolation:
!                     1: no use of top and bottom quantities.
!                     2: use of top and bottom quantities (not yet implemented).
!          LDNHDYN - Non-hydrostatic dynamics
!          LDVENIN - .T.: non interpolating vertical scheme.
!                    .F.: interpolating vertical scheme.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDGPO3  - prognostic ozone (grid-point) (EC).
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
!          PSVDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSVDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSVDLAG=3,
!                    for the vertical divergence equation.
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSPDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSPDLAG=3,
!                    for the pressure departure equation.
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT.
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KPROMNH
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFLEV
      INTEGER,INTENT(IN) ::  KFLSA
      INTEGER,INTENT(IN) ::  KFLEN
      INTEGER,INTENT(IN) ::  KFPASS
      INTEGER,INTENT(IN) ::  KLOSP
      INTEGER,INTENT(IN) ::  KVLAG
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KTLAG
      INTEGER,INTENT(IN) ::  KQLAG
      INTEGER,INTENT(IN) ::  KSVDLAG
      INTEGER,INTENT(IN) ::  KSPDLAG
      INTEGER,INTENT(IN) ::  KVINTSL
      LOGICAL,INTENT(IN) ::  LDNHDYN
      LOGICAL,INTENT(IN) ::  LDVENIN
      LOGICAL,INTENT(IN) ::  LD2TLFF1
      LOGICAL,INTENT(IN) ::  LDGPO3
      LOGICAL,INTENT(IN) ::  LDADVL
      LOGICAL,INTENT(IN) ::  LDADVI
      LOGICAL,INTENT(IN) ::  LDADVA

!     INPUT/OUTPUT.
      REAL,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PLL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PIL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PAL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL,INTENT(INOUT) ::  PSVDL9(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSPDL9(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PYL9(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PQL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PCL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVDL0(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSPDL0(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PUZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PTZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PQZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PO3Z9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PLZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PIZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PAZ9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVZ9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL,INTENT(INOUT) ::  PURL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVRL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PWRL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PURL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVRL9(KPROMA,KFLSA:KFLEN)

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

      IF (KVINTSL.EQ.1) THEN

!        1.1   U,V,T,q,O3,ql,qi,neb and passive scalars.

        PURL0(KSTART:KPROF,0)=0.
        PVRL0(KSTART:KPROF,0)=0.
        PWRL0(KSTART:KPROF,0)=0.
        PURL0(KSTART:KPROF,KFLEV+1)=0.
        PVRL0(KSTART:KPROF,KFLEV+1)=0.
        PWRL0(KSTART:KPROF,KFLEV+1)=0.
        IF (LD2TLFF1) THEN
          PURL9(KSTART:KPROF,0)=0.
          PVRL9(KSTART:KPROF,0)=0.
          PURL9(KSTART:KPROF,KFLEV+1)=0.
          PVRL9(KSTART:KPROF,KFLEV+1)=0.
        ENDIF
        PUL9(KSTART:KPROF,0)=0.
        PVL9(KSTART:KPROF,0)=0.
        PTL9(KSTART:KPROF,0)=0.
        PQL9(KSTART:KPROF,0)=0.
        IF(LDGPO3) PO3L9(KSTART:KPROF,0)=0.
        IF(LDADVL) PLL9(KSTART:KPROF,0)=0.
        IF(LDADVI) PIL9(KSTART:KPROF,0)=0.
        IF(LDADVA) PAL9(KSTART:KPROF,0)=0.
        IF (KWLAG.NE.2) THEN
          PUL0(KSTART:KPROF,0)=0.
          PVL0(KSTART:KPROF,0)=0.
        ENDIF
        IF (KTLAG.NE.2) PTL0(KSTART:KPROF,0)=0.
        IF (LDVENIN.AND.KQLAG.EQ.1) PQL0(KSTART:KPROF,0)=0.
        PUL9(KSTART:KPROF,KFLEV+1)=0.
        PVL9(KSTART:KPROF,KFLEV+1)=0.
        PTL9(KSTART:KPROF,KFLEV+1)=0.
        PQL9(KSTART:KPROF,KFLEV+1)=0.
        IF(LDGPO3) PO3L9(KSTART:KPROF,KFLEV+1)=0.
        IF(LDADVL) PLL9(KSTART:KPROF,KFLEV+1)=0.
        IF(LDADVI) PIL9(KSTART:KPROF,KFLEV+1)=0.
        IF(LDADVA) PAL9(KSTART:KPROF,KFLEV+1)=0.
        IF (KWLAG.NE.2) THEN
          PUL0(KSTART:KPROF,KFLEV+1)=0.
          PVL0(KSTART:KPROF,KFLEV+1)=0.
        ENDIF
        IF (KTLAG.NE.2) PTL0(KSTART:KPROF,KFLEV+1)=0.
        IF (LDVENIN.AND.KQLAG.EQ.1) PQL0(KSTART:KPROF,KFLEV+1)=0.
        IF (LDNHDYN) THEN
          PSVDL9(KSTART:KPROF,0) = 0.
          PSPDL9(KSTART:KPROF,0) = 0.
          PSVDL9(KSTART:KPROF,KFLEV+1) = 0.
          PSPDL9(KSTART:KPROF,KFLEV+1) = 0.
          IF (KSVDLAG.NE.2) THEN
            PSVDL0(KSTART:KPROF,0) = 0.
            PSVDL0(KSTART:KPROF,KFLEV+1) = 0.
          ENDIF
          IF (KSPDLAG.NE.2) THEN
            PSPDL0(KSTART:KPROF,0) = 0.
            PSPDL0(KSTART:KPROF,KFLEV+1) = 0.
          ENDIF
          PYL9(KSTART:KPROF,0) = 0.
          PYL9(KSTART:KPROF,KFLEV+1) = 0.
        ENDIF
        PSVL9(KSTART:KPROF,0,1:KFPASS)=0.
        PSVL9(KSTART:KPROF,KFLEV+1,1:KFPASS)=0.

        IF (LDVENIN) THEN
          PUZ9(KSTART:KPROF,0)=0.
          PVZ9(KSTART:KPROF,0)=0.
          PTZ9(KSTART:KPROF,0)=0.
          PQZ9(KSTART:KPROF,0)=0.
          IF(LDGPO3) PO3Z9(KSTART:KPROF,0)=0.
          IF(LDADVL) PLZ9(KSTART:KPROF,0)=0.
          IF(LDADVI) PIZ9(KSTART:KPROF,0)=0.
          IF(LDADVA) PAZ9(KSTART:KPROF,0)=0.
          PUZ9(KSTART:KPROF,KFLEV+1)=0.
          PVZ9(KSTART:KPROF,KFLEV+1)=0.
          PTZ9(KSTART:KPROF,KFLEV+1)=0.
          PQZ9(KSTART:KPROF,KFLEV+1)=0.
          IF(LDGPO3) PO3Z9(KSTART:KPROF,KFLEV+1)=0.
          IF(LDADVL) PLL9(KSTART:KPROF,KFLEV+1)=0.
          IF(LDADVI) PIL9(KSTART:KPROF,KFLEV+1)=0.
          IF(LDADVA) PAL9(KSTART:KPROF,KFLEV+1)=0.
          PSVZ9(KSTART:KPROF,0,1:KFPASS)=0.
          PSVZ9(KSTART:KPROF,KFLEV+1,1:KFPASS)=0.
        ENDIF

!        1.2   Continuity equation terms.

        IF (KVLAG.EQ.1) THEN
          PCL0(KSTART:KPROF,0)=0.
          PCL0(KSTART:KPROF,KFLEV+1)=0.
        ELSEIF (KVLAG.EQ.2.OR.KVLAG.EQ.3) THEN
          PCL9(KSTART:KPROF,0)=0.
          PCL9(KSTART:KPROF,KFLEV+1)=0.
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       2.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              USING PHYSICS OUTPUTS CORRESPONDING TO TOP AND
!              BOTTOM VALUES.
!              ----------------------------------------------

      IF (KVINTSL.EQ.2) THEN

!     Not yet implemented.

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAVABO


