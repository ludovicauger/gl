      SUBROUTINE LAVABO(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KFPASS
     &                 ,KLOSP,KVLAG,KWLAG,KTLAG,KQLAG,KSVDLAG,KSPDLAG
     &                 ,KVINTSL,LDNHDYN,LDVENIN,LD2TLFF1
     &                 ,LDADVL,LDADVI,LDADVA,LDGPO3,LD2TLAW,LD2TLAT
     &                 ,KNODEC
     &                 ,PUL9,PVL9,PTL9,PQL9,PLL9,PIL9,PAL9,PO3L9,PCL9
     &                 ,PSVL9
     &                 ,PSVDL9,PSPDL9,PYL9                           
     &                 ,PUL0,PVL0,PTL0,PQL0,PCL0,PSVDL0,PSPDL0
     &                 ,PUL99,PVL99,PTL99,PCL99
     &                 ,PUZ9,PVZ9,PTZ9,PQZ9,PLZ9,PIZ9,PAZ9,PO3Z9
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
!          LDADVL  - Advection of cloud liquid water.
!          LDADVI  - Advection of cloud ice.
!          LDADVA  - Advection of cloudiness.
!          LDGPO3  - prognostic ozone (grid-point) (EC).
!          LD2TLAW - .T./.F.: Accurate/conventional 2TL SL scheme for wind eq.
!          LD2TLAT - .T./.F.: Accurate/conventional 2TL SL scheme for T eq.
!          KNODEC  - Order of the decentering (1 or 2).

!        INPUT/OUTPUT:
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!          PQL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!          PLL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud liquid water.
!          PIL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud ice water.
!          PAL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the cloud fraction.
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC).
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
!                    medium point for the vertical divergence equation.
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point for the pressure departure equation.
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!          PUL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: U-component.
!          PVL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: V-component.
!          PTL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the temperature equation.
!          PCL99   - 3D semi-lagrangian quantity to be interpolated at the
!                    anterior point for the continuity equation.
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
!          PO3Z9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC):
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
!           - Second order decentering for two-time level SL scheme.
!           - DO loops recoded according to F90 norms.
!        Modified 96-05-24 by R. Bubnova & M. Janousek: non-hydrostatic
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        K. YESSAD 98-05-06: new quantities PURL9 and PVRL9 if LD2TLFF1=.T..
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT/OUTPUT.
      REAL PUL9(KPROMA,KFLSA:KFLEN)
      REAL PVL9(KPROMA,KFLSA:KFLEN)
      REAL PTL9(KPROMA,KFLSA:KFLEN)
      REAL PQL9(KPROMA,KFLSA:KFLEN)
      REAL PLL9(KPROMA,KFLSA:KFLEN)
      REAL PIL9(KPROMA,KFLSA:KFLEN)
      REAL PAL9(KPROMA,KFLSA:KFLEN)
      REAL PO3L9(KPROMA,KFLSA:KFLEN)
      REAL PCL9(KPROMA,KFLSA:KFLEN)
      REAL PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL PSVDL9(KPROMA,KFLSA:KFLEN)
      REAL PSPDL9(KPROMA,KFLSA:KFLEN)
      REAL PYL9(KPROMA,KFLSA:KFLEN)
      REAL PUL0(KPROMA,KFLSA:KFLEN)
      REAL PVL0(KPROMA,KFLSA:KFLEN)
      REAL PTL0(KPROMA,KFLSA:KFLEN)
      REAL PQL0(KPROMA,KFLSA:KFLEN)
      REAL PCL0(KPROMA,KFLSA:KFLEN)
      REAL PSVDL0(KPROMA,KFLSA:KFLEN)
      REAL PSPDL0(KPROMA,KFLSA:KFLEN)
      REAL PUL99(KPROMA,KFLSA:KFLEN)
      REAL PVL99(KPROMA,KFLSA:KFLEN)
      REAL PTL99(KPROMA,KFLSA:KFLEN)
      REAL PCL99(KPROMA,KFLSA:KFLEN)
      REAL PUZ9(KPROMA,KFLSA:KFLEN)
      REAL PVZ9(KPROMA,KFLSA:KFLEN)
      REAL PTZ9(KPROMA,KFLSA:KFLEN)
      REAL PQZ9(KPROMA,KFLSA:KFLEN)
      REAL PLZ9(KPROMA,KFLSA:KFLEN)
      REAL PIZ9(KPROMA,KFLSA:KFLEN)
      REAL PAZ9(KPROMA,KFLSA:KFLEN)
      REAL PO3Z9(KPROMA,KFLSA:KFLEN)
      REAL PSVZ9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL PURL0(KPROMA,KFLSA:KFLEN)
      REAL PVRL0(KPROMA,KFLSA:KFLEN)
      REAL PWRL0(KPROMA,KFLSA:KFLEN)
      REAL PURL9(KPROMA,KFLSA:KFLEN)
      REAL PVRL9(KPROMA,KFLSA:KFLEN)

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

      IF (KVINTSL.EQ.1) THEN

!        1.1   U,V,T,q,ql,qi,neb and passive scalars.

        DO JROF=KSTART,KPROF
          PURL0(JROF,0)=0.
          PVRL0(JROF,0)=0.
          PWRL0(JROF,0)=0.
          PURL0(JROF,KFLEV+1)=0.
          PVRL0(JROF,KFLEV+1)=0.
          PWRL0(JROF,KFLEV+1)=0.
          IF (LD2TLFF1) THEN
            PURL9(JROF,0)=0.
            PVRL9(JROF,0)=0.
            PURL9(JROF,KFLEV+1)=0.
            PVRL9(JROF,KFLEV+1)=0.
          ENDIF
          PUL9(JROF,0)=0.
          PVL9(JROF,0)=0.
          PTL9(JROF,0)=0.
          PQL9(JROF,0)=0.
          IF(LDADVL) PLL9(JROF,0)=0.
          IF(LDADVI) PIL9(JROF,0)=0.
          IF(LDADVA) PAL9(JROF,0)=0.
          IF(LDGPO3) PO3L9(JROF,0)=0.
          IF (KWLAG.NE.2) THEN
            PUL0(JROF,0)=0.
            PVL0(JROF,0)=0.
          ENDIF
          IF (KTLAG.NE.2) PTL0(JROF,0)=0.
          IF (LDVENIN.AND.KQLAG.EQ.1) PQL0(JROF,0)=0.
          PUL9(JROF,KFLEV+1)=0.
          PVL9(JROF,KFLEV+1)=0.
          PTL9(JROF,KFLEV+1)=0.
          PQL9(JROF,KFLEV+1)=0.
          IF(LDADVL) PLL9(JROF,KFLEV+1)=0.
          IF(LDADVI) PIL9(JROF,KFLEV+1)=0.
          IF(LDADVA) PAL9(JROF,KFLEV+1)=0.
          IF(LDGPO3) PO3L9(JROF,KFLEV+1)=0.
          IF (KWLAG.NE.2) THEN
            PUL0(JROF,KFLEV+1)=0.
            PVL0(JROF,KFLEV+1)=0.
          ENDIF
          IF (KTLAG.NE.2) PTL0(JROF,KFLEV+1)=0.
          IF (LDVENIN.AND.KQLAG.EQ.1) PQL0(JROF,KFLEV+1)=0.
          IF (LDNHDYN) THEN
            PSVDL9(JROF,0) = 0.
            PSPDL9(JROF,0) = 0.
            PSVDL9(JROF,KFLEV+1) = 0.
            PSPDL9(JROF,KFLEV+1) = 0.
            IF (KSVDLAG.NE.2) THEN
              PSVDL0(JROF,0) = 0.
              PSVDL0(JROF,KFLEV+1) = 0.
            ENDIF
            IF (KSPDLAG.NE.2) THEN
              PSPDL0(JROF,0) = 0.
              PSPDL0(JROF,KFLEV+1) = 0.
            ENDIF
            PYL9(JROF,0) = 0.
            PYL9(JROF,KFLEV+1) = 0.
          ENDIF
        ENDDO

        DO JROF=KSTART,KPROF
          IF (LD2TLAW.OR.(KNODEC.EQ.2)) THEN
            PUL99(JROF,0)=0.
            PVL99(JROF,0)=0.
            PUL99(JROF,KFLEV+1)=0.
            PVL99(JROF,KFLEV+1)=0.
          ENDIF
          IF (LD2TLAT.OR.(KNODEC.EQ.2)) THEN
            PTL99(JROF,0)=0.
            PTL99(JROF,KFLEV+1)=0.
          ENDIF
        ENDDO

        DO JVAR=1,KFPASS
          DO JROF=KSTART,KPROF
            PSVL9(JROF,0,JVAR)=0.
            PSVL9(JROF,KFLEV+1,JVAR)=0.
          ENDDO
        ENDDO

        IF (LDVENIN) THEN

          DO JROF=KSTART,KPROF
            PUZ9(JROF,0)=0.
            PVZ9(JROF,0)=0.
            PTZ9(JROF,0)=0.
            PQZ9(JROF,0)=0.
            IF(LDADVL) PLZ9(JROF,0)=0.
            IF(LDADVI) PIZ9(JROF,0)=0.
            IF(LDADVA) PAZ9(JROF,0)=0.
            IF(LDGPO3) PO3Z9(JROF,0)=0.
            PUZ9(JROF,KFLEV+1)=0.
            PVZ9(JROF,KFLEV+1)=0.
            PTZ9(JROF,KFLEV+1)=0.
            PQZ9(JROF,KFLEV+1)=0.
            IF(LDADVL) PLL9(JROF,KFLEV+1)=0.
            IF(LDADVI) PIL9(JROF,KFLEV+1)=0.
            IF(LDADVA) PAL9(JROF,KFLEV+1)=0.
            IF(LDGPO3) PO3Z9(JROF,KFLEV+1)=0.
          ENDDO

          DO JVAR=1,KFPASS
            DO JROF=KSTART,KPROF
              PSVZ9(JROF,0,JVAR)=0.
              PSVZ9(JROF,KFLEV+1,JVAR)=0.
            ENDDO
          ENDDO

        ENDIF

!        1.2   Continuity equation terms.

        IF (KVLAG.EQ.1) THEN

          DO JROF=KSTART,KPROF
            PCL0(JROF,0)=0.
            PCL0(JROF,KFLEV+1)=0.
          ENDDO

        ELSEIF (KVLAG.EQ.2.OR.KVLAG.EQ.3) THEN

          DO JROF=KSTART,KPROF
            PCL9(JROF,0)=0.
            PCL9(JROF,KFLEV+1)=0.
            IF (KNODEC.EQ.2) THEN
              PCL99(JROF,0)=0.
              PCL99(JROF,KFLEV+1)=0.
            ENDIF
          ENDDO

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


