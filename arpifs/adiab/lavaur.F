      SUBROUTINE LAVAUR(CDCONF,KPROMA,KSTART,KPROF,KFPASS
     &                 ,KFLEV,KFLSA,KFLEN,KWLAG,KTLAG,KQLAG
     &                 ,LDGPO3,LDADVL,LDADVI,LDADVA,LDNHDYN,KDPSFI
     &                 ,LDVADRES
     &                 ,PDT
     &                 ,PCMSLP0,POROG,PTSUR,PRD,PCORDIH
     &                 ,PEVEL,PUSDP1,PUSDP2,PUSDE1,PUSDE2,PESAP,PESAM
     &                 ,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0 
     &                 ,PTSOL,PQSOL
     &                 ,PUL9,PVL9,PTL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PSVL9
     &                 ,PUL0,PVL0,PTL0,PQL0
     &                 ,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9,PSVZ9
     &                 ,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PAT1,PSVT1
     &                 )

#ifdef DOC
!**** *LAVAUR*   Semi-Lagrangian scheme.
!                Computation of the residual vertical advections
!                 for non-interpolating vertical scheme.

!     Purpose.
!     --------
!          This subroutine computes the residual vertical advections
!          necessary for non-interpolating vertical semi-lagrangian
!          scheme. This routine is coded only for three-time level
!          scheme.

!**   Interface.
!     ----------
!        *CALL* *LAVAUR(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - configuration.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars in grid-point space.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
!          KQLAG   - type of SL discretisation for moisture equation.
!          LDADVL  - advection of liquid water activated.
!          LDADVI  - advection of ice activated.
!          LDADVA  - advection of cloudiness activated.
!          LDNHDYN - .T.: non hydrostatic model; .F.: hydrostatic model.
!          KDPSFI  - 1 if delta m=1 and physics at origin point, 0 otherwise.
!          LDVADRES- .T.: accurate discretisation for vertical res. advections.
!                    .F.: Ritchie discretisation for vertical res. advections.
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     Delta t at the first time-step, 2 Delta t otherwise.
!                    For a two-time level scheme: Delta t.
!          PCMSLP0 - Coefficient for new thermodynamic equation
!          POROG   - orography.
!          PTSUR   - Reference surface temperature (standard atmosphere).
!          PRD     - Dry air constant.
!          PCORDIH - Values for the new thermodynamic eq. at half levels
!          PEVEL   - (etadot dp/deta) at time t on interlayers.
!          PUSDP1  - 1/(delta p)(l) or 1/(delta p)(lbar-1) according to LVADL.
!          PUSDP2  - 1/(delta p)(l) or 1/(delta p)(lbar) according to LVADL.
!          PUSDE1  - 1/(delta eta)(l) or 1/(delta eta)(lbar-1) according 
!                    to LVADL.
!          PUSDE2  - 1/(delta eta)(l) or 1/(delta eta)(lbar) according
!                    to LVADL.
!          PESAP   - 1. + (decentering factor).
!          PESAM   - 1. - (decentering factor).
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PAT0    - cloud fraction at t.
!          PSVT0   - passive scalars at t.
!          PTSOL   - surface temperature.
!          PQSOL   - surface specific humidity.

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
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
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
!          PUZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KWLAG=2 or 3) or at the medium
!                    point (if KWLAG=1) for the wind equation: U-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PVZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KWLAG=2 or 3) or at the medium
!                    point (if KWLAG=1) for the wind equation: V-component.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PTZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KTLAG=2 or 3) or at the medium
!                    point (if KTLAG=1) for the temperature equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PQZ9    - semi-lagrangian quantity to be interpolated at the
!                    origin point (if KQLAG=2) or at the medium
!                    point (if KQLAG=1) for the humidity equation.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PO3Z9   - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the ozone mixing ratio (ECMWF prog. ozone)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PLZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud liquid water (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PIZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud ice water (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PAZ9    - semi-lagrangian quantity to be
!                    interpolated at the origin point for
!                    the cloud fraction (ECMWF prog. cloud scheme)
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PSVZ9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!                    part containing the semi-lagrangian vertical advection
!                    in the case of non interpolating vertical scheme.
!                    (as input contains zero).
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
!          PQT1    - t+dt term and other final point terms
!                    for the humidity equation.
!          PO3T1   - t+dt term and other final point terms
!                    for ozone mixing ratio (EC).
!          PLT1    - t+dt term and other final point terms
!                    for cloud liquid water.
!          PIT1    - t+dt term and other final point terms
!                    for cloud ice.
!          PAT1    - t+dt term and other final point terms
!                    for cloud fraction.
!          PSVT1   - t+dt term and other final point terms
!                    for the passive scalars equation.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after loops 3220 to 3244
!          of the old version of LACDYN. These loops have been recoded
!          according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified OCT 1996 by K. YESSAD:
!          - Eulerian treatment of orography for T eqn: SLNI scheme.
!          - Removal of variable uncentering,
!            arrays PESAP, PESAM become scalar.
!        Modified 98-05-26 by E. Holm : Order of ozone changed in call 
!            and inside routine
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

!     INPUT:
!     t quantities.
      REAL POROG(KPROMA)
      REAL PCORDIH(0:KFLEV)
      REAL PEVEL(KPROMA,0:KFLEV)
      REAL PUSDP1(KPROMA,KFLEV)
      REAL PUSDP2(KPROMA,KFLEV)
      REAL PUSDE1(KFLEV)
      REAL PUSDE2(KFLEV)
      REAL PESAP
      REAL PESAM
      REAL PUT0(KPROMA,KFLEV)
      REAL PVT0(KPROMA,KFLEV)
      REAL PTT0(KPROMA,KFLEV)
      REAL PQT0(KPROMA,KFLEV)
      REAL PO3T0(KPROMA,KFLEV)
      REAL PLT0(KPROMA,KFLEV)
      REAL PIT0(KPROMA,KFLEV)
      REAL PAT0(KPROMA,KFLEV)
      REAL PSVT0(KPROMA,KFLEV,KFPASS)
!     surface quantities.
      REAL PTSOL(KPROMA)
      REAL PQSOL(KPROMA)
!     INPUT/OUTPUT.
!     Quantities for interpolations.
      REAL PUL9(KPROMA,KFLSA:KFLEN)
      REAL PVL9(KPROMA,KFLSA:KFLEN)
      REAL PTL9(KPROMA,KFLSA:KFLEN)
      REAL PQL9(KPROMA,KFLSA:KFLEN)
      REAL PO3L9(KPROMA,KFLSA:KFLEN)
      REAL PLL9(KPROMA,KFLSA:KFLEN)
      REAL PIL9(KPROMA,KFLSA:KFLEN)
      REAL PAL9(KPROMA,KFLSA:KFLEN)
      REAL PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL PUL0(KPROMA,KFLSA:KFLEN)
      REAL PVL0(KPROMA,KFLSA:KFLEN)
      REAL PTL0(KPROMA,KFLSA:KFLEN)
      REAL PQL0(KPROMA,KFLSA:KFLEN)
      REAL PUZ9(KPROMA,KFLSA:KFLEN)
      REAL PVZ9(KPROMA,KFLSA:KFLEN)
      REAL PTZ9(KPROMA,KFLSA:KFLEN)
      REAL PQZ9(KPROMA,KFLSA:KFLEN)
      REAL PO3Z9(KPROMA,KFLSA:KFLEN)
      REAL PLZ9(KPROMA,KFLSA:KFLEN)
      REAL PIZ9(KPROMA,KFLSA:KFLEN)
      REAL PAZ9(KPROMA,KFLSA:KFLEN)
      REAL PSVZ9(KPROMA,KFLSA:KFLEN,KFPASS)
!     t+dt final point provisional quantities.
      REAL PUT1(KPROMA,KFLEV)
      REAL PVT1(KPROMA,KFLEV)
      REAL PTT1(KPROMA,KFLEV)
      REAL PQT1(KPROMA,KFLEV)
      REAL PO3T1(KPROMA,KFLEV)
      REAL PLT1(KPROMA,KFLEV)
      REAL PIT1(KPROMA,KFLEV)
      REAL PAT1(KPROMA,KFLEV)
      REAL PSVT1(KPROMA,KFLEV,KFPASS)

! -----------------------------------------------------------------------------

      ZCMSLP=PCMSLP0/(PRD*PTSUR)

!        1.  TOTAL ADVECTION FROM "ETA(O)" TO "ETA(F)".
!        ----------------------------------------------

!        * Momentum equation, layers 1 to KFLEV-1:

      DO JLEV=1,KFLEV-1
        DO JROF=KSTART,KPROF

          ZED=-PDT*0.25*PEVEL(JROF,JLEV)

          IF (KWLAG.EQ.1) THEN

            PUL0(JROF,JLEV  ) = PUL0(JROF,JLEV)+2.*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PUL0(JROF,JLEV+1) = PUL0(JROF,JLEV+1)+2.*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)
            PVL0(JROF,JLEV  ) = PVL0(JROF,JLEV)+2.*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PVL0(JROF,JLEV+1) = PVL0(JROF,JLEV+1)+2.*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

          ELSEIF (KWLAG.EQ.3) THEN

            PUT1(JROF,JLEV  ) = PUT1(JROF,JLEV)+PESAP*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PUT1(JROF,JLEV+1) = PUT1(JROF,JLEV+1)+PESAP*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PUL0(JROF,JLEV  ) = PUL0(JROF,JLEV)+PESAM*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PUL0(JROF,JLEV+1) = PUL0(JROF,JLEV+1)+PESAM*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PVT1(JROF,JLEV  ) = PVT1(JROF,JLEV)+PESAP*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PVT1(JROF,JLEV+1) = PVT1(JROF,JLEV+1)+PESAP*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PVL0(JROF,JLEV  ) = PVL0(JROF,JLEV)+PESAM*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PVL0(JROF,JLEV+1) = PVL0(JROF,JLEV+1)+PESAM*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

          ELSEIF (KWLAG.EQ.2) THEN

            PUT1(JROF,JLEV  ) = PUT1(JROF,JLEV)+PESAP*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PUT1(JROF,JLEV+1) = PUT1(JROF,JLEV+1)+PESAP*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PUL9(JROF,JLEV  ) = PUL9(JROF,JLEV)+PESAM*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PUL9(JROF,JLEV+1) = PUL9(JROF,JLEV+1)+PESAM*
     &      (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PVT1(JROF,JLEV  ) = PVT1(JROF,JLEV)+PESAP*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PVT1(JROF,JLEV+1) = PVT1(JROF,JLEV+1)+PESAP*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PVL9(JROF,JLEV  ) = PVL9(JROF,JLEV)+PESAM*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PVL9(JROF,JLEV+1) = PVL9(JROF,JLEV+1)+PESAM*
     &      (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)
          ENDIF

        ENDDO
      ENDDO

!        * Temperature equation, layers 1 to KFLEV-1:

      DO JLEV=1,KFLEV-1
        DO JROF=KSTART,KPROF

          ZED=-PDT*0.25*PEVEL(JROF,JLEV)

          IF (KTLAG.EQ.1) THEN

            PTL0(JROF,JLEV  ) = PTL0(JROF,JLEV)+2.*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &      *ZED*PUSDP2(JROF,JLEV)
            PTL0(JROF,JLEV+1) = PTL0(JROF,JLEV+1)+2.*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &      *ZED*PUSDP1(JROF,JLEV+1)

          ELSEIF (KTLAG.EQ.3) THEN

            PTT1(JROF,JLEV  ) = PTT1(JROF,JLEV)+PESAP*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &      *ZED*PUSDP2(JROF,JLEV)
            PTT1(JROF,JLEV+1) = PTT1(JROF,JLEV+1)+PESAP*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &      *ZED*PUSDP1(JROF,JLEV+1)

            PTL0(JROF,JLEV  ) = PTL0(JROF,JLEV)+PESAM*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV) 
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &      *ZED*PUSDP2(JROF,JLEV)
            PTL0(JROF,JLEV+1) = PTL0(JROF,JLEV+1)+PESAM*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &      *ZED*PUSDP1(JROF,JLEV+1)

          ELSEIF (KTLAG.EQ.2) THEN

            PTT1(JROF,JLEV  ) = PTT1(JROF,JLEV)+PESAP*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV) 
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &      *ZED*PUSDP2(JROF,JLEV)
            PTT1(JROF,JLEV+1) = PTT1(JROF,JLEV+1)+PESAP*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &      *ZED*PUSDP1(JROF,JLEV+1)

            PTL9(JROF,JLEV  ) = PTL9(JROF,JLEV)+PESAM*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV) 
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &      *ZED*PUSDP2(JROF,JLEV)
            PTL9(JROF,JLEV+1) = PTL9(JROF,JLEV+1)+PESAM*
     &      (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &      *ZED*PUSDP1(JROF,JLEV+1)

          ENDIF

        ENDDO
      ENDDO

!        * Humidity equation, layers 1 to KFLEV-1:

      DO JLEV=1,KFLEV-1
        DO JROF=KSTART,KPROF

          ZED=-PDT*0.25*PEVEL(JROF,JLEV)

          IF (KQLAG.EQ.1) THEN

            PQL0(JROF,JLEV  ) = PQL0(JROF,JLEV)+2.*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PQL0(JROF,JLEV+1) = PQL0(JROF,JLEV+1)+2.*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

          ELSEIF (KQLAG.EQ.2) THEN

            PQT1(JROF,JLEV  ) = PQT1(JROF,JLEV)+PESAP*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PQT1(JROF,JLEV+1) = PQT1(JROF,JLEV+1)+PESAP*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PQL9(JROF,JLEV  ) = PQL9(JROF,JLEV)+PESAM*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PQL9(JROF,JLEV+1) = PQL9(JROF,JLEV+1)+PESAM*
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

          ENDIF

        ENDDO
      ENDDO

!        * Liquid water, ice and cloudiness equations, layers 1 to KFLEV-1:

      DO JLEV=1,KFLEV-1
        DO JROF=KSTART,KPROF

          ZED=-PDT*0.25*PEVEL(JROF,JLEV)

          IF(LDADVL) THEN
            PLT1(JROF,JLEV  ) = PLT1(JROF,JLEV  )+PESAP*
     &       (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PLT1(JROF,JLEV+1) = PLT1(JROF,JLEV+1)+PESAP*
     &       (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PLL9(JROF,JLEV  ) = PLL9(JROF,JLEV  )+PESAM*
     &       (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PLL9(JROF,JLEV+1) = PLL9(JROF,JLEV+1)+PESAM*
     &       (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)
          ENDIF

          IF(LDADVI) THEN
            PIT1(JROF,JLEV  ) = PIT1(JROF,JLEV  )+PESAP*
     &       (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PIT1(JROF,JLEV+1) = PIT1(JROF,JLEV+1)+PESAP*
     &       (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PIL9(JROF,JLEV  ) = PIL9(JROF,JLEV  )+PESAM*
     &       (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PIL9(JROF,JLEV+1) = PIL9(JROF,JLEV+1)+PESAM*
     &       (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)
          ENDIF

          IF(LDADVA) THEN
            PAT1(JROF,JLEV  ) = PAT1(JROF,JLEV  )+PESAP*
     &       (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PAT1(JROF,JLEV+1) = PAT1(JROF,JLEV+1)+PESAP*
     &       (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PAL9(JROF,JLEV  ) = PAL9(JROF,JLEV  )+PESAM*
     &       (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PAL9(JROF,JLEV+1) = PAL9(JROF,JLEV+1)+PESAM*
     &       (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)
          ENDIF

        ENDDO
      ENDDO

!        * Prognostic ozone equation, layers 1 to KFLEV-1:

      IF (LDGPO3) THEN
        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            ZED=-PDT*0.25*PEVEL(JROF,JLEV)

            PO3T1(JROF,JLEV  ) = PO3T1(JROF,JLEV  )+PESAP*
     &   (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PO3T1(JROF,JLEV+1) = PO3T1(JROF,JLEV+1)+PESAP*
     &   (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

            PO3L9(JROF,JLEV  ) = PO3L9(JROF,JLEV  )+PESAM*
     &   (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*ZED*PUSDP2(JROF,JLEV)
            PO3L9(JROF,JLEV+1) = PO3L9(JROF,JLEV+1)+PESAM*
     &   (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*ZED*PUSDP1(JROF,JLEV+1)

          ENDDO
        ENDDO
      ENDIF

!        * Passive scalars, layers 1 to KFLEV-1:

      DO JVAR=1,KFPASS
        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            ZED=-PDT*0.25*PEVEL(JROF,JLEV)

            PSVT1(JROF,JLEV,JVAR)=PSVT1(JROF,JLEV,JVAR)+PESAP*
     &       (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &       *ZED*PUSDP2(JROF,JLEV)
            PSVT1(JROF,JLEV+1,JVAR)=PSVT1(JROF,JLEV+1,JVAR)+PESAP*
     &       (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &       *ZED*PUSDP1(JROF,JLEV+1)

            PSVL9(JROF,JLEV,JVAR)=PSVL9(JROF,JLEV,JVAR)+PESAM*
     &       (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &       *ZED*PUSDP2(JROF,JLEV)
            PSVL9(JROF,JLEV+1,JVAR)=PSVL9(JROF,JLEV+1,JVAR)+PESAM*
     &       (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &       *ZED*PUSDP1(JROF,JLEV+1)

          ENDDO
        ENDDO
      ENDDO

!        * Anhydrostatic variables, layers 1 to KFLEV-1:

!     IF (LDNHDYN) THEN
!       Not yet coded.
!     ENDIF

      IF (KDPSFI.EQ.1) THEN

!        * Momentum equation, layer KFLEV.

        DO JROF=KSTART,KPROF

          ZEDF2=-0.5*PDT*PEVEL(JROF,KFLEV)
          ZUSOL=0.
          ZVSOL=0.

          IF (KWLAG.EQ.1) THEN

            PUL0(JROF,KFLEV)=PUL0(JROF,KFLEV)+2.*
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PVL0(JROF,KFLEV)=PVL0(JROF,KFLEV)+2.*
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ELSEIF (KWLAG.EQ.2) THEN

            PUT1(JROF,KFLEV)=PUT1(JROF,KFLEV)+PESAP*
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PUL9(JROF,KFLEV)=PUL9(JROF,KFLEV)+PESAM*
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

            PVT1(JROF,KFLEV)=PVT1(JROF,KFLEV)+PESAP*
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PVL9(JROF,KFLEV)=PVL9(JROF,KFLEV)+PESAM*
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ELSEIF (KWLAG.EQ.3) THEN

            PUT1(JROF,KFLEV)=PUT1(JROF,KFLEV)+PESAP*
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PUL0(JROF,KFLEV)=PUL0(JROF,KFLEV)+PESAM*
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

            PVT1(JROF,KFLEV)=PVT1(JROF,KFLEV)+PESAP*
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PVL0(JROF,KFLEV)=PVL0(JROF,KFLEV)+PESAM*
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

        ENDDO

!        * Temperature equation, layer KFLEV.

        ZDCORDISOL=0.5*(PCORDIH(KFLEV)-PCORDIH(KFLEV-1))

        DO JROF=KSTART,KPROF

          ZEDF2=-0.5*PDT*PEVEL(JROF,KFLEV)
          ZTSOL=PTSOL(JROF)

          IF (KTLAG.EQ.1) THEN

            PTL0(JROF,KFLEV)=PTL0(JROF,KFLEV)+2.*
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZEDF2*PUSDP2(JROF,KFLEV)

          ELSEIF (KTLAG.EQ.2) THEN

            PTT1(JROF,KFLEV)=PTT1(JROF,KFLEV)+PESAP*
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZEDF2*PUSDP2(JROF,KFLEV)
            PTL9(JROF,KFLEV)=PTL9(JROF,KFLEV)+PESAM*
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZEDF2*PUSDP2(JROF,KFLEV)

          ELSEIF (KTLAG.EQ.3) THEN

            PTT1(JROF,KFLEV)=PTT1(JROF,KFLEV)+PESAP*
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZEDF2*PUSDP2(JROF,KFLEV)
            PTL0(JROF,KFLEV)=PTL0(JROF,KFLEV)+PESAM*
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

        ENDDO

!        * Humidity equation, layer KFLEV.

        DO JROF=KSTART,KPROF

          ZEDF2=-0.5*PDT*PEVEL(JROF,KFLEV)
          ZQSOL=PQSOL(JROF)

          IF (KQLAG.EQ.1) THEN

            PQL0(JROF,KFLEV)=PQL0(JROF,KFLEV)+2.*
     &       (ZQSOL-PQT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ELSEIF (KQLAG.EQ.2) THEN

            PQT1(JROF,KFLEV)=PQT1(JROF,KFLEV)+PESAP*
     &       (ZQSOL-PQT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PQL9(JROF,KFLEV)=PQL9(JROF,KFLEV)+PESAM*
     &       (ZQSOL-PQT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

        ENDDO

!        * Prognostic ozone equation, layer KFLEV:
!          ZO3SOL is assumed to be equal to PO3T0(.,KFLEV), so
!          vertical advection is zero.

!        * Liquid water, ice and cloudiness equations, layer KFLEV:

        DO JROF=KSTART,KPROF

          ZEDF2=-0.5*PDT*PEVEL(JROF,KFLEV)
          ZLSOL=0.
          ZISOL=0.
          ZASOL=0.

          IF(LDADVL) THEN

            PLT1(JROF,KFLEV)=PLT1(JROF,KFLEV)+PESAP*
     &       (ZLSOL-PLT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PLL9(JROF,KFLEV)=PLL9(JROF,KFLEV)+PESAM*
     &       (ZLSOL-PLT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

          IF(LDADVI) THEN

            PIT1(JROF,KFLEV)=PIT1(JROF,KFLEV)+PESAP*
     &       (ZISOL-PIT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PIL9(JROF,KFLEV)=PIL9(JROF,KFLEV)+PESAM*
     &       (ZISOL-PIT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

          IF(LDADVA) THEN

            PAT1(JROF,KFLEV)=PAT1(JROF,KFLEV)+PESAP*
     &       (ZASOL-PAT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)
            PAL9(JROF,KFLEV)=PAL9(JROF,KFLEV)+PESAM*
     &       (ZASOL-PAT0(JROF,KFLEV))*ZEDF2*PUSDP2(JROF,KFLEV)

          ENDIF

        ENDDO

!        * Passive scalars, layer KFLEV:
!          ZSVSOL is assumed to be equal to PSVT0(.,KFLEV), so
!          vertical advection is zero.

!        * Anhydrostatic variables, layer KFLEV:

!        IF (LDNHDYN) THEN
!          Not yet coded.
!        ENDIF

      ENDIF

!        2.  SUBSTRACTED ADVECTION FROM "ETA(O')" TO "ETA(F)".
!        -----------------------------------------------------

      IF (LDVADRES) THEN

!        2.1  ACCURATE FORMULATION USING ONLY (DELTA P).

!        * Momentum, temperature and humidity equations, layers 1 to KFLEV-1:

        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            ZAD = 0.5 * PEVEL(JROF,JLEV)

            PUZ9(JROF,JLEV  ) = PUZ9(JROF,JLEV)+
     &       (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
            PUZ9(JROF,JLEV+1) = PUZ9(JROF,JLEV+1)+
     &       (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)

            PVZ9(JROF,JLEV  ) = PVZ9(JROF,JLEV)+
     &       (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
            PVZ9(JROF,JLEV+1) = PVZ9(JROF,JLEV+1)+
     &       (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)

            PTZ9(JROF,JLEV  ) = PTZ9(JROF,JLEV)+
     &       (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &       *ZAD*PUSDP2(JROF,JLEV)
            PTZ9(JROF,JLEV+1) = PTZ9(JROF,JLEV+1)+
     &       (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &       *ZAD*PUSDP1(JROF,JLEV+1)

            PQZ9(JROF,JLEV  ) = PQZ9(JROF,JLEV)+
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
            PQZ9(JROF,JLEV+1) = PQZ9(JROF,JLEV+1)+
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)

          ENDDO
        ENDDO

!        * Prognostic ozone equation, layers 1 to KFLEV-1:

        IF(LDGPO3) THEN
          DO JLEV=1,KFLEV-1
            DO JROF=KSTART,KPROF

              ZAD = 0.5 * PEVEL(JROF,JLEV)

              PO3Z9(JROF,JLEV  ) = PO3Z9(JROF,JLEV)
     &         +(PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))
     &         *ZAD*PUSDP2(JROF,JLEV)
              PO3Z9(JROF,JLEV+1) = PO3Z9(JROF,JLEV+1)
     &         +(PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))
     &         *ZAD*PUSDP1(JROF,JLEV+1)

            ENDDO
          ENDDO
        ENDIF

!        * Liquid water, ice and cloudiness equations, layers 1 to KFLEV-1:

        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            ZAD = 0.5 * PEVEL(JROF,JLEV)

            IF(LDADVL) THEN
              PLZ9(JROF,JLEV  ) = PLZ9(JROF,JLEV)+(PLT0(JROF,JLEV+1)
     &         -PLT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
              PLZ9(JROF,JLEV+1) = PLZ9(JROF,JLEV+1)+(PLT0(JROF,JLEV+1)
     &         -PLT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)
            ENDIF

            IF(LDADVI) THEN
              PIZ9(JROF,JLEV  ) = PIZ9(JROF,JLEV)+(PIT0(JROF,JLEV+1)
     &         -PIT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
              PIZ9(JROF,JLEV+1) = PIZ9(JROF,JLEV+1)+(PIT0(JROF,JLEV+1)
     &         -PIT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)
            ENDIF

            IF(LDADVA) THEN
              PAZ9(JROF,JLEV  ) = PAZ9(JROF,JLEV)+(PAT0(JROF,JLEV+1)
     &         -PAT0(JROF,JLEV))*ZAD*PUSDP2(JROF,JLEV)
              PAZ9(JROF,JLEV+1) = PAZ9(JROF,JLEV+1)+(PAT0(JROF,JLEV+1)
     &         -PAT0(JROF,JLEV))*ZAD*PUSDP1(JROF,JLEV+1)
            ENDIF

          ENDDO
        ENDDO

!        * Passive scalars, layers 1 to KFLEV-1:

        DO JVAR=1,KFPASS
          DO JLEV=1,KFLEV-1
            DO JROF=KSTART,KPROF

              ZAD=     0.5 *PEVEL(JROF,JLEV)

              PSVZ9(JROF,JLEV,JVAR)=PSVZ9(JROF,JLEV,JVAR)+
     &         (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &         *ZAD*PUSDP2(JROF,JLEV)
              PSVZ9(JROF,JLEV+1,JVAR)=PSVZ9(JROF,JLEV+1,JVAR)+
     &         (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &         *ZAD*PUSDP1(JROF,JLEV+1)

            ENDDO
          ENDDO
        ENDDO

!        * Anhydrostatic variables, layers 1 to KFLEV-1:

!        IF (LDNHDYN) THEN
!          Not yet coded.
!        ENDIF

        IF (KDPSFI.EQ.1) THEN

!           * Momentum, temperature and humidity equations, layer KFLEV:

          ZDCORDISOL=0.5*(PCORDIH(KFLEV)-PCORDIH(KFLEV-1))

          DO JROF=KSTART,KPROF

            ZADF2=PEVEL(JROF,KFLEV)
            ZUSOL=0.
            ZVSOL=0.
            ZTSOL=PTSOL(JROF)
            ZQSOL=PQSOL(JROF)

            PUZ9(JROF,KFLEV)=PUZ9(JROF,KFLEV)+
     &       (ZUSOL-PUT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)
            PVZ9(JROF,KFLEV)=PVZ9(JROF,KFLEV)+
     &       (ZVSOL-PVT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)

            PTZ9(JROF,KFLEV)=PTZ9(JROF,KFLEV)+
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *ZADF2*PUSDP2(JROF,KFLEV)

            PQZ9(JROF,KFLEV)=PQZ9(JROF,KFLEV)+
     &       (ZQSOL-PQT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)

          ENDDO

!           * Prognostic ozone, layer KFLEV:
!             ZO3SOL is assumed to be equal to PO3T0(.,KFLEV), so
!             vertical advection is zero.

!           * Liquid water, ice and cloudiness equations, layer KFLEV:

          DO JROF=KSTART,KPROF

            ZADF2=PEVEL(JROF,KFLEV)
            ZLSOL=0.
            ZISOL=0.
            ZASOL=0.

            IF(LDADVL) THEN
              PLZ9(JROF,KFLEV)=PLZ9(JROF,KFLEV)+
     &         (ZLSOL-PLT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)
            ENDIF

            IF(LDADVI) THEN
              PIZ9(JROF,KFLEV)=PIZ9(JROF,KFLEV)+
     &         (ZISOL-PIT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)
            ENDIF

            IF(LDADVA) THEN
              PAZ9(JROF,KFLEV)=PAZ9(JROF,KFLEV)+
     &         (ZASOL-PAT0(JROF,KFLEV))*ZADF2*PUSDP2(JROF,KFLEV)
            ENDIF

          ENDDO

!           * Passive scalars, layer KFLEV:
!             ZSVSOL is assumed to be equal to PSVT0(.,KFLEV), so
!             vertical advection is zero.

!           * Anhydrostatic variables, layer KFLEV:

!           IF (LDNHDYN) THEN
!             Not yet coded.
!           ENDIF

        ENDIF

      ELSE

!        2.2  ORIGINAL FORMULATION (RITCHIE) USING (DELTA P) AND (DELTA ETA).

!        * Momentum, temperature and humidity equations, layers 1 to KFLEV-1:

        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            PUZ9(JROF,JLEV  ) = PUZ9(JROF,JLEV)+
     &       (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*PUSDE2(JLEV)
            PUZ9(JROF,JLEV+1) = PUZ9(JROF,JLEV+1)+
     &       (PUT0(JROF,JLEV+1)-PUT0(JROF,JLEV))*PUSDE1(JLEV+1)

            PVZ9(JROF,JLEV  ) = PVZ9(JROF,JLEV)+
     &       (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*PUSDE2(JLEV)
            PVZ9(JROF,JLEV+1) = PVZ9(JROF,JLEV+1)+
     &       (PVT0(JROF,JLEV+1)-PVT0(JROF,JLEV))*PUSDE1(JLEV+1)

            PTZ9(JROF,JLEV  ) = PTZ9(JROF,JLEV)+
     &       (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*POROG(JROF))
     &       *PUSDE2(JLEV)
            PTZ9(JROF,JLEV+1) = PTZ9(JROF,JLEV+1)+
     &       (PTT0(JROF,JLEV+1)-PTT0(JROF,JLEV)
     &       +ZCMSLP*(PCORDIH(JLEV+1)-PCORDIH(JLEV))*POROG(JROF))
     &       *PUSDE1(JLEV+1)

            PQZ9(JROF,JLEV  ) = PQZ9(JROF,JLEV)+
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*PUSDE2(JLEV)
            PQZ9(JROF,JLEV+1) = PQZ9(JROF,JLEV+1)+
     &       (PQT0(JROF,JLEV+1)-PQT0(JROF,JLEV))*PUSDE1(JLEV+1)

          ENDDO
        ENDDO

!        * Prognostic ozone, layers 1 to KFLEV-1:

        IF (LDGPO3) THEN
          DO JLEV=1,KFLEV-1
            DO JROF=KSTART,KPROF

              PO3Z9(JROF,JLEV  ) = PO3Z9(JROF,JLEV)+
     &         (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*PUSDE2(JLEV)
              PO3Z9(JROF,JLEV+1) = PO3Z9(JROF,JLEV+1)+
     &         (PO3T0(JROF,JLEV+1)-PO3T0(JROF,JLEV))*PUSDE1(JLEV+1)

            ENDDO
          ENDDO
        ENDIF

!        * Liquid water, ice and cloudiness equations, layers 1 to KFLEV-1:

        DO JLEV=1,KFLEV-1
          DO JROF=KSTART,KPROF

            IF(LDADVL) THEN
              PLZ9(JROF,JLEV  ) = PLZ9(JROF,JLEV)+
     &         (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*PUSDE2(JLEV)
              PLZ9(JROF,JLEV+1) = PLZ9(JROF,JLEV+1)+
     &         (PLT0(JROF,JLEV+1)-PLT0(JROF,JLEV))*PUSDE1(JLEV+1)
            ENDIF

            IF(LDADVI) THEN
              PIZ9(JROF,JLEV  ) = PIZ9(JROF,JLEV)+
     &         (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*PUSDE2(JLEV)
              PIZ9(JROF,JLEV+1) = PIZ9(JROF,JLEV+1)+
     &         (PIT0(JROF,JLEV+1)-PIT0(JROF,JLEV))*PUSDE1(JLEV+1)
            ENDIF

            IF(LDADVA) THEN
              PAZ9(JROF,JLEV  ) = PAZ9(JROF,JLEV)+
     &         (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*PUSDE2(JLEV)
              PAZ9(JROF,JLEV+1) = PAZ9(JROF,JLEV+1)+
     &         (PAT0(JROF,JLEV+1)-PAT0(JROF,JLEV))*PUSDE1(JLEV+1)
            ENDIF

          ENDDO
        ENDDO

!        * Passive scalars, layers 1 to KFLEV-1:

        DO JVAR=1,KFPASS
          DO JLEV=1,KFLEV-1
            DO JROF=KSTART,KPROF

              PSVZ9(JROF,JLEV,JVAR)=PSVZ9(JROF,JLEV,JVAR)+
     &         (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &         *PUSDE2(JLEV)
              PSVZ9(JROF,JLEV+1,JVAR)=PSVZ9(JROF,JLEV+1,JVAR)+
     &         (PSVT0(JROF,JLEV+1,JVAR)-PSVT0(JROF,JLEV,JVAR))
     &         *PUSDE1(JLEV+1)

            ENDDO
          ENDDO
        ENDDO

!        * Anhydrostatic variables, layers 1 to KFLEV-1:

!        IF (LDNHDYN) THEN
!          Not yet coded.
!        ENDIF

        IF (KDPSFI.EQ.1) THEN

!           * Momentum, temperature and humidity equations, layer KFLEV:

          ZDCORDISOL=0.5*(PCORDIH(KFLEV)-PCORDIH(KFLEV-1))

          DO JROF=KSTART,KPROF

            ZUSOL = 0.
            ZVSOL = 0.
            ZTSOL = PTSOL(JROF)
            ZQSOL = PQSOL(JROF)

            PUZ9(JROF,KFLEV)=PUZ9(JROF,KFLEV)+
     &       (ZUSOL-PUT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)

            PVZ9(JROF,KFLEV)=PVZ9(JROF,KFLEV)+
     &       (ZVSOL-PVT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)

            PTZ9(JROF,KFLEV)=PTZ9(JROF,KFLEV)+
     &       (ZTSOL-PTT0(JROF,KFLEV)+ZCMSLP*ZDCORDISOL*POROG(JROF))
     &       *2.*PUSDE2(KFLEV)

            PQZ9(JROF,KFLEV)=PQZ9(JROF,KFLEV)+
     &       (ZQSOL-PQT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)

          ENDDO

!           * Prognostic ozone, layer KFLEV:
!             ZO3SOL is assumed to be equal to PO3T0(.,KFLEV), so
!             vertical advection is zero.

!           * Liquid water, ice and cloudiness equations, layer KFLEV:

          DO JROF=KSTART,KPROF

            ZLSOL=0.
            ZISOL=0.
            ZASOL=0.

            IF(LDADVL) THEN
              PLZ9(JROF,KFLEV)=PLZ9(JROF,KFLEV)+
     &         (ZLSOL-PLT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)
            ENDIF

            IF(LDADVI) THEN
              PIZ9(JROF,KFLEV)=PIZ9(JROF,KFLEV)+
     &         (ZISOL-PIT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)
            ENDIF

            IF(LDADVA) THEN
              PAZ9(JROF,KFLEV)=PAZ9(JROF,KFLEV)+
     &         (ZASOL-PAT0(JROF,KFLEV))*2.*PUSDE2(KFLEV)
            ENDIF

          ENDDO

!           * Passive scalars, layer KFLEV:
!             ZSVSOL is assumed to be equal to PSVT0(.,KFLEV), so
!             vertical advection is zero.

!           * Anhydrostatic variables, layer KFLEV:

!           IF (LDNHDYN) THEN
!             Not yet coded.
!           ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAVAUR


