      SUBROUTINE LATTEX(KPROMA,KPROMNH,KSTART,KPROF,KFPASS,KFLEV,KFLSA
     &                 ,KFLEN,KWLAG,KTLAG,KSPDLAG,KSVDLAG
     &                 ,LDADVL,LDADVI,LDADVA,LDGPO3,LDNHDYN,LDCORAN
     &                 ,PDTS2,PBT,PBDT,PXI
     &                 ,KSTEP,LDTWOTL,LDSETTLS
     &                 ,LDADVF,LD2TLFF,LDPLANE,LDRFRIC
     &                 ,PCMMIW,PCMORW,PCMANW,PCMMIT,PCMORT,PCMANT
     &                 ,KNODEC,PESGP,PESGM,PESGA,PESAP,PESAM,PESAA
     &                 ,PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0
     &                 ,PGAGT9L,PGAGT9M,PTOD9,PSPDS9,PLPD9
     &                 ,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,PCMSLP0
     &                 ,POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF
     &                 ,PVETAH,PRATAX,PRATAH
     &                 ,PKAP,PVVEL,PRDELP,PEVEL,PKRF
     &                 ,P3DIVG,PTNDPD,PTNDVD
     &                 ,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PAT0,PO3T0,PSVT0
     &                 ,PSPDT0,PSVDT0
     &                 ,PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,PAT9,PO3T9,PSVT9
     &                 ,PSPDT9,PSVDT9
     &                 ,PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PSVDNLT9
     &                 ,PUL0,PVL0,PTL0,PSPDL0,PSVDL0
     &                 ,PUL9,PVL9,PTL9,PQL9,PLL9,PIL9,PAL9,PO3L9,PSVL9
     &                 ,PSPDL9,PSVDL9
     &                 ,PUL99,PVL99,PTL99
     &                 ,PUT1,PVT1,PTT1,PSPDT1,PSVDT1
     &                 ,PUSI,PVSI,PTSI,PSPDSI,PSVDSI
     &                 )

#ifdef DOC
!**** *LATTEX*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.

!     Purpose.
!     --------
!          This subroutine computes the equation quantities to be
!          interpolated at each grid-point 
!          of the colocation grid (Gauss grid and poles at all levels), 
!          except for the derivative terms of CUD-5 scheme and the
!          residual vertical advections of non interpolating vertical
!          scheme. The terms considered here are the explicit terms and
!          the explicit part of the semi-implicit scheme (terms
!          previously computed in LASSIE or LANHSI).
!          Equations considered here are equations for tri-dimensional
!          variables: momentum, temperature, moisture, liquid water, ice,
!          cloudiness, passive scalar and anhydrostatic variables
!          (rescaled pressure departure "P-hat" and rescaled pseudo
!          vertical divergence "d") equations.

!**   Interface.
!     ----------
!        *CALL* *LATTEX(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension of some nh working arrays (KPROMA if
!                    LNHDYN). 
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars in grid-point space.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
!          KSPDLAG - type of SL discretisation for "P-hat" equation.
!          KSVDLAG - type of SL discretisation for "d" equation.
!          LDADVL  - advection of liquid water activated.
!          LDADVI  - advection of ice activated.
!          LDADVA  - advection of cloudiness activated.
!          LDGPO3  - prognostic ozone (grid-point) (EC).
!          LDNHDYN - .T.: non hydrostatic model; .F.: hydrostatic model.
!          LDCORAN - .T.: analytical computation of 2*Omega*Vec*r if LDADVF=.T.
!          PDTS2   - 0.5*time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PBT     - PDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF.
!          PBDT    - PBT if semi-implicit scheme with unreduced
!                    divergence, PBT*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          LDADVF  - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                    formulation for Coriolis term.
!          LDPLANE - .T./.F.: Plane/Spherical geometry.
!          LDRFRIC - .T./.F.: Rayleigh friction for zonal wind/no Rayleigh fri.
!          PCMMIW  - coefficient for t+dt/2 term. Wind equation.
!          PCMORW  - coefficient for t term. Wind equation.
!          PCMANW  - coefficient for t-dt term. Wind equation.
!          PCMMIT  - coefficient for t+dt/2 term. Temperature equation.
!          PCMORT  - coefficient for t term. Temperature equation.
!          PCMANT  - coefficient for t-dt term. Temperature equation.
!          KNODEC  - Order of the decentering (1 or 2).
!          PESGP   - (1 + decentering factor) for linear terms (SI scheme).
!          PESGM   - (1 - KNODEC * decentering factor) for linear terms.
!          PESGA   - ( (KNODEC-1) * decentering factor ) for linear terms.
!          PESAP   - (1 + decentering factor) for non linear terms.
!          PESAM   - (1 - KNODEC * decentering factor) for non linear terms.
!          PESAA   - ( (KNODEC-1) * decentering factor ) for linear terms.
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSPDS0  - semi-implicit term at time t for "P-hat" equation.
!          PLPD0   - semi-implicit term at time t for "d" equation.
!          PGAGT9L - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M - semi-implicit term at time t-dt for V-wind equation.
!          PTOD9   - semi-implicit term at time t-dt for temperature equation.
!          PSPDS9  - semi-implicit term at time t-dt for "P-hat" equation.
!          PLPD9   - semi-implicit term at time t-dt for "d" equation.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
!          PCMSLP0 - Coefficient for new thermodynamic equation
!          POROG   - orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.
!          PTSUR   - Reference surface temperature (standard atmosphere).
!          PRD     - Dry air constant.
!          PCORDIH - Values for the new thermodynamic eq. at half levels
!          PCORDIF - Values for the new thermodynamic eq. at full levels
!          PVETAH  - Half levels eta values
!          PRATAX  - curvature term Cx = dm/dx (used when plane).
!          PRATAH  - curvature term Cy = dm/dy (used when plane).
!          PKAP    - R/CP at t.
!          PVVEL   - (OMEGA)/P at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
!          PKRF    - coefficient of the Rayleigh friction.
!          P3DIVG  - true 3D divergence.
!          PTNDPD  - adiabatic term in RHS of "P-hat" equation.
!          PTNDVD  - adiabatic term in RHS of "d" equation.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PAT0    - cloud fraction at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PSVT0   - passive scalars at t.
!          PSPDT0  - "P-hat" at t.
!          PSVDT0  - "d" at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PTT9    - temperature at t-dt.
!          PQT9    - humidity at t-dt.
!          PLT9    - cloud liquid water at t-dt.
!          PIT9    - cloud ice at t-dt.
!          PAT9    - cloud fraction at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PSVT9   - passive scalars at t-dt.
!          PSPDT9  - "P-hat" at t-dt.
!          PSVDT9  - "d" at t-dt.

!        INPUT/OUTPUT:
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PSPDNLT9- nonlinear term in "P-hat"-equn at t-dt.
!          PSVDNLT9- nonlinear term in "d"-equn at t-dt.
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
!          PSPDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSPDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSPDLAG=3,
!                    for the "P-hat" equation.
!          PSVDL0  - semi-lagrangian quantity to be interpolated at the
!                    medium point if KSVDLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KSVDLAG=3,
!                    for the "d" equation.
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
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "P-hat" equation.
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "d" equation.
!          PUL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: U-component.
!          PVL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the wind equation: V-component.
!          PTL99   - semi-lagrangian quantity to be interpolated at the
!                    anterior point for the temperature equation.
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
!          PSPDT1  - t+dt term and other final point terms
!                    for the "P-hat" equation.
!          PSVDT1  - t+dt term and other final point terms
!                    for the "d" equation.

!        OUTPUT:
!          PUSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the U-wind equation.
!          PVSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the V-wind equation.
!          PTSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the temperature equation.
!          PSPDSI  - Part of the t semi-implicit term evaluated at the
!                    final point in the "P-hat" equation.
!          PSVDSI  - Part of the t semi-implicit term evaluated at the
!                    final point in the "d" equation.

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
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old part 3.2 of LACDYN. 
!        DO loops have been updated according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        K. YESSAD (MARCH 1996): add option LDCORAN.
!        K. YESSAD, R. BUBNOVA and M. JANOUSEK (APRIL 1996):
!          - Non hydrostatic scheme.
!        Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!        A. Untch 96-03 : grid-point prognostic ozone (EC)
!        Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!        Clive Temperton/M. Hortal 96-10-23 : analytic treatment of
!                        Coriolis term in 2TL semi-Lagrangian scheme
!          for hydrostatic model.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA, PESAP, PESAM, PESAA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        M. Charron (June 1998): LDSETTLS for NH variables
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PBDT(KPROMA)
      REAL PESGP
      REAL PESGM
      REAL PESGA
      REAL PESAP
      REAL PESAM
      REAL PESAA
      REAL PGAGT0L(KPROMA,KFLEV)
      REAL PGAGT0M(KPROMA,KFLEV)
      REAL PTOD0  (KPROMA,KFLEV)
      REAL PSPDS0 (KPROMNH,KFLEV)
      REAL PLPD0  (KPROMNH,KFLEV)
      REAL PGAGT9L(KPROMA,KFLEV)
      REAL PGAGT9M(KPROMA,KFLEV)
      REAL PTOD9  (KPROMA,KFLEV)
      REAL PSPDS9 (KPROMNH,KFLEV)
      REAL PLPD9  (KPROMNH,KFLEV)
      REAL PSGRTL (KPROMA,KFLEV)
      REAL PSGRTM (KPROMA,KFLEV)
      REAL PRCORI(KPROMA)
      REAL POMVRL(KPROMA)
      REAL POMVRM(KPROMA)
      REAL POROG(KPROMA)
      REAL POROGL(KPROMA),POROGM(KPROMA)
      REAL PCORDIH(0:KFLEV),PCORDIF(KFLEV)
      REAL PVETAH(0:KFLEV)
      REAL PRATAX(KPROMA)
      REAL PRATAH(KPROMA)
      REAL PKAP(KPROMA,KFLEV)
      REAL PVVEL(KPROMA,KFLEV)
      REAL PRDELP(KPROMA,KFLEV)
      REAL PEVEL(KPROMA,0:KFLEV)
      REAL PKRF(KFLEV)
      REAL P3DIVG(KPROMNH,KFLEV)
      REAL PTNDPD(KPROMNH,KFLEV)
      REAL PTNDVD(KPROMNH,KFLEV)
      REAL PUT0(KPROMA,KFLEV)
      REAL PVT0(KPROMA,KFLEV)
      REAL PTT0(KPROMA,KFLEV)
      REAL PQT0(KPROMA,KFLEV)
      REAL PLT0(KPROMA,KFLEV)
      REAL PIT0(KPROMA,KFLEV)
      REAL PAT0(KPROMA,KFLEV)
      REAL PO3T0(KPROMA,KFLEV)
      REAL PSVT0(KPROMA,KFLEV,KFPASS)
      REAL PSPDT0(KPROMA,KFLEV)
      REAL PSVDT0(KPROMA,KFLEV)
      REAL PUT9(KPROMA,KFLEV)
      REAL PVT9(KPROMA,KFLEV)
      REAL PTT9(KPROMA,KFLEV)
      REAL PQT9(KPROMA,KFLEV)
      REAL PLT9(KPROMA,KFLEV)
      REAL PIT9(KPROMA,KFLEV)
      REAL PAT9(KPROMA,KFLEV)
      REAL PO3T9(KPROMA,KFLEV)
      REAL PSVT9(KPROMA,KFLEV,KFPASS)
      REAL PSPDT9(KPROMNH,KFLEV)
      REAL PSVDT9(KPROMNH,KFLEV)
!     INPUT/OUTPUT:
      REAL PUNLT9(KPROMA,KFLEV,2)
      REAL PVNLT9(KPROMA,KFLEV,2)
      REAL PTNLT9(KPROMA,KFLEV,2)
      REAL PSPDNLT9(KPROMNH,KFLEV,2)
      REAL PSVDNLT9(KPROMNH,KFLEV,2)
      REAL PUL0(KPROMA,KFLSA:KFLEN)
      REAL PVL0(KPROMA,KFLSA:KFLEN)
      REAL PTL0(KPROMA,KFLSA:KFLEN)
      REAL PSPDL0(KPROMA,KFLSA:KFLEN)
      REAL PSVDL0(KPROMA,KFLSA:KFLEN)
      REAL PUL9(KPROMA,KFLSA:KFLEN)
      REAL PVL9(KPROMA,KFLSA:KFLEN)
      REAL PTL9(KPROMA,KFLSA:KFLEN)
      REAL PQL9(KPROMA,KFLSA:KFLEN)
      REAL PLL9(KPROMA,KFLSA:KFLEN)
      REAL PIL9(KPROMA,KFLSA:KFLEN)
      REAL PAL9(KPROMA,KFLSA:KFLEN)
      REAL PO3L9(KPROMA,KFLSA:KFLEN)
      REAL PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL PSPDL9(KPROMA,KFLSA:KFLEN)
      REAL PSVDL9(KPROMA,KFLSA:KFLEN)
      REAL PUL99(KPROMA,KFLSA:KFLEN)
      REAL PVL99(KPROMA,KFLSA:KFLEN)
      REAL PTL99(KPROMA,KFLSA:KFLEN)
      REAL PUT1(KPROMA,KFLEV)
      REAL PVT1(KPROMA,KFLEV)
      REAL PTT1(KPROMA,KFLEV)
      REAL PSPDT1(KPROMA,KFLEV)
      REAL PSVDT1(KPROMA,KFLEV)
!     OUTPUT:
      REAL PUSI(KPROMA,KFLEV)
      REAL PVSI(KPROMA,KFLEV)
      REAL PTSI(KPROMA,KFLEV)
      REAL PSPDSI(KPROMA,KFLEV)
      REAL PSVDSI(KPROMA,KFLEV)

!     ------------------------------------------------------------------

      ZCMSLP=PCMSLP0/(PRD*PTSUR)

!*       1.   Momentum equation. 

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV

          DO JROF=KSTART,KPROF
            PUSI(JROF,JLEV)=PBT*PGAGT0L(JROF,JLEV)
            IF (LDADVF) THEN
              IF(LDRFRIC) THEN
                ZMOY1U = -PDTS2*(PSGRTL(JROF,JLEV)
     &           + PKRF(JLEV)*PUT0(JROF,JLEV))
              ELSE
                ZMOY1U = -PDTS2*PSGRTL(JROF,JLEV)
              ENDIF
            ELSE
              IF(LDRFRIC) THEN
                ZMOY1U=PDTS2*
     &           (PRCORI(JROF)*PVT0(JROF,JLEV)-PSGRTL(JROF,JLEV)
     &           -PKRF(JLEV)*PUT0(JROF,JLEV) )
              ELSE
                ZMOY1U=PDTS2*
     &           (PRCORI(JROF)*PVT0(JROF,JLEV)-PSGRTL(JROF,JLEV))
              ENDIF
            ENDIF
            IF (KSTEP.LE.0) THEN
              IF(LDSETTLS) THEN
                ZUNLT9EX=ZMOY1U+PUSI(JROF,JLEV)
                ZMOYUEX=ZMOY1U+PUSI(JROF,JLEV)
              ELSE
                ZUNLT9EX=ZMOY1U
                ZMOYUEX=ZMOY1U
              ENDIF
              ZUNLT9SI=PUSI(JROF,JLEV)
              ZMOYUSI=PUSI(JROF,JLEV)
            ELSE
              ZUNLT9EX=PUNLT9(JROF,JLEV,1)
              ZUNLT9SI=PUNLT9(JROF,JLEV,2)
              IF(LDSETTLS) THEN
                ZMOYUEX=2.*(ZMOY1U+PUSI(JROF,JLEV))-1.*ZUNLT9EX
              ELSE
                ZMOYUEX=1.5*ZMOY1U-0.5*ZUNLT9EX
              ENDIF
              ZMOYUSI=1.5*PUSI(JROF,JLEV)-0.5*ZUNLT9SI
            ENDIF
            IF(LDSETTLS) THEN
              PUNLT9(JROF,JLEV,1)=ZMOY1U+PUSI(JROF,JLEV)
            ELSE
              PUNLT9(JROF,JLEV,1)=ZMOY1U
            ENDIF
            PUNLT9(JROF,JLEV,2)=PUSI(JROF,JLEV)
            ZUSI=PUSI(JROF,JLEV)+0.5*PXI*(ZUNLT9SI-PUSI(JROF,JLEV))
            IF (KWLAG.EQ.1) THEN
              PUL0(JROF,JLEV)=PUL0(JROF,JLEV)
     &         +2.*PCMMIW*ZMOYUEX+2.*ZMOYUSI
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         -PESGP*ZUSI
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT0(JROF,JLEV)
     &         +2.*PCMORW*ZMOY1U
     &         -PESGM*ZUSI
              IF (KSTEP.LE.0) THEN
                PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PXI*PUSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PUL99(JROF,JLEV)=PUL99(JROF,JLEV)
     &           -PESGA*ZUNLT9SI
              ENDIF
            ELSEIF (KWLAG.EQ.2) THEN
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &         +PESAP*PCMMIW*ZMOYUEX
     &         +PESGP*(ZMOYUSI-ZUSI)
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT0(JROF,JLEV)
     &         +PESAM*PCMMIW*ZMOYUEX
     &         +2.*PCMORW*ZMOY1U
     &         +PESGM*(ZMOYUSI-ZUSI)
              IF (KSTEP.LE.0) THEN
                PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PXI*PUSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PUL99(JROF,JLEV)=PUL99(JROF,JLEV)
     &           +PESAA*PCMMIW*ZMOYUEX
     &           +PESGA*(ZMOYUSI-ZUNLT9SI)
              ENDIF
            ELSEIF (KWLAG.EQ.3) THEN
              IF(LDSETTLS) THEN
                PUL0(JROF,JLEV)=PUL0(JROF,JLEV)
     &           +PESAM*PCMMIW*ZMOYUEX
     &           +2.*PCMORW*ZMOY1U
     &           -PESGM*ZUSI
                PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &           +PESAP*PCMMIW*(ZMOY1U+PUSI(JROF,JLEV))
     &           -PESGP*ZUSI
              ELSE
                PUL0(JROF,JLEV)=PUL0(JROF,JLEV)
     &           +PESAM*PCMMIW*ZMOYUEX
     &           +2.*PCMORW*ZMOY1U
     &           +PESGM*(ZMOYUSI-ZUSI)
                PUT1(JROF,JLEV)=PUT1(JROF,JLEV)
     &           +PESAP*PCMMIW*ZMOYUEX
     &           +PESGP*(ZMOYUSI-ZUSI)
              ENDIF
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT0(JROF,JLEV)
              IF (KSTEP.LE.0) THEN
                PUL0(JROF,JLEV)=PUL0(JROF,JLEV)+PXI*PUSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                IF(LDSETTLS) THEN
                  PUL99(JROF,JLEV)=PUL99(JROF,JLEV)
     &             +PESAA*PCMMIW*ZMOYUEX
     &             -PESGA*ZUNLT9SI
                ELSE
                  PUL99(JROF,JLEV)=PUL99(JROF,JLEV)
     &             +PESAA*PCMMIW*ZMOYUEX
     &             +PESGA*(ZMOYUSI-ZUNLT9SI)
                ENDIF
              ENDIF
            ENDIF
            IF (PCMANW.GE.1.E-14) THEN
              PUL99(JROF,JLEV)=PUL99(JROF,JLEV)+2.*PCMANW*ZUNLT9EX
            ENDIF
            IF (KSTEP.LE.0) THEN
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-PXI*PUSI(JROF,JLEV)
            ENDIF
            PUSI(JROF,JLEV)=PESGP*(1.0+PXI)*PUSI(JROF,JLEV)
          ENDDO

          DO JROF=KSTART,KPROF
            PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
            IF (LDADVF) THEN
              ZMOY1V = -PDTS2*PSGRTM(JROF,JLEV)
            ELSE
              ZMOY1V=-PDTS2*
     &         (PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV))
            ENDIF
            IF (KSTEP.LE.0) THEN
              IF(LDSETTLS) THEN
                ZVNLT9EX=ZMOY1V+PVSI(JROF,JLEV)
                ZMOYVEX=ZMOY1V+PVSI(JROF,JLEV)
              ELSE
                ZVNLT9EX=ZMOY1V
                ZMOYVEX=ZMOY1V
              ENDIF
              ZVNLT9SI=PVSI(JROF,JLEV)
              ZMOYVSI=PVSI(JROF,JLEV)
            ELSE
              ZVNLT9EX=PVNLT9(JROF,JLEV,1)
              ZVNLT9SI=PVNLT9(JROF,JLEV,2)
              IF(LDSETTLS) THEN
                ZMOYVEX=2.*(ZMOY1V+PVSI(JROF,JLEV))-1.*ZVNLT9EX
              ELSE
                ZMOYVEX=1.5*ZMOY1V-0.5*ZVNLT9EX
              ENDIF
              ZMOYVSI=1.5*PVSI(JROF,JLEV)-0.5*ZVNLT9SI
            ENDIF
            IF(LDSETTLS) THEN
              PVNLT9(JROF,JLEV,1)=ZMOY1V+PVSI(JROF,JLEV)
            ELSE
              PVNLT9(JROF,JLEV,1)=ZMOY1V
            ENDIF
            PVNLT9(JROF,JLEV,2)=PVSI(JROF,JLEV)
            ZVSI=PVSI(JROF,JLEV)+0.5*PXI*(ZVNLT9SI-PVSI(JROF,JLEV))
            IF (KWLAG.EQ.1) THEN
              PVL0(JROF,JLEV)=PVL0(JROF,JLEV)
     &         +2.*PCMMIW*ZMOYVEX+2.*ZMOYVSI
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         -PESGP*ZVSI
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT0(JROF,JLEV)
     &         +2.*PCMORW*ZMOY1V
     &         -PESGM*ZVSI
              IF (KSTEP.LE.0) THEN
                PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PXI*PVSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PVL99(JROF,JLEV)=PVL99(JROF,JLEV)
     &           -PESGA*ZVNLT9SI
              ENDIF
            ELSEIF (KWLAG.EQ.2) THEN
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &         +PESAP*PCMMIW*ZMOYVEX
     &         +PESGP*(ZMOYVSI-ZVSI)
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT0(JROF,JLEV)
     &         +PESAM*PCMMIW*ZMOYVEX
     &         +2.*PCMORW*ZMOY1V
     &         +PESGM*(ZMOYVSI-ZVSI)
              IF (KSTEP.LE.0) THEN
                PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PXI*PVSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PVL99(JROF,JLEV)=PVL99(JROF,JLEV)
     &           +PESAA*PCMMIW*ZMOYVEX
     &           +PESGA*(ZMOYVSI-ZVNLT9SI)
              ENDIF
            ELSEIF (KWLAG.EQ.3) THEN
              IF(LDSETTLS) THEN
                PVL0(JROF,JLEV)=PVL0(JROF,JLEV)
     &           +PESAM*PCMMIW*ZMOYVEX
     &           +2.*PCMORW*ZMOY1V
     &           -PESGM*ZVSI
                PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &           +PESAP*PCMMIW*(ZMOY1V+PVSI(JROF,JLEV))
     &           -PESGP*ZVSI
              ELSE
                PVL0(JROF,JLEV)=PVL0(JROF,JLEV)
     &           +PESAM*PCMMIW*ZMOYVEX
     &           +2.*PCMORW*ZMOY1V
     &           +PESGM*(ZMOYVSI-ZVSI)
                PVT1(JROF,JLEV)=PVT1(JROF,JLEV)
     &           +PESAP*PCMMIW*ZMOYVEX
     &           +PESGP*(ZMOYVSI-ZVSI)
              ENDIF
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT0(JROF,JLEV)
              IF (KSTEP.LE.0) THEN
                PVL0(JROF,JLEV)=PVL0(JROF,JLEV)+PXI*PVSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                IF(LDSETTLS) THEN
                  PVL99(JROF,JLEV)=PVL99(JROF,JLEV)
     &             +PESAA*PCMMIW*ZMOYVEX
     &             -PESGA*ZVNLT9SI
                ELSE
                  PVL99(JROF,JLEV)=PVL99(JROF,JLEV)
     &             +PESAA*PCMMIW*ZMOYVEX
     &             +PESGA*(ZMOYVSI-ZVNLT9SI)
                ENDIF
              ENDIF
            ENDIF
            IF (PCMANW.GE.1.E-14) THEN
              PVL99(JROF,JLEV)=PVL99(JROF,JLEV)+2.*PCMANW*ZVNLT9EX
            ENDIF
            IF (KSTEP.LE.0) THEN
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-PXI*PVSI(JROF,JLEV)
            ENDIF
            PVSI(JROF,JLEV)=PESGP*(1.0+PXI)*PVSI(JROF,JLEV)
          ENDDO

        ENDDO

      ELSE

        DO JLEV=1,KFLEV

          DO JROF=KSTART,KPROF

            IF (LDADVF) THEN
              IF(LDRFRIC) THEN
                ZMOY1U = -PDTS2*(PSGRTL(JROF,JLEV)
     &           +PKRF(JLEV)*PUT0(JROF,JLEV))
              ELSE
                ZMOY1U = -PDTS2*PSGRTL(JROF,JLEV)
              ENDIF
            ELSE
              IF(LDRFRIC) THEN
                ZMOY1U=PDTS2*
     &           (PRCORI(JROF)*PVT0(JROF,JLEV)-PSGRTL(JROF,JLEV)
     &           -PKRF(JLEV)*PUT0(JROF,JLEV) )
              ELSE
                ZMOY1U=PDTS2*
     &           (PRCORI(JROF)*PVT0(JROF,JLEV)-PSGRTL(JROF,JLEV))
              ENDIF
            ENDIF
            PUSI(JROF,JLEV)=PBT*PGAGT0L(JROF,JLEV)
            IF (KWLAG.EQ.1) THEN
              PUL0(JROF,JLEV)=PUL0(JROF,JLEV)+2.*ZMOY1U
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT9(JROF,JLEV)
     &         +PESGM*PUSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9L(JROF,JLEV))
            ELSEIF(KWLAG.EQ.2) THEN
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+PESAP*ZMOY1U
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT9(JROF,JLEV)
     &         +PESAM*ZMOY1U+PESGM*PUSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9L(JROF,JLEV))
            ELSEIF(KWLAG.EQ.3) THEN
              PUL0(JROF,JLEV)=PUL0(JROF,JLEV)
     &         +PESAM*ZMOY1U+PESGM*PUSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9L(JROF,JLEV))
              PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+PESAP*ZMOY1U
              PUL9(JROF,JLEV)=PUL9(JROF,JLEV)+PUT9(JROF,JLEV)
            ENDIF
            PUSI(JROF,JLEV)=PESGP*PUSI(JROF,JLEV)

          ENDDO 

          DO JROF=KSTART,KPROF

            IF (LDADVF) THEN
              ZMOY1V = -PDTS2*PSGRTM(JROF,JLEV)
            ELSE
              ZMOY1V=-PDTS2*
     &         (PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV))
            ENDIF
            PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
            IF (KWLAG.EQ.1) THEN
              PVL0(JROF,JLEV)=PVL0(JROF,JLEV)+2.*ZMOY1V
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT9(JROF,JLEV)
     &         +PESGM*PVSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9M(JROF,JLEV))
            ELSEIF(KWLAG.EQ.2) THEN
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+PESAP*ZMOY1V
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT9(JROF,JLEV)
     &         +PESAM*ZMOY1V+PESGM*PVSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9M(JROF,JLEV))
            ELSEIF(KWLAG.EQ.3) THEN
              PVL0(JROF,JLEV)=PVL0(JROF,JLEV)
     &         +PESAM*ZMOY1V+PESGM*PVSI(JROF,JLEV)
     &         +PESGM*(-PBT*PGAGT9M(JROF,JLEV))
              PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+PESAP*ZMOY1V
              PVL9(JROF,JLEV)=PVL9(JROF,JLEV)+PVT9(JROF,JLEV)
            ENDIF
            PVSI(JROF,JLEV)=PESGP*PVSI(JROF,JLEV)

          ENDDO

        ENDDO

      ENDIF

      IF(LDADVF) THEN
        IF (LDCORAN) THEN
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PUT1(JROF,JLEV) = PUT1(JROF,JLEV)-POMVRL(JROF)
              PVT1(JROF,JLEV) = PVT1(JROF,JLEV)-POMVRM(JROF)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PUT1(JROF,JLEV) = PUT1(JROF,JLEV)-POMVRL(JROF)
              PVT1(JROF,JLEV) = PVT1(JROF,JLEV)-POMVRM(JROF)
              PUL9(JROF,JLEV) = PUL9(JROF,JLEV)+POMVRL(JROF)
              PVL9(JROF,JLEV) = PVL9(JROF,JLEV)+POMVRM(JROF)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*       2.   Temperature equation.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IF (LDNHDYN) THEN
              ZWT0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *PRDELP(JROF,JLEV)
              ZRCV=1.-( 1./(1.-PKAP(JROF,JLEV)) )
              ZMOY1T=PDTS2*ZRCV*PTT0(JROF,JLEV)*P3DIVG(JROF,JLEV)
     &         +PDTS2*PUT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGL(JROF)
     &         +PDTS2*PVT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGM(JROF)
     &         +PDTS2*ZWT0*ZCMSLP*POROG(JROF)*
     &         (PCORDIH(JLEV)-PCORDIH(JLEV-1))
            ELSE
              ZWT0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *PRDELP(JROF,JLEV)
              ZMOY1T=PDTS2*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)
     &         *PVVEL(JROF,JLEV)
     &         +PDTS2*PUT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGL(JROF)
     &         +PDTS2*PVT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*
     &          POROGM(JROF)    
     &         +PDTS2*ZWT0*ZCMSLP*POROG(JROF)*
     &         (PCORDIH(JLEV)-PCORDIH(JLEV-1))
            ENDIF
            PTSI(JROF,JLEV)=PBDT(JROF)*PTOD0(JROF,JLEV)
            IF (KSTEP.LE.0) THEN
              ZTNLT9EX=ZMOY1T
              ZTNLT9SI=PTSI(JROF,JLEV)
              IF(LDSETTLS) THEN
                ZMOYTEX=ZMOY1T+PTSI(JROF,JLEV)
              ELSE
                ZMOYTEX=ZMOY1T
              ENDIF
              ZMOYTSI=PTSI(JROF,JLEV)
            ELSE
              ZTNLT9EX=PTNLT9(JROF,JLEV,1)
              ZTNLT9SI=PTNLT9(JROF,JLEV,2)
              IF(LDSETTLS) THEN
                ZMOYTEX=2.*(ZMOY1T+PTSI(JROF,JLEV))-1.*ZTNLT9EX
              ELSE
                ZMOYTEX=1.5*ZMOY1T-0.5*ZTNLT9EX
              ENDIF
              ZMOYTSI=1.5*PTSI(JROF,JLEV)-0.5*ZTNLT9SI
            ENDIF
            IF(LDSETTLS) THEN
              PTNLT9(JROF,JLEV,1)=ZMOY1T+PTSI(JROF,JLEV)
            ELSE
              PTNLT9(JROF,JLEV,1)=ZMOY1T
            ENDIF
            PTNLT9(JROF,JLEV,2)=PTSI(JROF,JLEV)
            ZTSI=PTSI(JROF,JLEV)+0.5*PXI*(ZTNLT9SI-PTSI(JROF,JLEV))
            IF (KTLAG.EQ.1) THEN
              PTL0(JROF,JLEV)=PTL0(JROF,JLEV)
     &         +2.*PCMMIT*ZMOYTEX+2.*ZMOYTSI
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &         -PESGP*ZTSI
     &         -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT0(JROF,JLEV)
     &         +2.*PCMORT*ZMOY1T
     &         -PESGM*ZTSI
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              IF (KSTEP.LE.0) THEN
                PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PXI*PTSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PTL99(JROF,JLEV)=PTL99(JROF,JLEV)
     &           -PESGA*ZTNLT9SI
              ENDIF
            ELSEIF (KTLAG.EQ.2) THEN
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &         +PESAP*PCMMIT*ZMOYTEX
     &         +PESGP*(ZMOYTSI-ZTSI)
     &         -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT0(JROF,JLEV)
     &         +PESAM*PCMMIT*ZMOYTEX
     &         +2.*PCMORT*ZMOY1T
     &         +PESGM*(ZMOYTSI-ZTSI)
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              IF (KSTEP.LE.0) THEN
                PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PXI*PTSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                PTL99(JROF,JLEV)=PTL99(JROF,JLEV)
     &           +PESAA*PCMMIT*ZMOYTEX
     &           +PESGA*(ZMOYTSI-ZTNLT9SI)
              ENDIF
            ELSEIF (KTLAG.EQ.3) THEN
              IF(LDSETTLS) THEN
                PTL0(JROF,JLEV)=PTL0(JROF,JLEV)
     &           +PESAM*PCMMIT*ZMOYTEX
     &           +2.*PCMORT*ZMOY1T
     &           -PESGM*ZTSI
                PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &           +PESAP*PCMMIT*(ZMOY1T+PTSI(JROF,JLEV))
     &           -PESGP*ZTSI
     &           -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
              ELSE
                PTL0(JROF,JLEV)=PTL0(JROF,JLEV)
     &           +PESAM*PCMMIT*ZMOYTEX
     &           +2.*PCMORT*ZMOY1T
     &           +PESGM*(ZMOYTSI-ZTSI)
                PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &           +PESAP*PCMMIT*ZMOYTEX
     &           +PESGP*(ZMOYTSI-ZTSI)
     &           -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
              ENDIF
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT0(JROF,JLEV)
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
              IF (KSTEP.LE.0) THEN
                PTL0(JROF,JLEV)=PTL0(JROF,JLEV)+PXI*PTSI(JROF,JLEV)
              ENDIF
              IF (KNODEC.EQ.2) THEN
                IF(LDSETTLS) THEN
                  PTL99(JROF,JLEV)=PTL99(JROF,JLEV)
     &             +PESAA*PCMMIT*ZMOYTEX
     &             -PESGA*ZTNLT9SI
                ELSE
                  PTL99(JROF,JLEV)=PTL99(JROF,JLEV)
     &             +PESAA*PCMMIT*ZMOYTEX
     &             +PESGA*(ZMOYTSI-ZTNLT9SI)
                ENDIF
              ENDIF
            ENDIF
            IF (PCMANT.GE.1.E-14) THEN
              PTL99(JROF,JLEV)=PTL99(JROF,JLEV)+2.*PCMANT*ZTNLT9EX
            ENDIF
            IF (KSTEP.LE.0) THEN
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)-PXI*PTSI(JROF,JLEV)
            ENDIF
            PTSI(JROF,JLEV)=PESGP*(1.0+PXI)*PTSI(JROF,JLEV)

          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IF (LDNHDYN) THEN
              ZWT0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *PRDELP(JROF,JLEV)
              ZRCV=1.-( 1./(1.-PKAP(JROF,JLEV)) )
              ZMOY1T=PDTS2*ZRCV*PTT0(JROF,JLEV)*P3DIVG(JROF,JLEV)
     &         +PDTS2*PUT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGL(JROF)
     &         +PDTS2*PVT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGM(JROF)
     &         +PDTS2*ZWT0*ZCMSLP*POROG(JROF)*
     &         (PCORDIH(JLEV)-PCORDIH(JLEV-1))
            ELSE
              ZWT0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *PRDELP(JROF,JLEV)
              ZMOY1T=PDTS2*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)
     &         *PVVEL(JROF,JLEV)
     &         +PDTS2*PUT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGL(JROF)
     &         +PDTS2*PVT0(JROF,JLEV)*PCORDIF(JLEV)*ZCMSLP*POROGM(JROF)
     &         +PDTS2*ZWT0*ZCMSLP*POROG(JROF)*
     &         (PCORDIH(JLEV)-PCORDIH(JLEV-1))
            ENDIF
            PTSI(JROF,JLEV)=PBDT(JROF)*PTOD0(JROF,JLEV)
            IF (KTLAG.EQ.1) THEN
              PTL0(JROF,JLEV)=PTL0(JROF,JLEV)+2.*ZMOY1T
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)
     &         -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT9(JROF,JLEV)
     &         +PESGM*PTSI(JROF,JLEV)
     &         +PESGM*(-PBDT(JROF)*PTOD9(JROF,JLEV))
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
            ELSEIF (KTLAG.EQ.2) THEN
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PESAP*ZMOY1T
     &         -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT9(JROF,JLEV)
     &         +PESAM*ZMOY1T+PESGM*PTSI(JROF,JLEV)
     &         +PESGM*(-PBDT(JROF)*PTOD9(JROF,JLEV))
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
            ELSEIF (KTLAG.EQ.3) THEN
              PTL0(JROF,JLEV)=PTL0(JROF,JLEV)
     &         +PESAM*ZMOY1T+PESGM*PTSI(JROF,JLEV)
     &         +PESGM*(-PBDT(JROF)*PTOD9(JROF,JLEV))
              PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PESAP*ZMOY1T
     &         -PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
              PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PTT9(JROF,JLEV)
     &         +PCORDIF(JLEV)*ZCMSLP*POROG(JROF)       
            ENDIF
            PTSI(JROF,JLEV)=PESGP*PTSI(JROF,JLEV)

          ENDDO
        ENDDO

      ENDIF

!*       3.   Moisture equation.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PQL9(JROF,JLEV)=PQL9(JROF,JLEV)+PQT0(JROF,JLEV)
          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PQL9(JROF,JLEV)=PQL9(JROF,JLEV)+PQT9(JROF,JLEV)
          ENDDO
        ENDDO

      ENDIF

!*       4.   Liquid water, ice and cloudiness equations.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IF (LDADVL) THEN
              PLL9(JROF,JLEV) = PLL9(JROF,JLEV)+PLT0(JROF,JLEV)
            ENDIF
            IF (LDADVI) THEN
              PIL9(JROF,JLEV) = PIL9(JROF,JLEV)+PIT0(JROF,JLEV)
            ENDIF
            IF(LDADVA) THEN
              PAL9(JROF,JLEV) = PAL9(JROF,JLEV)+PAT0(JROF,JLEV)
            ENDIF

          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IF (LDADVL) THEN
              PLL9(JROF,JLEV) = PLL9(JROF,JLEV)+PLT9(JROF,JLEV)
            ENDIF
            IF (LDADVI) THEN
              PIL9(JROF,JLEV) = PIL9(JROF,JLEV)+PIT9(JROF,JLEV)
            ENDIF
            IF(LDADVA) THEN
              PAL9(JROF,JLEV) = PAL9(JROF,JLEV)+PAT9(JROF,JLEV)
            ENDIF

          ENDDO
        ENDDO

      ENDIF

!*       5.   Prognostic ozone equation (EC)

      IF (LDGPO3) THEN
        IF (LDTWOTL) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PO3L9(JROF,JLEV) = PO3L9(JROF,JLEV)+PO3T0(JROF,JLEV)
            ENDDO
          ENDDO

        ELSE

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PO3L9(JROF,JLEV) = PO3L9(JROF,JLEV)+PO3T9(JROF,JLEV)
            ENDDO
          ENDDO

        ENDIF
      ENDIF

!*       6.   Passive scalars equations.

      IF (LDTWOTL) THEN

        DO JVAR=1,KFPASS
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PSVL9(JROF,JLEV,JVAR)=
     &         PSVL9(JROF,JLEV,JVAR)+PSVT0(JROF,JLEV,JVAR)
            ENDDO
          ENDDO
        ENDDO

      ELSE

        DO JVAR=1,KFPASS
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PSVL9(JROF,JLEV,JVAR)=
     &         PSVL9(JROF,JLEV,JVAR)+PSVT9(JROF,JLEV,JVAR)
            ENDDO
          ENDDO
        ENDDO

      ENDIF

!*       7.   Anhydrostatic variables equations.
!             Provisionally this part of code ignores the following options: 
!              - VESL different from VESLA.
!              - accurate formulation for 2TL SL scheme.
!              - KNODEC=2.
!              - implicit formulation for Coriolis term.
!              - alternate averaging in 2TL scheme.
!

      IF (LDNHDYN) THEN
 
!       * rescaled pressure departure.
 
        IF (LDTWOTL) THEN
 
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
 
              ZMOY1SPD=PDTS2*PTNDPD(JROF,JLEV)
              PSPDSI(JROF,JLEV)=PBDT(JROF)*PSPDS0(JROF,JLEV)
              IF (KSTEP.LE.0) THEN
                IF (LDSETTLS) THEN
                   ZPNLT9EX=ZMOY1SPD + PSPDSI(JROF,JLEV)
                   ZMOYPDEX=ZMOY1SPD + PSPDSI(JROF,JLEV)
                ELSE
                   ZPNLT9EX=ZMOY1SPD           
                   ZMOYPDEX=ZMOY1SPD           
                ENDIF
                ZPNLT9SI=PSPDSI(JROF,JLEV)
                ZMOYPDSI=PSPDSI(JROF,JLEV)  
              ELSE
                ZPNLT9EX=PSPDNLT9(JROF,JLEV,1)
                ZPNLT9SI=PSPDNLT9(JROF,JLEV,2)
                IF (LDSETTLS) THEN
                   ZMOYPDEX=2.*(ZMOY1SPD+PSPDSI(JROF,JLEV))-1.*ZPNLT9EX
                ELSE
                   ZMOYPDEX=1.5*ZMOY1SPD - 0.5*ZPNLT9EX           
                ENDIF
                ZMOYPDSI=1.5*PSPDSI(JROF,JLEV) - 0.5*ZPNLT9SI  
              ENDIF
              IF (LDSETTLS) THEN
                 PSPDNLT9(JROF,JLEV,1)=ZMOY1SPD+PSPDSI(JROF,JLEV)
              ELSE
                 PSPDNLT9(JROF,JLEV,1)=ZMOY1SPD
              ENDIF
              PSPDNLT9(JROF,JLEV,2)=PSPDSI(JROF,JLEV)
              ZPDSI=PSPDSI(JROF,JLEV)+0.5*PXI*(ZPNLT9SI
     &              -PSPDSI(JROF,JLEV))
              IF (KSPDLAG.EQ.1) THEN
                PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)
     &                           +2.*PCMMIT*ZMOYPDEX +2.*ZMOYPDSI
                PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)
     &                           -PESGP*ZPDSI               
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT0(JROF,JLEV)
     &                           +2.*PCMORT*ZMOY1SPD
     &                           -PESGM*ZPDSI
                IF (KSTEP.LE.0) THEN
                  PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)
     &                             +PXI*PSPDSI(JROF,JLEV)
                ENDIF
              ELSEIF (KSPDLAG.EQ.2) THEN
                PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)
     &                 +PESAP*PCMMIT*ZMOYPDEX
     &                 +PESGP*(ZMOYPDSI-ZPDSI)
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT0(JROF,JLEV)
     &                 +PESAM*PCMMIT*ZMOYPDEX
     &                 +2.*PCMORT*ZMOY1SPD
     &                 +PESGM*(ZMOYPDSI-ZPDSI)
                IF (KSTEP.LE.0) THEN
                  PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)
     &                             +PXI*PSPDSI(JROF,JLEV)
                ENDIF
              ELSEIF (KSPDLAG.EQ.3) THEN
                IF (LDSETTLS) THEN
                  PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)
     &             +PESAM*PCMMIT*ZMOYPDEX
     &             +2.*PCMORT*ZMOY1SPD
     &             -PESGM*ZPDSI
                  PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)
     &             +PESAP*PCMMIT*(ZMOY1SPD+PSPDSI(JROF,JLEV))
     &             -PESGP*ZPDSI
                ELSE
                  PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)
     &             +PESAM*PCMMIT*ZMOYPDEX
     &             +2.*PCMORT*ZMOY1SPD
     &             +PESGM*(ZMOYPDSI-ZPDSI)
                  PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)
     &             +PESAP*PCMMIT*ZMOYPDEX
     &             +PESGP*(ZMOYPDSI-ZPDSI)
                ENDIF
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT0(JROF,JLEV)
                IF (KSTEP.LE.0) THEN
                  PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)
     &                             +PXI*PSPDSI(JROF,JLEV)
                ENDIF
              ENDIF
              IF (KSTEP.LE.0) THEN
                PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)
     &                             -PXI*PSPDSI(JROF,JLEV)
              ENDIF
              PSPDSI(JROF,JLEV)=PESGP*(1.0+PXI)*PSPDSI(JROF,JLEV)
 
            ENDDO
          ENDDO
 
        ELSE
 
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
 
              ZMOY1SPD=PDTS2*PTNDPD(JROF,JLEV)
              PSPDSI(JROF,JLEV)=PBDT(JROF)*PSPDS0(JROF,JLEV)
              IF (KSPDLAG.EQ.1) THEN
                PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)+2.*ZMOY1SPD
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT9(JROF,JLEV)
     &            +PESGM*PSPDSI(JROF,JLEV)
     &            +PESGM*(-PBDT(JROF)*PSPDS9(JROF,JLEV))
              ELSEIF (KSPDLAG.EQ.2) THEN
                PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)+PESAP*ZMOY1SPD
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT9(JROF,JLEV)
     &            +PESAM*ZMOY1SPD+PESGM*PSPDSI(JROF,JLEV)
     &            +PESGM*(-PBDT(JROF)*PSPDS9(JROF,JLEV))
              ELSEIF (KSPDLAG.EQ.3) THEN
                PSPDL0(JROF,JLEV)=PSPDL0(JROF,JLEV)
     &            +PESAM*ZMOY1SPD+PESGM*PSPDSI(JROF,JLEV)
     &            +PESGM*(-PBDT(JROF)*PSPDS9(JROF,JLEV))
                PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)+PESAP*ZMOY1SPD
                PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+PSPDT9(JROF,JLEV)
              ENDIF
              PSPDSI(JROF,JLEV)=PSPDSI(JROF,JLEV)*PESGP
 
            ENDDO
          ENDDO
 
        ENDIF
 
!       * rescaled "pseudo" vertical divergence.
!         code is currently valid only for LDADVF=.F.
 
        IF (LDTWOTL) THEN
 
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
 
              ZMOY1SVD=PDTS2*PTNDVD(JROF,JLEV)
              PSVDSI(JROF,JLEV)=PBT*PLPD0(JROF,JLEV)
              IF (KSTEP.LE.0) THEN
                IF (LDSETTLS) THEN
                  ZDNLT9EX=ZMOY1SVD+PSVDSI(JROF,JLEV)
                  ZMOYVDEX=ZMOY1SVD+PSVDSI(JROF,JLEV)
                ELSE
                  ZDNLT9EX=ZMOY1SVD
                  ZMOYVDEX=ZMOY1SVD
                ENDIF
                ZDNLT9SI=PSVDSI(JROF,JLEV)  
                ZMOYVDSI=PSVDSI(JROF,JLEV)  
              ELSE
                ZDNLT9EX=PSVDNLT9(JROF,JLEV,1)
                ZDNLT9SI=PSVDNLT9(JROF,JLEV,2)
                IF (LDSETTLS) THEN
                  ZMOYVDEX=2.*(ZMOY1SVD+PSVDSI(JROF,JLEV))-1.*ZDNLT9EX
                ELSE
                  ZMOYVDEX=1.5*ZMOY1SVD - 0.5*ZDNLT9EX
                ENDIF
                ZMOYVDSI=1.5*PSVDSI(JROF,JLEV) - 0.5*ZDNLT9SI  
              ENDIF
              IF (LDSETTLS) THEN
                PSVDNLT9(JROF,JLEV,1)=ZMOY1SVD+PSVDSI(JROF,JLEV)
              ELSE
                PSVDNLT9(JROF,JLEV,1)=ZMOY1SVD
              ENDIF
              PSVDNLT9(JROF,JLEV,2)=PSVDSI(JROF,JLEV)
              ZVDSI=PSVDSI(JROF,JLEV)+0.5*PXI*(ZDNLT9SI
     &              -PSVDSI(JROF,JLEV))
              IF (KSVDLAG.EQ.1) THEN
                PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)
     &                           +2.*PCMMIT*ZMOYVDEX +2.*ZMOYVDSI
                PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)
     &                           -PESGP*ZVDSI               
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT0(JROF,JLEV)
     &                           +2.*PCMORT*ZMOY1SVD

                IF (KSTEP.LE.0) THEN
                  PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)
     &                             +PXI*PSVDSI(JROF,JLEV)
                ENDIF
              ELSEIF (KSVDLAG.EQ.2) THEN
                PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)
     &                 +PESAP*PCMMIT*ZMOYVDEX
     &                 +PESGP*(ZMOYVDSI-ZVDSI)
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT0(JROF,JLEV)
     &                 +PESAM*PCMMIT*ZMOYVDEX
     &                 +2.*PCMORT*ZMOY1SVD
     &                 +PESGM*(ZMOYVDSI-ZVDSI)
                IF (KSTEP.LE.0) THEN
                  PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)
     &                             +PXI*PSVDSI(JROF,JLEV)
                ENDIF
              ELSEIF (KSVDLAG.EQ.3) THEN
                IF (LDSETTLS) THEN
                  PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)
     &             +PESAM*PCMMIT*ZMOYVDEX
     &             +2.*PCMORT*ZMOY1SVD
     &             -PESGM*ZVDSI
                  PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)
     &             +PESAP*PCMMIT*(ZMOY1SVD+PSVDSI(JROF,JLEV))
                ELSE
                  PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)
     &             +PESAM*PCMMIT*ZMOYVDEX
     &             +2.*PCMORT*ZMOY1SVD
     &             +PESGM*(ZMOYVDSI-ZVDSI)
                  PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)
     &             +PESAP*PCMMIT*ZMOYVDEX
     &             +PESGP*(ZMOYVDSI-ZVDSI)
                ENDIF
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT0(JROF,JLEV)
                IF (KSTEP.LE.0) THEN
                  PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)
     &                             +PXI*PSVDSI(JROF,JLEV)
                ENDIF
              ENDIF
              IF (KSTEP.LE.0) THEN
                PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)
     &                             -PXI*PSVDSI(JROF,JLEV)
              ENDIF
              PSVDSI(JROF,JLEV)=PSVDSI(JROF,JLEV)*PESGP*(1.0+PXI)
 
            ENDDO
          ENDDO
 
        ELSE
 
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
 
              ZMOY1SVD=PDTS2*PTNDVD(JROF,JLEV)
              PSVDSI(JROF,JLEV)=PBT*PLPD0(JROF,JLEV)
              IF (KSVDLAG.EQ.1) THEN
                PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)+2.*ZMOY1SVD
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT9(JROF,JLEV)
     &            +PESGM*PSVDSI(JROF,JLEV)
     &            +PESGM*(-PBT*PLPD9(JROF,JLEV))
              ELSEIF (KSVDLAG.EQ.2) THEN
                PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+PESAP*ZMOY1SVD
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT9(JROF,JLEV)
     &            +PESAM*ZMOY1SVD+PESGM*PSVDSI(JROF,JLEV)
     &            +PESGM*(-PBT*PLPD9(JROF,JLEV))
              ELSEIF (KSVDLAG.EQ.3) THEN
                PSVDL0(JROF,JLEV)=PSVDL0(JROF,JLEV)
     &            +PESAM*ZMOY1SVD+PESGM*PSVDSI(JROF,JLEV)
     &            +PESGM*(-PBT*PLPD9(JROF,JLEV))
                PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+PESAP*ZMOY1SVD
                PSVDL9(JROF,JLEV)=PSVDL9(JROF,JLEV)+PSVDT9(JROF,JLEV)
              ENDIF
              PSVDSI(JROF,JLEV)=PSVDSI(JROF,JLEV)*PESGP
 
            ENDDO
          ENDDO
 
        ENDIF
 
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LATTEX


