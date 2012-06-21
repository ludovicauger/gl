      SUBROUTINE LATTEX(KPROMA,KPROMNH,KSTART,KPROF,KFPASS,KFLEV,KFLSA      
     &                 ,KFLEN,KWLAG,KTLAG,KSPDLAG,KSVDLAG
     &                 ,LDGPO3,LDADVL,LDADVI,LDADVA,LDNHDYN,LDCORAN
     &                 ,PDTS2,PBT,PBDT,PXI
     &                 ,KSTEP,LDTWOTL,LDSETTLS
     &                 ,LDADVF,LD2TLFF,LDRFRIC
     &                 ,PESGP,PESGM
     &                 ,PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0
     &                 ,PGAGT9L,PGAGT9M,PTOD9,PSPDS9,PLPD9
     &                 ,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,PCMSLP0
     &                 ,POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF
     &                 ,PVETAH,PRATAX,PRATAH
     &                 ,PKAP,PVVEL,PRDELP,PEVEL,PKRF
     &                 ,P3DIVG,PTNDPD,PTNDVD
     &                 ,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0
     &                 ,PSPDT0,PSVDT0
     &                 ,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9
     &                 ,PSPDT9,PSVDT9
     &                 ,PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PSVDNLT9
     &                 ,PUL0,PVL0,PTL0,PSPDL0,PSVDL0
     &                 ,PUL9,PVL9,PTL9,PQL9,PO3L9,PLL9,PIL9,PAL9,PSVL9
     &                 ,PSPDL9,PSVDL9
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
!        * This subroutine computes the equation quantities to be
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
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.
!          

!**   Interface.
!     ----------
!        *CALL* *LATTEX(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KPROMNH - horizontal dimension of some nh working arrays
!                    (KPROMNH=KPROMA if LDNHDYN). 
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
!          LDGPO3  - prognostic ozone (grid-point) (EC).
!          LDADVL  - advection of liquid water activated.
!          LDADVI  - advection of ice activated.
!          LDADVA  - advection of cloudiness activated.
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
!          LDRFRIC - .T./.F.: Rayleigh friction for zonal wind/no Rayleigh fri.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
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
!          PO3T0   - ozone mixing ratio at t (EC).
!          PLT0    - cloud liquid water at t.
!          PIT0    - cloud ice at t.
!          PAT0    - cloud fraction at t.
!          PSVT0   - passive scalars at t.
!          PSPDT0  - "P-hat" at t.
!          PSVDT0  - "d" at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PTT9    - temperature at t-dt.
!          PQT9    - humidity at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PLT9    - cloud liquid water at t-dt.
!          PIT9    - cloud ice at t-dt.
!          PAT9    - cloud fraction at t-dt.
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
!          PSPDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "P-hat" equation.
!          PSVDL9  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the "d" equation.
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
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T,SPD,SVD): 
!                    Part of the t semi-implicit term evaluated at the final 
!                    point in the equation for variable [X], match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation.
!                    * PUSI for U-wind equation.
!                    * PVSI for V-wind equation.
!                    * PTSI for temperature equation.
!                    * PSPDSI for "P-hat" equation.
!                    * PSVDSI for "d" equation.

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
!          arrays PESGP, PESGM, PESGA, PESGP, PESGM, PESGA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        M. Charron (June 1998): LSETTLS for NH variables
!        K. YESSAD (July 1998): cleaning
!         - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!         - merge of VESLA and VESL into VESL
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - rewrite code in a more vectorisable way.
!        E. Holm 98-05-26: Order of ozone changed in call. 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KPROMNH
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFPASS
      INTEGER,INTENT(IN) ::  KFLEV
      INTEGER,INTENT(IN) ::  KFLSA
      INTEGER,INTENT(IN) ::  KFLEN
      INTEGER,INTENT(IN) ::  KWLAG
      INTEGER,INTENT(IN) ::  KTLAG
      INTEGER,INTENT(IN) ::  KSPDLAG
      INTEGER,INTENT(IN) ::  KSVDLAG
      LOGICAL,INTENT(IN) ::  LDGPO3
      LOGICAL,INTENT(IN) ::  LDADVL
      LOGICAL,INTENT(IN) ::  LDADVI
      LOGICAL,INTENT(IN) ::  LDADVA
      LOGICAL,INTENT(IN) ::  LDNHDYN
      LOGICAL,INTENT(IN) ::  LDCORAN
      REAL,INTENT(IN) ::  PDTS2
      REAL,INTENT(IN) ::  PBT
      REAL,INTENT(IN) ::  PBDT(KPROMA)
      REAL,INTENT(IN) ::  PXI
      INTEGER,INTENT(IN) ::  KSTEP
      LOGICAL,INTENT(IN) ::  LDTWOTL
      LOGICAL,INTENT(IN) ::  LDSETTLS
      LOGICAL,INTENT(IN) ::  LDADVF
      LOGICAL,INTENT(IN) ::  LD2TLFF
      LOGICAL,INTENT(IN) ::  LDRFRIC
      REAL,INTENT(IN) ::  PESGP
      REAL,INTENT(IN) ::  PESGM
      REAL,INTENT(IN) ::  PGAGT0L(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PGAGT0M(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PTOD0  (KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSPDS0 (KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PLPD0  (KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PGAGT9L(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PGAGT9M(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PTOD9  (KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSPDS9 (KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PLPD9  (KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PSGRTL (KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSGRTM (KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRCORI(KPROMA)
      REAL,INTENT(IN) ::  POMVRL(KPROMA)
      REAL,INTENT(IN) ::  POMVRM(KPROMA)
      REAL,INTENT(IN) ::  PCMSLP0
      REAL,INTENT(IN) ::  POROG(KPROMA)
      REAL,INTENT(IN) ::  POROGL(KPROMA),POROGM(KPROMA)
      REAL,INTENT(IN) ::  PTSUR
      REAL,INTENT(IN) ::  PRD
      REAL,INTENT(IN) ::  PCORDIH(0:KFLEV),PCORDIF(KFLEV)
      REAL,INTENT(IN) ::  PVETAH(0:KFLEV)
      REAL,INTENT(IN) ::  PRATAX(KPROMA)
      REAL,INTENT(IN) ::  PRATAH(KPROMA)
      REAL,INTENT(IN) ::  PKAP(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVVEL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PKRF(KFLEV)
      REAL,INTENT(IN) ::  P3DIVG(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PTNDPD(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PTNDVD(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PTT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PQT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PO3T0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PIT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PAT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSVT0(KPROMA,KFLEV,KFPASS)
      REAL,INTENT(IN) ::  PSPDT0(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PSVDT0(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PUT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PTT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PQT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PO3T9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PIT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PAT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSVT9(KPROMA,KFLEV,KFPASS)
      REAL,INTENT(IN) ::  PSPDT9(KPROMNH,KFLEV)
      REAL,INTENT(IN) ::  PSVDT9(KPROMNH,KFLEV)
!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) ::  PUNLT9(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PVNLT9(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PTNLT9(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PSPDNLT9(KPROMNH,KFLEV)
      REAL,INTENT(INOUT) ::  PSVDNLT9(KPROMNH,KFLEV)
      REAL,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSPDL0(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVDL0(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PLL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PIL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PAL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
      REAL,INTENT(INOUT) ::  PSPDL9(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PSVDL9(KPROMNH,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PUT1(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PVT1(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PTT1(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PSPDT1(KPROMNH,KFLEV)
      REAL,INTENT(INOUT) ::  PSVDT1(KPROMNH,KFLEV)
!     OUTPUT:
      REAL,INTENT(OUT) ::  PUSI(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PVSI(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PTSI(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PSPDSI(KPROMNH,KFLEV)
      REAL,INTENT(OUT) ::  PSVDSI(KPROMNH,KFLEV)

!     LOCAL:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * ZMOY1[X] is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZMOY[X]NL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
!     * Z[X]NLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
      REAL ZMOY1U(KPROMA)
      REAL ZMOYUNL(KPROMA)
      REAL ZUNLT0(KPROMA)
      REAL ZMOY1V(KPROMA)
      REAL ZMOYVNL(KPROMA)
      REAL ZVNLT0(KPROMA)
      REAL ZMOY1T(KPROMA)
      REAL ZMOYTNL(KPROMA)
      REAL ZTNLT0(KPROMA)
      REAL ZMOY1SPD(KPROMNH)
      REAL ZMOYSPDNL(KPROMNH)
      REAL ZSPDNLT0(KPROMNH)
      REAL ZMOY1SVD(KPROMNH)
      REAL ZMOYSVDNL(KPROMNH)
      REAL ZSVDNLT0(KPROMNH)

!     ------------------------------------------------------------------

      ZCMSLP=PCMSLP0/(PRD*PTSUR)
      IF (KSTEP.LE.0) THEN
        ZXIGM=(1.-PXI)
        ZXIGP=(1.+PXI)
      ELSE
        ZXIGM=(1.+PXI)
        ZXIGP=(1.+PXI)
      ENDIF

!*       1.   Momentum equation. 

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV

          PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
          IF (LDADVF) THEN
            IF(LDRFRIC) THEN
              ZMOY1U(KSTART:KPROF) = -PDTS2*(PSGRTL(KSTART:KPROF,JLEV)
     &         + PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV))
            ELSE
              ZMOY1U(KSTART:KPROF) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
            ENDIF
          ELSE
            IF(LDRFRIC) THEN
              ZMOY1U(KSTART:KPROF)=PDTS2*
     &         (PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)
     &         -PSGRTL(KSTART:KPROF,JLEV)
     &         -PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV) )
            ELSE
              ZMOY1U(KSTART:KPROF)=PDTS2*
     &         (PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)
     &         -PSGRTL(KSTART:KPROF,JLEV))
            ENDIF
          ENDIF
          IF (KSTEP.LE.0) THEN
            ZMOYUNL(KSTART:KPROF)=
     &       ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
            ZUNLT0(KSTART:KPROF)=
     &       ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
          ELSE
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                ZMOYUNL(KSTART:KPROF)=2.*(ZMOY1U(KSTART:KPROF)
     &           +(1.+PXI)*PUSI(KSTART:KPROF,JLEV))
     &           -PUNLT9(KSTART:KPROF,JLEV)
                ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)
     &           +(1.+PXI)*PUSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYUNL(KSTART:KPROF)=1.5*(ZMOY1U(KSTART:KPROF)
     &           +(1.+PXI)*PUSI(KSTART:KPROF,JLEV))
     &           -0.5*PUNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                ZMOYUNL(KSTART:KPROF)=(1.+PESGM)
     &           *(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))
     &           -PUNLT9(KSTART:KPROF,JLEV)
                ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)
     &           +PUSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYUNL(KSTART:KPROF)=
     &           1.5*(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))
     &           -0.5*PUNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
          ENDIF
          IF (PXI.GT.0.) THEN
            PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)
     &       +(1.+PXI)*PUSI(KSTART:KPROF,JLEV)
          ELSE
            PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)
     &       +PUSI(KSTART:KPROF,JLEV)
          ENDIF
          IF (KWLAG.EQ.1) THEN
            IF (PXI.GT.0.) THEN
              PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYUNL(KSTART:KPROF)
              PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &         -ZXIGP*PUSI(KSTART:KPROF,JLEV)
              PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &         +PUT0(KSTART:KPROF,JLEV)
     &         -ZXIGM*PUSI(KSTART:KPROF,JLEV)
              PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
            ELSE
              PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYUNL(KSTART:KPROF)
              PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &         -PESGP*PUSI(KSTART:KPROF,JLEV)
              PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &         +PUT0(KSTART:KPROF,JLEV)
     &         -PESGM*PUSI(KSTART:KPROF,JLEV)
              PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KWLAG.EQ.2) THEN
            IF (PXI.GT.0.) THEN
              PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &         +ZMOYUNL(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
              PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &         +PUT0(KSTART:KPROF,JLEV)
     &         +ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
              PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
            ELSE
              PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOYUNL(KSTART:KPROF)
     &         -PESGP*PUSI(KSTART:KPROF,JLEV)
              PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &         +PUT0(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOYUNL(KSTART:KPROF)
     &         -PESGM*PUSI(KSTART:KPROF,JLEV)
              PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KWLAG.EQ.3) THEN
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &           +ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
                PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &           +ZUNLT0(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
              ELSE
                PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &           +ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
                PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &           +ZMOYUNL(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
              ENDIF
              PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
            ELSE
              IF (LDSETTLS) THEN
                PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &           +ZMOYUNL(KSTART:KPROF)-PESGM*PUSI(KSTART:KPROF,JLEV)
                PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZUNLT0(KSTART:KPROF)
     &           -PESGP*PUSI(KSTART:KPROF,JLEV)
              ELSE
                PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYUNL(KSTART:KPROF)
     &           -PESGM*PUSI(KSTART:KPROF,JLEV)
                PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZMOYUNL(KSTART:KPROF)
     &           -PESGP*PUSI(KSTART:KPROF,JLEV)
              ENDIF
              PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
            ENDIF
            PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &       +PUT0(KSTART:KPROF,JLEV)
          ENDIF

          PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
          IF (LDADVF) THEN
            ZMOY1V(KSTART:KPROF) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
          ELSE
            ZMOY1V(KSTART:KPROF)=-PDTS2*
     &       (PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)
     &       +PSGRTM(KSTART:KPROF,JLEV))
          ENDIF
          IF (KSTEP.LE.0) THEN
            ZMOYVNL(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)
     &       +PVSI(KSTART:KPROF,JLEV)
            ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)
     &       +PVSI(KSTART:KPROF,JLEV)
          ELSE
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                ZMOYVNL(KSTART:KPROF)=2.*(ZMOY1V(KSTART:KPROF)
     &           +(1.+PXI)*PVSI(KSTART:KPROF,JLEV))
     &           -PVNLT9(KSTART:KPROF,JLEV)
                ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)
     &           +(1.+PXI)*PVSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYVNL(KSTART:KPROF)=1.5*(ZMOY1V(KSTART:KPROF)
     &           +(1.+PXI)*PVSI(KSTART:KPROF,JLEV))
     &           -0.5*PVNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                ZMOYVNL(KSTART:KPROF)=(1.+PESGM)
     &           *(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))
     &           -PVNLT9(KSTART:KPROF,JLEV)
                ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)
     &           +PVSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYVNL(KSTART:KPROF)=1.5
     &           *(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))
     &           -0.5*PVNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
          ENDIF
          IF (PXI.GT.0.) THEN
            PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)
     &       +(1.+PXI)*PVSI(KSTART:KPROF,JLEV)
          ELSE
            PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)
     &       +PVSI(KSTART:KPROF,JLEV)
          ENDIF
          IF (KWLAG.EQ.1) THEN
            IF (PXI.GT.0.) THEN
              PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYVNL(KSTART:KPROF)
              PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &         -ZXIGP*PVSI(KSTART:KPROF,JLEV)
              PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &         +PVT0(KSTART:KPROF,JLEV)
     &         -ZXIGM*PVSI(KSTART:KPROF,JLEV)
              PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
            ELSE
              PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYVNL(KSTART:KPROF)
              PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &         -PESGP*PVSI(KSTART:KPROF,JLEV)
              PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &         +PVT0(KSTART:KPROF,JLEV)
     &         -PESGM*PVSI(KSTART:KPROF,JLEV)
              PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KWLAG.EQ.2) THEN
            IF (PXI.GT.0.) THEN
              PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &         +ZMOYVNL(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
              PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &         +PVT0(KSTART:KPROF,JLEV)
     &         +ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
              PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
            ELSE
              PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOYVNL(KSTART:KPROF)
     &         -PESGP*PVSI(KSTART:KPROF,JLEV)
              PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &         +PVT0(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOYVNL(KSTART:KPROF)
     &         -PESGM*PVSI(KSTART:KPROF,JLEV)
              PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KWLAG.EQ.3) THEN
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &           +ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
                PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &           +ZVNLT0(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
              ELSE
                PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &           +ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
                PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &           +ZMOYVNL(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
              ENDIF
              PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
            ELSE
              IF (LDSETTLS) THEN
                PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &           +ZMOYVNL(KSTART:KPROF)-PESGM*PVSI(KSTART:KPROF,JLEV)
                PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZVNLT0(KSTART:KPROF)
     &           -PESGP*PVSI(KSTART:KPROF,JLEV)
              ELSE
                PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYVNL(KSTART:KPROF)
     &           -PESGM*PVSI(KSTART:KPROF,JLEV)
                PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZMOYVNL(KSTART:KPROF)
     &           -PESGP*PVSI(KSTART:KPROF,JLEV)
              ENDIF
              PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
            ENDIF
            PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &       +PVT0(KSTART:KPROF,JLEV)
          ENDIF

        ENDDO

      ELSE

        DO JLEV=1,KFLEV

          IF (LDADVF) THEN
            IF(LDRFRIC) THEN
              ZMOY1U(KSTART:KPROF) = -PDTS2*(PSGRTL(KSTART:KPROF,JLEV)
     &         +PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV))
            ELSE
              ZMOY1U(KSTART:KPROF) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
            ENDIF
          ELSE
            IF(LDRFRIC) THEN
              ZMOY1U(KSTART:KPROF)=PDTS2*
     &         (PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)
     &         -PSGRTL(KSTART:KPROF,JLEV)
     &         -PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV) )
            ELSE
              ZMOY1U(KSTART:KPROF)=PDTS2*
     &         (PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)
     &         -PSGRTL(KSTART:KPROF,JLEV))
            ENDIF
          ENDIF
          PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
          IF (KWLAG.EQ.1) THEN
            PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &       +2.*ZMOY1U(KSTART:KPROF)
            PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &       +PUT9(KSTART:KPROF,JLEV)
     &       +PESGM*PUSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
          ELSEIF(KWLAG.EQ.2) THEN
            PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1U(KSTART:KPROF)
            PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &       +PUT9(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1U(KSTART:KPROF)+PESGM*PUSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
          ELSEIF(KWLAG.EQ.3) THEN
            PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1U(KSTART:KPROF)+PESGM*PUSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
            PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1U(KSTART:KPROF)
            PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)
     &       +PUT9(KSTART:KPROF,JLEV)
          ENDIF
          PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)

          IF (LDADVF) THEN
            ZMOY1V(KSTART:KPROF) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
          ELSE
            ZMOY1V(KSTART:KPROF)=-PDTS2*
     &       (PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)
     &       +PSGRTM(KSTART:KPROF,JLEV))
          ENDIF
          PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
          IF (KWLAG.EQ.1) THEN
            PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &       +2.*ZMOY1V(KSTART:KPROF)
            PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &       +PVT9(KSTART:KPROF,JLEV)
     &       +PESGM*PVSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
          ELSEIF(KWLAG.EQ.2) THEN
            PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1V(KSTART:KPROF)
            PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &       +PVT9(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1V(KSTART:KPROF)+PESGM*PVSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
          ELSEIF(KWLAG.EQ.3) THEN
            PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1V(KSTART:KPROF)+PESGM*PVSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
            PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1V(KSTART:KPROF)
            PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)
     &       +PVT9(KSTART:KPROF,JLEV)
          ENDIF
          PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)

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

          PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)
     &     *PTOD0(KSTART:KPROF,JLEV)
          IF (LDNHDYN) THEN
            ZMOY1T(KSTART:KPROF)=
     &       PDTS2*(1.-( 1./(1.-PKAP(KSTART:KPROF,JLEV)) ))
     &       *PTT0(KSTART:KPROF,JLEV)*P3DIVG(KSTART:KPROF,JLEV)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*0.5
     &       *(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))
     &       *PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
          ELSE
            ZMOY1T(KSTART:KPROF)=
     &       PDTS2*PKAP(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)
     &       *PVVEL(KSTART:KPROF,JLEV)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)    
     &       +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*0.5
     &       *(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))
     &       *PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
          ENDIF
          IF (KSTEP.LE.0) THEN
            ZMOYTNL(KSTART:KPROF)=
     &       ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
            ZTNLT0(KSTART:KPROF)=
     &       ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
          ELSE
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                ZMOYTNL(KSTART:KPROF)=2.*(ZMOY1T(KSTART:KPROF)
     &           +(1.+PXI)*PTSI(KSTART:KPROF,JLEV))
     &           -PTNLT9(KSTART:KPROF,JLEV)
                ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)
     &           +(1.+PXI)*PTSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYTNL(KSTART:KPROF)=1.5*(ZMOY1T(KSTART:KPROF)
     &           +(1.+PXI)*PTSI(KSTART:KPROF,JLEV))
     &           -0.5*PTNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                ZMOYTNL(KSTART:KPROF)=(1.+PESGM)
     &           *(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))
     &           -PTNLT9(KSTART:KPROF,JLEV)
                ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)
     &           +PTSI(KSTART:KPROF,JLEV)
              ELSE
                ZMOYTNL(KSTART:KPROF)=
     &           1.5*(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))
     &           -0.5*PTNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
          ENDIF
          IF (PXI.GT.0.) THEN
            PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)
     &       +(1.+PXI)*PTSI(KSTART:KPROF,JLEV)
          ELSE
            PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)
     &       +PTSI(KSTART:KPROF,JLEV)
          ENDIF
          IF (KTLAG.EQ.1) THEN
            IF (PXI.GT.0.) THEN
              PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYTNL(KSTART:KPROF)
              PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &         -ZXIGP*PTSI(KSTART:KPROF,JLEV)
              PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &         +PTT0(KSTART:KPROF,JLEV)
     &         -ZXIGM*PTSI(KSTART:KPROF,JLEV)
              PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
            ELSE
              PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOYTNL(KSTART:KPROF)
              PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &         -PESGP*PTSI(KSTART:KPROF,JLEV)
              PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &         +PTT0(KSTART:KPROF,JLEV)
     &         -PESGM*PTSI(KSTART:KPROF,JLEV)
              PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KTLAG.EQ.2) THEN
            IF (PXI.GT.0.) THEN
              PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &         +ZMOYTNL(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
              PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &         +PTT0(KSTART:KPROF,JLEV)
     &         +ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
              PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
            ELSE
              PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOYTNL(KSTART:KPROF)
     &         -PESGP*PTSI(KSTART:KPROF,JLEV)
              PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &         +PTT0(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOYTNL(KSTART:KPROF)
     &         -PESGM*PTSI(KSTART:KPROF,JLEV)
              PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KTLAG.EQ.3) THEN
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &           +ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
                PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &           +ZTNLT0(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
              ELSE
                PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &           +ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
                PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &           +ZMOYTNL(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
              ENDIF
              PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
            ELSE
              IF (LDSETTLS) THEN
                PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &           +ZMOYTNL(KSTART:KPROF)-PESGM*PTSI(KSTART:KPROF,JLEV)
                PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZTNLT0(KSTART:KPROF)
     &           -PESGP*PTSI(KSTART:KPROF,JLEV)
              ELSE
                PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYTNL(KSTART:KPROF)
     &           -PESGM*PTSI(KSTART:KPROF,JLEV)
                PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZMOYTNL(KSTART:KPROF)
     &           -PESGP*PTSI(KSTART:KPROF,JLEV)
              ENDIF
              PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
            ENDIF
            PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &       +PTT0(KSTART:KPROF,JLEV)
          ENDIF
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &     -PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
          PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &     +PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)

        ENDDO

      ELSE

        DO JLEV=1,KFLEV

          IF (LDNHDYN) THEN
            ZMOY1T(KSTART:KPROF)=
     &       PDTS2*(1.-( 1./(1.-PKAP(KSTART:KPROF,JLEV)) ))
     &       *PTT0(KSTART:KPROF,JLEV)*P3DIVG(KSTART:KPROF,JLEV)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*0.5
     &       *(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))
     &       *PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
          ELSE
            ZMOY1T(KSTART:KPROF)=
     &       PDTS2*PKAP(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)
     &       *PVVEL(KSTART:KPROF,JLEV)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*PCORDIF(JLEV)
     &       *PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)
     &       +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*0.5
     &       *(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))
     &       *PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
          ENDIF
          PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)
     &     *PTOD0(KSTART:KPROF,JLEV)
          IF (KTLAG.EQ.1) THEN
            PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &       +2.*ZMOY1T(KSTART:KPROF)
            PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &       -PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
            PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &       +PTT9(KSTART:KPROF,JLEV)
     &       +PESGM*PTSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))
     &       +PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
          ELSEIF (KTLAG.EQ.2) THEN
            PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1T(KSTART:KPROF)
     &       -PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
            PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &       +PTT9(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1T(KSTART:KPROF)+PESGM*PTSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))
     &       +PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
          ELSEIF (KTLAG.EQ.3) THEN
            PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)
     &       +PESGM*ZMOY1T(KSTART:KPROF)+PESGM*PTSI(KSTART:KPROF,JLEV)
     &       +PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))
            PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)
     &       +PESGP*ZMOY1T(KSTART:KPROF)
     &       -PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
            PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)
     &       +PTT9(KSTART:KPROF,JLEV)
     &       +PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
          ENDIF
          PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)

        ENDDO

      ENDIF

!*       3.   Other thermodynamic equations: 
!             - Moisture equation.
!             - Prognostic ozone equation (EC).
!             - Liquid water, ice and cloudiness equations.

      IF (LDTWOTL) THEN

        PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)
     &   +PQT0(KSTART:KPROF,1:KFLEV)
        IF (LDGPO3) THEN
          PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)
     &     +PO3T0(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF (LDADVL) THEN
          PLL9(KSTART:KPROF,1:KFLEV) = PLL9(KSTART:KPROF,1:KFLEV)
     &     +PLT0(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF (LDADVI) THEN
          PIL9(KSTART:KPROF,1:KFLEV) = PIL9(KSTART:KPROF,1:KFLEV)
     &     +PIT0(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF(LDADVA) THEN
          PAL9(KSTART:KPROF,1:KFLEV) = PAL9(KSTART:KPROF,1:KFLEV)
     &     +PAT0(KSTART:KPROF,1:KFLEV)
        ENDIF

      ELSE

        PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)
     &   +PQT9(KSTART:KPROF,1:KFLEV)
        IF (LDGPO3) THEN
          PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)
     &     +PO3T9(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF (LDADVL) THEN
          PLL9(KSTART:KPROF,1:KFLEV) = PLL9(KSTART:KPROF,1:KFLEV)
     &     +PLT9(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF (LDADVI) THEN
          PIL9(KSTART:KPROF,1:KFLEV) = PIL9(KSTART:KPROF,1:KFLEV)
     &     +PIT9(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF(LDADVA) THEN
          PAL9(KSTART:KPROF,1:KFLEV) = PAL9(KSTART:KPROF,1:KFLEV)
     &     +PAT9(KSTART:KPROF,1:KFLEV)
        ENDIF

      ENDIF

!*       4.   Passive scalars equations.

      IF (LDTWOTL) THEN

        DO JVAR=1,KFPASS
          PSVL9(KSTART:KPROF,1:KFLEV,JVAR)=
     &     PSVL9(KSTART:KPROF,1:KFLEV,JVAR)
     &     +PSVT0(KSTART:KPROF,1:KFLEV,JVAR)
        ENDDO

      ELSE

        DO JVAR=1,KFPASS
          PSVL9(KSTART:KPROF,1:KFLEV,JVAR)=
     &     PSVL9(KSTART:KPROF,1:KFLEV,JVAR)
     &     +PSVT9(KSTART:KPROF,1:KFLEV,JVAR)
        ENDDO

      ENDIF

!*       5.   Anhydrostatic variables equations.

      IF (LDNHDYN) THEN
 
!       * rescaled pressure departure.
 
        IF (LDTWOTL) THEN
 
          DO JLEV=1,KFLEV
 
            PSPDSI(KSTART:KPROF,JLEV)=
     &       PBDT(KSTART:KPROF)*PSPDS0(KSTART:KPROF,JLEV)
            ZMOY1SPD(KSTART:KPROF)=PDTS2*PTNDPD(KSTART:KPROF,JLEV)
            IF (KSTEP.LE.0) THEN
              ZMOYSPDNL(KSTART:KPROF)=
     &         ZMOY1SPD(KSTART:KPROF)+PSPDSI(KSTART:KPROF,JLEV)
              ZSPDNLT0(KSTART:KPROF)=
     &         ZMOY1SPD(KSTART:KPROF)+PSPDSI(KSTART:KPROF,JLEV)
            ELSE
              IF (PXI.GT.0.) THEN
                IF (LDSETTLS) THEN
                  ZMOYSPDNL(KSTART:KPROF)=2.*(ZMOY1SPD(KSTART:KPROF)
     &             +(1.+PXI)*PSPDSI(KSTART:KPROF,JLEV))
     &             -PSPDNLT9(KSTART:KPROF,JLEV)
                  ZSPDNLT0(KSTART:KPROF)=ZMOY1SPD(KSTART:KPROF)
     &             +(1.+PXI)*PSPDSI(KSTART:KPROF,JLEV)
                ELSE
                  ZMOYSPDNL(KSTART:KPROF)=1.5*(ZMOY1SPD(KSTART:KPROF)
     &             +(1.+PXI)*PSPDSI(KSTART:KPROF,JLEV))
     &             -0.5*PSPDNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ELSE
                IF (LDSETTLS) THEN
                  ZMOYSPDNL(KSTART:KPROF)=(1.+PESGM)
     &             *(ZMOY1SPD(KSTART:KPROF)+PSPDSI(KSTART:KPROF,JLEV))
     &             -PSPDNLT9(KSTART:KPROF,JLEV)
                  ZSPDNLT0(KSTART:KPROF)=ZMOY1SPD(KSTART:KPROF)
     &             +PSPDSI(KSTART:KPROF,JLEV)
                ELSE
                  ZMOYSPDNL(KSTART:KPROF)=1.5*
     &             (ZMOY1SPD(KSTART:KPROF)+PSPDSI(KSTART:KPROF,JLEV))
     &             -0.5*PSPDNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ENDIF
            ENDIF
            IF (PXI.GT.0.) THEN
              PSPDNLT9(KSTART:KPROF,JLEV)=ZMOY1SPD(KSTART:KPROF)
     &         +(1.+PXI)*PSPDSI(KSTART:KPROF,JLEV)
            ELSE
              PSPDNLT9(KSTART:KPROF,JLEV)=ZMOY1SPD(KSTART:KPROF)
     &         +PSPDSI(KSTART:KPROF,JLEV)
            ENDIF
            IF (KSPDLAG.EQ.1) THEN
              IF (PXI.GT.0.) THEN
                PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &           +2.*ZMOYSPDNL(KSTART:KPROF)
                PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &           -ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
                PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &           +PSPDT0(KSTART:KPROF,JLEV)
     &           -ZXIGM*PSPDSI(KSTART:KPROF,JLEV)
                PSPDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
              ELSE
                PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &           +2.*ZMOYSPDNL(KSTART:KPROF)
                PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &           -PESGP*PSPDSI(KSTART:KPROF,JLEV)
                PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &           +PSPDT0(KSTART:KPROF,JLEV)
     &           -PESGM*PSPDSI(KSTART:KPROF,JLEV)
                PSPDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSPDSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSEIF (KSPDLAG.EQ.2) THEN
              IF (PXI.GT.0.) THEN
                PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &           +ZMOYSPDNL(KSTART:KPROF)
     &           -ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
                PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &           +PSPDT0(KSTART:KPROF,JLEV)
     &           +ZMOYSPDNL(KSTART:KPROF)
     &           -ZXIGM*PSPDSI(KSTART:KPROF,JLEV)
                PSPDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
              ELSE
                PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZMOYSPDNL(KSTART:KPROF)
     &           -PESGP*PSPDSI(KSTART:KPROF,JLEV)
                PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &           +PSPDT0(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYSPDNL(KSTART:KPROF)
     &           -PESGM*PSPDSI(KSTART:KPROF,JLEV)
                PSPDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSPDSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSEIF (KSPDLAG.EQ.3) THEN
              IF (PXI.GT.0.) THEN
                IF (LDSETTLS) THEN
                  PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSPDNL(KSTART:KPROF)
     &             -ZXIGM*PSPDSI(KSTART:KPROF,JLEV)
                  PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &             +ZSPDNLT0(KSTART:KPROF)
     &             -ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
                ELSE
                  PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSPDNL(KSTART:KPROF)
     &             -ZXIGM*PSPDSI(KSTART:KPROF,JLEV)
                  PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &             +ZMOYSPDNL(KSTART:KPROF)
     &             -ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
                ENDIF
                PSPDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSPDSI(KSTART:KPROF,JLEV)
              ELSE
                IF (LDSETTLS) THEN
                  PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSPDNL(KSTART:KPROF)
     &             -PESGM*PSPDSI(KSTART:KPROF,JLEV)
                  PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &             +PESGP*ZSPDNLT0(KSTART:KPROF)
     &             -PESGP*PSPDSI(KSTART:KPROF,JLEV)
                ELSE
                  PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &             +PESGM*ZMOYSPDNL(KSTART:KPROF)
     &             -PESGM*PSPDSI(KSTART:KPROF,JLEV)
                  PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &             +PESGP*ZMOYSPDNL(KSTART:KPROF)
     &             -PESGP*PSPDSI(KSTART:KPROF,JLEV)
                ENDIF
                PSPDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSPDSI(KSTART:KPROF,JLEV)
              ENDIF
              PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &         +PSPDT0(KSTART:KPROF,JLEV)
            ENDIF

          ENDDO
 
        ELSE
 
          DO JLEV=1,KFLEV
 
            PSPDSI(KSTART:KPROF,JLEV)=
     &       PBDT(KSTART:KPROF)*PSPDS0(KSTART:KPROF,JLEV)
            ZMOY1SPD(KSTART:KPROF)=PDTS2*PTNDPD(KSTART:KPROF,JLEV)
            IF (KSPDLAG.EQ.1) THEN
              PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOY1SPD(KSTART:KPROF)
              PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &         +PSPDT9(KSTART:KPROF,JLEV)
     &         +PESGM*PSPDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBDT(KSTART:KPROF)*PSPDS9(KSTART:KPROF,JLEV))
            ELSEIF (KSPDLAG.EQ.2) THEN
              PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOY1SPD(KSTART:KPROF)
              PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &         +PSPDT9(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOY1SPD(KSTART:KPROF)
     &         +PESGM*PSPDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBDT(KSTART:KPROF)*PSPDS9(KSTART:KPROF,JLEV))
            ELSEIF (KSPDLAG.EQ.3) THEN
              PSPDL0(KSTART:KPROF,JLEV)=PSPDL0(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOY1SPD(KSTART:KPROF)
     &         +PESGM*PSPDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBDT(KSTART:KPROF)*PSPDS9(KSTART:KPROF,JLEV))
              PSPDT1(KSTART:KPROF,JLEV)=PSPDT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOY1SPD(KSTART:KPROF)
              PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV)
     &         +PSPDT9(KSTART:KPROF,JLEV)
            ENDIF
            PSPDSI(KSTART:KPROF,JLEV)=PSPDSI(KSTART:KPROF,JLEV)*PESGP
 
          ENDDO
 
        ENDIF
 
!       * rescaled "pseudo" vertical divergence.
!         code is currently valid only for LDADVF=.F.
 
        IF (LDTWOTL) THEN
 
          DO JLEV=1,KFLEV
 
            PSVDSI(KSTART:KPROF,JLEV)=PBT*PLPD0(KSTART:KPROF,JLEV)
            ZMOY1SVD(KSTART:KPROF)=PDTS2*PTNDVD(KSTART:KPROF,JLEV)
            IF (KSTEP.LE.0) THEN
              ZMOYSVDNL(KSTART:KPROF)=ZMOY1SVD(KSTART:KPROF)
     &         +PSVDSI(KSTART:KPROF,JLEV)
              ZSVDNLT0(KSTART:KPROF)=ZMOY1SVD(KSTART:KPROF)
     &         +PSVDSI(KSTART:KPROF,JLEV)
            ELSE
              IF (PXI.GT.0.) THEN
                IF (LDSETTLS) THEN
                  ZMOYSVDNL(KSTART:KPROF)=2.*(ZMOY1SVD(KSTART:KPROF)
     &             +(1.+PXI)*PSVDSI(KSTART:KPROF,JLEV))
     &             -PSVDNLT9(KSTART:KPROF,JLEV)
                  ZSVDNLT0(KSTART:KPROF)=ZMOY1SVD(KSTART:KPROF)
     &             +(1.+PXI)*PSVDSI(KSTART:KPROF,JLEV)
                ELSE
                  ZMOYSVDNL(KSTART:KPROF)=1.5*(ZMOY1SVD(KSTART:KPROF)
     &             +(1.+PXI)*PSVDSI(KSTART:KPROF,JLEV))
     &             -0.5*PSVDNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ELSE
                IF (LDSETTLS) THEN
                  ZMOYSVDNL(KSTART:KPROF)=(1.+PESGM)
     &             *(ZMOY1SVD(KSTART:KPROF)+PSVDSI(KSTART:KPROF,JLEV))
     &             -PSVDNLT9(KSTART:KPROF,JLEV)
                  ZSVDNLT0(KSTART:KPROF)=ZMOY1SVD(KSTART:KPROF)
     &             +PSVDSI(KSTART:KPROF,JLEV)
                ELSE
                  ZMOYSVDNL(KSTART:KPROF)=1.5*
     &             (ZMOY1SVD(KSTART:KPROF)+PSVDSI(KSTART:KPROF,JLEV))
     &             -0.5*PSVDNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ENDIF
            ENDIF
            IF (PXI.GT.0.) THEN
              PSVDNLT9(KSTART:KPROF,JLEV)=ZMOY1SVD(KSTART:KPROF)
     &         +(1.+PXI)*PSVDSI(KSTART:KPROF,JLEV)
            ELSE
              PSVDNLT9(KSTART:KPROF,JLEV)=ZMOY1SVD(KSTART:KPROF)
     &         +PSVDSI(KSTART:KPROF,JLEV)
            ENDIF
            IF (KSVDLAG.EQ.1) THEN
              IF (PXI.GT.0.) THEN
                PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &           +2.*ZMOYSVDNL(KSTART:KPROF)
                PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &           -ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
                PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &           +PSVDT0(KSTART:KPROF,JLEV)
     &           -ZXIGM*PSVDSI(KSTART:KPROF,JLEV)
                PSVDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
              ELSE
                PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &           +2.*ZMOYSVDNL(KSTART:KPROF)
                PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &           -PESGP*PSVDSI(KSTART:KPROF,JLEV)
                PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &           +PSVDT0(KSTART:KPROF,JLEV)
     &           -PESGM*PSVDSI(KSTART:KPROF,JLEV)
                PSVDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSVDSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSEIF (KSVDLAG.EQ.2) THEN
              IF (PXI.GT.0.) THEN
                PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &           +ZMOYSVDNL(KSTART:KPROF)
     &           -ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
                PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &           +PSVDT0(KSTART:KPROF,JLEV)
     &           +ZMOYSVDNL(KSTART:KPROF)
     &           -ZXIGM*PSVDSI(KSTART:KPROF,JLEV)
                PSVDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
              ELSE
                PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &           +PESGP*ZMOYSVDNL(KSTART:KPROF)
     &           -PESGP*PSVDSI(KSTART:KPROF,JLEV)
                PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &           +PSVDT0(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYSVDNL(KSTART:KPROF)
     &           -PESGM*PSVDSI(KSTART:KPROF,JLEV)
                PSVDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSVDSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSEIF (KSVDLAG.EQ.3) THEN
              IF (PXI.GT.0.) THEN
                IF (LDSETTLS) THEN
                  PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSVDNL(KSTART:KPROF)
     &             -ZXIGM*PSVDSI(KSTART:KPROF,JLEV)
                  PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &             +ZSVDNLT0(KSTART:KPROF)
     &             -ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
                ELSE
                  PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSVDNL(KSTART:KPROF)
     &             -ZXIGM*PSVDSI(KSTART:KPROF,JLEV)
                  PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &             +ZMOYSVDNL(KSTART:KPROF)
     &             -ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
                ENDIF
                PSVDSI(KSTART:KPROF,JLEV)=
     &           ZXIGP*PSVDSI(KSTART:KPROF,JLEV)
              ELSE
                IF (LDSETTLS) THEN
                  PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &             +ZMOYSVDNL(KSTART:KPROF)
     &             -PESGM*PSVDSI(KSTART:KPROF,JLEV)
                  PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &             +PESGP*ZSVDNLT0(KSTART:KPROF)
     &             -PESGP*PSVDSI(KSTART:KPROF,JLEV)
                ELSE
                  PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &             +PESGM*ZMOYSVDNL(KSTART:KPROF)
     &             -PESGM*PSVDSI(KSTART:KPROF,JLEV)
                  PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &             +PESGP*ZMOYSVDNL(KSTART:KPROF)
     &             -PESGP*PSVDSI(KSTART:KPROF,JLEV)
                ENDIF
                PSVDSI(KSTART:KPROF,JLEV)=
     &           PESGP*PSVDSI(KSTART:KPROF,JLEV)
              ENDIF
              PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &         +PSVDT0(KSTART:KPROF,JLEV)
            ENDIF

          ENDDO
 
        ELSE
 
          DO JLEV=1,KFLEV
 
            PSVDSI(KSTART:KPROF,JLEV)=PBT*PLPD0(KSTART:KPROF,JLEV)
            ZMOY1SVD(KSTART:KPROF)=PDTS2*PTNDVD(KSTART:KPROF,JLEV)
            IF (KSVDLAG.EQ.1) THEN
              PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &         +2.*ZMOY1SVD(KSTART:KPROF)
              PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &         +PSVDT9(KSTART:KPROF,JLEV)
     &         +PESGM*PSVDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBT*PLPD9(KSTART:KPROF,JLEV))
            ELSEIF (KSVDLAG.EQ.2) THEN
              PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOY1SVD(KSTART:KPROF)
              PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &         +PSVDT9(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOY1SVD(KSTART:KPROF)
     &         +PESGM*PSVDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBT*PLPD9(KSTART:KPROF,JLEV))
            ELSEIF (KSVDLAG.EQ.3) THEN
              PSVDL0(KSTART:KPROF,JLEV)=PSVDL0(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOY1SVD(KSTART:KPROF)
     &         +PESGM*PSVDSI(KSTART:KPROF,JLEV)
     &         +PESGM*(-PBT*PLPD9(KSTART:KPROF,JLEV))
              PSVDT1(KSTART:KPROF,JLEV)=PSVDT1(KSTART:KPROF,JLEV)
     &         +PESGP*ZMOY1SVD(KSTART:KPROF)
              PSVDL9(KSTART:KPROF,JLEV)=PSVDL9(KSTART:KPROF,JLEV)
     &         +PSVDT9(KSTART:KPROF,JLEV)
            ENDIF
            PSVDSI(KSTART:KPROF,JLEV)=PSVDSI(KSTART:KPROF,JLEV)*PESGP

          ENDDO
 
        ENDIF
 
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LATTEX


