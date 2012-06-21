      SUBROUTINE LATTES(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN
     &                 ,KLOSP,KVLAG,PDT,PDTS2,PBDT,PXI
     &                 ,PCMSLP0,PTSUR,PVP00,PRD
     &                 ,KSTEP,LDTWOTL,LDVENIN,LDSETTLS
     &                 ,PESGP,PESGM
     &                 ,PVDELB,POROG,POROGL,POROGM
     &                 ,PSDIV0,PSDIV9,PEVEL,PDELP0,PRES0,PRES9
     &                 ,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9
     &                 ,PSPNLT9,PCL0,PX0,PCL9,PX9,PSPT1,PSPSI
     &                 )

#ifdef DOC
!**** *LATTES*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for bi-dimensional
!                 variables (continuity equation).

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
!          Equations considered here are equations for bi-dimensional
!          variables: continuity equation.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.

!**   Interface.
!     ----------
!        *CALL* *LATTES(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KLOSP   - 0 or 1: ln(ps) or ps as prognostic variable in
!                    continuity equation.
!          KVLAG   - type of SL discretisation for continuity equation.
!          PDT     - time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; 2*time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PDTS2   - 0.5*PDT.
!          PBDT    - zbt if semi-implicit scheme with unreduced
!                    divergence, zbt*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence, where zbt
!                    is equal to PDTS2*BETADT (BETADT is in YOMDYN) or zero
!                    according to the value of CDCONF.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme
!          PCMSLP0 - Coefficient for Tanguay/Ritchie modification.
!          PTSUR   - Standard surface temperature.
!          PVP00   - Standard surface pressure.
!          PRD     - Dry air constant.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDVENIN - .T./.F.: Vertical non-interpolating/Vertical interpolating
!                    semi-lagrangian scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PVDELB  - (Delta B) on layers (p=A+B*ps).
!          POROG   - Orography.
!          POROGL  - Zonal derivative of orography.
!          POROGM  - Meridian derivative of orography.
!          PSDIV0  - semi-implicit term at time t for continuity equation
!                    (Nu*D).
!          PSDIV9  - semi-implicit term at time t-dt for continuity equation
!                    (Nu*D).
!          PEVEL   - w=(etadot*dp/deta) at t.
!          PDELP0  - pressure depths (Delta p) on layers at t.
!          PRES0   - pressure on an interlayer at t.
!          PRES9   - pressure on an interlayer at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PDIVT0  - divergence at t.
!          PSPT0   - ps (KLOSP=1) or ln(ps) (KLOSP=0) at t.
!          PSPT0L  - zonal derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PSPT0M  - meridian derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PSPT9   - ps (KLOSP=1) or ln(ps) (KLOSP=0) at t-dt.

!        INPUT/OUTPUT:
!          PSPNLT9 - nonlinear term in continuity-equn at t-dt.
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!          PX0     - 2D semi-lagrangian quantity to be interpolated at the
!                    medium point if KVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KVLAG=3 for
!                    the continuity equation.
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!          PX9     - 2D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.

!        OUTPUT:
!          PSPSI   - Part of the t semi-implicit term evaluated at the
!                    final point in the continuity equation, match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation..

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old parts 3.3 et 3.4 
!        of LACDYN. 
!        DO loops have been updated according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!        Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA, PESAP, PESAM, PESAA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        D. Dvorak    98-03-12: radiative upper boundary condition ("lrubc").
!        K. YESSAD (July 1998): cleaning
!         - rewriting of option "lrubc" in a manner more consistent with
!           the writing of option "ndpsfi=1".
!         - removal of option NODEC=2
!         - merge of VESLA and VESL into VESL
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - PVIDT0 renamed into PDIVT0.
!         - rewrite code in a more vectorisable way.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFLEV
      INTEGER,INTENT(IN) ::  KFLSA
      INTEGER,INTENT(IN) ::  KFLEN
      INTEGER,INTENT(IN) ::  KLOSP
      INTEGER,INTENT(IN) ::  KVLAG
      REAL,INTENT(IN) ::  PDT
      REAL,INTENT(IN) ::  PDTS2
      REAL,INTENT(IN) ::  PBDT(KPROMA)
      REAL,INTENT(IN) ::  PXI
      REAL,INTENT(IN) ::  PCMSLP0
      REAL,INTENT(IN) ::  PTSUR
      REAL,INTENT(IN) ::  PVP00
      REAL,INTENT(IN) ::  PRD
      INTEGER,INTENT(IN) ::  KSTEP
      LOGICAL,INTENT(IN) ::  LDTWOTL
      LOGICAL,INTENT(IN) ::  LDVENIN
      LOGICAL,INTENT(IN) ::  LDSETTLS
      REAL,INTENT(IN) ::  PESGP
      REAL,INTENT(IN) ::  PESGM
      REAL,INTENT(IN) ::  PVDELB(KFLEV)
      REAL,INTENT(IN) ::  POROG(KPROMA)
      REAL,INTENT(IN) ::  POROGL(KPROMA)
      REAL,INTENT(IN) ::  POROGM(KPROMA)
      REAL,INTENT(IN) ::  PSDIV0(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PSDIV9(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PDELP0(KPROMA,0:KFLEV+1)
      REAL,INTENT(IN) ::  PRES0(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PRES9(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PDIVT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSPT0(KPROMA)
      REAL,INTENT(IN) ::  PSPT0L(KPROMA)
      REAL,INTENT(IN) ::  PSPT0M(KPROMA)
      REAL,INTENT(IN) ::  PSPT9(KPROMA)

!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) ::  PSPNLT9(KPROMA,KFLEV)
      REAL,INTENT(INOUT) ::  PCL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PX0(KPROMA)
      REAL,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(INOUT) ::  PX9(KPROMA)
      REAL,INTENT(INOUT) ::  PSPT1(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PSPSI(KPROMA)

!     LOCAL:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * ZMOY1SP is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZSPNLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
!     * ZMOYSPNL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
      REAL ZMOY1SP(KPROMA)
      REAL ZSPNLT0(KPROMA)
      REAL ZMOYSPNL(KPROMA)
      REAL ZSPTB(KPROMA)
      REAL ZUSPS0(KPROMA)
      REAL ZUSPS9(KPROMA)

!     ------------------------------------------------------------------

!*       *   Preliminary initialisations.

      DO JROF=KSTART,KPROF
        ZSPTB(JROF) = 0.
      ENDDO

      IF (KLOSP.EQ.0) THEN
        DO JROF=KSTART,KPROF
          ZUSPS0(JROF)=1./PRES0(JROF,KFLEV)
          IF (.NOT.LDTWOTL) ZUSPS9(JROF)=1./PRES9(JROF,KFLEV)
        ENDDO
        ZCMSLP=PCMSLP0/(PRD*PTSUR)
      ELSEIF (KLOSP.EQ.1) THEN
        DO JROF=KSTART,KPROF
          ZUSPS0(JROF)=1.
          ZUSPS9(JROF)=1.
        ENDDO
        ZCMSLP=PCMSLP0*PVP00/(PRD*PTSUR)
      ENDIF

      IF (KSTEP.LE.0) THEN
        ZXIGM=(1.-PXI)
        ZXIGP=(1.+PXI)
      ELSE
        ZXIGM=(1.+PXI)
        ZXIGP=(1.+PXI)
      ENDIF

!*       *   Continuity equation.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZSPTB(JROF)=ZSPTB(JROF)-PDTS2*
     &       ( PDELP0(JROF,JLEV)*PDIVT0(JROF,JLEV)*ZUSPS0(JROF)
     &       +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &       +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
          ENDDO
        ENDDO

        DO JROF=KSTART,KPROF
          ZSPTB(JROF)=ZSPTB(JROF)
     &     +PDTS2*PEVEL(JROF,0)*ZUSPS0(JROF)
     &     -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) 
          PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
        ENDDO

        IF (KVLAG.EQ.1) THEN

          DO JLEV=1,KFLEV
            ZMOY1SP(KSTART:KPROF)=PDTS2*
     &       (PUT0(KSTART:KPROF,JLEV)
     &       *(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))
     &       +PVT0(KSTART:KPROF,JLEV)
     &       *(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
     &       +ZSPTB(KSTART:KPROF)
            IF (KSTEP.LE.0) THEN
              ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
            ELSE
              IF (PXI.GT.0.) THEN
                ZMOYSPNL(KSTART:KPROF)=1.5*
     &           (ZMOY1SP(KSTART:KPROF)+(1.+PXI)*PSPSI(KSTART:KPROF))
     &           -0.5*PSPNLT9(KSTART:KPROF,JLEV)
              ELSE
                ZMOYSPNL(KSTART:KPROF)=1.5*
     &           (ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))
     &           -0.5*PSPNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
            IF (PXI.GT.0.) THEN
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +(1.+PXI)*PSPSI(KSTART:KPROF)
            ELSE
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
            ENDIF
            PCL0(KSTART:KPROF,JLEV)=PCL0(KSTART:KPROF,JLEV)
     &       +2.*ZMOYSPNL(KSTART:KPROF)
          ENDDO

          IF (PXI.GT.0.) THEN
            DO JROF=KSTART,KPROF
              PX0(JROF)=0.
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         -ZXIGM*PSPSI(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -ZXIGP*PSPSI(JROF)
              PSPSI(JROF)=ZXIGP*PSPSI(JROF)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PX0(JROF)=0.
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         -PESGM*PSPSI(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -PESGP*PSPSI(JROF)
              PSPSI(JROF)=PESGP*PSPSI(JROF)
            ENDDO
          ENDIF

        ELSEIF (KVLAG.EQ.2) THEN

          DO JLEV=1,KFLEV
            ZMOY1SP(KSTART:KPROF)=PDTS2*
     &       (PUT0(KSTART:KPROF,JLEV)
     &       *(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))
     &       +PVT0(KSTART:KPROF,JLEV)
     &       *(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
     &       +ZSPTB(KSTART:KPROF)
            IF (KSTEP.LE.0) THEN
              ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
            ELSE
              IF (PXI.GT.0.) THEN
                ZMOYSPNL(KSTART:KPROF)=1.5*
     &           (ZMOY1SP(KSTART:KPROF)+(1.+PXI)*PSPSI(KSTART:KPROF))
     &           -0.5*PSPNLT9(KSTART:KPROF,JLEV)
              ELSE
                ZMOYSPNL(KSTART:KPROF)=1.5*
     &           (ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))
     &           -0.5*PSPNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
            IF (PXI.GT.0.) THEN
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +(1.+PXI)*PSPSI(KSTART:KPROF)
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &         +ZMOYSPNL(KSTART:KPROF)
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &         +PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
            ELSE
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &         +PESGM*ZMOYSPNL(KSTART:KPROF)
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &         +PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
            ENDIF
          ENDDO

          IF (PXI.GT.0.) THEN
            DO JROF=KSTART,KPROF
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         -ZXIGM*PSPSI(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -ZXIGP*PSPSI(JROF)
              PSPSI(JROF)=ZXIGP*PSPSI(JROF)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         -PESGM*PSPSI(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -PESGP*PSPSI(JROF)
              PSPSI(JROF)=PESGP*PSPSI(JROF)
            ENDDO
          ENDIF

        ELSEIF (KVLAG.EQ.3) THEN

          DO JLEV=1,KFLEV
            ZMOY1SP(KSTART:KPROF)=PDTS2*
     &       (PUT0(KSTART:KPROF,JLEV)
     &       *(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))
     &       +PVT0(KSTART:KPROF,JLEV)
     &       *(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
     &       +ZSPTB(KSTART:KPROF)
            IF (KSTEP.LE.0) THEN
              ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
              ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
            ELSE
              IF (PXI.GT.0.) THEN
                IF (LDSETTLS) THEN
                  ZMOYSPNL(KSTART:KPROF)=2.*
     &             (ZMOY1SP(KSTART:KPROF)+(1.+PXI)*PSPSI(KSTART:KPROF))
     &             -PSPNLT9(KSTART:KPROF,JLEV)
                  ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &             +(1.+PXI)*PSPSI(KSTART:KPROF)
                ELSE
                  ZMOYSPNL(KSTART:KPROF)=1.5*
     &             (ZMOY1SP(KSTART:KPROF)+(1.+PXI)*PSPSI(KSTART:KPROF))
     &             -0.5*PSPNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ELSE
                IF (LDSETTLS) THEN
                  ZMOYSPNL(KSTART:KPROF)=(1.+PESGM)*
     &             (ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))
     &             -PSPNLT9(KSTART:KPROF,JLEV)
                  ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &             +PSPSI(KSTART:KPROF)
                ELSE
                  ZMOYSPNL(KSTART:KPROF)=1.5*
     &             (ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))
     &             -0.5*PSPNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ENDIF
            ENDIF
            IF (PXI.GT.0.) THEN
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +(1.+PXI)*PSPSI(KSTART:KPROF)
              IF (LDSETTLS) THEN
                PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &           +ZMOYSPNL(KSTART:KPROF)
     &           -ZXIGM*PSPSI(KSTART:KPROF)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &           +PVDELB(JLEV)*ZSPNLT0(KSTART:KPROF)
              ELSE
                PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &           +ZMOYSPNL(KSTART:KPROF)
     &           -ZXIGM*PSPSI(KSTART:KPROF)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &           +PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
              ENDIF
            ELSE
              PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
     &         +PSPSI(KSTART:KPROF)
              IF (LDSETTLS) THEN
                PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &           +ZMOYSPNL(KSTART:KPROF)
     &           -PESGM*PSPSI(KSTART:KPROF)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &           +PESGP*PVDELB(JLEV)*ZSPNLT0(KSTART:KPROF)
              ELSE
                PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)
     &           +PESGM*ZMOYSPNL(KSTART:KPROF)
     &           -PESGM*PSPSI(KSTART:KPROF)
                PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &           +PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
              ENDIF
            ENDIF
          ENDDO

          IF (PXI.GT.0.) THEN
            DO JROF=KSTART,KPROF
              PX0(JROF)=0.
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -ZXIGP*PSPSI(JROF)
              PSPSI(JROF)=ZXIGP*PSPSI(JROF)
            ENDDO
          ELSE
            DO JROF=KSTART,KPROF
              PX0(JROF)=0.
              PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &         +PX9(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &         -PESGP*PSPSI(JROF)
              PSPSI(JROF)=PESGP*PSPSI(JROF)
            ENDDO
          ENDIF

        ENDIF

      ELSE

        IF (KVLAG.EQ.1) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PCL0(JROF,JLEV)=PCL0(JROF,JLEV)+PDT*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
              ZSPTB(JROF)=ZSPTB(JROF)-PDT*
     &         (PDELP0(JROF,JLEV)*PDIVT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PESGM*ZSPTC
     &       +PX9(JROF)*ZUSPS9(JROF)
            PX0 (JROF)=PX0(JROF)+ZSPTB(JROF)
     &       +PDT*PEVEL(JROF,0)*ZUSPS0(JROF)
     &       -PDT*PEVEL(JROF,KFLEV)*ZUSPS0(JROF)
            PSPSI(JROF)=PESGP*PSPSI(JROF)
          ENDDO

        ELSEIF (KVLAG.EQ.2) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZMOYS2=PDTS2*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
              ZMOYS3=-PDTS2*
     &         (PDELP0(JROF,JLEV)*PDIVT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
              PSPT1(JROF)=PSPT1(JROF)+ZMOYS2*PVDELB(JLEV)+ZMOYS3
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*ZMOYS2
              ZSPTB(JROF)=ZSPTB(JROF)+ZMOYS3
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PESGP*( PSPT1(JROF)
     &       +PDTS2*PEVEL(JROF,0)*ZUSPS0(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) )
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PX9(JROF)*ZUSPS9(JROF)
     &       +PESGM*ZSPTC
     &       +PESGM*(ZSPTB(JROF)
     &       +PDTS2*PEVEL(JROF,0)*ZUSPS0(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) )
            PSPSI(JROF)=PESGP*PSPSI(JROF)
          ENDDO

          IF (LDVENIN) THEN
            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PX9(JROF)
              ENDDO
            ENDDO
          ENDIF

        ELSEIF (KVLAG.EQ.3) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZMOYS2=PDTS2*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
              ZMOYS3=-PDTS2*
     &         ( PDELP0(JROF,JLEV)*PDIVT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
              PSPT1(JROF)=PSPT1(JROF)+ZMOYS2*PVDELB(JLEV)+ZMOYS3
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESGM*ZMOYS2
              ZSPTB(JROF)=ZSPTB(JROF)+ZMOYS3
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PESGP*( PSPT1(JROF)
     &       +PDTS2*PEVEL(JROF,0)*ZUSPS0(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) )
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PX9(JROF)*ZUSPS9(JROF)
            PX0 (JROF)=PX0(JROF)+PESGM*ZSPTC
     &       +PESGM*(ZSPTB(JROF)
     &       +PDTS2*PEVEL(JROF,0)*ZUSPS0(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF))
            PSPSI(JROF)=PESGP*PSPSI(JROF)
          ENDDO

          IF (LDVENIN) THEN
            DO JLEV=1,KFLEV
              DO JROF=KSTART,KPROF
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PX0(JROF)
              ENDDO
            ENDDO
          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LATTES


