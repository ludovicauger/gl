      SUBROUTINE LATTES(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN
     &                 ,KLOSP,KVLAG,LDNHDYN,LDRUBC,PDT,PDTS2,PBDT,PXI
     &                 ,PCMSLP0,PTSUR,PVP00,PRD
     &                 ,KSTEP,LDTWOTL,LDVENIN
     &                 ,KNODEC,PESGP,PESGM,PESGA,PESAP,PESAM,PESAA
     &                 ,PVDELB,POROG,POROGL,POROGM
     &                 ,PSDIV0,PSDIV9,PEVEL,PEVT,PDELP0,PRES0,PRES9
     &                 ,PUT0,PVT0,PVIDT0,PSPT0,PSPT0L,PSPT0M,PSPT9
     &                 ,PSPNLT9,PCL0,PX0,PCL9,PX9,PCL99,PX99,PSPT1,PSPSI
     &                 )

#ifdef DOC
!**** *LATTES*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for bi-dimensional
!                 variables (continuity equation).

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
!          Equations considered here are equations for bi-dimensional
!          variables: continuity equation.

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
!          LDNHDYN - .T.: non hydrostatic model; .F.: hydrostatic model.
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
!          KNODEC  - Order of the decentering (1 or 2).
!          PESGP   - (1 + decentering factor) for linear terms (SI scheme).
!          PESGM   - (1 - KNODEC * decentering factor) for linear terms.
!          PESGA   - ( (KNODEC-1) * decentering factor ) for linear terms.
!          PESAP   - (1 + decentering factor) for non linear terms.
!          PESAM   - (1 - KNODEC * decentering factor) for non linear terms.
!          PESAA   - ( (KNODEC-1) * decentering factor ) for linear terms.
!          PVDELB  - (Delta B) on layers (p=A+B*ps).
!          POROG   - Orography.
!          POROGL  - Zonal derivative of orography.
!          POROGM  - Meridian derivative of orography.
!          PSDIV0  - semi-implicit term at time t for continuity equation
!                    (Nu*D).
!          PSDIV9  - semi-implicit term at time t-dt for continuity equation
!                    (Nu*D).
!          PEVEL   - w=(etadot*dp/deta) at t.
!          PEVT    - w=(etadot*dp/deta) top  
!          PDELP0  - pressure depths (Delta p) on layers at t.
!          PRES0   - pressure on an interlayer at t.
!          PRES9   - pressure on an interlayer at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PVIDT0  - divergence at t.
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
!          PCL99   - 3D semi-lagrangian quantity to be interpolated at the
!                    anterior point for the continuity equation (2TL scheme).
!          PX99    - 2D semi-lagrangian quantity to be interpolated at the
!                    anterior point for the continuity equation (2TL scheme).
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.

!        OUTPUT:
!          PSPSI   - Part of the t semi-implicit term evaluated at the
!                    final point in the continuity equation.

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
!        D. Dvorak    98-03-12: radiative upper boundary condition.
!     ------------------------------------------------------------------
#endif
      USE YOMDYN   , ONLY : LSETTLS
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

!     INPUT:
      REAL PBDT(KPROMA)
      REAL PESGP
      REAL PESGM
      REAL PESGA
      REAL PESAP
      REAL PESAM
      REAL PESAA
      REAL PVDELB(KFLEV)
      REAL POROG(KPROMA)
      REAL POROGL(KPROMA)
      REAL POROGM(KPROMA)
      REAL PSDIV0(KPROMA,0:KFLEV)
      REAL PSDIV9(KPROMA,0:KFLEV)
      REAL PEVEL(KPROMA,0:KFLEV)
      REAL PEVT (KPROMA)
      REAL PDELP0(KPROMA,0:KFLEV+1)
      REAL PRES0(KPROMA,0:KFLEV)
      REAL PRES9(KPROMA,0:KFLEV)
      REAL PUT0(KPROMA,KFLEV)
      REAL PVT0(KPROMA,KFLEV)
      REAL PVIDT0(KPROMA,KFLEV)
      REAL PSPT0(KPROMA)
      REAL PSPT0L(KPROMA)
      REAL PSPT0M(KPROMA)
      REAL PSPT9(KPROMA)
!     INPUT/OUTPUT:
      REAL PSPNLT9(KPROMA,KFLEV,2)
      REAL PCL0(KPROMA,KFLSA:KFLEN)
      REAL PX0(KPROMA)
      REAL PCL9(KPROMA,KFLSA:KFLEN)
      REAL PX9(KPROMA)
      REAL PCL99(KPROMA,KFLSA:KFLEN)
      REAL PX99(KPROMA)
      REAL PSPT1(KPROMA)
!     OUTPUT:
      REAL PSPSI(KPROMA)
!     LOCAL:
      REAL ZSPTB(KPROMA)
      REAL ZUSPS0(KPROMA)
      REAL ZUSPS9(KPROMA)
      REAL ZSPNLT9SI(KPROMA)
      REAL ZSPSI(KPROMA)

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

!*       *   Continuity equation.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZSPTB(JROF)=ZSPTB(JROF)-PDTS2*
     &       ( PDELP0(JROF,JLEV)*PVIDT0(JROF,JLEV)*ZUSPS0(JROF)
     &       +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &       +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
          ENDDO
        ENDDO

        IF (LDRUBC) THEN
          DO JROF=KSTART,KPROF
            ZSPTB(JROF)=ZSPTB(JROF)+ABS(PDTS2)*PEVT(JROF)*ZUSPS0(JROF)
          ENDDO
        ENDIF

        DO JROF=KSTART,KPROF
          PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
        ENDDO

        IF (KSTEP.LE.0) THEN
          DO JROF=KSTART,KPROF
            ZSPSI(JROF)=PSPSI(JROF)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            ZSPSI(JROF)=PSPSI(JROF)
     &       +0.5*PXI*(PSPNLT9(JROF,1,2)-PSPSI(JROF))
          ENDDO
        ENDIF

        IF (KVLAG.EQ.1) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZSPEX=PDTS2*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
     &         +ZSPTB(JROF)-PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF)
              IF (KSTEP.LE.0) THEN
                ZSPNLT9EX=ZSPEX
                ZSPNLT9SI(JROF)=PSPSI(JROF)
                ZMOYSPEX=ZSPEX
                ZMOYSPSI=PSPSI(JROF)
              ELSE
                ZSPNLT9EX=PSPNLT9(JROF,JLEV,1)
                ZSPNLT9SI(JROF)=PSPNLT9(JROF,JLEV,2)
                ZMOYSPEX=1.5*ZSPEX-0.5*ZSPNLT9EX
                ZMOYSPSI=1.5*PSPSI(JROF)-0.5*ZSPNLT9SI(JROF)
              ENDIF
              PSPNLT9(JROF,JLEV,1)=ZSPEX
              PSPNLT9(JROF,JLEV,2)=PSPSI(JROF)
              PCL0(JROF,JLEV)=PCL0(JROF,JLEV)
     &         +2.0*ZMOYSPEX+2.0*ZMOYSPSI
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PX0(JROF)=0.
            PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &       -PESGM*ZSPSI(JROF)
     &       +PX9(JROF)*ZUSPS0(JROF)
            IF (KSTEP.LE.0) THEN
              PX9(JROF)=PX9(JROF)+PXI*PSPSI(JROF)
              PSPT1(JROF)=PSPT1(JROF)-PXI*PSPSI(JROF)
            ENDIF  
            IF (KNODEC.EQ.2) THEN
              PX99(JROF)=PX99(JROF)-PESGA*ZSPNLT9SI(JROF)
            ENDIF
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &       -PESGP*ZSPSI(JROF)
            PSPSI(JROF)=PESGP*(1.0+PXI)*PSPSI(JROF)
          ENDDO

        ELSEIF (KVLAG.EQ.2) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZSPEX=PDTS2*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
     &         +ZSPTB(JROF)-PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF)
              IF (KSTEP.LE.0) THEN
                ZSPNLT9EX=ZSPEX
                ZSPNLT9SI(JROF)=PSPSI(JROF)
                ZMOYSPEX=ZSPEX
                ZMOYSPSI=PSPSI(JROF)
              ELSE
                ZSPNLT9EX=PSPNLT9(JROF,JLEV,1)
                ZSPNLT9SI(JROF)=PSPNLT9(JROF,JLEV,2)
                ZMOYSPEX=1.5*ZSPEX-0.5*ZSPNLT9EX
                ZMOYSPSI=1.5*PSPSI(JROF)-0.5*ZSPNLT9SI(JROF)
              ENDIF
              PSPNLT9(JROF,JLEV,1)=ZSPEX
              PSPNLT9(JROF,JLEV,2)=PSPSI(JROF)
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)
     &         +PESAM*ZMOYSPEX
     &         +PESGM*ZMOYSPSI
              IF (KNODEC.EQ.2) THEN
                PCL99(JROF,JLEV)=PCL99(JROF,JLEV)
     &           +PESAA*ZMOYSPEX
     &           +PESGA*ZMOYSPSI
              ENDIF
              PSPT1(JROF)=PSPT1(JROF)
     &         +PESAP*PVDELB(JLEV)*ZMOYSPEX
     &         +PESGP*PVDELB(JLEV)*ZMOYSPSI
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &       -PESGM*ZSPSI(JROF)
     &       +PX9(JROF)*ZUSPS0(JROF)
            IF (KSTEP.LE.0) THEN
              PX9(JROF)=PX9(JROF)+PXI*PSPSI(JROF)
              PSPT1(JROF)=PSPT1(JROF)-PXI*PSPSI(JROF)
            ENDIF  
            IF (KNODEC.EQ.2) THEN
              PX99(JROF)=PX99(JROF)-PESGA*ZSPNLT9SI(JROF)
            ENDIF
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &       -PESGP*ZSPSI(JROF)
            PSPSI(JROF)=PESGP*(1.0+PXI)*PSPSI(JROF)
          ENDDO

        ELSEIF (KVLAG.EQ.3) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZSPEX=PDTS2*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
     &         +ZSPTB(JROF)-PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF)
              IF (KSTEP.LE.0) THEN
                ZSPNLT9SI(JROF)=PSPSI(JROF)
                ZMOYSPSI=PSPSI(JROF)
                IF(LSETTLS) THEN
                  ZSPNLT9EX=ZSPEX+PSPSI(JROF)
                  ZMOYSPEX=ZSPEX+PSPSI(JROF)
                ELSE
                  ZSPNLT9EX=ZSPEX
                  ZMOYSPEX=ZSPEX
                ENDIF
              ELSE
                ZSPNLT9EX=PSPNLT9(JROF,JLEV,1)
                ZSPNLT9SI(JROF)=PSPNLT9(JROF,JLEV,2)
                ZMOYSPSI=1.5*PSPSI(JROF)-0.5*ZSPNLT9SI(JROF)
                IF(LSETTLS) THEN
                  ZMOYSPEX=2.*(ZSPEX+PSPSI(JROF))-1.*ZSPNLT9EX
                ELSE
                  ZMOYSPEX=1.5*ZSPEX-0.5*ZSPNLT9EX
                ENDIF
              ENDIF
              IF(LSETTLS) THEN
                PSPNLT9(JROF,JLEV,1)=ZSPEX+PSPSI(JROF)
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)
     &           +PESAM*ZMOYSPEX
     &           -PESGM*ZSPSI(JROF)
              ELSE
                PSPNLT9(JROF,JLEV,1)=ZSPEX
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)
     &           +PESAM*ZMOYSPEX
     &           +PESGM*(ZMOYSPSI-ZSPSI(JROF))
              ENDIF
              PSPNLT9(JROF,JLEV,2)=PSPSI(JROF)
              IF (KSTEP.LE.0) THEN
                PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PXI*PSPSI(JROF)
              ENDIF  
              IF (KNODEC.EQ.2) THEN
                IF(LSETTLS) THEN
                  PCL99(JROF,JLEV)=PCL99(JROF,JLEV)
     &             +PESAA*ZMOYSPEX
     &             -PESGA*ZSPNLT9SI(JROF)
                ELSE
                  PCL99(JROF,JLEV)=PCL99(JROF,JLEV)
     &             +PESAA*ZMOYSPEX
     &             +PESGA*(ZMOYSPSI-ZSPNLT9SI(JROF))
                ENDIF
              ENDIF
              IF(LSETTLS) THEN
                PSPT1(JROF)=PSPT1(JROF)
     &           +PESAP*PVDELB(JLEV)*(ZSPEX+PSPSI(JROF))
              ELSE
                PSPT1(JROF)=PSPT1(JROF)
     &           +PESAP*PVDELB(JLEV)*ZMOYSPEX
     &           +PESGP*PVDELB(JLEV)*ZMOYSPSI
              ENDIF
            ENDDO
          ENDDO

          DO JROF=KSTART,KPROF
            PX0(JROF)=0.
            PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)
     &       +PX9(JROF)*ZUSPS0(JROF)
            IF (KSTEP.LE.0) THEN
              PSPT1(JROF)=PSPT1(JROF)-PXI*PSPSI(JROF)
            ENDIF  
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
     &       -PESGP*ZSPSI(JROF)
            PSPSI(JROF)=PESGP*(1.0+PXI)*PSPSI(JROF)
          ENDDO

        ENDIF

      ELSE

        IF (KVLAG.EQ.1) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PCL0(JROF,JLEV)=PCL0(JROF,JLEV)+PDT*
     &         (PUT0(JROF,JLEV)*(PSPT0L(JROF)+ZCMSLP*POROGL(JROF))+
     &         PVT0(JROF,JLEV)*(PSPT0M(JROF)+ZCMSLP*POROGM(JROF)))
              ZSPTB(JROF)=ZSPTB(JROF)-PDT*
     &         (PDELP0(JROF,JLEV)*PVIDT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
            ENDDO
          ENDDO

          IF (LDRUBC) THEN
            DO JROF=KSTART,KPROF
              ZSPTB(JROF)=ZSPTB(JROF)+ABS(PDT)*PEVT(JROF)*ZUSPS0(JROF)
            ENDDO
          ENDIF

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PESGM*ZSPTC
     &       +PX9(JROF)*ZUSPS9(JROF)
            PX0 (JROF)=PX0(JROF)+ZSPTB(JROF)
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
     &         (PDELP0(JROF,JLEV)*PVIDT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
              PSPT1(JROF)=PSPT1(JROF)+ZMOYS2*PVDELB(JLEV)+ZMOYS3
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESAM*ZMOYS2
              ZSPTB(JROF)=ZSPTB(JROF)+ZMOYS3
            ENDDO
          ENDDO

          IF (LDRUBC) THEN
            DO JROF=KSTART,KPROF
              ZSPTB(JROF)=ZSPTB(JROF)+ABS(PDTS2)*PEVT(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)+ABS(PDTS2)*PEVT(JROF)*ZUSPS0(JROF)
            ENDDO
          ENDIF

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PESAP*( PSPT1(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) )
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PX9(JROF)*ZUSPS9(JROF)
     &       +PESGM*ZSPTC
     &       +PESAM*(ZSPTB(JROF)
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
     &         ( PDELP0(JROF,JLEV)*PVIDT0(JROF,JLEV)*ZUSPS0(JROF)
     &         +PUT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0L(JROF)
     &         +PVT0(JROF,JLEV)*PVDELB(JLEV)*PSPT0M(JROF) )
              PSPT1(JROF)=PSPT1(JROF)+ZMOYS2*PVDELB(JLEV)+ZMOYS3
              PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PESAM*ZMOYS2
              ZSPTB(JROF)=ZSPTB(JROF)+ZMOYS3
            ENDDO
          ENDDO

          IF (LDRUBC) THEN
            DO JROF=KSTART,KPROF
              ZSPTB(JROF)=ZSPTB(JROF)+ABS(PDTS2)*PEVT(JROF)*ZUSPS0(JROF)
              PSPT1(JROF)=PSPT1(JROF)+ABS(PDTS2)*PEVT(JROF)*ZUSPS0(JROF)
            ENDDO
          ENDIF

          DO JROF=KSTART,KPROF
            PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF,KFLEV)
            ZSPTC=PSPSI(JROF)-PBDT(JROF)*PSDIV9(JROF,KFLEV)
            PSPT1(JROF)=PESAP*( PSPT1(JROF)
     &       -PDTS2*PEVEL(JROF,KFLEV)*ZUSPS0(JROF) )
            PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
            PX9 (JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)
     &       +PX9(JROF)*ZUSPS9(JROF)
            PX0 (JROF)=PX0(JROF)+PESGM*ZSPTC
     &       +PESAM*(ZSPTB(JROF)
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


