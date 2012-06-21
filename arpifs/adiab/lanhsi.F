      SUBROUTINE LANHSI(KPROMA,KSTART,KPROF,KFLEV
     &                 ,LDTWOTL,LDSPRT,LDIMPF
     &                 ,PRD,PSIRPRN,PSITR,PSIRPRG
     &                 ,PRG,PRCPD,PRCVD
     &                 ,PSIDELP,PSILNPR,PSIALPH,PSIRDEL
     &                 ,PUT0,PVT0,PVIDT0,PQT0,PLT0,PIT0,PSVDT0,PSPDT0
     &                 ,PUT9,PVT9,PVIDT9,PQT9,PLT9,PIT9,PSVDT9,PSPDT9
     &                 ,PTT0L,PTT0M,PSPT0L,PSPT0M,PSPD0L,PSPD0M
     &                 ,PTT9L,PTT9M,PSPT9L,PSPT9M,PSPD9L,PSPD9M
     &                 ,PRCORI,PREDIV
     &                 ,PSDIV0,PSDIV9,PTOD0,PTOD9 
     &                 ,PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M
     &                 ,PSPDS0,PSPDS9,PLPD0,PLPD9
     &                 )

#ifdef DOC
!**** *LANHSI*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 
!                Non hydrostatic scheme.

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme
!        for U,V (momentum) equation, T (temperature) equation,
!        ps or ln(ps) (continuity) equation, P-hat (rescaled pressure
!        departure) equation and d (rescaled "pseudo" vertical divergence)
!        equation.

!**   Interface.
!     ----------
!        *CALL* *LANHSI(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - number of model layers.
!          LDTWOTL  - .T./.F.: two-time/three-time level semi-lag. scheme.
!          LDSPRT   - .T./.F.: RT / T in spectral space.
!          LDIMPF   - .T./.F.: Coriolis term/no Coriolis term in the SI scheme.
!          PRD      - dry air constant.
!          PSIRPRN  - 1/psref (resp. 1) if surface pressure 
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
!                     psref is a reference surface pressure for SI scheme.
!          PSITR    - reference temperature Tref for SI scheme.
!          PSIRPRG  - Ra*Tref/psref (resp. Ra*Tref) if surface pressure
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
!          PRG      - constant g (gravity acceleration).
!          PRCPD    - constant Cp for dry air.
!          PRCVD    - constant Cv for dry air.
!          PSIDELP  - reference pressure depths on layers for SI scheme.
!          PSILNPR  - reference log(pressure) depths on layers for SI scheme.
!          PSIALPH  - reference value of coefficient alpha (used for vertical
!                     integration of continuity equation) for SI scheme.
!          PSIRDEL  - 1/PSIDELP.
!          PUT0     - U-component of the wind at t.
!          PVT0     - V-component of the wind at t.
!          PVIDT0   - divergence at t.
!          PQT0     - humidity at t.
!          PLT0     - cloud liquid water at t.
!          PIT0     - cloud ice at t.
!          PSVDT0   - rescaled vertical divergence at time t.
!          PSPDT0   - rescaled pressure departure at time t.
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PVIDT9   - divergence at t-dt.
!          PQT9     - humidity at t-dt.
!          PLT9     - liquid water at t-dt.
!          PIT9     - ice at t-dt.
!          PSVDT9   - rescaled vertical divergence at time t-dt.
!          PSPDT9   - rescaled pressure departure at time t-dt.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPD0L   - zonal derivative of the rescaled pressure
!                     departure at time t.
!          PSPD0M   - meridian derivative of the rescaled pressure
!                     departure at time t.
!          PTT9L    - zonal derivative of the t-dt temperature.
!          PTT9M    - meridian derivative of the t-dt temperature.
!          PSPT9L   - zonal derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M   - meridian derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPD9L   - zonal derivative of the rescaled pressure
!                     departure at time t-dt.
!          PSPD9M   - meridian derivative of the rescaled pressure
!                     departure at time t-dt.
!          PRCORI   - Coriolis parameter 2.OMEGA .
!          PREDIV   - (c**2)/(M**2).

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation.
!          PSDIV9   - semi-implicit term at time t-dt for continuity equation.
!          PTOD0    - semi-implicit term at time t for temperature equation.
!          PTOD9    - semi-implicit term at time t-dt for temperature equation.
!          PGAGT0L  - semi-implicit term at time t for U-wind equation.
!          PGAGT0M  - semi-implicit term at time t for V-wind equation.
!          PGAGT9L  - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M  - semi-implicit term at time t-dt for V-wind equation.
!          PSPDS0   - semi-implicit term at time t for P-hat equation.
!          PSPDS9   - semi-implicit term at time t-dt for P-hat equation.
!          PLPD0    - semi-implicit term at time t for d equation.
!          PLPD9    - semi-implicit term at time t-dt for d equation.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           Calls GPRCP,SEVE.
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routine LASSIE and 
!        code introduced by M. JANOUSEK and R. BUBNOVA.


!     Modifications.
!     --------------
!        Original : APRIL 1996.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PSIDELP(KFLEV)
      REAL PSILNPR(KFLEV)
      REAL PSIALPH(KFLEV)
      REAL PSIRDEL(KFLEV)
      REAL PUT0(KPROMA,KFLEV)
      REAL PVT0(KPROMA,KFLEV)
      REAL PVIDT0(KPROMA,KFLEV)
      REAL PQT0(KPROMA,KFLEV)
      REAL PLT0(KPROMA,KFLEV)
      REAL PIT0(KPROMA,KFLEV)
      REAL PSVDT0(KPROMA,KFLEV)
      REAL PSPDT0(KPROMA,KFLEV)
      REAL PUT9(KPROMA,KFLEV)
      REAL PVT9(KPROMA,KFLEV)
      REAL PVIDT9(KPROMA,KFLEV)
      REAL PQT9(KPROMA,KFLEV)
      REAL PLT9(KPROMA,KFLEV)
      REAL PIT9(KPROMA,KFLEV)
      REAL PSVDT9(KPROMA,KFLEV)
      REAL PSPDT9(KPROMA,KFLEV)
      REAL PTT0L(KPROMA,KFLEV)
      REAL PTT0M(KPROMA,KFLEV)
      REAL PSPT0L(KPROMA)
      REAL PSPT0M(KPROMA)
      REAL PSPD0L(KPROMA,KFLEV)
      REAL PSPD0M(KPROMA,KFLEV)
      REAL PTT9L(KPROMA,KFLEV)
      REAL PTT9M(KPROMA,KFLEV)
      REAL PSPT9L(KPROMA)
      REAL PSPT9M(KPROMA)
      REAL PSPD9L(KPROMA,KFLEV)
      REAL PSPD9M(KPROMA,KFLEV)
      REAL PRCORI(KPROMA)
      REAL PREDIV(KPROMA)
!     OUTPUT:
      REAL PSDIV0(KPROMA,0:KFLEV)
      REAL PSDIV9(KPROMA,0:KFLEV)
      REAL PTOD0  (KPROMA,KFLEV)
      REAL PTOD9  (KPROMA,KFLEV)
      REAL PGAGT0L(KPROMA,KFLEV)
      REAL PGAGT0M(KPROMA,KFLEV)
      REAL PGAGT9L(KPROMA,KFLEV)
      REAL PGAGT9M(KPROMA,KFLEV)
      REAL PSPDS0 (KPROMA,KFLEV)
      REAL PSPDS9 (KPROMA,KFLEV)
      REAL PLPD0  (KPROMA,KFLEV)
      REAL PLPD9  (KPROMA,KFLEV)
!     LOCAL:
      REAL ZCP9 (KPROMA,KFLEV)
      REAL ZR9  (KPROMA,KFLEV)
      REAL ZKAP9(KPROMA,KFLEV)
      REAL ZSP0L(KPROMA,0:KFLEV)
      REAL ZSP0M(KPROMA,0:KFLEV)
      REAL ZSP9L(KPROMA,0:KFLEV)
      REAL ZSP9M(KPROMA,0:KFLEV)

!     * Set-up to zero.

      DO JROF=KSTART,KPROF
        PSDIV0(JROF,0    ) = 0.
        ZSP0L (JROF,KFLEV) = 0.
        ZSP0M (JROF,KFLEV) = 0.
        IF (.NOT.LDTWOTL) THEN
          PSDIV9(JROF,0    )=0.
          ZSP9L (JROF,KFLEV)=0.
          ZSP9M (JROF,KFLEV)=0.
        ENDIF
      ENDDO

!     * Computation of Sum (jlev=1 to l) (Delta pbar(jlev) Div(jlev)).

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PSDIV0(JROF,JLEV) = PSDIV0(JROF,JLEV-1)
     &                       +PVIDT0(JROF,JLEV)*PSIDELP(JLEV)
          IF (.NOT.LDTWOTL) THEN
            PSDIV9(JROF,JLEV)= PSDIV9(JROF,JLEV-1)
     &       +PVIDT9(JROF,JLEV)*PSIDELP(JLEV)
          ENDIF
        ENDDO
      ENDDO

!     * Computation of SI terms for temperature, momentum and
!       rescaled pressure departure equations.

      DO JLEV=KFLEV,1,-1
        DO JROF=KSTART,KPROF
          ZSP0L(JROF,JLEV-1)=ZSP0L(JROF,JLEV)
     &     +PRD*PSILNPR(JLEV)*(PTT0L(JROF,JLEV)-PSITR*PSPD0L(JROF,JLEV))
          ZSP0M(JROF,JLEV-1)=ZSP0M(JROF,JLEV)
     &     +PRD*PSILNPR(JLEV)*(PTT0M(JROF,JLEV)-PSITR*PSPD0M(JROF,JLEV))
          IF (.NOT.LDTWOTL) THEN
            ZSP9L(JROF,JLEV-1)=ZSP9L(JROF,JLEV)+PRD*PSILNPR(JLEV)
     &       *(PTT9L(JROF,JLEV)-PSITR*PSPD9L(JROF,JLEV))
            ZSP9M(JROF,JLEV-1)=ZSP9M(JROF,JLEV)+PRD*PSILNPR(JLEV)
     &       *(PTT9M(JROF,JLEV)-PSITR*PSPD9M(JROF,JLEV))
          ENDIF
        ENDDO
      ENDDO

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZD3SI0=PVIDT0(JROF,JLEV)+PSVDT0(JROF,JLEV)/PREDIV(JROF)
          PTOD0(JROF,JLEV)=(PRD*PSITR/PRCVD)*ZD3SI0
          PSPDS0(JROF,JLEV)=(PRCPD/PRCVD)*ZD3SI0
     &     -PSIALPH(JLEV)*PVIDT0(JROF,JLEV)
     &     -PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV0(JROF,JLEV-1)
          PGAGT0L(JROF,JLEV)=ZSP0L(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &                 *PTT0L(JROF,JLEV)+PSIRPRG*PSPT0L(JROF)
     &                 +PRD*PSITR*(1.-PSIALPH(JLEV))*PSPD0L(JROF,JLEV)
          PGAGT0M(JROF,JLEV)=ZSP0M(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &                 *PTT0M(JROF,JLEV)+PSIRPRG*PSPT0M(JROF)
     &                 +PRD*PSITR*(1.-PSIALPH(JLEV))*PSPD0M(JROF,JLEV)
          IF (.NOT.LDTWOTL) THEN
            ZD3SI9=PVIDT9(JROF,JLEV)+PSVDT9(JROF,JLEV)/PREDIV(JROF)
            PTOD9(JROF,JLEV)=(PRD*PSITR/PRCVD)*ZD3SI9
            PSPDS9(JROF,JLEV)=(PRCPD/PRCVD)*ZD3SI9
     &       -PSIALPH(JLEV)*PVIDT9(JROF,JLEV)
     &       -PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV9(JROF,JLEV-1)
            PGAGT9L(JROF,JLEV)=ZSP9L(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &       *PTT9L(JROF,JLEV)+PSIRPRG*PSPT9L(JROF)
     &       +PRD*PSITR*(1.-PSIALPH(JLEV))*PSPD9L(JROF,JLEV)
            PGAGT9M(JROF,JLEV)=ZSP9M(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &       *PTT9M(JROF,JLEV)+PSIRPRG*PSPT9M(JROF)
     &       +PRD*PSITR*(1.-PSIALPH(JLEV))*PSPD9M(JROF,JLEV)
          ENDIF
        ENDDO
      ENDDO

!     * Computation of SI terms for rescaled "pseudo" vertical divergence 
!       equation.

      IPROFS=KPROF-KSTART+1
      CALL SEVE(KPROMA,1,PSPDT0(KSTART,1),PLPD0(KSTART,1),IPROFS)
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PLPD0(JROF,JLEV)=(PRG*PRG/(PRD*PSITR))*PLPD0(JROF,JLEV)
        ENDDO
      ENDDO
      IF (.NOT.LDTWOTL) THEN
        CALL SEVE(KPROMA,1,PSPDT9(KSTART,1),PLPD9(KSTART,1),IPROFS)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PLPD9(JROF,JLEV)=(PRG*PRG/(PRD*PSITR))*PLPD9(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

!     * Modify (Tau*D) if (LDSPRT=.T.) in temperature equation to compensate
!       for later multiplication by R/Rd:

      IF (LDSPRT) THEN
        IF (LDTWOTL) THEN
          CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT0,PIT0,PLT0,
     &     ZCP9,ZR9,ZKAP9)
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT9,PIT9,PLT9,
     &     ZCP9,ZR9,ZKAP9)
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PTOD0(JROF,JLEV)=PRD*PTOD0(JROF,JLEV)/ZR9(JROF,JLEV)
              PTOD9(JROF,JLEV)=PRD*PTOD9(JROF,JLEV)/ZR9(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     * Add semi-implicit Coriolis terms to Nabla(Gamma*T+Mu*Pi)
!       if required (LDIMPF=.T.).

      IF (LDIMPF) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PGAGT0L(JROF,JLEV)=
     &       PGAGT0L(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)
            PGAGT0M(JROF,JLEV)=
     &       PGAGT0M(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)
            IF (.NOT.LDTWOTL) THEN
              PGAGT9L(JROF,JLEV)=
     &         PGAGT9L(JROF,JLEV)-PRCORI(JROF)*PVT9(JROF,JLEV)
              PGAGT9M(JROF,JLEV)=
     &         PGAGT9M(JROF,JLEV)+PRCORI(JROF)*PUT9(JROF,JLEV)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     * Computation of Nu*D (SI term for continuity equation).

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PSDIV0(JROF,JLEV) = PSDIV0(JROF,JLEV)*PSIRPRN
          IF (.NOT.LDTWOTL) THEN
            PSDIV9(JROF,JLEV)= PSDIV9(JROF,JLEV)*PSIRPRN
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LANHSI


