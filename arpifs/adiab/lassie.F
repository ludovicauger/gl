      SUBROUTINE LASSIE(KPROMA,KSTART,KPROF,KFLEV
     &                 ,LDTWOTL,LDSPRT,LDIMPF
     &                 ,PRD,PRKAPPA,PSIRPRN,PSITR,PSIRPRG
     &                 ,PSIDELP,PSILNPR,PSIALPH,PSIRDEL
     &                 ,PUT0,PVT0,PVIDT0,PQT0,PLT0,PIT0
     &                 ,PUT9,PVT9,PVIDT9,PQT9,PLT9,PIT9
     &                 ,PTT0L,PTT0M,PSPT0L,PSPT0M
     &                 ,PTT9L,PTT9M,PSPT9L,PSPT9M
     &                 ,PRCORI
     &                 ,PSDIV0,PSDIV9,PTOD0,PTOD9 
     &                 ,PGAGT0L,PGAGT0M,PGAGT9L,PGAGT9M
     &                 )

#ifdef DOC
!**** *LASSIE*   Semi-Lagrangian scheme.
!                Computation of linear terms used in the semi-implicit scheme. 

!     Purpose.
!     --------
!        Computation of linear terms used in the semi-implicit scheme:
!        Nabla(Gamma*T+Mu*Pi), (Tau*D) and (Nu*D).

!**   Interface.
!     ----------
!        *CALL* *LASSIE(..)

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
!          PSIRPRN  - 1/psref (resp. 1) if surface pressure 
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
!                     psref is a reference surface pressure for SI scheme.
!          PSITR    - reference temperature Tref for SI scheme.
!          PSIRPRG  - Ra*Tref/psref (resp. Ra*Tref) if surface pressure
!                     (resp. log(surf pressure))
!                     is the prognostic variable in continuity equation.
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
!          PUT9     - U-component of the wind at t-dt.
!          PVT9     - V-component of the wind at t-dt.
!          PVIDT9   - divergence at t-dt.
!          PQT9     - humidity at t-dt.
!          PLT9     - liquid water at t-dt.
!          PIT9     - ice at t-dt.
!          PTT0L    - zonal derivative of the t temperature.
!          PTT0M    - meridian derivative of the t temperature.
!          PSPT0L   - zonal derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PSPT0M   - meridian derivative of the pressure
!                     prognostic variable at t (ps or ln(ps)).
!          PTT9L    - zonal derivative of the t-dt temperature.
!          PTT9M    - meridian derivative of the t-dt temperature.
!          PSPT9L   - zonal derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PSPT9M   - meridian derivative of the pressure
!                     prognostic variable at t-dt (ps or ln(ps)).
!          PRCORI   - Coriolis parameter 2.OMEGA .

!        OUTPUT:
!          PSDIV0   - semi-implicit term at time t for continuity equation
!                     (Nu*D).
!          PSDIV9   - semi-implicit term at time t-dt for continuity equation
!                     (Nu*D).
!          PTOD0    - semi-implicit term at time t for temperature equation
!                     (Tau*D).
!          PTOD9    - semi-implicit term at time t-dt for temperature equation
!                     (Tau*D).
!          PGAGT0L  - semi-implicit term at time t for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT0M  - semi-implicit term at time t for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT9L  - semi-implicit term at time t-dt for U-wind equation
!                     (zonal component of Nabla(Gamma*T+Mu*Pi)).
!          PGAGT9M  - semi-implicit term at time t-dt for V-wind equation
!                     (meridian component of Nabla(Gamma*T+Mu*Pi)).


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           Calls GPRCP.
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after part 3.1 of LACDYN.
!        Loops have been recoded according to F90 norms.


!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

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
      REAL PUT9(KPROMA,KFLEV)
      REAL PVT9(KPROMA,KFLEV)
      REAL PVIDT9(KPROMA,KFLEV)
      REAL PQT9(KPROMA,KFLEV)
      REAL PLT9(KPROMA,KFLEV)
      REAL PIT9(KPROMA,KFLEV)
      REAL PTT0L(KPROMA,KFLEV)
      REAL PTT0M(KPROMA,KFLEV)
      REAL PSPT0L(KPROMA)
      REAL PSPT0M(KPROMA)
      REAL PTT9L(KPROMA,KFLEV)
      REAL PTT9M(KPROMA,KFLEV)
      REAL PSPT9L(KPROMA)
      REAL PSPT9M(KPROMA)
      REAL PRCORI(KPROMA)
!     OUTPUT:
      REAL PSDIV0(KPROMA,0:KFLEV)
      REAL PSDIV9(KPROMA,0:KFLEV)
      REAL PTOD0  (KPROMA,KFLEV)
      REAL PTOD9  (KPROMA,KFLEV)
      REAL PGAGT0L(KPROMA,KFLEV)
      REAL PGAGT0M(KPROMA,KFLEV)
      REAL PGAGT9L(KPROMA,KFLEV)
      REAL PGAGT9M(KPROMA,KFLEV)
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

!     * Computation of Tau*D (SI term for temperature equation) 
!       and Nabla(Gamma*T+Mu*Pi) (SI term for momentum equation).

      DO JLEV=KFLEV,1,-1
        DO JROF=KSTART,KPROF
          ZSP0L(JROF,JLEV-1)=ZSP0L(JROF,JLEV)+PRD*PTT0L(JROF,JLEV)
     &                      *PSILNPR(JLEV)
          ZSP0M(JROF,JLEV-1)=ZSP0M(JROF,JLEV)+PRD*PTT0M(JROF,JLEV)
     &                      *PSILNPR(JLEV)
          IF (.NOT.LDTWOTL) THEN
            ZSP9L(JROF,JLEV-1)=ZSP9L(JROF,JLEV)+PRD*PTT9L(JROF,JLEV)
     &       *PSILNPR(JLEV)
            ZSP9M(JROF,JLEV-1)=ZSP9M(JROF,JLEV)+PRD*PTT9M(JROF,JLEV)
     &       *PSILNPR(JLEV)
          ENDIF
        ENDDO
      ENDDO

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PTOD0(JROF,JLEV)
     &     =PRKAPPA*PSITR*(PSIALPH(JLEV)*PVIDT0(JROF,JLEV)
     &     +PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV0(JROF,JLEV-1))
          PGAGT0L(JROF,JLEV)=ZSP0L(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &                      *PTT0L(JROF,JLEV)+PSIRPRG*PSPT0L(JROF)
          PGAGT0M(JROF,JLEV)=ZSP0M(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &                      *PTT0M(JROF,JLEV)+PSIRPRG*PSPT0M(JROF)
          IF (.NOT.LDTWOTL) THEN
            PTOD9(JROF,JLEV)
     &       =PRKAPPA*PSITR*(PSIALPH(JLEV)*PVIDT9(JROF,JLEV)
     &       +PSIRDEL(JLEV)*PSILNPR(JLEV)*PSDIV9(JROF,JLEV-1))
            PGAGT9L(JROF,JLEV)=ZSP9L(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &       *PTT9L(JROF,JLEV)+PSIRPRG*PSPT9L(JROF)
            PGAGT9M(JROF,JLEV)=ZSP9M(JROF,JLEV)+PSIALPH(JLEV)*PRD
     &       *PTT9M(JROF,JLEV)+PSIRPRG*PSPT9M(JROF)
          ENDIF
        ENDDO
      ENDDO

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
      END SUBROUTINE LASSIE


