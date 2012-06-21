      SUBROUTINE LAVENT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN
     &                 ,KSTEP,LDTWOTL,LD2TLFF1,LDSETTLS,LDELTRA
     &                 ,PSGRTL,PSGRTM,PDTS2,PRCORI
     &                 ,PVETAH,PRDELP,PEVEL
     &                 ,PUT0,PVT0,PUT9,PVT9
     &                 ,PEDOTT9
     &                 ,PURL0,PVRL0,PWRL0,PURL9,PVRL9
     &                 ,PURL,PVRL,PWRL)

#ifdef DOC
!**** *LAVENT*   Semi-Lagrangian scheme.
!                Computation of wind components necessary 
!                to find the SL trajectory.

!     Purpose.
!     --------
!          This subroutine computes the wind components at t
!          at each grid-point of the colocation grid (Gauss
!          grid and poles at all levels). These quantities will
!          be used in routine LARMES to find the semi-Lagrangian
!          trajectory.

!**   Interface.
!     ----------
!        *CALL* *LAVENT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDSETTLS- .T./.F.: stable (spatio-temporal) / conventional (spatial)
!                    extrapolations for t+dt/2 quantities in the SL2TL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PDTS2   - 0.5*(time step) for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          PVETAH  - hybrid vertical coordinate eta on half layers.
!          PRDELP  - 1/(delta p) on full layers.
!          PEVEL   - ETADOT dP/dETA at t.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.

!        INPUT/OUTPUT:
!          PEDOTT9 - etadot at t-dt.

!        OUTPUT:
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PURL    - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PVRL    - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PWRL    - W-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old loops 3202 and
!        3212 of LACDYN.
!        DO loops have been updated according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Clive Temperton 96-03-06 : time-filtering removed from 2TL scheme
!        Clive Temperton 98-03-04 : repair 3TL semi-Lagrangian scheme
!        K. YESSAD 98-05-06: new quantities PURL9 and PVRL9 if LD2TLFF1=.T..
!        I. GOSPODINOV and K. YESSAD 98-12-18: option LELTRA.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

!     INPUT:
      REAL PSGRTL(KPROMA,KFLEV)
      REAL PSGRTM(KPROMA,KFLEV)
      REAL PRCORI(KPROMA)
      REAL PVETAH(0:KFLEV)
      REAL PRDELP(KPROMA,KFLEV)
      REAL PEVEL(KPROMA,0:KFLEV)
      REAL PUT0(KPROMA,KFLEV)
      REAL PVT0(KPROMA,KFLEV)
      REAL PUT9(KPROMA,KFLEV)
      REAL PVT9(KPROMA,KFLEV)
!     INPUT/OUTPUT:
      REAL PEDOTT9(KPROMA,KFLEV)
!     OUTPUT:
      REAL PURL0(KPROMA,KFLSA:KFLEN)
      REAL PVRL0(KPROMA,KFLSA:KFLEN)
      REAL PWRL0(KPROMA,KFLSA:KFLEN)
      REAL PURL9(KPROMA,KFLSA:KFLEN)
      REAL PVRL9(KPROMA,KFLSA:KFLEN)
      REAL PURL(KPROMA,KFLEV)
      REAL PVRL(KPROMA,KFLEV)
      REAL PWRL(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!     * Computation of wind components necessary to find the SL trajectory.

      IF (LDTWOTL) THEN

        IF (LDELTRA) THEN

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZWRL0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(JROF,JLEV)
              PURL0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*
     &          (-PRCORI(JROF)*PVT0(JROF,JLEV)+PSGRTL(JROF,JLEV))
              PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)-PDTS2*
     &          (PRCORI(JROF)*PUT0(JROF,JLEV)+PSGRTM(JROF,JLEV))
              PWRL0(JROF,JLEV)=ZWRL0
              PURL(JROF,JLEV)=PURL0(JROF,JLEV)
              PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
              PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
            ENDDO
          ENDDO

        ELSE

          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              ZWRL0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &         *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(JROF,JLEV)
              IF (KSTEP.LE.0) THEN
                PURL0(JROF,JLEV)=PUT0(JROF,JLEV)
                PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)
                PWRL0(JROF,JLEV)=ZWRL0
                PURL(JROF,JLEV)=PURL0(JROF,JLEV)
                PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
                PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
              ELSE
                IF(LDSETTLS) THEN
                  PURL0(JROF,JLEV)=2.*PUT0(JROF,JLEV)-1.*PUT9(JROF,JLEV)
                  PVRL0(JROF,JLEV)=2.*PVT0(JROF,JLEV)-1.*PVT9(JROF,JLEV)
                  PWRL0(JROF,JLEV)=2.*ZWRL0-1.*PEDOTT9(JROF,JLEV)
                  PURL(JROF,JLEV)=PUT0(JROF,JLEV)
                  PVRL(JROF,JLEV)=PVT0(JROF,JLEV)
                  PWRL(JROF,JLEV)=ZWRL0
                ELSE
                  PURL0(JROF,JLEV)=
     &             1.5*PUT0(JROF,JLEV)-0.5*PUT9(JROF,JLEV)
                  PVRL0(JROF,JLEV)=
     &             1.5*PVT0(JROF,JLEV)-0.5*PVT9(JROF,JLEV)
                  PWRL0(JROF,JLEV)=1.5*ZWRL0-0.5*PEDOTT9(JROF,JLEV)
                  PURL(JROF,JLEV)=PURL0(JROF,JLEV)
                  PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
                  PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
                ENDIF
              ENDIF
              PEDOTT9(JROF,JLEV)=ZWRL0
            ENDDO
          ENDDO

        ENDIF

        IF (LD2TLFF1) THEN
          PURL9(KSTART:KPROF,1:KFLEV)=PUT0(KSTART:KPROF,1:KFLEV)
          PVRL9(KSTART:KPROF,1:KFLEV)=PVT0(KSTART:KPROF,1:KFLEV)
        ENDIF

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PURL0(JROF,JLEV)=PUT0(JROF,JLEV)
            PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)
            PWRL0(JROF,JLEV)=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &       *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(JROF,JLEV)
            PURL(JROF,JLEV)=PURL0(JROF,JLEV)
            PVRL(JROF,JLEV)=PVRL0(JROF,JLEV)
            PWRL(JROF,JLEV)=PWRL0(JROF,JLEV)
          ENDDO
        ENDDO

        IF (LD2TLFF1) THEN
          PURL9(KSTART:KPROF,1:KFLEV)=PUT9(KSTART:KPROF,1:KFLEV)
          PVRL9(KSTART:KPROF,1:KFLEV)=PVT9(KSTART:KPROF,1:KFLEV)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAVENT


