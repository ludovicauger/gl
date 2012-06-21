      SUBROUTINE LAVENT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN
     &                 ,KSTEP,LDTWOTL
     &                 ,PVETAH,PRDELP,PEVEL
     &                 ,PUT0,PVT0,PUT9,PVT9
     &                 ,PEDOTT9
     &                 ,PURL0,PVRL0,PWRL0
     &                 )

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
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL0   - W-component of the wind used for the
!                    research of the medium and origin points.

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

!     INPUT:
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

!     ------------------------------------------------------------------

!     * Computation of wind components necessary to find the SL trajectory.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZWRL0=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &       *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(JROF,JLEV)
            IF (KSTEP.LE.0) THEN
              PURL0(JROF,JLEV)=PUT0(JROF,JLEV)
              PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)
              PWRL0(JROF,JLEV)=ZWRL0
              PEDOTT9(JROF,JLEV)=ZWRL0
            ELSE
              PURL0(JROF,JLEV)=1.5*PUT0(JROF,JLEV)-0.5*PUT9(JROF,JLEV)
              PVRL0(JROF,JLEV)=1.5*PVT0(JROF,JLEV)-0.5*PVT9(JROF,JLEV)
              PWRL0(JROF,JLEV)=1.5*ZWRL0-0.5*PEDOTT9(JROF,JLEV)
              PEDOTT9(JROF,JLEV)=ZWRL0
            ENDIF
          ENDDO
        ENDDO

      ELSE

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PURL0(JROF,JLEV)=PUT0(JROF,JLEV)
            PVRL0(JROF,JLEV)=PVT0(JROF,JLEV)
            PWRL0(JROF,JLEV)=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
     &       *(PVETAH(JLEV)-PVETAH(JLEV-1))*PRDELP(JROF,JLEV)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LAVENT


