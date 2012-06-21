      SUBROUTINE GNHPDVD(KPROMA,KPROMNH,KSTART,KPROF,KFLEV
     &                  ,LDSLAG,LDTWOTL,LDPLANE,LDVSLWBC
     &                  ,PRG,PSIDPHI,PSITLAF,PSIDELP,PSIRDEL
     &                  ,PRCORI,PRATAX,PRATAH
     &                  ,POROGL,POROGM,POROGLL,POROGMM,POROGLM
     &                  ,PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9
     &                  ,PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,PRES0F
     &                  ,PRTR0,PRRED0,PSPDT0,PSVDT0,PTT9,PSVDT9
     &                  ,PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM
     &                  ,PVORT0,PUT0L,PVT0L
     &                  ,PALPH0,PUL9,PVL9
     &                  ,PTNDPD,PTNDVD,P3DIVG,PD3Y0,PD3Y9)

#ifdef DOC
!**** *GNHPDVD* 
!        Computes tendencies of d and P-hat for non-hydrostatic dynamics.

!     Purpose.
!     --------
!        Computes tendencies of d (rescaled "pseudo" vertical divergence)
!        and P-hat (rescaled pressure departure) for non-hydrostatic dynamics.
!        Also computes intermediate quantities for variable Y
!        (non linear part of the 3D divergence)
!        used in the semi-implicit (SI) scheme.

!**   Interface.
!     ----------
!        *CALL* *GNHPDVD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA   - horizontal dimension.
!          KPROMNH  - horizontal dimension of non-hydrostatic work tables
!                     (KPROMNH= KPROMA if LNHDYN=.TRUE.)
!          KSTART   - first element of work.
!          KPROF    - depth of work.
!          KFLEV    - nomber of layers.
!          LDSLAG   - .T./.F.: Semi-Lagrangian/Eulerian scheme.
!          LDTWOTL  - .T./.F.: 2TL/3TL semi-Lagrangian scheme.
!          LDPLANE  - .T./.F.: Plane/Spherical geometry.
!          LDVSLWBC - .T./.F.: Refined/Conventional calculation of surface
!                     velocity in the rescaled "pseudo" vertical divergence
!                     equation (lower boundary condition).
!          PRG      - constant g (gravitation acceleration).
!          PSIDPHI  - geopotential differences across layers for SI ref state.
!          PSITLAF  - full level pressures (on layers) for SI ref state.
!          PSIDELP  - Pressure differences across layers for SI ref state.
!          PSIRDEL  - 1/PSIDELP. 
!          PRCORI   - Coriolis parameter 2.OMEGA .
!          PRATAX   - curvature term Cx = dm/dx (used when plane).
!          PRATAH   - curvature term Cy = dm/dy (used when plane).
!          POROGL   - zonal component of the orography gradient.
!          POROGM   - meridian component of the orography gradient.
!          POROGLL  - zonal derivative of POROGL.
!          POROGMM  - meridian derivative of POROGM.
!          POROGLM  - meridian derivative of POROGL.
!          PUT0     - U-component of the wind at t on layers.
!          PVT0     - V-component of the wind at t on layers.
!          PLHU0    - U-component of the wind at t on interlayers.
!          PLHV0    - V-component of the wind at t on interlayers.
!          PUT9     - U-component of the wind at t-dt on layers.
!          PVT9     - V-component of the wind at t-dt on layers.
!          PLHU9    - U-component of the wind at t-dt on interlayers.
!          PLHV9    - V-component of the wind at t-dt on interlayers.
!          PDIVT0   - divergence at t.
!          PEVEL    - ETADOT dP/dETA at t.
!          PVVEL    - w/P a t.
!          PRDELP   - 1/(pressure depth of layers at t).
!          PLNPR0   - logarithm of ratio of pressure at t.
!          PLNPR9   - logarithm of ratio of pressure at t-dt.
!          PRES0F   - pressure on a layer at t.
!          PRTR0    - RT/(1 + P-hat) at t (R=air constant).
!          PRRED0   - R/(1 + P-hat) at t.
!          PSPDT0   - rescaled pressure departure "P-hat" at t.
!          PSVDT0   - rescaled "pseudo" vertical divergence "d" at t.
!          PTT9     - temperature at t-dt.
!          PSVDT9   - rescaled "pseudo" vertical divergence "d" at t-dt.
!          PKAP     - R/CP at t.
!          PSGRTL   - zonal component of the pressure force
!                     (grad(phi)+RT grad(p)).
!          PSGRTM   - meridian component of the pressure force.
!          PGPHL    - zonal comp. of geopotential gradient on interlayers.
!          PGPHM    - meridian comp. of geopotential gradient on interlayers.
!          PGRAWL   - zonal comp. of (g*w) gradient on interlayers.
!          PGRAWM   - meridian comp. of (g*w) gradient on interlayers.
!          PVORT0   - vorticity at time t.
!          PUT0L    - zonal derivative of U-wind at time t.
!          PVT0L    - zonal derivative of V-wind at time t.
!          PALPH0   - logarithmic pressure depth of half-layers at t.
!          PUL9     - physics at t-dt for U-wind equation.
!          PVL9     - physics at t-dt for V-wind equation.

!        OUTPUT:
!          PTNDPD   - explicit adiabatic contribution in RHS of "P-hat" eqn.
!          PTNDVD   - explicit adiabatic contribution in RHS of "d" eqn.
!          P3DIVG   - true 3D divergence, used in the
!                     explicit adiabatic contribution in RHS of "T" eqn.
!          PD3Y0    - intermediate quantity at t for computation of Y.
!          PD3Y9    - intermediate quantity at t-dt for computation of Y.


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.
!     ----------
!           None
!           Currently called by LACDYN.
!           To be later called by CPG for both EUL and SL schemes after
!            call to GPHLUV.

!     Reference.
!     ----------
!             Arpege documentation 

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after code introduced
!          by M. JANOUSEK and R. BUBNOVA in GNHDYN and LACDYN.

!     Modifications.
!     --------------
!        Original : APRIL 1996.
!        Modified : JUNE  1998 by Danijel Cemas (Lower boundary 
!                   condition for pseudo vertical divergence)
!        Modified : JULY 1998 by K. YESSAD and C. FISCHER: some cleaning.
!         - removal of PVIDT0 which is identical to PDIVT0, and useless PDT.
!         - order of the dummy arguments put in a more logical way.
!         - LVSLWBC changed into dummy argument LDVSLWBC.
!         - complete declaration of dummy arguments.
!         - correction of false comments.
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KPROMNH
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFLEV
      LOGICAL,INTENT(IN) ::  LDSLAG
      LOGICAL,INTENT(IN) ::  LDTWOTL
      LOGICAL,INTENT(IN) ::  LDPLANE
      LOGICAL,INTENT(IN) ::  LDVSLWBC
      REAL,INTENT(IN) ::  PRG
      REAL,INTENT(IN) ::  PSIDPHI(KFLEV)
      REAL,INTENT(IN) ::  PSITLAF(KFLEV)
      REAL,INTENT(IN) ::  PSIDELP(KFLEV)
      REAL,INTENT(IN) ::  PSIRDEL(KFLEV)
      REAL,INTENT(IN) ::  PRCORI (KPROMA)
      REAL,INTENT(IN) ::  PRATAX (KPROMA)
      REAL,INTENT(IN) ::  PRATAH (KPROMA)
      REAL,INTENT(IN) ::  POROGL (KPROMA)
      REAL,INTENT(IN) ::  POROGM (KPROMA)
      REAL,INTENT(IN) ::  POROGLL(KPROMNH)
      REAL,INTENT(IN) ::  POROGMM(KPROMNH)
      REAL,INTENT(IN) ::  POROGLM(KPROMNH)
      REAL,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLHU0(KPROMNH,0:KFLEV)
      REAL,INTENT(IN) ::  PLHV0(KPROMNH,0:KFLEV)
      REAL,INTENT(IN) ::  PUT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLHU9(KPROMNH,0:KFLEV)
      REAL,INTENT(IN) ::  PLHV9(KPROMNH,0:KFLEV)
      REAL,INTENT(IN) ::  PDIVT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PVVEL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLNPR0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PLNPR9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRES0F(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRTR0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PRRED0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSPDT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSVDT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PTT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSVDT9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PKAP(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSGRTL(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PSGRTM(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PGPHL(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PGPHM(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PGRAWL(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PGRAWM(KPROMA,0:KFLEV)
      REAL,INTENT(IN) ::  PVORT0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PUT0L(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVT0L(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PALPH0(KPROMA,KFLEV)      
      REAL,INTENT(IN) ::  PUL9(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PVL9(KPROMA,KFLEV)
!     OUTPUT:
      REAL,INTENT(OUT) ::  PTNDPD(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PTNDVD(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  P3DIVG(KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PD3Y0 (KPROMA,KFLEV)
      REAL,INTENT(OUT) ::  PD3Y9 (KPROMA,KFLEV)

!     ------------------------------------------------------------------

      LLTWOTL=LDSLAG.AND.LDTWOTL
      ZRG2=PRG*PRG

      DO JLEV=2, KFLEV - 1
        ZG2RRT=ZRG2/PSIDPHI(JLEV)
        ZZAL=PSITLAF(JLEV)/PSITLAF(JLEV-1)
        ZZCL=PSITLAF(JLEV)/PSITLAF(JLEV+1)
        DO JROF=KSTART,KPROF
          ZAL=PSITLAF(JLEV-1)/(PRES0F(JROF,JLEV)-PRES0F(JROF,JLEV-1))
          ZCL=PSITLAF(JLEV+1)/(PRES0F(JROF,JLEV+1)-PRES0F(JROF,JLEV))
          PTNDVD(JROF,JLEV)=-ZG2RRT*(
     &       ZAL*(PSPDT0(JROF,JLEV-1)-ZZAL*PSPDT0(JROF,JLEV))
     &      +ZCL*(PSPDT0(JROF,JLEV+1)-ZZCL*PSPDT0(JROF,JLEV)))
        ENDDO
      ENDDO

      IF (LDVSLWBC) THEN

        DO JROF=KSTART,KPROF

          IF(LDPLANE) THEN
            ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)
     &            + 0.5*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)
     &            + PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))
     &            * POROGL(JROF)
            ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)
     &            + 0.5*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)
     &            + PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))
     &            * POROGM(JROF)
          ELSE
            ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))
     &            * POROGL(JROF)
            ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))
     &            * POROGM(JROF)
          ENDIF

          ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2
     &           + POROGMM(JROF)*PVT0(JROF,KFLEV)**2
     &           + 2.*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)

          ZDELTU = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)
     &              /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))
     &           * (2.*POROGL(JROF)*PUT0L(JROF,KFLEV)
     &              +POROGL(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))
     &              +POROGM(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))
     &              +PUT0(JROF,KFLEV)*POROGLL(JROF)
     &              +PVT0(JROF,KFLEV)*POROGLM(JROF))

          ZDELTV = (PALPH0(JROF,KFLEV)*PRTR0(JROF,KFLEV)
     &              /(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))
     &           * ( POROGM(JROF)*PUT0L(JROF,KFLEV)+
     &             2.*POROGM(JROF)*(PDIVT0(JROF,KFLEV)
     &              -PUT0L(JROF,KFLEV))
     &              +POROGL(JROF)*PVT0L(JROF,KFLEV)
     &              +PUT0(JROF,KFLEV)*POROGLM(JROF)
     &              +PVT0(JROF,KFLEV)*POROGMM(JROF))

          ZDIFFU = ZDELTU
     &           * (-POROGL(JROF)*(PDIVT0(JROF,KFLEV)-PUT0L(JROF,KFLEV))
     &             +POROGM(JROF)*PVT0L(JROF,KFLEV)
     &             +PUT0(JROF,KFLEV)*POROGLL(JROF)
     &             +PVT0(JROF,KFLEV)*POROGLM(JROF))

          ZDIFFV = ZDELTV
     &           * (POROGL(JROF)*(PVT0L(JROF,KFLEV)-PVORT0(JROF,KFLEV))
     &             -POROGM(JROF)*PUT0L(JROF,KFLEV)
     &             +PUT0(JROF,KFLEV)*POROGLM(JROF)
     &             +PVT0(JROF,KFLEV)*POROGMM(JROF))

          ZWTL=-PSITLAF(2)/(PRES0F(JROF,2)-PRES0F(JROF,1))
          ZWSL=-PSITLAF(KFLEV)/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

          PTNDVD(JROF,1)=-ZRG2*ZWTL
     &                    *(PSPDT0(JROF,1)-PSPDT0(JROF,2))/PSIDPHI(1)
          PTNDVD(JROF,KFLEV)=(-ZRG2*ZWSL
     &      * ( PSPDT0(JROF,KFLEV)
     &         -PSITLAF(KFLEV-1)*PSPDT0(JROF,KFLEV-1)/PSITLAF(KFLEV) )
     &                        -ZACUGF -ZACVGF -ZJACOB +ZDIFFU +ZDIFFV
     &                       ) / PSIDPHI(KFLEV)

        ENDDO

      ELSE

        DO JROF=KSTART,KPROF

          IF(LDPLANE) THEN
            ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV)
     &            + 0.5*(PVT0(JROF,KFLEV)**2*PRATAX(JROF)
     &            + PVT0(JROF,KFLEV)*PUT0(JROF,KFLEV)*PRATAH(JROF)))
     &            * POROGL(JROF)
            ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV)
     &            + 0.5*(PUT0(JROF,KFLEV)**2*PRATAH(JROF)
     &            + PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)*PRATAX(JROF)))
     &            * POROGM(JROF)
          ELSE
            ZACUGF=(PRCORI(JROF)*PVT0(JROF,KFLEV)-PSGRTL(JROF,KFLEV))
     &            * POROGL(JROF)
            ZACVGF=(-PRCORI(JROF)*PUT0(JROF,KFLEV)-PSGRTM(JROF,KFLEV))
     &            * POROGM(JROF)
          ENDIF

          ZJACOB = POROGLL(JROF)*PUT0(JROF,KFLEV)**2
     &           + POROGMM(JROF)*PVT0(JROF,KFLEV)**2
     &           + 2.*POROGLM(JROF)*PUT0(JROF,KFLEV)*PVT0(JROF,KFLEV)

          ZWTL=-PSITLAF(2)/(PRES0F(JROF,2)-PRES0F(JROF,1))
          ZWSL=-PSITLAF(KFLEV)/(PRES0F(JROF,KFLEV)-PRES0F(JROF,KFLEV-1))

          PTNDVD(JROF,1)=-ZRG2*ZWTL
     &                    *(PSPDT0(JROF,1)-PSPDT0(JROF,2))/PSIDPHI(1)
          PTNDVD(JROF,KFLEV)=(-ZRG2*ZWSL
     &      * ( PSPDT0(JROF,KFLEV)
     &         -PSITLAF(KFLEV-1)*PSPDT0(JROF,KFLEV-1)/PSITLAF(KFLEV) )
     &                        -ZACUGF -ZACVGF -ZJACOB
     &                       ) / PSIDPHI(KFLEV)

        ENDDO

      ENDIF

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF

          ZDELF0 = PLNPR0(JROF,JLEV)*PRTR0(JROF,JLEV)

          ZLVG0 = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGPHL(JROF,JLEV)
     &      +(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGPHM(JROF,JLEV)
     &      +(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)
     &      +(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))
     &       /ZDELF0

          ZLVGW = ((PLHU0(JROF,JLEV)-PUT0(JROF,JLEV))*PGRAWL(JROF,JLEV)
     &      +(PLHV0(JROF,JLEV)-PVT0(JROF,JLEV))*PGRAWM(JROF,JLEV)
     &      +(PUT0(JROF,JLEV)-PLHU0(JROF,JLEV-1))*PGRAWL(JROF,JLEV-1)
     &      +(PVT0(JROF,JLEV)-PLHV0(JROF,JLEV-1))*PGRAWM(JROF,JLEV-1))
     &       /PSIDPHI(JLEV)

          PTNDVD(JROF,JLEV)  = PTNDVD(JROF,JLEV)+ZLVGW

          PD3Y0(JROF,JLEV)=
     &     PSVDT0(JROF,JLEV)*(PSIDPHI(JLEV)/ZDELF0 - 1.)+ZLVG0

          P3DIVG(JROF,JLEV)=PDIVT0(JROF,JLEV)+PSVDT0(JROF,JLEV)
     &                + PD3Y0(JROF,JLEV)

        ENDDO
      ENDDO

      IF (.NOT.LLTWOTL) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZDELF9 =
     &       PLNPR9(JROF,JLEV)*PTT9(JROF,JLEV)*PRRED0(JROF,JLEV)
            ZLVG9 =
     &       ((PLHU9(JROF,JLEV)-PUT9(JROF,JLEV))*PGPHL(JROF,JLEV)
     &       +(PLHV9(JROF,JLEV)-PVT9(JROF,JLEV))*PGPHM(JROF,JLEV)
     &       +(PUT9(JROF,JLEV)-PLHU9(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)
     &       +(PVT9(JROF,JLEV)-PLHV9(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))
     &         /ZDELF9
            PD3Y9(JROF,JLEV)=
     &       PSVDT9(JROF,JLEV)*(PSIDPHI(JLEV)/ZDELF9 - 1.)+ZLVG9
          ENDDO
        ENDDO

      ENDIF

      DO JLEV=2,KFLEV-1
        DO JROF=KSTART,KPROF

          Z1=.5*PSVDT0(JROF,JLEV)*PRDELP(JROF,JLEV)
          Z2=.5*PSITLAF(JLEV)*PRDELP(JROF,JLEV)
          ZPOMER = PSIRDEL(JLEV)/PRDELP(JROF,JLEV)
          ZEPN=-.5*PSPDT0(JROF,JLEV)*PRDELP(JROF,JLEV)/PSITLAF(JLEV)

          PTNDVD(JROF,JLEV) = PTNDVD(JROF,JLEV)
     &     +( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)/PSITLAF(JLEV)-3.)
     &       -PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV-1)/PSITLAF(JLEV)-3.) )*Z1
     &     +( PEVEL(JROF,JLEV)*PSVDT0(JROF,JLEV+1)*(1.-PSIDELP(JLEV+1)
     &        *PRDELP(JROF,JLEV+1)*ZPOMER)/PSITLAF(JLEV+1)
     &       -PEVEL(JROF,JLEV-1)*PSVDT0(JROF,JLEV-1)*(1.-PSIDELP(JLEV-1)
     &        *PRDELP(JROF,JLEV-1)*ZPOMER)/PSITLAF(JLEV-1) )*Z2

          PTNDPD(JROF,JLEV)=
     &      ( PEVEL(JROF,JLEV)*(PSITLAF(JLEV+1)-PSITLAF(JLEV))
     &       +PEVEL(JROF,JLEV-1)*(PSITLAF(JLEV)-PSITLAF(JLEV-1)) )*ZEPN

        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF

        Z1=.5*PSVDT0(JROF,1)*PRDELP(JROF,1)
        Z2=.5*PSITLAF(1)*PRDELP(JROF,1)
        ZPOMTP = PSIRDEL(1)/PRDELP(JROF,1)
        ZEPNTP=-.5*PSPDT0(JROF,1)*PRDELP(JROF,1)/PSITLAF(1)

        Z3=.5*PSVDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)
        Z4=.5*PSITLAF(KFLEV)*PRDELP(JROF,KFLEV)
        ZPOMBT = PSIRDEL(KFLEV)/PRDELP(JROF,KFLEV)
        ZEPNBT =-.5*PSPDT0(JROF,KFLEV)*PRDELP(JROF,KFLEV)/
     &           PSITLAF(KFLEV)

        PTNDVD(JROF,1) = PTNDVD(JROF,1)
     &    +PEVEL(JROF,1)*(PSITLAF(2)/PSITLAF(1)-3.)*Z1
     &    +PEVEL(JROF,1)*PSVDT0(JROF,2)*((1.-PSIDELP(2)
     &     *PRDELP(JROF,2)*ZPOMTP)/PSITLAF(2))*Z2

        PTNDVD(JROF,KFLEV) = PTNDVD(JROF,KFLEV)
     &    -PEVEL(JROF,KFLEV-1)*(PSITLAF(KFLEV-1)/PSITLAF(KFLEV)-3.)*Z3
     &    -PEVEL(JROF,KFLEV-1)*PSVDT0(JROF,KFLEV-1)*
     &     ((1.-PSIDELP(KFLEV-1)*
     &       PRDELP(JROF,KFLEV-1)*ZPOMBT)/PSITLAF(KFLEV-1))*Z4

        PTNDPD(JROF,1)= PEVEL(JROF,1)*(PSITLAF(2)-PSITLAF(1)) * ZEPNTP

        PTNDPD(JROF,KFLEV)=PEVEL(JROF,KFLEV-1)
     &                    *(PSITLAF(KFLEV)-PSITLAF(KFLEV-1))*ZEPNBT

      ENDDO

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZCPCV = 1./(1.-PKAP(JROF,JLEV))
          PTNDPD(JROF,JLEV) = PTNDPD(JROF,JLEV)
     &                - ZCPCV*PSPDT0(JROF,JLEV)*P3DIVG(JROF,JLEV)
     &                - PRES0F(JROF,JLEV)
     &                   *(ZCPCV*P3DIVG(JROF,JLEV)+PVVEL(JROF,JLEV))
     &                   /PSITLAF(JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GNHPDVD


