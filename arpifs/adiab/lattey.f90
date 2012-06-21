      SUBROUTINE LATTEY(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KYLAG
     &                 ,PBT,KSTEP,LDTWOTL,LDSETTLS,PXI              
     &                 ,PESGP,PESGM
     &                 ,PD3Y0,PD3Y9,PYNLT9,PYL0,PYL9,PYT1
     &                 )

#ifdef DOC
!**** *LATTEY*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variable Y for non hydrostatic scheme (non-linear
!                 part of the 3D divergence used in an iterative
!                 algorithm to stabilize the semi-implicit scheme).

!     Purpose.
!     --------
!          This subroutine computes the quantities to be
!          interpolated at each grid-point 
!          of the colocation grid (Gauss grid and poles at all levels). 
!          The quantity here considered is the non-linear part
!          of the 3D divergence used in an iterative
!          algorithm to stabilize the semi-implicit scheme,
!          in the non-hydrostatic scheme.

!          That leads to a way of coding which seems to treat Y like a
!          prognostic variable, like in routine LATTEX, with a t-dt value 
!          (for 3TL SL scheme) or t value (for 2TL SL scheme) equal to zero, 
!          but with the following simplifications and differences:
!          - Explicit adiabatic contribution (term ZMOY1Y) is zero.
!          - There is no physics, so all SI terms are added to PYT1 in
!            this routine and ZYSI is not saved in an array.
!          - Only KYLAG=3 is currently coded. Instructions for KYLAG=1
!            and KYLAG=2 are provisionally commented.
!          - For KYLAG=3, buffer PYL9 is used instead of PYL0 to store
!            terms to be tri-linearly interpolated because PYT0 (resp. PYT9)
!            for 2TL SL scheme (resp. for 3TL SL scheme) and physics are zero.
!          - For a 3TL SL scheme, code is identical for KYLAG=1,2 or 3.
!          - For a 2TL SL scheme, code is identical for KYLAG=2 or 3.

!          The following quantities (after interpolations for quantities,
!          the name of which starts by "PYL") will be necessary in routine
!          GNHSIM to achieve the iterative part of the semi-implicit scheme
!          concerning the non-linear part of the 3D divergence.


!**   Interface.
!     ----------
!        *CALL* *LATTEY(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KYLAG   - type of SL discretisation for "Y" equation.
!                    (only KYLAG=3 is currently available).
!          PBT     - ZDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF (in LACDYN), 
!                    where ZDTS2 is:
!                    0.5*time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL
!          PXI     - coeff. for "alternative averaging" in 2TL scheme      
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PD3Y0   - semi-implicit term at time t for Y equation.
!          PD3Y9   - semi-implicit term at time t-dt for Y equation.

!        INPUT/OUTPUT:
!          PYNLT9  - nonlinear term in Y-equn at t-dt.

!        OUTPUT:
!          PYL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1 and 2TL SL scheme
!                    for the Y equation.
!          PYL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the Y equation.
!          PYT1    - t+dt term and other final point terms
!                    for the Y equation.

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after LATTEX and code
!        introduced by M. JANOUSEK and R. BUBNOVA concerning NH scheme. 

!     Modifications.
!     --------------
!        Original : APRIL 1996.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA become scalar.
!        Modified JUL 1997 by R. BUBNOVA: introducing XIDT, new treatment
!          for 2TL scheme.
!        Modified June 1998 by Martin Charron: Introduction of 
!              LSETTLS=.T. and correction of an error on the variable PYT1.
!        K. YESSAD (July 1998): cleaning
!         - removal of option NODEC=2
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - activation of KYLAG=1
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
      INTEGER,INTENT(IN) ::  KYLAG
      REAL,INTENT(IN) ::  PBT
      INTEGER,INTENT(IN) ::  KSTEP
      LOGICAL,INTENT(IN) ::  LDTWOTL
      LOGICAL,INTENT(IN) ::  LDSETTLS
      REAL,INTENT(IN) ::  PXI
      REAL,INTENT(IN) ::  PESGP
      REAL,INTENT(IN) ::  PESGM
      REAL,INTENT(IN) ::  PD3Y0(KPROMA,KFLEV)
      REAL,INTENT(IN) ::  PD3Y9(KPROMA,KFLEV)

!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) ::  PYNLT9(KPROMA,KFLEV)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PYL0(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(OUT) ::  PYL9(KPROMA,KFLSA:KFLEN)
      REAL,INTENT(OUT) ::  PYT1(KPROMA,KFLEV)

!     LOCAL:
      REAL ZYSI(KPROMA)
      REAL ZMOYYNL(KPROMA)
      REAL ZYNLT0(KPROMA)

!     ------------------------------------------------------------------

      IF (KSTEP.LE.0) THEN
        ZXIGM=(1.-PXI)
        ZXIGP=(1.+PXI)
      ELSE
        ZXIGM=(1.+PXI)
        ZXIGP=(1.+PXI)
      ENDIF

!*       1.   Strange variable "Y" equation.

      IF (LDTWOTL) THEN

        DO JLEV=1,KFLEV

          ZYSI(KSTART:KPROF)=PBT*PD3Y0(KSTART:KPROF,JLEV)

          IF (KSTEP.LE.0) THEN
            ZMOYYNL(KSTART:KPROF)=ZYSI(KSTART:KPROF)
            ZYNLT0(KSTART:KPROF)=ZYSI(KSTART:KPROF)
          ELSE
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                ZMOYYNL(KSTART:KPROF)=2.*(1.+PXI)*ZYSI(KSTART:KPROF)
     &           -PYNLT9(KSTART:KPROF,JLEV)
                ZYNLT0(KSTART:KPROF)=(1.+PXI)*ZYSI(KSTART:KPROF)
              ELSE
                ZMOYYNL(KSTART:KPROF)=1.5*(1.+PXI)*ZYSI(KSTART:KPROF)
     &           -0.5*PYNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                ZMOYYNL(KSTART:KPROF)=(1.+PESGM)*ZYSI(KSTART:KPROF)
     &           -PYNLT9(KSTART:KPROF,JLEV)
                ZYNLT0(KSTART:KPROF)=ZYSI(KSTART:KPROF)
              ELSE
                ZMOYYNL(KSTART:KPROF)=1.5*ZYSI(KSTART:KPROF)
     &           -0.5*PYNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
          ENDIF
          IF (PXI.GT.0.) THEN
            PYNLT9(KSTART:KPROF,JLEV)=(1.+PXI)*ZYSI(KSTART:KPROF)
          ELSE
            PYNLT9(KSTART:KPROF,JLEV)=ZYSI(KSTART:KPROF)
          ENDIF
          IF (KYLAG.EQ.1) THEN
            IF (PXI.GT.0.) THEN
              PYL0(KSTART:KPROF,JLEV)=2.*ZMOYYNL(KSTART:KPROF)
              PYT1(KSTART:KPROF,JLEV)=0.
              PYL9(KSTART:KPROF,JLEV)=-ZXIGM*ZYSI(KSTART:KPROF)
            ELSE
              PYL0(KSTART:KPROF,JLEV)=2.*ZMOYYNL(KSTART:KPROF)
              PYT1(KSTART:KPROF,JLEV)=0.
              PYL9(KSTART:KPROF,JLEV)=-PESGM*ZYSI(KSTART:KPROF)
            ENDIF
          ELSE IF (KYLAG.EQ.2.OR.KYLAG.EQ.3) THEN
            IF (PXI.GT.0.) THEN
              IF (LDSETTLS) THEN
                PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)
     &           -ZXIGM*ZYSI(KSTART:KPROF)
                PYT1(KSTART:KPROF,JLEV)=ZYNLT0(KSTART:KPROF)
              ELSE
                PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)
     &           -ZXIGM*ZYSI(KSTART:KPROF)
                PYT1(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)
     &           -PESGM*ZYSI(KSTART:KPROF)
                PYT1(KSTART:KPROF,JLEV)=PESGP*ZYNLT0(KSTART:KPROF)
              ELSE
                PYL9(KSTART:KPROF,JLEV)=PESGM*(ZMOYYNL(KSTART:KPROF)
     &           -ZYSI(KSTART:KPROF))
                PYT1(KSTART:KPROF,JLEV)=PESGP*ZMOYYNL(KSTART:KPROF)
              ENDIF
            ENDIF
          ENDIF

        ENDDO

      ELSE

        DO JLEV=1,KFLEV

          PYL9(KSTART:KPROF,JLEV)=PESGM*PBT      
     &     *(PD3Y0(KSTART:KPROF,JLEV)-PD3Y9(KSTART:KPROF,JLEV))
          PYT1(KSTART:KPROF,JLEV)=PESGP*PBT      
     &     *PD3Y0(KSTART:KPROF,JLEV)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LATTEY


