      SUBROUTINE LACDYNSHWTL(CDCONF,KPROMA,KSTART,KPROF,PDT
     & ,PUT9,PVT9,PSPT9,PDIVT9,PSPT9L,PSPT9M
     & ,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M
     & ,PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M
     & ,PGM,PRCORI,POMVRL,POMVRM,POROG,POROGL,POROGM
     & ,PSPNLT9,PUT95,PVT95,PSPNLT95
     & ,PUL9,PVL9,PSPL9,PUL0,PVL0,PSPL0,PUT1,PVT1,PSPT1
     & ,PURL0,PVRL0,PUSI,PVSI,PURL,PVRL
     & ,PUL95,PVL95,PSPL95,PUL05,PVL05,PSPL05
     & ,PURL05,PVRL05,PURL5,PVRL5)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LTWOTL   ,LSIDG
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : SIVP     ,NVLAG    ,NWLAG    ,BETADT   ,
     &            VESL     ,LADVF    ,LCORAN   ,LIMPF    ,LEVGO    ,
     &            LELTRA   ,LSETTLS
      USE YOMGEM   , ONLY : RSTRET
      USE YOMTRSL  , ONLY : NTRSLTYPE

#ifdef DOC

!**** *LACDYNSHWTL* - Semi-Lagrangian scheme. - 2-D shallow-water model.
!                     Computation of the t and t-dt useful quantities
!                     at grid-points.  (Tangent-linear version)

!     Purpose.
!     --------
!          This subroutine computes the equation quantities at t-dt and t
!          at each grid-point of the colocation grid (Gauss/Lobatto grid).

!**   Interface.
!     ----------
!        *CALL* *LACDYNSHWTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - configuration.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          PDT     - For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PSPT9   - equivalent height "Phi" at t-dt (useless if 2TLSL).
!          PDIVT9  - divergence at t-dt (useless if 2TLSL).
!          PSPT9L  - zonal derivative of equivalent height "Phi" at t-dt.
!          PSPT9M  - meridian derivative of equivalent height "Phi" at t-dt.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PSPT0   - equivalent height "Phi" at t.
!          PDIVT0  - divergence at t.
!          PSPT0L  - zonal derivative of equivalent height "Phi" at t.
!          PSPT0M  - meridian derivative of equivalent height "Phi" at t.
!     ---------------------- trajectory variables -----------------
!          PUT5    - U-component of the wind at t.
!          PVT5    - V-component of the wind at t.
!          PSPT5   - equivalent height "Phi" at t.
!          PDIVT5  - divergence at t.
!          PSPT5L  - zonal derivative of equivalent height "Phi" at t.
!          PSPT5M  - meridian derivative of equivalent height "Phi" at t.
!          PUT95   - U-component of the wind at t-dt.
!          PVT95   - V-component of the wind at t-dt.
!          PSPNLT95- nonlinear term in continuity equation at t-dt.
!     -------------------------------------------------------------
!          PGM     - mapping factor.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
!          POROG   - orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.

!        INPUT/OUTPUT:
!          PSPNLT9 - nonlinear term in continuity equation at t-dt.
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!                    (as input contains 0).
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!                    (as input contains 0).
!          PSPL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!                    (as input contains 0).
!          PUL0    - semi-lagrangian second quantity to be
!                    interpolated (linearly) at the origin point if NWLAG=3,
!                    for the U-wind equation.
!                    (as input contains zero).
!          PVL0    - semi-lagrangian second quantity to be
!                    interpolated (linearly) at the origin point if NWLAG=3,
!                    for the V-wind equation.
!                    (as input contains zero).
!          PVL0    - semi-lagrangian second quantity to be
!                    interpolated (linearly) at the origin point if NWLAG=3,
!                    for the V-wind equation.
!          PSPL0   - semi-lagrangian quantity to be interpolated at the
!                    medium point if NVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if NVLAG=3,
!                    for the continuity equation.
!                    (as input contains zero).
!          PUL95   - as PUL9 but for trajectory.
!          PVL95   - as PVL9 but for trajectory.
!          PSPL95  - as PSPL9 but for trajectory.
!          PUL05   - as PUL0 but for trajectory.
!          PVL05   - as PVL0 but for trajectory.
!          PSP095  - as PSPL0 but for trajectory.
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!                    (as input contains zero).
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!                    (as input contains zero).
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.
!                    (as input contains zero).

!        OUTPUT:
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be interpolated)
!          PUSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the U-wind equation.
!          PVSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the V-wind equation.
!          PURL    - U-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PVRL    - V-component of the wind used for the
!                    research of the medium and origin points.
!                    (to be used at the arrival point)
!          PURL05  - as PURL0 but for trajectory.
!          PVRL05  - as PVRL0 but for trajectory.
!          PURL5   - as PURL but for trajectory.
!          PVRL5   - as PVRL but for trajectory.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      None
!      Called by CPG2TL.

!     Reference.
!     ----------
!        Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        C. Temperton after LACDYNSHW.

!     Modifications.
!     --------------
!        Original : 98-12-14
!        Modified 99-01-05 by C.Temperton (NVLAG=1,2, NWLAG=2 added)
!        Modified 99-01-06 by C.Temperton (LADVF option added)
!        Modified 99-01-21 by C.Temperton (t-dt trajectory variables)
!        Modified 99-01-26 by C.Temperton (NTRSLTYPE=2)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      CHARACTER*1,INTENT(IN) ::  CDCONF
!     * dimensions.
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
!     * quantities linked with timestep
      REAL,INTENT(IN) ::  PDT
!     * t-dt quantities.
      REAL,INTENT(IN) ::  PUT9(KPROMA)
      REAL,INTENT(IN) ::  PVT9(KPROMA)
      REAL,INTENT(IN) ::  PSPT9(KPROMA)
      REAL,INTENT(IN) ::  PDIVT9(KPROMA)
      REAL,INTENT(IN) ::  PSPT9L(KPROMA)
      REAL,INTENT(IN) ::  PSPT9M(KPROMA)
!     * t quantities.
      REAL,INTENT(IN) ::  PUT0(KPROMA)
      REAL,INTENT(IN) ::  PVT0(KPROMA)
      REAL,INTENT(IN) ::  PSPT0(KPROMA)
      REAL,INTENT(IN) ::  PDIVT0(KPROMA)
      REAL,INTENT(IN) ::  PSPT0L(KPROMA)
      REAL,INTENT(IN) ::  PSPT0M(KPROMA)
!     * t quantities (trajectory).
      REAL,INTENT(IN) ::  PUT5(KPROMA)
      REAL,INTENT(IN) ::  PVT5(KPROMA)
      REAL,INTENT(IN) ::  PSPT5(KPROMA)
      REAL,INTENT(IN) ::  PDIVT5(KPROMA)
      REAL,INTENT(IN) ::  PSPT5L(KPROMA)
      REAL,INTENT(IN) ::  PSPT5M(KPROMA)
!     * t-dt quantities (trajectory).
      REAL,INTENT(IN) ::  PUT95(KPROMA)
      REAL,INTENT(IN) ::  PVT95(KPROMA)
      REAL,INTENT(IN) ::  PSPNLT95(KPROMA)
!     * geographical quantities.
      REAL,INTENT(IN) ::  PGM   (KPROMA)
      REAL,INTENT(IN) ::  PRCORI(KPROMA)
      REAL,INTENT(IN) ::  POMVRL(KPROMA)
      REAL,INTENT(IN) ::  POMVRM(KPROMA)
      REAL,INTENT(IN) ::  POROG (KPROMA)
      REAL,INTENT(IN) ::  POROGL(KPROMA)
      REAL,INTENT(IN) ::  POROGM(KPROMA)

!     INPUT/OUTPUT.
!     * Quantities for extrapolations in 2TLSL scheme.
      REAL,INTENT(INOUT) ::  PSPNLT9(KPROMA)
!     * Quantities for interpolations.
      REAL,INTENT(INOUT) ::  PUL9(KPROMA)
      REAL,INTENT(INOUT) ::  PVL9(KPROMA)
      REAL,INTENT(INOUT) ::  PSPL9(KPROMA)
      REAL,INTENT(INOUT) ::  PUL0(KPROMA)
      REAL,INTENT(INOUT) ::  PVL0(KPROMA)
      REAL,INTENT(INOUT) ::  PSPL0(KPROMA)
!     * Quantities for interpolations (trajectory).
      REAL,INTENT(INOUT) ::  PUL95(KPROMA)
      REAL,INTENT(INOUT) ::  PVL95(KPROMA)
      REAL,INTENT(INOUT) ::  PSPL95(KPROMA)
      REAL,INTENT(INOUT) ::  PUL05(KPROMA)
      REAL,INTENT(INOUT) ::  PVL05(KPROMA)
      REAL,INTENT(INOUT) ::  PSPL05(KPROMA)
!     * t+dt final point provisional quantities.
      REAL,INTENT(INOUT) ::  PUT1(KPROMA)
      REAL,INTENT(INOUT) ::  PVT1(KPROMA)
      REAL,INTENT(INOUT) ::  PSPT1(KPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PURL0(KPROMA)
      REAL,INTENT(OUT) ::  PVRL0(KPROMA)
      REAL,INTENT(OUT) ::  PUSI(KPROMA)
      REAL,INTENT(OUT) ::  PVSI(KPROMA)
      REAL,INTENT(OUT) ::  PURL(KPROMA)
      REAL,INTENT(OUT) ::  PVRL(KPROMA)

!     OUTPUT (trajectory):
      REAL,INTENT(OUT) ::  PURL05(KPROMA)
      REAL,INTENT(OUT) ::  PVRL05(KPROMA)
      REAL,INTENT(OUT) ::  PURL5(KPROMA)
      REAL,INTENT(OUT) ::  PVRL5(KPROMA)

!     LOCAL:
      REAL ZBDT(KPROMA)
      REAL ZGAGT9L(KPROMA),ZGAGT9M(KPROMA)
      REAL ZGAGT0L(KPROMA),ZGAGT0M(KPROMA)
      REAL ZGAGT5L(KPROMA),ZGAGT5M(KPROMA)
      REAL ZMOY1U(KPROMA)
      REAL ZMOY1V(KPROMA)
      REAL ZMOYUNL(KPROMA)
      REAL ZMOYVNL(KPROMA)
      REAL ZMOY1SP(KPROMA)
      REAL ZMOYSPNL(KPROMA)
      REAL ZSPNLT0(KPROMA)
      REAL ZMOY1SP5(KPROMA)
      REAL ZMOYSPNL5(KPROMA)
      REAL ZSPSI(KPROMA)
      REAL ZUSI5(KPROMA)
      REAL ZVSI5(KPROMA)
      REAL ZSPSI5(KPROMA)
      REAL ZJM(KPROMA)
      REAL ZJ0(KPROMA)


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

      ZDTS2 = 0.5*PDT
      ZBETA = 0.
      IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B') THEN
        IF (LTWOTL) THEN
          ZBETA = 1.
        ELSE
          ZBETA = BETADT
        ENDIF
      ELSEIF (CDCONF.EQ.'E') THEN
        IF (LTWOTL) THEN
          WRITE (NULOUT,*) ' CDCONF=E NOT VALID FOR 2TLSL BECAUSE: '
          WRITE (NULOUT,*) ' - FOR 2D 2TLSL THE NON-LINEAR TERM IS',
     &     ' ASSUMED TO BE ZERO IN THE MOMENTUM EQUATION.'
          WRITE (NULOUT,*) ' - THIS ASSUMPTION IS HARD CODED.'
          WRITE (NULOUT,*) ' - THE NON-LINEAR TERM IS ZERO ONLY IF',
     &     ' BETADT=1.'
          WRITE (NULOUT,*) ' - CDCONF=E IS EQUIVALENT TO SET BETADT=0.'
          CALL ABOR1(' LACDYNSHW: ABOR1 CALLED ')
        ELSE 
          ZBETA = 0.
        ENDIF
      ENDIF
      ZBT = ZDTS2*ZBETA

      IF (LSIDG) THEN
        ZBDT(KSTART:KPROF)=ZBT*SIVP(1)
      ELSE
        ZBDT(KSTART:KPROF)=ZBT*SIVP(1)*RSTRET*RSTRET
     &   /(PGM(KSTART:KPROF)*PGM(KSTART:KPROF))
      ENDIF

      ZESGM=1.-VESL
      ZESGP=1.+VESL

      IF (LEVGO) THEN
        ZCMSLP=1.
      ELSE
        ZCMSLP=0.
      ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

!     * Momentum equation.
!       Add semi-implicit Coriolis terms if required (LIMPF=.T.).

      IF (NTRSLTYPE.LE.1) THEN
        ZGAGT5L(KSTART:KPROF)=PSPT5L(KSTART:KPROF)
        ZGAGT5M(KSTART:KPROF)=PSPT5M(KSTART:KPROF)
        IF (LIMPF) THEN
          ZGAGT5L(KSTART:KPROF)=ZGAGT5L(KSTART:KPROF)
     &     -PRCORI(KSTART:KPROF)*PVT5(KSTART:KPROF)
          ZGAGT5M(KSTART:KPROF)=ZGAGT5M(KSTART:KPROF)
     &     +PRCORI(KSTART:KPROF)*PUT5(KSTART:KPROF)
        ENDIF
      ENDIF

      ZGAGT0L(KSTART:KPROF)=PSPT0L(KSTART:KPROF)
      ZGAGT0M(KSTART:KPROF)=PSPT0M(KSTART:KPROF)
      IF (.NOT.LTWOTL) THEN
        ZGAGT9L(KSTART:KPROF)=PSPT9L(KSTART:KPROF)
        ZGAGT9M(KSTART:KPROF)=PSPT9M(KSTART:KPROF)
      ENDIF
      IF (LIMPF) THEN
        ZGAGT0L(KSTART:KPROF)=ZGAGT0L(KSTART:KPROF)
     &   -PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF)
        ZGAGT0M(KSTART:KPROF)=ZGAGT0M(KSTART:KPROF)
     &   +PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF)
        IF (.NOT.LTWOTL) THEN
          ZGAGT9L(KSTART:KPROF)=ZGAGT9L(KSTART:KPROF)
     &     -PRCORI(KSTART:KPROF)*PVT9(KSTART:KPROF)
          ZGAGT9M(KSTART:KPROF)=ZGAGT9M(KSTART:KPROF)
     &     +PRCORI(KSTART:KPROF)*PUT9(KSTART:KPROF)
        ENDIF
      ENDIF


!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

      IF (LTWOTL) THEN

!       * 2TL SL scheme.
        IF (LELTRA) THEN
          PURL0(KSTART:KPROF) = PUT0(KSTART:KPROF)
     &     +0.5*PDT*(PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF)
     &     -PSPT0L(KSTART:KPROF))
          PVRL0(KSTART:KPROF) = PVT0(KSTART:KPROF)
     &     -0.5*PDT*(PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF)
     &     +PSPT0M(KSTART:KPROF))
        ELSE                               
          IF (NSTEP.LE.0) THEN
            PURL0(KSTART:KPROF)=PUT0(KSTART:KPROF)
            PVRL0(KSTART:KPROF)=PVT0(KSTART:KPROF)
          ELSE
            IF (LSETTLS) THEN
              PURL0(KSTART:KPROF)=2.0*PUT0(KSTART:KPROF)
     &         -PUT9(KSTART:KPROF)
              PVRL0(KSTART:KPROF)=2.0*PVT0(KSTART:KPROF)
     &         -PVT9(KSTART:KPROF)
            ELSE
              PURL0(KSTART:KPROF)=1.5*PUT0(KSTART:KPROF)
     &         -0.5*PUT9(KSTART:KPROF)
              PVRL0(KSTART:KPROF)=1.5*PVT0(KSTART:KPROF)
     &         -0.5*PVT9(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF
        IF (LSETTLS) THEN
          PURL(KSTART:KPROF)=PUT0(KSTART:KPROF)
          PVRL(KSTART:KPROF)=PVT0(KSTART:KPROF)
        ELSE
          PURL(KSTART:KPROF)=PURL0(KSTART:KPROF)
          PVRL(KSTART:KPROF)=PVRL0(KSTART:KPROF)
        ENDIF

        IF (NTRSLTYPE.LE.1) THEN
          IF (LELTRA) THEN
            PURL05(KSTART:KPROF) = PUT5(KSTART:KPROF)
     &       +0.5*PDT*(PRCORI(KSTART:KPROF)*PVT5(KSTART:KPROF)
     &       -PSPT5L(KSTART:KPROF))
            PVRL05(KSTART:KPROF) = PVT5(KSTART:KPROF)
     &       -0.5*PDT*(PRCORI(KSTART:KPROF)*PUT5(KSTART:KPROF)
     &       +PSPT5M(KSTART:KPROF))
          ELSE                               
            IF (NSTEP.LE.0) THEN
              PURL05(KSTART:KPROF)=PUT5(KSTART:KPROF)
              PVRL05(KSTART:KPROF)=PVT5(KSTART:KPROF)
            ELSE
              IF (LSETTLS) THEN
                PURL05(KSTART:KPROF)=2.0*PUT5(KSTART:KPROF)
     &           -PUT95(KSTART:KPROF)
                PVRL05(KSTART:KPROF)=2.0*PVT5(KSTART:KPROF)
     &           -PVT95(KSTART:KPROF)
              ELSE
                PURL05(KSTART:KPROF)=1.5*PUT5(KSTART:KPROF)
     &           -0.5*PUT95(KSTART:KPROF)
                PVRL05(KSTART:KPROF)=1.5*PVT5(KSTART:KPROF)
     &           -0.5*PVT95(KSTART:KPROF)
              ENDIF
            ENDIF
          ENDIF
          IF (LSETTLS) THEN
            PURL5(KSTART:KPROF)=PUT5(KSTART:KPROF)
            PVRL5(KSTART:KPROF)=PVT5(KSTART:KPROF)
          ELSE
            PURL5(KSTART:KPROF)=PURL05(KSTART:KPROF)
            PVRL5(KSTART:KPROF)=PVRL05(KSTART:KPROF)
          ENDIF
        ENDIF

      ELSE       !!! TL not done yet !!!

!       * 3TL SL scheme.
        PURL0(KSTART:KPROF)=PUT0(KSTART:KPROF)
        PVRL0(KSTART:KPROF)=PVT0(KSTART:KPROF)
        PURL(KSTART:KPROF)=PUT0(KSTART:KPROF)
        PVRL(KSTART:KPROF)=PVT0(KSTART:KPROF)

      ENDIF

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE MOMENTUM EQUATION RIGHT-HAND SIDE TERMS.
!              -----------------------------------------------------------

      IF (LTWOTL) THEN

!       * Two-time-level scheme:
!         The non linear terms ZMOY1U+PUSI, ZMOY1V+PVSI are assumed to be
!         zero in this case (BETADT=1, LADVF=T or LIMPF=T), so simplifications 
!         are already made. 

        PUSI(KSTART:KPROF)=ZBT*ZGAGT0L(KSTART:KPROF)
        PVSI(KSTART:KPROF)=ZBT*ZGAGT0M(KSTART:KPROF)
        IF (NWLAG.EQ.2) THEN    
          PUL9(KSTART:KPROF)=PUL9(KSTART:KPROF)+PUT0(KSTART:KPROF)
     &     -ZESGM*PUSI(KSTART:KPROF)
          PVL9(KSTART:KPROF)=PVL9(KSTART:KPROF)+PVT0(KSTART:KPROF)
     &     -ZESGM*PVSI(KSTART:KPROF)
          PUSI(KSTART:KPROF)=ZESGP*PUSI(KSTART:KPROF)
          PVSI(KSTART:KPROF)=ZESGP*PVSI(KSTART:KPROF)
        ELSEIF(NWLAG.EQ.3) THEN
          PUL9(KSTART:KPROF)=PUL9(KSTART:KPROF)+PUT0(KSTART:KPROF)
          PVL9(KSTART:KPROF)=PVL9(KSTART:KPROF)+PVT0(KSTART:KPROF)
          PUL0(KSTART:KPROF)=PUL0(KSTART:KPROF)-ZESGM*PUSI(KSTART:KPROF)
          PVL0(KSTART:KPROF)=PVL0(KSTART:KPROF)-ZESGM*PVSI(KSTART:KPROF)
          PUSI(KSTART:KPROF)=ZESGP*PUSI(KSTART:KPROF)
          PVSI(KSTART:KPROF)=ZESGP*PVSI(KSTART:KPROF)
        ENDIF

        IF (NTRSLTYPE.LE.1) THEN
          ZUSI5(KSTART:KPROF)=ZBT*ZGAGT5L(KSTART:KPROF)
          ZVSI5(KSTART:KPROF)=ZBT*ZGAGT5M(KSTART:KPROF)
          IF (NWLAG.EQ.2) THEN    
            PUL95(KSTART:KPROF)=PUL95(KSTART:KPROF)+PUT5(KSTART:KPROF)
     &       -ZESGM*ZUSI5(KSTART:KPROF)
            PVL95(KSTART:KPROF)=PVL95(KSTART:KPROF)+PVT5(KSTART:KPROF)
     &       -ZESGM*ZVSI5(KSTART:KPROF)
          ELSEIF(NWLAG.EQ.3) THEN
            PUL95(KSTART:KPROF)=PUL95(KSTART:KPROF)+PUT5(KSTART:KPROF)
            PVL95(KSTART:KPROF)=PVL95(KSTART:KPROF)+PVT5(KSTART:KPROF)
            PUL05(KSTART:KPROF)=
     &                  PUL05(KSTART:KPROF)-ZESGM*ZUSI5(KSTART:KPROF)
            PVL05(KSTART:KPROF)=
     &                  PVL05(KSTART:KPROF)-ZESGM*ZVSI5(KSTART:KPROF)
          ENDIF
        ENDIF

      ELSE        !!! TL not done yet !!!

!       * Three-time-level scheme:
!         ZMOYUNL and ZMOYVNL can be non zero. Note that when BETADT=1,
!         and (LADVF=T or LIMPF=T) these two quantities are zero.

        IF (LADVF) THEN
          ZMOY1U(KSTART:KPROF)=-ZDTS2*PSPT0L(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=-ZDTS2*PSPT0M(KSTART:KPROF)
        ELSE
          ZMOY1U(KSTART:KPROF)=-ZDTS2*(PSPT0L(KSTART:KPROF)
     &     -PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF))
          ZMOY1V(KSTART:KPROF)=-ZDTS2*(PSPT0M(KSTART:KPROF)
     &     +PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF))
        ENDIF
        PUSI(KSTART:KPROF)=ZBT*ZGAGT0L(KSTART:KPROF)
        PVSI(KSTART:KPROF)=ZBT*ZGAGT0M(KSTART:KPROF)
        ZMOYUNL(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF)
        ZMOYVNL(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF)
        IF (NWLAG.EQ.2) THEN
          PUT1(KSTART:KPROF)=PUT1(KSTART:KPROF)
     &     +ZESGP*ZMOYUNL(KSTART:KPROF)
          PVT1(KSTART:KPROF)=PVT1(KSTART:KPROF)
     &     +ZESGP*ZMOYVNL(KSTART:KPROF)
          PUL9(KSTART:KPROF)=PUL9(KSTART:KPROF)+PUT9(KSTART:KPROF)
     &     +ZESGM*ZMOYUNL(KSTART:KPROF)
     &     +ZESGM*(-ZBT*ZGAGT9L(KSTART:KPROF))
          PVL9(KSTART:KPROF)=PVL9(KSTART:KPROF)+PVT9(KSTART:KPROF)
     &     +ZESGM*ZMOYVNL(KSTART:KPROF)
     &     +ZESGM*(-ZBT*ZGAGT9M(KSTART:KPROF))
        ELSEIF(NWLAG.EQ.3) THEN
          PUT1(KSTART:KPROF)=PUT1(KSTART:KPROF)
     &     +ZESGP*ZMOYUNL(KSTART:KPROF)
          PVT1(KSTART:KPROF)=PVT1(KSTART:KPROF)
     &     +ZESGP*ZMOYVNL(KSTART:KPROF)
          PUL9(KSTART:KPROF)=PUL9(KSTART:KPROF)+PUT9(KSTART:KPROF)
          PVL9(KSTART:KPROF)=PVL9(KSTART:KPROF)+PVT9(KSTART:KPROF)
          PUL0(KSTART:KPROF)=PUL0(KSTART:KPROF)
     &     +ZESGM*ZMOYUNL(KSTART:KPROF)
     &     +ZESGM*(-ZBT*ZGAGT9L(KSTART:KPROF))
          PVL0(KSTART:KPROF)=PVL0(KSTART:KPROF)
     &     +ZESGM*ZMOYVNL(KSTART:KPROF)
     &     +ZESGM*(-ZBT*ZGAGT9M(KSTART:KPROF))
        ENDIF
        PUSI(KSTART:KPROF)=ZESGP*PUSI(KSTART:KPROF)
        PVSI(KSTART:KPROF)=ZESGP*PVSI(KSTART:KPROF)

      ENDIF

      IF (NTRSLTYPE.LE.1) THEN
        IF(LADVF.AND..NOT.LCORAN) THEN
          PUL95(KSTART:KPROF)=PUL95(KSTART:KPROF)+POMVRL(KSTART:KPROF)
          PVL95(KSTART:KPROF)=PVL95(KSTART:KPROF)+POMVRM(KSTART:KPROF)
        ENDIF
      ENDIF
      
!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE CONTINUITY EQUATION RIGHT-HAND SIDE TERMS.
!              -------------------------------------------------------------

      IF (LTWOTL) THEN

!       * Two-time-level scheme:
!         Is coded only for conventional formulation of continuity eqn (NVLAG>0)

        ZMOY1SP(KSTART:KPROF)=-ZDTS2*(PDIVT0(KSTART:KPROF)
     &   *(PSPT5(KSTART:KPROF)-POROG(KSTART:KPROF))
     &   +PDIVT5(KSTART:KPROF)*PSPT0(KSTART:KPROF))
     &   +ZDTS2*ZCMSLP*(PUT0(KSTART:KPROF)*POROGL(KSTART:KPROF)
     &   +PVT0(KSTART:KPROF)*POROGM(KSTART:KPROF))
        ZSPSI(KSTART:KPROF)=ZBDT(KSTART:KPROF)*PDIVT0(KSTART:KPROF)
        IF ((NSTEP.LE.0).OR.LELTRA) THEN
          ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &     +ZSPSI(KSTART:KPROF)
          ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &     +ZSPSI(KSTART:KPROF)
        ELSE        
          IF (LSETTLS) THEN
            ZMOYSPNL(KSTART:KPROF)=
     &       (1.+ZESGM)*(ZMOY1SP(KSTART:KPROF)+ZSPSI(KSTART:KPROF))
     &       -PSPNLT9(KSTART:KPROF)
            ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &       +ZSPSI(KSTART:KPROF)
          ELSE
            ZMOYSPNL(KSTART:KPROF)=
     &       1.5*(ZMOY1SP(KSTART:KPROF)+ZSPSI(KSTART:KPROF))
     &       -0.5*PSPNLT9(KSTART:KPROF)
          ENDIF
        ENDIF
        PSPNLT9(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+ZSPSI(KSTART:KPROF)
        IF (NVLAG.EQ.1) THEN  
          PSPL0(KSTART:KPROF)=PSPL0(KSTART:KPROF)
     &     +2.*ZMOYSPNL(KSTART:KPROF)
          PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)
     &     +PSPT0(KSTART:KPROF)-ZESGM*ZSPSI(KSTART:KPROF)
        ELSEIF(NVLAG.EQ.2) THEN
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &     +ZESGP*ZMOYSPNL(KSTART:KPROF)
          PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)+PSPT0(KSTART:KPROF)
     &     -ZESGM*ZSPSI(KSTART:KPROF)+ZESGM*ZMOYSPNL(KSTART:KPROF)
        ELSEIF(NVLAG.EQ.3) THEN   
          IF (LSETTLS) THEN 
            PSPL0(KSTART:KPROF)=PSPL0(KSTART:KPROF)
     &       +ZMOYSPNL(KSTART:KPROF)-ZESGM*ZSPSI(KSTART:KPROF)
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZSPNLT0(KSTART:KPROF)
          ELSE
            PSPL0(KSTART:KPROF)=PSPL0(KSTART:KPROF)
     &       +ZESGM*ZMOYSPNL(KSTART:KPROF)-ZESGM*ZSPSI(KSTART:KPROF)
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZMOYSPNL(KSTART:KPROF)
          ENDIF
          PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)+PSPT0(KSTART:KPROF)
        ENDIF

        IF (NTRSLTYPE.LE.1) THEN
          ZMOY1SP5(KSTART:KPROF)=-ZDTS2*PDIVT5(KSTART:KPROF)
     &     *(PSPT5(KSTART:KPROF)-POROG(KSTART:KPROF))
     &     +ZDTS2*ZCMSLP*(PUT5(KSTART:KPROF)*POROGL(KSTART:KPROF)
     &     +PVT5(KSTART:KPROF)*POROGM(KSTART:KPROF))
          ZSPSI5(KSTART:KPROF)=ZBDT(KSTART:KPROF)*PDIVT5(KSTART:KPROF)
          IF ((NSTEP.LE.0).OR.LELTRA) THEN
            ZMOYSPNL5(KSTART:KPROF)=ZMOY1SP5(KSTART:KPROF)
     &       +ZSPSI5(KSTART:KPROF)
          ELSE        
            IF (LSETTLS) THEN
              ZMOYSPNL5(KSTART:KPROF)=
     &         (1.+ZESGM)*(ZMOY1SP5(KSTART:KPROF)+ZSPSI5(KSTART:KPROF))
     &         -PSPNLT95(KSTART:KPROF)
            ELSE
              ZMOYSPNL5(KSTART:KPROF)=
     &         1.5*(ZMOY1SP5(KSTART:KPROF)+ZSPSI5(KSTART:KPROF))
     &         -0.5*PSPNLT95(KSTART:KPROF)
            ENDIF
          ENDIF
          IF (NVLAG.EQ.1) THEN  
            PSPL05(KSTART:KPROF)=PSPL05(KSTART:KPROF)
     &       +2.*ZMOYSPNL5(KSTART:KPROF)
            PSPL95(KSTART:KPROF)=PSPL95(KSTART:KPROF)
     &       +(PSPT5(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
     &       -ZESGM*ZSPSI5(KSTART:KPROF)
          ELSEIF(NVLAG.EQ.2) THEN
            PSPL95(KSTART:KPROF)=PSPL95(KSTART:KPROF)
     &       +(PSPT5(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
     &       -ZESGM*ZSPSI5(KSTART:KPROF)+ZESGM*ZMOYSPNL5(KSTART:KPROF)
          ELSEIF(NVLAG.EQ.3) THEN   
            IF (LSETTLS) THEN 
              PSPL05(KSTART:KPROF)=PSPL05(KSTART:KPROF)
     &         +ZMOYSPNL5(KSTART:KPROF)-ZESGM*ZSPSI5(KSTART:KPROF)
            ELSE
              PSPL05(KSTART:KPROF)=PSPL05(KSTART:KPROF)
     &        +ZESGM*ZMOYSPNL5(KSTART:KPROF)-ZESGM*ZSPSI5(KSTART:KPROF)
            ENDIF
            PSPL95(KSTART:KPROF)=PSPL95(KSTART:KPROF)
     &       +(PSPT5(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
          ENDIF
        ENDIF

      ELSE    !!! TL not done yet !!!

!       * Three-time-level scheme: 

        IF (NVLAG.GT.0) THEN

!         * Conventional formulation of continuity equation:

          ZMOY1SP(KSTART:KPROF)=-ZDTS2*PDIVT0(KSTART:KPROF)
     &     *(PSPT0(KSTART:KPROF)-POROG(KSTART:KPROF))
     &     +ZDTS2*ZCMSLP*(PUT0(KSTART:KPROF)*POROGL(KSTART:KPROF)
     &     +PVT0(KSTART:KPROF)*POROGM(KSTART:KPROF))
          ZSPSI(KSTART:KPROF)=ZBDT(KSTART:KPROF)*PDIVT0(KSTART:KPROF)
          ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &     +ZSPSI(KSTART:KPROF)
          IF (NVLAG.EQ.1) THEN
            PSPL0(KSTART:KPROF)=PSPL0(KSTART:KPROF)
     &       +2.*ZMOY1SP(KSTART:KPROF)
            PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)
     &       +(PSPT9(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
     &       +ZESGM*ZSPSI(KSTART:KPROF)
     &       +ZESGM*(-ZBDT(KSTART:KPROF)*PDIVT9(KSTART:KPROF))
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZSPSI(KSTART:KPROF)
     &       +(1.-ZCMSLP)*POROG(KSTART:KPROF)
          ELSE IF (NVLAG.EQ.2) THEN
            PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)
     &       +(PSPT9(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
     &       +ZESGM*ZMOYSPNL(KSTART:KPROF)
     &       +ZESGM*(-ZBDT(KSTART:KPROF)*PDIVT9(KSTART:KPROF))
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZMOYSPNL(KSTART:KPROF)
     &       +(1.-ZCMSLP)*POROG(KSTART:KPROF)
          ELSE IF (NVLAG.EQ.3) THEN
            PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)
     &       +(PSPT9(KSTART:KPROF)-(1.-ZCMSLP)*POROG(KSTART:KPROF))
            PSPL0(KSTART:KPROF)=PSPL0(KSTART:KPROF)
     &       +ZESGM*ZMOYSPNL(KSTART:KPROF)
     &       +ZESGM*(-ZBDT(KSTART:KPROF)*PDIVT9(KSTART:KPROF))
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZMOYSPNL(KSTART:KPROF)
     &       +(1.-ZCMSLP)*POROG(KSTART:KPROF)
          ENDIF
           
        ELSE     !!! TL not done !!!

!         * Lagrangian formulation of continuity equation:

          ZMOY1SP(KSTART:KPROF)=0.
          ZJM(KSTART:KPROF)=(1.-0.5*PDT*PDIVT0(KSTART:KPROF))
     &     /(1.+0.5*PDT*PDIVT0(KSTART:KPROF))
          ZJ0(KSTART:KPROF)=1./(1.+0.5*PDT*PDIVT0(KSTART:KPROF))
          ZSPSI(KSTART:KPROF)=ZBDT(KSTART:KPROF)*PDIVT0(KSTART:KPROF)
     &     *ZJ0(KSTART:KPROF)
          ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)
     &     +ZSPSI(KSTART:KPROF)
          IF (NVLAG.EQ.-2) THEN
            PSPL9(KSTART:KPROF)=PSPL9(KSTART:KPROF)
     &       +(PSPT9(KSTART:KPROF)-POROG(KSTART:KPROF))
     &       *ZJM(KSTART:KPROF)+ZESGM*ZMOYSPNL(KSTART:KPROF)
     &       +ZESGM*(-ZBDT(KSTART:KPROF)*PDIVT9(KSTART:KPROF)
     &       *ZJM(KSTART:KPROF))
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)
     &       +ZESGP*ZMOYSPNL(KSTART:KPROF)+POROG(KSTART:KPROF)
          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LACDYNSHWTL
