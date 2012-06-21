      SUBROUTINE CPG2TL(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KSLB1,KSLB2,
     &                  PB1,PB2,PRCORI,PGM,PRATATH,PRATATX,
     &                  PGOMVRL,PGOMVRM,
     &                  POROG5,POROG5L,POROG5M,POROG,POROGL,POROGM,
     &                  PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                  PSPT0,PSPT0L,PSPT0M,
     &                  PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,
     &                  PSPT5,PSPT5L,PSPT5M)

      USE YOMDIM   , ONLY : NPROMA   ,NG2D9    ,NG3D9    ,NDGL     ,
     &            NDGSUR   ,NDGSA    ,NDGEN
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,LSIDG    ,
     &            LMESSP   ,LTWOTL
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMDYN   , ONLY : SIVP     ,TDT      ,RKROMA   ,BETADT   ,
     &            LIMPF
      USE YOMGEM   , ONLY : RSTRET   ,NLOEN
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NCIST    ,
     &            NCIEND   ,NBFPSL2  ,NLATPBF  ,NLOCKSL2 ,NSLB2    ,
     &            NFLDSLB1 ,NFLDSLB2 ,NSLB2EV  ,NSTABUF  ,NLOCKSL1 ,
     &            NSLB1    ,NSLB1EV  ,NBFPSL1
      USE YOMTRSL  , ONLY : NTRSLTYPE
      USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1U0  ,
     &            MSLB1V0  ,MSLB1SP0 ,MSLB1UR0 ,MSLB1VR0 ,MSLB1U95 ,
     &            MSLB1V95 ,MSLB1SP95,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,
     &            MSLB1UR05,MSLB1VR05,MSLBUF1  ,RPARSL1
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,MSLB2USI ,
     &            MSLB2VSI ,MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,
     &            MSLBUF2

#ifdef DOC

!**** *CPG2TL* - Tan. lin. grid point calculations in dynamics (2D model).

!     Purpose.
!     --------
!           Tan. lin. grid point calculations in dynamics.

!**   Interface.
!     ----------
!        *CALL* *CPG2TL*(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KGL1,KGL2 : first and last latitude of computations     (I)
!        KNUMB     : number of elements of arrays for which
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        KSLB1     : third dimension (number of buffers) for PB1 (I)
!        KSLB2     : third dimension (number of buffers) for PB2 (I)
!        PB1       : Buffer for interpolations                   (O)
!        PB2       : Buffer for t+dt quantities                  (O)
!        PRCORI    : Coriolis parameter                          (I)
!        PGM       : Mapping factor                              (I)
!        PRATATH   : First curvature term                        (I)
!        PRATATX   : Second curvature term                       (I)
!        PGOMVRL   : Zonal component of 2*Omega*Vec*r            (I)
!        PGOMVRM   : Meridian component of 2*Omega*Vec*r         (I)
!        POROG5    : Orography (trajectory)                      (I)
!        POROG5L   : Zonal component of POROG5 derivative        (I)
!        POROG5M   : Meridian component of POROG5 derivative     (I)
!        POROG     : Orography                                   (I)
!        POROGL    : Zonal component of orography derivative     (I)
!        POROGM    : Meridian component of orography derivative  (I)
!        PUT0      : zonal wind time t                           (I/O)
!        PVT0      : meridian wind time t                        (I/O)
!        PUT0L     : zonal derivative of zonal wind time t       (I/O)
!        PVT0L     : zonal derivative of meridian wind time t    (I/O)
!        PDIVT0    : divergence  time t                          (I/O)
!        PVORT0    : vorticity  time t                           (I/O)
!        PSPT0     : equivalent height time t                    (I)
!        PSPT0L    : zonal derivative of PSPT0                   (I/O)
!        PSPT0M    : meridian derivative of PSPT0                (I/O)
!        PUT5      : zonal wind time t (trajectory)              (I/O)
!        PVT5      : meridian wind time t (trajectory)           (I/O)
!        PUT5L     : zonal deriv of zonal wind time t (traj)     (I/O)
!        PVT5L     : zonal deriv of meridian wind time t (traj)  (I/O)
!        PDIVT5    : divergence  time t (trajectory)             (I/O)
!        PVORT5    : vorticity  time t (trajectory)              (I/O)
!        PSPT5     : equivalent height time t (trajectory)       (I)
!        PSPT5L    : zonal derivative of PSPT5                   (I/O)
!        PSPT5M    : meridian derivative of PSPT5                (I/O)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls MGETBUF if shared memory.
!      Calls LACDYNSHWTL if semi-Lagrangian.
!      Is called by SCAN2MTL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified by F. Rabier : 91-07-14
!        Modified by J.N Thepaut : 92-03-16 (IO SCHEME)
!        Modified by V.Ducrocq : 92-07-08 (new curvature term)
!        Modified by L.Labbe : 93-04-13 (Orographic term for S.W.)
!        Modified MAR 1994 by K. YESSAD: semi-implicit computations
!                   with not reduced divergence + harmonisation of
!                   notations between eulerian and semi-lag computations
!                   + correction of bugs.
!        Modified 93-11-10 by R. EL Khatib (Interface to GPTF1/GPTF2)
!        Modified 95-03-01 by M.Hamrud (F90 re-write)
!        Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!           2TL SL scheme.
!        Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!        Modified 98-01-14 by E.Holm (ozone in calls to SC2RDT9/WRT9 
!                                     and GPTF1/2
!        Modified 98-08-05 by K. YESSAD and C. TEMPERTON: cleanings.
!          - change NFLEVG into "1"
!          - add missing dummy arguments in CALL SC2WRT9/SC2RDT9.
!          - Use PTRSLB1 and PTRSLB2 pointers.
!          - Correction of false comments.
!          - additional cleanings consistent to the CPG2 ones.
!        Modified 98-06-17 by C.Temperton: LIMPF option.
!        Modified 98-12-15 by C.Temperton: TL of semi-Lagrangian.
!        Modified 99-01-21 by C.Temperton: semi-Lagrangian trajectory.
!        Modified 99-01-26 by C.Temperton: NTRSLTYPE=2.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!     DUMMY:
      CHARACTER*1,INTENT(IN) ::  CDCONF
      INTEGER,INTENT(IN) ::  KGL1
      INTEGER,INTENT(IN) ::  KGL2
      INTEGER,INTENT(IN) ::  KNUMB
      INTEGER,INTENT(IN) ::  KSTGLO
      INTEGER,INTENT(IN) ::  KSLB1
      INTEGER,INTENT(IN) ::  KSLB2
      REAL,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1,KSLB1)
      REAL,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2,KSLB2)
!     * geometry, orography:
      REAL,INTENT(IN) ::  PRCORI(NPROMA)
      REAL,INTENT(IN) ::  PGM(NPROMA)
      REAL,INTENT(IN) ::  PRATATH(NPROMA)
      REAL,INTENT(IN) ::  PRATATX(NPROMA)
      REAL,INTENT(IN) ::  PGOMVRL(NPROMA)
      REAL,INTENT(IN) ::  PGOMVRM(NPROMA)
      REAL,INTENT(IN) ::  POROG5(NPROMA)
      REAL,INTENT(IN) ::  POROG5L(NPROMA)
      REAL,INTENT(IN) ::  POROG5M(NPROMA)
      REAL,INTENT(IN) ::  POROG(NPROMA)
      REAL,INTENT(IN) ::  POROGL(NPROMA)
      REAL,INTENT(IN) ::  POROGM(NPROMA)
!     * time 0.
      REAL,INTENT(INOUT) ::  PUT0  (NPROMA)
      REAL,INTENT(INOUT) ::  PVT0  (NPROMA)
      REAL,INTENT(INOUT) ::  PUT0L (NPROMA)
      REAL,INTENT(INOUT) ::  PVT0L (NPROMA)
      REAL,INTENT(INOUT) ::  PDIVT0(NPROMA)
      REAL,INTENT(INOUT) ::  PVORT0(NPROMA)
      REAL,INTENT(IN) ::  PSPT0 (NPROMA)
      REAL,INTENT(INOUT) ::  PSPT0L(NPROMA)
      REAL,INTENT(INOUT) ::  PSPT0M(NPROMA)
!     * time 5 (trajectory).
      REAL,INTENT(INOUT) ::  PUT5  (NPROMA)
      REAL,INTENT(INOUT) ::  PVT5  (NPROMA)
      REAL,INTENT(INOUT) ::  PUT5L (NPROMA)
      REAL,INTENT(INOUT) ::  PVT5L (NPROMA)
      REAL,INTENT(INOUT) ::  PDIVT5(NPROMA)
      REAL,INTENT(INOUT) ::  PVORT5(NPROMA)
      REAL,INTENT(IN) ::  PSPT5 (NPROMA)
      REAL,INTENT(INOUT) ::  PSPT5L(NPROMA)
      REAL,INTENT(INOUT) ::  PSPT5M(NPROMA)

!     LOCAL:
!     * time 9:
      REAL ZDIVT9  (NPROMA)
      REAL ZUT9    (NPROMA)
      REAL ZVT9    (NPROMA)
      REAL ZSPT9   (NPROMA)
      REAL ZSPT9L  (NPROMA)
      REAL ZSPT9M  (NPROMA)
      REAL ZSPNLT9 (NPROMA)
!     * time 9 (trajectory):
      REAL ZUT95   (NPROMA)
      REAL ZVT95   (NPROMA)
      REAL ZSPNLT95(NPROMA)
!     * boundaries:
      REAL ZOROG5 (NPROMA),ZOROG5L(NPROMA),ZOROG5M(NPROMA)
      REAL ZOROG  (NPROMA),ZOROGL (NPROMA),ZOROGM (NPROMA)
!     * other:
      REAL ZBDT(NPROMA)
      REAL ZDUM(NPROMA)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IF    (CDCONF.EQ.'A')THEN
        ZDT=TDT
        ZTE=1.
      ELSEIF(CDCONF.EQ.'E')THEN
        ZDT=1.
        ZTE=0.
      ELSE
        ZDT=0.
        ZTE=0.
        CALL ABOR1(' CPG2TL - UNKNOWN CONFIGURATION ')
      ENDIF

      LLSHW=NCONF.EQ.201.OR.NCONF.EQ.121.OR.NCONF.EQ.321.OR.
     &      NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621.OR.
     &      NCONF.EQ.821
      LLVEQ=NCONF.EQ.202.OR.NCONF.EQ.122.OR.NCONF.EQ.322.OR.
     &      NCONF.EQ.422.OR.NCONF.EQ.522.OR.NCONF.EQ.622
      LLGRW=NCONF.EQ.203.OR.NCONF.EQ.123.OR.NCONF.EQ.323.OR.
     &      NCONF.EQ.423.OR.NCONF.EQ.523.OR.NCONF.EQ.623

      IPCT=NLATPBF(KGL1)
      IF(NSTEP.GT.0) THEN
        LLFSTEP=.FALSE.
      ELSE
        LLFSTEP=.TRUE.
      ENDIF
      IF(NSTEP.LT.NSTOP2-1) THEN
        LLLSTEP=.FALSE.
      ELSE
        LLLSTEP=.TRUE.
      ENDIF

      IF (LMESSP) THEN
        IST =1
        IEND=KNUMB
        ISTC =1
        IENDC=KNUMB
      ELSE
        IST =NDIST(KGL1)
        IEND=NDIEND(KGL2)
        ISTC =NCIST(KGL1)
        IENDC=NCIEND(KGL2)
      ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS.
!              ---------------------------


!*       2.1   GET t-dt VARIABLES.

      LLREAD=.NOT.LLFSTEP
      IFLDT9=NG3D9+NG2D9

      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM)
      ENDIF

      IF (LSLAG.AND.(NTRSLTYPE.EQ.1)) THEN
        CALL RDSLTRAJ(NSTEP,IST,IEND,0,IPCT,3,ZUT95,ZVT95,ZSPNLT95,
     &      ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
      ENDIF

!*       2.2   TIME FILTER (PART 2).

      CALL GPTF2(IST,IEND,LLFSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,
     & PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,
     & ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!        2.3   BOUNDARY CONDITIONS AND MAP FACTOR

      IF(LOROCTV)THEN
        DO JROF=IST,IEND
          ZOROG  (JROF)=POROG  (JROF)
          ZOROGL (JROF)=POROGL (JROF)
          ZOROGM (JROF)=POROGM (JROF)
          ZOROG5 (JROF)=POROG5 (JROF)
          ZOROG5L(JROF)=POROG5L(JROF)
          ZOROG5M(JROF)=POROG5M(JROF)
        ENDDO
      ELSE
        DO JROF=IST,IEND
          ZOROG  (JROF)=0.
          ZOROGL (JROF)=0.
          ZOROGM (JROF)=0.
          ZOROG5 (JROF)=0.
          ZOROG5L(JROF)=0.
          ZOROG5M(JROF)=0.
        ENDDO
      ENDIF

      DO JROF=IST,IEND
        PUT0  (JROF)=PUT0  (JROF)* PGM(JROF)
        PVT0  (JROF)=PVT0  (JROF)* PGM(JROF)
        PUT0L (JROF)=PUT0L (JROF)*(PGM(JROF)**2)
        PVT0L (JROF)=PVT0L (JROF)*(PGM(JROF)**2)
        PDIVT0(JROF)=PDIVT0(JROF)*(PGM(JROF)**2)
        PVORT0(JROF)=PVORT0(JROF)*(PGM(JROF)**2)
        PSPT0L(JROF)=PSPT0L(JROF)* PGM(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)* PGM(JROF)
        ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
        IF (.NOT.LTWOTL) THEN
          ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
          ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
          ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
        ENDIF
        PUT5  (JROF)=PUT5  (JROF)* PGM(JROF)
        PVT5  (JROF)=PVT5  (JROF)* PGM(JROF)
        PUT5L (JROF)=PUT5L (JROF)*(PGM(JROF)**2)
        PVT5L (JROF)=PVT5L (JROF)*(PGM(JROF)**2)
        PDIVT5(JROF)=PDIVT5(JROF)*(PGM(JROF)**2)
        PVORT5(JROF)=PVORT5(JROF)*(PGM(JROF)**2)
        PSPT5L(JROF)=PSPT5L(JROF)* PGM(JROF)
        PSPT5M(JROF)=PSPT5M(JROF)* PGM(JROF)
        IF(LOROCTV)THEN
          ZOROGL(JROF)=ZOROGL(JROF)* PGM(JROF)
          ZOROGM(JROF)=ZOROGM(JROF)* PGM(JROF)
          ZOROG5L(JROF)=ZOROG5L(JROF)* PGM(JROF)
          ZOROG5M(JROF)=ZOROG5M(JROF)* PGM(JROF)
        ENDIF
      ENDDO

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS: COMPUTE "IB2".

      IF (LMESSP) THEN
        IB2 = 1
      ELSE
        IUSE = NSLBCT(6,IPCT)
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &   LMLTSK,LLNEWB)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------


      IF(LLSHW)THEN

        IF(.NOT.LSLAG) THEN

!*        3.1  EULERIAN SCHEME.

!*        3.1.1   EXPLICIT STEP FOR EULERIAN SCHEME.

          DO JROF=IST,IEND
            PB2(JROF,MSLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &       PVORT0(JROF)*PVT5(JROF)
     &       +PVORT5(JROF)*PVT0(JROF)
     &       - PVT0L(JROF)*PVT5(JROF)
     &       - PVT5L(JROF)*PVT0(JROF)
     &       - PUT0L(JROF)*PUT5(JROF)
     &       - PUT5L(JROF)*PUT0(JROF)
     &       +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &       *PRATATX(JROF)
     &       +PRCORI(JROF)*PVT0(JROF)
     &       -PSPT0L(JROF)               )
            PB2(JROF,MSLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &       -PDIVT0(JROF)*PVT5(JROF)
     &       -PDIVT5(JROF)*PVT0(JROF)
     &       - PVT0L(JROF)*PUT5(JROF)
     &       - PVT5L(JROF)*PUT0(JROF)
     &       + PUT0L(JROF)*PVT5(JROF)
     &       + PUT5L(JROF)*PVT0(JROF)
     &       -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &       *PRATATH(JROF)
     &       -PRCORI(JROF)*PUT0(JROF)
     &       -PSPT0M(JROF)               )
            PB2(JROF,MSLB2SP1,IB2)=ZSPT9(JROF)*ZTE-ZDT*(
     &       PUT0(JROF)*(PSPT5L(JROF)-ZOROG5L(JROF))
     &       +  PUT5(JROF)*(PSPT0L(JROF)-ZOROGL(JROF))
     &       +  PVT0(JROF)*(PSPT5M(JROF)-ZOROG5M(JROF))
     &       +  PVT5(JROF)*(PSPT0M(JROF)-ZOROGM(JROF))
     &       +PDIVT0(JROF)*(PSPT5(JROF)-ZOROG5(JROF))
     &       +PDIVT5(JROF)*(PSPT0(JROF)-ZOROG(JROF))  )
          ENDDO

!*        3.1.2   SEMI-IMPLICIT ADJUSTMENT FOR EULERIAN SCHEME.

          ZBT=BETADT*0.5*ZDT*ZTE
          DO JROF=IST,IEND
            IF (LSIDG) THEN
              ZBDT(JROF)=ZBT*SIVP(1)
            ELSE
              ZBDT(JROF)=ZBT*SIVP(1)*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))
            ENDIF
          ENDDO

          DO JROF=IST,IEND
            PB2(JROF,MSLB2SP1,IB2)=PB2(JROF,MSLB2SP1,IB2)
     &       +ZBDT(JROF)*(2.*PDIVT0(JROF)-ZDIVT9(JROF)*RKROMA)
            PB2(JROF,MSLB2U1,IB2)=PB2(JROF,MSLB2U1,IB2)
     &       +ZBT*(2.*PSPT0L(JROF)-ZSPT9L(JROF)*RKROMA)
            PB2(JROF,MSLB2V1,IB2)=PB2(JROF,MSLB2V1,IB2)
     &       +ZBT*(2.*PSPT0M(JROF)-ZSPT9M(JROF)*RKROMA)
          ENDDO

          IF (LIMPF) THEN
            DO JROF=IST,IEND
              PB2(JROF,MSLB2U1,IB2)=PB2(JROF,MSLB2U1,IB2)
     &          -ZBT*PRCORI(JROF)*(2.*PVT0(JROF)-ZVT9(JROF)*RKROMA)
              PB2(JROF,MSLB2V1,IB2)=PB2(JROF,MSLB2V1,IB2)
     &          +ZBT*PRCORI(JROF)*(2.*PUT0(JROF)-ZUT9(JROF)*RKROMA)
            ENDDO
          ENDIF

        ELSE

!*        3.2  SEMI-LAGRANGIAN SCHEME.

          IF (LMESSP) THEN
            IB1 = 1
          ELSE
            IUSE = NSLBCT(5,IPCT)
            IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,
     &       LMLTSK,LLNEWB)
          ENDIF

!         * Preliminary fill buffers with zero.

          PB1(IST:IEND,MSLBUF1:NFLDSLB1,IB1)=0.
          PB2(IST:IEND,MSLBUF2:NFLDSLB2,IB2)=0.

!         * Fill buffers.

          CALL LACDYNSHWTL(CDCONF,NPROMA,IST,IEND,ZDT
     &     ,ZUT9,ZVT9,ZSPT9,ZDIVT9,ZSPT9L,ZSPT9M
     &     ,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M
     &     ,PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M
     &     ,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM
     &     ,ZSPNLT9,ZUT95,ZVT95,ZSPNLT95
     &     ,PB1(1,MSLB1U9,IB1),PB1(1,MSLB1V9,IB1),PB1(1,MSLB1SP9,IB1)
     &     ,PB1(1,MSLB1U0,IB1),PB1(1,MSLB1V0,IB1),PB1(1,MSLB1SP0,IB1)
     &     ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2SP1,IB2)
     &     ,PB1(1,MSLB1UR0,IB1),PB1(1,MSLB1VR0,IB1)
     &     ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)
     &     ,PB2(1,MSLB2URL,IB2),PB2(1,MSLB2VRL,IB2)
     &     ,PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1)
     &     ,PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1)
     &     ,PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1)
     &     ,PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1)
     &     ,PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2)  )
  
          IF (NTRSLTYPE.EQ.2) THEN
            CALL RDSLTRAJ(NSTEP,IST,IEND,0,IPCT,10,ZDUM,ZDUM,ZDUM,
     &        PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1),
     &        PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1),
     &        PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1),
     &        PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1),
     &        PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2)  )
          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

      ELSEIF(LLVEQ)THEN
        DO JROF=IST,IEND
          PB2(JROF,MSLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &     PVORT0(JROF)*PVT5(JROF)
     &     +PVORT5(JROF)*PVT0(JROF)
     &     - PVT0L(JROF)*PVT5(JROF)
     &     - PVT5L(JROF)*PVT0(JROF)
     &     - PUT0L(JROF)*PUT5(JROF)
     &     - PUT5L(JROF)*PUT0(JROF)
     &     +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &     *PRATATX(JROF)
     &     +PRCORI(JROF)*PVT0(JROF)    )
          PB2(JROF,MSLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &     -PDIVT0(JROF)*PVT5(JROF)
     &     -PDIVT5(JROF)*PVT0(JROF)
     &     - PVT0L(JROF)*PUT5(JROF)
     &     - PVT5L(JROF)*PUT0(JROF)
     &     + PUT0L(JROF)*PVT5(JROF)
     &     + PUT5L(JROF)*PVT0(JROF)
     &     -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &     *PRATATH(JROF)
     &     -PRCORI(JROF)*PUT0(JROF)    )
          PB2(JROF,MSLB2SP1,IB2)=0.
        ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------

      ELSEIF(LLGRW)THEN
        ZMEHEI=SIVP(1)
        DO JROF=IST,IEND
          PB2(JROF,MSLB2U1,IB2) =ZUT9(JROF) -PSPT0L(JROF) *ZDT
          PB2(JROF,MSLB2V1,IB2) =ZVT9(JROF) -PSPT0M(JROF) *ZDT
          PB2(JROF,MSLB2SP1,IB2)=ZSPT9(JROF)-SIVP(1)*ZDT*PDIVT0(JROF)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       6.    MAP FACTOR
!              -----------


      DO JROF=IST,IEND
        PUT0  (JROF)=PUT0  (JROF)/ PGM(JROF)
        PVT0  (JROF)=PVT0  (JROF)/ PGM(JROF)
        PUT0L (JROF)=PUT0L (JROF)/(PGM(JROF)**2)
        PVT0L (JROF)=PVT0L (JROF)/(PGM(JROF)**2)
        PDIVT0(JROF)=PDIVT0(JROF)/(PGM(JROF)**2)
        PVORT0(JROF)=PVORT0(JROF)/(PGM(JROF)**2)
        PSPT0L(JROF)=PSPT0L(JROF)/ PGM(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)/ PGM(JROF)
        ZUT9  (JROF)=ZUT9  (JROF)/ PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)/ PGM(JROF)
        IF (.NOT.LTWOTL) THEN
          ZDIVT9(JROF)=ZDIVT9(JROF)/(PGM(JROF)**2)
          ZSPT9L(JROF)=ZSPT9L(JROF)/ PGM(JROF)
          ZSPT9M(JROF)=ZSPT9M(JROF)/ PGM(JROF)
        ENDIF
        ZOROGL(JROF)=ZOROGL(JROF)/ PGM(JROF)
        ZOROGM(JROF)=ZOROGM(JROF)/ PGM(JROF)
      ENDDO


!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

!*       7.1   TIME FILTER (PART 1)

      CALL GPTF1(IST,IEND,LLLSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,
     & PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,
     & ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*       7.2   WRITE THE FUTURE t-dt VARIABLES.

      LLWRITE=.NOT.LLLSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM )
      ENDIF


!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

      IF(LSLAG.AND..NOT.LMESSP) THEN

        IFLDSLB1 = NFLDSLB1

        CALL EXTMERB(KGL1,KGL2,NPROMA,IFLDSLB1,NDGSA,NDGEN,NSTABUF,
     &             NLOEN,PB1(1,MSLBUF1,IB1))

        DO JGL=KGL1,KGL2

          CALL INIPEX(JGL,NDGL,NDGSUR,IX,IY)

          IF(IX.NE.-999)THEN
            IPCTY=NLATPBF(IY)
            IUSEY=NSLBCT(5,IPCTY)
            IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &               NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
            CALL EXTPOLB(IX,IY,NPROMA,IFLDSLB1,NSTABUF,NLOEN(IX),
     &          PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

            CALL EXTMERB(IY,IY,NPROMA,IFLDSLB1,NDGSA,NDGEN,
     &          NSTABUF,NLOEN,PB1(1,MSLBUF1,IB1Y))
          ENDIF

        ENDDO


      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2TL
