      SUBROUTINE CPG25(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB1,PB2,
     &                PRCORI,PGM,PRATATH,PRATATX,PGOMVRL,PGOMVRM,
     &                POROG,POROGL,POROGM,
     &                PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                PSPT0,PSPT0L,PSPT0M)


      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,
     &            NPROMA   ,NG2D9    ,NG3D9
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,
     &            LSIDG    ,LMESSP   ,LTWOTL
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : SIVP     ,TDT      ,RKROMA   ,BETADT   ,
     &            LELTRA   ,LIMPF
      USE YOMGEM   , ONLY : NLOENG   ,RSTRET
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND   ,NBFPSL1  ,NBFPSL2  ,NLATPBF  ,
     &            NLOCKSL1 ,NLOCKSL2 ,NSLB1    ,NSLB2    ,NFLDSLB1 ,
     &            NFLDSLB2 ,NSLB1EV  ,NSLB2EV
      USE YOMTRSL  , ONLY : NTRSLTYPE
      USE PTRSLB1  , ONLY : RPARSL1  ,MSLB1U95 ,MSLB1V95 ,MSLB1SP95,
     &            MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1UR05,MSLB1VR05,
     &            MSLBUF1
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,MSLB2USI ,
     &            MSLB2VSI ,MSLB2URL5,MSLB2VRL5,MSLB2VRL ,MSLBUF2

#ifdef DOC

!**** *CPG25* - Grid point calculations - 2-D model.

!     Purpose.
!     --------
!           Grid point calculations in dynamics - 2-D MODEL.
!     ****  Either repeats some trajectory calculations for
!     ****  the adjoint of the semi-Lagrangian scheme - or
!     ****  reads them back from additional trajectory storage.

!**   Interface.
!     ----------
!        *CALL* *CPG25(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KGL1,KGL2 : first and last latitude of computations     (I)
!        KNUMB     : number of elements of arrays for which          
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        PB1       : SL buffer for quantities to be interpolated (O)
!        PB2       : Buffer for t+dt quantities                  (O)
!        PRCORI    : Coriolis parameter                          (I)
!        PGM       : Mapping factor                              (I)
!        PRATATH   : First curvature term                        (I)
!        PRATATX   : Second curvature term                       (I)
!        PGOMVRL   : Zonal component of 2*Omega vectorial r      (I)
!        PGOMVRM   : Meridian component of 2*Omega vectorial r   (I)
!        POROG     : Orography                                   (I)
!        POROGL    : Zonal component of orography derivative     (I/O)
!        POROGM    : Meridian component of orography derivative  (I/O)
!        PUT0      : zonal wind time t                           (I/O)
!        PVT0      : meridian wind time t                        (I/O)
!        PUT0L     : zonal derivative of zonal wind time t       (I/O)
!        PVT0L     : zonal derivative of meridian wind time t    (I/O)
!        PDIVT0    : divergence  time t                          (I/O)
!        PVORT0    : vorticity  time t                           (I/O)
!        PSPT0     : equivalent height time t                    (I)
!        PSPT0L    : zonal derivative of PSPT0                   (I/O)
!        PSPT0M    : meridian derivative of PSPT0                (I/O)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls RDSLTRAJ to get stored trajectory information.
!        Calls LACDYNSHW if SL scheme.
!        Calls INIPEX,EXTMERB,EXTPOLB,MGETBUF if shared memory.
!        Is called by SCAN2MSM (if SM) or SCAN2MDM (if DM).

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton *ECMWF* (after CPG2)

!     Modifications.
!     --------------
!        Original : 98-12-22
!        Modified 99-01-22 by C.Temperton: stored semi-Lag. trajectory
!        Modified 99-01-26 by C.Temperton: NTRSLTYPE=2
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
      REAL,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1,NSLB1)
      REAL,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2,NSLB2)
!     * geometry, orography:
      REAL,INTENT(IN) ::  PRCORI(NPROMA)
      REAL,INTENT(IN) ::  PGM(NPROMA)
      REAL,INTENT(IN) ::  PRATATH(NPROMA)
      REAL,INTENT(IN) ::  PRATATX(NPROMA)
      REAL,INTENT(IN) ::  PGOMVRL(NPROMA)
      REAL,INTENT(IN) ::  PGOMVRM(NPROMA)
      REAL,INTENT(IN) ::  POROG(NPROMA)
      REAL,INTENT(INOUT) ::  POROGL(NPROMA)
      REAL,INTENT(INOUT) ::  POROGM(NPROMA)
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

!     LOCAL:
!     * time 9:
      REAL ZDIVT9  (NPROMA)
      REAL ZUT9    (NPROMA)
      REAL ZVT9    (NPROMA)
      REAL ZSPT9   (NPROMA)
      REAL ZSPT9L  (NPROMA)
      REAL ZSPT9M  (NPROMA)
      REAL ZSPNLT9 (NPROMA)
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
      ELSEIF(CDCONF.EQ.'B')THEN
        ZDT=0.
        ZTE=1.
      ELSE  
        CALL ABOR1(' CPG2 - UNKNOWN CONFIGURATION ')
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
      IF(NSTEP.LT.NSTOP2) THEN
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

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS: COMPUTE "IB1" AND "IB2".

      IF (LMESSP) THEN
        IB2 = 1
      ELSE
        IUSE = NSLBCT(6,IPCT)
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &   LMLTSK,LLNEWB)
      ENDIF

      IF (LSLAG) THEN
        IF (LMESSP) THEN
          IB1 = 1
        ELSE
          IUSE = NSLBCT(5,IPCT)+1     !!! Note "+1" !!!
          IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,
     &     LMLTSK,LLNEWB)
        ENDIF
      ENDIF

!       * Preliminary fill buffers with zero.

      PB1(IST:IEND,MSLBUF1:NFLDSLB1,IB1)=0.
      PB2(IST:IEND,MSLBUF2:NFLDSLB2,IB2)=0.

      IF (NTRSLTYPE.LE.1) THEN

!*         2.1   GET t-dt VARIABLES.

        LLREAD=.NOT.LLFSTEP

        IF(LLREAD) THEN
          CALL RDSLTRAJ(NSTEP,IST,IEND,0,IPCT,3,ZUT9,ZVT9,ZSPNLT9,
     &       ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
        ENDIF

!*         2.2   TIME FILTER (PART 2).

!       CALL GPTF2(IST,IEND,LLFSTEP,
!    &   PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,
!    &   PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
!    &   ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,
!    &   ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*         2.3   MAP FACTOR

        DO JROF=IST,IEND
          PUT0  (JROF)=PUT0  (JROF)* PGM(JROF)
          PVT0  (JROF)=PVT0  (JROF)* PGM(JROF)
          PUT0L (JROF)=PUT0L (JROF)*(PGM(JROF)**2)
          PVT0L (JROF)=PVT0L (JROF)*(PGM(JROF)**2)
          PDIVT0(JROF)=PDIVT0(JROF)*(PGM(JROF)**2)
          PVORT0(JROF)=PVORT0(JROF)*(PGM(JROF)**2)
          PSPT0L(JROF)=PSPT0L(JROF)* PGM(JROF)
          PSPT0M(JROF)=PSPT0M(JROF)* PGM(JROF)
          IF (.NOT.LELTRA) THEN
            ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
            ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
          ENDIF
          IF (.NOT.LTWOTL) THEN
            ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
            ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
            ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
          ENDIF
          POROGL(JROF)=POROGL(JROF)* PGM(JROF)
          POROGM(JROF)=POROGM(JROF)* PGM(JROF)
        ENDDO

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------

!*      3.2  SEMI-LAGRANGIAN SCHEME.

!     * Fill buffers.

        CALL LACDYNSHW(CDCONF,NPROMA,IST,IEND,ZDT
     &     ,ZUT9,ZVT9,ZSPT9,ZDIVT9,ZSPT9L,ZSPT9M
     &     ,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M
     &     ,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM
     &     ,ZSPNLT9
     &     ,PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1)
     &     ,PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1)
     &     ,PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1)
     &     ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2SP1,IB2)
     &     ,PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1)
     &     ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)
     &     ,PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2) )

!       * But we don't want some of these results! :

        PB2(IST:IEND,MSLBUF2:MSLB2VRL,IB2)=0.0

      ELSEIF (NTRSLTYPE.EQ.2) THEN

        CALL RDSLTRAJ(NSTEP,IST,IEND,0,IPCT,10,ZDUM,ZDUM,ZDUM,
     &       PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1),
     &       PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1),
     &       PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1),
     &       PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1),
     &       PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2) )

      ENDIF

!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

      IF(LSLAG.AND..NOT.LMESSP) THEN

        IFLDSLB1 = NFLDSLB1

        CALL EXTMERB(KGL1,KGL2,NPROMA,IFLDSLB1,NDGSAG,NDGENG,NSTABUF,
     &   NLOENG,PB1(1,MSLBUF1,IB1))

        DO JGL=KGL1,KGL2

          CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

          IF(IX.NE.-999)THEN
            IPCTY=NLATPBF(IY)
            IUSEY=NSLBCT(5,IPCTY)+1     !!! Note "+1" !!!
            IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &       NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
            PB1(:,:,IB1Y)=0.0
            CALL EXTPOLB(IX,IY,NPROMA,IFLDSLB1,NSTABUF,NLOENG(IX),
     &       PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

            CALL EXTMERB(IY,IY,NPROMA,IFLDSLB1,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,PB1(1,MSLBUF1,IB1Y))
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG25
