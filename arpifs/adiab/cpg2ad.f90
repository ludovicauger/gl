      SUBROUTINE CPG2AD(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB1,PB2,
     &                  PRCORI,PGM,PRATATH,PRATATX,
     &                  POROG5,POROG5L,POROG5M,
     &                  POROG,POROGL,POROGM,
     &                  PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                  PSPT0,PSPT0L,PSPT0M,
     &                  PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,
     &                  PSPT5,PSPT5L,PSPT5M)

      USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,
     &            NPROMA   ,NG2D9    ,NG3D9    ,NDGL     ,NDGSUR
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
      USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1U0  ,
     &            MSLB1V0  ,MSLB1SP0 ,MSLB1UR0 ,MSLB1VR0 ,MSLB1U95 ,
     &            MSLB1V95 ,MSLB1SP95,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,
     &            MSLB1UR05,MSLB1VR05,MSLBUF1  ,RPARSL1
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,MSLB2USI ,
     &            MSLB2VSI ,MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,
     &            MSLBUF2

#ifdef DOC

!**** *CPG2AD* - Grid point calculations, 2-D model - adjoint.

!     Purpose.
!     --------
!     adjoint grid point calculations in dynamics.

!**   Interface.
!     ----------
!        *CALL* *CPG2AD(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KGL1,KGL2 : first and last latitude of computations     (I)
!        KNUMB     : number of elements of arrays for which
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        PB1       : Buffer for interpolations                   (I)
!        PB2       : Buffer for t+dt quantities                  (I)
!        PRCORI    : Coriolis parameter                          (I)
!        PGM       : Mapping factor                              (I)
!        PRATATH   : First curvature term                        (I)
!        PRATATX   : Second curvature term                       (I)
!        POROG5    : Orography (trajectory)                      (I)
!        POROG5L   : Zonal component of POROG5 derivative        (I)
!        POROG5M   : Meridian component of POROG5 derivative     (I)
!        POROG     : Orography                                   (I/O)
!        POROGL    : Zonal component of orography derivative     (I/O)
!        POROGM    : Meridian component of orography derivative  (I/O)
!        PUT0      : zonal wind time t                           (I/O)
!        PVT0      : meridian wind time t                        (I/O)
!        PUT0L     : zonal derivative of zonal wind time t       (I/O)
!        PVT0L     : zonal derivative of meridian wind time t    (I/O)
!        PDIVT0    : divergence  time t                          (I/O)
!        PVORT0    : vorticity  time t                           (I/O)
!        PSPT0     : equivalent height time t                    (I/O)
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
!      Calls MFINDBUF,MDONEBUF if shared memory.
!      Is called by SCAN2MAD.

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
!        Modified by JN Thepaut: 92-03-17 (IO scheme)
!        Modified by D.Dent    : 92-06-25   Remove event logic
!        Modified by V.Ducrocq : 92-07-08 (new curvature term)
!        Modified by L.Labbe   : 93-04-15 (orography as trajectory and
!                                          control variable)
!        Modified MAR 1994 by K. YESSAD: semi-implicit computations
!                   with not reduced divergence + harmonisation of
!                   notations between eulerian and semi-lag computations
!                   + correction of bugs.
!        Modified 95-03-01 by M.Hamrud (F90 re-write)
!        Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!           2TL SL scheme.
!        Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!        Modified 98-01-14 by E.Holm (ozone in calls to SC2RDT9/WRT9 
!                                   and GPTF1AD/2AD)
!        Modified 98-03-04 by C. Temperton (calling sequence changed to
!                                         match that of CPG2TL)
!        Modified 98-07-29 by C. Temperton (LIMPF option added).
!        Modified 98-08-05 by K. YESSAD and C. TEMPERTON: cleanings.
!          - change NFLEVG into "1"
!          - add missing dummy arguments in CALL SC2WRT9/SC2RDT9.
!          - Use PTRSLB1 and PTRSLB2 pointers.
!          - Correction of false comments.
!          - additional cleanings consistent to the CPG2 and CPG2TL ones.
!        Modified 98-12-29 by C. Temperton (adjoint of semi-Lagrangian)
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
      REAL,INTENT(IN) :: PB1(NPROMA,NFLDSLB1,NSLB1)
      REAL,INTENT(IN) :: PB2(NPROMA,NFLDSLB2,NSLB2)
!     * geometry, orography:
      REAL,INTENT(IN) ::  PRCORI(NPROMA)
      REAL,INTENT(IN) ::  PGM(NPROMA)
      REAL,INTENT(IN) ::  PRATATH(NPROMA)
      REAL,INTENT(IN) ::  PRATATX(NPROMA)
      REAL,INTENT(IN) ::  POROG5(NPROMA)
      REAL,INTENT(IN) ::  POROG5L(NPROMA)
      REAL,INTENT(IN) ::  POROG5M(NPROMA)
      REAL,INTENT(INOUT) ::  POROG(NPROMA)
      REAL,INTENT(INOUT) ::  POROGL(NPROMA)
      REAL,INTENT(INOUT) ::  POROGM(NPROMA)
!     * time 0.
      REAL,INTENT(INOUT) ::  PUT0  (NPROMA)
      REAL,INTENT(INOUT) ::  PVT0  (NPROMA)
      REAL,INTENT(INOUT) ::  PUT0L (NPROMA)
      REAL,INTENT(INOUT) ::  PVT0L (NPROMA)
      REAL,INTENT(INOUT) ::  PDIVT0(NPROMA)
      REAL,INTENT(INOUT) ::  PVORT0(NPROMA)
      REAL,INTENT(INOUT) ::  PSPT0 (NPROMA)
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
!     * boundaries:
      REAL ZOROG5 (NPROMA)
      REAL ZOROG5L(NPROMA)
      REAL ZOROG5M(NPROMA)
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
        CALL ABOR1(' CPG2AD - UNKNOWN CONFIGURATION ')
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

!*       2.    INTERFACE TO GLOBAL ARRAYS (FIRST PART)
!              ---------------------------------------


!*       2.1   GET t-dt VARIABLES.

      LLREAD=.NOT.LLLSTEP
      IFLDT9=NG3D9+NG2D9

      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM)
      ELSE
        ZDIVT9(IST:IEND)=0.0
        ZUT9(IST:IEND)=0.0
        ZVT9(IST:IEND)=0.0
        ZSPT9(IST:IEND)=0.0
        ZSPT9L(IST:IEND)=0.0
        ZSPT9M(IST:IEND)=0.0
        ZSPNLT9(IST:IEND)=0.0
      ENDIF

!        2.3   BOUNDARY CONDITIONS.

      IF(LOROCTV)THEN
        DO JROF=IST,IEND
          ZOROG5 (JROF)=POROG5 (JROF)
          ZOROG5L(JROF)=POROG5L(JROF)
          ZOROG5M(JROF)=POROG5M(JROF)
        ENDDO
      ELSE
        DO JROF=IST,IEND
          ZOROG5 (JROF)=0.
          ZOROG5L(JROF)=0.
          ZOROG5M(JROF)=0.
        ENDDO
      ENDIF

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS: COMPUTE "IB2".

      IF (LMESSP) THEN
        IB2 = (KSTGLO-1)/NPROMA+1
      ELSE
        IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
      ENDIF
      IF (LSLAG) THEN
        IF (LMESSP) THEN
          IB1 = 1
        ELSE
          IB1  = MFINDBUF(IPCT,NBFPSL1,NSLB1)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

      IF(LSLAG.AND..NOT.LMESSP) THEN

        IFLDSLB1 = NFLDSLB1

        DO JGL=KGL1,KGL2

          CALL INIPEX(JGL,NDGL,NDGSUR,IX,IY)

          IF(IX.NE.-999)THEN
            IPCTY=NLATPBF(IY)
            IB1Y=MFINDBUF(IPCTY,NBFPSL1,NSLB1)
            CALL EXTMERBAD(IY,IY,NPROMA,IFLDSLB1,NDGSAG,NDGENG,
     &          NSTABUF,NLOEN,PB1(1,MSLBUF1,IB1Y))

            CALL EXTPOLBAD(IX,IY,NPROMA,IFLDSLB1,NSTABUF,NLOEN(IX),
     &          PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

! Signal buffer has been used
            IDONE=MDONEBUF(IPCTY,NBFPSL1,NSLB1,
     &                   NLOCKSL1,NSLB1EV,LMLTSK)
          ENDIF

        ENDDO

        CALL EXTMERBAD(KGL1,KGL2,NPROMA,IFLDSLB1,NDGSAG,NDGENG,NSTABUF,
     &             NLOEN,PB1(1,MSLBUF1,IB1))

      ENDIF

!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

!*       7.1   TIME FILTER (PART 1)

      IF (LTWOTL) THEN
        PUT0(IST:IEND)=ZUT9(IST:IEND)
        PVT0(IST:IEND)=ZVT9(IST:IEND)
        ZUT9(IST:IEND)=0.0
        ZVT9(IST:IEND)=0.0
        PDIVT0(:)=0.0
        PSPT0(:)=0.0
        PSPT0L(:)=0.0
        PSPT0M(:)=0.0
      ELSE
        CALL GPTF1AD(IST,IEND,LLLSTEP,PUT0,PVT0,
     &    ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM ,ZDUM ,ZDUM ,PSPT0,PSPT0L,
     &    PSPT0M,ZUT9,ZVT9,
     &    ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM ,ZDUM ,ZDUM ,ZSPT9,ZSPT9L,
     &    ZSPT9M)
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
        IF(LOROCTV)THEN
          POROGL(JROF)=POROGL(JROF)/ PGM(JROF)
          POROGM(JROF)=POROGM(JROF)/ PGM(JROF)
        ENDIF
        ZUT9  (JROF)=ZUT9  (JROF)/ PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)/ PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)/(PGM(JROF)**2)
        IF (.NOT.LTWOTL) THEN
          ZSPT9L(JROF)=ZSPT9L(JROF)/ PGM(JROF)
          ZSPT9M(JROF)=ZSPT9M(JROF)/ PGM(JROF)
        ENDIF
      ENDDO
      DO JROF=IST,IEND
        PUT5  (JROF)=PUT5  (JROF)* PGM(JROF)
        PVT5  (JROF)=PVT5  (JROF)* PGM(JROF)
        PUT5L (JROF)=PUT5L (JROF)*(PGM(JROF)**2)
        PVT5L (JROF)=PVT5L (JROF)*(PGM(JROF)**2)
        PDIVT5(JROF)=PDIVT5(JROF)*(PGM(JROF)**2)
        PVORT5(JROF)=PVORT5(JROF)*(PGM(JROF)**2)
        PSPT5L(JROF)=PSPT5L(JROF)* PGM(JROF)
        PSPT5M(JROF)=PSPT5M(JROF)* PGM(JROF)
        IF(LOROCTV)THEN
          ZOROG5L(JROF)=ZOROG5L(JROF)* PGM(JROF)
          ZOROG5M(JROF)=ZOROG5M(JROF)* PGM(JROF)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------


      IF(LLSHW)THEN

        IF(.NOT.LSLAG) THEN

!*        3.1  EULERIAN SCHEME.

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
            PDIVT0(JROF)=PDIVT0(JROF)+
     &       PB2(JROF,MSLB2SP1,IB2)*ZBDT(JROF)*2.
            ZDIVT9(JROF)=ZDIVT9(JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZBDT(JROF)*RKROMA
            PSPT0L(JROF)=PSPT0L(JROF)+
     &       PB2(JROF,MSLB2U1 ,IB2)*ZBT*2.
            ZSPT9L(JROF)=ZSPT9L(JROF)-
     &       PB2(JROF,MSLB2U1 ,IB2)*ZBT*RKROMA
            PSPT0M(JROF)=PSPT0M(JROF)+
     &       PB2(JROF,MSLB2V1 ,IB2)*ZBT*2.
            ZSPT9M(JROF)=ZSPT9M(JROF)-
     &       PB2(JROF,MSLB2V1 ,IB2)*ZBT*RKROMA
          ENDDO

          IF (LIMPF) THEN
            DO JROF=IST,IEND
              PVT0(JROF)=PVT0(JROF)-
     &          PRCORI(JROF)*PB2(JROF,MSLB2U1,IB2)*ZBT*2.
              ZVT9(JROF)=ZVT9(JROF)+
     &          PRCORI(JROF)*PB2(JROF,MSLB2U1,IB2)*ZBT*RKROMA
              PUT0(JROF)=PUT0(JROF)+
     &          PRCORI(JROF)*PB2(JROF,MSLB2V1,IB2)*ZBT*2.
              ZUT9(JROF)=ZUT9(JROF)-
     &          PRCORI(JROF)*PB2(JROF,MSLB2V1,IB2)*ZBT*RKROMA
            ENDDO
          ENDIF

!*        3.1.1   EXPLICIT STEP FOR EULERIAN SCHEME.

          DO JROF=IST,IEND
            ZUT9  (JROF)=ZUT9  (JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZTE
            PVORT0(JROF)=PVORT0(JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PVORT5(JROF)
            PVT0L (JROF)=PVT0L (JROF)-
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PVT5L (JROF)
            PUT0L (JROF)=PUT0L (JROF)-
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PUT5  (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PUT5L (JROF)
            PUT0  (JROF)=PUT0  (JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PUT5  (JROF)*PRATATX(JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PVT5  (JROF)*PRATATX(JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,MSLB2U1,IB2)*ZDT*PRCORI(JROF)
            PSPT0L(JROF)=PSPT0L(JROF)-
     &       PB2(JROF,MSLB2U1,IB2)*ZDT

            ZVT9  (JROF)=ZVT9  (JROF)+
     &       PB2(JROF,MSLB2V1,IB2)*ZTE
            PDIVT0(JROF)=PDIVT0(JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PDIVT5(JROF)
            PVT0L (JROF)=PVT0L (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PUT5  (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PVT5L (JROF)
            PUT0L (JROF)=PUT0L (JROF)+
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PUT5L (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PUT5  (JROF)*PRATATH(JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PVT5  (JROF)*PRATATH(JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT*PRCORI(JROF)
            PSPT0M(JROF)=PSPT0M(JROF)-
     &       PB2(JROF,MSLB2V1,IB2)*ZDT

            ZSPT9 (JROF)=ZSPT9 (JROF)+
     &       PB2(JROF,MSLB2SP1,IB2)*ZTE
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*(PSPT5L(JROF)-ZOROG5L(JROF))
            PSPT0L(JROF)=PSPT0L(JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*PUT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*(PSPT5M(JROF)-ZOROG5M(JROF))
            PSPT0M(JROF)=PSPT0M(JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*PVT5  (JROF)
            PDIVT0(JROF)=PDIVT0(JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*(PSPT5 (JROF)-ZOROG5 (JROF))
            PSPT0 (JROF)=PSPT0 (JROF)-
     &       PB2(JROF,MSLB2SP1,IB2)*ZDT*PDIVT5(JROF)
            IF(LOROCTV)THEN
              POROG (JROF)=POROG (JROF)+
     &         PB2(JROF,MSLB2SP1,IB2)*ZDT*PDIVT5(JROF)
              POROGL(JROF)=POROGL(JROF)+
     &         PB2(JROF,MSLB2SP1,IB2)*ZDT*PUT5  (JROF)
              POROGM(JROF)=POROGM(JROF)+
     &         PB2(JROF,MSLB2SP1,IB2)*ZDT*PVT5  (JROF)
            ENDIF
          ENDDO

        ELSE

!*        3.2  SEMI-LAGRANGIAN SCHEME.

          CALL LACDYNSHWAD(CDCONF,NPROMA,IST,IEND,ZDT
     &     ,ZUT9,ZVT9,ZSPT9,ZDIVT9,ZSPT9L,ZSPT9M
     &     ,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M
     &     ,PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M
     &     ,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM
     &     ,ZSPNLT9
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

        ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

      ELSEIF(LLVEQ)THEN
        DO JROF=IST,IEND
          PSPT0 (JROF)=0.
          PSPT0L(JROF)=0.
          PSPT0M(JROF)=0.
          ZSPT9 (JROF)=0.
          ZSPT9L(JROF)=0.
          ZSPT9M(JROF)=0.
          ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZTE
          PVORT0(JROF)=PVORT0(JROF)+PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PVORT5(JROF)
          PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PVT5L (JROF)
          PUT0L (JROF)=PUT0L (JROF)-PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PUT5  (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PUT5L (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PRCORI(JROF)

          ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,MSLB2V1,IB2)*ZTE
          PDIVT0(JROF)=PDIVT0(JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PDIVT5(JROF)
          PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PUT5  (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PVT5L (JROF)
          PUT0L (JROF)=PUT0L (JROF)+PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PUT5L (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PRCORI(JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PUT5  (JROF)
     &     *PRATATH(JROF)
          PUT0  (JROF)=PUT0  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PUT5  (JROF)
     &     *PRATATX(JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
     &     *PRATATH(JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
     &     *PRATATX(JROF)
        ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------


      ELSEIF(LLGRW)THEN
        ZMEHEI=SIVP(1)
        DO JROF=IST,IEND
          ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,MSLB2U1,IB2)*ZTE
          PSPT0L(JROF)=PSPT0L(JROF)-PB2(JROF,MSLB2U1,IB2)*ZDT
          ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,MSLB2V1,IB2)*ZTE
          PSPT0M(JROF)=PSPT0M(JROF)-PB2(JROF,MSLB2V1,IB2)*ZDT
          ZSPT9 (JROF)=ZSPT9 (JROF)+PB2(JROF,MSLB2SP1,IB2)*ZTE
          PDIVT0(JROF)=PDIVT0(JROF)-SIVP(1)*ZDT*PB2(JROF,MSLB2SP1,IB2)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS (SECOND PART)
!              ----------------------------------------

!*       2.3   MAP FACTOR


      DO JROF=IST,IEND
        PUT0  (JROF)=PUT0  (JROF)* PGM(JROF)
        PVT0  (JROF)=PVT0  (JROF)* PGM(JROF)
        PUT0L (JROF)=PUT0L (JROF)*(PGM(JROF)**2)
        PVT0L (JROF)=PVT0L (JROF)*(PGM(JROF)**2)
        PDIVT0(JROF)=PDIVT0(JROF)*(PGM(JROF)**2)
        PVORT0(JROF)=PVORT0(JROF)*(PGM(JROF)**2)
        PSPT0L(JROF)=PSPT0L(JROF)* PGM(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)* PGM(JROF)
        IF(LOROCTV)THEN
          POROGL(JROF)=POROGL(JROF)* PGM(JROF)
          POROGM(JROF)=POROGM(JROF)* PGM(JROF)
        ENDIF
        ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
        ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
        ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
      ENDDO

!*       2.2   TIME FILTER (PART 2).

      IF (.NOT.LTWOTL) THEN
        CALL GPTF2AD(IST,IEND,LLFSTEP,PUT0,PVT0,ZDUM,ZDUM,ZDUM,
     &   PDIVT0,ZDUM ,ZDUM ,ZDUM ,PSPT0,PSPT0L,PSPT0M,ZUT9,ZVT9,
     &   ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM ,ZDUM ,ZDUM ,ZSPT9,ZSPT9L,
     &   ZSPT9M)
      ENDIF

!     ------------------------------------------------------------------

!*       7.

!*       7.2   WRITE THE FUTURE t-dt VARIABLES.

      LLWRITE=.NOT.LLFSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM )
      ENDIF

!     ------------------------------------------------------------------

!*       9    SIGNAL BUFFER HAS BEEN USED
!             ---------------------------

      IF (.NOT.LMESSP) THEN
        IF(LSLAG) THEN
          DO JGL = KGL1,KGL2
            IPCT=NLATPBF(JGL)
            IDONE=MDONEBUF(IPCT,NBFPSL1,NSLB1,
     &                   NLOCKSL1,NSLB1EV,LMLTSK)
            IDONE=MDONEBUF(IPCT,NBFPSL2,NSLB2,
     &                   NLOCKSL2,NSLB2EV,LMLTSK)
          ENDDO
        ELSE
          DO JGL=KGL1,KGL2
            IPCT=NLATPBF(JGL)
            IDONE=MDONEBUF(IPCT,NBFPSL2,NSLB2,
     &                   NLOCKSL2,NSLB2EV,LMLTSK)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2AD
