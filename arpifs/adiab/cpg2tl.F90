SUBROUTINE CPG2TL(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KSLB1,KSLB2,&
                  &PB1,PB2,PRCORI,PGM,PRATATH,PRATATX,&
                  &PGOMVRL,PGOMVRM,&
                  &POROG5,POROG5L,POROG5M,POROG,POROGL,POROGM,&
                  &PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,&
                  &PSPT0,PSPT0L,PSPT0M,&
                  &PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,&
                  &PSPT5,PSPT5L,PSPT5M)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NG2D9    ,NG3D9    ,NDGL     ,&
            &NDGSUR   ,NDGSA    ,NDGEN
USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,LSIDG    ,&
            &LMESSP   ,LTWOTL
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIVP     ,TDT      ,BETADT   ,&
            &LIMPF    ,LELTRA
USE YOMGEM   , ONLY : RSTRET   ,NLOEN
USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NCIST    ,&
            &NCIEND   ,NBFPSL2  ,NLATPBF  ,NLOCKSL2 ,NSLB2    ,&
            &NFLDSLB1 ,NFLDSLB2 ,NSLB2EV  ,NSTABUF  ,NLOCKSL1 ,&
            &NSLB1    ,NSLB1EV  ,NBFPSL1
USE YOMTRSL  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1U0  ,&
            &MSLB1V0  ,MSLB1SP0 ,MSLB1UR0 ,MSLB1VR0 ,MSLB1U95 ,&
            &MSLB1V95 ,MSLB1SP95,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,&
            &MSLB1UR05,MSLB1VR05,MSLBUF1  ,RPARSL1
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,MSLB2USI ,&
            &MSLB2VSI ,MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLB2USI5, MSLB2VSI5, MSLB2U15, MSLB2V15, MSLBUF2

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
!        Modified 99-03-10 by C.Temperton: Bugfixes for LMESSP=.T.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-06-15 by C.Temperton: Bugfix (map factor scaling)
!        Modified 99-06-17 by C.Temperton: L2TLFF option added.
!        Modified 99-08-16 by C.Temperton: removed redundant RKROMA
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF



!     ------------------------------------------------------------------

!     DUMMY:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KGL1
INTEGER_M,INTENT(IN) ::  KGL2
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB1
INTEGER_M,INTENT(IN) ::  KSLB2
REAL_B,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1,KSLB1)
REAL_B,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2,KSLB2)
!     * geometry, orography:
REAL_B,INTENT(IN) ::  PRCORI(NPROMA)
REAL_B,INTENT(IN) ::  PGM(NPROMA)
REAL_B,INTENT(IN) ::  PRATATH(NPROMA)
REAL_B,INTENT(IN) ::  PRATATX(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRL(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRM(NPROMA)
REAL_B,INTENT(IN) ::  POROG5(NPROMA)
REAL_B,INTENT(IN) ::  POROG5L(NPROMA)
REAL_B,INTENT(IN) ::  POROG5M(NPROMA)
REAL_B,INTENT(IN) ::  POROG(NPROMA)
REAL_B,INTENT(IN) ::  POROGL(NPROMA)
REAL_B,INTENT(IN) ::  POROGM(NPROMA)
!     * time 0.
REAL_B,INTENT(INOUT) ::  PUT0  (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT0  (NPROMA)
REAL_B,INTENT(INOUT) ::  PUT0L (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT0L (NPROMA)
REAL_B,INTENT(INOUT) ::  PDIVT0(NPROMA)
REAL_B,INTENT(INOUT) ::  PVORT0(NPROMA)
REAL_B,INTENT(IN) ::  PSPT0 (NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0L(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0M(NPROMA)
!     * time 5 (trajectory).
REAL_B,INTENT(INOUT) ::  PUT5  (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT5  (NPROMA)
REAL_B,INTENT(INOUT) ::  PUT5L (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT5L (NPROMA)
REAL_B,INTENT(INOUT) ::  PDIVT5(NPROMA)
REAL_B,INTENT(INOUT) ::  PVORT5(NPROMA)
REAL_B,INTENT(IN) ::  PSPT5 (NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT5L(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT5M(NPROMA)

!     LOCAL:
!     * time 9:
REAL_B :: ZDIVT9  (NPROMA)
REAL_B :: ZUT9    (NPROMA)
REAL_B :: ZVT9    (NPROMA)
REAL_B :: ZSPT9   (NPROMA)
REAL_B :: ZSPT9L  (NPROMA)
REAL_B :: ZSPT9M  (NPROMA)
REAL_B :: ZSPNLT9 (NPROMA)
!     * time 9 (trajectory):
REAL_B :: ZUT95   (NPROMA)
REAL_B :: ZVT95   (NPROMA)
REAL_B :: ZSPNLT95(NPROMA)
!     * boundaries:
REAL_B :: ZOROG5 (NPROMA),ZOROG5L(NPROMA),ZOROG5M(NPROMA)
REAL_B :: ZOROG  (NPROMA),ZOROGL (NPROMA),ZOROGM (NPROMA)
!     * other:
REAL_B :: ZBDT(NPROMA)
REAL_B :: ZDUM(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB1, IB1Y, IB2, IEND, IENDC, IFLDSLB1, IFLDT9,&
             &IPCT, IPCTY, IST, ISTC, IUSE, IUSEY, IX, &
             &IY, JGL, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFSTEP, LLGRW, LLLSTEP, LLNEWB, LLREAD, LLSHW, LLVEQ, LLWRITE

!     LOCAL REAL SCALARS
REAL_B :: ZBT, ZDT, ZMEHEI, ZTE


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF    (CDCONF == 'A')THEN
  ZDT=TDT
  ZTE=_ONE_
ELSEIF(CDCONF == 'E')THEN
  ZDT=_ONE_
  ZTE=_ZERO_
ELSE
  ZDT=_ZERO_
  ZTE=_ZERO_
  CALL ABOR1(' CPG2TL - UNKNOWN CONFIGURATION ')
ENDIF

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
      &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
      &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
      &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
      &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623

IPCT=NLATPBF(KGL1)
IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF
IF(NSTEP < NSTOP2-1) THEN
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
  CALL SC2RDT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9 &
   &,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9 &
   &,ZDUM,ZDUM,ZSPT9L,ZSPT9M &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
ENDIF

IF (LSLAG.AND.(NTRSLTYPE == 1)) THEN
  CALL RDSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,3,&
   &ZUT95,ZVT95,ZSPNLT95,ZDUM,ZDUM,&
   &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
ENDIF

!*       2.2   TIME FILTER (PART 2).

CALL GPTF2(IST,IEND,LLFSTEP,&
 &PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,&
 &PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
 &ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,&
 &ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
 &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!        2.3   BOUNDARY CONDITIONS AND MAP FACTOR

DO JROF=IST,IEND
  ZOROG  (JROF)=_ZERO_
  ZOROGL (JROF)=_ZERO_
  ZOROGM (JROF)=_ZERO_
  ZOROG5 (JROF)=_ZERO_
  ZOROG5L(JROF)=_ZERO_
  ZOROG5M(JROF)=_ZERO_
ENDDO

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
  PUT5  (JROF)=PUT5  (JROF)* PGM(JROF)
  PVT5  (JROF)=PVT5  (JROF)* PGM(JROF)
  PUT5L (JROF)=PUT5L (JROF)*(PGM(JROF)**2)
  PVT5L (JROF)=PVT5L (JROF)*(PGM(JROF)**2)
  PDIVT5(JROF)=PDIVT5(JROF)*(PGM(JROF)**2)
  PVORT5(JROF)=PVORT5(JROF)*(PGM(JROF)**2)
  PSPT5L(JROF)=PSPT5L(JROF)* PGM(JROF)
  PSPT5M(JROF)=PSPT5M(JROF)* PGM(JROF)
ENDDO

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS: COMPUTE "IB2".

IF (LMESSP) THEN
  IB2 = (KSTGLO-1)/NPROMA+1
ELSE
  IUSE = NSLBCT(6,IPCT)
  IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
ENDIF

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------

IF(LLSHW)THEN

  IF(.NOT.LSLAG) THEN

!*        3.1  EULERIAN SCHEME.

!*        3.1.1   EXPLICIT STEP FOR EULERIAN SCHEME.

    DO JROF=IST,IEND
      PB2(JROF,MSLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(&
       &PVORT0(JROF)*PVT5(JROF)&
       &+PVORT5(JROF)*PVT0(JROF)&
       &- PVT0L(JROF)*PVT5(JROF)&
       &- PVT5L(JROF)*PVT0(JROF)&
       &- PUT0L(JROF)*PUT5(JROF)&
       &- PUT5L(JROF)*PUT0(JROF)&
       &+(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
       &*PRATATX(JROF)&
       &+PRCORI(JROF)*PVT0(JROF)&
       &-PSPT0L(JROF)               )
      PB2(JROF,MSLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(&
       &-PDIVT0(JROF)*PVT5(JROF)&
       &-PDIVT5(JROF)*PVT0(JROF)&
       &- PVT0L(JROF)*PUT5(JROF)&
       &- PVT5L(JROF)*PUT0(JROF)&
       &+ PUT0L(JROF)*PVT5(JROF)&
       &+ PUT5L(JROF)*PVT0(JROF)&
       &-(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
       &*PRATATH(JROF)&
       &-PRCORI(JROF)*PUT0(JROF)&
       &-PSPT0M(JROF)               )
      PB2(JROF,MSLB2SP1,IB2)=ZSPT9(JROF)*ZTE-ZDT*(&
       &PUT0(JROF)*(PSPT5L(JROF)-ZOROG5L(JROF))&
       &+  PUT5(JROF)*(PSPT0L(JROF)-ZOROGL(JROF))&
       &+  PVT0(JROF)*(PSPT5M(JROF)-ZOROG5M(JROF))&
       &+  PVT5(JROF)*(PSPT0M(JROF)-ZOROGM(JROF))&
       &+PDIVT0(JROF)*(PSPT5(JROF)-ZOROG5(JROF))&
       &+PDIVT5(JROF)*(PSPT0(JROF)-ZOROG(JROF))  )
    ENDDO

!*        3.1.2   SEMI-IMPLICIT ADJUSTMENT FOR EULERIAN SCHEME.

    ZBT=BETADT*_HALF_*ZDT*ZTE
    DO JROF=IST,IEND
      IF (LSIDG) THEN
        ZBDT(JROF)=ZBT*SIVP(1)
      ELSE
        ZBDT(JROF)=ZBT*SIVP(1)*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))
      ENDIF
    ENDDO

    DO JROF=IST,IEND
      PB2(JROF,MSLB2SP1,IB2)=PB2(JROF,MSLB2SP1,IB2)&
       &+ZBDT(JROF)*(_TWO_*PDIVT0(JROF)-ZDIVT9(JROF))
      PB2(JROF,MSLB2U1,IB2)=PB2(JROF,MSLB2U1,IB2)&
       &+ZBT*(_TWO_*PSPT0L(JROF)-ZSPT9L(JROF))
      PB2(JROF,MSLB2V1,IB2)=PB2(JROF,MSLB2V1,IB2)&
       &+ZBT*(_TWO_*PSPT0M(JROF)-ZSPT9M(JROF))
    ENDDO

    IF (LIMPF) THEN
      DO JROF=IST,IEND
        PB2(JROF,MSLB2U1,IB2)=PB2(JROF,MSLB2U1,IB2)&
         &-ZBT*PRCORI(JROF)*(_TWO_*PVT0(JROF)-ZVT9(JROF))
        PB2(JROF,MSLB2V1,IB2)=PB2(JROF,MSLB2V1,IB2)&
         &+ZBT*PRCORI(JROF)*(_TWO_*PUT0(JROF)-ZUT9(JROF))
      ENDDO
    ENDIF

  ELSE

!*        3.2  SEMI-LAGRANGIAN SCHEME.

    IF (LMESSP) THEN
      IB1 = 1
    ELSE
      IUSE = NSLBCT(5,IPCT)
      IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
    ENDIF

!         * Preliminary fill buffers with zero.

    PB1(IST:IEND,MSLBUF1:NFLDSLB1,IB1)=_ZERO_
    PB2(IST:IEND,MSLBUF2:NFLDSLB2,IB2)=_ZERO_

!         * Fill buffers.

    CALL LACDYNSHWTL(CDCONF,NPROMA,IST,IEND,ZDT &
     &,ZUT9,ZVT9,ZSPT9,ZDIVT9,ZSPT9L,ZSPT9M &
     &,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M &
     &,PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M &
     &,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM &
     &,ZSPNLT9,ZUT95,ZVT95,ZSPNLT95 &
     &,PB1(1,MSLB1U9,IB1),PB1(1,MSLB1V9,IB1),PB1(1,MSLB1SP9,IB1)&
     &,PB1(1,MSLB1U0,IB1),PB1(1,MSLB1V0,IB1),PB1(1,MSLB1SP0,IB1)&
     &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2SP1,IB2)&
     &,PB1(1,MSLB1UR0,IB1),PB1(1,MSLB1VR0,IB1)&
     &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)&
     &,PB2(1,MSLB2URL,IB2),PB2(1,MSLB2VRL,IB2)&
     &,PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1)&
     &,PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1)&
     &,PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1)&
     &,PB2(1,MSLB2U15,IB2),PB2(1,MSLB2V15,IB2)&
     &,PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1)&
     &,PB2(1,MSLB2USI5,IB2),PB2(1,MSLB2VSI5,IB2)&
     &,PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2)  )

    IF (NTRSLTYPE == 2) THEN
      CALL RDSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,14,ZDUM,ZDUM,ZDUM,&
       &PB1(1,MSLB1U95,IB1),PB1(1,MSLB1V95,IB1),&
       &PB1(1,MSLB1SP95,IB1),PB1(1,MSLB1U05,IB1),&
       &PB1(1,MSLB1V05,IB1),PB1(1,MSLB1SP05,IB1),&
       &PB1(1,MSLB1UR05,IB1),PB1(1,MSLB1VR05,IB1),&
       &PB2(1,MSLB2URL5,IB2),PB2(1,MSLB2VRL5,IB2),& 
       &PB2(1,MSLB2USI5,IB2),PB2(1,MSLB2VSI5,IB2),& 
       &PB2(1,MSLB2U15,IB2),PB2(1,MSLB2V15,IB2)  )
    ENDIF

  ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

ELSEIF(LLVEQ)THEN
  DO JROF=IST,IEND
    PB2(JROF,MSLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(&
     &PVORT0(JROF)*PVT5(JROF)&
     &+PVORT5(JROF)*PVT0(JROF)&
     &- PVT0L(JROF)*PVT5(JROF)&
     &- PVT5L(JROF)*PVT0(JROF)&
     &- PUT0L(JROF)*PUT5(JROF)&
     &- PUT5L(JROF)*PUT0(JROF)&
     &+(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
     &*PRATATX(JROF)&
     &+PRCORI(JROF)*PVT0(JROF)    )
    PB2(JROF,MSLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(&
     &-PDIVT0(JROF)*PVT5(JROF)&
     &-PDIVT5(JROF)*PVT0(JROF)&
     &- PVT0L(JROF)*PUT5(JROF)&
     &- PVT5L(JROF)*PUT0(JROF)&
     &+ PUT0L(JROF)*PVT5(JROF)&
     &+ PUT5L(JROF)*PVT0(JROF)&
     &-(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
     &*PRATATH(JROF)&
     &-PRCORI(JROF)*PUT0(JROF)    )
    PB2(JROF,MSLB2SP1,IB2)=_ZERO_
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
  IF (.NOT.LELTRA) THEN
    ZUT9  (JROF)=ZUT9  (JROF)/ PGM(JROF)
    ZVT9  (JROF)=ZVT9  (JROF)/ PGM(JROF)
  ENDIF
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

CALL GPTF1(IST,IEND,LLLSTEP,&
 &PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,&
 &PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
 &ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,&
 &ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
 &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*       7.2   WRITE THE FUTURE t-dt VARIABLES.

LLWRITE=.NOT.LLLSTEP
IF(LLWRITE) THEN
  CALL SC2WRT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9 &
   &,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9 &
   &,ZDUM,ZDUM,ZSPT9L,ZSPT9M &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
ENDIF


!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

IF(LSLAG.AND..NOT.LMESSP) THEN

  IFLDSLB1 = NFLDSLB1

  CALL EXTMERB(KGL1,KGL2,NPROMA,IFLDSLB1,NDGSA,NDGEN,NSTABUF,&
   &NLOEN,PB1(1,MSLBUF1,IB1))

  DO JGL=KGL1,KGL2

    CALL INIPEX(JGL,NDGL,NDGSUR,IX,IY)

    IF(IX /= -999)THEN
      IPCTY=NLATPBF(IY)
      IUSEY=NSLBCT(5,IPCTY)
      IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
      CALL EXTPOLB(IX,IY,NPROMA,IFLDSLB1,NSTABUF,NLOEN(IX),&
       &PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

      CALL EXTMERB(IY,IY,NPROMA,IFLDSLB1,NDGSA,NDGEN,&
       &NSTABUF,NLOEN,PB1(1,MSLBUF1,IB1Y))
    ENDIF

  ENDDO


ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG2TL
