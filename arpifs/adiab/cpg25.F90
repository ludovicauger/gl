SUBROUTINE CPG25(CDCONF,KNUMB,KSTGLO,KSLB2,PB1,PB2,&
                &PRCORI,PGM,PRATATH,PRATATX,PGOMVRL,PGOMVRM,&
                &POROG,POROGL,POROGM,&
                &PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,&
                &PSPT0,PSPT0L,PSPT0M)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,&
            &NPROMA   ,NG2D9    ,NG3D9
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LSIDG    ,LTWOTL
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIVP     ,TDT      ,BETADT   ,LELTRA   ,LIMPF
USE YOMGEM   , ONLY : NLOENG   ,RSTRET
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,&
            &NSLB1    ,NSLB2    ,NFLDSLB1 ,&
            &NFLDSLB2
USE YOMTRSL  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : RPARSL1  ,MSLB1U95 ,MSLB1V95 ,MSLB1SP95,&
            &MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1UR05,MSLB1VR05,&
            &MSLBUF1
USE PTRSLB2  , ONLY : MSLB2U15 ,MSLB2V15 ,MSLB2USI5,&
            &MSLB2VSI5,MSLB2URL5,MSLB2VRL5,MSLBUF2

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
!        Modified 99-03-15 by C.Temperton: bugfixes for LMESSP=.T.
!        Modified 99-06-22 by C.Temperton: add L2TLFF option
!        Modified 99-08-16 by C.Temperton: removed redundant RKROMA
!        Modified 99-08-20 by C.Temperton: RDSLTRAJ -> RDSLTRAJ2
!        Modified 99-11-19 by C.Temperton: bugfix, NSLB2 -> KSLB2
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     ------------------------------------------------------------------

!     DUMMY:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2 
REAL_B,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1)
REAL_B,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2)
!     * geometry, orography:
REAL_B,INTENT(IN) ::  PRCORI(NPROMA)
REAL_B,INTENT(IN) ::  PGM(NPROMA)
REAL_B,INTENT(IN) ::  PRATATH(NPROMA)
REAL_B,INTENT(IN) ::  PRATATX(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRL(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRM(NPROMA)
REAL_B,INTENT(IN) ::  POROG(NPROMA)
REAL_B,INTENT(INOUT) ::  POROGL(NPROMA)
REAL_B,INTENT(INOUT) ::  POROGM(NPROMA)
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

!     LOCAL:
!     * time 9:
REAL_B :: ZDIVT9  (NPROMA)
REAL_B :: ZUT9    (NPROMA)
REAL_B :: ZVT9    (NPROMA)
REAL_B :: ZSPT9   (NPROMA)
REAL_B :: ZSPT9L  (NPROMA)
REAL_B :: ZSPT9M  (NPROMA)
REAL_B :: ZSPNLT9 (NPROMA)
!     * other:
REAL_B :: ZBDT(NPROMA)
REAL_B :: ZDUM(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IFLDSLB1, IPCT,&
             &IPCTY, IST, ISTC, IUSE, IUSEY, IX, IY, JGL, &
             &JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFSTEP, LLGRW, LLLSTEP, LLNEWB, LLREAD, LLSHW, LLVEQ

!     LOCAL REAL SCALARS
REAL_B :: ZDT, ZTE


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF    (CDCONF == 'A')THEN
  ZDT=TDT
  ZTE=_ONE_
ELSEIF(CDCONF == 'E')THEN
  ZDT=_ONE_
  ZTE=_ZERO_
ELSEIF(CDCONF == 'B')THEN
  ZDT=_ZERO_
  ZTE=_ONE_
ELSE
  CALL ABOR1(' CPG2 - UNKNOWN CONFIGURATION ')
ENDIF

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
      &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
      &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
      &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
      &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623

IPCT=1
IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF
IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMB

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS.
!              ---------------------------


!       * Preliminary fill buffers with zero.

PB1(IST:IEND,MSLBUF1:NFLDSLB1)=_ZERO_
PB2(IST:IEND,MSLBUF2:NFLDSLB2)=_ZERO_

IF (NTRSLTYPE <= 1) THEN

!*         2.1   GET t-dt VARIABLES.

  LLREAD=.NOT.LLFSTEP

  IF(LLREAD) THEN
    CALL RDSLTRAJ2(NSTEP,IST,IEND,KSTGLO,IPCT,3,ZUT9,ZVT9,ZSPNLT9,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&    
     &ZDUM,ZDUM)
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
    IF (LLREAD.AND..NOT.LELTRA) THEN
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

  ZDUM(1:NPROMA)=_ZERO_
  CALL LACDYNSHW(CDCONF,NPROMA,IST,IEND,ZDT &
   &,ZUT9,ZVT9,ZSPT9,ZDIVT9,ZSPT9L,ZSPT9M &
   &,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M &
   &,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM &
   &,ZSPNLT9 &
   &,PB1(1,MSLB1U95),PB1(1,MSLB1V95)&
   &,PB1(1,MSLB1SP95),PB1(1,MSLB1U05)&
   &,PB1(1,MSLB1V05),PB1(1,MSLB1SP05)&
   &,PB2(1,MSLB2U15),PB2(1,MSLB2V15), ZDUM &
   &,PB1(1,MSLB1UR05),PB1(1,MSLB1VR05)&
   &,PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5)&
   &,PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5) )

ELSEIF (NTRSLTYPE == 2) THEN

  CALL RDSLTRAJ2(NSTEP,IST,IEND,KSTGLO,IPCT,14,ZDUM,ZDUM,ZDUM,&
   &PB1(1,MSLB1U95),PB1(1,MSLB1V95),&
   &PB1(1,MSLB1SP95),PB1(1,MSLB1U05),&
   &PB1(1,MSLB1V05),PB1(1,MSLB1SP05),&
   &PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),&
   &PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),&
   &PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5),&
   &PB2(1,MSLB2U15),PB2(1,MSLB2V15) )

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG25
