SUBROUTINE CPG2AD(CDCONF,KNUMB,KSTGLO,KSLB1,KSLB2,PB1,PB2,&
                  &PRCORI,PGM,PRATATH,PRATATX,PGOMVRL,PGOMVRM,&
                  &POROG,POROGL,POROGM,&
                  &PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,&
                  &PSPT0,PSPT0L,PSPT0M,&
                  &PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,&
                  &PSPT5,PSPT5L,PSPT5M)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NG2D9    ,NG3D9
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LSIDG    ,LTWOTL
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIVP     ,TDT      ,BETADT   ,&
            &LIMPF    ,LELTRA
USE YOMGEM   , ONLY : RSTRET
USE YOMSC2   , ONLY : NSLB2    ,&
            &NFLDSLB1 ,NFLDSLB2 ,&
            &NSLB1
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1U0  ,&
            &MSLB1V0  ,MSLB1SP0 ,MSLB1UR0 ,MSLB1VR0 ,MSLB1U95 ,&
            &MSLB1V95 ,MSLB1SP95,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,&
            &MSLB1UR05,MSLB1VR05,MSLBUF1  ,RPARSL1
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,MSLB2USI ,&
            &MSLB2VSI ,MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLBUF2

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
!        KNUMB     : number of elements of arrays for which
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        KSLB1     : third dimension (number of buffers) for PB1 (I)
!        KSLB2     : third dimension (number of buffers) for PB2 (I)
!        PB1       : Buffer for interpolations                   (I)
!        PB2       : Buffer for t+dt quantities                  (I)
!        PRCORI    : Coriolis parameter                          (I)
!        PGM       : Mapping factor                              (I)
!        PRATATH   : First curvature term                        (I)
!        PRATATX   : Second curvature term                       (I)
!        PGOMVRL   : Zonal component of 2*Omega*vec*r            (I)
!        PGOMVRM   : Meridional component of 2*Omega*vec*r       (I)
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
!        Modified 99-03-30 by C. Temperton (bugfix for adjoint of s-L)
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-06-15 by C. Temperton (bugfix in map factor scaling)
!        Modified 99-08-16 by C. Temperton (removed redundant RKROMA)
!        Modified 99-10-13 by C. Temperton (removed redundant POROG5 arrays)
!        Modified 99-11-19 by C. Temperton (bugfix, NSLB2 -> KSLB2)
!        Modified 00-03-06 by C. Temperton (more bugfixes, following CPGAD)
!        Modified 01-07-11 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     ------------------------------------------------------------------

! * DUMMY:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB1
INTEGER_M,INTENT(IN) ::  KSLB2 
REAL_B,INTENT(IN) :: PB1(NPROMA,NFLDSLB1)
REAL_B,INTENT(IN) :: PB2(NPROMA,NFLDSLB2)
! - geometry, orography:
REAL_B,INTENT(IN) ::  PRCORI(NPROMA)
REAL_B,INTENT(IN) ::  PGM(NPROMA)
REAL_B,INTENT(IN) ::  PRATATH(NPROMA)
REAL_B,INTENT(IN) ::  PRATATX(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRL(NPROMA)
REAL_B,INTENT(IN) ::  PGOMVRM(NPROMA)
REAL_B,INTENT(INOUT) ::  POROG(NPROMA)
REAL_B,INTENT(INOUT) ::  POROGL(NPROMA)
REAL_B,INTENT(INOUT) ::  POROGM(NPROMA)
! - time 0.
REAL_B,INTENT(INOUT) ::  PUT0  (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT0  (NPROMA)
REAL_B,INTENT(INOUT) ::  PUT0L (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT0L (NPROMA)
REAL_B,INTENT(INOUT) ::  PDIVT0(NPROMA)
REAL_B,INTENT(INOUT) ::  PVORT0(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0 (NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0L(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0M(NPROMA)
! - time 5 (trajectory).
REAL_B,INTENT(INOUT) ::  PUT5  (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT5  (NPROMA)
REAL_B,INTENT(INOUT) ::  PUT5L (NPROMA)
REAL_B,INTENT(INOUT) ::  PVT5L (NPROMA)
REAL_B,INTENT(INOUT) ::  PDIVT5(NPROMA)
REAL_B,INTENT(INOUT) ::  PVORT5(NPROMA)
REAL_B,INTENT(IN) ::  PSPT5 (NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT5L(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT5M(NPROMA)

! * LOCAL REAL ARRAYS:
! - time 9:
REAL_B :: ZDIVT9  (NPROMA)
REAL_B :: ZUT9    (NPROMA)
REAL_B :: ZVT9    (NPROMA)
REAL_B :: ZSPT9   (NPROMA)
REAL_B :: ZSPT9L  (NPROMA)
REAL_B :: ZSPT9M  (NPROMA)
REAL_B :: ZSPNLT9 (NPROMA)
! - other:
REAL_B :: ZBDT(NPROMA)
REAL_B :: ZDUM(NPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IEND, IENDC, &
             &IST, ISTC, &
             &JROF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLFSTEP, LLGRW, LLLSTEP, LLSHW, LLVEQ
LOGICAL :: LLRDVCASRS9F
LOGICAL :: LLWRVCASRS9F

! * LOCAL REAL SCALARS:
REAL_B :: ZBT, ZDT, ZTE
! - useless dummy arguments if "lvercor=.f.":
REAL_B :: ZVCASRS9F_USELESS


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
  CALL ABOR1(' CPG2AD - UNKNOWN CONFIGURATION ')
ENDIF

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
      &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
      &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
      &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
      &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623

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

IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMB

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS (FIRST PART)
!              ---------------------------------------


!*       2.1   GET t-dt VARIABLES.

IF(.NOT.LLLSTEP) THEN
  LLRDVCASRS9F=.FALSE.
  CALL SC2RDT9(.FALSE.,LLRDVCASRS9F,ISTC,IENDC,KSTGLO &
   &,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9 &
   &,ZDUM,ZDUM,ZSPT9L,ZSPT9M &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZVCASRS9F_USELESS,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM &
   &,'SC2RDT9')
ELSE
  ZDIVT9(IST:IEND)=_ZERO_
  ZUT9(IST:IEND)=_ZERO_
  ZVT9(IST:IEND)=_ZERO_
  ZSPT9(IST:IEND)=_ZERO_
  ZSPT9L(IST:IEND)=_ZERO_
  ZSPT9M(IST:IEND)=_ZERO_
  ZSPNLT9(IST:IEND)=_ZERO_
ENDIF


!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

!*       7.1   TIME FILTER (PART 1)

IF (LTWOTL) THEN
  PUT0(IST:IEND)=PUT0(IST:IEND)+ZUT9(IST:IEND)
  PVT0(IST:IEND)=PVT0(IST:IEND)+ZVT9(IST:IEND)
  ZUT9(IST:IEND)=_ZERO_
  ZVT9(IST:IEND)=_ZERO_
ELSE
  CALL GPTF1AD(IST,IEND,LLLSTEP,&
   &PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,&
   &PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   &ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,&
   &ZSPT9L,&
   &ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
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
ENDDO

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------


IF(LLSHW)THEN

  IF(.NOT.LSLAG) THEN

!*        3.1  EULERIAN SCHEME.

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
      PDIVT0(JROF)=PDIVT0(JROF)+PB2(JROF,MSLB2SP1)*ZBDT(JROF)*_TWO_
      ZDIVT9(JROF)=ZDIVT9(JROF)-PB2(JROF,MSLB2SP1)*ZBDT(JROF)
      PSPT0L(JROF)=PSPT0L(JROF)+PB2(JROF,MSLB2U1 )*ZBT*_TWO_
      ZSPT9L(JROF)=ZSPT9L(JROF)-PB2(JROF,MSLB2U1 )*ZBT
      PSPT0M(JROF)=PSPT0M(JROF)+PB2(JROF,MSLB2V1 )*ZBT*_TWO_
      ZSPT9M(JROF)=ZSPT9M(JROF)-PB2(JROF,MSLB2V1 )*ZBT
    ENDDO

    IF (LIMPF) THEN
      DO JROF=IST,IEND
        PVT0(JROF)=PVT0(JROF)-PRCORI(JROF)*PB2(JROF,MSLB2U1)*ZBT*_TWO_
        ZVT9(JROF)=ZVT9(JROF)+PRCORI(JROF)*PB2(JROF,MSLB2U1)*ZBT
        PUT0(JROF)=PUT0(JROF)+PRCORI(JROF)*PB2(JROF,MSLB2V1)*ZBT*_TWO_
        ZUT9(JROF)=ZUT9(JROF)-PRCORI(JROF)*PB2(JROF,MSLB2V1)*ZBT
      ENDDO
    ENDIF

!*        3.1.1   EXPLICIT STEP FOR EULERIAN SCHEME.

    DO JROF=IST,IEND
      ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,MSLB2U1)*ZTE
      PVORT0(JROF)=PVORT0(JROF)+PB2(JROF,MSLB2U1)*ZDT*PVT5  (JROF)
      PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*PVORT5(JROF)
      PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2U1)*ZDT*PVT5  (JROF)
      PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2U1)*ZDT*PVT5L (JROF)
      PUT0L (JROF)=PUT0L (JROF)-PB2(JROF,MSLB2U1)*ZDT*PUT5  (JROF)
      PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2U1)*ZDT*PUT5L (JROF)
      PUT0  (JROF)=PUT0  (JROF)+&
       &PB2(JROF,MSLB2U1)*ZDT*PUT5  (JROF)*PRATATX(JROF)
      PVT0  (JROF)=PVT0  (JROF)+&
       &PB2(JROF,MSLB2U1)*ZDT*PVT5  (JROF)*PRATATX(JROF)
      PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*PRCORI(JROF)
      PSPT0L(JROF)=PSPT0L(JROF)-PB2(JROF,MSLB2U1)*ZDT

      ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,MSLB2V1)*ZTE
      PDIVT0(JROF)=PDIVT0(JROF)-PB2(JROF,MSLB2V1)*ZDT*PVT5  (JROF)
      PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PDIVT5(JROF)
      PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2V1)*ZDT*PUT5  (JROF)
      PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PVT5L (JROF)
      PUT0L (JROF)=PUT0L (JROF)+PB2(JROF,MSLB2V1)*ZDT*PVT5  (JROF)
      PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2V1)*ZDT*PUT5L (JROF)
      PUT0  (JROF)=PUT0  (JROF)-&
       &PB2(JROF,MSLB2V1)*ZDT*PUT5  (JROF)*PRATATH(JROF)
      PVT0  (JROF)=PVT0  (JROF)-&
       &PB2(JROF,MSLB2V1)*ZDT*PVT5  (JROF)*PRATATH(JROF)
      PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PRCORI(JROF)
      PSPT0M(JROF)=PSPT0M(JROF)-PB2(JROF,MSLB2V1)*ZDT

      ZSPT9 (JROF)=ZSPT9 (JROF)+PB2(JROF,MSLB2SP1)*ZTE
      PUT0  (JROF)=PUT0  (JROF)-&
       &PB2(JROF,MSLB2SP1)*ZDT*PSPT5L(JROF)
      PSPT0L(JROF)=PSPT0L(JROF)-PB2(JROF,MSLB2SP1)*ZDT*PUT5  (JROF)
      PVT0  (JROF)=PVT0  (JROF)-&
       &PB2(JROF,MSLB2SP1)*ZDT*PSPT5M(JROF)
      PSPT0M(JROF)=PSPT0M(JROF)-PB2(JROF,MSLB2SP1)*ZDT*PVT5  (JROF)
      PDIVT0(JROF)=PDIVT0(JROF)-&
       &PB2(JROF,MSLB2SP1)*ZDT*PSPT5 (JROF)
      PSPT0 (JROF)=PSPT0 (JROF)-PB2(JROF,MSLB2SP1)*ZDT*PDIVT5(JROF)
    ENDDO

  ELSE

!*        3.2  SEMI-LAGRANGIAN SCHEME.

    CALL LACDYNSHWAD(CDCONF,NPROMA,IST,IEND,ZDT &
     &,ZUT9,ZVT9,ZSPT9L,ZSPT9M &
     &,PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M &
     &,PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M &
     &,PGM,PRCORI,PGOMVRL,PGOMVRM,POROG,POROGL,POROGM &
     &,ZSPNLT9 &
     &,PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1SP9)&
     &,PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1SP0)&
     &,PB2(1,MSLB2SP1)&
     &,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0)&
     &,PB2(1,MSLB2USI),PB2(1,MSLB2VSI)&
     &,PB2(1,MSLB2URL),PB2(1,MSLB2VRL)&
     &,PB1(1,MSLB1U95),PB1(1,MSLB1V95)&
     &,PB1(1,MSLB1SP95),PB1(1,MSLB1U05)&
     &,PB1(1,MSLB1V05),PB1(1,MSLB1SP05)&
     &,PB1(1,MSLB1UR05),PB1(1,MSLB1VR05)&
     &,PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5)&
     &,'LACDYNSHWAD')

  ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

ELSEIF(LLVEQ)THEN
  DO JROF=IST,IEND
    PSPT0 (JROF)=_ZERO_
    PSPT0L(JROF)=_ZERO_
    PSPT0M(JROF)=_ZERO_
    ZSPT9 (JROF)=_ZERO_
    ZSPT9L(JROF)=_ZERO_
    ZSPT9M(JROF)=_ZERO_
    ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,MSLB2U1)*ZTE
    PVORT0(JROF)=PVORT0(JROF)+PB2(JROF,MSLB2U1)*ZDT*PVT5  (JROF)
    PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*PVORT5(JROF)
    PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2U1)*ZDT*PVT5  (JROF)
    PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2U1)*ZDT*PVT5L (JROF)
    PUT0L (JROF)=PUT0L (JROF)-PB2(JROF,MSLB2U1)*ZDT*PUT5  (JROF)
    PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2U1)*ZDT*PUT5L (JROF)
    PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*PRCORI(JROF)

    ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,MSLB2V1)*ZTE
    PDIVT0(JROF)=PDIVT0(JROF)-PB2(JROF,MSLB2V1)*ZDT*PVT5  (JROF)
    PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PDIVT5(JROF)
    PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,MSLB2V1)*ZDT*PUT5  (JROF)
    PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PVT5L (JROF)
    PUT0L (JROF)=PUT0L (JROF)+PB2(JROF,MSLB2V1)*ZDT*PVT5  (JROF)
    PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2V1)*ZDT*PUT5L (JROF)
    PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*PRCORI(JROF)
    PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*&
     &PUT5  (JROF)&
     &*PRATATH(JROF)
    PUT0  (JROF)=PUT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*&
     &PUT5  (JROF)&
     &*PRATATX(JROF)
    PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,MSLB2V1)*ZDT*&
     &PVT5  (JROF)&
     &*PRATATH(JROF)
    PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,MSLB2U1)*ZDT*&
     &PVT5  (JROF)&
     &*PRATATX(JROF)
  ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------


ELSEIF(LLGRW)THEN
  DO JROF=IST,IEND
    ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,MSLB2U1)*ZTE
    PSPT0L(JROF)=PSPT0L(JROF)-PB2(JROF,MSLB2U1)*ZDT
    ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,MSLB2V1)*ZTE
    PSPT0M(JROF)=PSPT0M(JROF)-PB2(JROF,MSLB2V1)*ZDT
    ZSPT9 (JROF)=ZSPT9 (JROF)+PB2(JROF,MSLB2SP1)*ZTE
    PDIVT0(JROF)=PDIVT0(JROF)-SIVP(1)*ZDT*PB2(JROF,MSLB2SP1)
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
  IF (.NOT.LELTRA) THEN
    ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
    ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
  ENDIF
  IF (.NOT.LTWOTL) THEN
    ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
    ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
    ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
  ENDIF
ENDDO

!*       2.2   TIME FILTER (PART 2).

IF (.NOT.LTWOTL) THEN
  CALL GPTF2AD(IST,IEND,LLFSTEP,PUT0,PVT0,ZDUM,ZDUM,ZDUM,&
   &PDIVT0,ZDUM ,ZDUM ,ZDUM ,PSPT0,PSPT0L,PSPT0M,ZUT9,ZVT9,&
   &ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM ,ZDUM ,ZDUM ,ZSPT9,ZSPT9L,&
   &ZSPT9M)
ENDIF

!     ------------------------------------------------------------------

!*       7.

!*       7.2   WRITE THE FUTURE t-dt VARIABLES.

IF(.NOT.LLFSTEP) THEN
  LLWRVCASRS9F=.FALSE.
  CALL SC2WRT9(.FALSE.,LLWRVCASRS9F,ISTC,IENDC,KSTGLO &
   &,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9 &
   &,ZDUM,ZDUM,ZSPT9L,ZSPT9M &
   &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZVCASRS9F_USELESS,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM &
   &,ZDUM,ZDUM,ZDUM &
   &,'SC2WRT9')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG2AD
