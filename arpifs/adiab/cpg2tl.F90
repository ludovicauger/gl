SUBROUTINE CPG2TL(YDGMV,CDCONF,KNUMB,KSTGLO,&
 & PB1,PB2,PGMV,PGMVS,&
 & YDGSGEOM,YDCSGEOM,YDOROG,&
 & PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,&
 & PSPT0,PSPT0L,PSPT0M,&
 & PUT9,PVT9,PDIVT9,&
 & PSPT9,PSPT9L,PSPT9M,&
 & PUT1,PVT1,PSPT1,&
 & PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,&
 & PSPT5,PSPT5L,PSPT5M,PTRAJ_SLAG)  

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
!        KNUMB     : number of elements of arrays for which
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        PB1       : Buffer for interpolations                   (O)
!        PB2       : Buffer for t+dt quantities                  (O)
!        YDGSGEOM  : Grid point geometry                         (I)
!        YDCSGEOM  : Computational sphere geometry               (I)
!        YDOROG    : Orography arrays                            (I)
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
!      Calls LACDYNSHWTL if semi-Lagrangian.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-02-04

!     Modifications.
!     --------------
!      Modified 01-07-11 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 03-2002  J.Vivoda  interface to SC2...9 routines
!      Modified 02-09-30 by P. Smolikova: iterface to SC2...9 for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 04-01-22 by C.Temperton: Bugfix (use of LUVDER,LVOR)
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM, TCSGEOM and TOROG
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LRSHW, LRVEQ, LSLAG, LTWOTL
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : YRRIP
USE YOMDYNA  , ONLY : LELTRA
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE YOMVWRK  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE PTRSLB15 , ONLY : YRPTRSLB15
USE YOMTRAJ  , ONLY : TRAJ_SLAG_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YRDIM%NPROMA,1,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YRDIM%NPROMA,YDGMV%NDIMGMVS) 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0M(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT9M(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT5L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT5L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT5L(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT5M(YRDIM%NPROMA) 
TYPE(TRAJ_SLAG_TYPE), INTENT(IN) :: PTRAJ_SLAG
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZSPNLT9 (YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZUT95   (YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZVT95   (YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZSPNLT95(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZBDT(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDUM(YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC, JROF  
LOGICAL :: LLFSTEP
REAL(KIND=JPRB) :: ZBT, ZDT, ZTE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gptf2.intfb.h"
#include "lacdynshwtl.intfb.h"
#include "rdsltraj2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG2TL',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & LUVDER=>YRDIMF%LUVDER, LVOR=>YRDIMF%LVOR, &
 & BETADT=>YRDYN%BETADT, LIMPF=>YRDYN%LIMPF, LSIDG=>YRDYN%LSIDG, &
 & SIVP=>YRDYN%SIVP, &
 & RSTRET=>YRGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, &
 & MSLB1SP0=>YRPTRSLB1%MSLB1SP0, MSLB1SP9=>YRPTRSLB1%MSLB1SP9, &
 & MSLB1U0=>YRPTRSLB1%MSLB1U0, MSLB1U9=>YRPTRSLB1%MSLB1U9, &
 & MSLB1UR0=>YRPTRSLB1%MSLB1UR0, MSLB1V0=>YRPTRSLB1%MSLB1V0, &
 & MSLB1V9=>YRPTRSLB1%MSLB1V9, MSLB1VR0=>YRPTRSLB1%MSLB1VR0, &
 & MSLBUF1=>YRPTRSLB1%MSLBUF1, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB1SP05=>YRPTRSLB15%MSLB1SP05, MSLB1SP95=>YRPTRSLB15%MSLB1SP95, &
 & MSLB1U05=>YRPTRSLB15%MSLB1U05, MSLB1U95=>YRPTRSLB15%MSLB1U95, &
 & MSLB1UR05=>YRPTRSLB15%MSLB1UR05, MSLB1V05=>YRPTRSLB15%MSLB1V05, &
 & MSLB1V95=>YRPTRSLB15%MSLB1V95, MSLB1VR05=>YRPTRSLB15%MSLB1VR05, &
 & MSLB2U15=>YRPTRSLB2%MSLB2U15, MSLB2URL=>YRPTRSLB2%MSLB2URL, &
 & MSLB2URL5=>YRPTRSLB2%MSLB2URL5, MSLB2USI=>YRPTRSLB2%MSLB2USI, &
 & MSLB2USI5=>YRPTRSLB2%MSLB2USI5, MSLB2V15=>YRPTRSLB2%MSLB2V15, &
 & MSLB2VRL=>YRPTRSLB2%MSLB2VRL, MSLB2VRL5=>YRPTRSLB2%MSLB2VRL5, &
 & MSLB2VSI=>YRPTRSLB2%MSLB2VSI, MSLB2VSI5=>YRPTRSLB2%MSLB2VSI5, &
 & MSLBUF2=>YRPTRSLB2%MSLBUF2, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & TDT=>YRRIP%TDT)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF    (CDCONF == 'A')THEN
  ZDT=TDT
  ZTE=1.0_JPRB
ELSE
  ZDT=0.0_JPRB
  ZTE=0.0_JPRB
  CALL ABOR1(' CPG2TL - UNKNOWN CONFIGURATION ')
ENDIF

IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF

IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMB

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS.
!              ---------------------------

IF (LSLAG.AND.(NTRSLTYPE == 1)) THEN
  CALL RDSLTRAJ2(IST,IEND,PTRAJ_SLAG,&
   & ZUT95,ZVT95,ZSPNLT95,ZDUM,ZDUM,&
   & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)  
ENDIF

!*       2.2   TIME FILTER (PART 2).

CALL GPTF2(YDGMV,IST,IEND,LLFSTEP,PGMV,PGMVS,ZDUM)

!        2.3   BOUNDARY CONDITIONS AND MAP FACTOR

DO JROF=IST,IEND
  PUT0  (JROF)=PUT0  (JROF)* YDGSGEOM%GM(JROF)
  PVT0  (JROF)=PVT0  (JROF)* YDGSGEOM%GM(JROF)
  IF (LUVDER) THEN
    PUT0L (JROF)=PUT0L (JROF)*(YDGSGEOM%GM(JROF)**2)
    PVT0L (JROF)=PVT0L (JROF)*(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PDIVT0(JROF)=PDIVT0(JROF)*(YDGSGEOM%GM(JROF)**2)
  IF (LVOR) THEN
    PVORT0(JROF)=PVORT0(JROF)*(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PSPT0L(JROF)=PSPT0L(JROF)* YDGSGEOM%GM(JROF)
  PSPT0M(JROF)=PSPT0M(JROF)* YDGSGEOM%GM(JROF)
  IF (.NOT.LELTRA) THEN
    PUT9  (JROF)=PUT9  (JROF)* YDGSGEOM%GM(JROF)
    PVT9  (JROF)=PVT9  (JROF)* YDGSGEOM%GM(JROF)
  ENDIF
  IF (.NOT.LTWOTL) THEN
    PDIVT9(JROF)=PDIVT9(JROF)*(YDGSGEOM%GM(JROF)**2)
    PSPT9L(JROF)=PSPT9L(JROF)* YDGSGEOM%GM(JROF)
    PSPT9M(JROF)=PSPT9M(JROF)* YDGSGEOM%GM(JROF)
  ENDIF
  PUT5  (JROF)=PUT5  (JROF)* YDGSGEOM%GM(JROF)
  PVT5  (JROF)=PVT5  (JROF)* YDGSGEOM%GM(JROF)
  IF (LUVDER) THEN
    PUT5L (JROF)=PUT5L (JROF)*(YDGSGEOM%GM(JROF)**2)
    PVT5L (JROF)=PVT5L (JROF)*(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PDIVT5(JROF)=PDIVT5(JROF)*(YDGSGEOM%GM(JROF)**2)
  IF (LVOR) THEN
    PVORT5(JROF)=PVORT5(JROF)*(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PSPT5L(JROF)=PSPT5L(JROF)* YDGSGEOM%GM(JROF)
  PSPT5M(JROF)=PSPT5M(JROF)* YDGSGEOM%GM(JROF)
ENDDO

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------

IF(LRSHW)THEN

  IF(.NOT.LSLAG) THEN

!*        3.1  EULERIAN SCHEME.

!*        3.1.1   EXPLICIT STEP FOR EULERIAN SCHEME.

    DO JROF=IST,IEND
      PUT1(JROF)=PUT9(JROF)*ZTE+ZDT*(&
       & PVORT0(JROF)*PVT5(JROF)&
       & +PVORT5(JROF)*PVT0(JROF)&
       & - PVT0L(JROF)*PVT5(JROF)&
       & - PVT5L(JROF)*PVT0(JROF)&
       & - PUT0L(JROF)*PUT5(JROF)&
       & - PUT5L(JROF)*PUT0(JROF)&
       & +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
       & *YDCSGEOM%RATATX(JROF)&
       & +YDGSGEOM%RCORI(JROF)*PVT0(JROF)&
       & -PSPT0L(JROF)               )  
      PVT1(JROF)=PVT9(JROF)*ZTE+ZDT*(&
       & -PDIVT0(JROF)*PVT5(JROF)&
       & -PDIVT5(JROF)*PVT0(JROF)&
       & - PVT0L(JROF)*PUT5(JROF)&
       & - PVT5L(JROF)*PUT0(JROF)&
       & + PUT0L(JROF)*PVT5(JROF)&
       & + PUT5L(JROF)*PVT0(JROF)&
       & -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
       & *YDCSGEOM%RATATH(JROF)&
       & -YDGSGEOM%RCORI(JROF)*PUT0(JROF)&
       & -PSPT0M(JROF)               )  
      PSPT1(JROF)=PSPT9(JROF)*ZTE-ZDT*(&
       & PUT0(JROF)*PSPT5L(JROF)&
       & +  PUT5(JROF)*PSPT0L(JROF)&
       & +  PVT0(JROF)*PSPT5M(JROF)&
       & +  PVT5(JROF)*PSPT0M(JROF)&
       & +PDIVT0(JROF)*PSPT5(JROF)&
       & +PDIVT5(JROF)*PSPT0(JROF)  )  
    ENDDO

!*        3.1.2   SEMI-IMPLICIT ADJUSTMENT FOR EULERIAN SCHEME.

    ZBT=BETADT*0.5_JPRB*ZDT*ZTE
    DO JROF=IST,IEND
      IF (LSIDG) THEN
        ZBDT(JROF)=ZBT*SIVP(1)
      ELSE
        ZBDT(JROF)=ZBT*SIVP(1)*RSTRET*RSTRET/(YDGSGEOM%GM(JROF)*YDGSGEOM%GM(JROF))
      ENDIF
    ENDDO

    DO JROF=IST,IEND
      PSPT1(JROF)=PSPT1(JROF)&
       & +ZBDT(JROF)*(2.0_JPRB*PDIVT0(JROF)-PDIVT9(JROF))  
      PUT1(JROF)=PUT1(JROF)&
       & +ZBT*(2.0_JPRB*PSPT0L(JROF)-PSPT9L(JROF))  
      PVT1(JROF)=PVT1(JROF)&
       & +ZBT*(2.0_JPRB*PSPT0M(JROF)-PSPT9M(JROF))  
    ENDDO

    IF (LIMPF) THEN
      DO JROF=IST,IEND
        PUT1(JROF)=PUT1(JROF)&
         & -ZBT*YDGSGEOM%RCORI(JROF)*(2.0_JPRB*PVT0(JROF)-PVT9(JROF))  
        PVT1(JROF)=PVT1(JROF)&
         & +ZBT*YDGSGEOM%RCORI(JROF)*(2.0_JPRB*PUT0(JROF)-PUT9(JROF))  
      ENDDO
    ENDIF

  ELSE

!*        3.2  SEMI-LAGRANGIAN SCHEME.

!         * Preliminary fill buffers with zero.

    PB1(IST:IEND,MSLBUF1:NFLDSLB1)=0.0_JPRB
    PB2(IST:IEND,MSLBUF2:NFLDSLB2)=0.0_JPRB

!         * Fill buffers.

    CALL LACDYNSHWTL(CDCONF,NPROMA,IST,IEND,ZDT,&
     & PUT9,PVT9,PSPT9L,PSPT9M,&
     & PUT0,PVT0,PSPT0,PDIVT0,PSPT0L,PSPT0M,&
     & PUT5,PVT5,PSPT5,PDIVT5,PSPT5L,PSPT5M,&
     & YDGSGEOM,YDOROG,&
     & ZSPNLT9,ZUT95,ZVT95,ZSPNLT95,&
     & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1SP9),&
     & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1SP0),&
     & PSPT1,&
     & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),&
     & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),&
     & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),&
     & PB1(1,MSLB1U95),PB1(1,MSLB1V95),&
     & PB1(1,MSLB1SP95),PB1(1,MSLB1U05),&
     & PB1(1,MSLB1V05),PB1(1,MSLB1SP05),&
     & PB2(1,MSLB2U15),PB2(1,MSLB2V15),&
     & PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),&
     & PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5),&
     & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5))  

    IF (NTRSLTYPE == 2) THEN
      CALL RDSLTRAJ2(IST,IEND,PTRAJ_SLAG,ZDUM,ZDUM,ZDUM,&
       & PB1(1,MSLB1U95),PB1(1,MSLB1V95),&
       & PB1(1,MSLB1SP95),PB1(1,MSLB1U05),&
       & PB1(1,MSLB1V05),PB1(1,MSLB1SP05),&
       & PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),&
       & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5), &
       & PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5), &
       & PB2(1,MSLB2U15),PB2(1,MSLB2V15)  )  
    ENDIF

  ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

ELSEIF(LRVEQ)THEN
  DO JROF=IST,IEND
    PUT1(JROF)=PUT9(JROF)*ZTE+ZDT*(&
     & PVORT0(JROF)*PVT5(JROF)&
     & +PVORT5(JROF)*PVT0(JROF)&
     & - PVT0L(JROF)*PVT5(JROF)&
     & - PVT5L(JROF)*PVT0(JROF)&
     & - PUT0L(JROF)*PUT5(JROF)&
     & - PUT5L(JROF)*PUT0(JROF)&
     & +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
     & *YDCSGEOM%RATATX(JROF)&
     & +YDGSGEOM%RCORI(JROF)*PVT0(JROF)    )  
    PVT1(JROF)=PVT9(JROF)*ZTE+ZDT*(&
     & -PDIVT0(JROF)*PVT5(JROF)&
     & -PDIVT5(JROF)*PVT0(JROF)&
     & - PVT0L(JROF)*PUT5(JROF)&
     & - PVT5L(JROF)*PUT0(JROF)&
     & + PUT0L(JROF)*PVT5(JROF)&
     & + PUT5L(JROF)*PVT0(JROF)&
     & -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))&
     & *YDCSGEOM%RATATH(JROF)&
     & -YDGSGEOM%RCORI(JROF)*PUT0(JROF)    )  
    PSPT1(JROF)=0.0_JPRB
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       6.    MAP FACTOR
!              -----------

DO JROF=IST,IEND
  PUT0  (JROF)=PUT0  (JROF)/ YDGSGEOM%GM(JROF)
  PVT0  (JROF)=PVT0  (JROF)/ YDGSGEOM%GM(JROF)
  IF (LUVDER) THEN
    PUT0L (JROF)=PUT0L (JROF)/(YDGSGEOM%GM(JROF)**2)
    PVT0L (JROF)=PVT0L (JROF)/(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PDIVT0(JROF)=PDIVT0(JROF)/(YDGSGEOM%GM(JROF)**2)
  IF (LVOR) THEN
    PVORT0(JROF)=PVORT0(JROF)/(YDGSGEOM%GM(JROF)**2)
  ENDIF
  PSPT0L(JROF)=PSPT0L(JROF)/ YDGSGEOM%GM(JROF)
  PSPT0M(JROF)=PSPT0M(JROF)/ YDGSGEOM%GM(JROF)
  IF (.NOT.LELTRA) THEN
    PUT9  (JROF)=PUT9  (JROF)/ YDGSGEOM%GM(JROF)
    PVT9  (JROF)=PVT9  (JROF)/ YDGSGEOM%GM(JROF)
  ENDIF
  IF (.NOT.LTWOTL) THEN
    PDIVT9(JROF)=PDIVT9(JROF)/(YDGSGEOM%GM(JROF)**2)
    PSPT9L(JROF)=PSPT9L(JROF)/ YDGSGEOM%GM(JROF)
    PSPT9M(JROF)=PSPT9M(JROF)/ YDGSGEOM%GM(JROF)
  ENDIF
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG2TL',1,ZHOOK_HANDLE)
END SUBROUTINE CPG2TL
