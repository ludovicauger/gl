SUBROUTINE GPMPFC(&
 ! --- INPUT ---------------------------------------------------------
 &LDNHSITER,KST,KEN,KFLAG,PGM,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,&
 &PSVDAUX0L,PSVDAUX0M,&
 &PUT9,PVT9,PDIVT9,PTT9L,PTT9M,PSPDT9L,PSPDT9M,PSVDT9L,PSVDT9M,&
 &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,&
 &PIT0L,PIT0M,PSVT0L,PSVT0M,&
 &PVORT9,PUT9L,PVT9L,&
 ! --- INPUT-TEST ----------------------------------------------------
 &CDLOCK)

!**** *GPMPFC* - Apply map factor to convert 
!                reduced variables -> geographical variables if kflag=0
!                or
!                geographical variables -> reduced variables if kflag=1

!     Purpose.
!     --------
!           Multiply or divide by map factor.

!**   Interface.
!     ----------
!        *CALL* *GPMPFC(...)

!        Explicit arguments :
!        --------------------

!      INPUT:
!      ------
!       LDNHSITER - .T.: iterative step in NH
!       KST       - start of work
!       KEN       - depth of work
!       KFLAG     - 0 -> multiply, 1-> divide
!       PGM       - map factor

!      INPUT/OUTPUT:
!      -------------
!       P.T0.     - timestep t
!       P.T9.     - timestep t-dt

!      INPUT-TEST:
!      -----------
!       CDLOCK    - contains the name of the current subroutine;
!                   is used to check the number of dummy arguments.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 94-01-18
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 98-01-07 by E. Holm     : spectral ozone
!      Modified 02-07-02 by C. Fischer  : rename NHS variables T0/T9
!      Modified 01-09-30 by P.Smolikova : variable d4 in NH
!      Modified 02-11-13 by K. YESSAD   : some cleanings + improve vectorization
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LVOR     ,&
            &LGRAQ    ,LUVDER   ,LSPO3    ,LSPL     ,LSPI
USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN   ,LVSLWBC
USE YOMDYNA  , ONLY : NVDVAR

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
LOGICAL,INTENT(IN) :: LDNHSITER
INTEGER_M,INTENT(IN) :: KST
INTEGER_M,INTENT(IN) :: KFLAG
INTEGER_M,INTENT(IN) :: KEN
REAL_B,INTENT(IN) :: PGM(NPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PUT0  (NPROMA,NFLEVG),PUT9  (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVT0  (NPROMA,NFLEVG),PVT9  (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PDIVT0(NPROMA,NFLEVG),PDIVT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTT0L (NPROMA,NFLEVG),PTT9L (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PTT0M (NPROMA,NFLEVG),PTT9M (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVORT0(NPROMA,NFLEVG),PVORT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PUT0L (NPROMA,NFLEVG),PUT9L (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVT0L (NPROMA,NFLEVG),PVT9L (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PQT0L (NPROMA,NFLEVG),PQT0M (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PO3T0L(NPROMA,NFLEVG),PO3T0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PLT0L (NPROMA,NFLEVG),PLT0M (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PIT0L (NPROMA,NFLEVG),PIT0M (NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSPDT0L(NPROMA,NFLEVG),PSPDT9L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSVDT0L(NPROMA,NFLEVG),PSVDT9L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSPDT0M(NPROMA,NFLEVG),PSPDT9M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSVDT0M(NPROMA,NFLEVG),PSVDT9M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSVDAUX0L(NPROMA,NFLEVG),PSVDAUX0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSVT0L(NPROMA,NFLEVG,NFPASS),PSVT0M(NPROMA,NFLEVG,NFPASS)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZGM(NPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JVAR

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPMPFC') CALL ABOR1('GPMPFC: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1. APPLY MAP FACTOR.
!           -----------------

IF(KFLAG == 0) THEN
  ZGM(KST:KEN) = PGM(KST:KEN)
ELSEIF(KFLAG == 1) THEN
  ZGM(KST:KEN) = _ONE_/PGM(KST:KEN)
ELSE
  CALL ABOR1('GPMPFC: ILLEGAL KFLAG')
ENDIF

DO JLEV=1,NFLEVG
  PUT0  (KST:KEN,JLEV) = PUT0  (KST:KEN,JLEV)      * ZGM(KST:KEN)
  PVT0  (KST:KEN,JLEV) = PVT0  (KST:KEN,JLEV)      * ZGM(KST:KEN)
  PDIVT0(KST:KEN,JLEV) = PDIVT0(KST:KEN,JLEV)      *(ZGM(KST:KEN)**2)
  PTT0L (KST:KEN,JLEV) = PTT0L (KST:KEN,JLEV)      * ZGM(KST:KEN)
  PTT0M (KST:KEN,JLEV) = PTT0M (KST:KEN,JLEV)      * ZGM(KST:KEN)
  IF (.NOT.LDNHSITER) THEN
    PUT9  (KST:KEN,JLEV) = PUT9  (KST:KEN,JLEV)      * ZGM(KST:KEN)
    PVT9  (KST:KEN,JLEV) = PVT9  (KST:KEN,JLEV)      * ZGM(KST:KEN)
  ENDIF
  IF (.NOT.LTWOTL.AND..NOT.LDNHSITER) THEN
    PDIVT9(KST:KEN,JLEV) = PDIVT9(KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
    PTT9L (KST:KEN,JLEV) = PTT9L (KST:KEN,JLEV)   * ZGM(KST:KEN)
    PTT9M (KST:KEN,JLEV) = PTT9M (KST:KEN,JLEV)   * ZGM(KST:KEN)
  ENDIF
  IF(LUVDER) THEN
    PUT0L (KST:KEN,JLEV) = PUT0L (KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
    PVT0L (KST:KEN,JLEV) = PVT0L (KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
    IF ((.NOT.LTWOTL).AND.LVSLWBC.AND..NOT.LDNHSITER) THEN
      PUT9L(KST:KEN,JLEV) = PUT9L(KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
      PVT9L(KST:KEN,JLEV) = PVT9L(KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
    ENDIF
  ENDIF
  IF(LVOR) THEN
    PVORT0(KST:KEN,JLEV) = PVORT0(KST:KEN,JLEV)   *(ZGM(KST:KEN)**2)
    IF ((.NOT.LTWOTL).AND.LVSLWBC.AND..NOT.LDNHSITER) THEN
      PVORT9(KST:KEN,JLEV) = PVORT9(KST:KEN,JLEV) *(ZGM(KST:KEN)**2)
    ENDIF
  ENDIF
  IF(LGRAQ) THEN
    PQT0L (KST:KEN,JLEV) = PQT0L (KST:KEN,JLEV)   * ZGM(KST:KEN)
    PQT0M (KST:KEN,JLEV) = PQT0M (KST:KEN,JLEV)   * ZGM(KST:KEN)
  ENDIF
  IF(LSPO3) THEN
    PO3T0L(KST:KEN,JLEV) = PO3T0L(KST:KEN,JLEV)   * ZGM(KST:KEN)
    PO3T0M(KST:KEN,JLEV) = PO3T0M(KST:KEN,JLEV)   * ZGM(KST:KEN)
  ENDIF
  IF(LSPL.AND.LGRAQ) THEN
    PLT0L (KST:KEN,JLEV) = PLT0L (KST:KEN,JLEV)   * ZGM(KST:KEN)
    PLT0M (KST:KEN,JLEV) = PLT0M (KST:KEN,JLEV)   * ZGM(KST:KEN)
  ENDIF
  IF(LSPI.AND.LGRAQ) THEN
    PIT0L (KST:KEN,JLEV) = PIT0L (KST:KEN,JLEV)   * ZGM(KST:KEN)
    PIT0M (KST:KEN,JLEV) = PIT0M (KST:KEN,JLEV)   * ZGM(KST:KEN)
  ENDIF
  IF(LNHDYN) THEN
    PSPDT0L(KST:KEN,JLEV) = PSPDT0L(KST:KEN,JLEV)   * ZGM(KST:KEN)
    PSVDT0L(KST:KEN,JLEV) = PSVDT0L(KST:KEN,JLEV)   * ZGM(KST:KEN)
    PSPDT0M(KST:KEN,JLEV) = PSPDT0M(KST:KEN,JLEV)   * ZGM(KST:KEN)
    PSVDT0M(KST:KEN,JLEV) = PSVDT0M(KST:KEN,JLEV)   * ZGM(KST:KEN)
    IF (NVDVAR == 4) THEN
      PSVDAUX0L(KST:KEN,JLEV)=PSVDAUX0L(KST:KEN,JLEV)*ZGM(KST:KEN)
      PSVDAUX0M(KST:KEN,JLEV)=PSVDAUX0M(KST:KEN,JLEV)*ZGM(KST:KEN)
    ENDIF
    IF (.NOT.LTWOTL.AND..NOT.LDNHSITER) THEN
      PSPDT9L(KST:KEN,JLEV) = PSPDT9L(KST:KEN,JLEV) * ZGM(KST:KEN)
      PSPDT9M(KST:KEN,JLEV) = PSPDT9M(KST:KEN,JLEV) * ZGM(KST:KEN)
      PSVDT9L(KST:KEN,JLEV) = PSVDT9L(KST:KEN,JLEV) * ZGM(KST:KEN)
      PSVDT9M(KST:KEN,JLEV) = PSVDT9M(KST:KEN,JLEV) * ZGM(KST:KEN)
    ENDIF
  ENDIF
ENDDO

DO JVAR=1,NFPASS
  DO JLEV=1,NFLEVG
    PSVT0L(KST:KEN,JLEV,JVAR) = PSVT0L(KST:KEN,JLEV,JVAR) * ZGM(KST:KEN)
    PSVT0M(KST:KEN,JLEV,JVAR) = PSVT0M(KST:KEN,JLEV,JVAR) * ZGM(KST:KEN)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPMPFC
