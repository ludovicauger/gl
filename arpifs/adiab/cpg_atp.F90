SUBROUTINE CPG_ATP &
!---------------------------------------------------------------------
! - INPUT .
 &(KST,KEND,LDLDIAB,LDLADNMI,LDADVAMV,PTE,PLS,PLSAMV,&
 &PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,&
 &PRE0,PSDFI0,PSDIV0,PB1,&
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 &PTENDU,PTENDV,PB2,&
!---------------------------------------------------------------------
! - INPUT-TEST .
 &CDLOCK)

#include "tsmbkind.h"

USE YOEPHY   , ONLY : LEPHYS
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG   ,LGPL     ,LGPI     ,LSPL     ,LSPI
USE YOMNMIA  , ONLY : LACUMTND
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1Q9  ,MSLB1L9  ,MSLB1I9
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,MSLB2L1  ,MSLB2I1

#ifdef DOC
!**** *CPG_ATP* - Grid point calculations: accumulation of physics tendencies.

!     Purpose.
!     --------
!           Grid point calculations: accumulation of physics tendencies
!           for the DFI or NMI initialisation.
!           Interface for CPACTND0 + some additional memory transfers
!           for SL scheme.
!           When entering CPACTND0, PB2 must contain for each variable X:
!           * for SL2TL: X(t) + FX(t)
!           * for SL3TL or EUL: X(t-dt) + FX(t-dt)

!**   Interface.
!     ----------
!        *CALL* *CPG_ATP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        LDADVAMV  : .T. if grid-point variables (ql,qi,qa) are advected (SL).
!        PTE       : 1. or 0. according to different configurations.
!        PLS       : 0. if SL scheme, 1. if EUL scheme.
!        PLSAMV    : 1. or 0. according to "lslag" and "ladvamv".
!        PUT0      : zonal wind time t.
!        PVT0      : meridian wind time t.
!        PTT0      : temperature at time t.
!        PQT0      : humidity at time t.
!        PLT0      : liquid water at time t.
!        PIT0      : ice at time t.
!        PUT9      : zonal wind time t-dt.
!        PVT9      : meridian wind time t-dt.
!        PTT9      : temperature at time t-dt.
!        PQT9      : humidity at time t-dt.
!        PLT9      : liquid water at time t-dt.
!        PIT9      : ice at time t-dt.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PSDFI0    : vertical integral of divergence with
!                    "lrubc" and with "delta m=1" contributions
!                    for "etadot d prehyd / d eta", and with the
!                    physics of "delta m=1".
!        PSDIV0    : vertical integral of divergence without
!                   "lrubc" and "delta m=1" contributions.
!        PB1       : "SLB1"-buffer, used for interpolations in the SL scheme.

!     INPUT/OUTPUT:
!     -------------
!        PTENDU    : diabatic tendency for U-wind.
!        PTENDV    : diabatic tendency for V-wind.
!        PB2       : "SLB2" buffer.

!     INPUT-TEST:
!     -----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        K. YESSAD (AUGUST 2001) after part 6.5 of CPG.

!     Modifications.
!     --------------
!      Original : 2001-08-09
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLADNMI
LOGICAL,INTENT(IN)    :: LDADVAMV
REAL_B,INTENT(IN)     :: PTE
REAL_B,INTENT(IN)     :: PLS
REAL_B,INTENT(IN)     :: PLSAMV
REAL_B,INTENT(IN)     :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSDFI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PSDIV0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PB1(NPROMA,NFLDSLB1)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PTENDU(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTENDV(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PB2(NPROMA,NFLDSLB2)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILI1,ILL1,ILQ1,ILT1,ILU1,ILV1,ILI2,ILL2,ILQ2,ILT2,ILU2,ILV2,JLEV

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLTEND

! * LOCAL REAL ARRAYS:
REAL_B :: ZTENDT(NPROMA,NFLEVG)
REAL_B :: ZTNDPS(NPROMA)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_ATP') CALL ABOR1('CPG_ATP: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.LACUMTND) THEN

!     1.1   Fill PB2 if SL scheme.

  LLTEND=.NOT.LEPHYS
  IF (LSLAG) THEN
!   * Use PB2 etc as workspace:
    DO JLEV=1,NFLEVG
      ILU1=MSLB1U9+JLEV
      ILV1=MSLB1V9+JLEV
      ILT1=MSLB1T9+JLEV
      ILQ1=MSLB1Q9+JLEV
      ILL1=MSLB1L9+JLEV
      ILI1=MSLB1I9+JLEV
      ILU2=MSLB2U1+JLEV-1
      ILV2=MSLB2V1+JLEV-1
      ILT2=MSLB2T1+JLEV-1
      ILQ2=MSLB2Q1+JLEV-1
      ILL2=MSLB2L1+JLEV-1
      ILI2=MSLB2I1+JLEV-1
      IF (LTWOTL) THEN
        PB2(KST:KEND,ILU2)=PUT0(KST:KEND,JLEV)+PB1(KST:KEND,ILU1)
        PB2(KST:KEND,ILV2)=PVT0(KST:KEND,JLEV)+PB1(KST:KEND,ILV1)
        PB2(KST:KEND,ILT2)=PTT0(KST:KEND,JLEV)+PB1(KST:KEND,ILT1)
        PB2(KST:KEND,ILQ2)=PQT0(KST:KEND,JLEV)+PB1(KST:KEND,ILQ1)
        IF(LSPL.OR.LGPL) THEN
          IF (LDADVAMV) THEN
            PB2(KST:KEND,ILL2)=PLT0(KST:KEND,JLEV)+PB1(KST:KEND,ILL1)
          ELSE
            PB2(KST:KEND,ILL2)=PLT0(KST:KEND,JLEV)+PB2(KST:KEND,ILL2)
          ENDIF
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          IF (LDADVAMV) THEN
            PB2(KST:KEND,ILI2)=PIT0(KST:KEND,JLEV)+PB1(KST:KEND,ILI1)
          ELSE
            PB2(KST:KEND,ILI2)=PIT0(KST:KEND,JLEV)+PB2(KST:KEND,ILI2)
          ENDIF
        ENDIF
      ELSE
        PB2(KST:KEND,ILU2)=PUT9(KST:KEND,JLEV)+PB1(KST:KEND,ILU1)
        PB2(KST:KEND,ILV2)=PVT9(KST:KEND,JLEV)+PB1(KST:KEND,ILV1)
        PB2(KST:KEND,ILT2)=PTT9(KST:KEND,JLEV)+PB1(KST:KEND,ILT1)
        PB2(KST:KEND,ILQ2)=PQT9(KST:KEND,JLEV)+PB1(KST:KEND,ILQ1)
        IF(LSPL.OR.LGPL) THEN
          IF (LDADVAMV) THEN
            PB2(KST:KEND,ILL2)=PLT9(KST:KEND,JLEV)+PB1(KST:KEND,ILL1)
          ELSE
            PB2(KST:KEND,ILL2)=PLT9(KST:KEND,JLEV)+PB2(KST:KEND,ILL2)
          ENDIF
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          IF (LDADVAMV) THEN
            PB2(KST:KEND,ILI2)=PIT9(KST:KEND,JLEV)+PB1(KST:KEND,ILI1)
          ELSE
            PB2(KST:KEND,ILI2)=PIT9(KST:KEND,JLEV)+PB2(KST:KEND,ILI2)
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDIF

!     1.2   Accumulation of diabatic tendencies.

  IF (LTWOTL) THEN
    CALL CPACTND0(KST,KEND,&
     &PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1),&
     &PB2(1,MSLB2Q1),PB2(1,MSLB2L1),PB2(1,MSLB2I1),&
     &PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,&
     &PRE0,PSDFI0,PSDIV0,PTENDU,PTENDV,ZTENDT,ZTNDPS,LLTEND)
  ELSE
    CALL CPACTND0(KST,KEND,&
     &PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1),&
     &PB2(1,MSLB2Q1),PB2(1,MSLB2L1),PB2(1,MSLB2I1),&
     &PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,&
     &PRE0,PSDFI0,PSDIV0,PTENDU,PTENDV,ZTENDT,ZTNDPS,LLTEND)
  ENDIF
!         ------------------------------------------------
!         N.B. If the "spectral RT" option is switched on,
!         ZTENDT now contains the tendencies of (RT)/Rd
!         ------------------------------------------------

!     1.3   Restore old content of PB2 if SL scheme.

  IF (LSLAG) THEN
!   * Reset PB2 etc :
    DO JLEV=1,NFLEVG
      ILU2=MSLB2U1+JLEV-1
      ILV2=MSLB2V1+JLEV-1
      ILT2=MSLB2T1+JLEV-1
      ILQ2=MSLB2Q1+JLEV-1
      ILL2=MSLB2L1+JLEV-1
      ILI2=MSLB2I1+JLEV-1
      IF (LTWOTL) THEN
        PB2(KST:KEND,ILU2)=PUT0(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILV2)=PVT0(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILT2)=PTT0(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILQ2)=PQT0(KST:KEND,JLEV)*PTE*PLS
        IF(LSPL.OR.LGPL) THEN
          PB2(KST:KEND,ILL2)=PLT0(KST:KEND,JLEV)*PTE*PLSAMV
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          PB2(KST:KEND,ILI2)=PIT0(KST:KEND,JLEV)*PTE*PLSAMV
        ENDIF
      ELSE
        PB2(KST:KEND,ILU2)=PUT9(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILV2)=PVT9(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILT2)=PTT9(KST:KEND,JLEV)*PTE*PLS
        PB2(KST:KEND,ILQ2)=PQT9(KST:KEND,JLEV)*PTE*PLS
        IF(LSPL.OR.LGPL) THEN
          PB2(KST:KEND,ILL2)=PLT9(KST:KEND,JLEV)*PTE*PLSAMV
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          PB2(KST:KEND,ILI2)=PIT9(KST:KEND,JLEV)*PTE*PLSAMV
        ENDIF
      ENDIF
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG_ATP
