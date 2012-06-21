SUBROUTINE CPGLAGTL (CDCONF,KNUMB,KSTGLO,KNUMBE,&
 &KASLB1,KSLB2,PB2,&
 &PGM,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PSVT1,PSPT1,PSPD1,PSVD1,&
 &PFORCEU,PFORCEV,PFORCET,PFORCEQ)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,LSPO3
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD  ,LPC_NOTR , LPC_FULL
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET   ,NSTTYP
USE YOMSC2   , ONLY : NFLDSLB2
USE PTRSLB2  , ONLY :  MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2SV1 ,MSLB2PD1 ,MSLB2VD1 ,MSLB2SP1 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,&
            &MSLB2PDSI,MSLB2VDSI

#ifdef DOC
!**** *CPGLAGTL* - Grid point calculations lagged part.Tan. linear.

!     Purpose.
!     --------
!           Grid point calculations lagged part.TL

!**   Interface.
!     ----------
!        *CALL* *CPGLAGTL(...)*

!        Explicit arguments :
!        --------------------

!        Remark: KSLB2, KASLB1, KSTGLO, KNUMBE, PFORCE[X] are currently not used

!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
!        KASLB1    : first dimension of SL1 buffer
!        PGM       : map factor      (input)
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PTT1      : T at time t+dt
!        PQT1      : Q at time t+dt
!        PO3T1     : ozone at time t+dt
!        PSVT1     : passiv scalar var at time t+dt
!        PSPT1     : surface pressure variable at time t+dt
!        PSPD1     : pressure departure in nh at time t+dt
!        PSVD1     : pseudo vertical divergence in nh at time t+dt

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-08
!      L.Isaksen: 96-02-02 Message Passing option added
!      J.F. Mahfouf: 97-02-24 Call to E.C.M.W.F. linear physics
!      E.Holm   : 98-01-14 Ozone included
!      M. Charron   : 98-09-22 NH variables
!      C. Fischer: 00-02-04 add dummy KNUMBE
!      C.Temperton: 99-07-19 Tangent-linear of semi-Lagrangian scheme
!      Y.Tremolet: 00-08-15 use module TRAJECTORY
!      C.Fischer: 00-11-14 interface of PB2 in NHS iter step
!      R. El Khatib : 01-08-07 Pruning options
!      03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * DUMMY:
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSLB2
INTEGER_M :: KSTGLO
INTEGER_M :: KASLB1
CHARACTER*1 CDCONF
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PGM    (NPROMA)
REAL_B :: PUT1 (NPROMA,NFLEVG)
REAL_B :: PVT1 (NPROMA,NFLEVG)
REAL_B :: PTT1 (NPROMA,NFLEVG)
REAL_B :: PQT1 (NPROMA,NFLEVG)
REAL_B :: PO3T1(NPROMA,NFLEVG)
REAL_B :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1(NPROMA)
REAL_B :: PSPD1(NPROMA,NFLEVG)
REAL_B :: PSVD1(NPROMA,NFLEVG)
REAL_B :: PFORCEU(NPROMA,NFLEVG)
REAL_B :: PFORCEV(NPROMA,NFLEVG)
REAL_B :: PFORCET(NPROMA,NFLEVG)
REAL_B :: PFORCEQ(NPROMA,NFLEVG)


! * LOCAL INTEGER SCALARS:
INTEGER_M :: IEND, ILEV, IST, JLEV, JROF, JVAR

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLNHSITER, LLFULLIMP, LLNOTR, LLPC_FULL_C

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

IST   = 1
IEND  = KNUMB


LLFULLIMP=.FALSE.

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &LLNOTR.AND.(CDCONF == 'S')


!*       1.5  DYNAMICS (provisional ?) for non-hydrostatic iteration

IF(LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PUT1(JROF,JLEV)=PB2(JROF,MSLB2U1+ILEV)+PB2(JROF,MSLB2USI+ILEV)
      PVT1(JROF,JLEV)=PB2(JROF,MSLB2V1+ILEV)+PB2(JROF,MSLB2VSI+ILEV)
      PTT1(JROF,JLEV)=PB2(JROF,MSLB2T1+ILEV)+PB2(JROF,MSLB2TSI+ILEV)
      PQT1(JROF,JLEV)=PB2(JROF,MSLB2Q1+ILEV)
      IF (LGPO3.OR.LSPO3) THEN
        PO3T1(JROF,JLEV)=PB2(JROF,MSLB2O31+ILEV)
      ENDIF
      IF(LNHDYN) THEN
        PSPD1(JROF,JLEV)=PB2(JROF,MSLB2PD1+ILEV)+&
         &PB2(JROF,MSLB2PDSI+ILEV)
        PSVD1(JROF,JLEV)=PB2(JROF,MSLB2VD1+ILEV)+&
         &PB2(JROF,MSLB2VDSI+ILEV)
      ENDIF
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    PSPT1(JROF)=PB2(JROF,MSLB2SP1)+PB2(JROF,MSLB2SPSI)
  ENDDO
  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      ILEV = NFLEVG*(JVAR-1)+JLEV-1
      DO JROF=IST,IEND
        PSVT1(JROF,JLEV,JVAR)=PB2(JROF,MSLB2SV1+ILEV)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!*       5.5  DIVIDE BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-_ONE_) < EPSILON(_ONE_)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
      PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGLAGTL
