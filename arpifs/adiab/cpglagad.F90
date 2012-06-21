SUBROUTINE CPGLAGAD (CDCONF,KNUMB,KSTGLO,KNUMBE,KSLB2,PB2,&
 &PGM,&
 &PUT1,PVT1,PTT1,PQT1,PO3T1,PSVT1,&
 &PSPT1,PSPD1,PSVD1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,LSPO3
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD  ,LPC_NOTR, LPC_FULL
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET   ,NSTTYP
USE YOMSC2   , ONLY : NFLDSLB2
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2SV1 ,MSLB2PD1 ,MSLB2VD1 ,MSLB2SP1 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,&
            &MSLB2PDSI,MSLB2VDSI

#ifdef DOC
!**** *CPGLAGAD* - Grid point calculations lagged part.adjoint.

!     Purpose.
!     --------
!           Grid point calculations lagged part.AD

!**   Interface.
!     ----------
!        *CALL* *CPGLAGAD(...)*

!        Explicit arguments :
!        --------------------

!        Remark: KSLB2, KNUMBE and KSTGLO are currently not used.

!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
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
!        Called by GP_MODEL_AD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-08
!      L.Isaksen: 96-02-20 Message Passing option added
!      J.F. Mahfouf: 97-02-24 Call to E.C.M.W.F. linear physics
!      E.Holm   : 98-01-14 Ozone included
!      C.Temperton: 99-10-19 Adjoint of semi-Lagrangian
!      M.Charron: 98-11-24 Nonhydrostatic dynamics
!      C. Fischer: 00-02-04 add dummy KNUMBE
!      Y.Tremolet: 00-08-15 use module TRAJECTORY
!      G. Mozdzynski: 00-07-06 take out lapinead for reproducibility
!      C.Fischer: 00-11-14 interface of PB2 in NHS iter step
!      R. El Khatib : 01-08-07 Pruning options
!      03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * DUMMY:
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSTGLO
INTEGER_M :: KSLB2
CHARACTER*1 CDCONF
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PGM  (NPROMA)
REAL_B :: PUT1 (NPROMA,NFLEVG)
REAL_B :: PVT1 (NPROMA,NFLEVG)
REAL_B :: PTT1 (NPROMA,NFLEVG)
REAL_B :: PQT1 (NPROMA,NFLEVG)
REAL_B :: PO3T1(NPROMA,NFLEVG)
REAL_B :: PSVT1(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1(NPROMA)
REAL_B :: PSPD1(NPROMA,NFLEVG)
REAL_B :: PSVD1(NPROMA,NFLEVG)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IEND, ILEV, IST, JLEV, JROF, JVAR

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLNHSITER, LLNHSFIRST, LLFULLIMP, LLNOTR, LLPC_FULL_C

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

IST   = 1
IEND  = KNUMB

LLFULLIMP = .FALSE.

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &LLNOTR.AND.(CDCONF == 'S')


!------------------------------------------------------------------------

!*       5.5  DIVIDE BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-_ONE_) < EPSILON(_ONE_)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
      PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PB2(JROF,MSLB2U1+ILEV) = PB2(JROF,MSLB2U1+ILEV)+PUT1(JROF,JLEV)
      PB2(JROF,MSLB2V1+ILEV) = PB2(JROF,MSLB2V1+ILEV)+PVT1(JROF,JLEV)
      PB2(JROF,MSLB2T1+ILEV) = PB2(JROF,MSLB2T1+ILEV)+PTT1(JROF,JLEV)
      PB2(JROF,MSLB2Q1+ILEV) = PB2(JROF,MSLB2Q1+ILEV)+PQT1(JROF,JLEV)
      IF (LGPO3.OR.LSPO3) THEN
        PB2(JROF,MSLB2O31+ILEV) = PB2(JROF,MSLB2O31+ILEV)+PO3T1(JROF,JLEV)
      ENDIF
      IF(LNHDYN) THEN
        PB2(JROF,MSLB2PD1+ILEV) = PB2(JROF,MSLB2PD1+ILEV) +PSPD1(JROF,JLEV)
        PB2(JROF,MSLB2PDSI+ILEV)= PB2(JROF,MSLB2PDSI+ILEV)+PSPD1(JROF,JLEV)
        PB2(JROF,MSLB2VD1+ILEV) = PB2(JROF,MSLB2VD1+ILEV) +PSVD1(JROF,JLEV)
        PB2(JROF,MSLB2VDSI+ILEV)= PB2(JROF,MSLB2VDSI+ILEV)+PSVD1(JROF,JLEV)
      ENDIF
      PB2(JROF,MSLB2USI+ILEV) = PB2(JROF,MSLB2USI+ILEV)+PUT1(JROF,JLEV)
      PB2(JROF,MSLB2VSI+ILEV) = PB2(JROF,MSLB2VSI+ILEV)+PVT1(JROF,JLEV)
      PB2(JROF,MSLB2TSI+ILEV) = PB2(JROF,MSLB2TSI+ILEV)+PTT1(JROF,JLEV)
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    PB2(JROF,MSLB2SP1)  = PB2(JROF,MSLB2SP1) +PSPT1(JROF)
    PB2(JROF,MSLB2SPSI) = PB2(JROF,MSLB2SPSI)+PSPT1(JROF)
  ENDDO
  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      ILEV = NFLEVG*(JVAR-1)+JLEV-1
      DO JROF=IST,IEND
        PB2(JROF,MSLB2SV1+ILEV) = PB2(JROF,MSLB2SV1+ILEV)+&
         &PSVT1(JROF,JLEV,JVAR)
      ENDDO
    ENDDO
  ENDDO

ENDIF


!*       1.5  DYNAMICS (provisional ?) for non-hydrostatic iteration

IF(LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PB2(JROF,MSLB2PD1+ILEV) = PB2(JROF,MSLB2PD1+ILEV)+PSPD1(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGLAGAD
