SUBROUTINE CPGLAGTL (CDCONF,KNUMB,KSTGLO,KNUMBE,&
 & PB2,&
 & PGM,&
 & PGMV,PGMVS,PGFL,&
 & PGMVT1,PGMVT1S,PGFLT1)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD  ,LPC_NOTR , LPC_FULL,LFULLIMP
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET   ,NSTTYP
USE YOMSC2   , ONLY : NFLDSLB2
USE PTRSLB2  , ONLY :   &
 & MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,&
 & MSLB2PDSI,MSLB2VDSI  
USE YOMGMV    , ONLY : YT1,NDIMGMV,NDIMGMVS
USE YOM_YGFL , ONLY : YGFL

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

!        CDCONF    : configuration of work
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
!        PB2       : "SLB2" second buffer.
!        PGM       : mapping factor.
!        PGMV      : "t-dt" and "t" GMV upper air variables.
!        PGMVS     : "t-dt" and "t" GMV surface variables.
!        PGFL      : "t-dt" and "t" GFL variables.
!        PGMVT1    : "t+dt" GMV upper air variables.
!        PGMVT1S   : "t+dt" GMV surface variables.
!        PGFLT1    : "t+dt" GFL variables.

!        CDLOCK    : to control the number of dummy arguments.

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
INTEGER(KIND=JPIM)               :: KNUMBE ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)                  :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) ! Argument NOT used
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILEV, IST, JLEV, JROF

LOGICAL :: LLNHSITER, LLNOTR, LLPC_FULL_C, LLLSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gptf1.intfb.h"

!     ------------------------------------------------------------------

!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.1   INITIAL COMPUTATIONS

IF (LHOOK) CALL DR_HOOK('CPGLAGTL',0,ZHOOK_HANDLE)
IST   = 1
IEND  = KNUMB

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.LLNOTR.AND.(CDCONF == 'S')
IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

!*       1.5  DYNAMICS (provisional ?) for non-hydrostatic iteration

IF(LLNHSITER) THEN

! NOT NEEDED ANY LONGER/GFL
!!$  DO JLEV=1,NFLEVG
!!$    ILEV = JLEV-1
!!$    DO JROF=IST,IEND
!!$      PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
!!$    ENDDO
!!$  ENDDO

ENDIF

!*    4.    TIME FILTER (PART 1).
!           ---------------------

! switch off time filter at T if NHS iteratixon is on

IF(.NOT.(LFULLIMP.AND.CDCONF == 'T').AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  IF (.NOT.LLNHSITER ) THEN
    CALL GPTF1(IST,IEND,LLLSTEP,&
     & PGMV,PGMVS,PGFL,&
     & 'GPTF1')  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILEV = JLEV-1
    DO JROF=IST,IEND
      PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)+PB2(JROF,MSLB2USI+ILEV)
      PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)+PB2(JROF,MSLB2VSI+ILEV)
      PGMVT1(JROF,JLEV,YT1%MT)=PGMVT1(JROF,JLEV,YT1%MT)+PB2(JROF,MSLB2TSI+ILEV)
      IF(LNHDYN) THEN
        PGMVT1(JROF,JLEV,YT1%MSPD)=PGMVT1(JROF,JLEV,YT1%MSPD)+&
         & PB2(JROF,MSLB2PDSI+ILEV)  
        PGMVT1(JROF,JLEV,YT1%MSVD)=PGMVT1(JROF,JLEV,YT1%MSVD)+&
         & PB2(JROF,MSLB2VDSI+ILEV)  
      ENDIF
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    PGMVT1S(JROF,YT1%MSP)=PGMVT1S(JROF,YT1%MSP)+PB2(JROF,MSLB2SPSI)
  ENDDO
ENDIF

!*       5.5  DIVIDE BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-1.0_JPRB) < EPSILON(1.0_JPRB)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PGMVT1(JROF,JLEV,YT1%MU) = PGMVT1(JROF,JLEV,YT1%MU)/PGM(JROF)
      PGMVT1(JROF,JLEV,YT1%MV) = PGMVT1(JROF,JLEV,YT1%MV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGLAGTL',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAGTL
