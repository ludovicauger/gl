SUBROUTINE CPGLAG(KCURRENT_ITER,CDCONF,&
 & KNUMB,KSTGLO,KNUMBE,&
 & PGMV,PGMVS,&
 & PGM,&
 & PB2,PB2AUX,PGFLT1,&
 & PGMVT1,&
 & PGMVT1S,&
 & PGFL,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   
USE YOMCT0   , ONLY : LSLAG    ,LPC_OLD   ,LPC_NOTR, LPC_FULL,LFULLIMP,&
 & LNHDYN  
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NSITER   ,TSTEP    ,TDT      
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMAUX   , ONLY : MSLB2VDAUX1, NFLDSLB2AUX
USE YOMGEM   , ONLY : RSTRET   ,NSTTYP
USE YOM_YGFL , ONLY : YGFL
USE PTRSLB2  , ONLY : &
 & MSLB2Y1  ,&
 & MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
 & MSLB2PDSI,MSLB2VDSI,MSLB2SPSI,&
 & MSLB2PCU1, MSLB2PCV1, MSLB2PCT1 ,&
 & MSLB2PCPD1, MSLB2PCVD1, MSLB2PCSP1  
USE YOMGMV    , ONLY : YT0,YT1,NDIMGMV,NDIMGMVS

#ifdef DOC
!**** *CPGLAG* - Grid point calculations - lagged part.

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPGLAG*

!        Explicit arguments :
!        --------------------

!        KCURRENT_ITER : current iteration for the PC scheme.
!        CDCONF        : configuration of work
!        KNUMB         : number of elements of arrays for which computations
!                        are performed (used in message passing version)
!        KSTGLO        : global offset (used in message passing version)
!        KNUMBE        : number of elements of arrays for which buffer write/read
!                        are performed (used in message passing version)
!        PGMV          : "t-dt" and "t" GMV upper air variables.
!        PGMVS         : "t-dt" and "t" GMV surface variables.
!        PGM           : mapping factor.
!        PB2           : "SLB2" second buffer.
!        PB2AUX        : auxiliary "SLB2" buffer.
!        PGFLT1        : "t+dt" GFL variables.
!        PGMVT1        : "t+dt" GMV upper air variables.
!        PGMVT1S       : "t+dt" GMV surface variables.
!        PGFL          : "t-dt" and "t" GFL variables.

!        CDLOCK        : to control the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      D. Giard : 92-05-22  adaptation of NNMI to semi-lag. scheme
!      D.Dent   : 92-06-25  Remove event logic
!      D. Giard : 92-10-30  CDCONF='M' for total tendencies (NNMI)
!      D. Giard : 92-11-26  accumulation of diab. tend. for lagged physics
!      D. Giard : 92-12-23  correction of CDCONF='M' (time-step)
!      K. Yessad: 18/12/1992. Non interpolating vertical semi-lag scheme.
!      M. Hamrud: 93-02-15 "post-physics" moved to POSTPHY
!      D. Giard : 93-04-08  time-step for dynamical tendencies
!      D. Giard : 93-05-17  LLADNMI
!      D. Giard : 93-05-24  ACUMTND2 --> CPACTND2
!      M. Deque : 93-05-27 subgrid surface temperature and fluxes
!      M. Hamrud/P. Viterbo :93-10-05 New ECMFW surface scheme
!      Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!      Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!      M.Hamrud : 94-01-31 Memory savings (pass some local arrays to
!                          LAPINE for use as work space)
!      Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!      M. Deque : 94-09-05 Aerosols and thermal roughness
!      C. Temperton: 94-05-12 : Spectral RT option
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!      Modified 95-01-18 by M.Hamrud (cleaning and splitting)
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 95-06-06 by D. Giard : time-step for semi-lag. tendencies
!      Modified 95-10-18 by J.F. Mahfouf : storage of the trajectory t-dt
!      Modified 95-08-25 by T. Stockdale: accumulation of fluxes for coupling
!      Modified OCT 1995 by K. YESSAD:
!        - Update dummy arguments of LAPINE for accurate 2TL SL scheme.
!      Modified 96-02-20 by MPP Group  : Adapted for Message Passing
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 96-06-01 by M. Janousek and R. Bubnova: SL non-hydrostatic
!      Modified 96-05-29 by D. Giard : CDCONF='X' for initial fluxes
!      Modified 97-05-29 by M. Deque : Frozen FMR                   
!      Modified 97-06-13 by J. Bidlot : add wave specific fields
!      Modified 98-01-08 by E. Holm : Included ozone in Eulerian model
!      Modified 98-05-27 by E. Holm : Reorder ozone in calls to LAPINE and CALLPAR
!      Modified 98-07-31 by K. YESSAD: cleaning
!      Modified 98-09-01 by N. Wedi: split physics in semi-lagrangian mode
!      Modified 98-10-21 by Z. Bencetic Klaic: control on NTOZ1D
!        - removal of options requiring an anterior point in the 2TLSL
!      Modified 98-12-04 by K. YESSAD: option 'lradvtoro'.
!      Modified 99-03-26 by J. Teixeira: Surface tiling
!      Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!      Modified 99-09-21 by D.SALMOND : 'On demand' Semi-Lagrangian Comms
!      Modified 00-02-11 by C. Temperton: added KVSEP
!      Modified 00-03-06 by A.Beljaars: PP of TTRC,TSRC,STRC,SSRC,ES,SMLT,10FG,LSFP
!      Modified 00-05-15 by C.Jakob: New surface DDH
!      Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!      Modified 00-10-03 by C.Fischer: interface of PB2 in NHS iter step
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 01-08-07 by R. El Khatib - Pruning options
!      03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!      Modified 02-09-30 by P. Smolikova - variable d4 in NH
!      Modified 03-07-17 by C. Fischer - psvd1aux goes into pgmvt1(yt1%msvdaux)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KCURRENT_ITER 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMBE 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2AUX(NPROMA,NFLDSLB2AUX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IENDC, IPCT, IST, ISTC, JLEV, JROF

LOGICAL :: LLADNMI, LLNHSFIRST, LLNHSITER, LLNOTR, LLPC_FULL_C
LOGICAL :: LLLSTEP

REAL(KIND=JPRB) :: ZDT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "estrcpl.intfb.h"
#include "gpendtr.intfb.h"
#include "gptf1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPGLAG',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPGLAG') CALL ABOR1('CPGLAG: BAD NUMBER OF ARGUMENTS!')

!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.1   INITIAL COMPUTATIONS

IPCT = 1

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LLNOTR.AND.NSITER > 0.AND.KCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(KCURRENT_ITER >= 1).AND.LLNOTR.AND.(CDCONF == 'S')

! Adiabatic NNMI iteration
LLADNMI = CDCONF == 'E' .OR. CDCONF == 'F'
IF (LLADNMI) THEN
  ZDT = TSTEP
ELSE
  ZDT= TDT
ENDIF

IF(NSTEP < NSTOP2 .AND. .NOT. LLADNMI) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMBE

!*    4.    TIME FILTER (PART 1).
!           ---------------------

! switch off time filter at T if NHS iteratixon is on

IF(.NOT.(LFULLIMP.AND.CDCONF == 'T').AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  IF (.NOT.LLNHSITER .AND. .NOT. LLADNMI) THEN
    CALL GPTF1(IST,IEND,LLLSTEP,&
     & PGMV,PGMVS,PGFL,&
     & 'GPTF1')  
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

IF(LLNHSITER) THEN

  IF( LPC_OLD.AND.LNHDYN)THEN

!this should not be needed any longer
!!$    DO JLEV=1,NFLEVG
!!$      ILEV = JLEV-1
!!$      DO JROF=IST,IEND
!!$        PSPD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV)
!!$      ENDDO
!!$    ENDDO

  ELSEIF( LPC_NOTR )THEN
    ! Nothing needs to done any longer

  ENDIF

ELSE

  CALL GPENDTR(CDCONF,&
   & IST,IEND,LLADNMI,ZDT,&
   & PGFLT1,&
   & PB2AUX(1,MSLB2VDAUX1),&
   & PGMV(1,1,YT0%MU) ,PGMV(1,1,YT0%MV)  ,PGMV(1,1,YT0%MT),&
   & PGMVS(1,YT0%MSP),&
   & PB2(1,MSLB2USI) ,PB2(1,MSLB2VSI) ,PB2(1,MSLB2TSI),&
   & PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI),PB2(1,MSLB2VDSI),&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1(1,1,YT1%MSVDAUX),PGMVT1S(1,YT1%MSP),PGFL,&
   & 'GPENDTR')  

ENDIF

!*       5.2   WRITE OUT NON-HYDROSTATIC STRANGER Y

IF (LLNHSFIRST.AND.LSLAG) THEN
  CALL ESTRCPL(IST,IEND,ISTC,IENDC,KSTGLO,IPCT,PB2(1,MSLB2Y1),&
   & PB2(1,MSLB2PCU1),PB2(1,MSLB2PCV1),PB2(1,MSLB2PCT1),&
   & PB2(1,MSLB2PCPD1),PB2(1,MSLB2PCVD1),PB2(1,MSLB2PCSP1) )  
ENDIF

!*       5.6  DIVIDE U AND V BY MAP FACTOR

IF(.NOT.(ABS(RSTRET-1.0_JPRB) < EPSILON(1.0_JPRB)*100._JPRB .AND. NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PGMVT1(JROF,JLEV,YT1%MU) = PGMVT1(JROF,JLEV,YT1%MU)/PGM(JROF)
      PGMVT1(JROF,JLEV,YT1%MV) = PGMVT1(JROF,JLEV,YT1%MV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAG
