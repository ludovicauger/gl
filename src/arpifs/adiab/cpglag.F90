#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPGLAG(CDCONF,KNUMB,KNUMG,KBL,&
 & YDGSGEOM,YDOROG,&
 & PGMV,PGMVS,&
 & PB2,PGFLT1,PGMVT1,PGMVT1S,PGFL,&
 & PGMVTNDSL,PGFLTNDSL)

!**** *CPGLAG* - Grid point calculations - lagged part.

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPGLAG*

!        Explicit arguments :
!        --------------------

!        CDCONF        : configuration of work
!        KNUMB         : number of elements of arrays for which computations
!                        are performed (used in message passing version)
!        PGMV          : "t-dt" and "t" GMV upper air variables.
!        PGMVS         : "t-dt" and "t" GMV surface variables.
!        PGM           : mapping factor.
!        POROG         : surface orography.
!        POROGL,POROGM : grad'(surface orography).
!        PB2           : "SLB2" second buffer.
!        PGFLT1        : "t+dt" GFL variables.
!        PGMVT1        : "t+dt" GMV upper air variables.
!        PGMVT1S       : "t+dt" GMV surface variables.
!        PGFL          : "t-dt" and "t" GFL variables.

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
!      Mats Hamrud  *ECMWF*
!      Original : 92-02-01

! Modifications
! -------------
!   03-2002 J.Vivoda PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 02-09-30 by P. Smolikova - variable d4 in NH
!   Modified 03-07-17 by C. Fischer - psvd1aux goes into pgmvt1(yt1%msvdaux)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   N. Wedi and K. Yessad (Nov 2007): ND4SYS to improve NH model stability.
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   K. Yessad (Dec 2009): prune lpc_old.
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TOROG
!   F. Voitus (Feb 2012): introduce ddh diagnostic for semi-lagrangian advection
!   K. Yessad (Oct 2011): in-line GPENDTR
!   F. Vana   19-03-2012: storing t+dt trajectories of T and q
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,MSLB2VDSI,MSLB2SPSI
USE YOMCT0   , ONLY : LSLAG    ,LPC_FULL ,LNHDYN   ,LTWOTL   ,LSPRT
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFTHER   
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS
USE YOMDYN   , ONLY : TSTEP    ,TDT      ,NSITER   ,NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMGMV   , ONLY : YT9      ,YT0      ,YT1      ,NDIMGMV  ,NDIMGMVS
USE YOM_YGFL , ONLY : YGFL     ,YQ, YL, YI, YR, YS, YG
USE YOMGC    , ONLY : TGSGEOM  ,TOROG
USE YOMCST   , ONLY : RD
USE YOMLDDH  , ONLY : LRSLDDH
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOMTRAJ  , ONLY : LTRAJSAVE, LTRAJSLAG
USE TRAJ_SEMILAG_MOD, ONLY : ADD_TRAJ_SLAG

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMG
INTEGER(KIND=JPIM),INTENT(IN)    :: KBL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDSL(NPROMA,NFLEVG,2+NFTHER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDSL(NPROMA,NFLEVG,YGFL%NUMFLDS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IST, JLEV, JROF, ISTGLO

LOGICAL :: LLADNMI
LOGICAL :: LLLSTEP
LOGICAL :: LLSTR

REAL(KIND=JPRB) :: ZDT,ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB),ALLOCATABLE :: ZOROGL_SR(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZOROGM_SR(:)

REAL(KIND=JPRB) :: ZGMVNHXT1B(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZR1(NPROMA,NFLEVG),ZR0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRD_R

!     ------------------------------------------------------------------

#include "gnhx.intfb.h"
#include "gprcp.intfb.h"
#include "gptf1.intfb.h"
#include "cpdyddhlag.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPGLAG',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.1   INITIAL COMPUTATIONS

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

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
ISTGLO= KNUMG

!     ------------------------------------------------------------------

!*    3.    ADD d4 EQN NON ADVECTIVE TENDENCIES OF 'NHX'
!           --------------------------------------------

IF (LNHDYN .AND. LSLAG .AND. NVDVAR==4 .AND. ND4SYS==2 .AND. &
 & NCURRENT_ITER==NSITER) THEN

  ALLOCATE(ZOROGL_SR(NPROMA))
  ALLOCATE(ZOROGM_SR(NPROMA))

  ZOROGL_SR(IST:IEND)=PGM(IST:IEND)*POROGL(IST:IEND)
  ZOROGM_SR(IST:IEND)=PGM(IST:IEND)*POROGM(IST:IEND)

  ! * Compute a diagnostic value of NHX(t+dt) via GNHX.
  CALL GNHX( &
   ! --- INPUT -------------------------------------------------
   & NPROMA,IST,IEND,POROG,ZOROGL_SR,ZOROGM_SR, &
   & PGMVT1S(1,YT1%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM), &
   & PGMVT1(1,1,YT1%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM), &
   & PGFLT1(1,1,YQ%MP1),PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM), &
   & PGFLT1(1,1,YL%MP1),PGFL(1,1,YL%MPL),PGFL(1,1,YL%MPM), &
   & PGFLT1(1,1,YI%MP1),PGFL(1,1,YI%MPL),PGFL(1,1,YI%MPM), &
   & PGFLT1(1,1,YR%MP1),PGFLT1(1,1,YS%MP1),PGFLT1(1,1,YG%MP1), &
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MSPD), &
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM), &
   ! --- OUTPUT ------------------------------------------------
   & ZGMVNHXT1B)

  DEALLOCATE(ZOROGL_SR)
  DEALLOCATE(ZOROGM_SR)

  ! * Add non advective tendencies of NHX to the RHS of NHX and d4 eqns.
  PGMVT1(IST:IEND,1:NFLEVG,YT1%MNHX) = ZGMVNHXT1B(IST:IEND,1:NFLEVG)
  IF (LTWOTL) THEN
    IF( NSITER == 0 ) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD) + &
       & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT0%MNHX)
    ELSE
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD) + &
       & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX)
    ENDIF
  ELSE
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD) = PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD) + &
     & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*    4.    TIME FILTER (PART 1).
!           ---------------------

IF ((.NOT.LLADNMI).AND.(NCURRENT_ITER == 0)) THEN
  CALL GPTF1(IST,IEND,LLLSTEP,PGMV,PGMVS,PGFL)  
ENDIF

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------
!*       5.0  Store trajectory of T and Q at t+dt 

IF (LSPRT .AND. LTRAJSAVE .AND. LTRAJSLAG .AND. NTRSLTYPE==2) THEN
  CALL ADD_TRAJ_SLAG(PGMVT1(1,1,YT1%MT),PGFLT1(1,1,YQ%MP1),NSTEP,KBL,IST,IEND)
ENDIF

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  ZRD_R = 1.0_JPRB/RD
  IF (.NOT.LLADNMI ) THEN

    !*       5.1.1 Usual case

    PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)+PB2(IST:IEND,MSLB2USI:MSLB2USI+NFLEVG-1)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)+PB2(IST:IEND,MSLB2VSI:MSLB2VSI+NFLEVG-1)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)+PB2(IST:IEND,MSLB2TSI:MSLB2TSI+NFLEVG-1)
    IF(LNHDYN) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD)+PB2(IST:IEND,MSLB2PDSI:MSLB2PDSI+NFLEVG-1)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)+PB2(IST:IEND,MSLB2VDSI:MSLB2VDSI+NFLEVG-1)
    ENDIF
  
    PGMVT1S(IST:IEND,YT1%MSP)=PGMVT1S(IST:IEND,YT1%MSP)+PB2(IST:IEND,MSLB2SPSI)
  
    IF (LSPRT) THEN
      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PR=ZR1,PGFL=PGFLT1,KGFLTYP=1)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)=ZR1(IST:IEND,1:NFLEVG)*PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)*ZRD_R
    ENDIF

  ELSEIF (.NOT.LSPRT) THEN
  
    !*       5.1.2 NNMI WITH NOT SPECTRAL RT, TENDENCIES REQUESTED

    PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)/ZDT
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)/ZDT
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)/ZDT
    IF(LNHDYN) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD)=0.0_JPRB
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)=0.0_JPRB
    ENDIF
    PGMVT1S(IST:IEND,YT1%MSP)=PGMVT1S(IST:IEND,YT1%MSP)/ZDT

  ELSE

    !*       5.1.3 NNMI WITH SPECTRAL RT, TENDENCIES REQUESTED

    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PR=ZR1,PGFL=PGFLT1,KGFLTYP=1)
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PR=ZR0,PGFL=PGFL)

    PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)=(PGMVT1(IST:IEND,1:NFLEVG,YT1%MU)-PGMV(IST:IEND,1:NFLEVG,YT0%MU))/ZDT
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)=(PGMVT1(IST:IEND,1:NFLEVG,YT1%MV)-PGMV(IST:IEND,1:NFLEVG,YT0%MV))/ZDT
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)=(ZR1(IST:IEND,1:NFLEVG)*PGMVT1(IST:IEND,1:NFLEVG,YT1%MT)/RD &
     & -ZR0(IST:IEND,1:NFLEVG)*PGMV(IST:IEND,1:NFLEVG,YT0%MT)/RD)/ZDT  
    IF(LNHDYN) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD)=0.0_JPRB
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD)=0.0_JPRB
    ENDIF

    PGMVT1S(IST:IEND,YT1%MSP)=(PGMVT1S(IST:IEND,YT1%MSP)-PGMVS(IST:IEND,YT0%MSP))/ZDT

  ENDIF

ENDIF

!*       5.3  DIVIDE U AND V BY MAP FACTOR

IF(LLSTR) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PGMVT1(JROF,JLEV,YT1%MU) = PGMVT1(JROF,JLEV,YT1%MU)/PGM(JROF)
      PGMVT1(JROF,JLEV,YT1%MV) = PGMVT1(JROF,JLEV,YT1%MV)/PGM(JROF)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LSLAG.AND.(NCURRENT_ITER == 0).AND.LRSLDDH.AND.CDCONF /= 'X') THEN
  CALL CPDYDDHLAG(IST,IEND,ISTGLO,PGMVTNDSL,PGFLTNDSL)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAG
