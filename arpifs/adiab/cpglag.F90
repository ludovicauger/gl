#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPGLAG(KGPCOMP,KNUMG,CDCONF,YDGSGEOM,YDOROG,&
 & PGMV,PGMVS,PB2,PGFLT1,PGMVT1,PGMVT1S,PGFL,&
 & PGMVTNDSL,PGFLTNDSL,PGPSTRESS)

!**** *CPGLAG* - Grid point calculations - lagged part.

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPGLAG*

!        Explicit arguments :
!        --------------------

!        KGPCOMP       : number of elements of arrays for which computations
!                        are performed (used in message passing version)
!        KNUMG         : ???
!        CDCONF        : configuration of work
!        YDGSGEOM      : Grid point geometry.
!        YDOROG        : Orography arrays.
!        PGMV          : "t-dt" and "t" GMV upper air variables.
!        PGMVS         : "t-dt" and "t" GMV surface variables.
!        PB2           : "SLB2" second buffer.
!        PGFLT1        : "t+dt" GFL variables.
!        PGMVT1        : "t+dt" GMV upper air variables.
!        PGMVT1S       : "t+dt" GMV surface variables.
!        PGFL          : "t-dt" and "t" GFL variables.
!        PGMVTNDSL     :
!        PGFLTNDSL     :
!        PGPSTRESS     : (optional) non-linear stress contribution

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
!   N. Wedi   (Nov 2011): add LGPSTRESS option
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,MSLB2VDSI,MSLB2SPSI
USE YOMCT0   , ONLY : LSLAG    ,LPC_FULL ,LNHDYN   ,LTWOTL   ,LSPRT
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFTHER   ,NGPBLKS
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS
USE YOMDYNDIFF,ONLY : LGPSTRESS
USE YOMDYN   , ONLY : NSITER   ,NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMGMV   , ONLY : YT9      ,YT0      ,YT1      ,NDIMGMV  ,NDIMGMVS
USE YOM_YGFL , ONLY : YGFL     ,YQ, YL, YI, YR, YS, YG
USE YOMGC    , ONLY : TGSGEOM  ,TOROG
USE YOMCST   , ONLY : RD
USE YOMLDDH  , ONLY : LRSLDDH
USE YOMVWRK  , ONLY : NTRSLTYPE
USE YOMTRAJ  , ONLY : LTRAJSAVE, LTRAJSLAG
USE TRAJ_SEMILAG_MOD, ONLY : ADD_TRAJ_SLAG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMG
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS)
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM(NGPBLKS)
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG(NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDSL(NPROMA,NFLEVG,2+NFTHER,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDSL(NPROMA,NFLEVG,YGFL%NUMFLDS,NGPBLKS)
REAL(KIND=JPRB)   ,OPTIONAL, INTENT(IN) :: PGPSTRESS(NPROMA,NFLEVG,2,NGPBLKS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IST, JLEV, JROF, JKGLO, IBL

LOGICAL :: LLLSTEP, LLSTR, LLTF1
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZOROGL_SR(NPROMA)
REAL(KIND=JPRB) :: ZOROGM_SR(NPROMA)

REAL(KIND=JPRB) :: ZGMVNHXT1B(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZR1(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRD_R

!     ------------------------------------------------------------------

#include "gnhx.intfb.h"
#include "gprcp.intfb.h"
#include "gptf1.intfb.h"
#include "cpdyddhlag.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPGLAG',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    INITIAL COMPUTATIONS
!              --------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

LLTF1=.FALSE.
IF (NCURRENT_ITER == 0) THEN
  LLTF1=.TRUE.
ENDIF

IST=1

!     ------------------------------------------------------------------

!*       2.    LOOP ON JKGLO
!              -------------

CALL GSTATS(1040,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JLEV,JROF) &
!$OMP& PRIVATE(ZOROGL_SR,ZOROGM_SR,ZGMVNHXT1B)
DO JKGLO=1,KGPCOMP,NPROMA

  IEND=MIN(NPROMA,KGPCOMP-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  !*    2.1   ADD d4 EQN NON ADVECTIVE TENDENCIES OF 'NHX'
  !           --------------------------------------------

  IF (LNHDYN .AND. LSLAG .AND. NVDVAR==4 .AND. ND4SYS==2 .AND. &
   & NCURRENT_ITER==NSITER) THEN

    ZOROGL_SR(IST:IEND)=YDGSGEOM(IBL)%GM(IST:IEND)*YDOROG(IBL)%OROGL(IST:IEND)
    ZOROGM_SR(IST:IEND)=YDGSGEOM(IBL)%GM(IST:IEND)*YDOROG(IBL)%OROGM(IST:IEND)

    ! * Compute a diagnostic value of NHX(t+dt) via GNHX.
    CALL GNHX( &
     ! --- INPUT -------------------------------------------------
     & NPROMA,IST,IEND,YDOROG(IBL)%OROG,ZOROGL_SR,ZOROGM_SR, &
     & PGMVT1S(1,YT1%MSP,IBL),PGMVS(1,YT0%MSPL,IBL),PGMVS(1,YT0%MSPM,IBL), &
     & PGMVT1(1,1,YT1%MT,IBL),PGMV(1,1,YT0%MTL,IBL),PGMV(1,1,YT0%MTM,IBL), &
     & PGFLT1(1,1,YQ%MP1,IBL),PGFL(1,1,YQ%MPL,IBL),PGFL(1,1,YQ%MPM,IBL), &
     & PGFLT1(1,1,YL%MP1,IBL),PGFL(1,1,YL%MPL,IBL),PGFL(1,1,YL%MPM,IBL), &
     & PGFLT1(1,1,YI%MP1,IBL),PGFL(1,1,YI%MPL,IBL),PGFL(1,1,YI%MPM,IBL), &
     & PGFLT1(1,1,YR%MP1,IBL),PGFLT1(1,1,YS%MP1,IBL),PGFLT1(1,1,YG%MP1,IBL), &
     & PGMVT1(1,1,YT1%MU,IBL),PGMVT1(1,1,YT1%MV,IBL),PGMVT1(1,1,YT1%MSPD,IBL), &
     & PGMV(1,1,YT0%MSPDL,IBL),PGMV(1,1,YT0%MSPDM,IBL), &
     ! --- OUTPUT ------------------------------------------------
     & ZGMVNHXT1B)

    ! * Add non advective tendencies of NHX to the RHS of NHX and d4 eqns.
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MNHX,IBL) = ZGMVNHXT1B(IST:IEND,1:NFLEVG)
    IF (LTWOTL) THEN
      IF( NSITER == 0 ) THEN
        PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) + &
         & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT0%MNHX,IBL)
      ELSE
        PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) + &
         & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX,IBL)
      ENDIF
    ELSE
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) = PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) + &
       & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX,IBL)
    ENDIF

  ENDIF

  !*    2.2   UPDATE U AND V FOR LGPSTRESS OPTION
  !           -----------------------------------

  ! ONLY USED WITH SGS MODEL
  IF ((LPC_FULL .AND. NCURRENT_ITER==NSITER).OR. .NOT.LPC_FULL) THEN
    IF( LGPSTRESS ) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL) &
       & + PGPSTRESS(IST:IEND,1:NFLEVG,1,IBL)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL) &
       & + PGPSTRESS(IST:IEND,1:NFLEVG,2,IBL)
    ENDIF
  ENDIF

  !*    2.3   TIME FILTER (PART 1).
  !           ---------------------

  CALL GPTF1(LLTF1,IST,IEND,LLLSTEP,PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL))

  !*    2.4   Store trajectory of T and Q at t+dt 
  !           -----------------------------------

  IF (LSPRT .AND. LTRAJSAVE .AND. LTRAJSLAG .AND. NTRSLTYPE==2) THEN
    CALL ADD_TRAJ_SLAG(PGMVT1(1,1,YT1%MT,IBL),PGFLT1(1,1,YQ%MP1,IBL),NSTEP,IBL,IST,IEND)
  ENDIF

  !*    2.5  TRANSFER FROM BUFFER TO T+DT ARRAYS
  !          -----------------------------------

  IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

    ZRD_R = 1.0_JPRB/RD

    PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)+PB2(IST:IEND,MSLB2USI:MSLB2USI+NFLEVG-1,IBL)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)+PB2(IST:IEND,MSLB2VSI:MSLB2VSI+NFLEVG-1,IBL)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)+PB2(IST:IEND,MSLB2TSI:MSLB2TSI+NFLEVG-1,IBL)
    IF(LNHDYN) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD,IBL)+PB2(IST:IEND,MSLB2PDSI:MSLB2PDSI+NFLEVG-1,IBL)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)+PB2(IST:IEND,MSLB2VDSI:MSLB2VDSI+NFLEVG-1,IBL)
    ENDIF
  
    PGMVT1S(IST:IEND,YT1%MSP,IBL)=PGMVT1S(IST:IEND,YT1%MSP,IBL)+PB2(IST:IEND,MSLB2SPSI,IBL)
  
    IF (LSPRT) THEN
      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PR=ZR1,PGFL=PGFLT1(1,1,1,IBL),KGFLTYP=1)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)=ZR1(IST:IEND,1:NFLEVG)*PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)*ZRD_R
    ENDIF

  ENDIF

  !*    2.6  DIVIDE U AND V BY MAP FACTOR
  !          ----------------------------

  IF(LLSTR) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGMVT1(JROF,JLEV,YT1%MU,IBL)=PGMVT1(JROF,JLEV,YT1%MU,IBL)/YDGSGEOM(IBL)%GM(JROF)
        PGMVT1(JROF,JLEV,YT1%MV,IBL)=PGMVT1(JROF,JLEV,YT1%MV,IBL)/YDGSGEOM(IBL)%GM(JROF)
      ENDDO
    ENDDO
  ENDIF

  !*    2.7  DDH
  !          ---

  IF (LSLAG.AND.(NCURRENT_ITER == 0).AND.LRSLDDH.AND.CDCONF /= 'X') THEN
    CALL CPDYDDHLAG(IST,IEND,KNUMG,PGMVTNDSL(1,1,1,IBL),PGFLTNDSL(1,1,1,IBL))
  ENDIF

ENDDO ! JKGLO
!$OMP END PARALLEL DO
CALL GSTATS(1040,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAG
