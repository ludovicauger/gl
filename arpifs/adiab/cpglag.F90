#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPGLAG(YDGEOMETRY,YDGMV,YDML_DIAG,YDML_GCONF,YDDYN,YDPTRSLB2,KGPCOMP,LDCONFX,&
 & PGMV,PGMVS,PB2,PGFLT1,PGMVT1,PGMVT1S,PGFL,&
 & PGMVTNDSL,PGFLTNDSL,PTRAJEC,YDDDH,PGPSTRESS)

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
!        LDCONFX       : (see in CPG)
!        PGMV          : "t-dt" and "t" GMV upper air variables.
!        PGMVS         : "t-dt" and "t" GMV surface variables.
!        PB2           : "SLB2" second buffer.
!        PGFLT1        : "t+dt" GFL variables.
!        PGMVT1        : "t+dt" GMV upper air variables.
!        PGMVT1S       : "t+dt" GMV surface variables.
!        PGFL          : "t-dt" and "t" GFL variables.
!        PGMVTNDSL     : GMV SL tendency for DDH  
!        PGFLTNDSL     : GFL SL tendency for DDH
!        YDDDH         : DDH structure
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
!   F. Voitus (Feb 2012): introduce ddh diagnostic for semi-lagrangian advection
!   K. Yessad (Oct 2011): in-line GPENDTR
!   F. Vana   19-03-2012: storing t+dt trajectories of T and q
!   N. Wedi   (Nov 2011): add LGPSTRESS option
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling
!   K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE MODEL_DIAGNOSTICS_MOD  , ONLY : MODEL_DIAGNOSTICS_TYPE
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE YOMGMV                 , ONLY : TGMV
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE PTRSLB2                , ONLY : TPTRSLB2
USE YOMCT0                 , ONLY : LSLAG, LNHDYN, LTWOTL, LSPRT
USE YOMCT3                 , ONLY : NSTEP
USE YOMDYNA                , ONLY : NVDVAR, ND4SYS, LPC_FULL
USE YOMDYN                 , ONLY : TDYN
USE YOMCST                 , ONLY : RD
USE YOMTRAJ                , ONLY : TRAJ_TYPE, LPRTTRAJ, LTRAJSAVE, LTRAJSLAG
USE YOMLUN                 , ONLY : NULOUT
USE DDH_MIX                , ONLY : TYP_DDH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)               ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)                   ,INTENT(INOUT) :: YDGMV
TYPE(TDYN)                   ,INTENT(INOUT) :: YDDYN
TYPE(MODEL_DIAGNOSTICS_TYPE) ,INTENT(INOUT) :: YDML_DIAG
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT) :: YDML_GCONF
TYPE(TPTRSLB2)               ,INTENT(INOUT) :: YDPTRSLB2
INTEGER(KIND=JPIM)           ,INTENT(IN)    :: KGPCOMP
LOGICAL                      ,INTENT(IN)    :: LDCONFX
REAL(KIND=JPRB)              ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV, &
 &                                                  YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(IN)    :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDPTRSLB2%NFLDSLB2,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(IN)    :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NDIM1, &
 &                                                    YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM,&
 &                                                    YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NDIM, &
 &                                                  YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(IN)    :: PGMVTNDSL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG, &
 &                                                       2+YDML_GCONF%YRDIMF%NFTHER, YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)              ,INTENT(IN)    :: PGFLTNDSL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_GCONF%YGFL%NUMFLDS,&
 &                                                       YDGEOMETRY%YRDIM%NGPBLKS)
TYPE(TRAJ_TYPE)              ,INTENT(INOUT) :: PTRAJEC
TYPE(TYP_DDH)                ,INTENT(INOUT) :: YDDDH
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(IN) :: PGPSTRESS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,2,YDGEOMETRY%YRDIM%NGPBLKS)

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IEND, IST, JLEV, JROF, JKGLO, IBL

LOGICAL :: LLLSTEP, LLSTR, LLTF1
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZOROGL_SR(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZOROGM_SR(YDGEOMETRY%YRDIM%NPROMA)

REAL(KIND=JPRB) :: ZGMVNHXT1B(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZR1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRD_R

!     ------------------------------------------------------------------

#include "gnhx.intfb.h"
#include "gprcp.intfb.h"
#include "gptf1.intfb.h"
#include "cpdyddhlag.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPGLAG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDOROG=>YDGEOMETRY%YROROG, YDLDDH=>YDML_DIAG%YRLDDH, &
 & YGFL=>YDML_GCONF%YGFL,YDDIMF=>YDML_GCONF%YRDIMF)

ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, &
 & YG=>YGFL%YG, YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFTHER=>YDDIMF%NFTHER, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LGPSTRESS=>YDDYN%LGPSTRESS, NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & NSITER=>YDDYN%NSITER, &
 & RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & LRSLDDH=>YDLDDH%LRSLDDH, &
 & MSLB2PDSI=>YDPTRSLB2%MSLB2PDSI, MSLB2SPSI=>YDPTRSLB2%MSLB2SPSI, &
 & MSLB2TSI=>YDPTRSLB2%MSLB2TSI, MSLB2USI=>YDPTRSLB2%MSLB2USI, &
 & MSLB2VDSI=>YDPTRSLB2%MSLB2VDSI, MSLB2VSI=>YDPTRSLB2%MSLB2VSI, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

!*       1.    INITIAL COMPUTATIONS
!              --------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

IF(NSTEP < YDML_GCONF%YRRIP%NSTOP) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

LLTF1=.FALSE.
IF (NCURRENT_ITER == 0) THEN
  LLTF1=.TRUE.
ENDIF

IST=1

ZRD_R = 1.0_JPRB/RD

!     ------------------------------------------------------------------

!*       2.    LOOP ON JKGLO
!              -------------

CALL GSTATS(1040,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JLEV,JROF) &
!$OMP& PRIVATE(ZOROGL_SR,ZOROGM_SR,ZGMVNHXT1B,ZR1) &
!$OMP& FIRSTPRIVATE(YDDDH) LASTPRIVATE(YDDDH)
DO JKGLO=1,KGPCOMP,NPROMA

  IEND=MIN(NPROMA,KGPCOMP-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  !*    2.1   ADD d4 EQN NON ADVECTIVE TENDENCIES OF 'NHX'
  !           --------------------------------------------

  IF (LNHDYN .AND. LSLAG .AND. NVDVAR==4 .AND. ND4SYS==2 .AND.&
   & NCURRENT_ITER==NSITER) THEN

    ZOROGL_SR(IST:IEND)=YDGSGEOM(IBL)%GM(IST:IEND)*YDOROG(IBL)%OROGL(IST:IEND)
    ZOROGM_SR(IST:IEND)=YDGSGEOM(IBL)%GM(IST:IEND)*YDOROG(IBL)%OROGM(IST:IEND)

    ! * Compute a diagnostic value of NHX(t+dt) via GNHX.
    CALL GNHX(&
     ! --- INPUT -------------------------------------------------
     & YDGEOMETRY,NPROMA,IST,IEND,YDOROG(IBL)%OROG,ZOROGL_SR,ZOROGM_SR,&
     & PGMVT1S(1,YT1%MSP,IBL),PGMVS(1,YT0%MSPL,IBL),PGMVS(1,YT0%MSPM,IBL),&
     & PGMVT1(1,1,YT1%MT,IBL),PGMV(1,1,YT0%MTL,IBL),PGMV(1,1,YT0%MTM,IBL),&
     & PGFLT1(1,1,YQ%MP1,IBL),PGFL(1,1,YQ%MPL,IBL),PGFL(1,1,YQ%MPM,IBL),&
     & PGFLT1(1,1,YL%MP1,IBL),PGFL(1,1,YL%MPL,IBL),PGFL(1,1,YL%MPM,IBL),&
     & PGFLT1(1,1,YI%MP1,IBL),PGFL(1,1,YI%MPL,IBL),PGFL(1,1,YI%MPM,IBL),&
     & PGFLT1(1,1,YR%MP1,IBL),PGFLT1(1,1,YS%MP1,IBL),PGFLT1(1,1,YG%MP1,IBL),&
     & PGMVT1(1,1,YT1%MU,IBL),PGMVT1(1,1,YT1%MV,IBL),PGMVT1(1,1,YT1%MSPD,IBL),&
     & PGMV(1,1,YT0%MSPDL,IBL),PGMV(1,1,YT0%MSPDM,IBL),&
     ! --- OUTPUT ------------------------------------------------
     & ZGMVNHXT1B)

    ! * Add non advective tendencies of NHX to the RHS of NHX and d4 eqns.
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MNHX,IBL) = ZGMVNHXT1B(IST:IEND,1:NFLEVG)
    IF (LTWOTL) THEN
      IF( NSITER == 0 ) THEN
        PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) +&
         & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT0%MNHX,IBL)
      ELSE
        PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) +&
         & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX,IBL)
      ENDIF
    ELSE
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) = PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL) +&
       & ZGMVNHXT1B(IST:IEND,1:NFLEVG) - PGMV(IST:IEND,1:NFLEVG,YT9%MNHX,IBL)
    ENDIF

  ENDIF

  !*    2.2   UPDATE U AND V FOR LGPSTRESS OPTION
  !           -----------------------------------

  ! ONLY USED WITH SGS MODEL
  IF ((LPC_FULL .AND. NCURRENT_ITER==NSITER).OR. .NOT.LPC_FULL) THEN
    IF( LGPSTRESS ) THEN
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)&
       & + PGPSTRESS(IST:IEND,1:NFLEVG,1,IBL)
      PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)&
       & + PGPSTRESS(IST:IEND,1:NFLEVG,2,IBL)
    ENDIF
  ENDIF

  !*    2.3   TIME FILTER (PART 1).
  !           ---------------------

  CALL GPTF1(YDGEOMETRY,YDGMV,YDML_GCONF,YDDYN,LLTF1,IST,IEND,LLLSTEP,PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL))

  !*    2.4   Store trajectory of T and Q at t+dt 
  !           -----------------------------------

  IF (LSPRT .AND. LTRAJSAVE .AND. LTRAJSLAG) THEN
    PTRAJEC%SLAG(IBL)%PTT15(IST:IEND,1:NFLEVG)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)
    PTRAJEC%SLAG(IBL)%PQT15(IST:IEND,1:NFLEVG)=PGFLT1(IST:IEND,1:NFLEVG,YQ%MP1,IBL)
    IF (LPRTTRAJ.AND.PTRAJEC%SLAG(IBL)%LASTCHUNK)  WRITE(NULOUT,*)'GREPTRAJ ADD TRAJEC%SLAG in CPGLAG'
  ENDIF

  !*    2.5  TRANSFER FROM BUFFER TO T+DT ARRAYS
  !          -----------------------------------

  PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MU,IBL)+PB2(IST:IEND,MSLB2USI:MSLB2USI+NFLEVG-1,IBL)
  PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MV,IBL)+PB2(IST:IEND,MSLB2VSI:MSLB2VSI+NFLEVG-1,IBL)
  PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)+PB2(IST:IEND,MSLB2TSI:MSLB2TSI+NFLEVG-1,IBL)
  IF(LNHDYN) THEN
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSPD,IBL)+PB2(IST:IEND,MSLB2PDSI:MSLB2PDSI+NFLEVG-1,&
 & IBL)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)=PGMVT1(IST:IEND,1:NFLEVG,YT1%MSVD,IBL)+PB2(IST:IEND,MSLB2VDSI:MSLB2VDSI+NFLEVG-1,&
 & IBL)
  ENDIF
  
  PGMVT1S(IST:IEND,YT1%MSP,IBL)=PGMVT1S(IST:IEND,YT1%MSP,IBL)+PB2(IST:IEND,MSLB2SPSI,IBL)
  
  IF (LSPRT) THEN
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PR=ZR1,PGFL=PGFLT1(1,1,1,IBL),KGFLTYP=1)
    PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)=ZR1(IST:IEND,1:NFLEVG)*PGMVT1(IST:IEND,1:NFLEVG,YT1%MT,IBL)*ZRD_R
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

  IF (LSLAG.AND.(NCURRENT_ITER == 0).AND.LRSLDDH.AND.(.NOT.LDCONFX)) THEN
    CALL CPDYDDHLAG(YDGEOMETRY,YDML_DIAG,YDML_GCONF,IST,IEND,JKGLO,PGMVTNDSL(1,1,1,IBL),PGFLTNDSL(1,1,1,IBL),YDDDH)
  ENDIF

ENDDO ! JKGLO
!$OMP END PARALLEL DO
CALL GSTATS(1040,1)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPGLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPGLAG
