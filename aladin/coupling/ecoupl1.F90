SUBROUTINE ECOUPL1(YDGFL,YDGMV,LD_DFISTEP)

!**** *ECOUPL1* - Control routine for t1 coupling (caller of elscot1)

!     Purpose.   Calls t1 coupling
!     --------

!**   Interface.
!     ----------
!        *CALL* *ECOUPL1 ()

!     Author.
!     -------
!       G. Radnoti
!       Original : 01-03-12

!     Modifications.
!      G. Radnoti 19-11-01: bug correction: mandatory argument kptrgp
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!      P. Termonia 03-04-03: implement Radnoti's new coupling design
!      A. Bogatchev : 03-05-01 B-level - no modification
!      R. Brozkova 03-05-17: implement coupling of GPUA arrays
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Moussy   03-10-01:  allocation ZGT1GMV, ZGT1GMVS, ZGT1GFL, and
!                            fill with GMVT1, GMVST1, GFLT1
!      R. Brozkova 05-07-20: implement coupling of "X" divergence term
!      Y. Seity    06-09-25: merge NEC optimisations
!      F. Vana     08-09-08: merge NEC optimisations
!      K. Yessad   May 2009: big cleaning.
!      K. Yessad   May 2010: Reorganise code to allow future externalisation.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (May 2012): externalisation of coupling.
!      K. Yessad (Sep 2012): simplify ESC2R.
!      A.bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                             and renamed namelists and functions
!      B. Bochenek (Oct 2013): LDDFISTEP as an argument, EWB1,EWB2,LESWLS removed
!      R. El Khatib 13-Mar-2015 Optimization
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 13-Mar-2015 Optimization
! ----------------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMINI   , ONLY : LBIAS
USE YOMDFI   , ONLY : NSTDFI   ,NSTDFIA
USE YOM_YGFL , ONLY : YGFL
USE ELBC0A_MOD,ONLY : LTENC    ,LALLTC   ,LQCPL    ,LCCPL      ,LRDLSG   ,NECOTL
USE ELBC0B_MOD,ONLY : YRELBC0B
USE ELBC0C_MOD,ONLY : YRELBC0C
USE YEMGEOLBC, ONLY : YRGEOLBC
USE YOMRIP   , ONLY : YRRIP
! ----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
LOGICAL  ,INTENT(IN)    :: LD_DFISTEP
!      -----------------------------------------------------------
INTEGER(KIND=JPIM) :: JGPBLKS,IPROMA,JIND,ICPL,JFL,JLEV
INTEGER(KIND=JPIM) :: ITIMLEV, ISWAP, IMP1, IMP

REAL(KIND=JPRB)  :: ZGT1GMV(YRGEOLBC%NEDLST,YRDIMV%NFLEVG,YRELBC0C%YYTGMVCPL%NDIM)
REAL(KIND=JPRB)  :: ZGT1GMVS(YRGEOLBC%NEDLST,YRELBC0C%YYTGMVSCPL%NDIM)
REAL(KIND=JPRB)  :: ZGT1GFL(YRGEOLBC%NEDLST,YRDIMV%NFLEVG,YRELBC0C%NDIMCPL)
REAL(KIND=JPRB)  :: ZGT3GMV(YRGEOLBC%NEDLST,YRDIMV%NFLEVG,YRELBC0C%YYTGMVCPL%NDIMT)
REAL(KIND=JPRB)  :: ZGT3GMVS(YRGEOLBC%NEDLST,YRELBC0C%YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB)  :: ZGT3GFL(YRGEOLBC%NEDLST,YRDIMV%NFLEVG,YRELBC0C%NDIMCPL)

LOGICAL :: LLNO_TIME_INTER
LOGICAL :: LLTENC,LLALLTC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "esc2r.h"
#include "esrlxt1.h"

#include "eseimpls.intfb.h"

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & GMVT1=>YDGMV%GMVT1, GMVT1S=>YDGMV%GMVT1S, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPBLKS=>YRDIM%NGPBLKS, &
 & TSTEP=>YRRIP%TSTEP, NSTOP=>YRRIP%NSTOP)
! ----------------------------------------------------------------------------

!*     1. PROVIDES COUPLER AT CURRENT INSTANT
!         -----------------------------------

! Horizontal derivatives are useful in this part of calculations when ESC2R is called.

!*     1.1 Fill ZGT3GMV, ZGT3GMVS, ZGT3GFL from GMVCPL, GMVSCPL, GFLCPL.

IF (NCONF == 701) THEN

  ! Simple memory transfer, no temporal interpolation (horizontal derivatives are useless):
  ISWAP=1
  ZGT3GMV(1:YRGEOLBC%NEDLST,1:NFLEVG,1:YRELBC0C%YYTGMVCPL%NDIM) &
   & =YRELBC0C%GMVCPL(1:YRGEOLBC%NEDLST,1:NFLEVG,1:YRELBC0C%YYTGMVCPL%NDIM,ISWAP)
  ZGT3GMVS(1:YRGEOLBC%NEDLST,1:YRELBC0C%YYTGMVSCPL%NDIM)=YRELBC0C%GMVSCPL(1:YRGEOLBC%NEDLST,1:YRELBC0C%YYTGMVSCPL%NDIM,ISWAP)
  ZGT3GFL(1:YRGEOLBC%NEDLST,1:NFLEVG,1:YRELBC0C%NDIMCPL)=YRELBC0C%GFLCPL(1:YRGEOLBC%NEDLST,1:NFLEVG,1:YRELBC0C%NDIMCPL,ISWAP)

ELSE

  ! Provides temporally interpolated couplers for GMV, GMVS and GFL.
  ITIMLEV=1
  LLNO_TIME_INTER=(NECOTL /= -1).AND.(NCONF == 401.OR.NCONF == 501.OR.NCONF == 601)
  IF (.NOT.LLNO_TIME_INTER) THEN
    IF ((.NOT.LQCPL).AND.LRDLSG) THEN
      CALL ABOR1('ECOUPL1: case where LQCPL=F with LRDLSG=T not implemented')
    ENDIF
    LLTENC=LTENC   ! ky: LLTENC=LTENC or LLTENC=.FALSE. in this call to ESC2R?
    LLALLTC=LALLTC ! ky: LLALLTC=LALLTC or LLALLTC=.FALSE. in this call to ESC2R?
    ! ky: externalisable part of coupling.
    ISWAP=SIZE(YRELBC0C%GMVSCPL,DIM=3)
    CALL ESC2R(YRGEOLBC%NEDLST,NFLEVG,ISWAP,YRELBC0C%YYTGMVCPL%NDIMT,YRELBC0C%YYTGMVSCPL%NDIMT,YRELBC0C%NDIMCPL,ITIMLEV, &
     & NSTOP,NSTDFI,NSTDFIA,NSTEP,YRELBC0B%NETLS1,YRELBC0B%NEFRCL,LBIAS,LQCPL,LCCPL,LLTENC,LLALLTC,&
     & TSTEP,YRELBC0B%EWB,YRELBC0B%EWBDFIFW,YRELBC0B%EWBDFIBW,LDDFISTEP=LD_DFISTEP, &
     & PGMVCPL=YRELBC0C%GMVCPL,PGMVSCPL=YRELBC0C%GMVSCPL,PGFLCPL=YRELBC0C%GFLCPL, &
     & PGT3GMV=ZGT3GMV,PGT3GMVS=ZGT3GMVS,PGT3GFL=ZGT3GFL)
  ENDIF

ENDIF

!*     1.2 Compute linear terms, add them to (ZGT3GMV, ZGT3GMVS, ZGT3GFL).

! ky: non-externalisable part of coupling.
IF(NCONF /= 701) CALL ESEIMPLS(YRELBC0B%GMGT3,ZGT3GMV,ZGT3GMVS)

!------------------------------------------------------------------------------

!*     2. RELAXATION, AND UPDATE ..T1 ARRAYS.
!         -----------------------------------

! Horizontal derivatives are not useful in this part of calculations.

!*     2.1 Fill (ZGT1GMV,ZGT1GMVS,ZGT1GFL) from (GMVT1,GMVT1S,GFLT1).

CALL GSTATS(1847,0)

!$OMP PARALLEL
!$OMP DO PRIVATE(IPROMA,ICPL,JLEV) SCHEDULE(DYNAMIC,1)
DO JGPBLKS=1,NGPBLKS

  ! fill ZGT1GMV from GMVT1 fields.
!cdir noloopchg
  DO JFL=1,YRELBC0C%YYTGMVCPL%NDIM
!cdir noloopchg
    DO JLEV=1,NFLEVG

      DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
        IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
        ZGT1GMV(JIND,JLEV,JFL)=GMVT1(IPROMA,JLEV,YRELBC0C%MGMV1(JFL),JGPBLKS)
      ENDDO
    ENDDO
  ENDDO

  ! fill ZGT1GMVS from GMVT1S fields.
!cdir noloopchg
  DO JFL=1,YRELBC0C%YYTGMVSCPL%NDIM
!cdir nodep
    DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
      IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
      ZGT1GMVS(JIND,JFL)=GMVT1S(IPROMA,YRELBC0C%MGMVS1(JFL),JGPBLKS)
    ENDDO
  ENDDO

  ! fill ZGT1GFL from GFLT1 fields.
  ICPL=0
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFL%YCOMP(JFL)%NCOUPLING==1.OR.YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
          IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT1GFL(JIND,JLEV,ICPL)=YDGFL%GFLT1(IPROMA,JLEV,YGFL%YCOMP(JFL)%MP1,JGPBLKS)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS
!$OMP END PARALLEL

!*     2.2 Relaxation and doubly periodicisation.

! ky: externalisable part of coupling.
CALL ESRLXT1(YRGEOLBC%NEDLST,NFLEVG,YRELBC0C%YYTGMVCPL%NDIM,YRELBC0C%YYTGMVSCPL%NDIM,YRELBC0C%NDIMCPL,&
 & YRELBC0B%EALFAGT3GMV,YRELBC0B%EALFAGT3GMVS,YRELBC0B%EALFAGT3GFL,&
 & ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV,ZGT1GMVS,ZGT1GFL)

!*     2.3 Update (GMVT1,GMVT1S,GFLT1) from (ZGT1GMV,ZGT1GMVS,ZGT1GFL).

!$OMP PARALLEL
!$OMP DO PRIVATE(IPROMA,ICPL,JLEV) SCHEDULE(DYNAMIC,1)
DO JGPBLKS=1,NGPBLKS

  ! fill GMVT1 from ZGT1GMV fields.
!cdir noloopchg
  DO JFL=1,YRELBC0C%YYTGMVCPL%NDIM
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
        IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
        GMVT1(IPROMA,JLEV,YRELBC0C%MGMV1(JFL),JGPBLKS)=ZGT1GMV(JIND,JLEV,JFL)
      ENDDO
    ENDDO
  ENDDO

  ! fill GMVT1S from ZGT1GMVS fields.
!cdir noloopchg
  DO JFL=1,YRELBC0C%YYTGMVSCPL%NDIM
!cdir nodep
    DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
      IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
      GMVT1S(IPROMA,YRELBC0C%MGMVS1(JFL),JGPBLKS)=ZGT1GMVS(JIND,JFL)
    ENDDO
  ENDDO

  ! fill GFLT1 from ZGFLGMV fields.
  ICPL=0
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFL%YCOMP(JFL)%NCOUPLING==1.OR.YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=YRGEOLBC%NIND_LEN(JGPBLKS-1)+1,YRGEOLBC%NIND_LEN(JGPBLKS)
          IPROMA=YRGEOLBC%NIND_LIST(JIND-YRGEOLBC%NIND_LEN(JGPBLKS-1),JGPBLKS)
          YDGFL%GFLT1(IPROMA,JLEV,YGFL%YCOMP(JFL)%MP1,JGPBLKS)=ZGT1GFL(JIND,JLEV,ICPL)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

! "time stepping" for coupled grid-point GFL fields (must go in STEPO and STEPOTL).
IPROMA=SIZE(YDGFL%GFL,DIM=1)
DO JFL=1,YGFL%NUMFLDS
  IF(YGFL%YCOMP(JFL)%LGP.AND.YGFL%YCOMP(JFL)%LT1) THEN
    IF (YGFL%YCOMP(JFL)%NCOUPLING==1.OR.YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
      IMP1=YGFL%YCOMP(JFL)%MP1
      IMP=YGFL%YCOMP(JFL)%MP
      DO JLEV=1,NFLEVG
        YDGFL%GFL(1:IPROMA,JLEV,IMP,JGPBLKS) = YDGFL%GFLT1(1:IPROMA,JLEV,IMP1,JGPBLKS)
      ENDDO
    ENDIF
  ENDIF
ENDDO

ENDDO ! JGPBLKS

!$OMP END PARALLEL

CALL GSTATS(1847,1)

! ----------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOUPL1',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1
