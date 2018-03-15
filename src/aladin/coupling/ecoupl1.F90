SUBROUTINE ECOUPL1(LD_DFISTEP)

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
!      M.Derkova (Apr 2016) : fix errorneous pointer in Canari (after UAndrae)
! ----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NSTOP    ,NCONF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NGPBLKS  ,NPROMA
USE YOMDIMV  , ONLY : NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMDYN   , ONLY : TSTEP
USE YOMINI   , ONLY : LBIAS
USE YOMDFI   , ONLY : NSTDFI   ,NSTDFIA
USE YOMSPBD  , ONLY : LSPBDC,  LPREPSPBDC
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMGFL   , ONLY : GFL      ,GFLT1
USE YOMGMV   , ONLY : GMVT1    ,GMVT1S
USE ELBC0A_MOD,ONLY : LTENC    ,LALLTC   ,LQCPL    ,LCCPL      ,LRDLSG   ,NECOTL
USE ELBC0B_MOD,ONLY : NDIMCPL  ,NEDLST   ,GMGT3    ,EALFAGT3GMV,EALFAGT3GMVS,EALFAGT3GFL,&
 & NIND_LIST, NIND_LEN ,NEFRCL   ,GMVCPL   ,GMVSCPL  ,GFLCPL   ,&
 & YYTGMVCPL,MGMV1     ,YYTGMVSCPL,MGMVS1  ,EWB      ,EWBDFIFW   ,EWBDFIBW, &
 & LUNBC ,GMVUCPL,GMVSUCPL,GMGT4,EALFAU_GMV,EALFAU_GFL
USE ELBC3_MOD ,ONLY : NETLS1
! ----------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL  ,INTENT(IN)    :: LD_DFISTEP

!      -----------------------------------------------------------

INTEGER(KIND=JPIM) :: JGPBLKS,IPROMA,JIND,ICPL,JFL,JLEV,IIND
INTEGER(KIND=JPIM) :: ITIMLEV, ISWAP

REAL(KIND=JPRB)  :: ZGT1GMV(NEDLST,NFLEVG,YYTGMVCPL%NDIM),ZGT1GMVS(NEDLST,YYTGMVSCPL%NDIM)
REAL(KIND=JPRB)  :: ZGT1UGMV(NGPTOT,NFLEVG,YYTGMVCPL%NDIM),ZGT1UGMVS(NGPTOT,YYTGMVSCPL%NDIM)
REAL(KIND=JPRB)  :: ZGT1GFL(NEDLST,NFLEVG,NDIMCPL)
REAL(KIND=JPRB)  :: ZGT3GMV(NEDLST,NFLEVG,YYTGMVCPL%NDIMT),ZGT3GMVS(NEDLST,YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB)  :: ZGT4GMV(NGPTOT,NFLEVG,YYTGMVCPL%NDIMT),&
  &ZGT4GMVS(NGPTOT,YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB)  :: ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)

LOGICAL :: LLNO_TIME_INTER
LOGICAL :: LLTENC,LLALLTC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "esc2r.h"
#include "esrlxt1.h"
#include "abor1.intfb.h"
#include "eseimpls.intfb.h"
#include "esurlxt1.intfb.h"

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1',0,ZHOOK_HANDLE)
! ----------------------------------------------------------------------------

!*     1. PROVIDES COUPLER AT CURRENT INSTANT
!         -----------------------------------

! Horizontal derivatives are useful in this part of calculations when ESC2R is called.

!*     1.1 Fill ZGT3GMV, ZGT3GMVS, ZGT3GFL from GMVCPL, GMVSCPL, GFLCPL.

IF (NCONF == 701) THEN

 ! Simple memory transfer, no temporal interpolation (horizontal derivatives are useless):
  ISWAP=2
  ZGT3GMV(1:NEDLST,1:NFLEVG,1:YYTGMVCPL%NDIM)=GMVCPL(1:NEDLST,1:NFLEVG,1:YYTGMVCPL%NDIM,ISWAP)
  ZGT3GMVS(1:NEDLST,1:YYTGMVSCPL%NDIM)=GMVSCPL(1:NEDLST,1:YYTGMVSCPL%NDIM,ISWAP)
  ZGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWAP)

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
    CALL ESC2R(NEDLST,NFLEVG,YYTGMVCPL%NDIMT,YYTGMVSCPL%NDIMT,NDIMCPL,ITIMLEV, &
     & NSTOP,NSTDFI,NSTDFIA,NSTEP,NETLS1,NEFRCL,LBIAS,LQCPL,LCCPL,LLTENC,LLALLTC,&
     & TSTEP,EWB,EWBDFIFW,EWBDFIBW,LDDFISTEP=LD_DFISTEP, &
     & PGMVCPL=GMVCPL,PGMVSCPL=GMVSCPL,PGFLCPL=GFLCPL, &
     & PGT3GMV=ZGT3GMV,PGT3GMVS=ZGT3GMVS,PGT3GFL=ZGT3GFL)
  ENDIF

ENDIF

!*     1.2 Compute linear terms, add them to (ZGT3GMV, ZGT3GMVS, ZGT3GFL).

! ky: non-externalisable part of coupling.
IF(NCONF /= 701 .AND..NOT.LSPBDC) THEN
  CALL ESEIMPLS(GMGT3,ZGT3GMV,ZGT3GMVS)
ENDIF

!------------------------------------------------------------------------------

!*     2. RELAXATION, AND UPDATE ..T1 ARRAYS.
!         -----------------------------------

! Horizontal derivatives are not useful in this part of calculations.

!*     2.1 Fill (ZGT1GMV,ZGT1GMVS,ZGT1GFL) from (GMVT1,GMVT1S,GFLT1).

CALL GSTATS(1847,0)
 
! initialization by a large negative number
!$OMP parallel
!$OMP workshare
ZGT1GMV(1:NEDLST,1:NFLEVG,1:YYTGMVCPL%NDIM)=-9999
!$OMP end workshare
IF(LUNBC) ZGT1UGMV(1:NGPTOT,1:NFLEVG,1:YYTGMVCPL%NDIM)=-9999
!$OMP workshare
ZGT1GMVS(1:NEDLST,1:YYTGMVSCPL%NDIM)=-9999
!$OMP end workshare
IF(LUNBC) ZGT1UGMVS(1:NGPTOT,1:YYTGMVSCPL%NDIM)=-9999
!$OMP workshare
ZGT1GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=-9999
!$OMP end workshare
!$OMP end parallel

!$OMP parallel do private(IPROMA,ICPL) schedule(dynamic,1)
DO JGPBLKS=1,NGPBLKS

  ! fill ZGT1GMV from GMVT1 fields.
!cdir noloopchg
  DO JFL=1,YYTGMVCPL%NDIM
!cdir noloopchg
    DO JLEV=1,NFLEVG
      DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
        IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
        ZGT1GMV(JIND,JLEV,JFL)=GMVT1(IPROMA,JLEV,MGMV1(JFL),JGPBLKS)
      ENDDO
    ENDDO
  ENDDO

  ! fill ZGT1GMVS from GMVT1S fields.
!cdir noloopchg
  DO JFL=1,YYTGMVSCPL%NDIM
!cdir nodep
    DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
      IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
      ZGT1GMVS(JIND,JFL)=GMVT1S(IPROMA,MGMVS1(JFL),JGPBLKS)
    ENDDO
  ENDDO

! fill ZGT1GFL from GFLT1 fields.
  ICPL=0
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT1GFL(JIND,JLEV,ICPL)=GFLT1(IPROMA,JLEV,YGFLC(JFL)%MP1,JGPBLKS)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS
!$OMP end parallel do

!*     2.2 Relaxation and doubly periodicisation.

! ky: externalisable part of coupling.
IF(LSPBDC) THEN
  ZGT3GMV(:,:,:) =0._JPRB
  ZGT3GMVS(:,:)=0._JPRB
  DO JFL=1,YGFL%NUMSPFLDS
    ZGT3GFL(:,:,JFL) =0._JPRB
  ENDDO
ELSEIF(LPREPSPBDC) THEN
  DO JFL=1,YYTGMVCPL%NDIM
    GMVT1(:,:,MGMV1(JFL),:)=0._JPRB
    ZGT1GMV(:,:,JFL)=0._JPRB
  ENDDO
  DO JFL=1,YYTGMVSCPL%NDIM
    GMVT1S(:,MGMVS1(JFL),:)=0._JPRB
    ZGT1GMVS(:,JFL)=0._JPRB
  ENDDO
  ICPL=0
  DO JFL=1,YGFL%NUMSPFLDS
    IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
      GFLT1(:,:,YGFLC(JFL)%MP1,:)=0._JPRB
      ZGT1GFL(:,:,ICPL)=0._JPRB
    ENDIF
  ENDDO
ENDIF
CALL ESRLXT1(NEDLST,NFLEVG,YYTGMVCPL%NDIM,YYTGMVSCPL%NDIM,NDIMCPL,&
 & EALFAGT3GMV,EALFAGT3GMVS,EALFAGT3GFL,&
 & ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV,ZGT1GMVS,ZGT1GFL)

!*     2.3 Update (GMVT1,GMVT1S,GFLT1) from (ZGT1GMV,ZGT1GMVS,ZGT1GFL).

!$OMP parallel do private(IPROMA,ICPL) schedule(dynamic,1)
DO JGPBLKS=1,NGPBLKS

  ! fill GMVT1 from ZGT1GMV fields.
!cdir noloopchg
  DO JFL=1,YYTGMVCPL%NDIM
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
        IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
        GMVT1(IPROMA,JLEV,MGMV1(JFL),JGPBLKS)=ZGT1GMV(JIND,JLEV,JFL)
      ENDDO
    ENDDO
  ENDDO

  ! fill GMVT1S from ZGT1GMVS fields.
!cdir noloopchg
  DO JFL=1,YYTGMVSCPL%NDIM
!cdir nodep
    DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
      IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
      GMVT1S(IPROMA,MGMVS1(JFL),JGPBLKS)=ZGT1GMVS(JIND,JFL)
    ENDDO
  ENDDO

! fill GFLT1 from ZGFLGMV fields.
  ICPL=0
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          GFLT1(IPROMA,JLEV,YGFLC(JFL)%MP1,JGPBLKS)=ZGT1GFL(JIND,JLEV,ICPL)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS
!$OMP end parallel do

!*     3. PROVIDES UPPER COUPLER AT CURRENT INSTANT
! Relaxation on the upper levels
IF(LUNBC) THEN
  IF (.NOT.LLNO_TIME_INTER) THEN

!*     3.1 Fill ZGT4GMV, ZGT4GMVS, ZGT4GFL from GMVUCPL, GMVSUCPL, GFLUCPL.

    CALL ESC2R(NGPTOT,NFLEVG,YYTGMVCPL%NDIMT,YYTGMVSCPL%NDIMT,0,ITIMLEV, &
     & NSTOP,NSTDFI,NSTDFIA,NSTEP,NETLS1,NEFRCL,LBIAS,LQCPL,LCCPL,LLTENC,LLALLTC,&
     & TSTEP,EWB,EWBDFIFW,EWBDFIBW,LDDFISTEP=LD_DFISTEP, &
     & PGMVCPL=GMVUCPL,PGMVSCPL=GMVSUCPL, &
     & PGT3GMV=ZGT4GMV,PGT3GMVS=ZGT4GMVS)
  ENDIF

!*     3.2 Compute linear terms, add them to (ZGT4GMV, ZGT4GMVS).

  IF(NCONF /= 701 .AND..NOT.LSPBDC) THEN
    CALL ESEIMPLS(GMGT4, ZGT4GMV,ZGT4GMVS)
  ENDIF

!*     4. UPPER RELAXATION, AND UPDATE ..T1 ARRAYS.

!$OMP parallel do private(IIND) schedule(dynamic,1)
  DO JGPBLKS=1,NGPBLKS

  ! fill ZGT1UGMV from GMVT1 fields.
!cdir noloopchg
    DO JFL=1,YYTGMVCPL%NDIM
!cdir noloopchg
      DO JLEV=1,NFLEVG
        DO JIND=1,NPROMA
          IIND=NPROMA*(JGPBLKS-1)+JIND
          IF(IIND <= NGPTOT) &
           &ZGT1UGMV(IIND,JLEV,JFL)=GMVT1(JIND,JLEV,MGMV1(JFL),JGPBLKS)
        ENDDO
      ENDDO
    ENDDO
  ENDDO ! JGPBLKS
!$OMP end parallel do

!*     4.2 Relaxation upper boundary

  CALL ESURLXT1(NGPTOT,NFLEVG,YYTGMVCPL%NDIM,0,&
   & EALFAU_GMV,EALFAU_GFL,&
   & ZGT4GMV,ZGT3GFL,ZGT1UGMV,ZGT1GFL)

!*     4.3 Update (GMVT1,GFLT1) from (ZGT1UGMV,ZGT1UGFL).

!$OMP parallel do private(IIND) schedule(dynamic,1)
  DO JGPBLKS=1,NGPBLKS

  ! fill GMVT1 from ZGT1UGMV fields.
!cdir noloopchg
    DO JFL=1,YYTGMVCPL%NDIM
!cdir noloopchg
      DO JLEV=1,NFLEVG
        DO JIND=1,NPROMA
          IIND=(JGPBLKS-1)*NPROMA+JIND
          IF(IIND <= NGPTOT) THEN
             GMVT1(JIND,JLEV,MGMV1(JFL),JGPBLKS)=&
             &ZGT1UGMV(IIND,JLEV,JFL)
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDDO ! JGPBLKS
!$OMP end parallel do
ENDIF

! "time stepping" for coupled grid-point GFL fields (must go in STEPO and STEPOTL).
!$OMP parallel do
DO JFL=1,YGFL%NUMFLDS
  IF(YGFLC(JFL)%LGP.AND.YGFLC(JFL)%LT1) THEN
    IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN
      GFL(:,:,YGFLC(JFL)%MP,:) = GFLT1(:,:,YGFLC(JFL)%MP1,:)
    ENDIF
  ENDIF
ENDDO
!$OMP end parallel do

CALL GSTATS(1847,1)

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1
