SUBROUTINE ECOUPL1AD

!**** *ECOUPL1AD* - Control routine for ad t1 coupling (caller of elscot1ad)

!     Purpose.   Calls t1 coupling (adjoint)
!     --------

!**   Interface.
!     ----------
!        *CALL* *ECOUPL1AD ()

!     Author.
!     -------
!       G. Radnoti
!       Original : 01-03-12

!     Modifications.
!      G. Radnoti: bug correction: mandatory argument KPTRGP
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!      P. Termonia 03-04-03 : implement Radnoti's new coupling design
!      C. Soci     03-05-23 : pruning
!      R. Brozkova 03-05-17: implement coupling of GPUA arrays
!      G. Radnoti  03-10-07: adaptation to GMV-GFL structure
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C.Fischer: 04-03-08: debug for new gfl dataflow (by the way, I was
!                             the original author of this routine ...)
!      K. Yessad   May 2010: Reorganise code to allow future externalisation.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (May 2012): externalisation of coupling.
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      B. Bochenek (Oct 2013) use of ELBC3_MOD removed
! ----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NSTOP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYN   , ONLY : YRDYN
USE YOMCT3   , ONLY : NSTEP
USE YOMINI   , ONLY : LBIAS
USE YOM_YGFL , ONLY : YGFL
USE YOMGFL   , ONLY : YRGFL
USE YOMGMV   , ONLY : YRGMV
USE ELBC0A_MOD,ONLY : LQCPL    ,NECOAD
USE ELBC0B_MOD,ONLY : NDIMCPL  ,NEDLST   ,GMGT3    ,EALFAGT3GMV,EALFAGT3GMVS,EALFAGT3GFL,&
 & NIND_LIST, NIND_LEN ,NEFRCL   ,GMVCPL   ,GMVSCPL  ,GFLCPL   ,&
 & YYTGMVCPL,MGMV1     ,YYTGMVSCPL,MGMVS1  ,EWB
 
! ----------------------------------------------------------------------------

IMPLICIT NONE
 
INTEGER(KIND=JPIM) :: JGPBLKS,IPROMA,JIND,ICPL,JFL,JLEV
INTEGER(KIND=JPIM) :: ITIMLEV

REAL(KIND=JPRB)  :: ZGT1GMV(NEDLST,YRDIMV%NFLEVG,YYTGMVCPL%NDIM),ZGT1GMVS(NEDLST,YYTGMVSCPL%NDIM)
REAL(KIND=JPRB)  :: ZGT1GFL(NEDLST,YRDIMV%NFLEVG,NDIMCPL)
REAL(KIND=JPRB)  :: ZGT3GMV(NEDLST,YRDIMV%NFLEVG,YYTGMVCPL%NDIMT),ZGT3GMVS(NEDLST,YYTGMVSCPL%NDIMT)
REAL(KIND=JPRB)  :: ZGT3GFL(NEDLST,YRDIMV%NFLEVG,NDIMCPL)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "esc2rad.h"
#include "esrlxt1ad.h"

#include "eseimplsad.intfb.h"

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1AD',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & GMVT1=>YRGMV%GMVT1, GMVT1S=>YRGMV%GMVT1S, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPBLKS=>YRDIM%NGPBLKS, &
 & TSTEP=>YRDYN%TSTEP)
! ----------------------------------------------------------------------------

!*     2. RELAXATION, AND UPDATE ..T1 ARRAYS.
!         -----------------------------------

! Horizontal derivatives are not useful in this part of calculations.

!*     2.3 Update (GMVT1,GMVT1S,GFLT1) from (ZGT1GMV,ZGT1GMVS,ZGT1GFL).

! initialization by a large negative number
ZGT1GMV(1:NEDLST,1:NFLEVG,1:YYTGMVCPL%NDIM)=-9999_JPRB
ZGT1GMVS(1:NEDLST,1:YYTGMVSCPL%NDIM)=-9999_JPRB
ZGT1GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=-9999_JPRB

DO JGPBLKS=1,NGPBLKS

  ! * GMV:
  DO JFL=1,YYTGMVCPL%NDIM
    DO JLEV=1,NFLEVG
      DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
        IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
        ZGT1GMV(JIND,JLEV,JFL)=GMVT1(IPROMA,JLEV,MGMV1(JFL),JGPBLKS)
        GMVT1(IPROMA,JLEV,MGMV1(JFL),JGPBLKS)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO

  ! * GMVS:
  DO JFL=1,YYTGMVSCPL%NDIM
    DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
      IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
      ZGT1GMVS(JIND,JFL)=GMVT1S(IPROMA,MGMVS1(JFL),JGPBLKS)
      GMVT1S(IPROMA,MGMVS1(JFL),JGPBLKS)=0.0_JPRB
    ENDDO
  ENDDO

  ! * GFL:
  ICPL=0
  DO JFL=1,YGFL%NUMFLDS
    IF (YGFL%YCOMP(JFL)%NCOUPLING==1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT1GFL(JIND,JLEV,ICPL)=YRGFL%GFLT1(IPROMA,JLEV,YGFL%YCOMP(JFL)%MP1,JGPBLKS)
          YRGFL%GFLT1(IPROMA,JLEV,YGFL%YCOMP(JFL)%MP1,JGPBLKS) = 0.0_JPRB
        ENDDO
      ENDDO
    ELSEIF (YGFL%YCOMP(JFL)%NCOUPLING==-1) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          ZGT1GFL(JIND,JLEV,ICPL)=YGFL%YCOMP(JFL)%REFVALC
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS

!*     2.2 Relaxation and doubly periodicisation.

ZGT3GMV(:,:,:)=0.0_JPRB
ZGT3GMVS(:,:)=0.0_JPRB
ZGT3GFL(:,:,:)=0.0_JPRB

! ky: externalisable part of coupling.
CALL ESRLXT1AD(NEDLST,NFLEVG,YYTGMVCPL%NDIM,YYTGMVSCPL%NDIM,NDIMCPL,&
 & EALFAGT3GMV,EALFAGT3GMVS,EALFAGT3GFL,&
 & ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV,ZGT1GMVS,ZGT1GFL)

!*     2.1 Fill (ZGT1GMV,ZGT1GMVS,ZGT1GFL) from (GMVT1,GMVT1S,GFLT1).

DO JGPBLKS=1,NGPBLKS

  ! * GMV:
  DO JFL=1,YYTGMVCPL%NDIM
    DO JLEV=1,NFLEVG
      DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
        IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
        GMVT1(IPROMA,JLEV,MGMV1(JFL),JGPBLKS)=ZGT1GMV(JIND,JLEV,JFL)
      ENDDO
    ENDDO
  ENDDO

  ! * GMVS:
  DO JFL=1,YYTGMVSCPL%NDIM
    DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
      IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
      GMVT1S(IPROMA,MGMVS1(JFL),JGPBLKS)=ZGT1GMVS(JIND,JFL)
    ENDDO
  ENDDO

  ! * GFL:
  ICPL=0
  DO JFL=1,YGFL%NUMFLDS
    IF (.NOT.(YGFL%YCOMP(JFL)%NCOUPLING==0)) THEN
      ICPL=ICPL+1
      DO JLEV=1,NFLEVG
        DO JIND=NIND_LEN(JGPBLKS-1)+1,NIND_LEN(JGPBLKS)
          IPROMA=NIND_LIST(JIND-NIND_LEN(JGPBLKS-1),JGPBLKS)
          YRGFL%GFLT1(IPROMA,JLEV,YGFL%YCOMP(JFL)%MP1,JGPBLKS)=ZGT1GFL(JIND,JLEV,ICPL)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDDO ! JGPBLKS

!------------------------------------------------------------------------------

!*     1. PROVIDES COUPLER AT CURRENT INSTANT
!         -----------------------------------

! Horizontal derivatives are useful in this part of calculations.

!*     1.2 Compute linear terms, add them to (ZGT3GMV, ZGT3GMVS, ZGT3GFL).

! ky: non-externalisable part of coupling.
CALL ESEIMPLSAD(GMGT3,ZGT3GMV,ZGT3GMVS)

!*     1.1 Fill ZGT3GMV, ZGT3GMVS, ZGT3GFL from GMVCPL, GMVSCPL, GFLCPL.

IF (NECOAD == -1) THEN
  ITIMLEV=1
  ! ky: externalisable part of coupling.
  CALL ESC2RAD(NEDLST,NFLEVG,YYTGMVCPL%NDIMT,YYTGMVSCPL%NDIMT,NDIMCPL,ITIMLEV, &
   & NSTOP,NEFRCL,NSTEP,LBIAS,LQCPL,TSTEP, EWB,&
   & PGMVCPL=GMVCPL,PGMVSCPL=GMVSCPL,PGFLCPL=GFLCPL,&
   & PGT3GMV=ZGT3GMV,PGT3GMVS=ZGT3GMVS,PGT3GFL=ZGT3GFL)
ENDIF

! ----------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOUPL1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1AD 
