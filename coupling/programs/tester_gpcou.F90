PROGRAM TESTER_GPCOU

!**** *TESTER_GPCOU* - tester for grid-point coupling

!     Purpose.
!     --------

!**   Interface.
!     ----------

!     Author.
!     -------
!      K. Yessad (Sep 2012)

!     Modifications.
! ----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

! ----------------------------------------------------------------------------

IMPLICIT NONE
 
INTEGER(KIND=JPIM),PARAMETER :: JP_NEDLST=12
INTEGER(KIND=JPIM),PARAMETER :: JP_NFLEVG=2
INTEGER(KIND=JPIM),PARAMETER :: JP_NSWAPS=3
INTEGER(KIND=JPIM),PARAMETER :: JP_NGMV=2
INTEGER(KIND=JPIM),PARAMETER :: JP_NGMVS=1
INTEGER(KIND=JPIM),PARAMETER :: JP_NGFL=3

INTEGER(KIND=JPIM) :: I_NEDLST,I_NFLEVG,I_NGMV,I_NGMVS,I_NGFL
INTEGER(KIND=JPIM) :: ITIMLEV,ISWAP1,ISWAP2,ISWAP3
INTEGER(KIND=JPIM) :: I_NSTAR2,I_NSTOP,I_NSTEP
INTEGER(KIND=JPIM) :: I_NETLS1,I_NETLS2,I_NEFRCL
INTEGER(KIND=JPIM) :: JSTEP

! fields to be coupled:
REAL(KIND=JPRB)  :: ZGT1GMV(JP_NEDLST,JP_NFLEVG,JP_NGMV)
REAL(KIND=JPRB)  :: ZGT1GMVS(JP_NEDLST,JP_NGMVS)
REAL(KIND=JPRB)  :: ZGT1GFL(JP_NEDLST,JP_NFLEVG,JP_NGFL)

! couplers at instant "t" after calling ESC2R:
REAL(KIND=JPRB)  :: ZGT3GMV(JP_NEDLST,JP_NFLEVG,JP_NGMV)
REAL(KIND=JPRB)  :: ZGT3GMVS(JP_NEDLST,JP_NGMVS)
REAL(KIND=JPRB)  :: ZGT3GFL(JP_NEDLST,JP_NFLEVG,JP_NGFL)

! couplers at coupling instants:
REAL(KIND=JPRB)  :: ZGMVCPL(JP_NEDLST,JP_NFLEVG,JP_NGMV,JP_NSWAPS)
REAL(KIND=JPRB)  :: ZGMVSCPL(JP_NEDLST,JP_NGMVS,JP_NSWAPS)
REAL(KIND=JPRB)  :: ZGFLCPL(JP_NEDLST,JP_NFLEVG,JP_NGFL,JP_NSWAPS)

! coupling coefficients:
REAL(KIND=JPRB)  :: ZEALFAGT3GMV(JP_NEDLST,JP_NGMV)
REAL(KIND=JPRB)  :: ZEALFAGT3GMVS(JP_NEDLST,JP_NGMVS)
REAL(KIND=JPRB)  :: ZEALFAGT3GFL(JP_NEDLST,JP_NGFL)

LOGICAL :: LLBIAS,LLESWLS,LLQCPL
LOGICAL :: LLTENC,LLALLTC
REAL(KIND=JPRB) :: Z_TSTEP
REAL(KIND=JPRB) :: ZEWB1,ZEWB2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

INTERFACE
#include "esc2r.h"
#include "esrlxt1.h"
END INTERFACE

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TESTER_GPCOU',0,ZHOOK_HANDLE)
! ----------------------------------------------------------------------------

! Example provided:
! * Coupling zone: 12 points.
! * Two levels.
! * 2 GMV, 1 GMVS, 3 GFL variables.
! * We are in a (foreward) model loop (no initialisation)
! * For temporal linear interpolation,
!   coupling fields are provided at instants 8 and 16,
!   coupling is done at instants 8, 10, 12, 14.
! * For temporal quadratic interpolation,
!   coupling fields are provided at instants 0, 8 and 16,
!   coupling is done at instants 2, 4, 6, 8, 10.

I_NEDLST=JP_NEDLST
I_NFLEVG=JP_NFLEVG
I_NGMV=JP_NGMV
I_NGMVS=JP_NGMVS
I_NGFL=JP_NGFL
ITIMLEV=1
I_NSTAR2=0
I_NSTOP=24
I_NEFRCL=8
LLBIAS=.FALSE.
LLESWLS=.FALSE.
LLTENC=.FALSE.
LLALLTC=.FALSE.
Z_TSTEP=1.0_JPRB

ZEALFAGT3GMV( 1,:)=1.0_JPRB
ZEALFAGT3GMV( 2,:)=0.8_JPRB
ZEALFAGT3GMV( 3,:)=0.6_JPRB
ZEALFAGT3GMV( 4,:)=0.4_JPRB
ZEALFAGT3GMV( 5,:)=0.2_JPRB
ZEALFAGT3GMV( 6,:)=0.0_JPRB
ZEALFAGT3GMV( 7,:)=0.0_JPRB
ZEALFAGT3GMV( 8,:)=0.2_JPRB
ZEALFAGT3GMV( 9,:)=0.4_JPRB
ZEALFAGT3GMV(10,:)=0.6_JPRB
ZEALFAGT3GMV(11,:)=0.8_JPRB
ZEALFAGT3GMV(12,:)=1.0_JPRB

ZEALFAGT3GMVS( 1,:)=1.0_JPRB
ZEALFAGT3GMVS( 2,:)=0.8_JPRB
ZEALFAGT3GMVS( 3,:)=0.6_JPRB
ZEALFAGT3GMVS( 4,:)=0.4_JPRB
ZEALFAGT3GMVS( 5,:)=0.2_JPRB
ZEALFAGT3GMVS( 6,:)=0.0_JPRB
ZEALFAGT3GMVS( 7,:)=0.0_JPRB
ZEALFAGT3GMVS( 8,:)=0.2_JPRB
ZEALFAGT3GMVS( 9,:)=0.4_JPRB
ZEALFAGT3GMVS(10,:)=0.6_JPRB
ZEALFAGT3GMVS(11,:)=0.8_JPRB
ZEALFAGT3GMVS(12,:)=1.0_JPRB

ZEALFAGT3GFL( 1,:)=1.0_JPRB
ZEALFAGT3GFL( 2,:)=0.7_JPRB
ZEALFAGT3GFL( 3,:)=0.4_JPRB
ZEALFAGT3GFL( 4,:)=0.1_JPRB
ZEALFAGT3GFL( 5,:)=0.0_JPRB
ZEALFAGT3GFL( 6,:)=0.0_JPRB
ZEALFAGT3GFL( 7,:)=0.0_JPRB
ZEALFAGT3GFL( 8,:)=0.0_JPRB
ZEALFAGT3GFL( 9,:)=0.1_JPRB
ZEALFAGT3GFL(10,:)=0.4_JPRB
ZEALFAGT3GFL(11,:)=0.7_JPRB
ZEALFAGT3GFL(12,:)=1.0_JPRB

! ----------------------------------------------------------------------------
! TEST OF LINEAR TEMPORAL INTERPOLATIONS:
! ----------------------------------------------------------------------------

WRITE(NULOUT,*) ""
WRITE(NULOUT,*) " TESTER_GPCOU: TEST GP COUPLING WITH LINEAR TEMPORAL INTERPOLATION"
WRITE(NULOUT,*) ""

LLQCPL=.FALSE.
ISWAP1=1 ! for value at instant 8
ISWAP2=2 ! for value at instant 16
ZGMVCPL(:,:,:,ISWAP1)=1.9_JPRB
ZGMVCPL(:,:,:,ISWAP2)=1.1_JPRB
ZGMVSCPL(:,:,ISWAP1)=10.9_JPRB
ZGMVSCPL(:,:,ISWAP2)=10.1_JPRB
ZGFLCPL(:,:,:,ISWAP1)=100.9_JPRB
ZGFLCPL(:,:,:,ISWAP2)=100.1_JPRB

DO JSTEP=8,14,2

  I_NETLS1=8
  I_NETLS2=16
  I_NSTEP=JSTEP

  IF((I_NSTEP == I_NSTOP).AND.(I_NSTEP == I_NETLS2))THEN
    IF (LLQCPL) THEN
      ZEWB2=REAL(I_NEFRCL,JPRB)
      ZEWB1=ZEWB2**2
    ELSE
      ZEWB1=0.0_JPRB
      ZEWB2=1.0_JPRB
    ENDIF
  ELSE
    IF (LLQCPL) THEN
      ZEWB2=REAL(I_NSTEP-I_NETLS1,JPRB)
      ZEWB1=ZEWB2**2
    ELSE
      ZEWB1=REAL(I_NETLS2-I_NSTEP,JPRB)/REAL(I_NEFRCL,JPRB)
      ZEWB2=REAL(I_NSTEP-I_NETLS1,JPRB)/REAL(I_NEFRCL,JPRB)
    ENDIF
  ENDIF

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A,I4)') " JSTEP=",JSTEP
  WRITE(NULOUT,'(A,E20.14,A,E20.14)') " ZEWB1=",ZEWB1," ZEWB2=",ZEWB2

  !------------------------------------------------------------------------------

  !*     L1. PROVIDES COUPLER AT CURRENT INSTANT
  !         -----------------------------------

  !*     L1.1 Fill ZGT3GMV, ZGT3GMVS, ZGT3GFL from ZGMVCPL, ZGMVSCPL, ZGFLCPL.

  ! Provides temporally interpolated couplers for GMV, GMVS and GFL.
  CALL ESC2R(I_NEDLST,I_NFLEVG,I_NGMV,I_NGMVS,I_NGFL,ITIMLEV, &
   & I_NSTAR2,I_NSTEP,I_NETLS1,I_NEFRCL,LLBIAS,LLESWLS,LLQCPL,LLTENC,LLALLTC,&
   & Z_TSTEP,ZEWB1,ZEWB2, &
   & PGMVCPL=ZGMVCPL,PGMVSCPL=ZGMVSCPL,PGFLCPL=ZGFLCPL,&
   & PGT3GMV=ZGT3GMV,PGT3GMVS=ZGT3GMVS,PGT3GFL=ZGT3GFL)

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A)') " ZGT3GMV="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GMV(:,:,:)
  WRITE(NULOUT,'(A)') " ZGT3GMVS="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GMVS(:,:)
  WRITE(NULOUT,'(A)') " ZGT3GFL="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GFL(:,:,:)

  !------------------------------------------------------------------------------

  !*     L2. RELAXATION, AND UPDATE ..T1 ARRAYS.
  !         -----------------------------------

  !*     L2.1 Fill ZGT1GMV.

  ZGT1GMV(:,:,:)=1.0_JPRB
  ZGT1GMVS(:,:)=10.0_JPRB
  ZGT1GFL(:,:,:)=100.0_JPRB
 
  !*     L2.2 Relaxation and doubly periodicisation.

  CALL ESRLXT1(I_NEDLST,I_NFLEVG,I_NGMV,I_NGMVS,I_NGFL,&
   & ZEALFAGT3GMV,ZEALFAGT3GMVS,ZEALFAGT3GFL,&
   & ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV,ZGT1GMVS,ZGT1GFL)

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A)') " ZGT1GMV="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GMV(:,:,:)
  WRITE(NULOUT,'(A)') " ZGT1GMVS="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GMVS(:,:)
  WRITE(NULOUT,'(A)') " ZGT1GFL="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GFL(:,:,:)

  !------------------------------------------------------------------------------

ENDDO ! JSTEP

! ----------------------------------------------------------------------------
! TEST OF QUADRATIC TEMPORAL INTERPOLATIONS:
! ----------------------------------------------------------------------------

WRITE(NULOUT,*) ""
WRITE(NULOUT,*) " TESTER_GPCOU: TEST GP COUPLING WITH QUADRATIC TEMPORAL INTERPOLATION"
WRITE(NULOUT,*) ""

LLQCPL=.TRUE.
ISWAP1=1 ! for value at instant 0
ISWAP2=2 ! for value at instant 8
ISWAP3=3 ! for value at instant 16
ZGMVCPL(:,:,:,ISWAP1)=2.5_JPRB
ZGMVCPL(:,:,:,ISWAP2)=1.9_JPRB
ZGMVCPL(:,:,:,ISWAP3)=1.1_JPRB
ZGMVSCPL(:,:,ISWAP1)=11.5_JPRB
ZGMVSCPL(:,:,ISWAP2)=10.9_JPRB
ZGMVSCPL(:,:,ISWAP3)=10.1_JPRB
ZGFLCPL(:,:,:,ISWAP1)=101.5_JPRB
ZGFLCPL(:,:,:,ISWAP2)=100.9_JPRB
ZGFLCPL(:,:,:,ISWAP3)=100.1_JPRB

DO JSTEP=2,10,2

  I_NSTEP=JSTEP
  IF (JSTEP >=8) THEN
    I_NETLS1=8
    I_NETLS2=16
  ELSE
    I_NETLS1=0
    I_NETLS2=8
  ENDIF

  IF((I_NSTEP == I_NSTOP).AND.(I_NSTEP == I_NETLS2))THEN
    IF (LLQCPL) THEN
      ZEWB2=REAL(I_NEFRCL,JPRB)
      ZEWB1=ZEWB2**2
    ELSE
      ZEWB1=0.0_JPRB
      ZEWB2=1.0_JPRB
    ENDIF
  ELSE
    IF (LLQCPL) THEN
      ZEWB2=REAL(I_NSTEP-I_NETLS1,JPRB)
      ZEWB1=ZEWB2**2
    ELSE
      ZEWB1=REAL(I_NETLS2-I_NSTEP,JPRB)/REAL(I_NEFRCL,JPRB)
      ZEWB2=REAL(I_NSTEP-I_NETLS1,JPRB)/REAL(I_NEFRCL,JPRB)
    ENDIF
  ENDIF

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A,I4)') " JSTEP=",JSTEP
  WRITE(NULOUT,'(A,E20.14,A,E20.14)') " ZEWB1=",ZEWB1," ZEWB2=",ZEWB2

  !------------------------------------------------------------------------------

  !*     Q1. PROVIDES COUPLER AT CURRENT INSTANT
  !         -----------------------------------

  !*     Q1.1 Fill ZGT3GMV, ZGT3GMVS, ZGT3GFL from ZGMVCPL, ZGMVSCPL, ZGFLCPL.

  ! Provides temporally interpolated couplers for GMV, GMVS and GFL.
  CALL ESC2R(I_NEDLST,I_NFLEVG,I_NGMV,I_NGMVS,I_NGFL,ITIMLEV, &
   & I_NSTAR2,I_NSTEP,I_NETLS1,I_NEFRCL,LLBIAS,LLESWLS,LLQCPL,LLTENC,LLALLTC,&
   & Z_TSTEP,ZEWB1,ZEWB2, &
   & PGMVCPL=ZGMVCPL,PGMVSCPL=ZGMVSCPL,PGFLCPL=ZGFLCPL,&
   & PGT3GMV=ZGT3GMV,PGT3GMVS=ZGT3GMVS,PGT3GFL=ZGT3GFL)

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A)') " ZGT3GMV="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GMV(:,:,:)
  WRITE(NULOUT,'(A)') " ZGT3GMVS="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GMVS(:,:)
  WRITE(NULOUT,'(A)') " ZGT3GFL="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT3GFL(:,:,:)

  !------------------------------------------------------------------------------

  !*     Q2. RELAXATION, AND UPDATE ..T1 ARRAYS.
  !         -----------------------------------

  !*     Q2.1 Fill ZGT1GMV.

  ZGT1GMV(:,:,:)=1.0_JPRB
  ZGT1GMVS(:,:)=10.0_JPRB
  ZGT1GFL(:,:,:)=100.0_JPRB
 
  !*     Q2.2 Relaxation and doubly periodicisation.

  CALL ESRLXT1(I_NEDLST,I_NFLEVG,I_NGMV,I_NGMVS,I_NGFL,&
   & ZEALFAGT3GMV,ZEALFAGT3GMVS,ZEALFAGT3GFL,&
   & ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV,ZGT1GMVS,ZGT1GFL)

  WRITE(NULOUT,*) ""
  WRITE(NULOUT,'(A)') " ZGT1GMV="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GMV(:,:,:)
  WRITE(NULOUT,'(A)') " ZGT1GMVS="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GMVS(:,:)
  WRITE(NULOUT,'(A)') " ZGT1GFL="
  WRITE(NULOUT,'(12(1X,E11.5))') ZGT1GFL(:,:,:)

  !------------------------------------------------------------------------------

ENDDO ! JSTEP

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TESTER_GPCOU',1,ZHOOK_HANDLE)
END PROGRAM TESTER_GPCOU
