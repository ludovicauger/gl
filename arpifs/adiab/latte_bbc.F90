SUBROUTINE LATTE_BBC(YDGEOMETRY,YDGMV, &
 ! --- INPUT --------------------------------------------------
 & YDML_DYN,KST,KPROF,PDTS2,PESGP,PESGM,PDBBC,PRDPHI,PRDLR,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PGWS,PGMVS,PGMV,&
 ! --- OUTPUT -------------------------------------------------
 & PB1,PB2)

!------------------------------------------------------------------------------
!**** *LATTE_BBC*   Semi-Lagrangian scheme for NH model.
!                   Computation of the t and t-dt useful quantities
!                   at grid-points.
!                   Additional variables required in the NH
!                   vertical divergence variable when (LRDBBC,LGWADV)=(T,F).

!                   Remark: this routine must not be called for LGWADV=T
!                   because the additional quantities to be interpolated
!                   computed in this routine are useless if LGWADV=T.
!                   When LGWADV=T, [Gw]_surf(t+dt) is computed by a diagnostic
!                   relationship in routine LAPINEB, using some provisional
!                   "(U,V)(t+dt)" data available after the interpolations.

! Purpose
! -------

! Interface
! ---------
!   INPUT:
!     KST         - first element of work.
!     KPROF       - depth of work.
!     PDTS2       - 0.5*time step for the first time-integration step of
!                   a leap-frog scheme or all time-integration steps of
!                   a two-time level scheme; time step for the following
!                   time-integration steps of a leap-frog scheme.
!     PESGP       - (1 + uncentering factor).
!     PESGM       - (1 - uncentering factor).
!     PDBBC       - [D (r**2/a**2) (Gw)_surf / Dt]_adiab if lrwsdlr.and.lrwsdlr2=T.
!                   [D (Gw)_surf / Dt]_adiab otherwise.
!     PRDPHI      - pre/(Rd T prehyd [Delta log(prehyd)]) at t.
!     PRDLR       - array containing "r/a", "a/r", "grad(r/a)".

!   INPUT/OUTPUT:
!     PGWS        - (r**2/a**2)_surf [Gw]_surf at t if lrwsdlr.and.lrwsdlr2=T
!                   [Gw]_surf at t otherwise (LRDBBC only).
!     PGMVS       - GMVS variables at t-dt and t.
!     PGMV        - GMV variables at t-dt and t.

!   OUTPUT:
!     PB1         - "SLBUF1" buffer for interpolations.
!     PB2         - "SLBUF2" buffer.

! Externals
! ---------
!   none
!   Called by LACDYN.

! Method
! ------

! Reference
! ---------
!   Arpege documentation about semi-Lagrangian scheme.

! Author
! ------
!      Aug-2003 P. SMOLIKOVA, K. YESSAD

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   12-Jan-2005 K. Yessad
!    - memory transfer PGWS <-> PGWST9 moved from LACDYN to LATTE_BBC.
!    - test (.NOT.LGWADV) moved in LACDYN.
!    - some other cleanings.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Aug 2008): simplify XIDT treatment with PC + cleanings
!   K. Yessad Aug 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Dec 2009): LRWSDLR=T in NH model for LGWADV=F.
!   K. Yessad (Oct 2013): allow NESC without ICI-PC scheme.
!   K. Yessad (July 2014): Move some variables, rename some variables.
! End Modifications
!------------------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LTWOTL
USE YOMCT3             , ONLY : NSTEP
USE YOMDYNA            , ONLY : LRWSDLR, LRWSDLR2, LPC_FULL, LPC_CHEAP, LNESC, LSETTLS
USE PAR_RDLR           , ONLY : JP_RSAF, JP_DIMR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(YDGEOMETRY%YRDIM%NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR(YDGEOMETRY%YRDIM%NPROMDLR,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWS(YDGEOMETRY%YRDIM%NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2)
!     -------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV,JROF

LOGICAL :: LLCT,LLCTC
REAL(KIND=JPRB) :: ZRDPHI(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTE_BBC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDDYN=>YDML_DYN%YRDYN,YDPTRSLB1=>YDML_DYN%YRPTRSLB1,YDPTRSLB2=>YDML_DYN%YRPTRSLB2)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NPROMDLR=>YDDIM%NPROMDLR, &
 & NPROMNH=>YDDIM%NPROMNH, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT9=>YDGMV%YT9, &
 & MSLB1DBBC9=>YDPTRSLB1%MSLB1DBBC9, MSLB1DPHI9=>YDPTRSLB1%MSLB1DPHI9, &
 & MSLB1GWS9=>YDPTRSLB1%MSLB1GWS9, NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & MSLB2DBBC1=>YDPTRSLB2%MSLB2DBBC1, MSLB2DPHI1=>YDPTRSLB2%MSLB2DPHI1, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

!*       1.   Preliminary initializations.

LLCT = LPC_FULL .AND. NCURRENT_ITER > 0  ! corrector step
LLCTC= LPC_CHEAP .AND. NCURRENT_ITER > 0

IF (LRWSDLR.AND..NOT.LRWSDLR2) THEN
  ! compute "(r**2/a**2) pre / (Rd T prehyd delta)" in ZRDPHI.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZRDPHI(JROF,JLEV)=&
       & PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF)*PRDPHI(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  ! compute "pre / (Rd T prehyd delta)" in ZRDPHI.
  ZRDPHI(KST:KPROF,1:NFLEVG)=PRDPHI(KST:KPROF,1:NFLEVG)
ENDIF

!     ------------------------------------------------------------------

!*       2.   2TLSL scheme.

IF (LTWOTL) THEN

  ! * SL2TL:

  IF( .NOT.LLCT )THEN

    !############################################
    ! 2.1 Predictor for LPC_FULL,
    !     or case NSITER=0.
    !############################################

    IF (LPC_CHEAP.AND.(.NOT.LNESC)) THEN
      ! LPC_CHEAP=T is currently coded for LNESC only
      !  (for LNESC=F interpolated quantities are not the same ones
      !  at the predictor and corrector steps, and the LPC_CHEAP code
      !  currently assumes that they are identical).
      CALL ABOR1('LATTE_BBC: If LPC_CHEAP=T, LNESC should be T')
    ENDIF

    ! * Save PGWS in PGMVS(.,YT9%MGWS):
    IF (LPC_FULL) PGMVS(KST:KPROF,YT9%MGWS)=PGWS(KST:KPROF)

    ! * Calculation of "DPHIT1" and "DBBCT1":
    IF ((NSTEP <= 0).OR.LNESC.OR.LSETTLS) THEN
      DO JROF=KST,KPROF
        PB2(JROF,MSLB2DPHI1)=PESGP*ZRDPHI(JROF,NFLEVG)
        PB2(JROF,MSLB2DBBC1)=PESGP*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,NFLEVG))
      ENDDO
    ELSE
      ! * remaining case: lsettls=false, lnesc=false.
      DO JROF=KST,KPROF
        PB2(JROF,MSLB2DPHI1)=PESGP*&
         & (1.5_JPRB*ZRDPHI(JROF,NFLEVG)-0.5_JPRB*PGMV(JROF,NFLEVG,YT9%MDPHI))
        PB2(JROF,MSLB2DBBC1)=PESGP*&
         & (1.5_JPRB*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,NFLEVG))&
         & -0.5_JPRB*PDTS2*PGMVS(JROF,YT9%MDBBC)*PGMV(JROF,NFLEVG,YT9%MDPHI))
      ENDDO
    ENDIF

    ! * Calculation of PB1(.,MSLB1DPHI9) and PB1(.,MSLB1DBBC9):
    IF ((NSTEP <= 0).OR.LNESC) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PB1(JROF,MSLB1DPHI9+JLEV-NFLSA)=PESGM*ZRDPHI(JROF,JLEV)
          PB1(JROF,MSLB1DBBC9+JLEV-NFLSA)=&
           & PESGM*PDTS2*PDBBC(JROF)*ZRDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ELSEIF (LSETTLS) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PB1(JROF,MSLB1DPHI9+JLEV-NFLSA)=(1.0_JPRB+PESGM)*ZRDPHI(JROF,JLEV)&
           & -PGMV(JROF,JLEV,YT9%MDPHI)
          PB1(JROF,MSLB1DBBC9+JLEV-NFLSA)=&
           & (1.0_JPRB+PESGM)*PDTS2*PDBBC(JROF)*ZRDPHI(JROF,JLEV)&
           & -PDTS2*PGMVS(JROF,YT9%MDBBC)*PGMV(JROF,JLEV,YT9%MDPHI)
        ENDDO
      ENDDO
    ELSE
      ! * remaining case: lsettls=false, lnesc=false.
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PB1(JROF,MSLB1DPHI9+JLEV-NFLSA)=PESGM*&
           & (1.5_JPRB*ZRDPHI(JROF,JLEV)-0.5_JPRB*PGMV(JROF,JLEV,YT9%MDPHI))
          PB1(JROF,MSLB1DBBC9+JLEV-NFLSA)=PESGM*&
           & (1.5_JPRB*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,JLEV))&
           & -0.5_JPRB*PDTS2*PGMVS(JROF,YT9%MDBBC)*PGMV(JROF,JLEV,YT9%MDPHI))
        ENDDO
      ENDDO
    ENDIF

    ! * Calculation of PB1(.,MSLB1GWS9):
    PB1(KST:KPROF,MSLB1GWS9)=PGWS(KST:KPROF)

    ! * Update t-dt arrays for next time step and corrector
    !   (PGMVS(.,YT9%MDBBC) and PGMV(.,.,YT9%MDPHI)).
    PGMVS(KST:KPROF,YT9%MDBBC)=PDBBC(KST:KPROF)
    PGMV(KST:KPROF,1:NFLEVG,YT9%MDPHI)=ZRDPHI(KST:KPROF,1:NFLEVG)

  ELSE

    !############################################
    ! 2.2 Corrector for LPC_FULL
    !############################################

    ! * Save PGMVS(.,YT9%MGWS) in PGWS:
    PGWS(KST:KPROF)=PGMVS(KST:KPROF,YT9%MGWS)

    ! * Calculation of "DPHIT1" and "DBBCT1":
    DO JROF=KST,KPROF
      PB2(JROF,MSLB2DPHI1)=PESGP*ZRDPHI(JROF,NFLEVG)
      PB2(JROF,MSLB2DBBC1)=PESGP*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,NFLEVG))
    ENDDO

    ! * Calculation of PB1(.,MSLB1DPHI9) and PB1(.,MSLB1DBBC9):
    IF (.NOT.LLCTC) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PB1(JROF,MSLB1DPHI9+JLEV-NFLSA)=PESGM*PGMV(JROF,JLEV,YT9%MDPHI)
          PB1(JROF,MSLB1DBBC9+JLEV-NFLSA)=&
           & PESGM*PDTS2*PGMVS(JROF,YT9%MDBBC)*PGMV(JROF,JLEV,YT9%MDPHI)
        ENDDO
      ENDDO
    ENDIF

    ! * Calculation of PB1(.,MSLB1GWS9):
    IF (.NOT.LLCTC) PB1(KST:KPROF,MSLB1GWS9)=PGMVS(KST:KPROF,YT9%MGWS)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.   3TLSL scheme.

IF (.NOT.LTWOTL) THEN

  ! * SL3TL:
  ! * Remark: the case LLCT is not yet coded.

  ! * Calculation of "DPHIT1" and "DBBCT1":
  DO JROF=KST,KPROF
    PB2(JROF,MSLB2DPHI1)=PESGP*ZRDPHI(JROF,NFLEVG)
    PB2(JROF,MSLB2DBBC1)=PESGP*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,NFLEVG))
  ENDDO

  ! * Calculation of PB1(.,MSLB1DPHI9) and PB1(.,MSLB1DBBC9):
  IF (.NOT.LLCT) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB1(JROF,MSLB1DPHI9+JLEV-NFLSA)=PESGM*ZRDPHI(JROF,JLEV)
        PB1(JROF,MSLB1DBBC9+JLEV-NFLSA)=&
         & PESGM*(PDTS2*PDBBC(JROF)*ZRDPHI(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

  ! * Calculation of PB1(.,MSLB1GWS9):
  IF (.NOT.LLCT) PB1(KST:KPROF,MSLB1GWS9)=PGWS(KST:KPROF)

ENDIF

!     ------------------------------------------------------------------

!*       4.   Final calculations.

! * Fill the jlev=kflev+1 and jlev=0 parts of PB1(.,MSLB1DPHI9)
!   and PB1(.,MSLB1DBBC9) with zeros
!   (as it is done for the other variables of "PB1" in routine LAVABO).
IF (.NOT.LLCTC) THEN
  PB1(KST:KPROF,MSLB1DPHI9)=0.0_JPRB
  PB1(KST:KPROF,MSLB1DPHI9+NFLEVG+1)=0.0_JPRB
  PB1(KST:KPROF,MSLB1DBBC9)=0.0_JPRB
  PB1(KST:KPROF,MSLB1DBBC9+NFLEVG+1)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LATTE_BBC',1,ZHOOK_HANDLE)
END SUBROUTINE LATTE_BBC

