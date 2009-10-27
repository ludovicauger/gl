SUBROUTINE ADJOBSENS(kiter,kmaxit,YDCGLWK,pwork,YDVAZX,YDVAZ0)

!     Purpose.
!     --------
!        Compute obs sensitivities using the adjoint of the approx
!        Kalman gain matrix provided by CONGRAD.

!     Author.
!     -------
!        Yannick Tremolet

!     Modifications.
!     --------------
!        Original : 22-Feb-2008
! ------------------------------------------------------------------

USE PARKIND1 , ONLY: JPIM     ,JPRB
USE YOMHOOK  , ONLY: LHOOK,   DR_HOOK
USE YOMVAR   , ONLY: NUPTRA, LMODERR, LINITCV, LJCDFI, MUPTRA
USE YOMCOSJO , ONLY: FJOADJ, FJOADJB, LADJOBS, MOBSENS
USE YOMCVA   , ONLY: YSCALP, NVA3D, NVA2D
USE YOMDIM   , ONLY: NFLEVL, NSPEC2
USE YOMDIMO  , ONLY: NOBTOT
USE YOMLUN   , ONLY: NULOUT
USE YOMJG    , ONLY: LSUBBG
USE YOMCT0   , ONLY: LGUESS
USE YOMMODEL_ERROR, ONLY: NSTEP_MODERR
USE TESTVAR_MIX, ONLY: LTESTADJB
USE MPL_MODULE, ONLY: MPL_ALLREDUCE
USE CONTROL_VECTORS

! ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) , INTENT(IN) :: kiter,kmaxit
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDCGLWK(kmaxit+1)
REAL(KIND=JPRB)     ,INTENT(IN) :: PWORK(kmaxit+1,4)
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZX
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZ0

TYPE(control_vector) :: YLVAZX, YLWORK
INTEGER(KIND=JPIM) :: jj,idum,isim4d,igrad,jgrad,jcomp,ii,il
LOGICAL :: LLA,LLB,LLC
REAL(KIND=JPRB) :: zx,zy,zz,zf,zp,zb
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sim4d.intfb.h"
#include "congrad_ad.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADJOBSENS',0,ZHOOK_HANDLE)

CALL allocate_ctlvec(YLVAZX)
CALL allocate_ctlvec(YLWORK)
ALLOCATE(FJOADJ(NOBTOT))
ALLOCATE(FJOADJB(NOBTOT))

LLA=LSUBBG
LLB=LGUESS
LLC=LJCDFI
LSUBBG=.false.
LGUESS=.false.
LJCDFI=.false.

! ------------------------------------------------------------------
! Test 1 based on properties of initial gradient
! ------------------------------------------------------------------

! Recompute initial Jo gradient
! -----------------------------
isim4d=2
zf=0.0_JPRB
MOBSENS=1

YLVAZX=0.0_JPRB
CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)
YLVAZX%data(:)=-YLWORK%data(:)

! Apply R^{-1}.H
! --------------
isim4d=2
zf=0.0_JPRB
MOBSENS=2
LADJOBS=.TRUE.
FJOADJ(:)=0.0_JPRB
FJOADJB(:)=0.0_JPRB

CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LADJOBS=.FALSE.

! Scalar product in control space
! -------------------------------
zx=DOT_PRODUCT(YLVAZX,YLVAZX,YSCALP)

! Scalar product in obs space
! ---------------------------
IF (SIZE(FJOADJ)>0) THEN  ! For single obs case
  zy = SUM(FJOADJ)
ELSE
  zy = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Print results
! -------------
write(NULOUT,'(A)')'Test adjoint obs. operator  1.234567890123456789'
write(NULOUT,'(A,ES25.18)')'Test adjoint H: <dF/dy,d>= ',zy
write(NULOUT,'(A,ES25.18)')'Test adjoint H: <dx,dx>  = ',zx
if ( abs(zx) > sqrt(tiny(zz)) ) then
  zz=abs((zy-zx)/zx)
  write(NULOUT,'(A,ES25.18)')'Test adjoint H: rel error= ',zz
else
  zz=abs(zy-zx)
  write(NULOUT,'(A,ES25.18)')'Test adjoint H: abs error= ',zz
endif
zp=zz/epsilon(zz)
WRITE(NULOUT,'(A,F8.1,A)')'Test adjoint H: the difference is ', &
 & zp,' times machine precision.'

! ------------------------------------------------------------------
! Test 2 based on properties of initial gradient
! ------------------------------------------------------------------

! Compute initial Jo gradient and save Hb
! ---------------------------------------
isim4d=2
zf=0.0_JPRB
MOBSENS=1
LTESTADJB=.true.
LSUBBG=.true.

YLVAZX=0.0_JPRB
CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LTESTADJB=.false.
LSUBBG=.false.

! Set input for test
! ------------------
YLVAZX%data(:)=-YLWORK%data(:)

! Scalar product in control space
! -------------------------------
zx=DOT_PRODUCT(YLVAZX,YLVAZX,YSCALP)

! Apply R^{-1}.H
! --------------
isim4d=2
zf=0.0_JPRB
MOBSENS=2
LADJOBS=.TRUE.
FJOADJ(:)=0.0_JPRB
FJOADJB(:)=0.0_JPRB

CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LADJOBS=.FALSE.

! Scalar product in obs space
! ---------------------------
IF (SIZE(FJOADJ)>0) THEN  ! For single obs case
  zy = SUM(FJOADJ)
ELSE
  zy = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Compute zb in obs space
! -----------------------
IF (SIZE(FJOADJB)>0) THEN  ! For single obs case
  zb = SUM(FJOADJB)
ELSE
  zb = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zb,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Print results
! -------------
write(NULOUT,'(A)')'Test adjoint obs. operator  1.234567890123456789'
write(NULOUT,'(A,ES25.18)')'Test adjoint H: <dF/dy,d>= ',zy
write(NULOUT,'(A,ES25.18)')'Test adjoint H: <dF/dy,b>= ',zb
write(NULOUT,'(A,ES25.18)')'Test adjoint H:<dF/dy,d+b>=',zy+zb
write(NULOUT,'(A,ES25.18)')'Test adjoint H: <dx,dx>  = ',zx
if ( abs(zx) > sqrt(tiny(zz)) ) then
  zz=abs((zy+zb-zx)/zx)
  write(NULOUT,'(A,ES25.18)')'Test adjoint H: rel error= ',zz
else
  zz=abs(zy+zb-zx)
  write(NULOUT,'(A,ES25.18)')'Test adjoint H: abs error= ',zz
endif
zp=zz/epsilon(zz)
WRITE(NULOUT,'(A,F8.1,A)')'Test adjoint H: the difference is ', &
 & zp,' times machine precision.'

! ------------------------------------------------------------------
!  Test adjoint of gain matrix ignoring outer loop effect
! ------------------------------------------------------------------

IF (MUPTRA>1) THEN
  CALL ABOR1('ADJOBSENS: Adjoint computation not yet ready for MUPTRA>1')
ELSE

! Test vector is partial increment
! --------------------------------
YLVAZX%data(:)=YDVAZX%data(:)-YDVAZ0%data(:)

! Scalar product in control space
! -------------------------------
zx=DOT_PRODUCT(YLVAZX,YLVAZX,YSCALP)

! Apply adjoint of minimisation matrix
! ------------------------------------
CALL CONGRAD_AD(YLVAZX,kmaxit,kiter,pwork,YDCGLWK)

! Apply R^{-1}.H
! --------------
isim4d=2
zf=0.0_JPRB
MOBSENS=1
LADJOBS=.TRUE.
FJOADJ(:)=0.0_JPRB

CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LADJOBS=.FALSE.

! Scalar product in obs space
! ---------------------------
IF (SIZE(FJOADJ)>0) THEN  ! For single obs case
  zy = SUM(FJOADJ)
ELSE
  zy = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Print results
! -------------
write(NULOUT,'(A)')'Test impact of obs.      1.234567890123456789'
write(NULOUT,'(A,ES25.18)')'Test impact: <dF/dy,d>= ',zy
write(NULOUT,'(A,ES25.18)')'Test impact: <dx,dx>  = ',zx
if ( abs(zx) > sqrt(tiny(zz)) ) then
  zz=abs((zy-zx)/zx)
  write(NULOUT,'(A,ES25.18)')'Test impact rel. error= ',zz
else
  zz=abs(zy-zx)
  write(NULOUT,'(A,ES25.18)')'Test impact abs. error= ',zz
endif
zp=zz/epsilon(zz)
WRITE(NULOUT,'(A,F8.1,A)')'Test impact: the difference is ', &
 & zp,' times machine precision.'

! ------------------------------------------------------------------
!  Test adjoint of gain matrix with outer loop effect
! ------------------------------------------------------------------

! Compute initial Jo gradient and save Hb
! ---------------------------------------
isim4d=2
zf=0.0_JPRB
MOBSENS=1
LTESTADJB=.true.
LSUBBG=.true.

YLVAZX=0.0_JPRB
CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LTESTADJB=.false.
LSUBBG=.false.

! Test vector is full increment
! --------------------------------
YLVAZX%data(:)=YDVAZX%data(:)

! Scalar product in control space
! -------------------------------
zx=DOT_PRODUCT(YLVAZX,YLVAZX,YSCALP)

! Apply adjoint of minimisation matrix
! ------------------------------------
CALL CONGRAD_AD(YLVAZX,kmaxit,kiter,pwork,YDCGLWK)

! Apply R^{-1}.H
! --------------
isim4d=2
zf=0.0_JPRB
MOBSENS=2
LADJOBS=.TRUE.
FJOADJ(:)=0.0_JPRB
FJOADJB(:)=0.0_JPRB
LSUBBG=.false.

CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

LSUBBG=.false.
LADJOBS=.FALSE.

! Scalar product in obs space
! ---------------------------
IF (SIZE(FJOADJ)>0) THEN  ! For single obs case
  zy = SUM(FJOADJ)
ELSE
  zy = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Compute zb in obs space
! -----------------------
IF (SIZE(FJOADJB)>0) THEN  ! For single obs case
  zb = SUM(FJOADJB)
ELSE
  zb = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(zb,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

! Print results
! -------------
write(NULOUT,'(A)')'Test impact of obs.      1.234567890123456789'
write(NULOUT,'(A,ES25.18)')'Test impact: <dF/dy,d>= ',zy
write(NULOUT,'(A,ES25.18)')'Test impact: <dF/dy,b>= ',zb
write(NULOUT,'(A,ES25.18)')'Test impact:<dF/dy,d+b>=',zy+zb
write(NULOUT,'(A,ES25.18)')'Test impact: <dx,dx>  = ',zx
if ( abs(zx) > sqrt(tiny(zz)) ) then
  zz=abs((zy+zb-zx)/zx)
  write(NULOUT,'(A,ES25.18)')'Test impact rel. error= ',zz
else
  zz=abs(zy+zb-zx)
  write(NULOUT,'(A,ES25.18)')'Test impact abs. error= ',zz
endif
zp=zz/epsilon(zz)
WRITE(NULOUT,'(A,F8.1,A)')'Test impact: the difference is ', &
 & zp,' times machine precision.'

! ------------------------------------------------------------------
!   Impact computation
! ------------------------------------------------------------------

IF (LMODERR) THEN
  igrad=NSTEP_MODERR
  IF (LINITCV) igrad=igrad+1

  DO jgrad=1,igrad
    MOBSENS=MOBSENS+1
    IF (MOBSENS>2) CALL ABOR1('ADJOBSENS: MOBSENS max hardcoded in ODB')

!   Set input sensitivity
!   ---------------------
    IF (LINITCV) THEN
      jcomp=jgrad-1
    ELSE
      jcomp=jgrad
    ENDIF

    YLVAZX=0.0_JPRB
    IF (jcomp==0) THEN
      YLVAZX%initcv(:)=YDVAZX%initcv(:)-YDVAZ0%initcv(:)
    ELSE
      il=(NFLEVL*NVA3D+NVA2D)*NSPEC2
      ii=(jcomp-1)*il
      DO jj=1,il
        YLVAZX%moderr(ii+jj)=YDVAZX%moderr(ii+jj)-YDVAZ0%moderr(ii+jj)
      ENDDO
    ENDIF

    zx=DOT_PRODUCT(YLVAZX,YLVAZX,YSCALP)

!   Apply adjoint of minimisation matrix
!   ------------------------------------
    CALL CONGRAD_AD(YLVAZX,kmaxit,kiter,pwork,YDCGLWK)

    IF (NUPTRA==0) THEN
      zb=0.0_JPRB
    ELSE
      zb=DOT_PRODUCT(YLVAZX,YDVAZ0,YSCALP)
    ENDIF

!   Apply R^{-1}.H
!   --------------
    isim4d=2
    zf=0.0_JPRB
    LADJOBS=.TRUE.
    FJOADJ(:)=0.0_JPRB
    FJOADJB(:)=0.0_JPRB

    CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

    LADJOBS=.FALSE.

!   Prints
    IF (SIZE(FJOADJ)>0) THEN
      zy = SUM(FJOADJ)
    ELSE
      zy=0.0_JPRB
    ENDIF
    CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOBSENS:')

    write(NULOUT,'(A)')'Increment impact to obs. 0.123456789012345678'
    write(NULOUT,'(A,ES25.18)')'Incr impact  <dF/dy,d>= ',zy
    write(NULOUT,'(A,ES25.18)')'Incr impact  <b,dx>   = ',zb
    write(NULOUT,'(A,ES25.18)')'Incr impact  <dx,dx>  = ',zx
    ! E^{-1}b_j is not available in the IFS so we cannot do the adjoint
    ! test that way for NUPTRA>0.
    IF (NUPTRA==0) THEN
      if ( abs(zx) > sqrt(tiny(zz)) ) then
        zz=abs((zy+zb-zx)/zx)
        write(NULOUT,'(A,ES25.18)')'Incr impact rel. error= ',zz
      else
        zz=abs(zy+zb-zx)
        write(NULOUT,'(A,ES25.18)')'Incr impact abs. error= ',zz
      endif
    ENDIF
  ENDDO
ENDIF

! ------------------------------------------------------------------

ENDIF  ! MUPTRA

LSUBBG=LLA
LGUESS=LLB
LJCDFI=LLC

DEALLOCATE(FJOADJ)
DEALLOCATE(FJOADJB)
CALL deallocate_ctlvec(YLVAZX)
CALL deallocate_ctlvec(YLWORK)

IF (LHOOK) CALL DR_HOOK('ADJOBSENS',1,ZHOOK_HANDLE)
END SUBROUTINE ADJOBSENS
