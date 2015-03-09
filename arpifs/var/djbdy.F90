SUBROUTINE DJBDY(kiter,kmaxit,YDCGLWK,pwork,YDVAZX,YDVAZ0)

!     Purpose.
!     --------
!        Compute Jb,Jq sensitivities to obs using the adjoint of the approx
!        Kalman gain matrix provided by CONGRAD (i.e. dJb/dy and dJq/dy).

!     Author.
!     -------
!        Yannick Tremolet

!     Modifications.
!     --------------
!        Original : 22-Feb-2008
!        M.Fisher : 15-Feb-2013 SCALP_STRUCT and CVA_DATA
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMANCS  , ONLY : RMDI
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : NUPTRA, LJCDFI, LMODERR
USE YOMCOSJO , ONLY : FJOADJ, TIMEADJ, LADJOBS, MOBSENS
USE YOMCVA   , ONLY : SCALP_STRUCT, CVA_DATA
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LGUESS
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE YOMMODERR, ONLY : NDIM_MODERR
USE MPL_MODULE,ONLY : MPL_ALLREDUCE
USE CONTROL_VECTORS

! ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) , INTENT(IN) :: kiter,kmaxit
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDCGLWK(kmaxit+1)
REAL(KIND=JPRB)     ,INTENT(IN) :: PWORK(kmaxit+1,4)
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZX
TYPE(CONTROL_VECTOR),INTENT(IN) :: YDVAZ0

TYPE(control_vector) :: YLVAZX, YLWORK
INTEGER(KIND=JPIM) :: jj,idum,isim4d,igrad,jgrad,ihour,ihours,jobs
LOGICAL :: LLA,LLB,LLC
CHARACTER(LEN=4) :: clj
REAL(KIND=JPRB), ALLOCATABLE :: ZJHOURS(:)
REAL(KIND=JPRB) :: zx,zy,zz,zf,zp,zb,zlen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sim4d.intfb.h"
#include "congrad_ad.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DJBDY',0,ZHOOK_HANDLE)
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVL=>YRDIMV%NFLEVL)

CALL allocate_ctlvec(YLVAZX)
CALL allocate_ctlvec(YLWORK)
ALLOCATE(FJOADJ(NOBTOT))
ALLOCATE(TIMEADJ(NOBTOT))

LLA=JB_STRUCT%JB_DATA%LSUBBG; JB_STRUCT%JB_DATA%LSUBBG=.false.
LLB=LGUESS; LGUESS=.false.
LLC=LJCDFI; LJCDFI=.false.

! ------------------------------------------------------------------
!   Observation impact computation
! ------------------------------------------------------------------

igrad=2
IF (LMODERR) igrad=3
write(nulout,*)'djbdy: igrad=',igrad

! ------------------------------------------------------------------

DO jgrad=1,igrad
  MOBSENS=jgrad
  IF (MOBSENS>3) CALL ABOR1('DJBDY: MOBSENS max hardcoded in ODB')
! To find places where 3 is harcoded: 'grep -r hardcoded * | grep Yannick'

! Set input sensitivity
! ---------------------
  YLVAZX=0.0_JPRB
  SELECT CASE (MOBSENS)
  CASE(1)       ! Jb+Jq+Jp: full impact
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YLVAZX=YDVAZX
    ELSE
      YLVAZX%data(:)=YDVAZX%data(:)-YDVAZ0%data(:)
    ENDIF
    clj='Full'
  CASE(2)       ! Jb
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YLVAZX%initcv%data(:)=YDVAZX%initcv%data(:)
    ELSE
      YLVAZX%initcv%data(:)=YDVAZX%initcv%data(:)-YDVAZ0%initcv%data(:)
    ENDIF
    clj='Jb  '
  CASE(3)       ! Jq
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YLVAZX%moderr(:)=YDVAZX%moderr(:)
    ELSE
      YLVAZX%moderr(:)=YDVAZX%moderr(:)-YDVAZ0%moderr(:)
    ENDIF
    clj='Jq  '
  CASE DEFAULT  ! Error
    CALL ABOR1('DJBDY: MOBSENS unknown')
  END SELECT
  write(nulout,*)'djbdy: jgrad,clj,mobsens,lctlfg=',jgrad,clj,mobsens, &
                                                  & JB_STRUCT%CONFIG%lctlfg

! Scalar product in control space
! -------------------------------
  zx=0.5_JPRB*DOT_PRODUCT(YLVAZX,YLVAZX,SCALP_STRUCT%YSCALP)

! Apply adjoint of minimisation matrix
! ------------------------------------
  write(nulout,*)'djbdy: calling congrad_ad'
  CALL CONGRAD_AD(YLVAZX,kmaxit,kiter,pwork,YDCGLWK)

! Correction due to previous outer loops
! --------------------------------------
  zb=0.0_JPRB
  IF (NUPTRA>0) zb=0.5_JPRB*DOT_PRODUCT(YLVAZX,YDVAZ0,SCALP_STRUCT%YSCALP)

! Apply R^{-1}.H
! --------------
  isim4d=2
  zf=0.0_JPRB
  LADJOBS=.TRUE.
  FJOADJ(:)=0.0_JPRB
  TIMEADJ(:)=RMDI

  write(nulout,*)'djbdy: calling sim4d'
  CALL SIM4D(idum,idum,YLVAZX,zf,YLWORK,isim4d)

  LADJOBS=.FALSE.

! Scalar product in obs space
! ---------------------------
  write(nulout,*)'djbdy: calling allreduce'
  zy=0.0_JPRB
  IF (SIZE(FJOADJ)>0) zy=0.5_JPRB*SUM(FJOADJ)
  CALL MPL_ALLREDUCE(zy,'SUM',LDREPROD=.TRUE.,CDSTRING='DJBDY:')

! Print diagnostics
! -----------------
  write(NULOUT,'(A,X,A)')clj,'impact of obs.      1.234567890123456789'
  write(NULOUT,'(A,X,A,ES25.18)')clj,'impact: <dx,b>   = ',zb
  write(NULOUT,'(A,X,A,ES25.18)')clj,'impact: <dx,dx>  = ',zx
  write(NULOUT,'(A,X,A,ES25.18)')clj,'impact: <dx,dx+b>= ',zx+zb
  write(NULOUT,'(A,X,A,ES25.18)')clj,'impact: <dF/dy,d>= ',zy
  IF ( abs(zx)>sqrt(tiny(zx)) ) THEN
    zz=abs((zy-zb-zx)/zx)
    write(NULOUT,'(A,X,A,ES25.18)')clj,'impact rel. error= ',zz
  ELSE
    zz=abs(zy-zb-zx)
    write(NULOUT,'(A,X,A,ES25.18)')clj,'impact abs. error= ',zz
  ENDIF
  zp=zz/epsilon(zz)
  WRITE(NULOUT,'(A,X,A,F8.1,A)')clj,'impact: the difference is ', &
   & zp,' times machine precision.'

! Diagnostics in hourly bins
! --------------------------
  zlen = (NTFMAR-NTBMAR)/60.0_JPRB
  ihours = NINT(zlen)
  ALLOCATE(ZJHOURS(0:ihours))
  ZJHOURS(:)=0.0_JPRB
  DO jobs=1,NOBTOT
    IF (TIMEADJ(jobs)/=RMDI) THEN
      ihour = NINT(TIMEADJ(jobs))
      IF (ihour<0 .OR. ihour>ihours) CALL ABOR1('DJBDY: Error ihour')
      ZJHOURS(ihour) = ZJHOURS(ihour) + FJOADJ(jobs)
    ENDIF
  ENDDO
  CALL MPL_ALLREDUCE(ZJHOURS(:),'SUM',LDREPROD=.TRUE.,CDSTRING='DJBDY:')
  zy=0.5_JPRB*SUM(ZJHOURS)
  write(NULOUT,'(A,X,A,ES25.18)')clj,'sum hourly impacts = ',zy
  DO jobs=0,ihours
    write(NULOUT,'(A,X,A,I3,A,ES12.5)')clj,'impact (',jobs,') = ',0.5_JPRB*ZJHOURS(jobs)
  ENDDO
  DEALLOCATE(ZJHOURS)
ENDDO

! ------------------------------------------------------------------

JB_STRUCT%JB_DATA%LSUBBG=LLA; LGUESS=LLB; LJCDFI=LLC
DEALLOCATE(FJOADJ)
DEALLOCATE(TIMEADJ)
CALL deallocate_ctlvec(YLVAZX)
CALL deallocate_ctlvec(YLWORK)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DJBDY',1,ZHOOK_HANDLE)
END SUBROUTINE DJBDY
