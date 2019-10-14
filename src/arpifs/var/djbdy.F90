SUBROUTINE DJBDY(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,KITER,KMAXIT,YDCGLWK,PWORK,YDVAZX,YDVAZ0,YDJOT,YDVARBC)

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
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object

! ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMANCS  , ONLY : RMDI
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : NUPTRA, LJCDFI, LMODERR
USE YOMCOSJO , ONLY : FJOADJ, TIMEADJ, LADJOBS, MOBSENS
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCVA   , ONLY : SCALP_STRUCT, CVA_DATA
USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LGUESS
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE YOMMODERR, ONLY : NDIM_MODERR
USE MPL_MODULE,ONLY : MPL_ALLREDUCE
USE CONTROL_VECTORS_MOD
USE VARBC_CLASS,ONLY: CLASS_VARBC

! ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KITER,KMAXIT
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDCGLWK(KMAXIT+1)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PWORK(KMAXIT+1,4)
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZ0
TYPE(JO_TABLE)      ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC

TYPE(CONTROL_VECTOR) :: YLVAZX, YLWORK
INTEGER(KIND=JPIM) :: JJ,IDUM,ISIM4D,IGRAD,JGRAD,IHOUR,IHOURS,JOBS
LOGICAL :: LLA,LLB,LLC
CHARACTER(LEN=4) :: CLJ
REAL(KIND=JPRB), ALLOCATABLE :: ZJHOURS(:)
REAL(KIND=JPRB) :: ZX,ZY,ZZ,ZF,ZP,ZB,ZLEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sim4d.intfb.h"
#include "congrad_ad.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DJBDY',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL)
CALL ALLOCATE_CTLVEC(YLVAZX)
CALL ALLOCATE_CTLVEC(YLWORK)
ALLOCATE(FJOADJ(NOBTOT))
ALLOCATE(TIMEADJ(NOBTOT))

LLA=JB_STRUCT%JB_DATA%LSUBBG; JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
LLB=LGUESS; LGUESS=.FALSE.
LLC=LJCDFI; LJCDFI=.FALSE.

! ------------------------------------------------------------------
!   Observation impact computation
! ------------------------------------------------------------------

IGRAD=2
IF (LMODERR) IGRAD=3
WRITE(NULOUT,*)'djbdy: igrad=',IGRAD

! ------------------------------------------------------------------

DO JGRAD=1,IGRAD
  MOBSENS=JGRAD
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
      YLVAZX%DATA(:)=YDVAZX%DATA(:)-YDVAZ0%DATA(:)
    ENDIF
    CLJ='Full'
  CASE(2)       ! Jb
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YLVAZX%INITCV%DATA(:)=YDVAZX%INITCV%DATA(:)
    ELSE
      YLVAZX%INITCV%DATA(:)=YDVAZX%INITCV%DATA(:)-YDVAZ0%INITCV%DATA(:)
    ENDIF
    CLJ='Jb  '
  CASE(3)       ! Jq
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      YLVAZX%MODERR(:)=YDVAZX%MODERR(:)
    ELSE
      YLVAZX%MODERR(:)=YDVAZX%MODERR(:)-YDVAZ0%MODERR(:)
    ENDIF
    CLJ='Jq  '
  CASE DEFAULT  ! Error
    CALL ABOR1('DJBDY: MOBSENS unknown')
  END SELECT
  WRITE(NULOUT,*)'djbdy: jgrad,clj,mobsens,lctlfg=',JGRAD,CLJ,MOBSENS,&
                                                  & JB_STRUCT%CONFIG%LCTLFG

! Scalar product in control space
! -------------------------------
  ZX=0.5_JPRB*DOT_PRODUCT(YLVAZX,YLVAZX,SCALP_STRUCT%YSCALP)

! Apply adjoint of minimisation matrix
! ------------------------------------
  WRITE(NULOUT,*)'djbdy: calling congrad_ad'
  CALL CONGRAD_AD(YLVAZX,KMAXIT,KITER,PWORK,YDCGLWK)

! Correction due to previous outer loops
! --------------------------------------
  ZB=0.0_JPRB
  IF (NUPTRA>0) ZB=0.5_JPRB*DOT_PRODUCT(YLVAZX,YDVAZ0,SCALP_STRUCT%YSCALP)

! Apply R^{-1}.H
! --------------
  ISIM4D=2
  ZF=0.0_JPRB
  LADJOBS=.TRUE.
  FJOADJ(:)=0.0_JPRB
  TIMEADJ(:)=RMDI

  WRITE(NULOUT,*)'djbdy: calling sim4d'
  CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDUM,IDUM,YLVAZX,ZF,YLWORK,ISIM4D,YDJOT,YDVARBC)

  LADJOBS=.FALSE.

! Scalar product in obs space
! ---------------------------
  WRITE(NULOUT,*)'djbdy: calling allreduce'
  ZY=0.0_JPRB
  IF (SIZE(FJOADJ)>0) ZY=0.5_JPRB*SUM(FJOADJ)
  CALL MPL_ALLREDUCE(ZY,'SUM',LDREPROD=.TRUE.,CDSTRING='DJBDY:')

! Print diagnostics
! -----------------
  WRITE(NULOUT,'(A,X,A)')CLJ,'impact of obs.      1.234567890123456789'
  WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact: <dx,b>   = ',ZB
  WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact: <dx,dx>  = ',ZX
  WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact: <dx,dx+b>= ',ZX+ZB
  WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact: <dF/dy,d>= ',ZY
  IF ( ABS(ZX)>SQRT(TINY(ZX)) ) THEN
    ZZ=ABS((ZY-ZB-ZX)/ZX)
    WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact rel. error= ',ZZ
  ELSE
    ZZ=ABS(ZY-ZB-ZX)
    WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'impact abs. error= ',ZZ
  ENDIF
  ZP=ZZ/EPSILON(ZZ)
  WRITE(NULOUT,'(A,X,A,F8.1,A)')CLJ,'impact: the difference is ',&
   & ZP,' times machine precision.'

! Diagnostics in hourly bins
! --------------------------
  ZLEN = (NTFMAR-NTBMAR)/60.0_JPRB
  IHOURS = NINT(ZLEN)
  ALLOCATE(ZJHOURS(0:IHOURS))
  ZJHOURS(:)=0.0_JPRB
  DO JOBS=1,NOBTOT
    IF (TIMEADJ(JOBS)/=RMDI) THEN
      IHOUR = NINT(TIMEADJ(JOBS))
      IF (IHOUR<0 .OR. IHOUR>IHOURS) CALL ABOR1('DJBDY: Error ihour')
      ZJHOURS(IHOUR) = ZJHOURS(IHOUR) + FJOADJ(JOBS)
    ENDIF
  ENDDO
  CALL MPL_ALLREDUCE(ZJHOURS(:),'SUM',LDREPROD=.TRUE.,CDSTRING='DJBDY:')
  ZY=0.5_JPRB*SUM(ZJHOURS)
  WRITE(NULOUT,'(A,X,A,ES25.18)')CLJ,'sum hourly impacts = ',ZY
  DO JOBS=0,IHOURS
    WRITE(NULOUT,'(A,X,A,I3,A,ES12.5)')CLJ,'impact (',JOBS,') = ',0.5_JPRB*ZJHOURS(JOBS)
  ENDDO
  DEALLOCATE(ZJHOURS)
ENDDO

! ------------------------------------------------------------------

JB_STRUCT%JB_DATA%LSUBBG=LLA; LGUESS=LLB; LJCDFI=LLC
DEALLOCATE(FJOADJ)
DEALLOCATE(TIMEADJ)
CALL DEALLOCATE_CTLVEC(YLVAZX)
CALL DEALLOCATE_CTLVEC(YLWORK)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DJBDY',1,ZHOOK_HANDLE)
END SUBROUTINE DJBDY
