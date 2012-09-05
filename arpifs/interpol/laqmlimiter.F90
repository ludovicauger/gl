SUBROUTINE LAQMLIMITER(KPROMA,KPROMB,KST,KPROF,KFLEV, &
 &                   KFLDN,KFLDX,KL0,PXSL,PXF)

! Purpose :
! -------
!   LAQMLIMITER - "aposteriori" quasi-monotone limiter for cubic-lagrange interpolation: 
!            Limits pre-computed PXF by surounding gp values. Final value never
!            exceeds min/max of surounding values and is contained in the interval
!            defined by the linear, cubic interpolated values.

! Interface :
! ---------
!   INPUT:
!     KPROMA  - horizontal dimension for grid-point quantities
!     KPROMB  - horizontal dimension for interpolation point quantities
!     KST     - first element of arrays where computations are performed
!     KPROF   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     PXSL    - quantity to be quasi-monotically limited 
!   OUTPUT:
!     PXF     - final (limited) interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   Based on Bermejo, Staniforth MWR 1992, Vol. 20.

! Reference :
! ---------

! Author :
! ------
!   -Feb-2012 M. Diamantakis

! Modifications :
! -------------

! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB     ,JPIA
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PXF(KPROMB,KFLEV)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIA) :: IV1L1, IV1L2, IV2L1, IV2L2
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZF111, ZF112, ZF121, ZF122
REAL(KIND=JPRB) :: ZF211, ZF212, ZF221, ZF222
REAL(KIND=JPRB) :: ZMIN, ZMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: X, Y, MAXJ, MINJ
#ifdef RS6K
MAXJ(X,Y)=FSEL(X-Y,X,Y)
MINJ(X,Y)=FSEL(X-Y,Y,X)
#else
MAXJ(X,Y)=MAX(X,Y)
MINJ(X,Y)=MIN(X,Y)
#endif

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAQMLIMITER',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

! Limit interpolated value by min/max of surrounding gp values

! offsets for getting values on interpolation stencil
IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA

DO JLEV=1,KFLEV
  DO JROF=KST,KPROF
    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)
    ZMIN=MIN(ZF111,ZF211,ZF121,ZF221,ZF112,ZF212,ZF122,ZF222)
    ZMAX=MAX(ZF111,ZF211,ZF121,ZF221,ZF112,ZF212,ZF122,ZF222)
    PXF(JROF,JLEV)=MAXJ(ZMIN,MINJ(ZMAX,PXF(JROF,JLEV)))
  ENDDO
ENDDO


!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAQMLIMITER',1,ZHOOK_HANDLE)
END SUBROUTINE LAQMLIMITER

