SUBROUTINE LAIDQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV, &
 & KFLDN,KFLDX, &
 & PCLA,PDLO,PCLO,KL0, &
 & PXSL,PXF)

! Purpose :
! -------
!   LAIDQM - semi-Lagrangian scheme: bi-dimensional 12-point
!   interpolations (in horizontal) with quasi-monotonic treatment. 
!   Type of high order interpolator fully controlled by weights, 
!   low order interpolator always linear.

! Interface :
! ---------
!   INPUT:
!     KPROMA  - horizontal dimension for grid-point quantities
!     KPROMB  - horizontal dimension for interpolation point quantities
!     KSTART  - first element of arrays where computations are performed
!     KPROF   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     PCLA    - weights for horizontal cubic interpolation in latitude
!     PDLO    - distances for horizontal linear interpolations 
!               in longitude (latitude rows 0, 3)
!     PCLO    - weights for horizontal cubic interpolations in longitude
!               (latitude rows 1, 2)
!     KL0     - indices of the four western points of the 16 point 
!               interpolation grid
!     PXSL    - semi-Lagrangian variable
!   OUTPUT:
!     PXF     - interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   See documentation.

! Reference :
! ---------

! Author :
! ------
!   ??-Feb-1992 K. Yessad, after the subroutine LAGINT2 written by 
!   Maurice Imbard, Alain Craplet and Michel Rochas,
!   Meteo-France, CNRM/GMAP.

! Modifications :
! -------------
!   ??-Jan-1993 K. Yessad  Set up interpolated term to 0 if useless.
!   01-Oct-2003 M. Hamrud  CY28 Cleaning.
!   30-Jun-2008 J. Masek   High order interpolator fully driven by weights,
!     computation of all weights moved to (E)LASCAW.
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!    ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMB,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV) 

!    ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZF11, ZF12, ZF21, ZF22
REAL(KIND=JPRB) :: Z0, Z1, Z2, Z3, ZMIN, ZMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDQM',0,ZHOOK_HANDLE)

!    ----------------------------------------------------------------------

! 1. Interpolations
!    --------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

    ZF11=PXSL(KL0(JROF,JLEV,1)+1)
    ZF21=PXSL(KL0(JROF,JLEV,1)+2)
    ZF12=PXSL(KL0(JROF,JLEV,2)+1)
    ZF22=PXSL(KL0(JROF,JLEV,2)+2)

    ! interpolations in longitude
    Z0=PXSL(KL0(JROF,JLEV,0)+1)+PDLO(JROF,JLEV,0) &
     & *(PXSL(KL0(JROF,JLEV,0)+2)-PXSL(KL0(JROF,JLEV,0)+1))
    Z1=PXSL(KL0(JROF,JLEV,1)) &
     & +PCLO(JROF,JLEV,1,1)*(ZF11-PXSL(KL0(JROF,JLEV,1))) &
     & +PCLO(JROF,JLEV,2,1)*(ZF21-PXSL(KL0(JROF,JLEV,1))) &
     & +PCLO(JROF,JLEV,3,1)*(PXSL(KL0(JROF,JLEV,1)+3)-PXSL(KL0(JROF,JLEV,1)))
    ZMIN=MIN(ZF11,ZF21)
    ZMAX=MAX(ZF11,ZF21)
    Z1=MAX(ZMIN,MIN(ZMAX,Z1))
    Z2=PXSL(KL0(JROF,JLEV,2)) &
     & +PCLO(JROF,JLEV,1,2)*(ZF12-PXSL(KL0(JROF,JLEV,2))) &
     & +PCLO(JROF,JLEV,2,2)*(ZF22-PXSL(KL0(JROF,JLEV,2))) &
     & +PCLO(JROF,JLEV,3,2)*(PXSL(KL0(JROF,JLEV,2)+3)-PXSL(KL0(JROF,JLEV,2)))
    ZMIN=MIN(ZF12,ZF22)
    ZMAX=MAX(ZF12,ZF22)
    Z2=MAX(ZMIN,MIN(ZMAX,Z2))
    Z3=PXSL(KL0(JROF,JLEV,3)+1)+PDLO(JROF,JLEV,3) &
     & *(PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1))

    ! final interpolation in latitude
    PXF(JROF,JLEV)= Z0 &
     & +PCLA(JROF,JLEV,1)*(Z1-Z0) &
     & +PCLA(JROF,JLEV,2)*(Z2-Z0) &
     & +PCLA(JROF,JLEV,3)*(Z3-Z0)
    ZMIN=MIN(Z1,Z2)
    ZMAX=MAX(Z1,Z2)
    PXF(JROF,JLEV)=MAX(ZMIN,MIN(ZMAX,PXF(JROF,JLEV)))

  ENDDO
ENDDO

!    ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDQM

