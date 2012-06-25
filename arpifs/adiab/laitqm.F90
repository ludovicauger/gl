SUBROUTINE LAITQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV, &
 & KFLDN,KFLDX, &
 & PDLAT,PCLA,PDLO,PCLO,KL0,PVINTW, &
 & PXSL,PXF)

! Purpose :
! -------
!   LAITQM - semi-Lagrangian scheme: tri-dimensional 32-point
!   interpolations with quasi-monotonic treatment. Type of high
!   order interpolator fully controlled by weights, low order
!   interpolator always linear.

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
!     PDLAT   - distance for horizontal linear interpolations in latitude
!     PCLA    - weights for horizontal cubic interpolations in latitude
!     PDLO    - distances for horizontal linear interpolations
!               in longitude (latitude rows 0, 1, 2, 3)
!     PCLO    - weights for horizontal cubic interpolations in longitude 
!               (latitude rows 1, 2)
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     PVINTW  - weights for cubic vertical interpolation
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
!   ??-Feb-1992 K. Yessad, after the subroutine LAGINT3 written by
!   Maurice Imbard, Alain Craplet and Michel Rochas,
!   Meteo-France, CNRM/GMAP.

! Modifications :
! -------------
!   04-Nov-1992 M. Hortal (ECMWF) and K. Yessad (CNRM/GMAP)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning.
!   30-Jun-2008 J. Masek   High order interpolator fully driven by weights,
!     computation of all weights moved to (E)LASCAW.
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB     ,JPIA
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     --------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMB,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXF(KPROMB,KFLEV)

!     --------------------------------------------------------------------

INTEGER(KIND=JPIA) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3, &
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZDLO0, ZDLO1, ZDLO2, ZDLO3, &
 & ZCLO11, ZCLO21, ZCLO31, ZCLO12, ZCLO22, ZCLO32, &
 & ZDLAT, ZCLA1, ZCLA2, ZCLA3
REAL(KIND=JPRB) :: ZF111, ZF112, ZF121, ZF122, &
 & ZF211, ZF212, ZF221, ZF222
REAL(KIND=JPRB) :: Z0, Z1, Z2, Z3, ZMIN, ZMAX, &
 & Z01, Z02, Z10, Z11, Z12, Z13, Z20, Z21, Z22, Z23, Z31, Z32

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: X, Y, MAXJ, MINJ
#ifdef RS6K
MAXJ(X,Y)=FSEL(X-Y,X,Y)
MINJ(X,Y)=FSEL(X-Y,Y,X)
#else
MAXJ(X,Y)=MAX(X,Y)
MINJ(X,Y)=MIN(X,Y)
#endif

!     --------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITQM',0,ZHOOK_HANDLE)

!     --------------------------------------------------------------------

! 1. Interpolations
!    --------------

! offsets for getting values on interpolation stencil
IV0L1=1
IV0L2=2
IV1L0=  KPROMA
IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV1L3=3+KPROMA
IV2L0=IV1L0+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA
IV2L3=IV1L3+KPROMA
IV3L1=IV2L1+KPROMA
IV3L2=IV2L2+KPROMA

! 32-point interpolations
!CDIR OUTERUNROLL=4
DO JLEV=1,KFLEV
!CDIR NODEP
  DO JROF=KSTART,KPROF

    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)

    ! interpolation distances in longitude
    ZDLO0=PDLO(JROF,JLEV,0)
    ZDLO1=PDLO(JROF,JLEV,1)
    ZDLO2=PDLO(JROF,JLEV,2)
    ZDLO3=PDLO(JROF,JLEV,3)

    ! interpolation weights in longitude (latitude rows 1, 2)
    ZCLO11=PCLO(JROF,JLEV,1,1)
    ZCLO21=PCLO(JROF,JLEV,2,1)
    ZCLO31=PCLO(JROF,JLEV,3,1)
    ZCLO12=PCLO(JROF,JLEV,1,2)
    ZCLO22=PCLO(JROF,JLEV,2,2)
    ZCLO32=PCLO(JROF,JLEV,3,2)

    ! interpolation distance in latitude
    ZDLAT=PDLAT(JROF,JLEV)

    ! interpolation weights in latitude
    ZCLA1=PCLA(JROF,JLEV,1)
    ZCLA2=PCLA(JROF,JLEV,2)
    ZCLA3=PCLA(JROF,JLEV,3)

    ! interpolations in longitude, stencil level 0
    Z10=PXSL(KL0(JROF,JLEV,1)+IV0L1)+ZDLO1 &
     & *(PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1))
    Z20=PXSL(KL0(JROF,JLEV,2)+IV0L1)+ZDLO2 &
     & *(PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1))

    ! interpolations in longitude, stencil level 1
    Z01=PXSL(KL0(JROF,JLEV,0)+IV1L1)+ZDLO0 &
     & *(PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1))
    Z11=PXSL(KL0(JROF,JLEV,1)+IV1L0) &
     & +ZCLO11*(ZF111-PXSL(KL0(JROF,JLEV,1)+IV1L0)) &
     & +ZCLO21*(ZF211-PXSL(KL0(JROF,JLEV,1)+IV1L0)) &
     & +ZCLO31*(PXSL(KL0(JROF,JLEV,1)+IV1L3)-PXSL(KL0(JROF,JLEV,1)+IV1L0))
    ZMIN=MINJ(ZF111,ZF211)
    ZMAX=MAXJ(ZF111,ZF211)
    Z11=MAXJ(ZMIN,MINJ(ZMAX,Z11))
    Z21=PXSL(KL0(JROF,JLEV,2)+IV1L0) &
     & +ZCLO12*(ZF121-PXSL(KL0(JROF,JLEV,2)+IV1L0)) &
     & +ZCLO22*(ZF221-PXSL(KL0(JROF,JLEV,2)+IV1L0)) &
     & +ZCLO32*(PXSL(KL0(JROF,JLEV,2)+IV1L3)-PXSL(KL0(JROF,JLEV,2)+IV1L0))
    ZMIN=MINJ(ZF121,ZF221)
    ZMAX=MAXJ(ZF121,ZF221)
    Z21=MAXJ(ZMIN,MINJ(ZMAX,Z21))
    Z31=PXSL(KL0(JROF,JLEV,3)+IV1L1)+ZDLO3 &
     & *(PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1))

    ! interpolations in longitude, stencil level 2
    Z02=PXSL(KL0(JROF,JLEV,0)+IV2L1)+ZDLO0 & 
     & *(PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1))
    Z12=PXSL(KL0(JROF,JLEV,1)+IV2L0) &
     & +ZCLO11*(ZF112-PXSL(KL0(JROF,JLEV,1)+IV2L0)) &
     & +ZCLO21*(ZF212-PXSL(KL0(JROF,JLEV,1)+IV2L0)) &
     & +ZCLO31*(PXSL(KL0(JROF,JLEV,1)+IV2L3)-PXSL(KL0(JROF,JLEV,1)+IV2L0))
    ZMIN=MINJ(ZF112,ZF212)
    ZMAX=MAXJ(ZF112,ZF212)
    Z12=MAXJ(ZMIN,MINJ(ZMAX,Z12))
    Z22=PXSL(KL0(JROF,JLEV,2)+IV2L0) &
     & +ZCLO12*(ZF122-PXSL(KL0(JROF,JLEV,2)+IV2L0)) &
     & +ZCLO22*(ZF222-PXSL(KL0(JROF,JLEV,2)+IV2L0)) &
     & +ZCLO32*(PXSL(KL0(JROF,JLEV,2)+IV2L3)-PXSL(KL0(JROF,JLEV,2)+IV2L0))
    ZMIN=MINJ(ZF122,ZF222)
    ZMAX=MAXJ(ZF122,ZF222)
    Z22=MAXJ(ZMIN,MINJ(ZMAX,Z22))
    Z32=PXSL(KL0(JROF,JLEV,3)+IV2L1)+ZDLO3 &
     & *(PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1))

    ! interpolations in longitude, stencil level 3
    Z13=PXSL(KL0(JROF,JLEV,1)+IV3L1)+ZDLO1 &
     & *(PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1))
    Z23=PXSL(KL0(JROF,JLEV,2)+IV3L1)+ZDLO2 &
     & *(PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1))

    ! interpolations in latitude, stencil levels 0, 1, 2, 3
    Z0=Z10+ZDLAT*(Z20-Z10)
    Z1=Z01+ZCLA1*(Z11-Z01)+ZCLA2*(Z21-Z01)+ZCLA3*(Z31-Z01)
    ZMIN=MINJ(Z11,Z21)
    ZMAX=MAXJ(Z11,Z21)
    Z1=MAXJ(ZMIN,MINJ(ZMAX,Z1))
    Z2=Z02+ZCLA1*(Z12-Z02)+ZCLA2*(Z22-Z02)+ZCLA3*(Z32-Z02)
    ZMIN=MINJ(Z12,Z22)
    ZMAX=MAXJ(Z12,Z22)
    Z2=MAXJ(ZMIN,MINJ(ZMAX,Z2))
    Z3=Z13+ZDLAT*(Z23-Z13)

    ! final interpolation in vertical
    PXF(JROF,JLEV)=Z0 &
     & +PVINTW(JROF,JLEV,1)*(Z1-Z0) &
     & +PVINTW(JROF,JLEV,2)*(Z2-Z0) &
     & +PVINTW(JROF,JLEV,3)*(Z3-Z0)  
    ZMIN=MINJ(Z1,Z2)
    ZMAX=MAXJ(Z1,Z2)
    PXF(JROF,JLEV)=MAXJ(ZMIN,MIN(ZMAX,PXF(JROF,JLEV)))

  ENDDO
ENDDO

!     --------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITQM',1,ZHOOK_HANDLE)
END SUBROUTINE LAITQM

