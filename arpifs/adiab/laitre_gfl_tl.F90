SUBROUTINE LAITRE_GFL_TL( &
 ! --- INPUT ---------------------------------------------------------
 & YDTLSCAW,YDTRSCAW,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
 & CDINT,LDMOM,LDADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
 & PXSL,PXSL5, &
 ! --- OUTPUT --------------------------------------------------------
 & POUT,POUT5)

! Purpose :
! -------
!   LAITRE_GFL_TL - semi-Lagrangian scheme: origin point interpolations 
!   for all variables (tangent-linear version)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1     - horizontal dimension of SLBUF1
!          KPROMA     - horizontal dimension
!          KSTART     - first element of arrays where computations are performed
!          KPROF      - depth of work
!          KFLEV      - vertical dimension
!          KFLDN      - number of the first field
!          KFLDX      - number of the last field
!          LDMOM      - specifies whether variable is momentum or scalar like quantity.
!          LDADV5     - field advected without wind increments
!          KL0        - indices of the four western points of the 16 point 
!                       interpolation grid
!          PLSCAW     - linear weights (distances) for interpolations.
!          PRSCAW     - non-linear weights for interpolations.
!          PLSCAW5    - linear weights (distances) for interpolations (trajectory).
!          PRSCAW5    - non-linear weights for interpolations (trajectory).
!          PXSL       - quantity to interpolate at O
!          PXSL5      - quantity to interpolate at O (trajectory)

!        OUTPUT:
!          POUT       - interpolated quantity at O
!          POUT5      - interpolated quantity at O (trajectory)

!      Externals :
!      ---------
!        ABOR1
!        LAITRITL

!      Method :
!      ------
!        See documentation.

!      Reference :
!      ---------

!      Author :
!      ------
!        Feb 2016 M. Diamantakis - based on LAITRE_GMV_AD

!      Modifications :
!      -------------
!      Original : Feb-2016

!      End modifications
!-------------------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM     ,JPRB
USE YOMHOOK     , ONLY : LHOOK    ,DR_HOOK
USE INTDYNSL_MOD, ONLY : TLSCAW,TRSCAW

!    -----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLSCAW)      ,INTENT(INOUT) :: YDTLSCAW
TYPE(TRSCAW)      ,INTENT(INOUT) :: YDTRSCAW
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDMOM
CHARACTER(LEN=12) ,INTENT(IN)    :: CDINT
LOGICAL           ,INTENT(IN)    :: LDADV5
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(KPROMA,KFLEV,YDTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(KPROMA,KFLEV,YDTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW5(KPROMA,KFLEV,YDTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW5(KPROMA,KFLEV,YDTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KASLB1,KFLDN:KFLDX)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT5(KPROMA,KFLEV) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -----------------------------------------------------------------------

#include "laitritl.intfb.h"
#include "laitriqm3dtl.intfb.h"
!    -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL_TL',0,ZHOOK_HANDLE)

!    -----------------------------------------------------------------------


! 1. Origin point interpolations 
!    --------------------------------------------------------------------
IF (CDINT == 'LAITRI(SLD) ') THEN
  IF (LDMOM) THEN
    CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KFLDN,KFLDX,LDADV5,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLD(1)),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLD(1)),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLD(1)),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLD(1)),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLD),PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLD),&
     & PXSL,PXSL5,POUT,POUT5)  
  ELSE
    CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KFLDN,KFLDX,LDADV5,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLT),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLT),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLT),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLT),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLT),PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLT),&
     & PXSL,PXSL5,POUT,POUT5)  
  ENDIF
ELSEIF (CDINT == 'LAITQML3D   ') THEN
  CALL LAITRIQM3DTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,LDADV5,&
    & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLO(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDVER),PLSCAW5(1,1,YDTLSCAW%M_WDLAT),&
    & PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)),PLSCAW5(1,1,YDTLSCAW%M_WDLO),&
    & PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),PLSCAW5(1,1,YDTLSCAW%M_WDVER),&
    & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTW),PRSCAW5(1,1,YDTRSCAW%M_WVINTW),&
    & PXSL,PXSL5,POUT,POUT5)
ELSE
  CALL LAITRITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,LDADV5,&
    & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLO(1)),&
    & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),&
    & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTW),PRSCAW5(1,1,YDTRSCAW%M_WVINTW),&
    & PXSL,PXSL5,POUT,POUT5)
ENDIF

!    -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL_TL',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRE_GFL_TL
