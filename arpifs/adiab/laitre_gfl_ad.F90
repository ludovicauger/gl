SUBROUTINE LAITRE_GFL_AD(YDTLSCAW,YDTRSCAW,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KFLD,KSEP,KMAP,KMAPL,PSIGN,PSIGNL,KDEP,LDVECADIN,LDPLANE,&
 & CDINT,LDMOM,LDADV5,KL0,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5, &
 & KINC,PZINC,KDIM,PXSL,PXSL5,POUT) 

!**** *LAITRE_GFL_AD - semi-LAgrangian scheme:   (adjoint version)
!                      wrapper for tri-dimensional 32 points interpolations.
! Purpose :
! -------
!   LAITRE_GMV_AD - semi-Lagrangian scheme: origin point interpolations
!                   for all variables (adjoint version).

!        Explicit arguments :
!        --------------------

!          KASLB1     - horizontal dimension of SLBUF1
!          KPROMA     - horizontal dimension
!          KSTART     - first element of arrays where computations are performed
!          KPROF      - depth of work
!          KFLEV      - vertical dimension
!          KFLDN      - number of the first field
!          KFLDX      - number of the last field
!          KFLD       - field offset in semi lagrangian buffer
!          KSEP       - vertical separation for updates.
!          KMAP       - mapping array for bit reproducibility
!          KMAPL      - KMAP for linear interpolation stencil
!          PSIGN      - sign (+ or -) to be applied to point (symmetric/
!                       antisymmetric properties at polar latitudes)
!          PSIGNL     - PSIGN but for linear interpolation stencil
!          KDEP       - indication of the interpolation stencil lat. dep. (LAM)
!          LDVECADIN  - switch for scalar adjoint interpolation.
!          LDPLANE    - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDMOM      - specifies whether variable is momentum or scalar like quantity.
!          LDADV5     - field advected without wind increments
!          KL0        - indices of the four western points of the 16 point 
!                       interpolation grid
!          PLSCAW     - linear weights (distances) for interpolations.
!          PRSCAW     - non-linear weights for interpolations.
!          PLSCAW5    - linear weights (distances) for interpolations (trajectory).
!          PRSCAW5    - non-linear weights for interpolations (trajectory).
!          KINC       - addresses for increments.
!          PZINC      - increments (saved for later).
!          KDIM       - first dimension of KINC and PZINC
!          PXSL       - quantity to interpolate at O
!          PXSL5      - quantity to interpolate at O (trajectory)
!          POUT        - interpolated variable.

!        Implicit arguments :
!        --------------------

!      Externals :
!      ---------

!      Method.
!      -------
!        See documentation

!      Reference.
!      ----------

!      Author.
!      -------
!        M. Diamantakis - based on LAITRE_GMV_AD

!      Modifications :
!      -------------
!      Original : Feb-2016
!      End modifications
!     ------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM     ,JPRB
USE YOMHOOK     , ONLY : LHOOK    ,DR_HOOK
USE INTDYNSL_MOD, ONLY : TLSCAW,TRSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLSCAW)      ,INTENT(INOUT) :: YDTLSCAW
TYPE(TRSCAW)      ,INTENT(INOUT) :: YDTRSCAW
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAP(KPROMA,32,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIGN(KPROMA,32,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAPL(KPROMA,8,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIGNL(KPROMA,8,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDEP(KPROMA,KFLEV)
LOGICAL           ,INTENT(IN)    :: LDVECADIN 
LOGICAL           ,INTENT(IN)    :: LDPLANE
LOGICAL           ,INTENT(IN)    :: LDMOM
LOGICAL           ,INTENT(IN)    :: LDADV5
CHARACTER(LEN=12) ,INTENT(IN)    :: CDINT
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW(KPROMA,KFLEV,YDTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAW(KPROMA,KFLEV,YDTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW5(KPROMA,KFLEV,YDTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW5(KPROMA,KFLEV,YDTRSCAW%NDIM)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KINC(KDIM*KFLEV+1,KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZINC(KDIM*KFLEV+1,KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POUT(KPROMA,KFLEV) 

!-------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------

#include "laitriad.intfb.h"
#include "laitriqm3dad.intfb.h"
!-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL_AD',0,ZHOOK_HANDLE)

!-------------------------------------------------------------------------------

! 1. Origin point interpolations
!    ---------------------------

IF (CDINT == 'LAITRI(SLD) ') THEN
  IF (LDMOM) THEN
    CALL LAITRIAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,KDEP,LDVECADIN,LDADV5,LDPLANE,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLD(1)),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLD(1)),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLD(1)),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLD(1)),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLD),PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLD),&
     & KINC,PZINC,KDIM,PXSL,PXSL5,POUT)
  ELSE
    CALL LAITRIAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,KDEP,LDVECADIN,LDADV5,LDPLANE,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLT),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLT),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLT),&
     & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLT),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLT),PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLT),&
     & KINC,PZINC,KDIM,PXSL,PXSL5,POUT)
  ENDIF
ELSEIF (CDINT == 'LAITQML3D   ') THEN
  CALL LAITRIQM3DAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KFLD,&
    & KSEP,KMAP,KMAPL,PSIGN,PSIGNL,KDEP,LDVECADIN,LDADV5,LDPLANE,&
    & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLO(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDVER),PLSCAW5(1,1,YDTLSCAW%M_WDLAT),&
    & PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)),PLSCAW5(1,1,YDTLSCAW%M_WDLO),&
    & PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),PLSCAW5(1,1,YDTLSCAW%M_WDVER),&
    & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTW),PRSCAW5(1,1,YDTRSCAW%M_WVINTW),&
    & PXSL,PXSL5,POUT)
ELSE
  CALL LAITRIAD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,KFLD,KSEP,KMAP,PSIGN,KDEP,LDVECADIN,LDADV5,LDPLANE,&
    & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLO(1)),&
    & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)),&
    & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),&
    & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTW),PRSCAW5(1,1,YDTRSCAW%M_WVINTW),&
    & KINC,PZINC,KDIM,PXSL,PXSL5,POUT)
ENDIF

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAITRE_GFL_AD',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRE_GFL_AD
