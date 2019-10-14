SUBROUTINE LAITRE_GMV( &
 ! --- INPUT ---------------------------------------------------------
 & YDTLSCAW,YDTRSCAW,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KWK, &
 & LDLIN,LDCOMAD,LDSLHD,LDMOM,LDQM,LDQMH,KL0,PLSCAW,PRSCAW,PXSL, &
 ! --- OUTPUT --------------------------------------------------------
 & POUT)

! Purpose :
! -------
!   LAITRE_GMV - semi-Lagrangian scheme: origin point interpolations 
!   for GMV and some miscellaneous variables.

! Interface :
! ---------
!   INPUT:
!     KASLB1     - horizontal dimension of SLBUF1
!     KPROMA     - horizontal dimension
!     KSTART     - first element of arrays where computations are performed
!     KPROF      - depth of work
!     KFLEV      - vertical dimension
!     KFLDN      - number of the first field
!     KFLDX      - number of the last field
!     KWK        - set of horizontal non-linear weights to be used.
!     LDLIN      - switch for tri-linear interpolation
!     LDCOMAD    - switch for COMAD interpolation
!     LDSLHD     - switch: .T. = diffusive interpolation (SLHD)
!                          .F. = normal interpolation
!     LDMOM      - if .T. momentum variable, otherwise heat variable
!     LDQM       - use three-dimensional quasi-monotone interpolation
!     LDQMH      - use quasi-monotone interpolation in the horizontal
!     KL0        - indices of the four western points of the 16 point 
!                  interpolation grid
!     PLSCAW     - linear weights (distances) for interpolations.
!     PRSCAW     - non-linear weights for interpolations.
!     PXSL       - quantity to interpolate at O
!   OUTPUT:
!     POUT       - interpolated quantity at O

! Externals :
! ---------
!   LAITRI

! Method :
! ------
!   See documentation.

! Reference :
! ---------

! Author :
! ------
!   ??-Nov-2004 F. Vana (CHMI) and K. Yessad (Meteo-France)

! Modifications :
! -------------
!    28-Aug-2007  F. Vana  cleaning out the 4-points splines
!    30-06-2008 J. Masek   Dataflow for new SLHD interpolators.
!    K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!    K. Yessad Nov 2008: interpolation routines: merge QM with not-QM version.
!    K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!    M. Diamantakis (May 2012): add option for Bermejo & Staniforth QMSL filter
!                               for consistency with the quasi-monotone mass fixer 
!    S. Malardel (Nov 2013): COMAD weights for SL interpolations
!    F. Vana 13-Feb-2014 Distinguish between momentum and heat SLHD.
!    K. Yessad (June 2017): introduce LDLIN.
! End Modifications
!    ----------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM     ,JPRB
USE YOMHOOK     , ONLY : LHOOK    ,DR_HOOK
USE INTDYNSL_MOD, ONLY : TLSCAW,TRSCAW

!    ----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLSCAW)      ,INTENT(IN)    :: YDTLSCAW
TYPE(TRSCAW)      ,INTENT(IN)    :: YDTRSCAW
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWK
LOGICAL           ,INTENT(IN)    :: LDLIN
LOGICAL           ,INTENT(IN)    :: LDCOMAD
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDMOM
LOGICAL           ,INTENT(IN)    :: LDQM
LOGICAL           ,INTENT(IN)    :: LDQMH
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(KPROMA,KFLEV,YDTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(KPROMA,KFLEV,YDTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 

!    ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IQM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ----------------------------------------------------------------------

#include "laitli.intfb.h"
#include "laitri.intfb.h"

!-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GMV',0,ZHOOK_HANDLE)

!    ----------------------------------------------------------------------

! 1. Origin point interpolations for GMV and some miscellaneous variables
!    --------------------------------------------------------------------

IF (LDQM) THEN
  IQM=2
ELSEIF (LDQMH) THEN
  IQM=1
ELSE
  IQM=0
ENDIF

IF (LDLIN) THEN
  IF (LDCOMAD) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAMAD),PLSCAW(1,1,YDTLSCAW%M_WDLOMAD+1),&
     & KL0(1,1,1),PLSCAW(1,1,YDTLSCAW%M_WDVERMAD),&
     & PXSL,POUT)
  ELSE
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PLSCAW(1,1,YDTLSCAW%M_WDLO+1),&
     & KL0(1,1,1),PLSCAW(1,1,YDTLSCAW%M_WDVER),&
     & PXSL,POUT)
  ENDIF
ELSE
  IF (LDSLHD) THEN
    IF (LDMOM) THEN
      ! Momentum variables
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,IQM,&
       & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLD(KWK)),&
       & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLD(KWK)),&
       & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLD),&
       & PXSL,POUT)
    ELSE
      ! Heat variables
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,IQM,&
       & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLASLT),&
       & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLOSLT),&
       & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWSLT),&
       & PXSL,POUT)
    ENDIF
  ELSEIF (LDCOMAD) THEN
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,IQM,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAMAD),PRSCAW(1,1,YDTRSCAW%M_WCLAMAD(KWK)),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLOMAD),PRSCAW(1,1,YDTRSCAW%M_WCLOMAD(KWK)),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTWMAD),&
     & PXSL,POUT)
  ELSE
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,IQM,&
     & PLSCAW(1,1,YDTLSCAW%M_WDLAT),PRSCAW(1,1,YDTRSCAW%M_WCLA(KWK)),&
     & PLSCAW(1,1,YDTLSCAW%M_WDLO),PRSCAW(1,1,YDTRSCAW%M_WCLO(KWK)),&
     & KL0,PRSCAW(1,1,YDTRSCAW%M_WVINTW),&
     & PXSL,POUT)
  ENDIF
ENDIF

!    ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GMV',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRE_GMV
