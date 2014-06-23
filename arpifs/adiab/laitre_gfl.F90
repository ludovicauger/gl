SUBROUTINE LAITRE_GFL(KGFL,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KHVI,KWK, &
 & CDINT,KL0,PLSCAW,PRSCAW,PXSL,PXSPSL,POUT)

! Purpose :
! -------
!   LAITRE_GFL - semi-Lagrangian scheme: origin point interpolations 
!   for GFL variables.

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
!     KHVI       - 1/0: Cubic Hermite vert. interp. are needed/not needed
!     KWK        - set of horizontal non-linear weights to be used.
!     CDINT      - kind of interpolation used
!     KL0        - indices of the four western points of the 16 point
!                  interpolation grid
!     PLSCAW     - linear weights (distances) for interpolations.
!     PRSCAW     - non-linear weights for interpolations.
!     PXSL       - quantity to interpolate at O in U-wind eqn
!     PXSPSL     - spline representation of above
!   OUTPUT:
!     POUT       - interpolated quantity at O

! Externals :
! ---------
!   ABOR1
!   LAIHVT
!   LAITVSPCQM
!   LAITRI

! Method :
! ------
!   See documentation.

! Reference :
! ---------

! Author :
! ------
!   ??-Nov-2004, F. Vana (CHMI) and K. YESSAD (Meteo-France)

! Modifications :
! -------------
!   30-06-2008 J. Masek   Dataflow for new SLHD interpolators.
!   17-Sep-2008 F. Vana   Weights driven interp. for LAITVSPCQM and LAIHVT(..) 
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad Nov 2008: interpolation routines: merge QM with not-QM version.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   M. Diamantakis (June 2012): add code for quasi-monotone mass fixer 
!   M. Diamantakis (Dec  2012): add code for additional mass fixers
!   S. Malardel (Nov 2013): COMAD weights for SL interpolations
! End Modifications
!   -----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE INTDYNSL_MOD,ONLY : YYTRSCAW ,YYTLSCAW

!   -----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWK
CHARACTER(LEN=12) ,INTENT(IN)    :: CDINT
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(KPROMA,KFLEV,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(KPROMA,KFLEV,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSPSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!   -----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laihvt.intfb.h"
#include "laitvspcqm.intfb.h"
#include "laitri.intfb.h"

!   -----------------------------------------------------------------------

ASSOCIATE(NOPTMFIX=>YGFL%NOPTMFIX, LTRCMFPR=>YGFL%LTRCMFPR, &
 & LTRCMFIX=>YGFL%LTRCMFIX, YCOMP=>YGFL%YCOMP, LTRCMFBC=>YGFL%LTRCMFBC)
IF (LHOOK) CALL DR_HOOK('LAITRE_GFL',0,ZHOOK_HANDLE)

!   -----------------------------------------------------------------------

! 1. Origin point interpolations for GFL variables
!    ---------------------------------------------

! 1.1 SLHD interpolations
!     -------------------
! NOTE:
!   The SLHD versions of the LAIHVT and
!   LAITVSPCQM interpolations are currently not coded.

IF (CDINT == 'LAITQM(SLD) ') THEN

  ! Lagrange cubic polynomial with SLHD, quasi-monotonic
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLASLD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLOSLD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWSLD), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITQMH(SLD)') THEN

  ! Lagrange cubic polynomial with SLHD, quasi-monotonic in horizontal
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,1, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLASLD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLOSLD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWSLD), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITRI(SLD) ') THEN

  ! Lagrange cubic polynomial with SLHD
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,0, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLASLD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLOSLD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWSLD), &
   & PXSL,POUT)

! 1.2 COMAD (cubic) interpolations
!     -------------------
ELSEIF (CDINT == 'LAITQM(MAD) ') THEN

  ! Lagrange cubic polynomial with COMAD, quasi-monotonic
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PRSCAW(1,1,YYTRSCAW%M_WCLAMAD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLOMAD),PRSCAW(1,1,YYTRSCAW%M_WCLOMAD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWMAD), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITQMH(MAD)') THEN

  ! Lagrange cubic polynomial with COMAD, quasi-monotonic in horizontal
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,1, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PRSCAW(1,1,YYTRSCAW%M_WCLAMAD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLOMAD),PRSCAW(1,1,YYTRSCAW%M_WCLOMAD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWMAD), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITRI(MAD) ') THEN

  ! Lagrange cubic polynomial with COMAD
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,0, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PRSCAW(1,1,YYTRSCAW%M_WCLAMAD(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLOMAD),PRSCAW(1,1,YYTRSCAW%M_WCLOMAD(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWMAD), &
   & PXSL,POUT)

! 1.3 non-SLHD non-COMAD interpolations
!     -----------------------

ELSEIF (CDINT == 'LAIHVTQM    ') THEN 

  ! Hermite cubic polynomial on the vertical "HVT", quasi-monotonic
  CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVDERW),PRSCAW(1,1,YYTRSCAW%M_WHVW), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAIHVTQMH   ') THEN

  ! Hermite cubic polynomial on the vertical "HVT", quasi-monotonic 
  ! in horizontal
  CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,1, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVDERW),PRSCAW(1,1,YYTRSCAW%M_WHVW), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAIHVT      ') THEN

  ! Hermite cubic polynomial on the vertical "HVT"
  CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,0, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVDERW),PRSCAW(1,1,YYTRSCAW%M_WHVW), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITVSPCQM  ') THEN

  ! spline "VSPC", quasi-monotonic
  CALL LAITVSPCQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTWS),&
   & PXSPSL,POUT,PXSL)

ELSEIF (CDINT == 'LAITQM      ') THEN

  ! Lagrange cubic polynomial, quasi-monotonic
  IF (YCOMP(KGFL)%LMASSFIX.AND.LTRCMFIX.AND.(LTRCMFBC.OR.LTRCMFPR)) THEN
    IF (LTRCMFBC) THEN
  ! Bermejo & Conde algorithm using ECMWF QMSL cubic interp
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
        & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
        & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
        & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
        & PXSL,POUT)
    ELSEIF (LTRCMFPR) THEN
  ! Lagrange cubic polynomial
      IF (NOPTMFIX==1) THEN
  ! Priestley algorithm using ECMWF QMSL cubic interp
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
          & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
          & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
          & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
          & PXSL,POUT)
      ELSEIF (NOPTMFIX==2) THEN
  ! Classic Priestley algorithm starting from cubic interpolated field
        CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,0, &
          & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
          & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
          & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
          & PXSL,POUT)
      ENDIF
    ENDIF
  ELSE
! Lagrange cubic polynomial, quasi-monotonic
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,2, &
      & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
      & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
      & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
      & PXSL,POUT)
  ENDIF

ELSEIF (CDINT == 'LAITQMH     ') THEN

  ! Lagrange cubic polynomial, quasi-monotonic in horizontal
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,1, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
   & PXSL,POUT)

ELSEIF (CDINT == 'LAITRI      ') THEN

  ! Lagrange cubic polynomial
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,0, &
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(KWK)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(KWK)), &
   & KL0,PRSCAW(1,1,YYTRSCAW%M_WVINTW), &
   & PXSL,POUT)

ELSE
  CALL ABOR1('LAITRE_GFL: UNKNOWN INTERPOLATION TYPE: ' // CDINT)
ENDIF

!   -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE LAITRE_GFL
