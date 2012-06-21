SUBROUTINE GNHD3( &
 ! --- INPUT -----------------------------------------------------------------
 & KFLEV,KPROMA,KSTART,KEND, &
 & PDIV,PNHX,PDVER,PR, &
 ! --- OUTPUT ----------------------------------------------------------------
 & P3DIVG &
 & )

#ifdef DOC
! GNHD3 - Diagnose D3-term in the NH model.

! Purpose
! -------
!   Diagnose D3-term in the NH model from D, X, dver, R.
!    D3 = D + X + dver (Rd/R) = D + dqua + dver (Rd/R - 1)
!   Remember that:
!    dver = - (g pre)/(Rd T) (d w/d prehyd)
!    dver (Rd/R) = - (g pre)/(RT) (d w/d prehyd)
!    dqua = dver + X

! Interface
! ---------
!   * INPUT:
!   KFLEV   - number of levels.
!   KPROMA  - length of work.
!   KSTART  - start of work.
!   KEND    - end of work.
!   PDIV    - Horizontal divergence D = grad V at full levels.
!   PNHX    - X-term at full levels.
!   PDVER   - vertical divergence at full levels.
!   PR      - R at full levels.

!   * OUTPUT:
!   P3DIVG  - D3-term at full levels.

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   06 Dec 2004 K. Yessad (after GNHPDVD).

! Modifications
! -------------
! End Modifications
!---------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P3DIVG(KPROMA,KFLEV) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHD3',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KEND
    P3DIVG(JROF,JLEV)=PDIV(JROF,JLEV)+PNHX(JROF,JLEV) &
     & +PDVER(JROF,JLEV)*(RD/PR(JROF,JLEV))
  ENDDO
ENDDO

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHD3',1,ZHOOK_HANDLE)

END SUBROUTINE GNHD3

