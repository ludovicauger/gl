SUBROUTINE GNHGW2SVD( &
 & KSTART   ,KEND     ,PSP      ,PT       ,PSPD     , &
 & PNHX     ,PGW      ,PSVD                           &
 & )

#ifdef DOC
!* GNHGW2SVD - Conversion gw ---> svd.

! Purpose
! -------
!   Convert "g times vertical velocity w" to (pseudo)vertical divergence svd.

! Interface
! ---------
!   KSTART - start of work
!   KEND   - end of work
!   PSP    - ln(pi_S)
!   PT     - temperature
!   PSPD   - NH pressure departure
!   PNHX   - X-term (used only for d4)
!   PGW    - g times vertical velocity w
!   PSVD   - (pseudo)vertical divergence svd (d3 or d4)

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   11-Oct-2002 J. Masek (SHMI)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   03-Jun-2004 J. Masek   NH cleaning (NPDVAR, NVDVAR)
! End Modifications
!------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMDYNA  , ONLY : NVDVAR   ,NPDVAR
USE YOMGEM   , ONLY : VAH      ,VBH      ,VC       ,VDELB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP (NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT  (NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD(NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(NPROMA,   NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGW (NPROMA, 0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVD(NPROMA,   NFLEVG)

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZDELP (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRDELP(NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZLNPR (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZALPH (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRTGR (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRPRE (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRPP  (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZPREF (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZPDEP (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZGDW  (NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZPREH (NPROMA, 0:NFLEVG)

! -----------------------------------------------------------------------------

#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

! -----
! compute pressures
! -----

! convert ln(pi_S) to pi_S
DO JROF = KSTART, KEND
  ZPREH(JROF, NFLEVG) = EXP(PSP(JROF))
ENDDO

! compute half and full level pressures pi
CALL GPPREH( &
 & NPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VAH      , &
 & VBH      ,ZPREH                                    &
 & )  
CALL GPXYB( &
 & NPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VDELB    , &
 & VC       ,ZPREH    ,ZDELP    ,ZRDELP   ,ZLNPR    , &
 & ZALPH    ,ZRTGR    ,ZRPRE    ,ZRPP                 &
 & )  
CALL GPPREF( &
 & NPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VAH      , &
 & VBH      ,ZALPH    ,ZPREH    ,ZPREF                &
 & )  

! transform NH pressure departure to (p - pi)
IF ( NPDVAR == 2 ) THEN
 
  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      ZPDEP(JROF, JLEV) = ( EXP(PSPD(JROF, JLEV)) - 1.0_JPRB )* &
       & ZPREF(JROF, JLEV)
    ENDDO
  ENDDO

ENDIF

! -----
! transform gw ---> svd
! -----

! transform into gw into -g.dw
DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KEND
    ZGDW(JROF, JLEV) = PGW(JROF, JLEV - 1) - PGW(JROF, JLEV)
  ENDDO
ENDDO

! transform -g.dw into svd
IF ( NVDVAR == 3 ) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      PSVD(JROF, JLEV) = ZGDW(JROF, JLEV)/ &
       & ( RD*PT(JROF, JLEV)*ZLNPR(JROF, JLEV) )* &
       & ( ZPDEP(JROF, JLEV)/ZPREF(JROF, JLEV) + 1.0_JPRB )
    ENDDO
  ENDDO

ELSEIF ( NVDVAR == 4 ) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      PSVD(JROF, JLEV) = ZGDW(JROF, JLEV)/ &
       & ( RD*PT(JROF, JLEV)*ZLNPR(JROF, JLEV) )* &
       & ( ZPDEP(JROF, JLEV)/ZPREF(JROF, JLEV) + 1.0_JPRB ) + &
       & PNHX(JROF, JLEV)
    ENDDO
  ENDDO

ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',1,ZHOOK_HANDLE)

END SUBROUTINE GNHGW2SVD

