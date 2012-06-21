SUBROUTINE GNHSVD2GW( &
 & KSTART   ,KEND     ,PSP      ,PT       ,PSPD     , &
 & POROGL   ,POROGM   ,PUS      ,PVS      ,PNHX     , &
 & PSVD     ,PGW                                      &
 & )

#ifdef DOC
! GNHSVD2GW - Conversion svd ---> gw

! Purpose
! -------
!   Convert (pseudo)vertical divergence svd to "g times vertical velocity w".

! Interface
! ---------
!   KSTART - start of work
!   KEND   - end of work
!   PSP    - ln(pi_S)
!   PT     - temperature
!   PSPD   - NH pressure departure
!   POROGL - zonal derivative of surface geopotential
!   POROGM - meridional derivative of surface geopotential
!   PUS    - surface U wind
!   PVS    - surface V wind
!   PNHX   - X-term (used only for d4)
!   PSVD   - (pseudo)vertical divergence svd (d3 or d4)
!   PGW    - g times vertical velocity w

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   J. Masek (SHMI)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   03-Jun-2004 J. Masek   NH cleaning (NPDVAR, NVDVAR)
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

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP   (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT    (NPROMA,   NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD  (NPROMA,   NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS   (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS   (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX  (NPROMA,   NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD  (NPROMA,   NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGW   (NPROMA, 0:NFLEVG) 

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

IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',0,ZHOOK_HANDLE)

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
! transform svd ---> gw
! -----

! transform svd into -g.dw
IF ( NVDVAR == 3 ) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      ZGDW(JROF, JLEV) = PSVD(JROF, JLEV)* &
       & RD*PT(JROF, JLEV)*ZLNPR(JROF, JLEV)/ &
       & ( ZPDEP(JROF, JLEV)/ZPREF(JROF, JLEV) + 1.0_JPRB )  
    ENDDO
  ENDDO

ELSEIF ( NVDVAR == 4 ) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      ZGDW(JROF, JLEV) = (PSVD(JROF, JLEV) - PNHX(JROF, JLEV))* &
       & RD*PT(JROF, JLEV)*ZLNPR(JROF, JLEV)/ &
       & ( ZPDEP(JROF, JLEV)/ZPREF(JROF, JLEV) + 1.0_JPRB )  
    ENDDO
  ENDDO

ENDIF

! determine gw at surface (free slip boundary condition)
DO JROF = KSTART, KEND
  PGW(JROF, NFLEVG) = PUS(JROF)*POROGL(JROF) + PVS(JROF)*POROGM(JROF)
ENDDO

! transform -g.dw into gw
DO JLEV = NFLEVG, 1, -1
  DO JROF = KSTART, KEND
    PGW(JROF, JLEV - 1) = PGW(JROF, JLEV) + ZGDW(JROF, JLEV)
  ENDDO
ENDDO

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHSVD2GW',1,ZHOOK_HANDLE)

END SUBROUTINE GNHSVD2GW

