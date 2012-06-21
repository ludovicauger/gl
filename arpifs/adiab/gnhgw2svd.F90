SUBROUTINE GNHGW2SVD( &
 & KSTART ,&! (I) start of work
 & KEND   ,&! (I) end of work
 & PSP    ,&! (I) ln(pi_S)
 & PT     ,&! (I) temperature
 & PSPD   ,&! (I) NH pressure departure
 & PNHX   ,&! (I) X-term (used only for d4)
 & PGW    ,&! (I) g times vertical velocity w
 & PSVD    &! (O) (pseudo)vertical divergence svd (d_hat, d1, d2, d3 or d4)
 & )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST , ONLY : RD
USE YOMDIM , ONLY : NPROMA , NFLEVG
USE YOMDYN , ONLY :     SITLAF , SILNPR , SIDPHI
USE YOMDYNA, ONLY : NVDVAR , NPDVAR
USE YOMGEM , ONLY : VAH    , VBH    , VC     , VDELB

#ifdef DOC

!* GNHGW2SVD - Conversion gw ---> svd.

!     Purpose.
!     --------
!        Convert "g times vertical velocity w"
!        to (pseudo)vertical divergence svd.

!     Explicit arguments :
!     --------------------
!        See interface

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        J. Masek (SHMI)

!     Modifications.
!     --------------
!        11-10-2002, J. Masek:
!          Original. Created from older routine GNHW taken from J. Vivoda.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! -----
! subroutine arguments
! -----

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGW(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVD(NPROMA,NFLEVG) 
! -----
! local variables
! -----

INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRB) :: ZDELP (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZRDELP(NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZLNPR (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZALPH (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZRTGR (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZRPRE (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZRPP  (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZPREF (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZPDEP (NPROMA, NFLEVG)
REAL(KIND=JPRB) :: ZGDW  (NPROMA, NFLEVG)

REAL(KIND=JPRB) :: ZPREH (NPROMA, 0:NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"

! -----
! compute pressures
! -----

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',0,ZHOOK_HANDLE)
IF ( NVDVAR > 1 ) THEN
 
  ! convert ln(pi_S) to pi_S
  ZPREH(KSTART:KEND, NFLEVG) = EXP(PSP(KSTART:KEND))

  ! compute half and full level pressures pi
  CALL GPPREH( &
   & NPROMA , KSTART , KEND   , NFLEVG , VAH    , &
   & VBH    , ZPREH                               &
   & )  
  CALL GPXYB( &
   & NPROMA , KSTART , KEND   , NFLEVG , VDELB  , &
   & VC     , ZPREH  , ZDELP  , ZRDELP , ZLNPR  , &
   & ZALPH  , ZRTGR  , ZRPRE  , ZRPP              &
   & )  
  CALL GPPREF( &
   & NPROMA , KSTART , KEND   , NFLEVG , VAH    , &
   & VBH    , ZALPH  , ZPREH  , ZPREF             &
   & )  

  ! transform NH pressure departure to (p - pi)
  IF ( NPDVAR == 0 ) THEN

    DO JL = 1, NFLEVG
      ZPDEP(KSTART:KEND, JL) = PSPD(KSTART:KEND, JL)* &
       & SITLAF(JL)  
    ENDDO

  ELSEIF ( NPDVAR == 1 ) THEN

    ZPDEP(KSTART:KEND, 1:NFLEVG) = PSPD(KSTART:KEND, 1:NFLEVG)* &
     & ZPREF(KSTART:KEND, 1:NFLEVG)  

  ELSEIF ( NPDVAR == 2 ) THEN

    ZPDEP(KSTART:KEND, 1:NFLEVG) = ( EXP(PSPD(KSTART:KEND, 1:NFLEVG)) - &
     & 1.0_JPRB )*ZPREF(KSTART:KEND, 1:NFLEVG)  

  ENDIF

ENDIF

! -----
! transform gw ---> svd
! -----

! transform into gw into -g.dw
DO JL = 1, NFLEVG
  ZGDW(KSTART:KEND, JL) = PGW(KSTART:KEND, JL - 1) - PGW(KSTART:KEND, JL)
ENDDO

! transform -g.dw into svd

IF ( NVDVAR == 0 ) THEN

  DO JL = 1, NFLEVG
    PSVD(KSTART:KEND, JL) = ZGDW(KSTART:KEND, JL)/SIDPHI(JL)
  ENDDO

ELSEIF ( NVDVAR == 1 ) THEN

  DO JL = 1, NFLEVG
    PSVD(KSTART:KEND, JL) = ZGDW(KSTART:KEND, JL)/ &
     & ( RD*PT(KSTART:KEND, JL)*SILNPR(JL) )  
  ENDDO

ELSEIF ( NVDVAR == 2 ) THEN

  PSVD(KSTART:KEND, 1:NFLEVG) = ZGDW(KSTART:KEND, 1:NFLEVG)/ &
   & ( RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND,1:NFLEVG) )  

ELSEIF ( NVDVAR == 3 ) THEN

  PSVD(KSTART:KEND, 1:NFLEVG) = ZGDW(KSTART:KEND, 1:NFLEVG)/ &
   & ( RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND, 1:NFLEVG) )* &
   & ( ZPDEP(KSTART:KEND, 1:NFLEVG)/ZPREF(KSTART:KEND, 1:NFLEVG) + 1.0_JPRB )  

ELSEIF ( NVDVAR == 4 ) THEN

  PSVD(KSTART:KEND, 1:NFLEVG) = ZGDW(KSTART:KEND, 1:NFLEVG)/ &
   & ( RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND, 1:NFLEVG) )* &
   & ( ZPDEP(KSTART:KEND, 1:NFLEVG)/ZPREF(KSTART:KEND, 1:NFLEVG) + 1.0_JPRB ) + &
   & PNHX(KSTART:KEND, 1:NFLEVG)  

ENDIF

IF (LHOOK) CALL DR_HOOK('GNHGW2SVD',1,ZHOOK_HANDLE)
END SUBROUTINE GNHGW2SVD

