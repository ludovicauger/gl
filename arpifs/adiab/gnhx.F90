SUBROUTINE GNHX( &
 & KPROMA   ,KSTART   ,KEND     ,POROGL   ,POROGM   , &
 & POROGLL  ,POROGLM  ,POROGMM  ,PSP      ,PSPL     , &
 & PSPM     ,PT       ,PTL      ,PTM      ,PQ       , &
 & PQL      ,PQM      ,PL       ,PLL      ,PLM      , &
 & PI       ,PIL      ,PIM      ,PUF      ,PUFL     , &
 & PVF      ,PVFL     ,PVOR     ,PDIV     ,PPD      , &
 & PPDL     ,PPDM     ,PNHX                           &
 & )

! -----
! REMARK:
! Variables PLL, PLM, PIL, PIM are not used currently, but they
! might be needed in corrected version of GPRT.
! -----

#ifdef DOC
! GNHX - Diagnose X-term

! Purpose
! -------
!   Diagnose X-term (D3 = D + X + dw/dz)

! Interface
! ---------
!   KPROMA  - length of work
!   KSTART  - start of work
!   KEND    - end of work
!   POROGL  - zonal gradient of surface geopotential
!   POROGM  - meridional gradient of surface geopotential
!   POROGLL - xx derivative of surface geopotential
!   POROGLM - xy derivative of surface geopotential
!   POROGMM - yy derivative of surface geopotential
!   PSP     - ln(pi_S)
!   PSPL    - zonal gradient of ln(pi_S)
!   PSPM    - meridional gradient of ln(pi_S)
!   PT      - temperature T
!   PTL     - zonal gradient of temperature
!   PTM     - meridional gradient of temperature
!   PQ      - specific humidity q
!   PQL     - zonal gradient of q
!   PQM     - meridional gradient of q
!   PL      - specific mass of liquid ql
!   PLL     - zonal gradient of ql
!   PLM     - meridional gradient of ql
!   PI      - specific mass of ice qi
!   PIL     - zonal gradient of qi
!   PIM     - meridional gradient of qi
!   PUF     - U-wind at full levels
!   PUFL    - zonal gradient of U-wind at full levels
!   PVF     - V-wind at full levels
!   PVFL    - zonal gradient of V-wind at full levels
!   PVOR    - vorticity
!   PDIV    - divergence D
!   PPD     - NH pressure departure (depends on NPDVAR)
!   PPDL    - zonal gradient of NH pressure departure
!   PPDM    - meridional gradient of NH pressure departure
!   PNHX    - X-term

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   08-Mar-2002 J. Masek (SHMI)

! Modifications
! -------------
!   11-Oct-2002 J. Masek      Subroutine enters al25t2 together with a new
!                             sponge. Removed bug: Forgotten conversion
!                             ln(pi_S) ---> pi_S.
!   31-Jan-2003 P. Smolikova  cleaning, use of KPROMA
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   03-Jun-2004 J. Masek      NH cleaning (NPDVAR)
! End Modifications
!---------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD       ,RV
USE YOMCT0   , ONLY : LSPRT
USE YOMDIM   , ONLY : NFLEVG
USE YOMDYNA  , ONLY : NPDVAR
USE YOMGEM   , ONLY : VAH      ,VBH      ,VDELB    ,VC
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 

REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP    (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL   (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPM   (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT     (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ     (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQL    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL     (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLL    (KPROMA, NFLEVG) ! arg NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLM    (KPROMA, NFLEVG) ! arg NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI     (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIL    (KPROMA, NFLEVG) ! arg NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIM    (KPROMA, NFLEVG) ! arg NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUFL   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFL   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPD    (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPDL   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPDM   (KPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNHX   (KPROMA, NFLEVG) 

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZPIS  (KPROMA)          ! surface pressure pi_S
REAL(KIND=JPRB) :: ZPISL (KPROMA)          ! zonal derivative of pi_S
REAL(KIND=JPRB) :: ZPISM (KPROMA)          ! meridional derivative of pi_S

! auxiliary variables for the calculation of grad(phi)
REAL(KIND=JPRB) :: ZCPD  (KPROMA)
REAL(KIND=JPRB) :: ZCRT  (KPROMA)
REAL(KIND=JPRB) :: ZCPIS (KPROMA)
REAL(KIND=JPRB) :: ZDPHI (KPROMA)
REAL(KIND=JPRB) :: ZRTR  (KPROMA)

REAL(KIND=JPRB) :: ZALPH (KPROMA, NFLEVG)  ! alpha
REAL(KIND=JPRB) :: ZLNPR (KPROMA, NFLEVG)  ! delta(pi)/pi
REAL(KIND=JPRB) :: ZDPI  (KPROMA, NFLEVG)  ! delta(pi)
REAL(KIND=JPRB) :: ZRDPI (KPROMA, NFLEVG)  ! 1/delta(pi)
REAL(KIND=JPRB) :: ZPIF  (KPROMA, NFLEVG)  ! pi at full levels
REAL(KIND=JPRB) :: ZRPIF (KPROMA, NFLEVG)  ! 1/pi at full levels
REAL(KIND=JPRB) :: ZRPP  (KPROMA, NFLEVG)  ! 1/pi**2 at full levels
REAL(KIND=JPRB) :: ZRTGR (KPROMA, NFLEVG)  ! 1/delta(pi)*(VDELB + VC/pi)
REAL(KIND=JPRB) :: ZPPI  (KPROMA, NFLEVG)  ! p/pi
REAL(KIND=JPRB) :: ZCP   (KPROMA, NFLEVG)  ! specific heat of air cp
REAL(KIND=JPRB) :: ZR    (KPROMA, NFLEVG)  ! gas "constatnt" of air R
REAL(KIND=JPRB) :: ZRR   (KPROMA, NFLEVG)  ! reduced R, i.e. R*pi/p
REAL(KIND=JPRB) :: ZKAPPA(KPROMA, NFLEVG)  ! kappa = R/cp
REAL(KIND=JPRB) :: ZRT   (KPROMA, NFLEVG)  ! RT
REAL(KIND=JPRB) :: ZRTL  (KPROMA, NFLEVG)  ! zonal gradient of RT
REAL(KIND=JPRB) :: ZRTM  (KPROMA, NFLEVG)  ! meridional gradient of RT
REAL(KIND=JPRB) :: ZWUV  (KPROMA, NFLEVG)  ! interpolation weights for half 
                                           ! level wind

REAL(KIND=JPRB) :: ZPHIHL(KPROMA, 0:NFLEVG)  ! zonal component of grad(phi)
REAL(KIND=JPRB) :: ZPHIHM(KPROMA, 0:NFLEVG)  ! merid component of grad(phi)
REAL(KIND=JPRB) :: ZPIH  (KPROMA, 0:NFLEVG)  ! pi at half levels
REAL(KIND=JPRB) :: ZUH   (KPROMA, 0:NFLEVG)  ! U-wind at half levels
REAL(KIND=JPRB) :: ZVH   (KPROMA, 0:NFLEVG)  ! V-wind at half levels

! -----------------------------------------------------------------------------

#include "gphluv.intfb.h"
#include "gphlwi.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprcp.intfb.h"
#include "gprt.intfb.h"
#include "gpxyb.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHX',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

! -----
! computation of pressures
! -----

! convert ln(pi_S) to pi_S (same for derivatives)
DO JROF = KSTART, KEND
  ZPIS (JROF) = EXP(PSP(JROF))
  ZPISL(JROF) = ZPIS(JROF)*PSPL(JROF)
  ZPISM(JROF) = ZPIS(JROF)*PSPM(JROF)
ENDDO

! half level pressure
DO JROF = KSTART, KEND
  ZPIH(JROF ,NFLEVG) = ZPIS(JROF)
ENDDO
CALL GPPREH( &
 & KPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VAH      , &
 & VBH      ,ZPIH                                     &
 & )

! auxiliary quantities
CALL GPXYB( &
 & KPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VDELB    , &
 & VC       ,ZPIH     ,ZDPI     ,ZRDPI    ,ZLNPR    , &
 & ZALPH    ,ZRTGR    ,ZRPIF    ,ZRPP                 &
 & )

! full level pressure
CALL GPPREF( &
 & KPROMA   ,KSTART   ,KEND     ,NFLEVG   ,VAH      , &
 & VBH      ,ZALPH    ,ZPIH     ,ZPIF                 &
 & )  

! -----
! computation of p/pi
! -----

IF ( NPDVAR == 2 ) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KEND
      ZPPI(JROF, JLEV) = EXP(PPD(JROF, JLEV))
    ENDDO
  ENDDO

ENDIF

! -----
! computation of R, cp, kappa
! -----

CALL GPRCP( &
 & KPROMA   ,KSTART   ,KEND     ,NFLEVG   ,PQ       , &
 & PI       ,PL       ,ZCP      ,ZR       ,ZKAPPA     &
 & )  

! -----
! computation of reduced R
! -----

DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KEND
    ZRR(JROF, JLEV) = ZR(JROF, JLEV)/ZPPI(JROF, JLEV)
  ENDDO
ENDDO

! -----
! computation of RT, grad(RT)
! -----

CALL GPRT( &
 & LSPRT    ,KPROMA   ,KSTART   ,KEND     ,NFLEVG   , &
 & RD       ,RV       ,ZR       ,PT       ,PTL      , &
 & PTM      ,PQL      ,PQM      ,ZRT      ,ZRTL     , &
 & ZRTM     ,'GPRT'                                   &
 & )  

! -----
! computation of half level wind
! -----

! compute interpolation weights
CALL GPHLWI( &
 & KPROMA   ,KSTART   ,KEND     ,ZLNPR    ,ZALPH    , &
 & ZWUV     ,'GPHLWI'                                 &
 & )  

! interpolate wind into half levels
CALL GPHLUV( &
 & KPROMA   ,KSTART   ,KEND     ,PUF      ,PVF      , &
 & ZUH      ,ZVH      ,ZWUV     ,POROGL   ,POROGM   , &
 & POROGLL  ,POROGMM  ,POROGLM  ,PVOR     ,PDIV     , &
 & PUFL     ,PVFL     ,ZALPH    ,PT       ,ZRR      , &
 & 'GPHLUV'                                           &
 & )  

! -----
! summation of grad(phi), evaluation of terms X
! -----

! gradient of surface geopotential
DO JROF = KSTART, KEND
  ZPHIHL(JROF, NFLEVG) = POROGL(JROF)
  ZPHIHM(JROF, NFLEVG) = POROGM(JROF)
ENDDO

DO JLEV = NFLEVG, 1, -1

  IF ( NPDVAR == 2 ) THEN

    DO JROF = KSTART, KEND
      ZRTR (JROF) = ZRT  (JROF, JLEV)/ZPPI(JROF, JLEV)
      ZCRT (JROF) = ZLNPR(JROF, JLEV)/ZPPI(JROF, JLEV)
      ZCPIS(JROF) = -ZRTR(JROF)*VC(JLEV)*ZRPP(JROF, JLEV)
      ZCPD (JROF) = -ZCRT(JROF)*ZRTR(JROF)*ZPPI(JROF, JLEV)  
    ENDDO

  ENDIF

  DO JROF = KSTART, KEND

    ! gradient of geopotential
    ZPHIHL(JROF, JLEV - 1) = ZPHIHL(JROF, JLEV) + &
     & ZCRT(JROF)*ZRTL(JROF, JLEV) + &
     & ZCPIS(JROF)*ZPISL(JROF) + &
     & ZCPD(JROF)*PPDL(JROF, JLEV)  
    ZPHIHM(JROF, JLEV - 1) = ZPHIHM(JROF, JLEV) + &
     & ZCRT(JROF)*ZRTM(JROF, JLEV) + &
     & ZCPIS(JROF)*ZPISM(JROF) + &
     & ZCPD(JROF)*PPDM(JROF, JLEV)  

    ! geopotential difference across layer
    ! (be careful ZDPHI > 0 is in fact -delta phi)
    ZDPHI(JROF) = ZLNPR(JROF, JLEV)*ZRTR(JROF)

    ! computation of X-term
    PNHX(JROF, JLEV) = ( &
     & (ZUH(JROF, JLEV) - PUF(JROF, JLEV))*ZPHIHL(JROF, JLEV) + &
     & (ZVH(JROF, JLEV) - PVF(JROF, JLEV))*ZPHIHM(JROF, JLEV) + &
     & (PUF(JROF, JLEV) - ZUH(JROF, JLEV - 1))*ZPHIHL(JROF, JLEV - 1) + &
     & (PVF(JROF, JLEV) - ZVH(JROF, JLEV - 1))*ZPHIHM(JROF, JLEV - 1) &
     & )/ZDPHI(JROF)

  ENDDO

ENDDO

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHX',1,ZHOOK_HANDLE)

END SUBROUTINE GNHX

