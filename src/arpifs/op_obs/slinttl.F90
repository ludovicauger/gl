SUBROUTINE SLINTTL(KPROMB,YDSL,PLAT,PLON,PB1,PBF)

!**** *SLINTTL* - Horizontal interpolation of the model variables
!               from grid points to observation points by using
!               interpolation routines (TL)

!     Purpose.
!     -------
!           Feeding the tables GOMMV,GOSMV,GSMMV,GSSMV,GSCMV with the
!     variables at the observation points, from the model variables in
!     grid points. These tables are containing the quantity called Xmvo
!     in the scientific documentation.

!     Interface.
!     ---------
!        CALL SLINTTL(..)
!     where: 
!            KPROMB    : Length of work.                          (in)
!            YDSL      : SL_STRUCT definition                     (inout)
!            PLAT      : Latitude of interpolation point.         (in)
!            PLON      : Longitude of interpolation point.        (in)
!            PB1       : Interpolation buffer.                    (inout)
!            PBF       : Interpolated quantities.                 (out)

!     Externals. See includes below.
!     ---------

!     Author: Deborah Salmond after Drasko Vasiljevic's SLINT

!     Modifications.
!     -------------
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH     
USE YOMCT0   , ONLY : LRPLANE
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : NLOENG   ,R4JP
USE YOMLEG   , ONLY : YRCSGLEG ,RIPI
USE YOMSC2   , ONLY : NFLDOBB1_TLAD
USE YOMOBS   , ONLY : NOBSHOR
USE YOMMP    , ONLY : NFRSTLOFF
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBF(KPROMB,NFLDOBB1_TLAD)

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB) :: ZLEV(KPROMB,1)
REAL(KIND=JPRB) :: ZDSLAT(KPROMB,1)
REAL(KIND=JPRB) :: ZCSLA (KPROMB,1,2:4)
REAL(KIND=JPRB) :: ZDSLON(KPROMB,1,0:3)
REAL(KIND=JPRB) :: ZCSLO (KPROMB,1,3,2)
INTEGER(KIND=JPIM) :: IL0S(KPROMB,1,0:3)
INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: IL0ULI(KPROMB,2,2),IL0UDI(KPROMB,0:3,0:3)
INTEGER(KIND=JPIM) :: IDEP(KPROMB,NFLEVG)
INTEGER(KIND=JPIM) :: ILATGPP(KPROMB),ILONGPP(KPROMB)

INTEGER(KIND=JPIM) :: ISPLTHOI, IDIMK
INTEGER(KIND=JPIM) :: IFLDN, IFLDX, IGLGLO, IHOR,&
 & IHVI, IWIS, J1, JGL, JLAT, JFLD

LOGICAL :: LLSLHD,LLSLHDQUAD,LLSLHD_OLD,LL3DTURB

REAL(KIND=JPRB) :: ZDEPI, ZPIS2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LASCAW/ELASCAW
! a) input - array dimensions contracted
INTEGER(KIND=JPIM) :: IUN_VAUTF(1)
REAL(KIND=JPRB) :: ZUN_SLD(1,3)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_3DTW(1)
REAL(KIND=JPRB) :: ZUN_VETAF(1)
REAL(KIND=JPRB) :: ZUN_VETAH(1)
REAL(KIND=JPRB) :: ZUN_VCUICO(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1)
! b) output - array dimensions kept for safety
INTEGER(KIND=JPIM) :: IUN_LEV(KPROMB,1)
INTEGER(KIND=JPIM) :: IUN_LH0(KPROMB,1,0:3)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMB,1,3,2)
REAL(KIND=JPRB) :: ZUN_DVER(KPROMB,1)
REAL(KIND=JPRB) :: ZUN_VINTW(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMB,1,3)
REAL(KIND=JPRB) :: ZUN_VINTWS(KPROMB,1,1:4)
REAL(KIND=JPRB) :: ZUN_VDERW(KPROMB,1,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(KPROMB,1,0)      ! case KHVI=0

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elascaw.intfb.h"
#include "laiddiobs.intfb.h"
#include "laidliobs.intfb.h"
#include "lascaw.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLINTTL',0,ZHOOK_HANDLE)

!    -------------------------------------------------------------------
!*       1. PRESET INTERPOLATION AT OBS. POINTS
!           -----------------------------------

CALL GSTATS(1856,0)
IWIS = NOBSHOR
IF ( IWIS /= 201.AND. IWIS /= 203 ) THEN
  CALL ABOR1('SLINTTL: UNKNOWN INTERPOL. NO:')
ENDIF
IFLDN=1
IFLDX=NFLDOBB1_TLAD
IHOR=0
IHVI=0
ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI

DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-YDSL%NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+YDSL%NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

DO JLAT=MAX(NDGSAH,LBOUND(YDSL%NSLOFF,1)),MIN(NDGENH,UBOUND(YDSL%NSLOFF,1))
  ISTALAT(JLAT)=YDSL%NSLOFF(JLAT)
ENDDO

ZLEV(:,:) = 0.0_JPRB

!    -------------------------------------------------------------------
!*       2. SET INTERPOLATION/BUFFER PARAMETERS
!           -----------------------------------

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.
LLSLHD_OLD =.FALSE.

ISPLTHOI=0
LL3DTURB=.FALSE.
IDIMK=1

IF ( LRPLANE ) THEN
  CALL ELASCAW(YDSL,KPROMB,IDIMK,1,KPROMB,1,1,NDGSAH,NDGENH,&
   & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & IFLDN,IFLDX,ISTALAT,IWIS,IHOR,IHVI,&
   & LLSLHD,LLSLHDQUAD,LLSLHD_OLD,LL3DTURB,ISPLTHOI,&
   & PLON,PLAT,ZLEV,&
   & ZUN_VETAF,ZUN_VETAH,IUN_VAUTF,&
   & ZUN_VCUICO,ZUN_VSLD,ZUN_VSLDW,1,1.0_JPRB,&
   & ZUN_KAPPA,ZUN_KAPPAM,ZUN_KAPPAH,ILATGPP,ILONGPP,&
   & ZDSLAT,ZCSLA,ZUN_CLASLD,ZDSLON,ZCSLO,ZUN_CLOSLD,&
   & IL0S,IUN_LH0,IUN_LEV,&
   & ZUN_DVER,ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
   & ZUN_VDERW,ZUN_HVW,IDEP)  
ELSE
  CALL LASCAW(YDSL,KPROMB,IDIMK,1,KPROMB,1,1,NDGSAH,NDGENH,&
   & IFLDN,ISTALAT,IWIS,IHOR,IHVI,&
   & LLSLHD,LLSLHDQUAD,LLSLHD_OLD,LL3DTURB,ISPLTHOI,&
   & R4JP,ZPIS2,ZLSDEPI,YRCSGLEG%RLATI(NDGSAH:),&
   & RIPI(NDGSAH:NDGENH,1:3),ZUN_SLD,ZUN_SLDW,ZUN_3DTW,&
   & PLON,PLAT,ZLEV,&
   & ZUN_VETAF,ZUN_VETAH,IUN_VAUTF,&
   & ZUN_VCUICO,ZUN_VSLD,ZUN_VSLDW,1,1.0_JPRB,&
   & ZUN_KAPPA,ZUN_KAPPAM,ZUN_KAPPAH,&
   & ZDSLAT,ZCSLA,ZUN_CLASLD,ZDSLON,ZCSLO,ZUN_CLOSLD,&
   & IL0S,IUN_LH0,IUN_LEV,&
   & ZUN_DVER,ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
   & ZUN_VDERW,ZUN_HVW)
ENDIF
CALL GSTATS(1856,1)

IF (IWIS == 201) THEN
  DO J1 = 1 , KPROMB
    IL0ULI(J1,1,1) = IL0S(J1,1,1)+1
    IL0ULI(J1,1,2) = IL0S(J1,1,1)+2
    IL0ULI(J1,2,1) = IL0S(J1,1,2)+1
    IL0ULI(J1,2,2) = IL0S(J1,1,2)+2
  ENDDO
ELSEIF (IWIS == 203) THEN
  DO J1 = 1 , KPROMB
    IL0UDI(J1,0,0) = 0
    IL0UDI(J1,0,1) = IL0S(J1,1,0)+1
    IL0UDI(J1,0,2) = IL0S(J1,1,0)+2
    IL0UDI(J1,0,3) = 0
    IL0UDI(J1,1,0) = IL0S(J1,1,1)+0
    IL0UDI(J1,1,1) = IL0S(J1,1,1)+1
    IL0UDI(J1,1,2) = IL0S(J1,1,1)+2
    IL0UDI(J1,1,3) = IL0S(J1,1,1)+3
    IL0UDI(J1,2,0) = IL0S(J1,1,2)+0
    IL0UDI(J1,2,1) = IL0S(J1,1,2)+1
    IL0UDI(J1,2,2) = IL0S(J1,1,2)+2
    IL0UDI(J1,2,3) = IL0S(J1,1,2)+3
    IL0UDI(J1,3,0) = 0
    IL0UDI(J1,3,1) = IL0S(J1,1,3)+1
    IL0UDI(J1,3,2) = IL0S(J1,1,3)+2
    IL0UDI(J1,3,3) = 0
  ENDDO
  DO J1 = 1 , KPROMB
    IL0ULI(J1,1,1) = IL0S(J1,1,1)+1
    IL0ULI(J1,1,2) = IL0S(J1,1,1)+2
    IL0ULI(J1,2,1) = IL0S(J1,1,2)+1
    IL0ULI(J1,2,2) = IL0S(J1,1,2)+2
  ENDDO
ENDIF

!    -------------------------------------------------------------------
!*       3. INTERPOLATIONS NOT REQUIRING LAND-SEA MASK
!           ------------------------------------------

IF(KPROMB == 0) THEN
  IF (LHOOK) CALL DR_HOOK('SLINTTL',1,ZHOOK_HANDLE)
  RETURN  ! To avoid problems with array bound checking
ENDIF

CALL GSTATS(1020,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JFLD)
DO JFLD=1,NFLDOBB1_TLAD
  IF(IWIS == 201)THEN
    CALL LAIDLIOBS(YDSL%NASLB1,KPROMB,1,KPROMB,1,1,IFLDN,IFLDX,&
     & ZDSLAT,ZDSLON(1,1,1),IL0ULI,&
     & PB1(1,JFLD),PBF(1,JFLD))
  ELSEIF (IWIS == 203)THEN
    CALL LAIDDIOBS(YDSL%NASLB1,KPROMB,1,KPROMB,1,   1,&
     & IFLDN,IFLDX,ZCSLA,ZDSLON,ZCSLO,IL0UDI,&
     & PB1(1,JFLD),PBF(1,JFLD))
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1020,1)

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINTTL',1,ZHOOK_HANDLE)
END SUBROUTINE SLINTTL
