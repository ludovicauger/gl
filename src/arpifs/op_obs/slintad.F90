SUBROUTINE SLINTAD(KPROMB,YDSL,KFIELDS,PLAT,PLON,PB1,PBF,YDGOM)

!**** *SLINTAD* - Horizontal interpolation of the model variables
!               from grid points to observation points by using
!               interpolation routines (adjoint)

!     Purpose.
!     -------
!           Feeding the tables GOMMV,GOSMV,GSMMV,GSSMV,GSCMV with the
!     variables at the observation points, from the model variables in
!     grid points. These tables are containing the quantity called Xmvo
!     in the scientific documentation.

!     Interface.
!     ---------
!        CALL SLINTAD(..)
!     where: 
!            KPROMB    : Length of work.                          (in)
!            YDSL      : SL_STRUCT definition                     (inout)
!            KFIELDS   : Number of fields in array PBF            (in)
!            PLAT      : Latitude of interpolation point.         (in)
!            PLON      : Longitude of interpolation point.        (in)
!            PB1       : Interpolation buffer.
!            PBF       : Interpolated quantities.
!            YDGOM     : GOM buffer.

!     Externals. See includes below.
!     ---------

!     Author: Drasko Vasiljevic
!     Date  : 92-05-19

!     Modifications
!     -------------
!     03-05-15 C. Fischer  : add arg in call to elascaw (usual monkey business)
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     2004-Nov F. Vana     : update of arguments of (E)LASCAW
!     09-Jan-2007 F. Vana  : arguments update for ELASCAW
!     28-Aug-2007 F. Vana  : update of arguments of (E)LASCAW
!     07-Nov-2007 J. Masek : update of arguments of (E)LASCAW
!     20-Aug-2008 F. Vana  : Weights driven interpolation.
!     K. Yessad (Aug 2009): use RIPI, RSLD
!     K. Yessad (Jan 2010): revised code (first draft)
!     03-Nov-2009 H.Hersbach : Introduce KFIELDS; number of vertical+surf fields
!     F. Vana  22-Feb-2011: update of arguments for (E)LASCAW
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!     J.Hague      21-Mar-11 : YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NFLEVG   ,NDGSAH   ,NDGENH     
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : LRPLANE
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : NLOENG   ,R4JP
USE YOMLEG   , ONLY : YRCSGLEG ,RIPI
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMOBS   , ONLY : NOBSHOR
USE YOMMP    , ONLY : NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE GOMS_MIX , ONLY : TYPE_GOMALL
USE MODULE_OBB1_MIX,ONLY : YOBB1
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBF(KFIELDS,KPROMB) 
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM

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
INTEGER(KIND=JPIM) :: ITRANS(0:YDSL%NASLB1)
INTEGER(KIND=JPIM) :: IDEP(KPROMB,NFLEVG)
INTEGER(KIND=JPIM) :: ILATGPP(KPROMB),ILONGPP(KPROMB)

INTEGER(KIND=JPIM) :: ISPLTHOI, IDIMK
INTEGER(KIND=JPIM) :: IEND, IFLDN, IFLDX,&
 & IGLGLO, IHOR, IHVI, ILFB, ILSB, IST, IWIS, &
 & J, J1, JGL, JL, JLAT  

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
#include "laiddiobsad.intfb.h"
#include "laidliobsad.intfb.h"
#include "lascaw.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLINTAD',0,ZHOOK_HANDLE)

!    -------------------------------------------------------------------
!*       1. PRESET INTERPOLATION AT OBS. POINTS
!           -----------------------------------

! Check that the first dimension of PBF is <= NFLDOBB1
IF (KFIELDS > NFLDOBB1) THEN
  CALL ABOR1('SLINTAD: KFIELDS must be <= NFLDOBB1')
ENDIF

CALL GSTATS(1869,0)
IWIS = NOBSHOR
IF ( IWIS /= 201.AND. IWIS /= 203 ) THEN
  CALL ABOR1('SLINTAD: UNKNOWN INTERPOL. NO:')
ENDIF
IFLDN=1
IFLDX=NFLDOBB1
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

DO J=0,YDSL%NASLB1
  ITRANS(J)=J
ENDDO

ILSB=MAX(NDGSAG,MYFRSTACTLAT-YDSL%NSLWIDE)-NFRSTLOFF
ILFB=MIN(NDGENG,MYLSTACTLAT +YDSL%NSLWIDE)-NFRSTLOFF
DO JL=ILSB,ILFB
  IF (NLOENG(JL+NFRSTLOFF) == YDSL%NSLONL(JL)) THEN
    IST =YDSL%NSLOFF(JL)-1
    IEND=YDSL%NSLOFF(JL)+NLOENG(JL+NFRSTLOFF)
    ITRANS(IST+1)=IEND
    ITRANS(IEND+1)=IST+2
    ITRANS(IEND+2)=IST+3
  ENDIF
ENDDO

IF( IWIS == 201) THEN
  DO J1 = 1 , KPROMB
    IL0ULI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
    IL0ULI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
    IL0ULI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
    IL0ULI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
  ENDDO
ELSEIF( IWIS == 203) THEN

  DO J1 = 1 , KPROMB
    IL0UDI(J1,0,0) = 0
    IL0UDI(J1,0,1) = ITRANS(IL0S(J1,1,0)+1)
    IL0UDI(J1,0,2) = ITRANS(IL0S(J1,1,0)+2)
    IL0UDI(J1,0,3) = 0
    IL0UDI(J1,1,0) = ITRANS(IL0S(J1,1,1)+0)
    IL0UDI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
    IL0UDI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
    IL0UDI(J1,1,3) = ITRANS(IL0S(J1,1,1)+3)
    IL0UDI(J1,2,0) = ITRANS(IL0S(J1,1,2)+0)
    IL0UDI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
    IL0UDI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
    IL0UDI(J1,2,3) = ITRANS(IL0S(J1,1,2)+3)
    IL0UDI(J1,3,0) = 0
    IL0UDI(J1,3,1) = ITRANS(IL0S(J1,1,3)+1)
    IL0UDI(J1,3,2) = ITRANS(IL0S(J1,1,3)+2)
    IL0UDI(J1,3,3) = 0
  ENDDO

ENDIF
CALL GSTATS(1869,1)

!    -------------------------------------------------------------------
!*       3. INTERPOLATIONS NOT REQUIRING LAND-SEA MASK
!           ------------------------------------------

!*       3.1 to 3.3: GMV + GFL + GMVS

! ky: I decided not to touch this part for the time being,
! where interpolation is done on the whole set of GMV + GFL + GMVS + surface variables
! (contrary to what is done in the direct and TL codes).
! This way of coding can work only in the following cases:
! a/ we interpolate ALL the fields interpolated in the direct code, and the
!    direct code calls the same interpolator for all the fields (LAIDDIOBS or
!    LAIDLIOBS according to the content of variable NOBSHOR).
!    Ordering fields in PBF must be consistent with the order defined in
!    module_obb1_mix.F90.
! b/ we interpolate ALL the GMV + GFL + GMVS fields interpolated in the direct code,
!    but no other field;
!    the direct code calls the same interpolator for all the fields (LAIDDIOBS or
!    LAIDLIOBS according to the content of variable NOBSHOR);
!    in PBF, fields are stored in the same order as in the PB1 of the direct code and
!    this order is U,V,T,GFL,surface pressure.
! c/ we interpolate a subset the fields interpolated in the direct code, with
!    the following constraints:
!    * KFIELDS is below NFLDOBB1.
!    * the fields interpolated there are stored in the same order than in the
!      direct code (order defined in module_obb1_mix.F90),
!      and they should be CONTIGUOUS in PB1 in the direct code (and also the first
!      field, in practical the upper-air U-wind, should be at the first position
!      in PB1 in the direct code).
!    * for surface fields, the interpolator is controlled by YOBB1%CSLINTVF or
!      YOBB1%CSLINTVD, the AD interpolator asked for below must be consistent with
!      the content of YOBB1%CSLINTVF and YOBB1%CSLINTVD.
! This way of coding should be reconsidered in the future to be more flexible 
! (impossible to maintain it as it is if introducing a subset of surface fields).
! For example gather all interpolations in one call to LAIDDIOBSAD/LAIDLIOBSAD
! for GMV + GFL + GMVS, and do one interpolation per variable for the other fields.

! Not comprehensive list of tests attempting to reduce the risk of calling LAIDDIOBSAD
! or LAIDLIOBSAD in cases where it cannot work properly (risk to mis-place some
! variables in buffer PB1 or to interpolate variables which are not interpolated in
! the direct code).
IF (.NOT.(YOBB1%LINTU.AND.YOBB1%LINTV.AND.YOBB1%LINTT.AND.YOBB1%LINTGFL.AND.YOBB1%LINTSP)) THEN
  CALL ABOR1('SLINTAD: Improper value of some YOBB1%LINT.. attributes')
ENDIF
IF ((YOBB1%MPTRU /= 1).OR.(YOBB1%MPTRV /= NFLEVG+1).OR.(YOBB1%MPTRT /= 2*NFLEVG+1) &
 & .OR.(YOBB1%MPTRGFL /= 3*NFLEVG+1).OR.(YOBB1%MPTRSP /= (3+YDGOM%NGOMGFL)*NFLEVG+1)) THEN
  CALL ABOR1('SLINTAD: Improper value of some YOBB1%MPTR.. attributes')
ENDIF
IF( (YOBB1%LINTVD_10NU).AND.(YOBB1%MPTRVD_10NU /= (3+YDGOM%NGOMGFL)*NFLEVG+7) ) THEN
  ! VD_10NU is interpolated but will be mis-placed in PB1.
  ! COBSAD will not get its right content.
  ! CALL ABOR1('SLINTAD: Improper value of YOBB1%MPTRVD_10NU')
ENDIF
IF( (YOBB1%LINTVD_10NV).AND.(YOBB1%MPTRVD_10NV /= (3+YDGOM%NGOMGFL)*NFLEVG+8) ) THEN
  ! VD_10NV is interpolated but will be mis-placed in PB1.
  ! COBSAD will not get its right content.
  ! CALL ABOR1('SLINTAD: Improper value of YOBB1%MPTRVD_10NV')
ENDIF

IF(IWIS == 201)         THEN
  CALL LAIDLIOBSAD(YDSL%NASLB1,KPROMB,1,KPROMB,KFIELDS,&
   & IFLDN,IFLDX,ZDSLAT(:,1),ZDSLON(1,1,1),IL0ULI,&
   & PB1,PBF)  
ELSEIF(IWIS == 203)    THEN
  CALL LAIDDIOBSAD(YDSL%NASLB1,KPROMB,1,KPROMB,KFIELDS,&
   & IFLDN,IFLDX,ZCSLA,ZDSLON,ZCSLO,IL0UDI,&
   & PB1,PBF)  
ELSE
  WRITE(UNIT=NULERR,FMT='('' *** ERROR IN SLINTAD'')')
  WRITE(UNIT=NULERR,FMT='('' UNKNOWN INERPOLATION NO.: '',I10)')IWIS
  CALL ABOR1('SLINTAD:')
ENDIF

!*       3.4  CONSTANTS
! AD not yet coded.

!*       3.5  FIELDS FOR MODEL ERRORS STATISTICS (FRENCH OI)  - PART I
! AD not yet coded.

!    -------------------------------------------------------------------
!*       5. SURFACE FIELDS INTERPOLATION
!           ----------------------------

! For VD_10NU and VD_10NV, this is currently done together with GMV + GFL + GFLS
! (call to LAIDLIOBSAD/LAIDDIOBSAD in part 3.1 to 3.3).

! AD not yet coded for the other surface fields.

!**---------------------------------------------------------------------
999 FORMAT(' *** ERROR IN SLINTAD *** UNKNOWN INTERPOL. NO.: ',I10)
!**---------------------------------------------------------------------

!   ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINTAD',1,ZHOOK_HANDLE)
END SUBROUTINE SLINTAD
