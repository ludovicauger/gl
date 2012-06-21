SUBROUTINE CASMSWI

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM    ,NPROC
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NPROMA   ,NDGNH
USE YOMDPHY  , ONLY : NCSS     ,NGP
USE YOMPHY1  , ONLY : GCONV
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,RSTRET   ,NLOENG
USE YOMGPPB  , ONLY : GPPBUF
USE YOMLEG   , ONLY : RMU      ,RSQM2
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC
USE PTRGP0   , ONLY : MFSNNU0  ,MQLINU0  ,MWRENU0
USE PTRGPD   , ONLY : MVFITM   ,MVFVEG   ,MVVARG   ,MVVD2    ,MVVIVEG ,&
 & MVVSAB  
USE QACVEG   , ONLY : NR_SM_WP ,RA_SM_WP
USE YOMGC    , ONLY : GM

#ifdef DOC

!**** **  - Spatial smoothing of SWI (Soil Wetness Index) for changing Wp

!     Purpose.
!     --------
!           Spatial smoothing of SWI (Soil Wetness Index) then changing of Wp 
!           (Total soil water content) in Canari OI and write Wp back to GPPBUF

!**   Interface.
!     ----------
!        *CALL* *CASMSWI

!        Explicit arguments :  
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SC2RDG
!        ACSOLW
!        DIWRGRID
!        LISLAP &(OR) ELISLAP
!        DISGRID_C
!        SC2WRG

!     Reference.
!     ----------
!        HPOS, WRGRIDUA, WRGP2FA & INCLI1 CY24T1

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 27-09-02 S. Ivatek-Sahdan
!        Modified :
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A. Trojakova : 30/05/2006 new argument for ELISLAP
!               due to Bf for map factor addressing on multiproc

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE
REAL(KIND=JPRB) :: ZGPP(NPROMA,NGP)
REAL(KIND=JPRB) :: ZBO(NDGLG)
REAL(KIND=JPRB) :: ZD2(NGPTOT), ZDSW(NGPTOT), ZDSWN(NGPTOT)
REAL(KIND=JPRB) :: ZOCE(NGPTOT), ZSSW(NGPTOT), ZSWI(NGPTOT)
REAL(KIND=JPRB) :: ZVEG(NGPTOT), ZWFC(NGPTOT), ZWPMX(NGPTOT)
REAL(KIND=JPRB) :: ZWSAT(NGPTOT), ZWSMX(NGPTOT), ZWWILT(NGPTOT)
REAL(KIND=JPRB) :: ZEPW, ZFDSW, ZLSM, ZSD

REAL(KIND=JPRB), ALLOCATABLE :: ZGOCE(:), ZGSWI(:), ZGM(:)

INTEGER(KIND=JPIM) :: I, IEND, IIEND, IIST, INDICE, INSIGN, IPCT, IST 
INTEGER(KIND=JPIM) :: JFLD, JJ, JKGLO, JROF

LOGICAL :: LLHMT

CHARACTER (LEN = 7) ::  CLLOCK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "acsolw.intfb.h"
#include "diwrgrid.intfb.h"
#include "disgrid_c.intfb.h"
#include "elislap.intfb.h"
#include "lislap.intfb.h"

!     ------------------------------------------------------------------
!*       1.    READ BUFFER AND COMPUTATION OF SWI AND MASK FOR SMOOTHING
!              ---------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CASMSWI',0,ZHOOK_HANDLE)
WRITE (NULOUT,*) ' #######  SUBROUTINE CASMSWI  ####### '
ZEPW = 1.E-3_JPRB
ZOCE(:)=1.0_JPRB
LLHMT=.TRUE.
CLLOCK='ACSOLW '
IPCT=1
IST=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JROF=IST,IEND
!   Land/sea mask
    ZLSM=ZGPP(JROF,MVFITM)
!   Snow water content
    ZSD=ZGPP(JROF,MFSNNU0)
!   Total soil frozen water content
    ZFDSW=ZGPP(JROF,MQLINU0+NCSS)
!   Fraction of vegetation
    ZVEG(JROF+JKGLO-1)=ZGPP(JROF,MVFVEG)
!   Soil depth
    ZD2(JROF+JKGLO-1)=ZGPP(JROF,MVVD2)
!   Superficial soil liquid water content
    ZSSW(JROF+JKGLO-1)=ZGPP(JROF,MWRENU0)
!   Total soil liquid water content
    ZDSW(JROF+JKGLO-1)=ZGPP(JROF,MQLINU0)
!   New mask, if it is land, without snow and no frozen soil
!   water content, input for (e)lislap is set to _ZERO_
    IF ((ZLSM == 1.0_JPRB) .AND. (ZSD == 0.0_JPRB) .AND. &
     & (ZFDSW == 0.0_JPRB)) ZOCE(JROF+JKGLO-1)=0.0_JPRB  
  ENDDO

! Calculation of soil water contents at wilting point and field capacity
  IIST=IST+JKGLO-1
  IIEND=IEND+JKGLO-1
  CALL ACSOLW(IST,IEND,IEND,ZGPP(IST:IEND,MVVARG),ZGPP(IST:IEND,&
   & MVVD2),ZGPP(IST:IEND,MVFITM),ZGPP(IST:IEND,MVVIVEG),ZGPP(&
   & IST:IEND,MVVSAB),LLHMT,ZWFC(IIST:IIEND),ZWPMX(IIST:IIEND),&
   & ZWSAT(IIST:IIEND),ZWSMX(IIST:IIEND),ZWWILT(IIST:IIEND),CLLOCK)  
  ZWFC(IIST:IIEND)=ZWFC(IIST:IIEND)*GCONV*ZGPP(IST:IEND,MVVD2)
  ZWWILT(IIST:IIEND)=ZWWILT(IIST:IIEND)*GCONV*ZGPP(IST:IEND,MVVD2)
ENDDO

! Calculation of soil wetness index (SWI)
ZSWI(1:NGPTOT)=(ZDSW(1:NGPTOT)-ZWWILT(1:NGPTOT))/(ZWFC(1:NGPTOT) &
 & -ZWWILT(1:NGPTOT))  

!     ------------------------------------------------------------------
!*       2.    DISTRIBUTE AND COLLECT GRID-POINT FIELDS
!              ----------------------------------------

IF (MYPROC /= 1) THEN

!*       2.1.  SEND FIELDS TO PE 1
!              -------------------

  JFLD=1
  CALL DIWRGRID(1,JFLD,0,NGPTOT,ZSWI(1:NGPTOT))
  JFLD=JFLD+1
  CALL DIWRGRID(1,JFLD,0,NGPTOT,ZOCE(1:NGPTOT))
  JFLD=JFLD+1
  CALL DIWRGRID(1,JFLD,0,NGPTOT,GM(1:NGPTOT))

ELSE

!*       2.2.  RECEIVE FIELDS ON PE 1 
!              ----------------------

  ALLOCATE(ZGSWI(NGPTOTG))
  ALLOCATE(ZGOCE(NGPTOTG))
  ALLOCATE(ZGM(NGPTOTG))

  JFLD=1
  ZGSWI(1:NGPTOT)=ZSWI(1:NGPTOT)
  IF (NPROC /= 1) CALL DIWRGRID(1,JFLD,1,NGPTOTG,ZGSWI(1:NGPTOTG))
  JFLD=JFLD+1
  ZGOCE(1:NGPTOT)=ZOCE(1:NGPTOT)
  IF (NPROC /= 1) CALL DIWRGRID(1,JFLD,1,NGPTOTG,ZGOCE(1:NGPTOTG))
  JFLD=JFLD+1
  ZGM(1:NGPTOT)=GM(1:NGPTOT)
  IF (NPROC /= 1) CALL DIWRGRID(1,JFLD,1,NGPTOTG,ZGM(1:NGPTOTG))

ENDIF

!     ------------------------------------------------------------------
!*       3.    SMOOTHING ON PE 1
!              -----------------

IF (MYPROC == 1) THEN
  IF (.NOT.LELAM) THEN
    DO JJ=1,NDGLG
      INDICE=MIN(JJ,NDGLG+1-JJ)
      INSIGN=SIGN(1,NDGNH-JJ)
      ZBO(JJ)=REAL(INSIGN,JPRB)*ASIN(RMU(INDICE))
    ENDDO
    DO I=1,NR_SM_WP
      CALL LISLAP(ZGSWI(1:NGPTOTG),NLOENG(1:NDGLG),NDGLG,NDLON,NGPTOTG,&
       & RSQM2(1:NDGLG),ZBO(1:NDGLG),RSTRET,ZGOCE(1:NGPTOTG),0.5_JPRB,RA_SM_WP)  
    ENDDO
  ELSE
    DO I=1,NR_SM_WP
      CALL ELISLAP(ZGSWI(1:NGPTOTG),NDGLG,NDLON,NGPTOTG,&
       & ZGOCE(1:NGPTOTG),ZGM(1:NGPTOTG),0.5_JPRB,RA_SM_WP)  
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       4.    DISTRIBUTE AND COLLECT GRID-POINT FIELD
!              ---------------------------------------

IF (MYPROC == 1) THEN

!*       4.1.  PE 1 SEND FIELD TO PE /=1 
!              -------------------------

  JFLD=1
  ZSWI(1:NGPTOT)=ZGSWI(1:NGPTOT)
  IF (NPROC /= 1) CALL DISGRID_C(1,JFLD,0,NGPTOTG,ZGSWI(1:NGPTOTG))
  DEALLOCATE(ZGSWI)
  DEALLOCATE(ZGOCE)
  DEALLOCATE(ZGM)

ELSE

!*       4.2.  RECEIVE FIELDS ON PE /= 1 
!              -------------------------

  JFLD=1
  CALL DISGRID_C(1,JFLD,1,NGPTOT,ZSWI(1:NGPTOT))

ENDIF

!     ------------------------------------------------------------------
!*       5.    MODIFICATION OF TOTAL SOIL LIQUID WATER CONTENT
!              -----------------------------------------------

DO I=1,NGPTOT
  IF (ZOCE(I) == 0.0_JPRB) THEN
!   changes for points over the land, no frozen deep soil wetness 
!   and no snow
    ZDSWN(I)=ZSWI(I)*ZWFC(I)+(1.0_JPRB-ZSWI(I))*ZWWILT(I)
!   Test that new field is inside of limits like it is in ISBA
    IF (ZDSWN(I) <= ZVEG(I)*ZWWILT(I)) THEN
      ZDSW(I)=MAX(ZDSW(I),ZDSWN(I))
    ELSEIF (ZDSWN(I) >= ZWFC(I)) THEN
      ZDSW(I)=MIN(ZDSW(I),ZDSWN(I))
    ELSE
      ZDSW(I)=ZDSWN(I)
    ENDIF
    ZDSW(I)=MAX(ZDSW(I),MAX(ZSSW(I),ZEPW*ZD2(I)*GCONV))
  ENDIF
ENDDO

! Put the changed field ZDSW in GPPBUF on each PE
IPCT=1
IST=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JROF=IST,IEND
    ZGPP(JROF,MQLINU0)=ZDSW(JROF+JKGLO-1)
  ENDDO
  CALL SC2WRG(GPPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
ENDDO

IF (LHOOK) CALL DR_HOOK('CASMSWI',1,ZHOOK_HANDLE)
END SUBROUTINE CASMSWI
