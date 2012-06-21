SUBROUTINE EINTER9 (PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,&
 & PDELX,PDELY,KPP,KNCO,KULOUT,&
 & PSEA0,PSEA1,PSEA2,PSPCM)  

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid :
!       fields with a mask (using 4 neighbouring points)

!**   INTERFACE.
!     ----------
!     CALL EINTER9 (PZ0,KLAT0,KLON0,,KNCH,PZI,KLAT,KLON,KNPT
!    S ,PDELX,PDELY,KPP,KNCO,KULOUT
!    S ,PSEA0,PSEA1,PSEA2,PSPCM)

!        KLAT  = number of latitudes of the final grid
!        KLON  = number of longitudes of the final grid
!        KLAT0 = number of latitudes of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KPP   = size of the box
!        KNCH  = number of field to interpolate
!        KNPT  = number of points of the final grid (KLAT*KLON)
!        KNCO  = KPP*KPP
!        PZI   = interpolated field (output)
!        PSEA0 = mask (0 or 1) on the initial grid
!        PSEA1 = 4-point interpolated mask (between 0 and 1) on the final grid
!        PSEA2 = reference mask (between 0 and 1) on the final grid
!        PSPCM = threshold to define continents from the above reference
!        PZ0   = initial field
!        PDEX,PDELY=size of final grid (m or rad.)
!        KULOUT=unit of output file
!        IXX,IYY = working arrays

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is interpolated from the 4 nearest points of the initial grid
!       These points are weighted by the percent of area covered by the same
!       category as the final point.
!       In the case of an insufficient number of neighbours of the same
!       category, a 4 point interpolation is carried out to avoid overshoot.
!       If there are no
!       neighbours of the same category, the interpolation is performed with the
!       opposite category values.
!       Then the values of the box (subgrid) are averaged.

!     EXTERNALS.
!     ----------

!       EGGPACK

!     AUTHORS.
!     --------

!     A. Dziedzic (27 OCT 95.)
!                 from INTRE9  (M. DEQUE 18 JULY 95.)
!                 and   EINTRE3 (J.F. GELEYN, M. DEQUE 1 FEB 91.)
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     M. Janousek 01-04-16: Replace EGGRVS by EGGPACK functions
!     JD. Gril 19-Nov-2004 Modifs for Mercator Rotated Tilted
!     --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : ELON0    ,ELAT0    ,ELAT1    ,ELON1   ,&
 & ELONC     ,ELATC   ,&
 & LMRT
USE YOMCT0   , ONLY : LRPLANE
USE EGGANGLES , ONLY : ANGLE_DOMAIN
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,XY_TO_LATLON,REF_DATAS, &
 & XY_NEW_TO_STD_ORIGIN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNPT 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ0(KLON0,KLAT0,KNCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZI(KNPT,KNCH) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCO 
INTEGER(KIND=JPIM)               :: KULOUT
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSEA0(KLON0,KLAT0) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEA1(KNPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEA2(KNPT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPCM 
REAL(KIND=JPRB) ::ZWGT4(KNCO,4)&
 & ,ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON)  
INTEGER(KIND=JPIM) :: IXX(KNCO),IYY(KNCO)

INTEGER(KIND=JPIM) :: ICO, IM, INDICE, IPAUT, IXM, IYM,&
 & IZ, J, JCH, JFL, JI, JJ, JK, JL, JM  

REAL(KIND=JPRB) :: ZCONO, ZCONO2, ZCX, ZCY, ZEPS4,&
 & ZWCO1, ZWCO2, ZWGT, ZX, ZXX, ZY, ZYY, ZEPS 

!     LOCAL TYPES
TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC, YL_NWORIG
TYPE (LOLA) , ALLOCATABLE  :: YL_TLGRID_LOLA(:)
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!*
!     1. PROCESSING.
!        -----------

!     ZEPS4 : CRITICAL PERCENT FOR THE 4 PT INTERPOLATION
IF (LHOOK) CALL DR_HOOK('EINTER9',0,ZHOOK_HANDLE)
ZEPS4=1.E-8_JPRB
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB

!     1.1 Setting initial values to zero and extending the initial grid.

DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=0.0_JPRB
  ENDDO
ENDDO

IPAUT=(KLON0-4)/2
DO JFL=1,KNCH
  DO JI=3,IPAUT+2
    PZ0(JI,1,JFL)=PZ0(JI+IPAUT,4,JFL)
    PZ0(JI+IPAUT,1,JFL)=PZ0(JI,4,JFL)
    PZ0(JI,2,JFL)=PZ0(JI+IPAUT,3,JFL)
    PZ0(JI+IPAUT,2,JFL)=PZ0(JI,3,JFL)
    PZ0(JI,KLAT0,JFL)=PZ0(JI+IPAUT,KLAT0-3,JFL)
    PZ0(JI+IPAUT,KLAT0,JFL)=PZ0(JI,KLAT0-3,JFL)
    PZ0(JI,KLAT0-1,JFL)=PZ0(JI+IPAUT,KLAT0-2,JFL)
    PZ0(JI+IPAUT,KLAT0-1,JFL)=PZ0(JI,KLAT0-2,JFL)
  ENDDO

  DO JJ=1,KLAT0
    PZ0(1,JJ,JFL)=PZ0(KLON0-3,JJ,JFL)
    PZ0(2,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
    PZ0(KLON0-1,JJ,JFL)=PZ0(3,JJ,JFL)
    PZ0(KLON0,JJ,JFL)=PZ0(4,JJ,JFL)
  ENDDO
ENDDO

DO JI=3,IPAUT+2
  PSEA0(JI,1)=PSEA0(JI+IPAUT,4)
  PSEA0(JI+IPAUT,1)=PSEA0(JI,4)
  PSEA0(JI,2)=PSEA0(JI+IPAUT,3)
  PSEA0(JI+IPAUT,2)=PSEA0(JI,3)
  PSEA0(JI,KLAT0)=PSEA0(JI+IPAUT,KLAT0-3)
  PSEA0(JI+IPAUT,KLAT0)=PSEA0(JI,KLAT0-3)
  PSEA0(JI,KLAT0-1)=PSEA0(JI+IPAUT,KLAT0-2)
  PSEA0(JI+IPAUT,KLAT0-1)=PSEA0(JI,KLAT0-2)
ENDDO

DO JJ=1,KLAT0
  PSEA0(1,JJ)=PSEA0(KLON0-3,JJ)
  PSEA0(2,JJ)=PSEA0(KLON0-2,JJ)
  PSEA0(KLON0-1,JJ)=PSEA0(3,JJ)
  PSEA0(KLON0,JJ)=PSEA0(4,JJ)
ENDDO

!     1.2 Bulk summation.

!     Calculation of the coordinates of the points in the box

ICO=KNCO*KLAT*KLON
ALLOCATE(YL_TLGRID_XY(ICO))
ALLOCATE(YL_TLGRID_LOLA(ICO))
INDICE=0
ZCONO=1.0_JPRB/REAL(KPP,JPRB)

DO JJ=1,KLAT
  DO JI=1,KLON

    DO JL=1,KPP
      DO JK=1,KPP
        IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-1)*KLON))*KPP*KPP
        YL_TLGRID_XY(IZ)%X=(REAL(JI,JPRB)-1.5_JPRB)*PDELX &
         & +(REAL(JK,JPRB)-0.5_JPRB)*PDELX*ZCONO  
        YL_TLGRID_XY(IZ)%Y=(REAL(JJ,JPRB)-1.5_JPRB)*PDELY &
         & +(REAL(JL,JPRB)-0.5_JPRB)*PDELY*ZCONO  
      ENDDO
    ENDDO

  ENDDO
ENDDO

!     Coordinate transform.

IF (LRPLANE) THEN
  IF (LMRT .AND. (ABS(ELAT0) >= ZEPS)) THEN
    WRITE(KULOUT,*) 'EINTER9: ELAT0=',ELAT0,&
    & ' MUST BE EQUAL ZERO IF LMRT IS TRUE!'
    CALL ABOR1('EINTER9: LMRT & ELAT0 INCONSISTENT')
  ENDIF 
  YL_TLKRES%LON=ELON0*180._JPRB/RPI
  YL_TLKRES%LAT=ELAT0*180._JPRB/RPI
  YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
  YL_NWORIG%LON=ELON1*180._JPRB/RPI
  YL_NWORIG%LAT=ELAT1*180._JPRB/RPI
  YL_NWORIG=ANGLE_DOMAIN(YL_NWORIG,RPI,'+-','D')
  YL_TLREFC%LON=ELONC*180._JPRB/RPI
  YL_TLREFC%LAT=ELATC*180._JPRB/RPI
  YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'+-','D')
  YL_TLMODDOM=REF_DATAS(YL_TLKRES,RPI,RA,YL_TLREFC,LMRT)
  YL_TLGRID_LOLA=&
   & XY_TO_LATLON(XY_NEW_TO_STD_ORIGIN(YL_NWORIG,YL_TLGRID_XY,YL_TLMODDOM,RPI),&
   & YL_TLMODDOM,RPI)  
ELSE
  YL_TLGRID_LOLA(:)%LON=ELON1+YL_TLGRID_XY(:)%X
  YL_TLGRID_LOLA(:)%LAT=ELAT1+YL_TLGRID_XY(:)%Y
ENDIF
ZXCO(:)=YL_TLGRID_LOLA(:)%LON
ZYCO(:)=YL_TLGRID_LOLA(:)%LAT
DEALLOCATE(YL_TLGRID_XY)
DEALLOCATE(YL_TLGRID_LOLA)

!-------------------------------------------------------

DO JJ=1,KLAT
  DO JI=1,KLON

!     2.2 Calculation of the weigths

    INDICE=INDICE+1

    IF(PSEA2(INDICE) <= PSPCM)THEN
!           take points with mask=0
      ZWCO1=1.0_JPRB
      ZWCO2=-1.0_JPRB
    ELSE
!           take points with mask=1
      ZWCO1=0.0_JPRB
      ZWCO2=1.0_JPRB
    ENDIF
    ZWGT=ZWCO1+ZWCO2*PSEA1(INDICE)
    IF(ZWGT < ZEPS4)THEN

!          When PSEA1 <> PSEA2, you may have a confict between the masks
!          If the conflict occurs, the two categories are inverted

      ZWGT=1.0_JPRB-ZWGT
      ZWCO1=1.0_JPRB-ZWCO1
      ZWCO2=-ZWCO2
    ENDIF

    DO JM=1,KNCO

!     Loop in the box : the interpolation values are localised.
!------------------------------------------------------------

      IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
      ZX=REAL(KLON0-4,JPRB)/RPI/2.0_JPRB*ZXCO(IM)
      ZX=MOD(ZX,REAL(KLON0-4,JPRB))
      IXX(JM)=INT(2.5_JPRB+ZX)
      ZXX=2.5_JPRB+ZX-IXX(JM)
      ZCX=1.0_JPRB-ZXX
      ZY=REAL(KLAT0-4,JPRB)/RPI*(RPI/2.0_JPRB+ZYCO(IM))
      IYY(JM)=INT(2.5_JPRB+ZY)
      ZYY=2.5_JPRB+ZY-IYY(JM)
      ZCY=1.0_JPRB-ZYY

!-------------------------------------------------------------
!     Loop in the box : the linear interpolation weights are set

      IXM=IXX(JM)
      IYM=IYY(JM)
      ZCX=1.0_JPRB-ZXX
      ZCY=1.0_JPRB-ZYY
      ZWGT4(JM,1)=ZXX*ZYY*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM+1))
      ZWGT4(JM,2)=ZCX*ZYY*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM+1))
      ZWGT4(JM,3)=ZXX*ZCY*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM  ))
      ZWGT4(JM,4)=ZCX*ZCY*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM  ))
    ENDDO

!     2.3 Interpolation

    DO JM=1,KNCO
      DO JFL=1,KNCH
        IXM=IXX(JM)
        IYM=IYY(JM)
        PZI(INDICE,JFL)=PZI(INDICE,JFL)&
         & +ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)&
         & +ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)&
         & +ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)&
         & +ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL)  
      ENDDO
    ENDDO

    ZCONO2=1.0_JPRB/REAL(KNCO,JPRB)/ZWGT
    DO JFL=1,KNCH
      PZI(INDICE,JFL)=PZI(INDICE,JFL)*ZCONO2
    ENDDO

  ENDDO
ENDDO

WRITE(6,'(''----- fin de EINTER9  - OK!'')')
IF (LHOOK) CALL DR_HOOK('EINTER9',1,ZHOOK_HANDLE)
END SUBROUTINE EINTER9
! --------------------------------------------------------------------

