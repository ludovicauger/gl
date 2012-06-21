SUBROUTINE EINTER9 (PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT &
 &,PDELX,PDELY,KPP,KNCO,KULOUT &
 &,PSEA0,PSEA1,PSEA2,PSPCM)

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
!     --------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : ELON0    ,ELAT0    ,ELAT1    ,ELON1
USE YOMCT0   , ONLY : LRPLANE
USE EGGPACK


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT
INTEGER_M :: KLAT0
INTEGER_M :: KLON
INTEGER_M :: KLON0
INTEGER_M :: KNCH
INTEGER_M :: KNCO
INTEGER_M :: KNPT
INTEGER_M :: KPP
INTEGER_M :: KULOUT

!     DUMMY REAL SCALARS
REAL_B :: PDELX
REAL_B :: PDELY
REAL_B :: PSPCM

REAL_B :: PZI(KNPT,KNCH),PZ0(KLON0,KLAT0,KNCH)&
&,ZWGT4(KNCO,4)&
&,PSEA0(KLON0,KLAT0),PSEA1(KNPT),PSEA2(KNPT)&
&,ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON)
INTEGER_M :: IXX(KNCO),IYY(KNCO)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICO, IM, INDICE, IPAUT, IXM, IYM,&
             &IZ, J, JCH, JFL, JI, JJ, JK, JL, JM

!     LOCAL REAL SCALARS
REAL_B :: ZCONO, ZCONO2, ZCX, ZCY, ZEPS4,&
          &ZWCO1, ZWCO2, ZWGT, ZX, ZXX, ZY, ZYY, ZELON1

!     LOCAL TYPES
TYPE (LOLA)                :: TLKRES, TLREFC
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:)
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: TLGRID_XY(:)

!*
!     1. PROCESSING.
!        -----------

!     ZEPS4 : CRITICAL PERCENT FOR THE 4 PT INTERPOLATION
ZEPS4=1.E-8_JPRB



!     1.1 Setting initial values to zero and extending the initial grid.


DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=_ZERO_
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
ALLOCATE(TLGRID_XY(ICO))
ALLOCATE(TLGRID_LOLA(ICO))
INDICE=0
ZCONO=_ONE_/REAL(KPP,JPRB)

DO JJ=1,KLAT
  DO JI=1,KLON

    DO JL=1,KPP
      DO JK=1,KPP
        IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-1)*KLON))*KPP*KPP
        TLGRID_XY(IZ)%X=(REAL(JI,JPRB)-1.5_JPRB)*PDELX &
         &+(REAL(JK,JPRB)-_HALF_)*PDELX*ZCONO
        TLGRID_XY(IZ)%Y=(REAL(JJ,JPRB)-1.5_JPRB)*PDELY &
         &+(REAL(JL,JPRB)-_HALF_)*PDELY*ZCONO
      ENDDO
    ENDDO

  ENDDO
ENDDO

!     Coordinate transform.

IF (LRPLANE) THEN
  TLKRES%LON=ELON0*180._JPRB/RPI
  TLKRES%LAT=ELAT0*180._JPRB/RPI
  TLKRES=ANGLE_DOMAIN(TLKRES,RPI,'+-','D')
  TLREFC%LON=ELON1*180._JPRB/RPI
  TLREFC%LAT=ELAT1*180._JPRB/RPI
  TLREFC=ANGLE_DOMAIN(TLREFC,RPI,'+-','D')
  TLMODDOM=REF_DATAS(TLKRES,RPI,RA)
  TLGRID_LOLA=&
       & XY_TO_LATLON(XY_NEW_TO_STD_ORIGIN(TLREFC,TLGRID_XY,TLMODDOM,RPI),&
                   &TLMODDOM,RPI)
ELSE
  TLGRID_LOLA(:)%LON=ELON1+TLGRID_XY(:)%X
  TLGRID_LOLA(:)%LAT=ELAT1+TLGRID_XY(:)%Y
ENDIF
ZXCO(:)=TLGRID_LOLA(:)%LON
ZYCO(:)=TLGRID_LOLA(:)%LAT
DEALLOCATE(TLGRID_XY)
DEALLOCATE(TLGRID_LOLA)

!-------------------------------------------------------

DO JJ=1,KLAT
  DO JI=1,KLON

!     2.2 Calculation of the weigths

    INDICE=INDICE+1

    IF(PSEA2(INDICE) <= PSPCM)THEN
!           take points with mask=0
      ZWCO1=_ONE_
      ZWCO2=-_ONE_
    ELSE
!           take points with mask=1
      ZWCO1=_ZERO_
      ZWCO2=_ONE_
    ENDIF
    ZWGT=ZWCO1+ZWCO2*PSEA1(INDICE)
    IF(ZWGT < ZEPS4)THEN

!          When PSEA1 <> PSEA2, you may have a confict between the masks
!          If the conflict occurs, the two categories are inverted

      ZWGT=_ONE_-ZWGT
      ZWCO1=_ONE_-ZWCO1
      ZWCO2=-ZWCO2
    ENDIF

    DO JM=1,KNCO

!     Loop in the box : the interpolation values are localised.
!------------------------------------------------------------

      IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
      ZX=REAL(KLON0-4,JPRB)/RPI/_TWO_*ZXCO(IM)
      ZX=MOD(ZX,REAL(KLON0-4,JPRB))
      IXX(JM)=INT(2.5_JPRB+ZX)
      ZXX=2.5_JPRB+ZX-IXX(JM)
      ZCX=_ONE_-ZXX
      ZY=REAL(KLAT0-4,JPRB)/RPI*(RPI/_TWO_+ZYCO(IM))
      IYY(JM)=INT(2.5_JPRB+ZY)
      ZYY=2.5_JPRB+ZY-IYY(JM)
      ZCY=_ONE_-ZYY

!-------------------------------------------------------------
!     Loop in the box : the linear interpolation weights are set

      IXM=IXX(JM)
      IYM=IYY(JM)
      ZCX=_ONE_-ZXX
      ZCY=_ONE_-ZYY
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
         &+ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)&
         &+ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)&
         &+ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)&
         &+ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL)
      ENDDO
    ENDDO

    ZCONO2=_ONE_/REAL(KNCO,JPRB)/ZWGT
    DO JFL=1,KNCH
      PZI(INDICE,JFL)=PZI(INDICE,JFL)*ZCONO2
    ENDDO

  ENDDO
ENDDO

WRITE(6,'(''----- fin de EINTER9  - OK!'')')
RETURN
END SUBROUTINE EINTER9
! --------------------------------------------------------------------

