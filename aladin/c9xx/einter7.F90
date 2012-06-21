SUBROUTINE EINTER7 (PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT &
&,PDELX,PDELY,KPP,KNCO,KULOUT &
&,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid :
!        fields with sea/land contrast

!**   INTERFACE.
!     ----------
!     CALL EINTER7 (PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT
!    $,PDELX,PDELY,KPP,KNCO,KULOUT
!    $,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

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
!        PZS   = secondary interpolated field (output)
!        PSEA0 = fraction of sea on the initial grid
!        PSEA1 = fraction of sea on the final grid (result of the 12 pt. inter.)
!        PSEA2 = fraction of sea on the final grid (reference value)
!        PSEA3 = PSEA1
!        PSPCM = threshold to define continents from the above reference
!        PZ0   = initial field
!        PDEX,PDELY=size of final grid (m or rad.)
!        KULOUT=unit of output file
!        IXX,IYY = working arrays

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is interpolated from the 12 nearest points of the initial grid.
!       Then the values of the box (subgrid) are averaged (only for the points
!       which belong to the same sea/land category as the final point)

!     EXTERNALS.
!     ----------

!       EGGPACK

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATION
!     ------------

!         J.-F. GELEYN 3/95:the final grid and the subgrid are regular grid
!                           (geographical or in plan-progection)
!         P. Le Moigne 11/95: initialization of PZS to -99.
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     M. Janousek 01-04-16: Replace EGGRVS by EGGPACK functions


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
&,ZWGT12(KNCO,12),PZS(KNPT,KNCH),PSEA3(KNPT)&
&,PSEA0(KLON0,KLAT0),PSEA1(KNPT),PSEA2(KNPT)&
&,ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),ZZQ(KNPT,KNCH)
INTEGER_M :: IXX(KNCO),IYY(KNCO)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICO, IM, INDICE, IPAUT, IXM, IYM,&
             &IZ, J, JCH, JFL, JI, JJ, JK, JL, JM

!     LOCAL REAL SCALARS
REAL_B :: ZCONO, ZCONO2, ZCX, ZCY, ZX, ZXX, ZY, ZYY

!     LOCAL TYPES
TYPE (LOLA)                :: TLKRES, TLREFC
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:)
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: TLGRID_XY(:)

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------



!     1.1 Setting initial values to zero and extending the initial grid.


DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=_ZERO_
    PZS(J,JCH)=_ZERO_
    ZZQ(J,JCH)=_ZERO_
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

DO JJ=1,KLAT
  DO JI=1,KLON

    DO JM=1,KNCO

!     Loop in the box : the interpolation values are localised.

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

!     Loop in the box : the linear interpolation weights are set
!     (multiplied by 24 to save time).

      ZWGT12(JM,1)=3._JPRB*(8._JPRB*ZXX*ZYY+ZXX*ZCX*(ZXX-ZCX+_TWO_*ZYY)&
       &+ZYY*ZCY*(ZYY-ZCY+_TWO_*ZXX))
      ZWGT12(JM,2)=3._JPRB*(8._JPRB*ZCX*ZYY+ZCX*ZXX*(ZCX-ZXX+_TWO_*ZYY)&
       &+ZYY*ZCY*(ZYY-ZCY+_TWO_*ZCX))
      ZWGT12(JM,3)=3._JPRB*(8._JPRB*ZCX*ZCY+ZCX*ZXX*(ZCX-ZXX+_TWO_*ZCY)&
       &+ZCY*ZYY*(ZCY-ZYY+_TWO_*ZCX))
      ZWGT12(JM,4)=3._JPRB*(8._JPRB*ZXX*ZCY+ZXX*ZCX*(ZXX-ZCX+_TWO_*ZCY)&
       &+ZCY*ZYY*(ZCY-ZYY+_TWO_*ZXX))
      ZWGT12(JM, 5)=ZXX*ZCX*(ZCX-ZXX-6._JPRB*ZYY)
      ZWGT12(JM, 6)=ZYY*ZCY*(ZCY-ZYY-6._JPRB*ZXX)
      ZWGT12(JM, 7)=ZYY*ZCY*(ZCY-ZYY-6._JPRB*ZCX)
      ZWGT12(JM, 8)=ZCX*ZXX*(ZXX-ZCX-6._JPRB*ZYY)
      ZWGT12(JM, 9)=ZCX*ZXX*(ZXX-ZCX-6._JPRB*ZCY)
      ZWGT12(JM,10)=ZCY*ZYY*(ZYY-ZCY-6._JPRB*ZCX)
      ZWGT12(JM,11)=ZCY*ZYY*(ZYY-ZCY-6._JPRB*ZXX)
      ZWGT12(JM,12)=ZXX*ZCX*(ZCX-ZXX-6._JPRB*ZCY)
    ENDDO

    INDICE=INDICE+1
    DO JM=1,KNCO
      IXM=IXX(JM)
      IYM=IYY(JM)
      DO JFL=1,KNCH
        PZI(INDICE,JFL)=PZI(INDICE,JFL)+&
         &(ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)&
         &+ZWGT12(JM, 2)*PZ0(IXM  ,IYM+1,JFL)&
         &+ZWGT12(JM, 3)*PZ0(IXM  ,IYM  ,JFL)&
         &+ZWGT12(JM, 4)*PZ0(IXM+1,IYM  ,JFL)&
         &+ZWGT12(JM, 5)*PZ0(IXM+2,IYM+1,JFL)&
         &+ZWGT12(JM, 6)*PZ0(IXM+1,IYM+2,JFL)&
         &+ZWGT12(JM, 7)*PZ0(IXM  ,IYM+2,JFL)&
         &+ZWGT12(JM, 8)*PZ0(IXM-1,IYM+1,JFL)&
         &+ZWGT12(JM, 9)*PZ0(IXM-1,IYM  ,JFL)&
         &+ZWGT12(JM,10)*PZ0(IXM  ,IYM-1,JFL)&
         &+ZWGT12(JM,11)*PZ0(IXM+1,IYM-1,JFL)&
         &+ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL))
        ZZQ(INDICE,JFL)=ZZQ(INDICE,JFL)+&
         &(ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)*PSEA0(IXM+1,IYM+1)&
         &+ZWGT12(JM, 2)*PZ0(IXM  ,IYM+1,JFL)*PSEA0(IXM  ,IYM+1)&
         &+ZWGT12(JM, 3)*PZ0(IXM  ,IYM  ,JFL)*PSEA0(IXM  ,IYM  )&
         &+ZWGT12(JM, 4)*PZ0(IXM+1,IYM  ,JFL)*PSEA0(IXM+1,IYM  )&
         &+ZWGT12(JM, 5)*PZ0(IXM+2,IYM+1,JFL)*PSEA0(IXM+2,IYM+1)&
         &+ZWGT12(JM, 6)*PZ0(IXM+1,IYM+2,JFL)*PSEA0(IXM+1,IYM+2)&
         &+ZWGT12(JM, 7)*PZ0(IXM  ,IYM+2,JFL)*PSEA0(IXM  ,IYM+2)&
         &+ZWGT12(JM, 8)*PZ0(IXM-1,IYM+1,JFL)*PSEA0(IXM-1,IYM+1)&
         &+ZWGT12(JM, 9)*PZ0(IXM-1,IYM  ,JFL)*PSEA0(IXM-1,IYM  )&
         &+ZWGT12(JM,10)*PZ0(IXM  ,IYM-1,JFL)*PSEA0(IXM  ,IYM-1)&
         &+ZWGT12(JM,11)*PZ0(IXM+1,IYM-1,JFL)*PSEA0(IXM+1,IYM-1)&
         &+ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL)*PSEA0(IXM+2,IYM  ))
      ENDDO
    ENDDO

  ENDDO
ENDDO

!     1.3 Normalisation.


ZCONO2=_ONE_/REAL(24*KNCO,JPRB)

DO JFL=1,KNCH
  DO J=1,KNPT
    PZS(J,JFL)=-99._JPRB
    IF(PSEA2(J) <= PSPCM) THEN
      PZI(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(_ONE_-PSEA1(J))
      IF (PSEA1(J) >= 0.1_JPRB) THEN
        PZS(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
      ENDIF
    ELSE
      IF (PSEA1(J) <= 0.9_JPRB) THEN
        PZS(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(_ONE_-PSEA1(J))
      ENDIF
      PZI(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
    ENDIF
  ENDDO
ENDDO

DO J=1,KNPT
  PSEA3(J)=PSEA1(J)
ENDDO
RETURN
END SUBROUTINE EINTER7
