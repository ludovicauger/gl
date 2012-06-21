SUBROUTINE EINTER1(PZ0,KLAT0,KLON0,KNPT0,KNCH,PZI,KLAT,KLON,KNPT,&
                   &PDELX,PDELY,KPP,KNCO,KULOUT)

#include "tsmbkind.h"

USE YEMCLI   , ONLY : NILCLI1  ,NILCLI2  ,NJLCLI1
USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY   ,NSLICE
USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : ELON0    ,ELAT0    ,ELAT1    ,ELON1
USE YOMCT0   , ONLY : LRPLANE
USE EGGPACK

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid.

!**   INTERFACE.
!     ----------

!     CALL EINTER1 (PZ0,KLAT0,KLON0,KNPT0,KNCH,PZI,KLAT,KLON,KNPT
!    $            ,PDELX,PDELY,KPP,KNCO,KULOUT)

!        PZ0   = initial fields
!        KLAT0 = number of latitudes  of the initial grid
!        KLON0 = number of longitudes of the initial grid
!        KNPT0 = number of points     of the initial grid (KLAT0*KLON0)
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields (output)
!        KLAT  = number of latitudes  of the  final  grid
!        KLON  = number of longitudes of the  final  grid
!        KNPT  = number of points     of the  final  grid (KLAT*KLON)
!        PDELX,PDELY=size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!        KULOUT= unit of output file

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is taken at the nearest point of the initial grid.
!       Then the values of the box (subgrid) are averaged

!     EXTERNAL
!     ---------

!     EGGPACK

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATION
!     ------------

!     E. CORDO 92-04-01:the final grid and also the subgrid are regular
!                       (geographical or in plane-projection)
!     Checked 95-06-04  F90-LD
!     L. GERARD 97-06-09: Support not global grids (from E. Cordoneanu 's
!                         einter1la)
!     D. GIARD  97-11-10: Some more tests
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     N. Pristov & M.EL ABED: not global grids (from E. Cordoneanu 's einter1la)
!     P. Le Moigne 98-11-26: spare dynamical memory in case expensive grids.
!     M. Janousek 01-04-16: Replace EGGRVS by EGGPACK functions
!      --------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT
INTEGER_M :: KLAT0
INTEGER_M :: KLON
INTEGER_M :: KLON0
INTEGER_M :: KNCH
INTEGER_M :: KNCO
INTEGER_M :: KNPT
INTEGER_M :: KNPT0
INTEGER_M :: KPP
INTEGER_M :: KULOUT

!     DUMMY REAL SCALARS
REAL_B :: PDELX
REAL_B :: PDELY



REAL_B :: PZI(KNPT,KNCH),PZ0(KNPT0,KNCH)
REAL_B , ALLOCATABLE :: ZXCO(:), ZYCO(:)
INTEGER_M , ALLOCATABLE ::  INBLAT(:), IICO(:)
INTEGER_M :: IXY(KNCO)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II1, II2, IJ1, ILONG, IM, INDEX, INDICE,&
             &ISUMLAT, IX, IY, IZ, J, JCH, JI, JJ, JK, &
             &JL, JM, JS

!     LOCAL REAL SCALARS
REAL_B :: ZCONO, ZCONO1, ZGX, ZGY, ZX, ZY

!     LOCAL TYPES
TYPE (LOLA)                :: TLKRES, TLREFC
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:)
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: TLGRID_XY(:)

!     ------------------------------------------------------------------

ILONG=INT(KLAT/NSLICE)
ALLOCATE (INBLAT(0:NSLICE))
ALLOCATE (IICO(1:NSLICE))
INBLAT(0)=0

!     1.0 Check kind of grid, set lower left corner global grid coordinate

IF (LGLOBE) THEN
  II1=1
  IJ1=1
  ZGX=REAL(KLON0,JPRB)
  ZGY=REAL(KLAT0,JPRB)
ELSE
  II1=NILCLI1
  II2=NILCLI2
  IJ1=NJLCLI1
  ZGX=REAL(NGLOBX,JPRB)
  ZGY=REAL(NGLOBY,JPRB)
ENDIF

IF ( LGLOBE .AND. ((KLON0-NGLOBX)*(KLAT0-NGLOBY) /= 0) )&
  &WRITE(KULOUT,'('' EINTER1 : CAUTION !'',/,&
  &'' EITHER YOU ARE USING OLD E923, OR'',&
  &'' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

!     1.1 Set initial values to zero

DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=_ZERO_
  ENDDO
ENDDO

!     1.2 Bulk summation.

!     Initialize the number of latitudes and the number of
!     points for each packet.

ISUMLAT=0
DO JS=1,NSLICE-1
  INBLAT(JS)=ILONG
  ISUMLAT=ISUMLAT+INBLAT(JS)
  IICO(JS)=KNCO*KLON*INBLAT(JS)
ENDDO
INBLAT(NSLICE)=KLAT-ISUMLAT
IICO(NSLICE)=KNCO*KLON*INBLAT(NSLICE)

!     Calculation of the coordinates of the points in the box

INDICE=0
INDEX=1
ZCONO=_ONE_/REAL(KPP,JPRB)

DO JS=1,NSLICE

  ALLOCATE(ZXCO(IICO(JS)))
  ALLOCATE(ZYCO(IICO(JS)))
  ALLOCATE(TLGRID_XY(IICO(JS)))
  ALLOCATE(TLGRID_LOLA(IICO(JS)))

  INDEX=INDEX+INBLAT(JS-1)

  DO JJ=INDEX,INDEX-1+INBLAT(JS)
    DO JI=1,KLON

!      Calculation of the coordinates of the points in the box.

      DO JL=1,KPP
        DO JK=1,KPP
          IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-INDEX)*KLON))*KPP*KPP
          TLGRID_XY(IZ)%X=(REAL(JI,JPRB)-1.5_JPRB)*PDELX &
           &+(REAL(JK,JPRB)-_HALF_)*PDELX*ZCONO
          TLGRID_XY(IZ)%Y=(REAL(JJ,JPRB)-1.5_JPRB)*PDELY &
           &+(REAL(JL,JPRB)-_HALF_)*PDELY*ZCONO
        ENDDO
      ENDDO

    ENDDO
  ENDDO
!      Coordinate transform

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

!     Loop in the box : the nearest value is taken.
  IF (LGLOBE) THEN
    DO JJ=INDEX,INDEX-1+INBLAT(JS)
      DO JI=1,KLON

        DO JM=1,KNCO
! ZXCO(1:KNCO), ZYCO(1:KNCO)= geog coord (rad) of the pts in the box
! find the nearest pt in initial grid: (IX,IY)
! first compute zx,zy distances from lower left corner of global grid
! the point (1,1) would have coord ZX=ii1-0.5, zy=ij1-0.5
! NGLOBX grid points cover 2*RPI radians longitude
! ZX=II1-0.5 is at grid position ixx=1
! NGLOBY points cover PI radians latitude
! Origin of global grid is at Latitude -PI/2
          IM=JM+(JI-1+(JJ-INDEX)*KLON)*KNCO
          ZXCO(IM)=MOD(ZXCO(IM),_TWO_*RPI)
          ZX=MOD(ZGX/RPI/_TWO_*ZXCO(IM),ZGX)
          IX=NINT(1.5_JPRB + ZX - II1)
          ZY=ZGY/RPI*(RPI/_TWO_+ZYCO(IM))
          IY=NINT(1.5_JPRB + ZY - IJ1)
          IXY(JM)=(IY-1)*KLON0+IX
        ENDDO

        INDICE=INDICE+1
        DO JCH=1,KNCH
          DO JM=1,KNCO
            PZI(INDICE,JCH)=PZI(INDICE,JCH)+PZ0(IXY(JM),JCH)
          ENDDO
        ENDDO

      ENDDO
    ENDDO
  ELSE
    DO JJ=INDEX,INDEX-1+INBLAT(JS)
      DO JI=1,KLON

        DO JM=1,KNCO
          IM=JM+(JI-1+(JJ-INDEX)*KLON)*KNCO
          ZXCO(IM)=MOD(ZXCO(IM),_TWO_*RPI)
          ZX=MOD(ZGX/RPI/_TWO_*ZXCO(IM),ZGX)
          IF(II2 > II1) THEN
            IX=NINT(1.5_JPRB + ZX - II1)
          ELSE
            IX=NINT(1.5_JPRB + ZX - II1)+(1+SIGN(1,II2-NINT(_HALF_ + ZX)))&
             &/2*NGLOBX
          ENDIF
          ZY=ZGY/RPI*(RPI/_TWO_+ZYCO(IM))
          IY=NINT(1.5_JPRB + ZY - IJ1)
          IXY(JM)=(IY-1)*KLON0+IX
        ENDDO

        INDICE=INDICE+1
        DO JCH=1,KNCH
          DO JM=1,KNCO
            PZI(INDICE,JCH)=PZI(INDICE,JCH)+PZ0(IXY(JM),JCH)
          ENDDO
        ENDDO

      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE(ZXCO)
  DEALLOCATE(ZYCO)

ENDDO

!     1.3 Normalisation.

ZCONO1=_ONE_/REAL(KNCO,JPRB)
DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=PZI(J,JCH)*ZCONO1
  ENDDO
ENDDO

DEALLOCATE(IICO)
DEALLOCATE(INBLAT)

RETURN
END SUBROUTINE EINTER1
