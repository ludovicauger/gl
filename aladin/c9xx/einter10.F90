SUBROUTINE EINTER10(PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT,&
      &PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

#include "tsmbkind.h"

USE YEMCLI   , ONLY : NILCLI1  ,NJLCLI1
USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY
USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : ELON0    ,ELAT0    ,ELAT1    ,ELON1
USE YOMCT0   , ONLY : LRPLANE
USE EGGPACK

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid :
!        fields with sea/land contrast and major/minor averages
!       As EINTER7 but with 4 points interpolation instead of 12

!**   INTERFACE.
!     ----------
!     CALL EINTER10(PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT,
!    &      PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

!        PZ0   = initial field
!        KLAT0 = number of latitudes  of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields                           (output)
!        PZS   = secondary interpolated fields                 (output)
!        KLAT  = number of latitudes  of the final grid
!        KLON  = number of longitudes of the final grid
!        KNPT  = number of points     of the final grid (KLAT*KLON)
!        PDEX,PDELY=size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!        KULOUT= unit of output file
!        PSEA0 = fraction of sea on initial grid
!        PSEA1 = fraction of sea on  final  grid (result of 4 pt. inter.)
!        PSEA2 = fraction of sea on  final  grid (reference value)
!        PSEA3 = set equal to PSEA1                            (output)
!        PSPCM = threshold to define continents from the above reference

!     METHOD.
!     -------

!     The field is first calculated on a subgrid of the final grid.
!     Each value is interpolated from the 4 nearest points of the initial grid.
!     Then the values of the box (subgrid) are averaged (only for the points
!     which belong to the same "sea/land" category as the final point)
!       If there is not enough points in the neighbourhood to calculate
!       the secondary average (area < 10%), an alternate (back and forth)
!       research is done to find out a value in this category among the further
!       neighbours in the target grid.

!     EXTERNALS.
!     ----------

!       EGGPACK

!     AUTHORS.
!     --------

!     A. Dziedzic (27 OCT 95.)
!                 from INTRER10 (M. DEQUE 19 JULY 95.)
!                 and  EINTRER7 (J.F. GELEYN, M. DEQUE 1 FEB 91.)

!     MODIFICATION
!     ------------
!     L. Gerard JUNE 1997: support non global grids.
!     D. Giard   97-11-10: some more tests
!     E. Bazile  98-03-03: Some more tests and corrections in the
!                          alternate research !!!
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     M. Janousek 01-04-16: Replace EGGRVS by EGGPACK functions
!     --------------------------------------------------------------------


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



REAL_B :: PZ0(KLON0,KLAT0,KNCH),PZI(KNPT,KNCH),PZS(KNPT,KNCH),&
     &PSEA0(KLON0,KLAT0),PSEA1(KNPT),PSEA2(KNPT),PSEA3(KNPT)
REAL_B :: ZWGT4(KNCO,4),ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),&
 &ZZQ(KNPT,KNCH)
INTEGER_M :: IXX(KNCO),IYY(KNCO)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICO, IDIF, II1, IJ1, IM, INDICE, IPAUT, ISMAS,&
             &IXM, IYM, IZ, J, JCH, JFL, JI, JJ, JK, JL, &
             &JM, JX, JY

!     LOCAL REAL SCALARS
REAL_B :: ZCONO, ZCONO2, ZCX, ZCY, ZGX, ZGY, ZX, ZXX, ZY, ZYY

!     LOCAL TYPES
TYPE (LOLA)                :: TLKRES, TLREFC
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:)
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: TLGRID_XY(:)


!     1. Setting initial values to zero and extending the initial grid.

DO JCH=1,KNCH
  DO J=1,KNPT
    PZI(J,JCH)=_ZERO_
    PZS(J,JCH)=_ZERO_
    ZZQ(J,JCH)=_ZERO_
  ENDDO
ENDDO

IF (LGLOBE) THEN
  II1=1
  IJ1=1
  ZGX=REAL(KLON0-4,JPRB)
  ZGY=REAL(KLAT0-4,JPRB)
ELSE
  II1=NILCLI1
  IJ1=NJLCLI1
  ZGX=REAL(NGLOBX,JPRB)
  ZGY=REAL(NGLOBY,JPRB)
ENDIF

IF ( LGLOBE .AND. ((KLON0-4-NGLOBX)*(KLAT0-4-NGLOBY) /= 0) )&
  &WRITE(KULOUT,'('' EINTER10 : CAUTION !'',/,&
  &'' EITHER YOU ARE USING OLD E923, OR'',&
  &'' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

IF (LGLOBE) THEN
! global dataset : set extra latitudes and longitudes
  IPAUT=(KLON0-4)/2
  DO JFL=1,KNCH
    DO JI=3,IPAUT+2
      PZ0(JI      ,1      ,JFL)=PZ0(JI+IPAUT,4      ,JFL)
      PZ0(JI+IPAUT,1      ,JFL)=PZ0(JI      ,4      ,JFL)
      PZ0(JI      ,2      ,JFL)=PZ0(JI+IPAUT,3      ,JFL)
      PZ0(JI+IPAUT,2      ,JFL)=PZ0(JI      ,3      ,JFL)
      PZ0(JI      ,KLAT0  ,JFL)=PZ0(JI+IPAUT,KLAT0-3,JFL)
      PZ0(JI+IPAUT,KLAT0  ,JFL)=PZ0(JI      ,KLAT0-3,JFL)
      PZ0(JI      ,KLAT0-1,JFL)=PZ0(JI+IPAUT,KLAT0-2,JFL)
      PZ0(JI+IPAUT,KLAT0-1,JFL)=PZ0(JI      ,KLAT0-2,JFL)
    ENDDO
    DO JJ=1,KLAT0
      PZ0(1      ,JJ,JFL)=PZ0(KLON0-3,JJ,JFL)
      PZ0(2      ,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
      PZ0(KLON0-1,JJ,JFL)=PZ0(3      ,JJ,JFL)
      PZ0(KLON0  ,JJ,JFL)=PZ0(4      ,JJ,JFL)
    ENDDO
  ENDDO
ELSE
! non-global input grid: just duplicate border values into margins
  DO JFL=1,KNCH
    DO JI=3,KLON0-3
      PZ0(JI,1      ,JFL)=PZ0(JI,3      ,JFL)
      PZ0(JI,2      ,JFL)=PZ0(JI,3      ,JFL)
      PZ0(JI,KLAT0-1,JFL)=PZ0(JI,KLAT0-2,JFL)
      PZ0(JI,KLAT0  ,JFL)=PZ0(JI,KLAT0-2,JFL)
    ENDDO
    DO JJ=1,KLAT0
      PZ0(1      ,JJ,JFL)=PZ0(3      ,JJ,JFL)
      PZ0(2      ,JJ,JFL)=PZ0(3      ,JJ,JFL)
      PZ0(KLON0-1,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
      PZ0(KLON0  ,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
    ENDDO
  ENDDO
ENDIF

!     2. Bulk summation.

!  Calculation of the coordinates of the points in the box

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

!  Coordinate transform.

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

!  Loop in the box
    DO JM=1,KNCO
! the interpolation values are localised.
      IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
      ZX=MOD( ZGX/RPI/_TWO_*ZXCO(IM) , ZGX )
      ZX=ZX - II1 + 3.5_JPRB
      IXX(JM)=INT(ZX)
      ZXX=ZX-IXX(JM)
      ZCX=_ONE_-ZXX
      ZY=ZGY/RPI*(RPI/_TWO_+ZYCO(IM))
      ZY=ZY - IJ1 + 3.5_JPRB
      IYY(JM)=INT(ZY)
      ZYY=ZY-IYY(JM)
      ZCY=_ONE_-ZYY

! the linear interpolation weights are set
      ZWGT4(JM,1)=ZXX*ZYY
      ZWGT4(JM,2)=ZCX*ZYY
      ZWGT4(JM,3)=ZXX*ZCY
      ZWGT4(JM,4)=ZCX*ZCY
    ENDDO

    INDICE=INDICE+1
    DO JM=1,KNCO
      IXM=IXX(JM)
      IYM=IYY(JM)
      DO JFL=1,KNCH
        PZI(INDICE,JFL)=PZI(INDICE,JFL)+&
         &(ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)&
         &+ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)&
         &+ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)&
         &+ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL))

        ZZQ(INDICE,JFL)=ZZQ(INDICE,JFL)+&
         &(ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)*PSEA0(IXM+1,IYM+1)&
         &+ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)*PSEA0(IXM  ,IYM+1)&
         &+ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)*PSEA0(IXM+1,IYM  )&
         &+ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL)*PSEA0(IXM  ,IYM  ))
      ENDDO
    ENDDO

  ENDDO
ENDDO

!     3. Normalisation.

ZCONO2=_ONE_/REAL(KNCO,JPRB)

!  Securities
ISMAS=0
IDIF=0
DO J=1,KNPT
  IF ( (PSEA2(J) <= PSPCM.AND.PSEA1(J) > 0.9_JPRB) .OR.&
   &(PSEA2(J) > PSPCM.AND.PSEA1(J) < 0.1_JPRB) ) THEN
    IDIF=IDIF+1
  ENDIF
  IF (PSEA2(J) <= PSPCM) ISMAS=ISMAS+1
ENDDO
WRITE(6,'('' NUMBER OF CONFLICT POINT BETWEEN '',&
      &''PSEA1 (Int. Mask) AND PSEA2 (Final Mask): I=''&
        &,I7)')IDIF
WRITE(6,'('' ISMAS='',I6,'' KNPT='',I6,'' PSPCM='',F5.2)')ISMAS,KNPT,PSPCM

IF (ISMAS == 0.OR.ISMAS == KNPT) THEN
  WRITE(6,'('' SORRY : NEVER SECONDARY TYPE'')')
  DO J=1,KNPT
    WRITE(6,'('' PSEA2('',I6,'')='',F9.4)') J,PSEA2(J)
  ENDDO
  CALL ABOR1
ENDIF

DO JFL=1,KNCH

  DO J=1,KNPT
    PZS(J,JFL)=-9999._JPRB
    IF (PSEA2(J) <= PSPCM) THEN
!           Land on the final grid
      IF (PSEA1(J) <= 0.9_JPRB) THEN
        PZI(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(_ONE_-PSEA1(J))
      ELSE
        PZI(J,JFL)=-9999._JPRB
      ENDIF
      IF (PSEA1(J) >= 0.1_JPRB) THEN
        PZS(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
      ELSE
        PZS(J,JFL)=-9999._JPRB
      ENDIF
    ELSE
!           Sea on the final grid
      IF (PSEA1(J) <= 0.9_JPRB) THEN
        PZS(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(_ONE_-PSEA1(J))
      ELSE
        PZS(J,JFL)=-9999._JPRB
      ENDIF
      IF (PSEA1(J) >= 0.1_JPRB) THEN
        PZI(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
      ELSE
        PZI(J,JFL)=-9999._JPRB
      ENDIF
    ENDIF
  ENDDO

  DO J=1,KNPT
    IF ((PZI(J,JFL) <= -9998).AND.(PSEA2(J) <= PSPCM)) THEN
!            Land on the final grid
      JY=J+1
      JY=MAX(1,MIN(KNPT,JY))
      IF (PSEA2(JY) <= PSPCM) THEN
        PZI(J,JFL)=PZI(JY,JFL)
      ELSE
        JY=J-1
        JY=MAX(1,MIN(KNPT,JY))
        IF (PSEA2(JY) <= PSPCM) THEN
          PZI(J,JFL)=PZI(JY,JFL)
        ENDIF
      ENDIF
    ENDIF
  ENDDO
  DO J=KNPT,1,-1
    IF ((PZI(J,JFL) <= -9998).AND.(PSEA2(J) <= PSPCM)) THEN
!            Land on the final grid
      JY=J-1
      JY=MAX(1,MIN(KNPT,JY))
      IF ((PSEA2(JY) <= PSPCM).AND.(PZI(JY,JFL) > -9998)) THEN
        PZI(J,JFL)=PZI(JY,JFL)
      ELSE
        JY=J+1
        JY=MAX(1,MIN(KNPT,JY))
        IF ((PSEA2(JY) <= PSPCM).AND.(PZI(JY,JFL) > -9998)) THEN
          PZI(J,JFL)=PZI(JY,JFL)
        ENDIF
      ENDIF
    ENDIF
  ENDDO

  DO J=1,KNPT
    IF (PZS(J,JFL) <= -9998) THEN
!             Alternate research of a neighbour for the secondary average
      JX=1
      JY=J+1
      JK=MAX(1,MIN(KNPT,JY))
!               beginning of the test
      135 IF(((PSEA2(J) <= PSPCM.AND.PSEA2(JK) > PSPCM).OR.&
       &(PSEA2(J) > PSPCM.AND.PSEA2(JK) <= PSPCM)).AND.&
       &(PZI(JK,JFL) >= -9998._JPRB)) GO TO 137

      IF (PZS(JK,JFL) >= -9998) GO TO 136
!               next point to test
      JX=SIGN(IABS(JX)+1,-JX)
      JY=JY+JX
      JK=MAX(1,MIN(KNPT,JY))
      GOTO 135
!                The point is of the same category and PZS <> -9999
      136 IF (PZS(J,JFL) <= -9998.) PZS(J,JFL)=PZS(JK,JFL)
      IF (PZI(J,JFL) <= -9998._JPRB) PZI(J,JFL)=PZI(JK,JFL)
      GO TO 138
!                The point is of the opposite category
      137 PZS(J,JFL)=PZI(JK,JFL)
      138 CONTINUE
    ENDIF
  ENDDO

ENDDO

DO J=1,KNPT
  PSEA3(J)=PSEA1(J)
ENDDO

WRITE(6,'(''----- fin de EINTER10 - OK!'')')

RETURN
END SUBROUTINE EINTER10
