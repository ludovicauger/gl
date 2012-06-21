SUBROUTINE POLADD(KNCH,KNCHSL,KLAT,KNPT,KLEN,KNIP,KNIPP,PZ,PSPCM)

!**** *POLADD*

!     PURPOSE.
!     --------

!       Add values at the poles of the grid.

!**   INTERFACE.
!     ----------

!     CALL POLADD(KNCH,KNCHSL,KLAT,KNPT,KLEN,KNIP,KNIPP,PZ,PSPCM)

!       *PZ*          - Input/Output field
!       *KNCH*        - Number of fields to modify
!       *KNCHSL*      - Number of fields without land/sea contrast
!       *KLAT*        - Number of latitudes
!       *KNPT*        - Number of grid points (modified by the routine)
!       *KLEN*        - Size of a field
!       *KNIP*        - Number of longitudes on a latitude circle (input)
!       *KNIPP*       - Number of longitudes on a latitude circle (output)
!       *PSPCM*       - Threshold to define the continents

!     METHOD.
!     -------

!       The polar values are calculated by averaging the last latitude circle.
!       For those fields that present a land/sea contrast, the average concerns
!       only the points of the major category.

!     EXTERNALS.
!     ----------

!           NONE

!     AUTHOR.
!     -------

!         J.F. GELEYN M. DEQUE   1 FEB 91.


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT
INTEGER_M :: KLEN
INTEGER_M :: KNCH
INTEGER_M :: KNCHSL
INTEGER_M :: KNPT

!     DUMMY REAL SCALARS
REAL_B :: PSPCM

REAL_B :: PZ(KLEN,KNCH)
INTEGER_M :: KNIP(KLAT),KNIPP(KLAT+2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF, JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZSP1, ZSP1B, ZSP1S, ZSP2, ZSP2B, ZSP2S


!     ------------------------------------------------------------------
!*
!     1.  PROCESSING
!         ----------


ZSP1B=_ZERO_
DO JI=1,KNIP(1)
  ZSP1B=ZSP1B+PZ(JI,1)
ENDDO
ZSP1B=ZSP1B/REAL(KNIP(1),JPRB)
ZSP2B=_ZERO_
DO JI=1,KNIP(KLAT)
  ZSP2B=ZSP2B+PZ(KNPT+1-JI,1)
ENDDO
ZSP2B=ZSP2B/REAL(KNIP(KLAT),JPRB)
!OCL NOPREEX
DO JF=KNCH,1,-1
  ZSP1=_ZERO_
  ZSP1S=_ZERO_
  DO JI=1,KNIP(1)
    ZSP1=ZSP1+PZ(JI,JF)
    ZSP1S=ZSP1S+PZ(JI,JF)*PZ(JI,1)
  ENDDO
  ZSP2=_ZERO_
  ZSP2S=_ZERO_
  DO JI=1,KNIP(KLAT)
    ZSP2=ZSP2+PZ(KNPT+1-JI,JF)
    ZSP2S=ZSP2S+PZ(KNPT+1-JI,JF) *PZ(KNPT+1-JI,1)
  ENDDO
  IF(JF <= KNCHSL)THEN
!       No land/sea contrast
    ZSP1=ZSP1/REAL(KNIP(1),JPRB)
    ZSP2=ZSP2/REAL(KNIP(KLAT),JPRB)
  ELSE
!       Average for land or sea
    IF(ZSP1B <= PSPCM)THEN
      ZSP1=(ZSP1-ZSP1S)/REAL(KNIP(1),JPRB)/(_ONE_-ZSP1B)
    ELSE
      ZSP1=ZSP1S/REAL(KNIP(1),JPRB)/ZSP1B
    ENDIF
    IF(ZSP2B <= PSPCM)THEN
      ZSP2=(ZSP2-ZSP2S)/REAL(KNIP(KLAT),JPRB)/(_ONE_-ZSP2B)
    ELSE
      ZSP2=ZSP2S/REAL(KNIP(KLAT),JPRB)/ZSP2B
    ENDIF
  ENDIF

  DO JI=1,KNIP(KLAT)
    PZ(KNPT+KNIP(1)+JI,JF)=ZSP2
  ENDDO
  DO JI=KNPT,1,-1
    PZ(JI+KNIP(1),JF)=PZ(JI,JF)
  ENDDO
  DO JI=1,KNIP(1)
    PZ(JI,JF)=ZSP1
  ENDDO
ENDDO

KNPT=KNPT+KNIP(1)+KNIP(KLAT)
KNIPP(1)=KNIP(1)
KNIPP(KLAT+2)=KNIP(KLAT)
DO JJ=1,KLAT
  KNIPP(JJ+1)=KNIP(JJ)
ENDDO
RETURN
END SUBROUTINE POLADD



