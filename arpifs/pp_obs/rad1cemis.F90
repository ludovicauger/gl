SUBROUTINE RAD1CEMIS(KOBPNT,ISSIOB,PANGL,ZANGL,&
            &ZUF5,ZVF5,ZLS5,ZTS5,ZSN5,ZWS5,LDRADPP)


! ROUTINE.
! --------
!    RAD1CEMIS

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE SURFACE EMISSIVITY FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO ODB FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!     KOBPNT 
!     ISENSOR - input satellite sensor indicator
!     PANGL - input satellite nadir angle (deg)
!     ZANGL - input satellite zenith angle (deg)
!     PU10- input model 10m wind U component
!     PV10- input model 10m wind V component
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture

! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    EMIS_IR,EMIS_MW

! AUTHOR.
! -------
! Tony McNally (aug 98) 

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPSMETSND
USE YOMDIMO  , ONLY : NMXTCH
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDB    , ONLY : MLNKH2B  ,ROBODY   ,MDBPPP   ,MDBPER

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: ISSIOB
INTEGER_M :: KOBPNT

!     DUMMY REAL SCALARS
REAL_B :: PANGL
REAL_B :: ZANGL
REAL_B :: ZLS5
REAL_B :: ZSN5
REAL_B :: ZTS5
REAL_B :: ZUF5
REAL_B :: ZVF5
REAL_B :: ZWS5

!     DUMMY LOGICAL SCALARS
LOGICAL LDRADPP

REAL_B :: ZEMIS(NMXTCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IND, INN, IOFF, IIND, JBODY

#include "fcobs.h"

IF (ISSIOB == 1.OR.ISSIOB == 3.OR.ISSIOB == 4) THEN

  CALL EMIS_MW(ISSIOB,&
   &PANGL,&
   &ZANGL,&
   &ZUF5,&
   &ZVF5,&
   &ZLS5,&
   &ZTS5,&
   &ZSN5,&
   &ZWS5,&
   &ZEMIS    )

ELSEIF (ISSIOB == 0 .OR. ISSIOB == JPSMETSND) THEN

  CALL EMIS_IR(ISSIOB,&
   &PANGL,&
   &ZANGL,&
   &ZUF5,&
   &ZVF5,&
   &ZLS5,&
   &ZTS5,&
   &ZSN5,&
   &ZWS5,&
   &ZEMIS    )
 
ELSEIF (ISSIOB == 2) THEN

! no need for an SSU emissivity calculation

ELSE
  CALL ABOR1('UNRECOGNIZED SENSOR INDICATOR')
ENDIF

DO JBODY = MLNKH2B(KOBPNT),MLNKH2B(KOBPNT+1)-1   !loop body entries (20ir/4mw)
  IND = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
  IOFF = 0

  IF(ISSIOB == 0)THEN !HIRS

    DO INN = 1,20
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 1)THEN !MSU

    IF (LDRADPP) IOFF=20
    IIND = IND - IOFF
    DO INN = 1,4
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+20)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 2)THEN !SSU

    IF (LDRADPP) IOFF=24
    IIND = IND - IOFF
    DO INN = 1,3
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = _ONE_        
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 3)THEN !AMSU-A

    IF (LDRADPP) IOFF=27
    IIND = IND - IOFF
    DO INN = 1,15
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+27)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 4)THEN !AMSU-B

    IF (LDRADPP) IOFF=42
    IIND = IND - IOFF
    DO INN = 1,5
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+42)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == JPSMETSND)THEN !Meteosat Sounder

    DO INN = 1,2
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN)
      ENDIF
    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE RAD1CEMIS
