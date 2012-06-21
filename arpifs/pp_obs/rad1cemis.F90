SUBROUTINE RAD1CEMIS( KCURPO,ISSIOB,PANGL,ZANGL,&
            &ZUF5,ZVF5,ZLS5,ZTS5,ZSN5,ZWS5,LLRADPP)


! ROUTINE.
! --------
!    RAD1CEMIS

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE SURFACE EMISSIVITY FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO "ROBSAR ARRAY" FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!     KCURPO 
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

USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
USE YOMCMBDY , ONLY : NCMFBL   ,NCMPPP   ,NCMTORB ,&
            &NCMFOE   ,NCMPER   ,NCMRBLN  ,NCMTORB
USE YOMDIMO  , ONLY : NMXTCH
USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: ISSIOB
INTEGER_M :: KCURPO

!     DUMMY REAL SCALARS
REAL_B :: PANGL
REAL_B :: ZANGL
REAL_B :: ZLS5
REAL_B :: ZSN5
REAL_B :: ZTS5
REAL_B :: ZUF5
REAL_B :: ZVF5
REAL_B :: ZWS5

REAL_B :: ZEMIS(NMXTCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLN, ILEV, IND, INLV, INN, IPOS, JNLV, IOFF, IIND
LOGICAL LLRADPP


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

INLV = INTREA(ROBSAR(KCURPO+NCMNLV))
IPOS = KCURPO + INTREA(ROBSAR(KCURPO+NCMHLN))
IBLN = INTREA(ROBSAR(KCURPO+NCMBLN))

DO JNLV = 1,INLV                  !loop over all body entries (20ir/4mw)
  ILEV = IPOS+(JNLV-1)*IBLN       !start position for body
  IND = AINT(ROBSAR(ILEV+NCMPPP)) !chan # from body
  IOFF = 0

  IF(ISSIOB == 0)THEN !HIRS

    DO INN = 1,20
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = ZEMIS(INN)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 1)THEN !MSU

    IF (LLRADPP) IOFF=20
    IIND = IND - IOFF
    DO INN = 1,4
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = ZEMIS(INN+20)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 2)THEN !SSU

    IF (LLRADPP) IOFF=24
    IIND = IND - IOFF
    DO INN = 1,3
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = _ONE_        
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 3)THEN !AMSU-A

    IF (LLRADPP) IOFF=27
    IIND = IND - IOFF
    DO INN = 1,15
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = ZEMIS(INN+27)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == 4)THEN !AMSU-B

    IF (LLRADPP) IOFF=42
    IIND = IND - IOFF
    DO INN = 1,5
      IF(INN == IIND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = ZEMIS(INN+42)
      ENDIF
    ENDDO

  ELSEIF(ISSIOB == JPSMETSND)THEN !Meteosat Sounder

    DO INN = 1,2
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMPER) = ZEMIS(INN)
      ENDIF
    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE RAD1CEMIS
