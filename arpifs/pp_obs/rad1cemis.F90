SUBROUTINE RAD1CEMIS(KOBS,ISATID,ISENSOR,PANGL,ZANGL,&
            &ZUF5,ZVF5,ZLS5,ZTS5,ZCI5,ZSN5,ZWS5,LDRADPP,ISUR_M)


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
!     KOBS 
!     ISATID  - input satellite ID
!     ISENSOR - input satellite sensor indicator
!     PANGL - input satellite nadir angle (deg)
!     ZANGL - input satellite zenith angle (deg)
!     PU10- input model 10m wind U component
!     PV10- input model 10m wind V component
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture
!     CI5 - input model ice fraction

! OUTPUT.
! -------
!     ISUR_M- surface type     

! EXTERNALS.
! ----------
!    EMIS_IR,EMIS_MW

! AUTHOR.
! -------
! Tony McNally (aug 98)
! MODIFICATIONS
! Xu Li          00/05/23 : Add the handle of emissivity for VTPR 
! g kelly        00/08/23 : Add window chans for microwave emissivity   
! c koepken      00/10/17 : add ISATID as input arg. for EMIS_IR
!                00/11/06 : add IR emiss calculation (SSIREM) for VTPR

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXTCH
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDB   
USE YOMVNMB  , ONLY : NVNUMB
USE YOMTVRAD , ONLY : MSENSOR_HIRS, MSENSOR_MSU, MSENSOR_SSU, &
             & MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_CHANOFFL, &
             & MSENSOR_VTPR1, MSENSOR_VTPR2, MSENSOR_METEOSAT,MEMIS_SW, &
	     & MSENSOR_AIRS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: ISENSOR,ISUR_M
INTEGER_M :: ISATID
INTEGER_M :: KOBS

!     DUMMY REAL SCALARS
REAL_B :: PANGL,ZANGL
REAL_B :: ZLS5 , ZSN5 , ZTS5 , ZUF5 , ZVF5 , ZWS5 , ZCI5
REAL_B :: Z23R,Z31R,Z50R,Z89R

!     DUMMY LOGICAL SCALARS
LOGICAL LDRADPP

REAL_B :: ZEMIS(NMXTCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICHAN, INN, JBODY

#include "fcobs.h"
#include "openmp_obs.h"

ISUR_M=0

IF(ISENSOR == MSENSOR_MSU .OR. ISENSOR == MSENSOR_AMSUA &
   &                     .OR. ISENSOR == MSENSOR_AMSUB) THEN

  IF( MEMIS_SW == 1 ) THEN
    Z23R = 270._JPRB
    Z31R = 270._JPRB
    Z50R = 270._JPRB
    Z89R = 270._JPRB 

    IF(ISENSOR == MSENSOR_MSU .OR. ISENSOR == MSENSOR_AMSUA ) THEN
      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
        IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN
          ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
          IF(ICHAN == 1  ) Z23R = ROBODY(JBODY,MDBVAR)
          IF(ICHAN == 2  ) Z31R = ROBODY(JBODY,MDBVAR)
          IF(ICHAN == 3  ) Z50R = ROBODY(JBODY,MDBVAR)
          IF(ISENSOR == MSENSOR_MSU   .AND. ICHAN ==  4 ) Z89R = ROBODY(JBODY,MDBVAR)
          IF(ISENSOR == MSENSOR_AMSUA .AND. ICHAN == 15 ) Z89R = ROBODY(JBODY,MDBVAR)
        ENDIF
      ENDDO
    ENDIF

    CALL EMIS_MW_N(ISENSOR,&
     &PANGL,ZANGL,&
     &ZUF5,ZVF5,ZLS5,ZTS5,ZSN5,ZWS5,ZCI5,&
     &Z23R,Z31R,Z50R,Z89R,&
     &ISUR_M,&
     &ZEMIS    )
  ELSE
    CALL EMIS_MW(ISENSOR,&
     &PANGL,&
     &ZANGL,&
     &ZUF5,&
     &ZVF5,&
     &ZLS5,&
     &ZTS5,&
     &ZSN5,&
     &ZWS5,&
     &ZEMIS    )

  ENDIF

ELSEIF (ISENSOR == MSENSOR_HIRS .OR. ISENSOR == MSENSOR_METEOSAT .OR. &
        ISENSOR == MSENSOR_VTPR1 .OR. ISENSOR == MSENSOR_VTPR2 ) THEN

  CALL EMIS_IR(ISATID,ISENSOR,&
   &PANGL,&
   &ZANGL,&
   &ZUF5,&
   &ZVF5,&
   &ZLS5,&
   &ZTS5,&
   &ZSN5,&
   &ZWS5,&
   &ZEMIS    )
 
ELSEIF (ISENSOR == MSENSOR_SSU) THEN

! no need for an SSU emissivity calculation

ELSEIF (ISENSOR == MSENSOR_AIRS) THEN
 
! AIRS emissivity calculation dummied for now

ELSE
  CALL ABOR1('UNRECOGNIZED SENSOR INDICATOR')
ENDIF

DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1   !loop body entries (20ir/4mw)
  ICHAN = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body
  IF(LDRADPP) ICHAN=ICHAN-MSENSOR_CHANOFFL(ISENSOR)

  IF(ISENSOR == MSENSOR_HIRS) THEN

    DO INN = 1,20
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_MSU) THEN

    DO INN = 1,4
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_SSU) THEN

    DO INN = 1,3
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = _ONE_        
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_AMSUA) THEN

    DO INN = 1,15
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_AMSUB) THEN

    DO INN = 1,5
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO
    
  ELSEIF(ISENSOR == MSENSOR_VTPR1 .OR. ISENSOR == MSENSOR_VTPR2) THEN

    DO INN = 1,8
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_METEOSAT) THEN

    DO INN = 1,2
      IF(INN == ICHAN) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBPER) = ZEMIS(INN+MSENSOR_CHANOFFL(ISENSOR))
      ENDIF
    ENDDO

  ELSEIF(ISENSOR == MSENSOR_AIRS) THEN
 
         ROBODY(JBODY,MDBPER) = _ONE_

  ENDIF

ENDDO

RETURN
END SUBROUTINE RAD1CEMIS
