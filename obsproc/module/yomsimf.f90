MODULE YOMSIMF


#include "tsmbkind.h"

IMPLICIT NONE


!*     YOMSIMF - SIMULATED DATA FORMAT

!        D. VASILJEVIC     ECMWF   15/03/1991


!     SIMULATED OBS. FORMAT

!     DDR
!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NSIDDRL      I     DDR LEN.
!         1     NSIDATE      I     DATE (YYYYMMDD)
!         2     NSITIME      I     TIME (hhmmss)

!     HEADER
!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     SELF-DEF. NSIMHEL      I     HEADER LEN.
!         1     NSIRLN       I     REP. LENGTH
!         2     NSIOTP       I     OBS. TYPE
!         3     NSICTP       I     CODE TYPE
!         4     NSILAT       I     LATITUDE
!         5     NSILON       I     LONGITUDE
!         6     NSIALT       I     ALTITUDE
!         7     NSIDAT       I     DATE (YYYYMMDD)
!         8     NSITIM       I     TIME (hhmmss)
!         9     NSILEV       I     NO. OF LEVELS
!        10     NSITIQ       I     QUALITY INFORMATION

!     BODY (REPETED FOR EACH ENTRY)
!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!     NON-BUFR VERSION
!     SELF-DEF. NSIMBEL      I     BODY LEN.
!         1     NSIPPP       I     PRESSURE
!         2     NSIPRL       I     REF. LEVEL PRESSURE
!         3     NSIUVL       I     U COM.
!         4     NSIUER       I     U COM. ERROR
!         5     NSIVVL       I     V COM.
!         6     NSIVER       I     V COM. ERROR
!         7     NSIHVL       I     HEIGHT
!         8     NSIHER       I     HEIGHT ERROR
!         9     NSITVL       I     TEMPERATURE
!        10     NSITER       I     TEMPERATURE ERROR
!        11     NSITDVL      I     DEW POINT
!        12     NSITDER      I     DEW POINT ERROR
!        13     NSIRHVL      I     REL. HUM.
!        14     NSIRHER      I     REL. HUM. ERROR
!        15     NSIQVL       I     SPEC. HUM.
!        16     NSIQER       I     SPEC. HUM. ERROR
!        17     NSITHVL      I     THICKNESS
!        18     NSITHER      I     THICKNESS ERROR
!        19     NSIPWVL      I     PWC
!        20     NSIPWER      I     PWC ERROR
!        21     NSIDUVL      I     U SHEAR
!        22     NSIDUER      I     U SHEAR ERROR
!        23     NSIDVVL      I     V SHEAR
!        24     NSIDVER      I     V SHEAR ERROR
!        25     NSIRAVL      I     RADIANCE
!        26     NSIRAER      I     RADIANCE ERROR
!        27     NSIRABI      I     RADIANCE BIAS
!     BUFR VERSION
!     SELF-DEF. NSIMBELB     I     BODY LEN.
!         1     NSIPPPB      I     PRESSURE
!         2     NSIPRLB      I     REF. LEVEL PRESSURE
!         3     NSIDDUB      I     DD/U COM.
!         4     NSIFFVB      I     FF/V COM.
!         5     NSIHHB       I     HEIGHT
!         6     NSITTB       I     TEMPERATURE
!         7     NSITDB       I     DEW POINT
!         8     NSIPWCB      I     PWC
!         9     NSIRADB      I     RADIANCE (BRIGHTNESS TEMPERATURE)
!        10     NSIS0B       I     S0

INTEGER_M :: NSIDDRL
INTEGER_M :: NSIDATE
INTEGER_M :: NSITIME
INTEGER_M :: NSIMHEL
INTEGER_M :: NSIRLN
INTEGER_M :: NSIOTP
INTEGER_M :: NSICTP
INTEGER_M :: NSILAT
INTEGER_M :: NSILON
INTEGER_M :: NSIALT
INTEGER_M :: NSIDAT
INTEGER_M :: NSITIM
INTEGER_M :: NSILEV
INTEGER_M :: NSITIQ
INTEGER_M :: NSIMBEL
INTEGER_M :: NSIPPP
INTEGER_M :: NSIPRL
INTEGER_M :: NSIUVL
INTEGER_M :: NSIUER
INTEGER_M :: NSIVVL
INTEGER_M :: NSIVER
INTEGER_M :: NSIHVL
INTEGER_M :: NSIHER
INTEGER_M :: NSITVL
INTEGER_M :: NSITER
INTEGER_M :: NSITDVL
INTEGER_M :: NSITDER
INTEGER_M :: NSIRHVL
INTEGER_M :: NSIRHER
INTEGER_M :: NSIQVL
INTEGER_M :: NSIQER
INTEGER_M :: NSITHVL
INTEGER_M :: NSITHER
INTEGER_M :: NSIPWVL
INTEGER_M :: NSIPWER
INTEGER_M :: NSIDUVL
INTEGER_M :: NSIDUER
INTEGER_M :: NSIDVVL
INTEGER_M :: NSIDVER
INTEGER_M :: NSIRAVL
INTEGER_M :: NSIRAER
INTEGER_M :: NSIRABI
INTEGER_M :: NSIMBELB
INTEGER_M :: NSIPPPB
INTEGER_M :: NSIPRLB
INTEGER_M :: NSIDDUB
INTEGER_M :: NSIFFVB
INTEGER_M :: NSIHHB
INTEGER_M :: NSITTB
INTEGER_M :: NSITDB
INTEGER_M :: NSIPWCB
INTEGER_M :: NSIRADB
INTEGER_M :: NSIS0B




!-----------------------------------------------------------------------

END MODULE YOMSIMF
