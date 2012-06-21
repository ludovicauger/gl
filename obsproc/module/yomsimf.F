      MODULE YOMSIMF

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

      INTEGER NSIDDRL 
      INTEGER NSIDATE 
      INTEGER NSITIME 
      INTEGER NSIMHEL 
      INTEGER NSIRLN 
      INTEGER NSIOTP 
      INTEGER NSICTP 
      INTEGER NSILAT 
      INTEGER NSILON 
      INTEGER NSIALT 
      INTEGER NSIDAT 
      INTEGER NSITIM 
      INTEGER NSILEV 
      INTEGER NSITIQ 
      INTEGER NSIMBEL 
      INTEGER NSIPPP 
      INTEGER NSIPRL 
      INTEGER NSIUVL 
      INTEGER NSIUER 
      INTEGER NSIVVL 
      INTEGER NSIVER 
      INTEGER NSIHVL 
      INTEGER NSIHER 
      INTEGER NSITVL 
      INTEGER NSITER 
      INTEGER NSITDVL 
      INTEGER NSITDER 
      INTEGER NSIRHVL 
      INTEGER NSIRHER 
      INTEGER NSIQVL 
      INTEGER NSIQER 
      INTEGER NSITHVL 
      INTEGER NSITHER 
      INTEGER NSIPWVL 
      INTEGER NSIPWER 
      INTEGER NSIDUVL 
      INTEGER NSIDUER 
      INTEGER NSIDVVL 
      INTEGER NSIDVER 
      INTEGER NSIRAVL 
      INTEGER NSIRAER 
      INTEGER NSIRABI 
      INTEGER NSIMBELB 
      INTEGER NSIPPPB 
      INTEGER NSIPRLB 
      INTEGER NSIDDUB 
      INTEGER NSIFFVB 
      INTEGER NSIHHB 
      INTEGER NSITTB 
      INTEGER NSITDB 
      INTEGER NSIPWCB 
      INTEGER NSIRADB 
      INTEGER NSIS0B 




!-----------------------------------------------------------------------

      END MODULE YOMSIMF
