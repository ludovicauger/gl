SUBROUTINE HRADP(KIND,KDLEN,KLEN,KSET,KSSIOB,POROG5,POROGOB,&
     &PNVANG,PZEANG,KCOEF,&
     &PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
     &PLS5,PCI5,PPS5,PTS5,PT2M5,PQ2M5)

!****  HRADP  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADP PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL HRADP(KIND,KDLEN,KLEN,KSET,KSSIOB,POROG5,POROGOB,&
!    &PNVANG,PZEANG,KCOEF,&
!    &PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
!    &PLS5,PPS5,PTS5,PT2M5,PQ2M5)

!        Where KIND    = Mode of call, 1=SCREEN, 2=FWD, 3=TL, 4=AD
!              KDLEN   = First dimension (Number of observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              KSSIOB  = Instrument (rad-1C)
!              POROG5  = Model's orography
!              POROGOB = Observation's orography
!              PNVANG  = Nadir viewing angle
!              PZEANG  = Zenith angle
!              KCOEF   = Location of rttov transmittance coeffs, for this sat
!              PPRESH5 = Half-level pressures
!              PPRESF5 = Full-level pressures
!              PTF5    = Model level temperature
!              PTSTAR5 = Surface temperature (see CTSTAR)
!              PT05    = Surface temperature (see CTSTAR)
!              PTQOPP5 =Model T,Q and O3 on NLSAT pressure levels
!              PLS5    = Land/Sea Mask
!              PCI5    = Sea-ice fraction
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov

!        HRADP IS CALLED FROM HOP

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     P.Viterbo   990901 : Sea-ice fraction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LOBSREF  ,LOBSC1
USE YOMCMA   , ONLY : NO1DVVA  ,NRESUPD
USE YOMMVO   , ONLY : LGSMO3
USE YOMDIMO  , ONLY : NLSAT
USE YOMDIM   , ONLY : NFLEVG
USE YOMTVRAD , ONLY : O3CLRT   ,RADPRE   ,MID_LIST ,TOVSCVX  ,&
            &         TOVSCVX5 ,TVTSBGE_LAND,TVTSBGE_SEA,TVTSBGE_ICE
USE YOMCST   , ONLY : RG       ,RPI
USE YOMANCS  , ONLY : RMDI
USE YOMCMHDR , ONLY : NARETBP  ,NARETOC  ,NCDTBP   ,NCDTOC
USE YOMOBA   , ONLY : MAPOMM
USE YOMVAR   , ONLY : LTOVSCV  ,NUPTRA
USE YOMCOCTP , ONLY : NGTHRB   ,NGTHR1   ,NGTHR2
USE YOMOBSET , ONLY : MTYPOB
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOMDB    , ONLY : SATSLEV  ,SATPRED  ,SATHDR   ,SATMLEV  ,&
            &         MLNKH2SAT,MDBOCH   ,MDBFOVA  ,MDBSAZA  ,&
            &         MDBSLC   ,MDB1BCP13A,MDB1BCP14A,MDB1DVT2 ,&
            &         MDB1DAST ,MDB1BCPTS1,MDBVS4,&
            &         MOBHDR, MDB_abnob_AT_index
USE YOESOIL  , ONLY : RCIMIN

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KIND,KDLEN,KLEN,KSET
INTEGER_M, INTENT(OUT) :: KCOEF
INTEGER_M, INTENT(IN), DIMENSION(KDLEN) :: KSSIOB
REAL_B, INTENT(IN), DIMENSION(KDLEN) :: POROGOB,POROG5,PLS5,PCI5,&
                                     &PTSTAR5,PT05
REAL_B, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG) :: PPRESH5,PTF5
REAL_B, INTENT(IN), DIMENSION(KDLEN,NFLEVG) :: PPRESF5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PTS5
REAL_B, INTENT(OUT), DIMENSION(KDLEN) :: PNVANG,PZEANG,PT2M5,PQ2M5,PPS5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,NLSAT,3) :: PTQOPP5
INTEGER_M, PARAMETER :: IT=1, IQ=2, IO3=3

INTEGER_M :: ICDTYP_TOVS,IAREA_TOVS,ISERIES,ISUBTYPE
INTEGER_M :: IFOVOB,IABNOB,IPOSM,INLAMTOP,IOBS
INTEGER_M :: JOBS,JLEV,IJLEV
REAL_B, DIMENSION(KDLEN) :: ZORDIF
REAL_B :: ZPSINFL,ZDP5,ZA5,ZRATOE,ZTSER
REAL_B, PARAMETER :: ZPREARTH=6371.03_JPRB  ! Radius of earth
REAL_B, PARAMETER :: ZPSATALT=825.00_JPRB   ! Nominal satellite altitude N15
REAL_B, PARAMETER :: ZPDTR=0.0175_JPRB  ! Degrees to radians
REAL_B, PARAMETER :: ZPRTD=57.2958_JPRB ! Radians to degrees
LOGICAL LLFAIL,LLRAD1C,LLTOVCC,LLRMDI

#include "fcobs.h"
!  
! ---------------------------------------------------------------------
!*          1.1   Initiate, set switches
!
ICDTYP_TOVS=MOD(MTYPOB(KSET)/100,1000)
IAREA_TOVS =MOD(MTYPOB(KSET)/100000,100)

LLRAD1C= ICDTYP_TOVS == NGTHRB
LLTOVCC= ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2
LLFAIL=.FALSE.

ISERIES  = MID_LIST(IAREA_TOVS,1)
ISUBTYPE = MID_LIST(IAREA_TOVS,3)
KCOEF    = MID_LIST(IAREA_TOVS,4)

!*          1.2   Loop observation array.
!
!
!OCL NOVREC,nopreex,noeval
DO JOBS = 1,KLEN

!*          1.2.1 Extract zenith angle and nadir viewing angle.
  SELECT CASE(ISERIES)
  CASE(1)

    SELECT CASE(ISUBTYPE)
    CASE(1)
      PNVANG(JOBS)= _ZERO_
      PZEANG(JOBS)= _ZERO_
    CASE(2)
      PNVANG(JOBS)= _ZERO_
      PZEANG(JOBS)= _ZERO_
      ZRATOE=(ZPSATALT+ZPREARTH)/ZPREARTH
      IF (MID_LIST(IAREA_TOVS,2) == 15) THEN
        IFOVOB = INTREA(SATHDR(JOBS,MDBSLC))
        PZEANG(JOBS) =  SATHDR(JOBS,MDBVS4)/100._JPRB
        PNVANG(JOBS) = ABS(ASIN( SIN(PZEANG(JOBS)/ZPRTD)/ZRATOE)/ZPDTR)
        IF(IFOVOB <= 28) PNVANG(JOBS)=-PNVANG(JOBS)
      ENDIF
    CASE(3) !generic level-1c radiance data

      IFOVOB = NINT(SATHDR(JOBS,MDBFOVA))
      PZEANG(JOBS) =  SATHDR(JOBS,MDBSAZA) !with new data

      ZRATOE=(ZPSATALT+ZPREARTH)/ZPREARTH
      IF(KSSIOB(JOBS) == 0) THEN ! hirs
        PNVANG(JOBS) = -49.50_JPRB + (IFOVOB-1)*1.800_JPRB
        PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)*ZPDTR)*ZRATOE)*ZPRTD)
      ELSEIF(KSSIOB(JOBS) == 1) THEN !msu
        PNVANG(JOBS) = -47.37_JPRB + (IFOVOB-1)*9.474_JPRB
        PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)*ZPDTR)*ZRATOE)*ZPRTD)
      ELSEIF(KSSIOB(JOBS) == 2) THEN !ssu
        PNVANG(JOBS) = -40.00_JPRB + (IFOVOB-1)*11.429_JPRB
        PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)*ZPDTR)*ZRATOE)*ZPRTD)
      ELSEIF(KSSIOB(JOBS) == 3) THEN !amsu-a
        PNVANG(JOBS) = -48.333333_JPRB + (IFOVOB-1)*3.333333_JPRB
!               PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)*ZDTR)*ZRATOE)*ZPRTD)
      ELSEIF(KSSIOB(JOBS) == 4) THEN !amsu-b
        PNVANG(JOBS) = -48.95_JPRB + (IFOVOB-1)*1.100_JPRB
!               PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)*ZDTR)*ZRATOE)*ZPRTD)
      ELSE
        LLFAIL=.TRUE.
      ENDIF
    END SELECT

  CASE(3)
    PZEANG(JOBS) = SATHDR(JOBS,MDBSAZA)
  CASE(4)
    PZEANG(JOBS) = SATHDR(JOBS,MDBSLC)/100.0_JPRB
  CASE DEFAULT
    PZEANG(JOBS) = _ZERO_
  END SELECT

!*          1.2.2 Surface skin temperature, from TOVS control variable
  IF(LTOVSCV .AND. LLRAD1C) THEN
    IF(LOBSC1) THEN
      IF(NUPTRA == 0) THEN
        IF(PCI5(JOBS) > RCIMIN) THEN
          ZTSER=TVTSBGE_SEA+PCI5(JOBS)*(TVTSBGE_ICE-TVTSBGE_SEA)
        ELSE
          ZTSER=TVTSBGE_SEA+PLS5(JOBS)*(TVTSBGE_LAND-TVTSBGE_SEA)
        ENDIF
        SATPRED(JOBS,MDB1BCP13A)=ZTSER
      ELSE
        PTS5(JOBS) = SATPRED(JOBS,MDB1BCP14A)
      ENDIF
      IF(NUPTRA /= NRESUPD) &
       &  SATPRED(JOBS,MDB1BCPTS1(NUPTRA+1))=PTS5(JOBS)
    ELSEIF(LOBSREF) THEN
      PTS5(JOBS) = SATPRED(JOBS,MDB1BCPTS1(NUPTRA+1))
    ELSE
      IABNOB = MOBHDR(JOBS,MDB_abnob_AT_index)
      IPOSM  = MAPOMM(IABNOB)
      IF((LTLINT .AND. LOBSTL) .OR. KIND == 4) THEN
        PTS5(JOBS) = TOVSCVX5(IPOSM,1)
      ELSE
        PTS5(JOBS) = TOVSCVX(IPOSM,1)
      ENDIF
    ENDIF
    IF(KIND /= 4) SATPRED(JOBS,MDB1BCP14A)=PTS5(JOBS)
  ENDIF
ENDDO
IF(LLFAIL) CALL ABOR1('HRADP: UNRECOGNIZED SATELLITE SENSOR INDICATOR')

!*          1.3   Replace ozone with climate, if not avalable as model field.
!
IF(.NOT.LGSMO3) THEN
  DO JLEV = 1,NLSAT
    PTQOPP5(1:KLEN,JLEV,IO3)=O3CLRT(JLEV)
  ENDDO
ENDIF

!*          1.4   Find fix pressure level corresponding to model's top
!                 (Assumes top model level is a pressure surface)
!
IOBS=1
INLAMTOP=0
DO JLEV = 1,NLSAT
  IF(RADPRE(JLEV) < PPRESF5(IOBS,1)) INLAMTOP=JLEV
ENDDO

!*          1.5   Replace temperature above model's top
!
IF(LLRAD1C .AND. KIND /= 1) THEN
  DO JLEV = 1,INLAMTOP
    PTQOPP5(1:KLEN,JLEV,IT)=273.0_JPRB !dummy strat, if needed
  ENDDO
ELSEIF(LLTOVCC .AND. KIND /= 1) THEN
  LLRMDI=.FALSE.
  DO JOBS = 1,KLEN
    DO JLEV = 1,INLAMTOP
      IJLEV = MLNKH2SAT(JOBS) + (JLEV-1)
      PTQOPP5(JOBS,JLEV,IT)=SATMLEV(IJLEV,MDB1DVT2)
      LLRMDI=LLRMDI .OR. PTQOPP5(JOBS,JLEV,IT) == RMDI
    ENDDO
    PTS5(JOBS)=SATSLEV(JOBS,MDB1DAST)
    LLRMDI=LLRMDI .OR. PTS5(JOBS)   == RMDI
  ENDDO
  IF(LLRMDI) CALL ABOR1('HRADP: 1D-VAR INFO FOR LLTOVCC MISSING')
ENDIF

!*          1.6   Perform the post-processing of 2M temperature and humidity.
!                 A)  T2M is taken equal to T(NFLEVG): Lowest model level,
!                 B) HU2M is taken equal to HU(NLSAT): Lowest TOVS level.

PT2M5(1:KLEN)=PTF5(1:KLEN,NFLEVG)
PQ2M5(1:KLEN)=PTQOPP5(1:KLEN,NLSAT,IQ)

!*          1.7   Find out pressure at the 'station height' of each
!                 TOVS location. The post processing routine for Mean
!                 Sea Level Pressure is used.

WHERE(POROGOB(1:KLEN) == RMDI)
  ZORDIF(1:KLEN) = _ZERO_
ELSEWHERE
  ZORDIF(1:KLEN) = POROG5(1:KLEN)-POROGOB(1:KLEN)
ENDWHERE
CALL PPPMER(KDLEN,1,KLEN,PPRESH5(1,NFLEVG),ZORDIF,PTSTAR5,PT05,PPS5)

!*          1.8   If any of the 43 levels are within 20 mbar of the
!                 surface, add a correction to the temperature at that
!                 level to make sure that the level temperature
!                 approaches (sinuously) the near-surface (2M)
!                 temperature as surface pressure approaches that level
!                 pressure. do the same for humidity.
!                 Define domaine (ZPSINFL) in wich Ps has an influence
!                 on level temp. Linear weight (ZA5) is a function of
!                 Ps (and P)

ZPSINFL=2000._JPRB
DO JLEV = 1,NLSAT
  DO JOBS = 1,KLEN
    ZDP5=PPS5(JOBS)-RADPRE(JLEV)
    IF(ABS(ZDP5) < ZPSINFL) THEN
      ZA5=_HALF_*(_ONE_+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*_HALF_)))
      ZA5=MAX(ZA5,0.0001_JPRB)
      PTQOPP5(JOBS,JLEV,IT)=ZA5*PTQOPP5(JOBS,JLEV,IT)+(_ONE_-ZA5)*PT2M5(JOBS)
      PTQOPP5(JOBS,JLEV,IQ)=ZA5*PTQOPP5(JOBS,JLEV,IQ)+(_ONE_-ZA5)*PQ2M5(JOBS)
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE HRADP
