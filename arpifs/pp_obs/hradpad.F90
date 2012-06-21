SUBROUTINE HRADPAD(KDLEN,KLEN,KSET,POROG5,POROGOB,&
     &PPRESH ,PPRESF ,PTF ,PTSTAR ,PT0 ,PTQOPP ,&
     &PPS ,PTS ,PT2M ,PQ2M ,&
     &PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
     &PPS5,PTS5,PT2M5,PQ2M5,PTPP5_REF,PTS5_REF)

!****  HRADPAD  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        HRADPAD PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL HRADPAD(KDLEN,KLEN,KSET,POROG5,POROGOB,&
!    &PPRESH ,PPRESF ,PTF ,PTSTAR ,PT0 ,PTQOPP ,&
!    &PPS ,PTS ,PT2M ,PQ2M ,&
!    &PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
!    &PPS5,PTS5,PT2M5,PQ2M5,PTPP5_REF,PTS5_REF)

!        Where KDLEN   = First dimension (Number of observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              POROG5  = Model's orography
!              POROGOB = Observation's orography
!              PPRESH5 = Half-level pressures
!              PPRESF5 = Full-level pressures
!              PTF5    = Model level temperature
!              PTSTAR5 = Surface temperature (see CTSTAR)
!              PT05    = Surface temperature (see CTSTAR)
!              PTQOPP5 =Model T,Q and O3 on NLSAT pressure levels
!              PPS5    = Surface pressure at TOVS locations
!              PTS5    = Surface skin temperature
!              PT2M5   = Two-metre temperature, for rttov
!              PQ2M5   = Two-metre spec. humidity, for rttov
!              PTPP5_REF=Model T - reference value
!              PTS5_REF= Surface skin temperature-reference value

!        HRADPAD IS CALLED FROM HOPAD

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0B  , ONLY : LECMWF
USE YOMMVO   , ONLY : LGSMO3
USE YOMDIMO  , ONLY : NLSAT
USE YOMDIM   , ONLY : NFLEVG
USE YOMTVRAD , ONLY : O3CLRT   ,RADPRE   ,TOVSCVX  ,TOVSCVX5, SATGRP_TABLE
USE YOMCST   , ONLY : RG       ,RPI
USE YOMANCS  , ONLY : RMDI
USE YOMCMHDR , ONLY : NARETBP  ,NARETOC  ,NCDTBP   ,NCDTOC
USE YOMOBA   , ONLY : MAPOMM
USE YOMVAR   , ONLY : LTOVSCV
USE YOMCOCTP , ONLY : NGTHRB   ,NGTHR1   ,NGTHR2
USE YOMOBSET , ONLY : MTYPOB

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KLEN,KSET
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PTSTAR ,PT0
REAL_B, INTENT(IN), DIMENSION(KDLEN) :: POROGOB,POROG5,PTSTAR5,PT05
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,0:NFLEVG) :: PPRESH
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,0:NFLEVG) :: PTF5,PPRESH5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,NFLEVG) :: PPRESF,PTF
REAL_B, INTENT(IN), DIMENSION(KDLEN,NFLEVG) :: PPRESF5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PTS,PTS5
REAL_B, INTENT(IN), DIMENSION(KDLEN) :: PTS5_REF
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PT2M,PQ2M,PPS
REAL_B, INTENT(IN), DIMENSION(KDLEN) :: PT2M5,PQ2M5,PPS5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,NLSAT,3) :: PTQOPP,PTQOPP5
REAL_B, INTENT(IN), DIMENSION(KDLEN,NLSAT) :: PTPP5_REF
INTEGER_M, PARAMETER :: IT=1, IQ=2, IO3=3

INTEGER_M :: ICDTYP_TOVS,IGRP
INTEGER_M :: INLAMTOP,IOBS,IPMOTOV
INTEGER_M :: JOBS,JLEV
REAL_B, DIMENSION(KDLEN) :: ZORDIF
REAL_B :: ZPSINFL,ZDP5,ZA5,ZA,Z1MA5
REAL_B, ALLOCATABLE :: PTFOUTGR(:,:), PTFOUT(:,:)
REAL_B, ALLOCATABLE :: PTFINPGR(:,:), PTFINP(:,:)
LOGICAL LLFAIL,LLRAD1C,LLTOVCC

#include "fcobs.h"
!
! ---------------------------------------------------------------------
!*          1.1   Initiate, set switches
!
IGRP =MOD(MTYPOB(KSET)/100,100)
ICDTYP_TOVS=SATGRP_TABLE(IGRP)%codetype

LLRAD1C= ICDTYP_TOVS == NGTHRB
LLTOVCC= ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2
LLFAIL=.FALSE.

!*          1.4   Find fix pressure level corresponding to model's top
!                 (Assumes top model level is a pressure surface)
!                 Check is performed in terms of integer-Pascals.

IOBS=1
INLAMTOP=0
DO JLEV = 1,NLSAT
  IF(NINT(RADPRE(JLEV)) < NINT(PPRESF5(IOBS,1))) INLAMTOP=JLEV
ENDDO
!*          1.8   If any of the 43 levels are within 20 mbar of the
!                 surface, add a correction to the temperature at that
!                 level.

ZPSINFL=2000._JPRB
DO JLEV = 1,NLSAT
  DO JOBS = 1,KLEN
    ZDP5=PPS5(JOBS)-RADPRE(JLEV)
    IF( ABS(ZDP5) < ZPSINFL) THEN
!  Linear weight (ZA5) is a function of Ps (ZPS5(JOBS))
      ZA5=_HALF_*(_ONE_+SIN(RPI/ZPSINFL*(ZDP5-ZPSINFL*_HALF_)))
      ZA5=MAX(ZA5,0.0001_JPRB)
      Z1MA5=_ONE_-ZA5
!  Un-do the corrections to the trajectory, temp and hum.
      PTQOPP5(JOBS,JLEV,IT)=(PTQOPP5(JOBS,JLEV,IT)-Z1MA5*PT2M5(JOBS))/ZA5
      PTQOPP5(JOBS,JLEV,IQ)=(PTQOPP5(JOBS,JLEV,IQ)-Z1MA5*PQ2M5(JOBS))/ZA5
!  Zero gradient with respect to linear weight
      ZA=_ZERO_

!  Gradient with respect to temperature
      ZA= ZA + PTQOPP(JOBS,JLEV,IT)*(PTQOPP5(JOBS,JLEV,IT)-PT2M5(JOBS))
      PT2M(JOBS)=PT2M(JOBS)+Z1MA5*PTQOPP(JOBS,JLEV,IT)
      PTQOPP(JOBS,JLEV,IT)=ZA5*PTQOPP(JOBS,JLEV,IT)

!  Gradient with respect to humidity
      ZA= ZA + PTQOPP(JOBS,JLEV,IQ)*(PTQOPP5(JOBS,JLEV,IQ)-PQ2M5(JOBS))
      PQ2M(JOBS)=PQ2M(JOBS)+Z1MA5*PTQOPP(JOBS,JLEV,IQ)
      PTQOPP(JOBS,JLEV,IQ)=ZA5*PTQOPP(JOBS,JLEV,IQ)

!  Gradient with respect to surface pressure
      IF(ZA5 > 0.0001_JPRB) THEN
        PPS(JOBS) = PPS(JOBS) +&
         &_HALF_*COS(RPI/ZPSINFL*(ZDP5-ZPSINFL*_HALF_))*RPI/ZPSINFL*ZA
      ENDIF
    ENDIF
  ENDDO
ENDDO

!*          1.7   Find out pressure at the 'station height' of each
!                 TOVS location. The post processing routine for Mean
!                 Sea Level Pressure is used.

WHERE(POROGOB(1:KLEN) == RMDI)
  ZORDIF(1:KLEN) = _ZERO_
ELSEWHERE
  ZORDIF(1:KLEN) = POROG5(1:KLEN)-POROGOB(1:KLEN)
ENDWHERE
CALL PPPMERAD(KDLEN,1,KLEN,PPRESH(1,NFLEVG)&
             &,ZORDIF,PTSTAR,PT0,PPS &
             &,PPRESH5(1,NFLEVG),PTSTAR5,PT05)

!*          1.6   Perform the post-processing of 2M temperature and humidity.

PTF(1:KLEN,NFLEVG) = PTF(1:KLEN,NFLEVG) + PT2M(1:KLEN)
PTQOPP(1:KLEN,NLSAT,IQ) = PTQOPP(1:KLEN,NLSAT,IQ) + PQ2M(1:KLEN)

!*          1.5   Replace temperature above model's top

IF (LECMWF) THEN
  DO JLEV = 1,INLAMTOP
    PTQOPP5(1:KLEN,JLEV,IT)=PTPP5_REF(1:KLEN,JLEV)
    PTQOPP (1:KLEN,JLEV,IT)=_ZERO_
  ENDDO
ELSE
  IPMOTOV = NLSAT-INLAMTOP-1
  ALLOCATE(PTFOUTGR(KLEN, NLSAT))
  ALLOCATE(PTFINPGR(KLEN, IPMOTOV))
  PTFOUTGR=_ZERO_
  PTFINPGR=_ZERO_
  DO JLEV = 1,INLAMTOP
     PTFOUTGR(1:KLEN,JLEV) = PTFOUTGR(1:KLEN,JLEV) + PTQOPP(1:KLEN,JLEV,IT)
     PTQOPP(1:KLEN,JLEV,IT) = _ZERO_
  ENDDO
  CALL EXTRAPAD(PTFINPGR, PTFOUTGR, KLEN)
  PTQOPP(1:KLEN,INLAMTOP+2:NLSAT,IT) = PTQOPP(1:KLEN,INLAMTOP+2:NLSAT,IT) +&
       &PTFINPGR(1:KLEN,1:IPMOTOV)
  DEALLOCATE(PTFOUTGR, PTFINPGR)
ENDIF

IF(.NOT.(LTOVSCV.AND.LLRAD1C)) THEN
  PTS5(1:KLEN)=PTS5_REF(1:KLEN)
  PTS (1:KLEN)=_ZERO_
ENDIF

!*          1.3   Replace ozone with climatology, if not avalable as
!                 model field.

IF(.NOT.LGSMO3) PTQOPP(1:KLEN,1:NLSAT,IO3)=_ZERO_

RETURN
END SUBROUTINE HRADPAD
