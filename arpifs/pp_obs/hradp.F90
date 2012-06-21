SUBROUTINE HRADP(KIND,KDLEN,KLEN,KSET,POROG5,POROGOB,&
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

!        CALL HRADP(KIND,KDLEN,KLEN,KSET,POROG5,POROGOB,&
!    &PNVANG,PZEANG,KCOEF,&
!    &PPRESH5,PPRESF5,PTF5,PTSTAR5,PT05,PTQOPP5,&
!    &PLS5,PPS5,PTS5,PT2M5,PQ2M5)

!        Where KIND    = Mode of call, 1=SCREEN, 2=FWD, 3=TL, 4=AD
!              KDLEN   = First dimension (Number of observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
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
!     Xu Li       000523 : Add FOV information for VTPR
!     N. Bormann  010622 : Altered call to HSATANG
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LOBSREF  ,LOBSC1
USE YOMCT0B  , ONLY : LECMWF
USE YOMCMA   , ONLY : NO1DVVA  ,NRESUPD
USE YOMMVO   , ONLY : LGSMO3
USE YOMDIMO  , ONLY : NLSAT
USE YOMDIM   , ONLY : NFLEVG
USE YOMTVRAD , ONLY : O3CLRT   ,RADPRE   ,SATGRP_TABLE,TOVSCVX  ,&
            &         TOVSCVX5 ,TVTSBGE_LAND,TVTSBGE_SEA,TVTSBGE_ICE,&
            &         SATOBGRP_TABLE
USE YOMCST   , ONLY : RG       ,RPI
USE YOMANCS  , ONLY : RMDI
USE YOMCMHDR , ONLY : NARETBP  ,NARETOC  ,NCDTBP   ,NCDTOC
USE YOMOBA   , ONLY : MAPOMM
USE YOMVAR   , ONLY : LTOVSCV  ,NUPTRA
USE YOMCOCTP , ONLY : NGTHRB   ,NGTHR1   ,NGTHR2, NSATOB
USE YOMOBSET , ONLY : MTYPOB
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOMDB
USE YOESOIL  , ONLY : RCIMIN

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KIND,KDLEN,KLEN,KSET
INTEGER_M, INTENT(OUT) :: KCOEF
REAL_B, INTENT(IN), DIMENSION(KDLEN) :: POROGOB,POROG5,PLS5,PCI5,&
                                     &PTSTAR5,PT05
REAL_B, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG) :: PPRESH5,PTF5
REAL_B, INTENT(IN), DIMENSION(KDLEN,NFLEVG) :: PPRESF5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PTS5
REAL_B, INTENT(OUT), DIMENSION(KDLEN) :: PNVANG,PZEANG,PT2M5,PQ2M5,PPS5
REAL_B, INTENT(INOUT), DIMENSION(KDLEN,NLSAT,3) :: PTQOPP5
REAL_B, ALLOCATABLE :: PTFOUT(:,:)
REAL_B, ALLOCATABLE :: PTFINP(:,:)
INTEGER_M, PARAMETER :: JP_T=1, JP_Q=2, JP_O3=3

INTEGER_M :: IOBSTYPE,ICDTYP_TOVS,IGRP,ISERIES
INTEGER_M :: IABNOB,IPOSM,INLAMTOP,IOBS,IPMOTOV
INTEGER_M :: JOBS,JLEV,IJLEV
REAL_B, DIMENSION(KDLEN) :: ZORDIF
REAL_B :: ZPSINFL,ZDP5,ZA5,ZTSER
LOGICAL LLRAD1C,LLTOVCC,LLRMDI,LLSATOB

#include "fcobs.h"

#include "openmp_obs.h"
!  
! ---------------------------------------------------------------------
!*          1.0   Initiate, set switches
!
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP = MOD(MTYPOB(KSET)/100,100)

LLSATOB = IOBSTYPE == NSATOB

IF(LLSATOB) THEN
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%codetype
  ISERIES     = SATOBGRP_TABLE(IGRP)%rtseries
  KCOEF       = SATOBGRP_TABLE(IGRP)%rtcoef_pos
ELSE
  ICDTYP_TOVS = SATGRP_TABLE(IGRP)%codetype
  ISERIES     = SATGRP_TABLE(IGRP)%rtseries
  KCOEF       = SATGRP_TABLE(IGRP)%rtcoef_pos
ENDIF

LLRAD1C = ICDTYP_TOVS == NGTHRB 

LLTOVCC = ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2

!*          1.1   Compute satellite nadir and viewing angles.
CALL HSATANG(KDLEN,KLEN,IOBSTYPE,ISERIES,ICDTYP_TOVS,IGRP,PNVANG,PZEANG)

!*          1.2   TOVS control variable, Skin temperature.
IF(LTOVSCV .AND. LLRAD1C) THEN
!OCL NOVREC
  DO JOBS = 1,KLEN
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
      IABNOB = MOBHDR(JOBS,MDB_ABNOB_AT_INDEX)
      IPOSM  = MAPOMM(IABNOB)
      IF((LTLINT .AND. LOBSTL) .OR. KIND == 4) THEN
        PTS5(JOBS) = TOVSCVX5(IPOSM,1)
      ELSE
        PTS5(JOBS) = TOVSCVX(IPOSM,1)
      ENDIF
    ENDIF
    IF(KIND /= 4) SATPRED(JOBS,MDB1BCP14A)=PTS5(JOBS)
  ENDDO
ENDIF

!*          1.3   Replace ozone with climate, if not avalable as model field.
!
IF(.NOT.LGSMO3) THEN
  DO JLEV = 1,NLSAT
    PTQOPP5(1:KLEN,JLEV,JP_O3)=O3CLRT(JLEV)
  ENDDO
ENDIF

!*          1.4   Find fix pressure level corresponding to model's top
!                 (Assumes top model level is a pressure surface)
!                 Check is performed in terms of integer-Pascals.
!
IOBS=1
INLAMTOP=0
DO JLEV = 1,NLSAT
  IF(NINT(RADPRE(JLEV)) < NINT(PPRESF5(IOBS,1))) INLAMTOP=JLEV
ENDDO

!*          1.5   Replace temperature above model's top
!
IF((LLRAD1C .OR. LLSATOB) .AND. KIND /= 1) THEN
  IF (LECMWF) THEN 
    DO JLEV = 1,INLAMTOP
     PTQOPP5(1:KLEN,JLEV,IT)=273.0_JPRB !dummy strat, if needed
    ENDDO
  ELSE   
    IPMOTOV = NLSAT-INLAMTOP-1
    ALLOCATE(PTFINP(KLEN,IPMOTOV))
    ALLOCATE(PTFOUT(KLEN,NLSAT))
    PTFINP(1:KLEN,1:IPMOTOV)=PTQOPP5(1:KLEN,INLAMTOP+2:NLSAT, IT)
    CALL EXTRAP(PTFINP, PTFOUT, KLEN)
    DO JLEV = 1,INLAMTOP
      PTQOPP5(1:KLEN,JLEV,IT)= PTFOUT(1:KLEN,JLEV)
    ENDDO
    DEALLOCATE(PTFINP, PTFOUT)
  ENDIF
ELSEIF(LLTOVCC .AND. KIND /= 1) THEN
  LLRMDI=.FALSE.
  DO JOBS = 1,KLEN
    DO JLEV = 1,INLAMTOP
      IJLEV = MLNKH2SAT(JOBS) + (JLEV-1)
      PTQOPP5(JOBS,JLEV,JP_T)=SATMLEV(IJLEV,MDB1DVT2)
      LLRMDI=LLRMDI .OR. PTQOPP5(JOBS,JLEV,JP_T) == RMDI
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
PQ2M5(1:KLEN)=PTQOPP5(1:KLEN,NLSAT,JP_Q)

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
      PTQOPP5(JOBS,JLEV,JP_T)=ZA5*PTQOPP5(JOBS,JLEV,JP_T)+(_ONE_-ZA5)*PT2M5(JOBS)
      PTQOPP5(JOBS,JLEV,JP_Q)=ZA5*PTQOPP5(JOBS,JLEV,JP_Q)+(_ONE_-ZA5)*PQ2M5(JOBS)
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE HRADP
