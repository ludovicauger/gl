SUBROUTINE HSATANG(KDLEN,KLEN,KOBSTYPE,KSERIES,KCDTYP,KSATGRP,PNVANG,PZEANG)

!**** *HSATANG* - Set viewing angle and zenith angle

!     E. ANDERSSON            ECMWF          21/06/00

!     PURPOSE
!     -------

!     Set viewing angle and zenith angle

!**   INTERFACE
!     ---------
!     *CALL* *HSATANG(KDLEN,KLEN,KSERIES,KCDTYP,KSATGRP,PNVANG,PZEANG)
!     WHERE KDLEN   = First dimension, observations
!           KLEN    = Actual number of observations
!           KOBSTYPE= Observation type
!           KSERIES = Series (1=tovs, 2=dmsp, 3=meteosat, 4=goes, 5=gms)
!           KCDTYP  = Code type
!           KSATGRP = Satellite data group
!           PNVANG  = Nadir viewin angle
!           PZEANG  = Zenith angle

!        HSATANG is called from HRADP/tl/ad

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  21/06/00 : Original
!     Niels Bormann   21/09/01 : Zenith angle for AMV/SATOBs
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCOCTP , ONLY : NGTHRB   ,NSATEM   ,NGTHR1, NSATOB
USE YOMANCS  , ONLY : RADIANS  ,RDEGREES
USE YOMTVRAD , ONLY : MSENSOR_HIRS,MSENSOR_MSU,MSENSOR_SSU,&
                    & MSENSOR_AMSUA,MSENSOR_AMSUB,MXSENSOR,&
                    & MSENSOR_VTPR1,MSENSOR_VTPR2,SATGRP_TABLE
USE YOMDB
USE YOMCST   , ONLY : RA

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KLEN,KOBSTYPE,KSERIES,KCDTYP,KSATGRP
REAL_B, DIMENSION(KDLEN) :: PNVANG,PZEANG

REAL_B, PARAMETER :: ZPSATALT=825000.0_JPRB  ! Nominal satellite altitude N15
REAL_B ZRATOE
REAL_B ZSWATH_WIDTH(0:MXSENSOR)
REAL_B ZFOV_SPACING(0:MXSENSOR)
INTEGER_M ISENSOR,IFOVOB,JOBS

#include "openmp_obs.h"

!
ZRATOE=(ZPSATALT+RA)/RA

!     ------------------------------------------------------------------
!*    1.       Extract zenith angle and nadir viewing angle
!              --------------------------------------------

IF(KCDTYP == NGTHRB) THEN
  ZSWATH_WIDTH(:)=_ZERO_
  ZSWATH_WIDTH(MSENSOR_HIRS)=49.50_JPRB
  ZSWATH_WIDTH(MSENSOR_MSU )=47.37_JPRB
  ZSWATH_WIDTH(MSENSOR_SSU )=40.00_JPRB
  ZSWATH_WIDTH(MSENSOR_AMSUA)=48.333333_JPRB
  ZSWATH_WIDTH(MSENSOR_AMSUB)=48.95_JPRB
  ZSWATH_WIDTH(MSENSOR_VTPR1)=30.30_JPRB
  ZSWATH_WIDTH(MSENSOR_VTPR2)=30.30_JPRB
  ZSWATH_WIDTH(:)=ZSWATH_WIDTH(:)*RADIANS

  ZFOV_SPACING(:)=_ZERO_
  ZFOV_SPACING(MSENSOR_HIRS)=1.800_JPRB
  ZFOV_SPACING(MSENSOR_MSU )=9.474_JPRB
  ZFOV_SPACING(MSENSOR_SSU )=11.429_JPRB
  ZFOV_SPACING(MSENSOR_AMSUA)=3.333333_JPRB
  ZFOV_SPACING(MSENSOR_AMSUB)=1.100_JPRB
  ZFOV_SPACING(MSENSOR_VTPR1)=2.754_JPRB
  ZFOV_SPACING(MSENSOR_VTPR2)=2.754_JPRB
  ZFOV_SPACING(:)=ZFOV_SPACING(:)*RADIANS
ENDIF

!*          1.1   SATOBS
IF( KOBSTYPE == NSATOB) THEN
  PZEANG(1:KLEN) = SATHDR(1:KLEN,MDB_ZENITH_AT_SATOB)
ELSE

!*          1.2   Select by series, first NOAA-series
  SELECT CASE(KSERIES)
  CASE(1)

!*          1.2.1 TOVS 1c radiances.
    IF(KCDTYP == NGTHR1) THEN
      DO JOBS = 1,KLEN
        PNVANG(JOBS)= _ZERO_
        PZEANG(JOBS)= _ZERO_
        IF (SATGRP_TABLE(KSATGRP)%rtid >= 15) THEN
          IFOVOB = NINT(SATHDR(JOBS,MDBSLC))
          PZEANG(JOBS) =  SATHDR(JOBS,MDBVS4)/100._JPRB*RADIANS
          PNVANG(JOBS) = ABS(ASIN( SIN(PZEANG(JOBS))/ZRATOE)) ! Or *ZRATOE ???
          IF(IFOVOB <= 28) PNVANG(JOBS)=-PNVANG(JOBS)
          PNVANG(JOBS) = PNVANG(JOBS)*RDEGREES
          PZEANG(JOBS) = PZEANG(JOBS)*RDEGREES
        ENDIF
      ENDDO
    ELSEIF(KCDTYP == NGTHRB) THEN
      ISENSOR=SATGRP_TABLE(KSATGRP)%sensor
      DO JOBS = 1,KLEN
        IFOVOB = NINT(SATHDR(JOBS,MDBFOVA))
        PNVANG(JOBS)= -ZSWATH_WIDTH(ISENSOR)+(IFOVOB-1)*ZFOV_SPACING(ISENSOR)

        IF((ISENSOR == MSENSOR_AMSUA .OR. ISENSOR == MSENSOR_AMSUB) .OR. &
         & SATGRP_TABLE(KSATGRP)%rtid >= 16) THEN
          PZEANG(JOBS) = SATHDR(JOBS,MDBSAZA)
        ELSE
          PZEANG(JOBS) = ABS(ASIN( SIN(PNVANG(JOBS)) *ZRATOE))*RDEGREES
        ENDIF
        PNVANG(JOBS) = PNVANG(JOBS)*RDEGREES
      ENDDO

!*          1.1.2 Other codetypes are nadir
    ELSE
      PNVANG(1:KLEN)= _ZERO_
      PZEANG(1:KLEN)= _ZERO_
    ENDIF

!*          1.3   Meteosat
  CASE(3)
    PZEANG(1:KLEN) = SATHDR(1:KLEN,MDBSAZA)

!*          1.4   GOES
  CASE(4)
    PZEANG(1:KLEN) = SATHDR(1:KLEN,MDBSLC)/100.0_JPRB

!*          1.9   Default
  CASE DEFAULT
    PZEANG(1:KLEN) = _ZERO_
  END SELECT

ENDIF

RETURN
END SUBROUTINE HSATANG
