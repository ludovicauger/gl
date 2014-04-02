SUBROUTINE HSATANG(KDLEN,KLEN,KOBSTYPE,KSERIES,KCDTYP,KSATGRP,PNVANG,PZEANG,KFOVOB)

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
!           KSERIES = Series
!           KCDTYP  = Code type
!           KSATGRP = Satellite data group
!           PNVANG  = Nadir viewing angle
!           PZEANG  = Zenith angle
!           KFOVOB  = (optional) - supply FOV for all-sky/mwave 

!        HSATANG is called from HRADP/tl/ad and from mwave_obsop

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  21/06/00 : Original
!     Niels Bormann   21/09/01 : Zenith angle for AMV/SATOBs
!     Matt Szyndel    23/03/05 : Add MTSAT and FY-2
!     P Bauer, G Kelly, N Bormann   05/02/06 : Add AMSRE, SSMIS, TMI
!     T. Auligne      09/12/05 : Default Nadir Viewing Angle set to RMDI 
!     A. Collard      01/03/07 : Add IASI
!     A. Geer         14/04/08 : All-sky 4D-Var of microwave imagers
!     Q. Lu           11/03/09 : Add FY3A 
!     W. Bell         26/11/09 : Add windsat block
!     A. Geer         19/07/10 : Tidy and allow call from mwave_obsop
!     N. Bormann      22/03/11 : Add ATMS
!     Tony Mc         01/11/11 : Add CRIS
!     R. Eresmaa      11/05/12 : Treat CrIS similarly to IASI
!     LF Meunier, P Chambon 21/11/2013 :  Add SAPHIR
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCOCTP , ONLY : NGTHRB, NSATOB, NSSMI
USE YOMANCS  , ONLY : RADIANS, RDEGREES, RMDI
USE YOMCST   , ONLY : RA
USE YOMSATS  , ONLY : MSENSOR_HIRS, MSENSOR_MSU, MSENSOR_SSU, &
 & MSENSOR_IRAS, MSENSOR_MWTS, MSENSOR_MWHS, MSENSOR_MWRI, &
 & MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_MHS, MSENSOR_ATMS,MSENSOR_SAPHIR,MXSENSOR, &
 & MSENSOR_VTPR1, MSENSOR_VTPR2, MSENSOR_AIRS, MSENSOR_AMSRE, MSENSOR_AMSR2, MSENSOR_SSMIS, &
 & MSERIES_TRMM, MSENSOR_SSMI, MSENSOR_TMI, MSENSOR_IASI, MSENSOR_CRIS, &
 & MSENSOR_WINDSAT, MSERIES_NOAA,MSERIES_DMSP, MSERIES_EOS, MSERIES_FY3, &
 & MSERIES_JPSS, MSERIES_METOP, MSERIES_CORIOLIS, MSERIES_GCOM_W, MSERIES_MT, &
 & SATGRP_TABLE  
USE YOMDB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSERIES 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCDTYP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSATGRP 
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL :: KFOVOB(KDLEN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNVANG(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZEANG(KDLEN) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), PARAMETER :: ZPSATALT=825000.0_JPRB  ! Nominal satellite altitude N15
REAL(KIND=JPRB) :: ZRATOE
REAL(KIND=JPRB) :: ZSWATH_WIDTH(0:MXSENSOR)
REAL(KIND=JPRB) :: ZFOV_SPACING(0:MXSENSOR)
INTEGER(KIND=JPIM) :: ISENSOR,JOBS,INADIRFOV
INTEGER(KIND=JPIM) :: JFOVOB(KLEN)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HSATANG',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ZRATOE=(ZPSATALT+RA)/RA

IF( KOBSTYPE == NSATOB) THEN

  !* SATOBS
  PZEANG(1:KLEN) = SATHDR(1:KLEN,MDB_ZENITH_AT_SAT)
  PNVANG(1:KLEN) = RMDI

ELSE

  ! Get zenith angle and scan position 
  IF( PRESENT(KFOVOB) ) THEN
    ! From input parameters
    PZEANG(1:KLEN) = RMDI ! not an input in this context
    JFOVOB(1:KLEN) = KFOVOB(1:KLEN)
  ELSE
    ! From ODB
    IF(KCDTYP == NGTHRB .OR. KCDTYP == NSSMI)THEN
      PZEANG(1:KLEN) =      SATHDR(1:KLEN,MDB_ZENITH_AT_SAT)
      JFOVOB(1:KLEN) = NINT(SATHDR(1:KLEN,MDB_SCANPOS_AT_RADIANCE))   
    ELSE
      PZEANG(1:KLEN) = 0.0_JPRB
      JFOVOB(1:KLEN) = 0
    ENDIF
  ENDIF

  ISENSOR=SATGRP_TABLE(KSATGRP)%sensor

  ! Microwave imager zenith angles (where not available in BUFR data)
  SELECT CASE(ISENSOR)
  CASE(MSENSOR_SSMI,MSENSOR_SSMIS,MSENSOR_WINDSAT)
    PZEANG(1:KLEN)= 53.1_JPRB
  CASE(MSENSOR_AMSRE) 
    PZEANG(1:KLEN)= 55.2_JPRB   
  CASE(MSENSOR_MWRI)
    PZEANG(1:KLEN)= 53.2_JPRB
  END SELECT

  ! Compute instrument viewing angle
  SELECT CASE(KSERIES)
  CASE(MSERIES_NOAA,MSERIES_DMSP,MSERIES_EOS,MSERIES_METOP,MSERIES_TRMM,&
    &  MSERIES_CORIOLIS,MSERIES_FY3,MSERIES_JPSS, MSERIES_MT, &
    &  MSERIES_GCOM_W)

    IF(KCDTYP == NGTHRB .OR. KCDTYP == NSSMI) THEN

      IF (ISENSOR == MSENSOR_IASI .OR. ISENSOR == MSENSOR_CRIS) THEN

        SELECT CASE (ISENSOR)

           CASE (MSENSOR_IASI)
              INADIRFOV=59

           CASE (MSENSOR_CRIS)
              INADIRFOV=135

           CASE DEFAULT
              INADIRFOV=0

        END SELECT

        DO JOBS = 1,KLEN
          IF (PZEANG(JOBS) == RMDI) THEN
            PNVANG(JOBS) = RMDI
          ELSE
            PNVANG(JOBS)= ABS(ASIN( SIN(PZEANG(JOBS)*RADIANS)/ZRATOE))
            JFOVOB(JOBS) = NINT(SATHDR(JOBS,MDB_SCANPOS_AT_RADIANCE))
            IF (JFOVOB(JOBS) <= INADIRFOV) THEN
              PNVANG(JOBS) = -PNVANG(JOBS)*RDEGREES
            ELSE
              PNVANG(JOBS) =  PNVANG(JOBS)*RDEGREES
            ENDIF
          ENDIF
        ENDDO

      ELSE

        ZSWATH_WIDTH(:)=0.0_JPRB
        ZSWATH_WIDTH(MSENSOR_HIRS )=49.50_JPRB
        ZSWATH_WIDTH(MSENSOR_MSU  )=47.37_JPRB
        ZSWATH_WIDTH(MSENSOR_SSU  )=40.00_JPRB
        ZSWATH_WIDTH(MSENSOR_IRAS )=49.50_JPRB
        ZSWATH_WIDTH(MSENSOR_MWTS )=48.30_JPRB
        ZSWATH_WIDTH(MSENSOR_MWHS )=53.35_JPRB
        ZSWATH_WIDTH(MSENSOR_MWRI )=52.50_JPRB
        ZSWATH_WIDTH(MSENSOR_AMSUA)=48.333333_JPRB
        ZSWATH_WIDTH(MSENSOR_AMSUB)=48.95_JPRB
        ZSWATH_WIDTH(MSENSOR_MHS  )=48.95_JPRB
        ZSWATH_WIDTH(MSENSOR_ATMS) =52.777777_JPRB
        ZSWATH_WIDTH(MSENSOR_SAPHIR)=42.96_JPRB
        ZSWATH_WIDTH(MSENSOR_VTPR1)=30.30_JPRB
        ZSWATH_WIDTH(MSENSOR_VTPR2)=30.30_JPRB
        ZSWATH_WIDTH(MSENSOR_AIRS )=48.95_JPRB
        ZSWATH_WIDTH(MSENSOR_SSMI )=51.20_JPRB
        ZSWATH_WIDTH(MSENSOR_SSMIS )=72.00_JPRB
        ZSWATH_WIDTH(MSENSOR_AMSRE )=61.00_JPRB
        ZSWATH_WIDTH(MSENSOR_AMSR2 )=75.00_JPRB
        ZSWATH_WIDTH(MSENSOR_TMI )=65.00_JPRB
        ZSWATH_WIDTH(MSENSOR_WINDSAT )=65.00_JPRB
        ZSWATH_WIDTH(:)=ZSWATH_WIDTH(:)*RADIANS

        ZFOV_SPACING(:)=0.0_JPRB
        ZFOV_SPACING(MSENSOR_HIRS )=1.800_JPRB
        ZFOV_SPACING(MSENSOR_MSU  )=9.474_JPRB
        ZFOV_SPACING(MSENSOR_SSU  )=11.429_JPRB
        ZFOV_SPACING(MSENSOR_IRAS )=1.800_JPRB
        ZFOV_SPACING(MSENSOR_MWTS )=6.900_JPRB
        ZFOV_SPACING(MSENSOR_MWHS )=1.100_JPRB
        ZFOV_SPACING(MSENSOR_MWRI )=0.4393305_JPRB
        ZFOV_SPACING(MSENSOR_AMSUA)=3.333333_JPRB
        ZFOV_SPACING(MSENSOR_AMSUB)=1.100_JPRB
        ZFOV_SPACING(MSENSOR_MHS  )=1.100_JPRB
        ZFOV_SPACING(MSENSOR_ATMS )=1.111111_JPRB
        ZFOV_SPACING(MSENSOR_SAPHIR)=0.666046_JPRB
        ZFOV_SPACING(MSENSOR_VTPR1)=2.754_JPRB
        ZFOV_SPACING(MSENSOR_VTPR2)=2.754_JPRB
        ZFOV_SPACING(MSENSOR_AIRS )=1.100_JPRB
        ZFOV_SPACING(MSENSOR_SSMI )=1.625_JPRB
        ZFOV_SPACING(MSENSOR_SSMIS )=2.441_JPRB
        ZFOV_SPACING(MSENSOR_AMSRE )=0.625_JPRB
        ZFOV_SPACING(MSENSOR_AMSR2 )=0.620_JPRB
        ZFOV_SPACING(MSENSOR_TMI )=0.628_JPRB
        ZFOV_SPACING(MSENSOR_WINDSAT )=1.6456_JPRB
        ZFOV_SPACING(:)=ZFOV_SPACING(:)*RADIANS

        PNVANG(1:KLEN)= -ZSWATH_WIDTH(ISENSOR)+(JFOVOB(1:KLEN)-1)*ZFOV_SPACING(ISENSOR)
        PNVANG(1:KLEN)= PNVANG(1:KLEN)*RDEGREES

      ENDIF

      IF(      ISENSOR /= MSENSOR_AMSUA .AND. ISENSOR /= MSENSOR_AMSUB &
       & .AND. ISENSOR /= MSENSOR_MHS   .AND. ISENSOR /= MSENSOR_IASI &
       & .AND. ISENSOR /= MSENSOR_CRIS) THEN

        ! Fix for HIRS (by elimination ..?) that computes zenith angle from viewing angle 
        IF( (KSERIES == MSERIES_NOAA .AND. SATGRP_TABLE(KSATGRP)%rtid < 16) .OR. &
            &  KSERIES == MSERIES_METOP .OR. KSERIES == MSERIES_MT) THEN  
          DO JOBS = 1,KLEN
            PZEANG(JOBS) = ABS(ASIN(SIN(PNVANG(JOBS)*RADIANS)*ZRATOE))*RDEGREES
          ENDDO
        ENDIF  

        ! This possibility was present in the previous code but probably never used. This
        ! if block can be deleted at cycle 38 if it never gets called.
        IF( KSERIES == MSERIES_EOS .AND. ISENSOR /= MSENSOR_AIRS .AND. ISENSOR /= MSENSOR_AMSRE .AND. ISENSOR /= MSENSOR_AMSR2) THEN  
          CALL ABOR1('This HSATANG code should never be called. Contact A. Geer for more info.')
        ENDIF

      ENDIF

    !* Other codetypes are nadir
    ELSE
      PNVANG(1:KLEN)= 0.0_JPRB
    ENDIF

  CASE DEFAULT
    PNVANG(1:KLEN) = RMDI
  END SELECT

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HSATANG',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HSATANG
