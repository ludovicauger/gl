SUBROUTINE HSATANG(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                 & KDLEN,KLEN,KOBSTYPE,KSERIES,KCDTYP,KSATGRP,PNVANG,PZEANG,KFOVOB)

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
!     P. Lean         29/05/14 : Add GMI
!     C. Lupu         19/11/14 Updates to sensors and platform lists from rttov_consts
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCOCTP , ONLY : NGTHRB, NSATOB, NSSMI
USE YOMANCS  , ONLY : RADIANS, RDEGREES, RMDI
USE YOMCST   , ONLY : RA
USE YOMSATS  , ONLY : SATGRP_TABLE  
USE RTTOV_CONST, ONLY :INST_ID_HIRS, INST_ID_MSU, INST_ID_SSU, &
 & INST_ID_IRAS, INST_ID_MWTS, INST_ID_MWHS, INST_ID_MWRI, &
 & INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, INST_ID_ATMS,INST_ID_SAPHIR, &
 & INST_ID_VTPR1, INST_ID_VTPR2, INST_ID_AIRS, INST_ID_AMSRE, INST_ID_AMSR2, INST_ID_SSMIS, &
 & INST_ID_SSMI, INST_ID_TMI, INST_ID_GMI, INST_ID_IASI, INST_ID_CRIS, &
 & INST_ID_WINDSAT, INST_ID_MWTS2, INST_ID_MWHS2, NINST, &
 & PLATFORM_ID_TRMM, PLATFORM_ID_NOAA, PLATFORM_ID_DMSP, PLATFORM_ID_EOS, PLATFORM_ID_FY3, &
 & PLATFORM_ID_JPSS, PLATFORM_ID_METOP, PLATFORM_ID_CORIOLIS, PLATFORM_ID_GCOMW, PLATFORM_ID_MEGHATR, PLATFORM_ID_GPM
USE ODB_INTERFACE, ONLY: AVIEW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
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
REAL(KIND=JPRB) :: ZSWATH_WIDTH(0:NINST-1)
REAL(KIND=JPRB) :: ZFOV_SPACING(0:NINST-1)
INTEGER(KIND=JPIM) :: ISENSOR,JOBS,INADIRFOV
INTEGER(KIND=JPIM) :: JFOVOB(KLEN)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HSATANG',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ZRATOE=(ZPSATALT+RA)/RA

IF( KOBSTYPE == NSATOB) THEN

  !* SATOBS
  PZEANG(1:KLEN) = SATHDR%DATA(1:KLEN,SATHDR%ZENITH_AT_SAT)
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
      PZEANG(1:KLEN) =      SATHDR%DATA(1:KLEN,SATHDR%ZENITH_AT_SAT)
      JFOVOB(1:KLEN) = NINT(SATHDR%DATA(1:KLEN,SATHDR%SCANPOS_AT_RADIANCE))   
    ELSE
      PZEANG(1:KLEN) = 0.0_JPRB
      JFOVOB(1:KLEN) = 0
    ENDIF
  ENDIF

  ISENSOR=SATGRP_TABLE(KSATGRP)%SENSOR

  ! Microwave imager zenith angles (where not available in BUFR data)
  SELECT CASE(ISENSOR)
  CASE(INST_ID_SSMI,INST_ID_SSMIS,INST_ID_WINDSAT)
    PZEANG(1:KLEN)= 53.1_JPRB
  CASE(INST_ID_AMSRE) 
    PZEANG(1:KLEN)= 55.2_JPRB   
  CASE(INST_ID_MWRI)
    PZEANG(1:KLEN)= 53.2_JPRB
  END SELECT

  ! Compute instrument viewing angle
  SELECT CASE(KSERIES)
  CASE(PLATFORM_ID_NOAA,PLATFORM_ID_DMSP,PLATFORM_ID_EOS,PLATFORM_ID_METOP,PLATFORM_ID_TRMM,&
    &  PLATFORM_ID_CORIOLIS,PLATFORM_ID_FY3,PLATFORM_ID_JPSS, PLATFORM_ID_MEGHATR, PLATFORM_ID_GCOMW, PLATFORM_ID_GPM)

    IF(KCDTYP == NGTHRB .OR. KCDTYP == NSSMI) THEN

      IF (ISENSOR == INST_ID_IASI .OR. ISENSOR == INST_ID_CRIS) THEN

        SELECT CASE (ISENSOR)

           CASE (INST_ID_IASI)
              INADIRFOV=59

           CASE (INST_ID_CRIS)
              INADIRFOV=135

           CASE DEFAULT
              INADIRFOV=0

        END SELECT

        DO JOBS = 1,KLEN
          IF (PZEANG(JOBS) == RMDI) THEN
            PNVANG(JOBS) = RMDI
          ELSE
            PNVANG(JOBS)= ABS(ASIN( SIN(PZEANG(JOBS)*RADIANS)/ZRATOE))
            JFOVOB(JOBS) = NINT(SATHDR%DATA(JOBS,SATHDR%SCANPOS_AT_RADIANCE))
            IF (JFOVOB(JOBS) <= INADIRFOV) THEN
              PNVANG(JOBS) = -PNVANG(JOBS)*RDEGREES
            ELSE
              PNVANG(JOBS) =  PNVANG(JOBS)*RDEGREES
            ENDIF
          ENDIF
        ENDDO

      ELSE

        ZSWATH_WIDTH(:)=0.0_JPRB
        ZSWATH_WIDTH(INST_ID_HIRS )=49.50_JPRB
        ZSWATH_WIDTH(INST_ID_MSU  )=47.37_JPRB
        ZSWATH_WIDTH(INST_ID_SSU  )=40.00_JPRB
        ZSWATH_WIDTH(INST_ID_IRAS )=49.50_JPRB
        ZSWATH_WIDTH(INST_ID_MWTS )=48.30_JPRB
        ZSWATH_WIDTH(INST_ID_MWTS2)=48.30_JPRB
        ZSWATH_WIDTH(INST_ID_MWHS )=53.35_JPRB
        ZSWATH_WIDTH(INST_ID_MWHS2)=53.35_JPRB
        ZSWATH_WIDTH(INST_ID_MWRI )=52.50_JPRB
        ZSWATH_WIDTH(INST_ID_AMSUA)=48.333333_JPRB
        ZSWATH_WIDTH(INST_ID_AMSUB)=48.95_JPRB
        ZSWATH_WIDTH(INST_ID_MHS  )=48.95_JPRB
        ZSWATH_WIDTH(INST_ID_ATMS) =52.777777_JPRB
        ZSWATH_WIDTH(INST_ID_SAPHIR)=42.96_JPRB
        ZSWATH_WIDTH(INST_ID_VTPR1)=30.30_JPRB
        ZSWATH_WIDTH(INST_ID_VTPR2)=30.30_JPRB
        ZSWATH_WIDTH(INST_ID_AIRS )=48.95_JPRB
        ZSWATH_WIDTH(INST_ID_SSMI )=51.20_JPRB
        ZSWATH_WIDTH(INST_ID_SSMIS )=72.00_JPRB
        ZSWATH_WIDTH(INST_ID_AMSRE )=61.00_JPRB
        ZSWATH_WIDTH(INST_ID_AMSR2 )=75.00_JPRB
        ZSWATH_WIDTH(INST_ID_TMI )=65.00_JPRB
        ZSWATH_WIDTH(INST_ID_GMI )=70.00_JPRB
        ZSWATH_WIDTH(INST_ID_WINDSAT )=65.00_JPRB
        ZSWATH_WIDTH(:)=ZSWATH_WIDTH(:)*RADIANS

        ZFOV_SPACING(:)=0.0_JPRB
        ZFOV_SPACING(INST_ID_HIRS )=1.800_JPRB
        ZFOV_SPACING(INST_ID_MSU  )=9.474_JPRB
        ZFOV_SPACING(INST_ID_SSU  )=11.429_JPRB
        ZFOV_SPACING(INST_ID_IRAS )=1.800_JPRB
        ZFOV_SPACING(INST_ID_MWTS )=6.900_JPRB
        ZFOV_SPACING(INST_ID_MWTS2)=1.100_JPRB
        ZFOV_SPACING(INST_ID_MWHS )=1.100_JPRB
        ZFOV_SPACING(INST_ID_MWHS2)=1.100_JPRB
        ZFOV_SPACING(INST_ID_MWRI )=0.4393305_JPRB
        ZFOV_SPACING(INST_ID_AMSUA)=3.333333_JPRB
        ZFOV_SPACING(INST_ID_AMSUB)=1.100_JPRB
        ZFOV_SPACING(INST_ID_MHS  )=1.100_JPRB
        ZFOV_SPACING(INST_ID_ATMS )=1.111111_JPRB
        ZFOV_SPACING(INST_ID_SAPHIR)=0.666046_JPRB
        ZFOV_SPACING(INST_ID_VTPR1)=2.754_JPRB
        ZFOV_SPACING(INST_ID_VTPR2)=2.754_JPRB
        ZFOV_SPACING(INST_ID_AIRS )=1.100_JPRB
        ZFOV_SPACING(INST_ID_SSMI )=1.625_JPRB
        ZFOV_SPACING(INST_ID_SSMIS )=2.441_JPRB
        ZFOV_SPACING(INST_ID_AMSRE )=0.625_JPRB
        ZFOV_SPACING(INST_ID_AMSR2 )=0.620_JPRB
        ZFOV_SPACING(INST_ID_TMI )=0.628_JPRB
        ZFOV_SPACING(INST_ID_GMI )=0.633_JPRB
        ZFOV_SPACING(INST_ID_WINDSAT )=1.6456_JPRB
        ZFOV_SPACING(:)=ZFOV_SPACING(:)*RADIANS

        PNVANG(1:KLEN)= -ZSWATH_WIDTH(ISENSOR)+(JFOVOB(1:KLEN)-1)*ZFOV_SPACING(ISENSOR)
        PNVANG(1:KLEN)= PNVANG(1:KLEN)*RDEGREES

      ENDIF

      IF(      ISENSOR /= INST_ID_AMSUA .AND. ISENSOR /= INST_ID_AMSUB &
       & .AND. ISENSOR /= INST_ID_MHS   .AND. ISENSOR /= INST_ID_IASI &
       & .AND. ISENSOR /= INST_ID_CRIS) THEN

        ! Fix for HIRS (by elimination ..?) that computes zenith angle from viewing angle 
        IF( (KSERIES == PLATFORM_ID_NOAA .AND. SATGRP_TABLE(KSATGRP)%RTID < 16) .OR. &
            &  KSERIES == PLATFORM_ID_METOP .OR. KSERIES == PLATFORM_ID_MEGHATR .OR. &
            &  KSERIES == PLATFORM_ID_FY3) THEN  
          DO JOBS = 1,KLEN
            PZEANG(JOBS) = ABS(ASIN(SIN(PNVANG(JOBS)*RADIANS)*ZRATOE))*RDEGREES
          ENDDO
        ENDIF  

        ! This possibility was present in the previous code but probably never used. This
        ! if block can be deleted at cycle 38 if it never gets called.
        IF( KSERIES == PLATFORM_ID_EOS .AND. ISENSOR /= INST_ID_AIRS .AND. ISENSOR /= INST_ID_AMSRE .AND. ISENSOR /= INST_ID_AMSR2) THEN  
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


END SUBROUTINE HSATANG
