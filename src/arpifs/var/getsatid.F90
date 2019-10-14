SUBROUTINE GETSATID(KLEN,KBUFID,KSERIESID,KSATNO)

! ROUTINE.
! --------
!     GETSATID

! PURPOSE.
! --------
!   Routine CALLED BY IFS OBSERVATION SCREENING MODULE SURAD TO RELATE
!   BUFR SATELLITE IDS TO THE RTTOV SERIES/PLATFORM AND SATELLITE ID.
!   NAMELIST INPUT FROM NAMSATS CAN BE USED TO OVERWRITE THE IMPLEMENTED
!   LOOK-UP TABLE FOR SATELLITE IDS, OR TO ALLOW FOR NEW SATELLITES.
!   NOTE THAT THIS ROUTINE ALSO SETS SOME SWITCHES REGARDING THE EMISSIVITY
!   MODEL AND CLOUD CALCULATIONS.

! INPUT.
! ------
!   KLEN    - Length of input arrays
!   KBUFID  - Array of BUFR sat ids in CMA

! OUTPUT
! ---------------------------------------
!   KSERIESID   - Series/platform number as used in RTTOV
!   KSATNO      - Satellite number as used in RTTOV

! AUTHOR.
! -------
! Roger Saunders (Sep 96) 

! MODIFICATIONS.
! --------------
! Tony Mc Jan 2001 add NASA series and sensor AIRS
! Christina Koepken (Oct 2001) Update goes defaults
! Matt Szyndel (Mar 2005) Add MTSAT and FY-2
! Niels Bormann (Feb 2006)  Rewrite, add METOP
! Vincent GUidard (Feb 2009) Add LCO2_DIAG_AIRS
! William Bell (Feb 2009) Add Coriolis-Windsat.
! Qifeng Lu     (Mar 2009)  add FY3A
! Qifeng Lu     (May 2010)  add FY3B
! Alan Geer (Sep 2010) Remove Aqua AMSU-A satid hack; allow all-sky AMSU-A 
! Niels Bormann  (Mar 2011) Add ATMS
! Niels Bormann  (Jul 2011) Simplify: Remove RT-subtype and implicit output
! LF Meunier, P Chambon  (Nov 2013)  Add SAPHIR
! C. Lupu       (Nov 2014) Updates to sensors and platform lists from rttov_consts
! V. Guidard    (Spt 2015) Add HIMAWARI
! J. Letertre-Danczak (Oct 2015) add AHI
! J. Letertre-Danczak (Feb 2016) add MSG4
! F Suzat   (Fev 2016) Add SSMIS F19
! J. Letertre-Danczak (Feb 2016) add MSG4
! V. Guidard(May 2018) Add Meteosat 11
! ----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : NMDI
USE YOMLUN   , ONLY : NULOUT
USE RTTOV_CONST, ONLY : PLATFORM_ID_NOAA, PLATFORM_ID_DMSP, PLATFORM_ID_EOS, PLATFORM_ID_METOP,  &
 & PLATFORM_ID_METEOSAT, PLATFORM_ID_MTSAT, PLATFORM_ID_FY2, PLATFORM_ID_TRMM, PLATFORM_ID_GOES,  &
 & PLATFORM_ID_GMS, PLATFORM_ID_FY3, PLATFORM_ID_CORIOLIS, PLATFORM_ID_JPSS, PLATFORM_ID_GCOMW, &
 & PLATFORM_ID_MEGHATR, PLATFORM_ID_GPM, PLATFORM_ID_HIMAWARI, PLATFORM_ID_METEORM, NPLATFORMS, PLATFORM_NAME
USE SATS_MIX , ONLY : JPMXSATIDS, YLSATID_TABLE, SUSATS

! ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBUFID(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSERIESID(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSATNO(KLEN) 

! Local Variables
! ---------------
INTEGER(KIND=JPIM), DIMENSION(JPMXSATIDS,2) :: ISATIDS
INTEGER(KIND=JPIM) :: JS, JK
INTEGER(KIND=JPIM) :: INSAT    ! Number of all satellites known to this routine
INTEGER(KIND=JPIM) :: ISERIES

CHARACTER(LEN=80)  :: CLOUTPUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------

#include "abor1.intfb.h"

! ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GETSATID',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
!* 1.    Read SATID_TABLE from namelist 
!        for new satellites or to overwrite predefined ones
!-----------------------------------------------------------------------

INSAT=0

CALL SUSATS(KMISS=NMDI)

DO JS = 1, JPMXSATIDS
  IF( COUNT( (/YLSATID_TABLE(JS)%IBUFRID,YLSATID_TABLE(JS)%IRTSERIES,&
   &           YLSATID_TABLE(JS)%IRTID/) == NMDI) > 0 .AND.      &
   &  ANY(   (/YLSATID_TABLE(JS)%IBUFRID,YLSATID_TABLE(JS)%IRTSERIES,&
   &           YLSATID_TABLE(JS)%IRTID/) /= NMDI) )THEN
    WRITE(CLOUTPUT,&
     & '("GETSATID: Missing values in satellite triplet ",3(I3,1x))')&
     & YLSATID_TABLE(JS)%ibufrid,YLSATID_TABLE(JS)%irtseries,YLSATID_TABLE(JS)%irtid
    CALL ABOR1(CLOUTPUT)
  ENDIF
ENDDO
INSAT = COUNT(YLSATID_TABLE(:)%IBUFRID /= NMDI)
IF(INSAT > 0)THEN
  WRITE(NULOUT,'(A)') 'NAMSATS namelist satid specifications:'
  WRITE(NULOUT,'(A)') 'BUFR-satid RTTOV-series RTTOV-satid'
  DO JS = 1, INSAT
    WRITE(NULOUT,'(7x,I3,11x,I2,10x,I2)') YLSATID_TABLE(JS)%ibufrid,&
     &      YLSATID_TABLE(JS)%irtseries, YLSATID_TABLE(JS)%irtid 
  ENDDO
ELSE
  WRITE(NULOUT,*) 'No NAMSATS namelist satid specifications.'
ENDIF


!* 2.    Define all known satellite IDs and provide RTTOV 
!        series/platform & satellite equivalent
!-----------------------------------------------------------------------

DO JS = 1, NPLATFORMS

  ISATIDS = NMDI

  SELECT CASE (PLATFORM_NAME(JS))
    CASE ('noaa')
       ISATIDS( 1,1:2) = (/ 901, 5 /)
       ISATIDS( 2,1:2) = (/ 902, 6 /)
       ISATIDS( 3,1:2) = (/ 903, 7 /)
       ISATIDS( 4,1:2) = (/ 904, 8 /)
       ISATIDS( 5,1:2) = (/ 905, 9 /)
       ISATIDS( 6,1:2) = (/ 906,10 /)
       ISATIDS( 7,1:2) = (/ 907,11 /)
       ISATIDS( 8,1:2) = (/ 908,12 /)
       ISATIDS( 9,1:2) = (/ 909,13 /)
       ISATIDS(10,1:2) = (/ 910,14 /)
       ISATIDS(11,1:2) = (/ 911,15 /)
       ISATIDS(12,1:2) = (/ 201,11 /)
       ISATIDS(13,1:2) = (/ 202,12 /)
       ISATIDS(14,1:2) = (/ 205,14 /)
       ISATIDS(15,1:2) = (/ 206,15 /)
       ISATIDS(16,1:2) = (/ 207,16 /)
       ISATIDS(17,1:2) = (/ 208,17 /)
       ISATIDS(18,1:2) = (/ 209,18 /)
       ISATIDS(19,1:2) = (/ 223,19 /)
       ISATIDS(20,1:2) = (/ 225,20 /)
       ISATIDS(21,1:2) = (/ 226,21 /)
      
       ISERIES = PLATFORM_ID_NOAA

    CASE ('dmsp')
       ISATIDS( 1,1:2) = (/ 240,   7 /)
       ISATIDS( 2,1:2) = (/ 241,   8 /)
       ISATIDS( 3,1:2) = (/ 242,   9 /)
       ISATIDS( 4,1:2) = (/ 243,  10 /)
       ISATIDS( 5,1:2) = (/ 244,  11 /)
       ISATIDS( 6,1:2) = (/ 245,  12 /)
       ISATIDS( 7,1:2) = (/ 246,  13 /)
       ISATIDS( 8,1:2) = (/ 247,  14 /)
       ISATIDS( 9,1:2) = (/ 248,  15 /)
       ISATIDS(10,1:2) = (/ 249,  16 /)   
       ISATIDS(11,1:2) = (/ 285,  17 /)   
       ISATIDS(12,1:2) = (/ 286,  18 /)
       ISATIDS(13,1:2) = (/ 287,  19 /)
  

       ISERIES = PLATFORM_ID_DMSP

    CASE ('meteosat')
       ISATIDS( 1,1:2) = (/ 59, 2 /)   ! METEOSAT-2 ... METEOSAT-7
       ISATIDS( 2,1:2) = (/ 50, 3 /)
       ISATIDS( 3,1:2) = (/ 51, 4 /)
       ISATIDS( 4,1:2) = (/ 52, 5 /)
       ISATIDS( 5,1:2) = (/ 53, 6 /)
       ISATIDS( 6,1:2) = (/ 54, 7 /)
       ISATIDS( 7,1:2) = (/ 71, 8 /)   ! MSG-1 (pre operational status)
       ISATIDS( 8,1:2) = (/ 55, 8 /)   ! MSG-1 (operational status)
       ISATIDS( 9,1:2) = (/ 72, 9 /)   ! MSG-2 (pre operational status)
       ISATIDS(10,1:2) = (/ 56, 9 /)   ! MSG-2 (operational status)
       ISATIDS(11,1:2) = (/ 73, 10 /)   ! MSG-3 (pre operational status)
       ISATIDS(12,1:2) = (/ 57, 10 /)   ! MSG-3 (operational status)
<<<<<<< HEAD
       ISATIDS(13,1:2) = (/ 70, 11 /)   ! MSG-4 Meteosat-11
=======
       ISATIDS(13,1:2) = (/ 70, 11 /)   ! MSG-4 (operational status)
>>>>>>> mf-CY46T1_bf.02

       ISERIES = PLATFORM_ID_METEOSAT

    CASE ('goes')
       ISATIDS( 1,1:2) = (/ 252, 8 /)
       ISATIDS( 2,1:2) = (/ 253, 9 /)
       ISATIDS( 3,1:2) = (/ 254,10 /)
       ISATIDS( 4,1:2) = (/ 255,11 /)
       ISATIDS( 5,1:2) = (/ 256,12 /)
       ISATIDS( 6,1:2) = (/ 257,13 /)
       ISATIDS( 7,1:2) = (/ 258,14 /)
       ISATIDS( 8,1:2) = (/ 259,15 /)
       ISATIDS( 9,1:2) = (/ 270,16 /)
       ISATIDS(10,1:2) = (/ 271,17 /)
       ISATIDS(11,1:2) = (/ 272,18 /)
       ISATIDS(12,1:2) = (/ 273,19 /)

       ISERIES = PLATFORM_ID_GOES

    CASE ('gms')
       ISATIDS( 1,1:2) = (/ 105, 1 /)
       ISATIDS( 2,1:2) = (/ 106, 2 /)

       ISERIES = PLATFORM_ID_GMS

    CASE ('fy2')
       ISATIDS( 1,1:2) = (/ 513, 3 /) 

       ISERIES = PLATFORM_ID_FY2

    CASE ('fy3')
       ISATIDS( 1,1:2) = (/ 520, 1 /)
       ISATIDS( 2,1:2) = (/ 521, 2 /)
       ISATIDS( 3,1:2) = (/ 522, 3 /)
       ISATIDS( 4,1:2) = (/ 523, 4 /)

       ISERIES = PLATFORM_ID_FY3

    CASE ('trmm')
       ISATIDS( 1,1:2) = (/ 282, 1 /) 

       ISERIES = PLATFORM_ID_TRMM
       
    CASE ('ers')
    CASE ('eos')
       ISATIDS( 1,1:2) = (/783, 1 /)   ! Terra
       ISATIDS( 1,1:2) = (/784, 2 /)   ! Aqua
       ISATIDS( 2,1:2) = (/222, 2 /)

       ISERIES = PLATFORM_ID_EOS

    CASE ('metop')
       ISATIDS( 1,1:2) = (/  3, 1 /)  !!  METOP-B  
       ISATIDS( 2,1:2) = (/  4, 2 /)  !!  METOP-A (thanks to EUMETSAT's wisdom)
       ISATIDS( 3,1:2) = (/  5, 3 /)  !!  METOP-C

       ISERIES = PLATFORM_ID_METOP
  
    CASE ('envisat')
       
    CASE ('fy1')
    CASE ('adeos')
    CASE ('mtsat')
       ISATIDS( 1,1:2) = (/ 171, 1 /)
       ISATIDS( 2,1:2) = (/ 172, 2 /)

       ISERIES = PLATFORM_ID_MTSAT

    CASE ('himawari')
       ISATIDS( 1,1:2) = (/ 173, 8 /)

       ISERIES = PLATFORM_ID_HIMAWARI

    CASE ('coriolis')
    
       ISATIDS( 1,1:2) = (/ 283,   1 /)
              
       ISERIES = PLATFORM_ID_CORIOLIS
    
    CASE ('jpss')

       ISATIDS( 1,1:2) = (/ 224, 0 /)  !! NPP  

       ISERIES = PLATFORM_ID_JPSS

    CASE ('meghatr')

       ISATIDS( 1,1:2) = (/ 440, 1 /)

       ISERIES = PLATFORM_ID_MEGHATR
    
    CASE ('meteor-m')

       ISATIDS( 1,1:2) = (/ 320, 2 /)

       ISERIES = PLATFORM_ID_METEORM


    CASE ('gcom-w')

       ISATIDS( 1,1:2) = (/ 122, 1 /)  !! GCOM-W1

       ISERIES = PLATFORM_ID_GCOMW

    CASE ('gpm')

       ISATIDS( 1,1:2) = (/ 288, 1 /)  !! GPM Core

       ISERIES = PLATFORM_ID_GPM

  END SELECT

  DO JK = 1, JPMXSATIDS
    IF( ISATIDS(JK,1) == NMDI ) CYCLE
    IF( INSAT > 0 )THEN
      IF(ANY(YLSATID_TABLE(1:INSAT)%IBUFRID    == ISATIDS(JK,1) .AND. &
       &     YLSATID_TABLE(1:INSAT)%IRTSERIES == ISERIES )) CYCLE
    ENDIF
    INSAT = INSAT + 1
    IF(INSAT > JPMXSATIDS) CALL ABOR1('JPMXSATIDS too small')
    YLSATID_TABLE(INSAT)%IRTSERIES = ISERIES
    YLSATID_TABLE(INSAT)%IBUFRID   = ISATIDS(JK,1)
    YLSATID_TABLE(INSAT)%IRTID     = ISATIDS(JK,2)
  ENDDO

ENDDO

WRITE(NULOUT,'(A)') 'GETSATID: Known satellites with RT:'
WRITE(NULOUT,'(A)') 'BUFR-satid RTTOV-series Name    RTTOV-satid'
DO JS = 1, INSAT
  WRITE(NULOUT,'(7x,I3,11x,I2,1x,A,9x,I2)') YLSATID_TABLE(JS)%ibufrid,    &
   &      YLSATID_TABLE(JS)%irtseries, PLATFORM_NAME(YLSATID_TABLE(JS)%irtseries), &
   &      YLSATID_TABLE(JS)%irtid 
ENDDO


!* 3. Relate recognised satellite IDs to RTTOV platform/satellite
!-----------------------------------------------------------------------

KSERIESID = -9
KSATNO = -9

DO JK = 1, KLEN

  IF(KBUFID(JK) == -9) CYCLE

  DO JS = 1, INSAT
    IF(KBUFID(JK) == YLSATID_TABLE(JS)%IBUFRID)THEN
      KSERIESID(JK) = YLSATID_TABLE(JS)%IRTSERIES
      KSATNO(JK)    = YLSATID_TABLE(JS)%IRTID
      EXIT
    ENDIF
  ENDDO

ENDDO

! ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GETSATID',1,ZHOOK_HANDLE)
END SUBROUTINE GETSATID
