      SUBROUTINE GETSATID(KOBFNUM,KMDI,KBUFID,KBUFOB,KBUFTYP)

! ROUTINE.
! --------
!     GETSATID

! PURPOSE.
! --------
!   ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE SURAD TO FIND 
!   SAT SERIES, IDS AND SUBTYPES IN CMA AND RETURN BUFR IDS AND SUBTYPES 
!   FOUND TOGETHER WITH NORMAL SAT IDS AND SUBTYPES FOR ALL SATELLITES TYPE. 
!   CURRENTLY NOAA-n, DMSP, METEOSAT, GOES AND GMS ARE ALLOWED FOR IN CODE.
!   WHEN A NEW SATELLITE IS LAUNCHED THE NAMELIST FILES:
!   NAMTOVS, NAMDMSP, NAMMETEOSAT, NAMGOES, NAMGOES HAVE TO BE UPDATED.

! INTERFACE.
! ----------
!     CALL GETSATID(KOBFNUM,KBUFID,KBUFOB,KBUFTYP)

! INPUT.
! ------
!   KOBFNUM - Number of time slots in CMA 
!   KMDI    - Flag for missing data
!   KBUFID  - Array of BUFR sat ids in CMA
!   KBUFOB  - Array of number of observations for each satellite
!   KBUFTYP - Satellite data type (1=sounder; 2=imager)

! VARIABLES DECLARED IN YOMTVRAD - OUTPUT
! ---------------------------------------
!
!   MSATDIM     - MAX. NUMBER OF SATID'S FOUND PER SERIES
!   MSUBDIM     - MAX. NUMBER OF SUBTYPE'S FOUND PER SERIES
!   MIDDIM      - MAX VALUE OF ISAT IN CMA
!   MNSERIES    - NUMBER OF SATELLITE SERIES
!   MNSATID     - NUMBER OF SATELLITES TO PROCESS FOR EACH SERIES
!   MNSUBTYPE   - NUMBER OF SUBTYPES FOR EACH SERIES
!   MKSERIES    - ARRAY OF SERIES NUMBERS
!   MKSATID     - ARRAY OF SAT IDs (E.G. 14 FOR NOAA-14) FOR EACH SERIES
!   MKSUBTYPE   - ARRAY OF SUBTYPE (E.G. 1  FOR TOVS) FOR EACH SERIES
!   MBSATID     - ARRAY OF BUFR SAT IDs (E.G. 14 FOR NOAA-14) FOR EACH SERIES
!   MBSUBTYPE   - ARRAY OF BUFR SUBTYPE (E.G. 1  FOR TOVS) FOR EACH SERIES
!   MID_LIST    - ARRAY OF ISERIES, JISATID, ISUBTYPE ASSOCIATED WITH
!                EACH RTTOV ID/AREA NO 

! AUTHOR.
! -------
! Roger Saunders (Sep 96) ! Rose Munro (Nov 97) Modified to accomodate multiple satellite series,
!                     id's and subtypes
! Rose Munro (Jan 98) DOCTORIZE'd 
! ----------------------------------------------------------------------

! Modules
! -------

      USE YOMLUN   , ONLY : NULOUT    ,NULNAM
      USE YOMTVRAD , ONLY : MSATDIM   ,MSUBDIM   ,MIDDIM    ,
     &                      MNSERIES  ,MNSATID   ,MNSUBTYPE ,
     &                      MKSERIES  ,MKSATID   ,MKSUBTYPE , 
     &                      MBSATID   ,MBSUBTYPE ,JPSATID  ,
     &                      MID_LIST

      USE YOMDIMO  , ONLY : NMXAREA

      IMPLICIT NONE

#include "namtovs.h"
#include "namdmsp.h"
#include "nammeteosat.h"
#include "namgoes.h"
#include "namgms.h"

! Input and output variables
! --------------------------

      INTEGER, INTENT(IN)  :: KOBFNUM
      INTEGER, INTENT(IN)  :: KMDI
      INTEGER, INTENT(IN)  :: KBUFID(JPSATID,KOBFNUM)
      INTEGER, INTENT(IN)  :: KBUFOB(JPSATID,KOBFNUM)
      INTEGER, INTENT(IN)  :: KBUFTYP(JPSATID,KOBFNUM)

! Parameter statements
! --------------------

      INTEGER, PARAMETER :: JPNNOAA_SATIDS = 15, JPNNOAA_SUBTYPES = 3
      INTEGER, PARAMETER :: JPNDMSP_SATIDS =  4, JPNDMSP_SUBTYPES = 1
      INTEGER, PARAMETER :: JPNMETO_SATIDS =  2, JPNMETO_SUBTYPES = 1
      INTEGER, PARAMETER :: JPNGOES_SATIDS =  2, JPNGOES_SUBTYPES = 1
      INTEGER, PARAMETER :: JPNGMS_SATIDS  =  1, JPNGMS_SUBTYPES  = 1

      INTEGER, PARAMETER :: JPMAXSERIES  = 5   ! Maximum values of above
      INTEGER, PARAMETER :: JPMAXSATID   = 15
      INTEGER, PARAMETER :: JPMAXSUBTYPE = 3

! Namelists
! ---------

      INTEGER :: ISATTV(JPNNOAA_SATIDS,2)
      INTEGER :: ISATDM(JPNDMSP_SATIDS,2)
      INTEGER :: ISATME(JPNMETO_SATIDS,2)
      INTEGER :: ISATGO(JPNGOES_SATIDS,2)
      INTEGER :: ISATGM(JPNGMS_SATIDS,2)

      INTEGER :: ISUBTV(JPNNOAA_SUBTYPES,2)
      INTEGER :: ISUBDM(JPNDMSP_SUBTYPES,2)
      INTEGER :: ISUBME(JPNMETO_SUBTYPES,2)
      INTEGER :: ISUBGO(JPNGOES_SUBTYPES,2)
      INTEGER :: ISUBGM(JPNGMS_SUBTYPES,2)

! Local Variables
! ---------------

      INTEGER :: ITMP_NSATID(JPMAXSERIES)
      INTEGER :: ITMP_NSUBTYPE(JPMAXSERIES)
      INTEGER :: ITMP_KSERIES(JPMAXSERIES) 
      INTEGER :: ITMP_KSATID(JPMAXSERIES,JPMAXSATID) 
      INTEGER :: ITMP_BSATID(JPMAXSERIES,JPMAXSATID) 
      INTEGER :: ITMP_KSUBTYPE(JPMAXSERIES,JPMAXSUBTYPE)
      INTEGER :: ITMP_BSUBTYPE(JPMAXSERIES,JPMAXSUBTYPE)

      INTEGER, ALLOCATABLE, DIMENSION(:) :: 
     &  IBUFR_SATIDS, IRTTOV_SATIDS, 
     &  IBUFR_SUBTYPES, IRTTOV_SUBTYPES
      LOGICAL, ALLOCATABLE, DIMENSION(:) :: 
     &  LLSATIDS_FOUND, LLSUBTYPES_FOUND

      INTEGER :: ISATID_FOUND, ISUBTYPE_FOUND
      INTEGER :: JISERIES, JISATID, JISUBTYPE, ISAT, ICOEF
      INTEGER :: J, JS, JT

!-----------------------------------------------------------------------
!*       1. FIRST GET NOAA ids
!-----------------------------------------------------------------------
!..initialise arrays ISATTV and ISUBTV, Set defaults for NAMTOVS

      ISATTV(:,:) = 0
      ISUBTV(:,:) = 0

      ISATTV( 1,1:2) = (/ 901, 5 /)
      ISATTV( 2,1:2) = (/ 902, 6 /)
      ISATTV( 3,1:2) = (/ 903, 7 /)
      ISATTV( 4,1:2) = (/ 904, 8 /)
      ISATTV( 5,1:2) = (/ 905, 9 /)
      ISATTV( 6,1:2) = (/ 906,10 /)
      ISATTV( 7,1:2) = (/ 907,11 /)
      ISATTV( 8,1:2) = (/ 908,12 /)
      ISATTV( 9,1:2) = (/ 909,13 /)
      ISATTV(10,1:2) = (/ 910,14 /)
      ISATTV(11,1:2) = (/ 911,15 /)
      ISATTV(12,1:2) = (/ 208,10 /)
      ISATTV(13,1:2) = (/ 201,11 /)
      ISATTV(14,1:2) = (/ 202,12 /)
      ISATTV(15,1:2) = (/ 206,14 /)

      ISUBTV(1,1:2)  = (/ 1,1 /)
      ISUBTV(2,1:2)  = (/ 2,2 /)
      ISUBTV(3,1:2)  = (/ 3,3 /)

      CALL POSNAM(NULNAM,'NAMTOVS')
      READ(NULNAM,NAMTOVS)
      WRITE(NULOUT,NAMTOVS)

! Allocate temporary arrays

      ALLOCATE(IBUFR_SATIDS(JPNNOAA_SATIDS))
      ALLOCATE(IRTTOV_SATIDS(JPNNOAA_SATIDS))
      ALLOCATE(IBUFR_SUBTYPES(JPNNOAA_SUBTYPES))
      ALLOCATE(IRTTOV_SUBTYPES(JPNNOAA_SUBTYPES))
      ALLOCATE(LLSATIDS_FOUND(JPNNOAA_SATIDS))
      ALLOCATE(LLSUBTYPES_FOUND(JPNNOAA_SUBTYPES))

      IBUFR_SATIDS    = ISATTV(1:JPNNOAA_SATIDS,1) 
      IRTTOV_SATIDS   = ISATTV(1:JPNNOAA_SATIDS,2)
      IBUFR_SUBTYPES  = ISUBTV(1:JPNNOAA_SUBTYPES,1)
      IRTTOV_SUBTYPES = ISUBTV(1:JPNNOAA_SUBTYPES,2)

      LLSATIDS_FOUND   = .FALSE.
      LLSUBTYPES_FOUND = .FALSE.

      ISATID_FOUND   = 0
      ISUBTYPE_FOUND = 0

! Search for satellite id's and subtype in the CMA
! Assign logical arrays to indicate the position in ISATTV and ISUBTV of the 
! required satellite id's and subtypes.

      JISERIES  = 0

      DO JT=1,KOBFNUM    
        DO JS=1,JPSATID
          IF (KBUFOB(JS,JT) /= KMDI ) THEN
          LLSATIDS_FOUND   = 
     &    LLSATIDS_FOUND   .OR. (IBUFR_SATIDS   == KBUFID(JS,JT))
          LLSUBTYPES_FOUND = 
     &    LLSUBTYPES_FOUND .OR. (IBUFR_SUBTYPES == KBUFTYP(JS,JT))
          END IF
        ENDDO  
      ENDDO
      
      DO J = 2, 3
        LLSUBTYPES_FOUND(J) = .TRUE.               ! Assign RTTOV indicator and other 
      ENDDO                                        ! instrument types until they can 
                                                   ! be identified in the DDR2 header

      JISERIES = JISERIES + 1                      ! Increment the series indicator 
      DO J=1,JPNNOAA_SATIDS
        IF (LLSATIDS_FOUND(J)) THEN
          ISATID_FOUND = ISATID_FOUND + 1
          ITMP_KSATID(JISERIES,ISATID_FOUND) = IRTTOV_SATIDS(J)  ! Pack required satellite id's
          ITMP_BSATID(JISERIES,ISATID_FOUND) = IBUFR_SATIDS(J)   ! Pack required satellite id's
          WRITE(NULOUT,1011)IBUFR_SATIDS(J),IRTTOV_SATIDS(J)
        END IF
      END DO
 1011 FORMAT(' GETSATID: NOAA ID FOUND, ',I3,'= NOAA-',I2)
                   
      IF (ISATID_FOUND /= 0) THEN                  ! If some satid's have been found ...
        ITMP_KSERIES(JISERIES) = 1                 ! put NOAA series first in the list,
        ITMP_NSATID(JISERIES)  = ISATID_FOUND      ! assign number of satid's found and  
        DO J=1,JPNNOAA_SUBTYPES                    ! load subtypes found.
          IF (LLSUBTYPES_FOUND(J)) THEN
            ISUBTYPE_FOUND = ISUBTYPE_FOUND + 1
            ITMP_KSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IRTTOV_SUBTYPES(J)
            ITMP_BSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IBUFR_SUBTYPES(J)
            WRITE(NULOUT,1012)IBUFR_SUBTYPES(J),IRTTOV_SUBTYPES(J)
          END IF
        END DO
1012    FORMAT(' GETSATID: NOAA SUBTYPE FOUND, ',I3,'= SUBTYPE-',I2)

        IF (ISUBTYPE_FOUND == 0) THEN               ! Stop if no subtypes found
          CALL ABOR1('GETSATID: NOAA SATIDS FOUND, SUBTYPES NOT FOUND') 
        ELSE
          ITMP_NSUBTYPE(JISERIES) = ISUBTYPE_FOUND  ! Assign number of subtypes found.
        END IF

      ELSE
        JISERIES = JISERIES - 1                     ! If no NOAA satid's found then 
      END IF                                        ! reset the series counter

! Deallocate temporary arrays

      DEALLOCATE(IBUFR_SATIDS,IRTTOV_SATIDS,
     & IBUFR_SUBTYPES,IRTTOV_SUBTYPES,
     & LLSATIDS_FOUND,LLSUBTYPES_FOUND)

!-----------------------------------------------------------------------
!*       2. NEXT GET DMSP ids
!-----------------------------------------------------------------------
!..initialise arrays ISATDM and ISUBDM, Set defaults for NAMDMSP

      ISATDM(:,:) = 0
      ISUBDM(:,:) = 0

      ISATDM( 1,1:2) = (/ 243,243 /)
      ISATDM( 2,1:2) = (/ 244,244 /)
      ISATDM( 3,1:2) = (/ 246,246 /)
      ISATDM( 4,1:2) = (/ 247,247 /)

      ISUBDM(1,1:2)  = (/ 1,1 /)

      CALL POSNAM(NULNAM,'NAMDMSP')
      READ(NULNAM,NAMDMSP)
      WRITE(NULOUT,NAMDMSP)

! Allocate temporary arrays

      ALLOCATE(IBUFR_SATIDS(JPNDMSP_SATIDS))
      ALLOCATE(IRTTOV_SATIDS(JPNDMSP_SATIDS))
      ALLOCATE(IBUFR_SUBTYPES(JPNDMSP_SUBTYPES))
      ALLOCATE(IRTTOV_SUBTYPES(JPNDMSP_SUBTYPES))
      ALLOCATE(LLSATIDS_FOUND(JPNDMSP_SATIDS))
      ALLOCATE(LLSUBTYPES_FOUND(JPNDMSP_SUBTYPES))

      IBUFR_SATIDS    = ISATDM(1:JPNDMSP_SATIDS,1) 
      IRTTOV_SATIDS   = ISATDM(1:JPNDMSP_SATIDS,2)
      IBUFR_SUBTYPES  = ISUBDM(1:JPNDMSP_SUBTYPES,1)
      IRTTOV_SUBTYPES = ISUBDM(1:JPNDMSP_SUBTYPES,2)
      LLSATIDS_FOUND   = .FALSE.
      LLSUBTYPES_FOUND = .FALSE.

      ISATID_FOUND   = 0
      ISUBTYPE_FOUND = 0

! Search for satellite id's and subtype in the CMA
! Assign logical arrays to indicate the position in ISATDM and ISUBDM of the 
! required satellite id's and subtypes.

      DO JT=1,KOBFNUM    
        DO JS=1,JPSATID
          IF (KBUFOB(JS,JT) /= KMDI ) THEN
          LLSATIDS_FOUND   = 
     &    LLSATIDS_FOUND   .OR. (IBUFR_SATIDS   == KBUFID(JS,JT))
          LLSUBTYPES_FOUND = 
     &    LLSUBTYPES_FOUND .OR. (IBUFR_SUBTYPES == KBUFTYP(JS,JT))
          END IF
        ENDDO  
      ENDDO

      JISERIES = JISERIES + 1                      ! Increment the series indicator 
      DO J=1,JPNDMSP_SATIDS
        IF (LLSATIDS_FOUND(J)) THEN
          ISATID_FOUND = ISATID_FOUND + 1
          ITMP_KSATID(JISERIES,ISATID_FOUND) = IRTTOV_SATIDS(J)  ! Pack required satellite id's
          ITMP_BSATID(JISERIES,ISATID_FOUND) = IBUFR_SATIDS(J)   ! Pack required satellite id's
          WRITE(NULOUT,1013)IBUFR_SATIDS(J),IRTTOV_SATIDS(J)
        END IF
      END DO
 1013 FORMAT(' GETSATID: DMSP ID FOUND, ',I3,'= DMSP-',I2)
                   
      IF (ISATID_FOUND /= 0) THEN                  ! If some satid's have been found ...
        ITMP_KSERIES(JISERIES) = 2                 ! put DMSP series next in the list,
        ITMP_NSATID(JISERIES)  = ISATID_FOUND      ! assign number of satid's found and  

        DO J=1,JPNDMSP_SUBTYPES                    ! load subtypes found.
          IF (LLSUBTYPES_FOUND(J)) THEN
            ISUBTYPE_FOUND = ISUBTYPE_FOUND + 1
            ITMP_KSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IRTTOV_SUBTYPES(J)
            ITMP_BSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IBUFR_SUBTYPES(J)
            WRITE(NULOUT,1014)IBUFR_SUBTYPES(J),IRTTOV_SUBTYPES(J)
          END IF
        END DO
 1014   FORMAT(' GETSATID: DMSP SUBTYPE FOUND, ',I3,'= SUBTYPE-',I2)

        IF (ISUBTYPE_FOUND == 0) THEN               ! Stop if no subtypes found
          CALL ABOR1('GETSATID: DMSP SATIDS FOUND, SUBTYPES NOT FOUND') 
        ELSE
          ITMP_NSUBTYPE(JISERIES) = ISUBTYPE_FOUND  ! Assign number of subtypes found.
        END IF

      ELSE
        JISERIES = JISERIES - 1                     ! If no DMSP satid's found then 
      END IF                                        ! reset the series counter

! Deallocate temporary arrays

      DEALLOCATE(IBUFR_SATIDS,IRTTOV_SATIDS,
     & IBUFR_SUBTYPES,IRTTOV_SUBTYPES,
     & LLSATIDS_FOUND,LLSUBTYPES_FOUND)

!-----------------------------------------------------------------------
!*       3. NEXT GET METOSAT ids
!-----------------------------------------------------------------------
!..initialise arrays ISATME and ISUBME, Set defaults for NAMDMSP

      ISATME(:,:) = 0
      ISUBME(:,:) = 0

      ISATME( 1,1:2) = (/ 52, 5 /)
      ISATME( 2,1:2) = (/ 53, 6 /)

      ISUBME(1,1:2)  = (/ 1,1 /)

      CALL POSNAM(NULNAM,'NAMMETEOSAT')
      READ(NULNAM,NAMMETEOSAT)
      WRITE(NULOUT,NAMMETEOSAT)

! Allocate temporary arrays

      ALLOCATE(IBUFR_SATIDS(JPNMETO_SATIDS))
      ALLOCATE(IRTTOV_SATIDS(JPNMETO_SATIDS))
      ALLOCATE(IBUFR_SUBTYPES(JPNMETO_SUBTYPES))
      ALLOCATE(IRTTOV_SUBTYPES(JPNMETO_SUBTYPES))
      ALLOCATE(LLSATIDS_FOUND(JPNMETO_SATIDS))
      ALLOCATE(LLSUBTYPES_FOUND(JPNMETO_SUBTYPES))

      IBUFR_SATIDS    = ISATME(1:JPNMETO_SATIDS,1) 
      IRTTOV_SATIDS   = ISATME(1:JPNMETO_SATIDS,2)
      IBUFR_SUBTYPES  = ISUBME(1:JPNMETO_SUBTYPES,1)
      IRTTOV_SUBTYPES = ISUBME(1:JPNMETO_SUBTYPES,2)
      LLSATIDS_FOUND   = .FALSE.
      LLSUBTYPES_FOUND = .FALSE.

      ISATID_FOUND   = 0
      ISUBTYPE_FOUND = 0

! Search for satellite id's and subtype in the CMA
! Assign logical arrays to indicate the position in ISATME and ISUBME of the 
! required satellite id's and subtypes.

      DO JT=1,KOBFNUM    
        DO JS=1,JPSATID
          IF (KBUFOB(JS,JT) /= KMDI ) THEN
          LLSATIDS_FOUND   = 
     &    LLSATIDS_FOUND   .OR. (IBUFR_SATIDS   == KBUFID(JS,JT))
          LLSUBTYPES_FOUND = 
     &    LLSUBTYPES_FOUND .OR. (IBUFR_SUBTYPES == KBUFTYP(JS,JT))
          END IF
        ENDDO  
      ENDDO

      JISERIES = JISERIES + 1                      ! Increment the series indicator 
      DO J=1,JPNMETO_SATIDS
        IF (LLSATIDS_FOUND(J)) THEN
          ISATID_FOUND = ISATID_FOUND + 1
          ITMP_KSATID(JISERIES,ISATID_FOUND) = IRTTOV_SATIDS(J)  ! Pack required satellite id's
          ITMP_BSATID(JISERIES,ISATID_FOUND) = IBUFR_SATIDS(J)   ! Pack required satellite id's
          WRITE(NULOUT,1015)IBUFR_SATIDS(J),IRTTOV_SATIDS(J)
        END IF
      END DO
 1015 FORMAT(' GETSATID: METEOSAT ID FOUND, ',I3,'= METEOSAT-',I2)
                   
      IF (ISATID_FOUND /= 0) THEN                  ! If some satid's have been found ...
        ITMP_KSERIES(JISERIES) = 3                 ! put METO series next in the list,
        ITMP_NSATID(JISERIES)  = ISATID_FOUND      ! assign number of satid's found and  

        DO J=1,JPNMETO_SUBTYPES                    ! load subtypes found.
          IF (LLSUBTYPES_FOUND(J)) THEN
            ISUBTYPE_FOUND = ISUBTYPE_FOUND + 1
            ITMP_KSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IRTTOV_SUBTYPES(J)
            ITMP_BSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IBUFR_SUBTYPES(J)
            WRITE(NULOUT,1016)IBUFR_SUBTYPES(J),IRTTOV_SUBTYPES(J)
          END IF
        END DO
 1016   FORMAT(' GETSATID: METEOSAT SUBTYPE FOUND, ',I3,'= SUBTYPE-',I2)

        IF (ISUBTYPE_FOUND == 0) THEN               ! Stop if no subtypes found
          CALL ABOR1
     &    ('GETSATID: METEOSAT SATIDS FOUND, SUBTYPES NOT FOUND') 
        ELSE
          ITMP_NSUBTYPE(JISERIES) = ISUBTYPE_FOUND  ! Assign number of subtypes found.
        END IF

      ELSE
        JISERIES = JISERIES - 1                     ! If no METO satid's found then 
      END IF                                        ! reset the series counter

! Deallocate temporary arrays

      DEALLOCATE(IBUFR_SATIDS,IRTTOV_SATIDS,
     & IBUFR_SUBTYPES,IRTTOV_SUBTYPES,
     & LLSATIDS_FOUND,LLSUBTYPES_FOUND)

!-----------------------------------------------------------------------
!*       4. NEXT GET GOES ids
!-----------------------------------------------------------------------
!..initialise arrays ISATGO and ISUBGO, Set defaults for NAMGOES

      ISATGO(:,:) = 0
      ISUBGO(:,:) = 0

      ISATGO( 1,1:2) = (/ 263, 8 /)
      ISATGO( 2,1:2) = (/ 264, 9 /)

      ISUBGO(1,1:2)  = (1,1)

      CALL POSNAM(NULNAM,'NAMGOES')
      READ(NULNAM,NAMGOES)
      WRITE(NULOUT,NAMGOES)

! Allocate temporary arrays

      ALLOCATE(IBUFR_SATIDS(JPNGOES_SATIDS))
      ALLOCATE(IRTTOV_SATIDS(JPNGOES_SATIDS))
      ALLOCATE(IBUFR_SUBTYPES(JPNGOES_SUBTYPES))
      ALLOCATE(IRTTOV_SUBTYPES(JPNGOES_SUBTYPES))
      ALLOCATE(LLSATIDS_FOUND(JPNGOES_SATIDS))
      ALLOCATE(LLSUBTYPES_FOUND(JPNGOES_SUBTYPES))

      IBUFR_SATIDS    = ISATGO(1:JPNGOES_SATIDS,1) 
      IRTTOV_SATIDS   = ISATGO(1:JPNGOES_SATIDS,2)
      IBUFR_SUBTYPES  = ISUBGO(1:JPNGOES_SUBTYPES,1)
      IRTTOV_SUBTYPES = ISUBGO(1:JPNGOES_SUBTYPES,2)
      LLSATIDS_FOUND   = .FALSE.
      LLSUBTYPES_FOUND = .FALSE.

      ISATID_FOUND   = 0
      ISUBTYPE_FOUND = 0

! Search for satellite id's and subtype in the CMA
! Assign logical arrays to indicate the position in ISATGO and ISUBGO of the 
! required satellite id's and subtypes.

      DO JT=1,KOBFNUM    
        DO JS=1,JPSATID
          IF (KBUFOB(JS,JT) /= KMDI ) THEN
          LLSATIDS_FOUND   = 
     &    LLSATIDS_FOUND   .OR. (IBUFR_SATIDS   == KBUFID(JS,JT))
          LLSUBTYPES_FOUND = 
     &    LLSUBTYPES_FOUND .OR. (IBUFR_SUBTYPES == KBUFTYP(JS,JT))
          END IF
        ENDDO  
      ENDDO

      JISERIES = JISERIES + 1                      ! Increment the series indicator 
      DO J=1,JPNGOES_SATIDS
        IF (LLSATIDS_FOUND(J)) THEN
          ISATID_FOUND = ISATID_FOUND + 1
          ITMP_KSATID(JISERIES,ISATID_FOUND) = IRTTOV_SATIDS(J)  ! Pack required satellite id's
          ITMP_BSATID(JISERIES,ISATID_FOUND) = IBUFR_SATIDS(J)   ! Pack required satellite id's
          WRITE(NULOUT,1017)IBUFR_SATIDS(J),IRTTOV_SATIDS(J)
        END IF
      END DO
 1017 FORMAT(' GETSATID: GOES ID FOUND, ',I3,'= GOES-',I2)
                   
      IF (ISATID_FOUND /= 0) THEN                  ! If some satid's have been found ...
        ITMP_KSERIES(JISERIES) = 4                 ! put GOES series next in the list,
        ITMP_NSATID(JISERIES)  = ISATID_FOUND      ! assign number of satid's found and  

        DO J=1,JPNGOES_SUBTYPES                    ! load subtypes found.
          IF (LLSUBTYPES_FOUND(J)) THEN
            ISUBTYPE_FOUND = ISUBTYPE_FOUND + 1
            ITMP_KSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IRTTOV_SUBTYPES(J)
            ITMP_BSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IBUFR_SUBTYPES(J)
            WRITE(NULOUT,1018)IBUFR_SUBTYPES(J),IRTTOV_SUBTYPES(J)
          END IF
        END DO
 1018   FORMAT(' GETSATID: GOES SUBTYPE FOUND, ',I3,'= SUBTYPE-',I2)

        IF (ISUBTYPE_FOUND == 0) THEN               ! Stop if no subtypes found
          CALL ABOR1('GETSATID: GOES SATIDS FOUND, SUBTYPES NOT FOUND') 
        ELSE
          ITMP_NSUBTYPE(JISERIES) = ISUBTYPE_FOUND  ! Assign number of subtypes found.
        END IF

      ELSE
        JISERIES = JISERIES - 1                    ! If no GOES satid's found then 
      END IF                                       ! reset the series counter

! Deallocate temporary arrays

      DEALLOCATE(IBUFR_SATIDS,IRTTOV_SATIDS,
     & IBUFR_SUBTYPES,IRTTOV_SUBTYPES,
     & LLSATIDS_FOUND,LLSUBTYPES_FOUND)

!-----------------------------------------------------------------------
!*       5. NEXT GET GMS ids
!-----------------------------------------------------------------------
!..initialise arrays ISATGM and ISUBGM, Set defaults for NAMGMS

      ISATGM(:,:) = 0
      ISUBGM(:,:) = 0

      ISATGM( 1,1:2) = (/ 105, 1 /)
      ISATGM( 2,1:2) = (/ 106, 2 /)

      ISUBGM(1,1:2)  = (/ 1,1 /)

      CALL POSNAM(NULNAM,'NAMGMS')
      READ(NULNAM,NAMGMS)
      WRITE(NULOUT,NAMGMS)

! Allocate temporary arrays

      ALLOCATE(IBUFR_SATIDS(JPNGMS_SATIDS))
      ALLOCATE(IRTTOV_SATIDS(JPNGMS_SATIDS))
      ALLOCATE(IBUFR_SUBTYPES(JPNGMS_SUBTYPES))
      ALLOCATE(IRTTOV_SUBTYPES(JPNGMS_SUBTYPES))
      ALLOCATE(LLSATIDS_FOUND(JPNGMS_SATIDS))
      ALLOCATE(LLSUBTYPES_FOUND(JPNGMS_SUBTYPES))

      IBUFR_SATIDS    = ISATGM(1:JPNGMS_SATIDS,1) 
      IRTTOV_SATIDS   = ISATGM(1:JPNGMS_SATIDS,2)
      IBUFR_SUBTYPES  = ISUBGM(1:JPNGMS_SUBTYPES,1)
      IRTTOV_SUBTYPES = ISUBGM(1:JPNGMS_SUBTYPES,2)
      LLSATIDS_FOUND   = .FALSE.
      LLSUBTYPES_FOUND = .FALSE.

      ISATID_FOUND   = 0
      ISUBTYPE_FOUND = 0

! Search for satellite id's and subtype in the CMA
! Assign logical arrays to indicate the position in ISATGM and ISUBGM of the 
! required satellite id's and subtypes.

      DO JT=1,KOBFNUM    
        DO JS=1,JPSATID
          IF (KBUFOB(JS,JT) /= KMDI ) THEN
          LLSATIDS_FOUND   = 
     &    LLSATIDS_FOUND   .OR. (IBUFR_SATIDS   == KBUFID(JS,JT))
          LLSUBTYPES_FOUND = 
     &    LLSUBTYPES_FOUND .OR. (IBUFR_SUBTYPES == KBUFTYP(JS,JT))
        END IF
        ENDDO  
      ENDDO

      JISERIES = JISERIES + 1                       ! Increment the series indicator 
      DO J=1,JPNGMS_SATIDS
        IF (LLSATIDS_FOUND(J)) THEN
          ISATID_FOUND = ISATID_FOUND + 1
          ITMP_KSATID(JISERIES,ISATID_FOUND) = IRTTOV_SATIDS(J)  ! Pack required satellite id's
          ITMP_BSATID(JISERIES,ISATID_FOUND) = IBUFR_SATIDS(J)   ! Pack required satellite id's
          WRITE(NULOUT,1019)IBUFR_SATIDS(J),IRTTOV_SATIDS(J)
        END IF
      END DO
 1019 FORMAT(' GETSATID: GMS ID FOUND, ',I3,'= GMS-',I2)
                   
      IF (ISATID_FOUND /= 0) THEN                   ! If some satid's have been found ...
        ITMP_KSERIES(JISERIES) = 5                  ! put GMS series next in the list,
        ITMP_NSATID(JISERIES)  = ISATID_FOUND       ! assign number of satid's found and  

        DO J=1,JPNGMS_SUBTYPES                      ! load subtypes found.
          IF (LLSUBTYPES_FOUND(J)) THEN
            ISUBTYPE_FOUND = ISUBTYPE_FOUND + 1
            ITMP_KSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IRTTOV_SUBTYPES(J)
            ITMP_BSUBTYPE(JISERIES,ISUBTYPE_FOUND) = IBUFR_SUBTYPES(J)
            WRITE(NULOUT,1020)IBUFR_SUBTYPES(J),IRTTOV_SUBTYPES(J)
          END IF
        END DO
 1020   FORMAT(' GETSATID: GMS SUBTYPE FOUND, ',I3,'= SUBTYPE-',I2)

        IF (ISUBTYPE_FOUND == 0) THEN                ! Stop if no subtypes found
          CALL ABOR1('GETSATID: GMS SATIDS FOUND, SUBTYPES NOT FOUND') 
        ELSE
          ITMP_NSUBTYPE(JISERIES) = ISUBTYPE_FOUND  ! Assign number of subtypes found.
        END IF

      ELSE
        JISERIES = JISERIES - 1                     ! If no GMS satid's found then 
      END IF                                        ! reset the series counter

! Deallocate temporary arrays

      DEALLOCATE(IBUFR_SATIDS,IRTTOV_SATIDS,
     & IBUFR_SUBTYPES,IRTTOV_SUBTYPES,
     & LLSATIDS_FOUND,LLSUBTYPES_FOUND)

!-----------------------------------------------------------------------
! Allocate output arrays stored in YOMTVRAD and fill from tmp arrays
!-----------------------------------------------------------------------

      MNSERIES = JISERIES
      IF (MNSERIES /= 0) THEN 
        ALLOCATE(MKSERIES(MNSERIES))
        ALLOCATE(MNSATID(MNSERIES))
        ALLOCATE(MNSUBTYPE(MNSERIES))

        MKSERIES(1:MNSERIES)  = ITMP_KSERIES(1:MNSERIES)
        MNSATID(1:MNSERIES)   = ITMP_NSATID(1:MNSERIES)
        MNSUBTYPE(1:MNSERIES) = ITMP_NSUBTYPE(1:MNSERIES)
        MSATDIM = MAXVAL(MNSATID)
        MSUBDIM = MAXVAL(MNSUBTYPE)
    
        ALLOCATE(MKSATID(MNSERIES,MSATDIM))
        ALLOCATE(MKSUBTYPE(MNSERIES,MSUBDIM))
        ALLOCATE(MBSATID(MNSERIES,MSATDIM))
        ALLOCATE(MBSUBTYPE(MNSERIES,MSUBDIM))

      
        MIDDIM = 0
        DO JISERIES = 1, MNSERIES
          MIDDIM = MIDDIM + MNSATID(JISERIES)*MNSUBTYPE(JISERIES)
          MKSATID(JISERIES,1:MNSATID(JISERIES)) = 
     &      ITMP_KSATID(JISERIES,1:MNSATID(JISERIES))
          MKSUBTYPE(JISERIES,1:MNSUBTYPE(JISERIES)) = 
     &      ITMP_KSUBTYPE(JISERIES,1:MNSUBTYPE(JISERIES))
          MBSATID(JISERIES,1:MNSATID(JISERIES)) = 
     &      ITMP_BSATID(JISERIES,1:MNSATID(JISERIES))
          MBSUBTYPE(JISERIES,1:MNSUBTYPE(JISERIES)) = 
     &      ITMP_BSUBTYPE(JISERIES,1:MNSUBTYPE(JISERIES))
        END DO

!-----------------------------------------------------------------------
! Calculate the array of pointers ISAT corresponding to the series, id's
! and subtypes found in the CMA. Note this should be the same as the 
! correspondence found in TRANSLATE_ID (TOVSCODE)
!-----------------------------------------------------------------------

        ALLOCATE(MID_LIST(MIDDIM,4))

        IF (MIDDIM>NMXAREA) CALL ABOR1('IFS GETSATID: MIDDIM > NMXAREA')
          
        ISAT  = 0
        ICOEF = 0

        DO JISERIES = 1, MNSERIES

          DO JISUBTYPE = 1, MNSUBTYPE(JISERIES)

            IF ((MKSERIES(JISERIES) == 1) .AND. 
     &          (JISUBTYPE /= 1)) THEN               ! For NOAA only load coefficients
              ICOEF = ICOEF - MNSATID(JISERIES)      ! for one subtype
            END IF

            DO JISATID = 1, MNSATID(JISERIES)

              ICOEF = ICOEF + 1

              ISAT = ISAT + 1
              MID_LIST(ISAT,1) = MKSERIES(JISERIES)
              MID_LIST(ISAT,2) = MKSATID(JISERIES,JISATID)
              MID_LIST(ISAT,3) = MKSUBTYPE(JISERIES,JISUBTYPE)
              MID_LIST(ISAT,4) = ICOEF

            END DO
          END DO
        END DO
      END IF

      RETURN
      END SUBROUTINE GETSATID
























