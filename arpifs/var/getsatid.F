      SUBROUTINE GETSATID(KOBFNUM,KMDI,KBUFID,KBUFOB,KBUFTYP 
     &                   ,KNOAA,KDMSP,KMET,KGOES,KGMS
     &                   ,KNOAAID,KDMSPID,KMETEOID,KGOESID,KGMSID)

! ROUTINE.
! --------
!     GETSATID

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE SURAD TO FIND 
!     SAT IDS IN CMA AND RETURN BUFR IDS FOUND TOGETHER WITH NORMAL 
!     SAT IDS AND DATA TYPES FOR EACH SATELLITE TYPE. CURRENTLY
!     NOAA-n, DMSP, METEOSAT, GOES AND GMS ARE ALLOWED FOR IN CODE.
!     WHEN A NEW SATELLITE IS LAUNCHED THE NAMELIST FILES:
!      NAMTOVS, NAMDMSP, NAMMETEOSAT, NAMGOES, NAMGOES HAVE TO BE UPDATED.

! INTERFACE.
! ----------
!      CALL GETSATID(KOBFNUM,KMDI,KBUFID,KBUFOB,KBUFTYP,
!     & KNOAA,KDMSP,KMET,KGOES,KGMS,KNOAAID,KDMSPID,KMETEOID,KGOESID,KGMSID)

! INPUT.
! ------
!  KOBFNUM - Number of time slots in CMA 
!  KMDI    - Flag for missing data
!  KBUFID  - Array of BUFR sat ids in CMA
!  KBUFOB  - Array of number of observations for each satellite
!  BUFTYP  - Satellite data type (1=sounder; 2=imager)

! OUTPUT.
! -------
!  KNOAA    - Number of NOAA satellites present
!  KDMSP    - Number of DMSP satellites present
!  KMET     - Number of METEOSAT satellites present
!  KGOES    - Number of GOES satellites present
!  KGMS     - Number of GMS satellites present
!  KNOAAID  - Array of NOAA ids found (bufr id, sat id, type)
!  KDMSPID  - Array of DMSP ids found (bufr id, sat id, type)
!  KMETEOID - Array of METEOSAT ids found (bufr id, sat id, type)
!  KGOESID  - Array of GOES ids found (bufr id, sat id, type)
!  KGMSID   - Array of GMS ids found (bufr id, sat id, type)

! EXTERNALS.
! ----------
!       ISRCHSAT - matches all possible sat ids with those in CMA

! AUTHOR.
! -------
! Roger Saunders (Sep 96) 
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMTVRAD , ONLY : JPSATID

      IMPLICIT LOGICAL(L)
#include "namtovs.h"
#include "namdmsp.h"
#include "nammeteosat.h"
#include "namgoes.h"
#include "namgms.h"

      PARAMETER (JPTOVS=3)     ! MAX NO. OF TOVS USED AT ONE TIME
      PARAMETER (JPDMSP=2)     ! MAX NO. OF DMSP USED AT ONE TIME
      PARAMETER (JPMET=2)      ! MAX NO. OF METEOSAT USED AT ONE TIME
      PARAMETER (JPGOES=4)     ! MAX NO. OF GOES USED AT ONE TIME
      PARAMETER (JPGMS=1)      ! MAX NO. OF GMS USED AT ONE TIME
      PARAMETER (JPNSAT=JPTOVS+JPDMSP+JPMET+JPGOES+JPGMS) ! TOTAL MAX 

      INTEGER KBUFID(JPSATID,KOBFNUM),KBUFOB(JPSATID,KOBFNUM)
      INTEGER KBUFTYP(JPSATID,KOBFNUM)
      INTEGER KNOAAID(5,3),KMETEOID(5,3),KDMSPID(5,3)
      INTEGER KGOESID(5,3),KGMSID(5,3),IFOUND(JPSATID) 
      INTEGER ITYPE(JPSATID)
      INTEGER :: IALLNOAA=15,IALLDMSP=2,IALLMET=1
      INTEGER :: IALLGOES=2,IALLGMS=1
      INTEGER ISATTV(25,3)
      INTEGER ISATDM(25,3)
      INTEGER ISATME(25,3)
      INTEGER ISATGO(25,3)
      INTEGER ISATGM(25,3)
!-----------------------------------------------------------------------
!*       1. FIRST GET NOAA ids
!-----------------------------------------------------------------------
!..initialise arrays, Set defaults for NAMTOVS
      ISATTV(:,:)=0
      ISATTV(1,1)=901
      ISATTV(1,2)=5
      ISATTV(1,3)=1
      ISATTV(2,1)=902
      ISATTV(2,2)=6
      ISATTV(2,3)=1
      ISATTV(3,1)=903
      ISATTV(3,2)=7
      ISATTV(3,3)=1
      ISATTV(4,1)=904
      ISATTV(4,2)=8
      ISATTV(4,3)=1
      ISATTV(5,1)=905
      ISATTV(5,2)=9
      ISATTV(5,3)=1
      ISATTV(6,1)=906
      ISATTV(6,2)=10
      ISATTV(6,3)=1
      ISATTV(7,1)=907
      ISATTV(7,2)=11
      ISATTV(7,3)=1
      ISATTV(8,1)=908
      ISATTV(8,2)=12
      ISATTV(8,3)=1
      ISATTV(9,1)=909
      ISATTV(9,2)=13
      ISATTV(9,3)=1
      ISATTV(10,1)=910
      ISATTV(10,2)=14
      ISATTV(10,3)=1
      ISATTV(11,1)=911
      ISATTV(11,2)=15
      ISATTV(11,3)=1
      ISATTV(12,1)=208
      ISATTV(12,2)=10
      ISATTV(12,3)=1
      ISATTV(13,1)=201
      ISATTV(13,2)=11
      ISATTV(13,3)=1
      ISATTV(14,1)=202
      ISATTV(14,2)=12
      ISATTV(14,3)=1
      ISATTV(15,1)=206
      ISATTV(15,2)=14
      ISATTV(15,3)=1

      KNOAA = 0
      INSAT=0
      DO J=1,JPSATID
        IFOUND(J)=0
        ITYPE(J)=0
      ENDDO
      CALL POSNAM(NULNAM,'NAMTOVS')
      READ(NULNAM,NAMTOVS)
      WRITE(NULOUT,NAMTOVS)
!...find out which of the satellites listed in isattv are in CMA
      DO JT=1,KOBFNUM
        DO JS=1,JPSATID
          IX=ISRCHSAT(IALLNOAA,ISATTV,KBUFID(JS,JT)) ! offfset in array
          IN=KBUFOB(JS,JT)
          DO JM = 1 , JPTOVS
            IF(IFOUND(JM).EQ.IX)IX=0               ! sat id already found
          ENDDO
          IF(IX.GT.0 .AND. IN.NE.KMDI .AND. IN.GT.0
     &     .AND. INSAT.LT.JPTOVS) THEN           ! new satid found
            INSAT=INSAT+1
            IFOUND(INSAT)=IX
            ITYPE(INSAT) = KBUFTYP(JS,JT)
            WRITE(NULOUT,101)ISATTV(IX,1),ISATTV(IX,2),ITYPE(INSAT)
 101        FORMAT(' GETSATID: NOAA ID FOUND, ',I3,'=NOAA-',I2,
     &      ' DATA TYPE=',I2)
          ENDIF
        ENDDO  
      ENDDO

!...transfer sat ids to output array
      KNOAA = INSAT
      DO JL = 1 , 3
        DO JN=1,INSAT
          IF(JL.LT.3)THEN
            KNOAAID(JN,JL) = ISATTV(IFOUND(JN),JL)
          ELSE 
            KNOAAID(JN,3) = ITYPE(JN)
          ENDIF
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!*       2. NEXT get DMSP ids
!-----------------------------------------------------------------------
!..initialise arrays. Set defaults for NAMDMSP.
      ISATDM(:,:)=0
      ISATDM(1,1)=245
      ISATDM(1,2)=12
      ISATDM(1,3)=2
      ISATDM(2,1)=246
      ISATDM(2,2)=13
      ISATDM(2,3)=2

      KDMSP = 0
      INSAT=0
      DO J=1,JPSATID
        IFOUND(J)=0
        ITYPE(J)=0
      ENDDO
      CALL POSNAM(NULNAM,'NAMDMSP')
      READ(NULNAM,NAMDMSP)
      WRITE(NULOUT,NAMDMSP)
!...find out which of the satellites listed in isat are in CMA
      DO JT=1,KOBFNUM
        DO JS=1,JPSATID
          IX=ISRCHSAT(IALLDMSP,ISATDM,KBUFID(JS,JT)) ! offfset in array
          IN=KBUFOB(JS,JT)
          DO JM = 1 , JPDMSP
            IF(IFOUND(JM).EQ.IX)IX=0               ! sat id already found
          ENDDO
          IF(IX.GT.0 .AND. IN.NE.KMDI .AND. IN.GT.0
     &     .AND. INSAT.LT.JPDMSP) THEN           ! new satid found
            INSAT=INSAT+1
            IFOUND(INSAT)=IX
            ITYPE(INSAT) = KBUFTYP(JS,JT)
            WRITE(NULOUT,201)ISATDM(IX,1),ISATDM(IX,2),ITYPE(INSAT)
 201        FORMAT(' GETSATID: DMSP ID FOUND, ',I3,'=DMSP-F',I2,
     &      ' DATA TYPE=',I2)
          ENDIF
        ENDDO  
      ENDDO

!...transfer sat ids to output array
      KDMSP = INSAT
      DO JL = 1 , 3
        DO JN=1,INSAT
          IF(JL.LT.3)THEN
            KDMSPID(JN,JL) = ISATDM(IFOUND(JN),JL)
          ELSE 
            KDMSPID(JN,3) = ITYPE(JN)
          ENDIF
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!*       3. NEXT get METEOSAT ids
!-----------------------------------------------------------------------
!..initialise arrays. Set defaults for NAMMETEOSAT.
      ISATME(:,:) = 0
      ISATME(1,1)=31
      ISATME(1,2)=5
      ISATME(1,3)=2
      ISATME(2,1)=32
      ISATME(2,2)=6
      ISATME(2,3)=2

      KMET = 0
      INSAT=0
      DO J=1,JPSATID
        IFOUND(J)=0
        ITYPE(J)=0
      ENDDO
      CALL POSNAM(NULNAM,'NAMMETEOSAT')
      READ(NULNAM,NAMMETEOSAT)
      WRITE(NULOUT,NAMMETEOSAT)
!...find out which of the satellites listed in isat are in CMA
      DO JT=1,KOBFNUM
        DO JS=1,JPSATID
          IX=ISRCHSAT(IALLMET,ISATME,KBUFID(JS,JT)) ! offfset in array
          IN=KBUFOB(JS,JT)
          DO JM = 1 , JPMET
            IF(IFOUND(JM).EQ.IX)IX=0               ! sat id already found
          ENDDO
          IF(IX.GT.0 .AND. IN.NE.KMDI .AND. IN.GT.0
     &     .AND. INSAT.LT.JPMET) THEN           ! new satid found
            INSAT=INSAT+1
            IFOUND(INSAT)=IX
            ITYPE(INSAT) = KBUFTYP(JS,JT)
            WRITE(NULOUT,301)ISATME(IX,1),ISATME(IX,2),ITYPE(INSAT)
 301        FORMAT(' GETSATID: METEOSAT ID FOUND, ',I3,'=METEOSAT',I2,
     &      ' DATA TYPE=',I2)
          ENDIF
        ENDDO  
      ENDDO

!...transfer sat ids to output array
      KMET = INSAT
      DO JL = 1 , 3
        DO JN=1,INSAT
          IF(JL.LT.3)THEN
            KMETEOID(JN,JL) = ISATME(IFOUND(JN),JL)
          ELSE 
            KMETEOID(JN,3) = ITYPE(JN)
          ENDIF
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!*       4. NEXT get GOES ids
!-----------------------------------------------------------------------
!..initialise arrays. Set defaults for namelist NAMGOES.
      ISATGO(:,:) = 0
      ISATGO(1,1)=253
      ISATGO(1,2)=8
      ISATGO(1,3)=1
      ISATGO(2,1)=254
      ISATGO(2,2)=9
      ISATGO(2,3)=1

      KGOES = 0
      INSAT=0
      DO J=1,JPSATID
        IFOUND(J)=0
        ITYPE(J)=0
      ENDDO
      CALL POSNAM(NULNAM,'NAMGOES')
      READ(NULNAM,NAMGOES)
      WRITE(NULOUT,NAMGOES)
!...find out which of the satellites listed in isat are in CMA
      DO JT=1,KOBFNUM
        DO JS=1,JPSATID
          IX=ISRCHSAT(IALLGOES,ISATGO,KBUFID(JS,JT)) ! offfset in array
          IN=KBUFOB(JS,JT)
          DO JM = 1 , JPGOES
            IF(IFOUND(JM).EQ.IX)IX=0               ! sat id already found
          ENDDO
          IF(IX.GT.0 .AND. IN.NE.KMDI .AND. IN.GT.0
     &     .AND. INSAT.LT.JPGOES) THEN           ! new satid found
            INSAT=INSAT+1
            IFOUND(INSAT)=IX
            ITYPE(INSAT) = KBUFTYP(JS,JT)
            WRITE(NULOUT,401)ISATGO(IX,1),ISATGO(IX,2),ITYPE(INSAT)
 401        FORMAT(' GETSATID: GOES ID FOUND, ',I3,'=GOES',I2,
     &      ' DATA TYPE=',I2)
          ENDIF
        ENDDO  
      ENDDO

!...transfer sat ids to output array
      KGOES = INSAT
      DO JL = 1 , 3
        DO JN=1,INSAT
          IF(JL.LT.3)THEN
            KGOESID(JN,JL) = ISATGO(IFOUND(JN),JL)
          ELSE 
            KGOESID(JN,3) = ITYPE(JN)
          ENDIF
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!*       5. NEXT get GMS ids
!-----------------------------------------------------------------------
!..initialise arrays. Set defaults for namelist NAMGMS.
      ISATGM(:,:) = 0
      ISATGM(1,1)=105
      ISATGM(1,2)=1
      ISATGM(1,3)=2
      ISATGM(2,1)=106
      ISATGM(2,2)=2
      ISATGM(2,3)=2

      KGMS = 0
      INSAT=0
      DO J=1,JPSATID
        IFOUND(J)=0
        ITYPE(J)=0
      ENDDO
      CALL POSNAM(NULNAM,'NAMGMS')
      READ(4,NAMGMS)
      WRITE(NULOUT,NAMGMS)
!...find out which of the satellites listed in isat are in CMA
      DO JT=1,KOBFNUM
        DO JS=1,JPSATID
          IX=ISRCHSAT(IALLGMS,ISATGM,KBUFID(JS,JT)) ! offfset in array
          IN=KBUFOB(JS,JT)
          DO JM = 1 , JPGMS
            IF(IFOUND(JM).EQ.IX)IX=0               ! sat id already found
          ENDDO
          IF(IX.GT.0 .AND. IN.NE.KMDI .AND. IN.GT.0
     &     .AND. INSAT.LT.JPGMS) THEN           ! new satid found
            INSAT=INSAT+1
            IFOUND(INSAT)=IX
            ITYPE(INSAT) = KBUFTYP(JS,JT)
            WRITE(NULOUT,501)ISATGM(IX,1),ISATGM(IX,2),ITYPE(INSAT)
 501        FORMAT(' GETSATID: GMS ID FOUND, ',I3,'=GMS',I2,
     &      ' DATA TYPE=',I2)
          ENDIF
        ENDDO  
      ENDDO

!...transfer sat ids to output array
      KGMS = INSAT
      DO JL = 1 , 3
        DO JN=1,INSAT
          IF(JL.LT.3)THEN
            KGMSID(JN,JL) = ISATGM(IFOUND(JN),JL)
          ELSE 
            KGMSID(JN,3) = ITYPE(JN)
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE GETSATID
      FUNCTION ISRCHSAT(KALLSAT,KSAT,KBUFID)

      USE YOMLUN
      USE YOMTVRAD
      INTEGER KALLSAT,KSAT(25,3),KBUFID

      DO JS = 1 ,KALLSAT
        IF(KSAT(JS,1).EQ.KBUFID)THEN
          ISRCHSAT = JS
          RETURN
        ENDIF
      ENDDO

      ISRCHSAT = 0
      RETURN
      END FUNCTION ISRCHSAT
