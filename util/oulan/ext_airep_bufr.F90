      SUBROUTINE EXT_AIREP_BUFR(N_DIM_S,LAT_S,LON_S,CSTNR_S,IPHASE_S,&
                 &       ISIST_S,&
                 &       TT_S,DD_S,FF_S,ZZ_S,ITOTNUM,IDATE,&
                 &       CBUFR,IERROR,CLDATE,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE)

!
!     EXT_AIREP_BUFR
!
!     Extraction of AIREP DATA in BUFR FORMAT
!
!     Called by: EXT_LAM_SYNOP
!
!     Externals:
!
!       PBOPEN
!       PBBUFR
!       PBCLOSE
!       BUS012
!       BUFREX
!       BUSEL
!       BUPRS0
!       BUPRS1
!       BUPRS3
!       BUPRT
!
!      Environment:
!
!
!      Author: Andrea Storto, Jan 2007
!
!      Modifications:
!      -------------------------------------------------
!       
!

      IMPLICIT NONE

! INPUT AND OUTPUT PARAMETERS

      INTEGER :: N_DIM_S

      INTEGER :: IDATE(N_DIM_S,6)
      INTEGER :: IPHASE_S(N_DIM_S),ITYPE_S(N_DIM_S),ISIST_S(N_DIM_S)

      REAL :: DD_S(N_DIM_S),FF_S(N_DIM_S),&
      &       TT_S(N_DIM_S),ZZ_S(N_DIM_S),&
      &       LAT_S(N_DIM_S),&
      &       LON_S(N_DIM_S)
      INTEGER :: IDIND
      CHARACTER(len=6) :: CSTNR_S(N_DIM_S), CSTNR

      INTEGER :: IPH_COUNT(5)
      INTEGER :: IERROR, ITOTNUM
      CHARACTER(len=*) :: CBUFR

      LOGICAL, EXTERNAL :: VALID_CSTNR

!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      INTEGER :: YEAR,MONTH,DAY,HOUR
      INTEGER :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      CHARACTER(len=10) :: CLDATE

      INTEGER :: STNR,NBAIREP,N_MESS,NBAMDAR,NBEAMDAR,NACAR,NBMODES
      INTEGER :: NSUBMESS(255),NOK(255)

      CHARACTER(len=1) :: CMODE

      INTEGER :: IPOINT,II,ISELKDT

      LOGICAL :: LREADNEXT,LVERBOSE

      INTEGER,PARAMETER :: IDIM=300000
      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)

#include "oulan_yombufr.h"
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=80000
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=360000
      CHARACTER(len=80) ::  CVALS(KVALS)

!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS),VALJ
      REAL*8 :: DD,FF,TT,ZZ,ZHGT,ZZHGT,PHGT,MIXRATIO
!---
      CHARACTER(len=64) :: CNAMES(KELEM)

      INTEGER :: IQCFIS,IPHASE,ISIST,NBACAR
      INTEGER,PARAMETER :: JPELEM=80000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,I_NR

      LOGICAL :: SKIPTHIS
      INTEGER :: NSKIPPED(10)

      INTEGER :: ISUB,ISUBSET
      INTEGER :: IELE, KEL
      INTEGER :: J,J_STN,J_L,IERR,JLEV,NLEV_OBS

      LOGICAL :: LAIREP,LAMDAR,LEAMDAR,FOUND_ANY,LBUFRVERBOSE,LACAR,LMODES

      REAL :: ZALAT,ZALON,ZALATC,ZALONC,ZHEIGHT

      INTEGER :: VERTVAL
 
      INTEGER :: NULOUT, NULVERBOSE
      LOGICAL :: LIERR,LDEBUG
 
      REAL :: ZVERR
      INTEGER :: IVERR
      INTEGER :: NCONFIG

      CHARACTER(LEN=5) :: clatlon
      LOGICAL :: LDOMAINCHECK
      REAL :: ZLATS,ZLATN, ZLONW, ZLONE

      INTEGER :: NREC
      CHARACTER(len=6) :: YARG1,YARG2

!--------------------------------------------------------------------------

! INITIALIZE CONSTANTS

      IDIMC = 8*IDIM

      NULOUT=6

      IERROR = 0

      J_STN   = 0
      NBAIREP = 0
      NBAMDAR = 0
      NBEAMDAR = 0
      NBACAR  = 0
      NBMODES = 0
      N_MESS  = 0
      NSUBMESS = 0
      NOK=0
      NSKIPPED(:)=0

      IPH_COUNT=0
      
      ZVERR=999999.0
      IVERR=INT(ZVERR)

      CALL GETENV('LBUFRDEBUGSYNOP',YARG1)
      LDEBUG = ( YARG1 == '1' )

      CALL GETENV('DEBUGMESS',YARG2)
      NREC=36
      IF ( TRIM(YARG2) /= '' ) READ(YARG2,*) NREC

      LVERBOSE=.FALSE.
      
      NULVERBOSE=28
      IF (LVERBOSE) OPEN(NULVERBOSE,file='VERBOSE.OUT')


      LDOMAINCHECK = .TRUE.

      WRITE(NULOUT,*) '#---------------------------------------------#'
      WRITE(NULOUT,*) 'DOMAIN CHECK FOR ',CBUFR
      WRITE(NULOUT,*) 'MINLAT: ', ZLATS,'MAXLAT: ',ZLATN
      WRITE(NULOUT,*) 'MINLON: ', ZLONW,'MAXLON: ',ZLONE
      WRITE(NULOUT,*) '#---------------------------------------------#'

      IF ( (ZLATN-ZLATS .LT. 0.0 ) .OR. (ZLONE - ZLONW .LT. 0.0) .OR. &
      &  (ZLATN.GT.90.) .OR. (ZLATS.LT.-90.) .OR. &
      &  (ZLONW.LT.-180.) .OR. (ZLONE .GT. 180.) ) THEN
        WRITE(NULOUT,*) 'DOMAIN CHECK SKIPPED: NOT VALID PARAMETERS'
        LDOMAINCHECK = .FALSE.
      END IF

      IF ( LEN(trim(CLDATE)).LT.10 ) THEN
        STOP 'SYNOPTIC_DATE not set'
      END IF
      READ(CLDATE,'(I4)') YEAR
      READ(CLDATE,'(4X,I2)') MONTH
      READ(CLDATE,'(6X,I2)') DAY
      READ(CLDATE,'(8X,I2)') HOUR

      WRITE(NULOUT,*) 'READING SYNOP BUFR FILE FOR DATE:'
      WRITE(NULOUT,'(X,A,I4,A,I2.2,A,I2.2,A,I2.2)') &
    & 'YEAR: ', YEAR, ' - MONTH: ',&
    & MONTH, ' - DAY: ',DAY, ' - HOUR: ',HOUR

      IF ( (YEAR.EQ.0).OR.(MONTH.EQ.0).OR.(DAY.EQ.0) ) THEN
        STOP 'SYNOPTIC_DATE not valid'
      END IF

      DO II=1,N_DIM_S
        IDATE(II,1) = YEAR
        IDATE(II,2) = MONTH
        IDATE(II,3) = DAY
        IDATE(II,4) = HOUR
        IDATE(II,5) = 0
        IDATE(II,6) = 0
      END DO

!--------------------------------------------------------------------------

! OPEN THE BUFR FILE

      INQUIRE(file=CBUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
        WRITE(NULOUT,'(3A)') 'BUFR INPUT', CBUFR, 'NOT FOUND'
        STOP 'BUFR INPUT FILE NOT FOUND'
      END IF

      IF (  trim(CBUFR) .eq. 'airep') then
        NCONFIG=1
        VERTVAL=7002
      ELSE IF ( trim(CBUFR) .eq. 'amdar') then
        NCONFIG=2
        VERTVAL=7002
      ELSE IF ( trim(CBUFR) .eq. 'acars') then
        NCONFIG=3
        VERTVAL=7004
      ELSE IF ( trim(CBUFR) .eq. 'eamda') then
        NCONFIG=4
        VERTVAL=7010
      ELSE IF ( trim(CBUFR) .eq. 'modes') then
        NCONFIG=6
        VERTVAL=7002
      ELSE
        WRITE(NULOUT,*) 'NCONFIG: ',NCONFIG
        STOP 'ERROR IN EXT_AIREP_BUFR: NCONFIG'
      ENDIF
         
      CMODE = 'R'
      WRITE(NULOUT,*)'OPEN:',CBUFR

      CALL PBOPEN(IPOINT,CBUFR,CMODE,IERR)
      IF( IERR.NE.0 ) THEN
        WRITE(NULOUT,*) 'PBOPEN ERROR IERR=',IERR
        STOP 'PBOPEN ERROR'
      END IF
!-------------------------------------------------------------------------

! START LOOP OVER ALL BUFR FILE RECORDS
      LREADNEXT = .TRUE.
      DO WHILE ( LREADNEXT )
! READ BUFR RECORD, RETURN IF END OF FILE OR READING ERROR

        LAIREP  = .FALSE.
        LAMDAR  = .FALSE.
        LEAMDAR = .FALSE.
        LACAR = .FALSE.
        LMODES  = .FALSE.
        
        CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)
        IF( IERR.EQ.-1 ) THEN
          CALL PBCLOSE(IPOINT,IERR)
          IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
            STOP 'PBCLOSE ERROR'
          END IF
          ITOTNUM = J_STN
          CALL AIREP_REPORT(N_MESS,NBAIREP,NBAMDAR,NBEAMDAR,NBACAR,NBMODES,   &
          & ITOTNUM,NSKIPPED,NULOUT,CBUFR,NCONFIG,IPH_COUNT)
          RETURN
        ELSE IF( IERR.NE.0 ) THEN
          WRITE(NULOUT,*)' ERROR IN PBBUFR IERR=',IERR
          IERROR = -1
          RETURN
        END IF
        N_MESS=N_MESS + 1
! PRINT VERBOSE OUTPUT FOR MESSAGE $DEBUGMESS
        LBUFRVERBOSE = (N_MESS.EQ.NREC.AND.LDEBUG)

!--------------------------------------------------------------------------

! DECODE BUFR SECTION 0-3 AND CHECK OBSERVATION TYPE

        CALL BUS0123(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,IERR)

        SKIPTHIS = .FALSE.
        IF( IERR.NE.0 ) THEN
          WRITE(NULOUT,*)' ERROR IN BUS0123 IERR=',IERR
          SKIPTHIS = .TRUE.
          NSKIPPED(1) = NSKIPPED(1) + 1
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 142) THEN
          LAIREP  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 144) THEN
          LAMDAR  = .TRUE.
!for use at DMI         ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 255) THEN ! WIGOS AMDAR
!for use at DMI            LEAMDAR  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 4) THEN ! GTS ACARS
          LACAR = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 0 .AND. KSEC1(17) .EQ. 0) THEN ! GTS AMDAR
          LAMDAR  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 255 .AND. KSEC1(17) .EQ. 0) THEN ! GTS EAMDAR
          LEAMDAR  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 146) THEN ! WIGOS AMDAR
          LEAMDAR  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 147) THEN ! MODES-S EHS
          LMODES  = .TRUE.
        ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 145) THEN ! ACARS
          LACAR   = .TRUE.
        END IF
        IF (.NOT.LAIREP .AND. NCONFIG .EQ. 1) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        ELSE
          NBAIREP = NBAIREP + 1
        END IF
        IF (.NOT.LAMDAR .AND. NCONFIG .EQ. 2) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        ELSE
          NBAMDAR=NBAMDAR +1
        END  IF
        IF (.NOT.LACAR  .AND. NCONFIG .EQ. 3) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        ELSE
          NBACAR =NBACAR  +1
        END  IF
        IF (.NOT.LEAMDAR .AND. NCONFIG .EQ. 4) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        ELSE
          NBEAMDAR=NBEAMDAR +1
        END  IF
        IF (.NOT.LMODES .AND. NCONFIG .EQ. 6) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        ELSE
          NBMODES=NBMODES +1
        END  IF

!--------------------------------------------------------------------------

! DECODE COMPLETE BUFR REPORT

        IF( .NOT.SKIPTHIS ) THEN
          KEL=KVALS/KSEC3(3)
          IF(KEL.GT.KELEM) KEL=KELEM
          CALL BUFREX(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
     &                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
          IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN BUFREX IERR=',IERR
            WRITE(NULOUT,*)' KELEM,KVALS', KELEM,KVALS
            WRITE(NULOUT,*)' N_MESS     ', N_MESS
            SKIPTHIS = .TRUE.
            NSKIPPED(3) = NSKIPPED(3) + 1
          END IF
        END IF

!-------------------------------------------------------------------------

! VERBOSE_OUTPUT
        IF (LVERBOSE) THEN
          WRITE(NULVERBOSE,'(A,I4,A,I1,A,5I4,A,2F7.2)')'WMO:',&
          & 1000*nint(VALUES(1))+nint(VALUES(2)),&
          & 'TYPE:',nint(VALUES(3)),'DATE:',nint(VALUES(4:8)),&
          & 'LAT,LON:',VALUES(9:10)
        END IF

        IF(LBUFRVERBOSE) THEN
          WRITE(NULOUT,*)' DEBUG INFO: SUBSET 1 OF BUFR #',NREC, SKIPTHIS
          IF( .NOT.SKIPTHIS ) THEN
            CALL BUPRS0(KSEC0)
            CALL BUPRS1(KSEC1)
            CALL BUSEL(NTDLEN,NTDLST,NTDEXL,NTDEXP,IERR)
            IF( IERR.NE.0 ) THEN
              WRITE(NULOUT,*)' ERROR IN BUSEL IERR=',IERR
              SKIPTHIS = .TRUE.
              NSKIPPED(4) = NSKIPPED(4) + 1
            END IF
            CALL BUSEL2(1,KEL,NTDLEN,NTDLST,NTDEXL,NTDEXP,CNAMES,&
            & CUNITS,IERR)
            IF( IERR.NE.0 ) THEN
              WRITE(NULOUT,*)' ERROR IN BUSEL2 IERR=',IERR
              SKIPTHIS = .TRUE.
              NSKIPPED(4) = NSKIPPED(4) + 1
            END IF
            CALL BUPRS3(KSEC3,NTDLEN,NTDLST,NTDEXL,NTDEXP,KEL,CNAMES)
            WRITE(NULOUT,*) '---------------------------'
            DO II=1,13
              WRITE(NULOUT,'(A,I2.2,A,E12.6)') 'VALUES(',II,')=',VALUES(II)
            END DO
            WRITE(NULOUT,*) '---------------------------'
          ELSE
            WRITE(NULOUT,*)' NOT PROCESSING BUFR=',NREC
            WRITE(NULOUT,*)' CANNOT WRITE DEBUG INFO'
          ENDIF
        ENDIF

!--------------------------------------------------------------------------

        IF(.NOT.SKIPTHIS) THEN
! LOOP THROUGH BUFR SUBSETS, KSEC3(3)
          DO ISUB=1,KSEC3(3)
            SKIPTHIS=.FALSE.
! CREATE EXPANDED DESCRIPTORS LIST FOR THIS SUBSET
            ISUBSET=ISUB
            CALL BUSEL2(ISUBSET,KEL,NTDLEN,NTDLST,NTDEXL,NTDEXP,CNAMES,&
            & CUNITS,IERR)
            IF(IERR.NE.0)THEN
              WRITE(NULOUT,*)' ERROR IN BUSEL2 IERR=',IERR
              SKIPTHIS = .TRUE.
              NSKIPPED(4) = NSKIPPED(4) + 1
            ENDIF
            IELE=1
            IF(.NOT.SKIPTHIS) THEN
! RE-INITIALIZE META-VARIABLES FOR EACH SUBSET
              I_BL=IVERR
              I_NR=IVERR
              AYEAR=IVERR
              AMONTH=IVERR
              ADAY=IVERR
              AHOUR=IVERR
              AMIN=IVERR
              ZALATC=-999.9
              ZALONC=-999.9
              ZALAT=-999.9
              ZALON=-999.9
!--------------------------------------------------------------------------
              IF(.NOT.SKIPTHIS) THEN
                DO IELE=1,23
                  J=IELE+(ISUB-1)*KEL
! CHECK TIME and POSITION
                  IF( VALUES(J).LT.1.E+38 ) THEN
                    ISELKDT=NTDEXP(IELE)
                    SELECT CASE (ISELKDT)
                      CASE(1006)
                        IDIND=NINT(VALUES(J))/1000
                        CSTNR=CVALS(IDIND)
                      CASE(4001)
                        AYEAR=NINT(VALUES(J))
                      CASE(4002)
                        AMONTH=NINT(VALUES(J))
                      CASE(4003)
                        ADAY=NINT(VALUES(J))
                      CASE(4004)
                        AHOUR=NINT(VALUES(J))
                      CASE(4005)
                        AMIN=NINT(VALUES(J))
                      CASE(5002)
                        ZALATC=VALUES(J)     ! coarse accuracy
                      CASE(6002)
                        ZALONC=VALUES(J)     ! coarse accuracy
                      CASE(5001)
                        ZALAT=VALUES(J)      ! high accuracy and preferred
                      CASE(6001)
                        ZALON=VALUES(J)      ! high accuracy and preferred
                    END SELECT
                  END IF
                END DO ! IELE=1,21 -- LOOP THROUGH META DATA 
                IF (ZALAT < -999.0 .OR. ZALON < -999.0) THEN
                  ZALAT=ZALATC
                  ZALON=ZALONC
                END IF
              END IF ! IF (.NOT.SKIPTHIS)
              IF (.NOT. VALID_CSTNR(TRIM(CSTNR)) .AND. .NOT. LMODES ) THEN
                WRITE(NULOUT,*) '---- BAD STID: ',CSTNR
                SKIPTHIS=.TRUE.
                NSKIPPED(10) = NSKIPPED(10) + 1
              END IF
              IF(.NOT.SKIPTHIS) THEN
                IF(LDOMAINCHECK) THEN
! DOMAIN CHECK
                  IF ( (ZALAT .LT. ZLATS) .OR. (ZALAT .GT.ZLATN) .OR. &
                  & (ZALON .LT. ZLONW) .OR. (ZALON .GT. ZLONE) ) THEN
                    SKIPTHIS=.TRUE.
                    NSKIPPED(8) = NSKIPPED(8) + 1
                  END IF
                END IF
              END IF
!--- Aircraft phase, bufr table 8004

! 008004 0005 0003 01 LEVEL FLIGHT, ROUTINE OBSERVATION (LVR)
!             0004 01 LEVEL FLIGHT, HIGHEST WIND ENCOUNTERED (LVW)
!             0005 01 ASCENDING (ASC)
!             0006 01 DESCENDING(DES)
!             0007 01 MISSING VALUE

! EXTRACT REPORTED VALUES FROM AIREP REPORT
              IF( .NOT.SKIPTHIS ) THEN
! RE-INITIALIZE DATA-VARIABLES FOR EACH SUBSET
                DD=ZVERR     ! WIND DIRECTION
                FF=ZVERR     ! WIND SPEED
                TT=ZVERR     ! TEMP/DEWPOINT
                ZZ=ZVERR     ! HEIGHT/PRESSURE
                ZHGT=ZVERR   ! HEIGHT
                ZZHGT=ZVERR  ! additional HEIGHT for ACARS in newer bufr format
                PHGT=ZVERR   ! PRESSURE
!OV: IPHASE and ISIST may be undefined after the loop, set them to zero (??)
!BJA: set isist to -1 so that it is given default value later
                IPHASE = 0
                ISIST = -1

                FOUND_ANY = .FALSE.
                DO IELE=9,NTDEXL
                  J=IELE+(ISUB-1)*KEL
! CHECK IF AIREP REPORT FROM BUFR FEEDBACK 3DVAR FILE
                  IF( NTDEXP(IELE).EQ.235000 .AND.&
     &                NTDEXP(IELE+1).EQ.001031       ) THEN
                    SKIPTHIS=.TRUE.
                    NSKIPPED(7) = NSKIPPED(7) + 1
                  END IF
                  VALJ=VALUES(J)
                  IF (VALJ < 1.E+36) THEN
                    ISELKDT=NTDEXP(IELE)
                    SELECT CASE (ISELKDT)
                      CASE(11001)
                        IF (VALJ >= 0.0) DD=VALJ
                      CASE(11002)
                        IF (VALJ >= 0.0) THEN
                          FF=VALJ
                          FOUND_ANY = .TRUE.
                        ENDIF
                      CASE(12001)
                        IF (VALJ >= 100.0) THEN
                          TT=VALJ - 273.16
                          FOUND_ANY = .TRUE.
                         ENDIF
                      CASE(12101)
                        IF (VALJ >= 100.0) THEN
                          TT=VALJ - 273.16
                          FOUND_ANY = .TRUE.
                        ENDIF
                      CASE(13002) ! mixing ration (not used)
                        MIXRATIO=VALJ
! ZQ can be derived from mixing ration:    ZQ=MIXRATIO/(1.0+MIXRATIO)
                      CASE(8004)  ! phase of aircraft flight
                        IPHASE=NINT(VALJ)
                      CASE(8009)  ! for WIGOS AMDAR (detailed phase of flight)
                        IPHASE=NINT(VALJ)
                      CASE(2061)  ! AIRCRAFT NAVIGATIONAL SYSTEM
                        ISIST=NINT(VALJ)
                      CASE(7004)  !flight level in pressure
                        PHGT=VALJ
                      CASE(7002)  !flight level in m
                        ZHGT=VALJ
                      CASE(7010)  !flight level in m
                        ZHGT=VALJ
                      CASE(10070) !indicated aircraft altitude in m (not used)
                        ZZHGT=VALJ
                    END SELECT
                  END IF
                END DO
                IF (NCONFIG < 3 .OR. NCONFIG == 4 .OR. NCONFIG == 6 ) THEN
                  ZZ=ZHGT
                ELSE
                  ZZ=PHGT
                ENDIF
                IF(FOUND_ANY.AND.( VALID_CSTNR(TRIM(CSTNR)).or.LMODES) )THEN
                  J_STN=J_STN+1
                  I_BL = NINT(VALUES(1+(ISUB-1)*KEL))
                  CSTNR_S(J_STN) = CSTNR
                  LAT_S(J_STN) = ZALAT
                  LON_S(J_STN) = ZALON
                  DD_S(J_STN) = DD
                  FF_S(J_STN) = FF
                  TT_S(J_STN) = TT
                  ZZ_S(J_STN) = ZZ
                  IF ( IPHASE >= 3 .AND. IPHASE <= 7) THEN
                     IPHASE_S(J_STN) = IPHASE
                  ELSE
                     IPHASE_S(J_STN) = 7
                  END IF
                  IPH_COUNT(IPHASE_S(J_STN)-2) = IPH_COUNT(IPHASE_S(J_STN)-2) + 1
                  IF (NCONFIG < 3 .OR. NCONFIG == 4 .OR. NCONFIG == 6 ) THEN
                    IF ( ISIST >= 0 .AND. ISIST <= 7) THEN
                       ISIST_S(J_STN) = ISIST
                    ELSE
                       ISIST_S(J_STN) = 7
                    END IF
                  ELSE IF (NCONFIG == 3 .OR. NCONFIG == 5) THEN
                    IF ( ISIST >= 0 .AND. ISIST <= 15) THEN
                       ISIST_S(J_STN) = ISIST
                    ELSE
                       ISIST_S(J_STN) = 15
                    END IF
                  END IF

                  IDATE(J_STN,1) = AYEAR
                  IDATE(J_STN,2) = AMONTH
                  IDATE(J_STN,3) = ADAY
                  IDATE(J_STN,4) = AHOUR
                  IDATE(J_STN,5) = AMIN
                  IDATE(J_STN,6) = 0
                ELSE
                  NSKIPPED(9)=NSKIPPED(9)+1
                  WRITE(NULOUT,*) '****************WARNING***************'
                  WRITE(NULOUT,*) 'NO VALID DATA FOR MESG:', N_MESS, ISUB
                  WRITE(NULOUT,*) 'CORRESPONDING TO AIRCRAFT:', CVALS(1+(ISUB-1)*KEL)
                END IF  ! IF (FOUND_ANY)
              END IF ! IF (NOTSKIPTHIS)
            END IF ! IF (NOTSKIPTHIS)
          END DO ! END LOOP OVER BUFR SUBSETS
!--------------------------------------------------------------------------
          END IF ! IF (NOTSKIPTHIS)
! END LOOP OVER BUFR RECORDS

         IF (J_STN.EQ.N_DIM_S) THEN
           WRITE(NULOUT,*) 'MAXIMUM NUMBER OF STATIONS IS &
           &     TOO LITTLE'
           STOP 'ERROR IN MAX_NUMBER_STATIONS'
         END IF
       END DO

       IF(LVERBOSE) CLOSE(NULVERBOSE)

       END 

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE AIREP_REPORT(NTOT,NAIR,NAMD,NEAMD,NAC,NMDS,NVAL,NSKIP,&
      & NOUT,CSYNOP,NCONF,IPC)

! REPORT NUMBER OF MESSAGES

           IMPLICIT NONE
           INTEGER :: NTOT,NAIR,NAMD,NEAMD,NMDS,NOUT,NSKIP(10)
           INTEGER :: NCONF,NVAL,IPC(5),NAC
           CHARACTER(len=*) :: CSYNOP

           INTEGER :: SKIPTOT,II


           SKIPTOT=0
           DO II=1,10
              SKIPTOT=SKIPTOT + NSKIP(II)
           END DO


           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) 'BUFR FILE: ',csynop
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*)  'NUMBER OF TOTAL MESSAGES      : ', NTOT
           IF (NCONF == 1) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL AIREP         : ', NAIR
            WRITE (NOUT,*) 'NUMBER OF VALID AIREP         : ', NVAL
           ELSE IF (NCONF == 2) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL AMDAR         : ', NAMD
            WRITE (NOUT,*) 'NUMBER OF VALID AMDAR         : ', NVAL
           ELSE IF (NCONF == 4) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL EAMDAR        : ', NEAMD
            WRITE (NOUT,*) 'NUMBER OF VALID EAMDAR        : ', NVAL
           ELSE IF (NCONF == 3) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL ACAR          : ', NAC
            WRITE (NOUT,*) 'NUMBER OF VALID ACAR          : ', NVAL
           ELSE IF (NCONF == 5) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL MODE-S EHS    : ', NMDS
            WRITE (NOUT,*) 'NUMBER OF VALID MODE-S EHS    : ', NVAL
           END IF
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*)  'LEVEL FLIGHT -- ROUTINE       : ',IPC(1)
           WRITE (NOUT,*)  'LEVEL FLIGHT -- HIGHEST WIND  : ',IPC(2)
           WRITE (NOUT,*)  'IN ASCENDING PHASE            : ',IPC(3)
           WRITE (NOUT,*)  'IN DESCENDING PHASE           : ',IPC(4)
           WRITE (NOUT,*)  'MISSING FLAG                  : ',IPC(5)
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) ' '

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) '   SKIPPED OBSERVATIONS REPORT    '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
           WRITE (NOUT,*) 'NOT AIRCRAFT OBS  = ', NSKIP(2)
           WRITE (NOUT,*) 'ERROR IN BUFREX   = ', NSKIP(3)
           WRITE (NOUT,*) 'ERROR IN BUSEL    = ', NSKIP(4)
           WRITE (NOUT,*) 'DATE/TIME CHECK   = ', NSKIP(5)
           WRITE (NOUT,*) 'HEIGHT CHECK      = ', NSKIP(6)
           WRITE (NOUT,*) '3DVAR FEEDBACK    = ', NSKIP(7)
           WRITE (NOUT,*) 'DOMAIN CHECK      = ', NSKIP(8)
           WRITE (NOUT,*) 'NO VALID DATA     = ', NSKIP(9)
           WRITE (NOUT,*) 'BAD STATION ID    = ', NSKIP(10)
           WRITE (NOUT,*) '--------------------------------- '
           WRITE (NOUT,*) 'TOTAL SKIPPED     = ', SKIPTOT
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) ' '

      END 


!-------------------------------------------------------------------------
LOGICAL FUNCTION VALID_CSTNR(CVAL)
 
 !
 ! Returns a false value if a station ID (cval)
 ! contains a non alpha-numeric character
 !

 IMPLICIT NONE

 ! INPUT
 CHARACTER(LEN=*) :: CVAL

 ! LOCAL
 CHARACTER(LEN=26) :: UC
 CHARACTER(LEN=10) :: NC

 INTEGER :: I,J,N,M

 !--------------------------------------------------------------------

 UC='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
 NC='0123456789'

 N = LEN(TRIM(cval))
 M = 0
 DO I=1,N
  DO J=1,26
   IF ( UC(J:J) == CVAL(I:I) ) M = M + 1
  ENDDO
  DO J=1,10
   IF ( NC(J:J) == CVAL(I:I) ) M = M + 1
  ENDDO
 ENDDO

 VALID_CSTNR = ( N == M ) 

END FUNCTION VALID_CSTNR
