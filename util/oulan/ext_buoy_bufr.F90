SUBROUTINE EXT_BUOY_BUFR(LAT_S,LON_S,STNR_S,ITYPE_S,&
                 &       IGEO_S,HEIGHT_S,PP_S,PS_S,TT_S,TD_S,&
                 &       DD_S,FF_S,NN_S,ITOTNUM,IDATE,&
                 &       LNEWWMOBUFR,&
                 &       CBUOY_BUFR,IERROR,CLDATE,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE)

!
!     EXT_BUOY_BUFR
!
!     Extraction of BUOY DATA in BUFR FORMAT
!
!     Called by: EXT_LAM_BUOY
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
!
!

      IMPLICIT NONE

! INPUT AND OUTPUT PARAMETERS

      INTEGER, PARAMETER :: N_DIM_S=10000

      INTEGER :: IDATE(N_DIM_S,6)

      INTEGER :: STNR_S(N_DIM_S),N_TOT_MESS,IGEO_S(N_DIM_S),ITYPE_S(N_DIM_S)

      REAL :: NN_S(N_DIM_S),DD_S(N_DIM_S),FF_S(N_DIM_S),&
      &       TT_S(N_DIM_S),TD_S(N_DIM_S),PP_S(N_DIM_S),&
      &       PS_S(N_DIM_S),LAT_S(N_DIM_S),&
      &       LON_S(N_DIM_S),HEIGHT_S(N_DIM_S)

      LOGICAL :: LNEWWMOBUFR

      INTEGER :: IERROR, ITOTNUM
      CHARACTER(LEN=*) :: CBUOY_BUFR


!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      INTEGER :: YEAR,MONTH,DAY,HOUR
      INTEGER :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      CHARACTER(len=10) :: CLDATE

      INTEGER :: STNR,NBBUOY,N_MESS,NSUBMESS(255),NOK(255)

      CHARACTER(len=1) :: CMODE

      INTEGER :: IPOINT,II,IZALT

      LOGICAL :: LREADNEXT,LVERBOSE

      INTEGER,PARAMETER :: IDIM=200000
      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)

#include "oulan_yombufr.h"
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=80000
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=80000
      CHARACTER(len=80) ::  CVALS(KVALS)

!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS)
      REAL*8 :: NTOTAL,DD,FF,TT,TD,PP,PS,FI,PRES,NTYPE
!---
      CHARACTER(len=64) :: CNAMES(KELEM)

      INTEGER :: IQCFIS
      INTEGER,PARAMETER :: JPELEM=20000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,IJK

      LOGICAL :: SKIPTHIS
      INTEGER :: NSKIPPED(10)

      INTEGER :: ISUB,ISUBSET
      INTEGER :: IELE, KEL
      INTEGER :: J,J_STN,J_L,IERR,JLEV,NLEV_OBS
      INTEGER :: IZTYPE

      LOGICAL :: LBUOY,LSYNOP_SHIP,FOUND_ANY,LBUFRVERBOSE

      REAL :: ZALAT,ZALON

      INTEGER :: NULOUT, NULVERBOSE
      LOGICAL :: LIERR,LDEBUG

      REAL :: ZVERR
      INTEGER :: IVERR

      LOGICAL :: LDOMAINCHECK
      REAL :: ZLATS,ZLATN, ZLONW, ZLONE
      CHARACTER(len=5) :: CLATLON

      INTEGER :: NREC
      CHARACTER(len=6) :: YARG1,YARG2

!--------------------------------------------------------------------------

! INITIALIZE CONSTANTS

      IDIMC = 8*IDIM

      NULOUT=6

      IERROR = 0

      J_STN   = 0
      NBBUOY = 0
      N_MESS  = 0
      NSUBMESS = 0
      NSKIPPED(:)=0

      ZVERR=999999.0
      IVERR=INT(ZVERR)

      CALL GETENV('LBUFRDEBUGBUOY',YARG1)
      LDEBUG = ( YARG1 == '1' )

      CALL GETENV('DEBUGMESS',YARG2)
      NREC=36
      IF ( TRIM(YARG2) /= '' ) READ(YARG2,*) NREC

      LVERBOSE=.FALSE.
      
      NULVERBOSE=28
      IF (LVERBOSE) OPEN(NULVERBOSE,file='VERBOSE.OUT')


      LDOMAINCHECK = .TRUE.

      WRITE(NULOUT,*) '#---------------------------------------------#'
      WRITE(NULOUT,*) 'DOMAIN CHECK FOR BUOY'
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

      WRITE(NULOUT,*) 'READING BUOY BUFR FILE FOR DATE:'
      WRITE(NULOUT,'(X,A,I4,A,I2.2,A,I2.2,A,I2.2)') &
    & 'YEAR: ', YEAR, ' - MONTH: ',&
    & MONTH, ' - DAY: ',DAY, ' - HOUR: ',HOUR

      IF ( (YEAR.EQ.0).OR.(MONTH.EQ.0).OR.(DAY.EQ.0) ) THEN
         STOP 'SYNOPTIC_DATE not valid'
      END IF

      DO IJK=1,N_DIM_S
        IDATE(IJK,1) = YEAR
        IDATE(IJK,2) = MONTH
        IDATE(IJK,3) = DAY
        IDATE(IJK,4) = HOUR
        IDATE(IJK,5) = 0
        IDATE(IJK,6) = 0
      END DO
!--------------------------------------------------------------------------

! OPEN THE BUFR FILE

      INQUIRE(file=CBUOY_BUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
        WRITE(NULOUT,'(3A)') 'BUFR INPUT', CBUOY_BUFR, 'NOT FOUND'
        STOP 'BUFR INPUT FILE NOT FOUND'
      END IF

      CMODE = 'R'
      WRITE(NULOUT,*)'OPEN:',CBUOY_BUFR
      CALL PBOPEN(IPOINT,CBUOY_BUFR,CMODE,IERR)
      IF( IERR.NE.0 ) THEN
        WRITE(NULOUT,*) 'PBOPEN ERROR IERR=',IERR
        STOP 'PBOPEN ERROR'
      END IF
!-------------------------------------------------------------------------

! START LOOP OVER ALL BUFR FILE RECORDS
      LREADNEXT = .TRUE.
      DO WHILE ( LREADNEXT )

!------------------------------------------------------------------------

! READ BUFR RECORD, RETURN IF END OF FILE OR READING ERROR

        LBUOY = .FALSE.

        CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)
        IF( IERR.EQ.-1 ) THEN
          CALL PBCLOSE(IPOINT,IERR)
          IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
            STOP 'PBCLOSE ERROR'
          END IF
          ITOTNUM = J_STN
          CALL BUOY_REPORT(N_MESS,NBBUOY,ITOTNUM,NSKIPPED,&
         & NSUBMESS,NOK,NULOUT,CBUOY_BUFR,LNEWWMOBUFR)
          RETURN
        ELSE IF( IERR.NE.0 ) THEN
          WRITE(NULOUT,*)' ERROR IN PBBUFR IERR=',IERR
          IERROR = -1
          RETURN
        END IF
        N_MESS=N_MESS + 1
! PRINT VERBOSE OUTPUT FOR MESSAGE $DEBUGMESS
        LBUFRVERBOSE = (N_MESS.EQ.NREC .AND. LDEBUG )

!--------------------------------------------------------------------------

! DECODE BUFR SECTION 0-3 AND CHECK OBSERVATION TYPE

        CALL BUS0123(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,IERR)

        SKIPTHIS = .FALSE.
        IF( IERR.NE.0 ) THEN
          WRITE(NULOUT,*)' ERROR IN BUS0123 IERR=',IERR
          SKIPTHIS = .TRUE.
          NSKIPPED(1) = NSKIPPED(1) + 1
        ELSE IF( KSEC1(6).EQ.1 ) THEN ! BUFR TYPE => SURFACE DATA - SEA
          IF( LNEWWMOBUFR ) THEN
!ECMWF:
!KSEC1(17)= 0 && KSEC1(7)=181 =>  BUFR MOORED BUOYS
!KSEC1(17)= 0 && KSEC1(7)=182 =>  BUFR DRIFTING BUOYS
!WMO:
!KSEC1(17)= 25 && KSEC1(7)= 0 =>  BUOY OBSERVATION (BOUY)
            IF ( (KSEC1(7).EQ.181.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.182.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(17).EQ.25) ) THEN
              LBUOY = .TRUE.
              NBBUOY= NBBUOY+1
            ELSE
              LBUOY=.FALSE.
            END IF
          ELSE
!ECMWF:
!KSEC1(7)= 21 =>  DRIBU
            IF ( (KSEC1(7).EQ.21) ) THEN
              LBUOY = .TRUE.
              NBBUOY= NBBUOY+1
            ELSE
              LBUOY=.FALSE.
            END IF
          END IF
        END IF
! CHECK IF BUOY

        IF (.NOT.LBUOY) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        END IF
        IF(LNEWWMOBUFR) THEN
 ! GTS BUFR - USE INTERNATIONAL SUB-CATEGORY
          IF(KSEC1(17).EQ.25.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255))THEN
            IF( .NOT.SKIPTHIS ) NSUBMESS(KSEC1(17)+1)= NSUBMESS(KSEC1(17)+1)+1
          ELSE
            IF( .NOT.SKIPTHIS ) NSUBMESS(KSEC1(7)+1)= NSUBMESS(KSEC1(7)+1)+1
          ENDIF
        ELSE
          IF((KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255).AND.KSEC1(17).GT.0)THEN
            IF( .NOT.SKIPTHIS ) NSUBMESS(KSEC1(17)+1)= NSUBMESS(KSEC1(17)+1)+1
          ELSE
            IF( .NOT.SKIPTHIS ) NSUBMESS(KSEC1(7)+1)= NSUBMESS(KSEC1(7)+1)+1
          ENDIF
        ENDIF

!--------------------------------------------------------------------------

! DECODE COMPLETE BUFR REPORT

        IF( .NOT.SKIPTHIS ) THEN
          KEL=KVALS/KSEC3(3)
          IF(KEL.GT.KELEM) KEL=KELEM
          CALL BUFREX(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
     &                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
          IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN BUFREX IERR=',IERR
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
              AYEAR=IVERR
              AMONTH=IVERR
              ADAY=IVERR
              AHOUR=IVERR
              AMIN=IVERR
              IZTYPE=IVERR
              DO IELE=1,12
                J=IELE+(ISUB-1)*KEL
                IF( VALUES(J).LT.1.E+38 ) THEN
! GET STATION/PLATFORM INFORMATION
                  IF(LNEWWMOBUFR) THEN
                    IF( NTDEXP(IELE).EQ.1087) I_BL = NINT(VALUES(J))
                    IF( NTDEXP(IELE).EQ.2149) IZTYPE=NINT(VALUES(J))
                  ELSE
                    IF( NTDEXP(IELE).EQ.1005) I_BL = NINT(VALUES(J))
                    IF( NTDEXP(IELE).EQ.2001) IZTYPE=NINT(VALUES(J))
                  ENDIF
! GET DATE/TIME INFORMATION
                  IF( NTDEXP(IELE).EQ.4001) AYEAR=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4002) AMONTH=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4003) ADAY=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4004) AHOUR=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4005) AMIN =NINT(VALUES(J))
! LOOK FOR COARSE ACCURACY COORDINATES
                  IF( NTDEXP(IELE).EQ.5002) ZALAT=VALUES(J)
                  IF( NTDEXP(IELE).EQ.6002) ZALON=VALUES(J)
! PREFER HIGH ACCURACY COORDINATES'
                  IF( NTDEXP(IELE).EQ.5001) ZALAT=VALUES(J)
                  IF( NTDEXP(IELE).EQ.6001) ZALON=VALUES(J)
                END IF
              END DO ! IELE=1,21 -- LOOP THROUGH META DATA 
            END IF ! IF (.NOT.SKIPTHIS)
            IF (.NOT.SKIPTHIS) THEN
              IF(LDOMAINCHECK) THEN
! DOMAIN CHECK
                IF ( (ZALAT .LT. ZLATS) .OR. (ZALAT .GT.ZLATN) .OR. &
                & (ZALON .LT. ZLONW) .OR. (ZALON .GT. ZLONE) ) THEN
                  SKIPTHIS=.TRUE.
                  NSKIPPED(8) = NSKIPPED(8) + 1
                END IF
              END IF
            END IF ! IF (.NOT.SKIPTHIS)
            IF( .NOT.SKIPTHIS .AND. LBUOY ) THEN
! RE-INITIALIZE DATA-VARIABLES FOR EACH SUBSET
              NTOTAL=ZVERR ! TOTAL CLOUD COVER
              DD=ZVERR     ! WIND DIRECTION AT 10 m
              FF=ZVERR     ! WIND SPEED AT 10 m
              TT=ZVERR     ! TEMP AT 2 m
              TD=ZVERR     ! DEWPOINT TEMP AT 2m
              PP=ZVERR     ! PRESSURE REDUCED MSL
              PS=ZVERR     ! PRESSURE
              FOUND_ANY = .FALSE.
              DO IELE=11,NTDEXL
                J=IELE+(ISUB-1)*KEL
! CHECK IF BUOY REPORT FROM BUFR FEEDBACK 3DVAR FILE
                IF( NTDEXP(IELE).EQ.235000 .AND.&
     &              NTDEXP(IELE+1).EQ.001031       ) THEN
                  SKIPTHIS=.TRUE.
                  NSKIPPED(7) = NSKIPPED(7) + 1
                END IF
! EXTRACT REPORTED VALUES FROM BUOY REPORT
                IF( VALUES(J).LT.1.E+38 ) THEN
                  IF( LNEWWMOBUFR ) THEN
                    IF( NTDEXP(IELE).EQ.11001 ) THEN
                      FOUND_ANY = .TRUE.
                      DD = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.11002 ) THEN
                      FOUND_ANY = .TRUE.
                      FF = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12101 ) THEN
                      FOUND_ANY = .TRUE.
                      TT = VALUES(J) - 273.16
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12103 ) THEN
                      FOUND_ANY = .TRUE.
                      TD = VALUES(J) - 273.16
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10051 ) THEN
                      FOUND_ANY = .TRUE.
                      PP = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10004 ) THEN
                      FOUND_ANY = .TRUE.
                      PS = VALUES(J)/100.
                    ENDIF
                  ELSE
                    IF( NTDEXP(IELE).EQ.11011 ) THEN
                      FOUND_ANY = .TRUE.
                      DD = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.11012 ) THEN
                      FOUND_ANY = .TRUE.
                      FF = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12004 ) THEN
                      FOUND_ANY = .TRUE.
                      TT = VALUES(J) - 273.16
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12006 ) THEN
                      FOUND_ANY = .TRUE.
                      TD = VALUES(J) - 273.16
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10051 ) THEN
                      FOUND_ANY = .TRUE.
                      PP = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10004 ) THEN
                      FOUND_ANY = .TRUE.
                      PS = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.20010 ) THEN
                      FOUND_ANY = .TRUE.
                      NTOTAL = VALUES(J)
                    ENDIF
                  END IF ! IF( LNEWWMOBUFR )
                END IF ! IF( VALUES(J).LT.1.E+38 )
              END DO ! DO J=12,NTDEXL

              IF ( FOUND_ANY ) THEN
                J_STN=J_STN+1
                IF(LNEWWMOBUFR) THEN
! GTS BUFR - USE INTERNATIONAL SUB-CATEGORY
                  IF(KSEC1(17).EQ.25.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255))THEN
                    NOK(KSEC1(17)+1)=NOK(KSEC1(17)+1)+1
                  ELSE
                    NOK(KSEC1(7)+1)=NOK(KSEC1(7)+1)+1
                  ENDIF
                ELSE
                  IF((KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255).AND.KSEC1(17).GT.0)THEN
                    NOK(KSEC1(17)+1)=NOK(KSEC1(17)+1)+1
                  ELSE
                    NOK(KSEC1(7)+1)=NOK(KSEC1(7)+1)+1
                  ENDIF
                ENDIF
                IDATE(J_STN,1) = AYEAR
                IDATE(J_STN,2) = AMONTH
                IDATE(J_STN,3) = ADAY
                IDATE(J_STN,4) = AHOUR
                IDATE(J_STN,5) = AMIN
                IDATE(J_STN,6) = 0

                STNR_S(J_STN) = I_BL
                LAT_S(J_STN) = ZALAT
                LON_S(J_STN) = ZALON
                IGEO_S(J_STN) = IVERR
                NN_S(J_STN) = NTOTAL
                DD_S(J_STN) = DD
                FF_S(J_STN) = FF
                TT_S(J_STN) = TT 
                TD_S(J_STN) = TD
                PP_S(J_STN) = PP
                PS_S(J_STN) = PS
                ITYPE_S(J_STN) = 3
                IF ( IZTYPE < 1.e38 ) THEN
                  IF (IZTYPE.GE.0.AND.IZTYPE.LE.3) THEN
                    ITYPE_S(J_STN) = IZTYPE
                  END IF
                END IF
                HEIGHT_S(J_STN)=0.E+00
              ELSE
                NSKIPPED(9)=NSKIPPED(9)+1
                WRITE(NULOUT,*) '****************WARNING***************'
                WRITE(NULOUT,*) 'NO VALID DATA FOR MESG:', N_MESS, ISUB
                WRITE(NULOUT,*) 'CORRESPONDING TO STATION:', I_BL
              END IF ! IF (FOUND_ANY)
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

       END SUBROUTINE EXT_BUOY_BUFR

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE BUOY_REPORT(NTOT,NSYN,NVAL,NSKIP,NSTYPE,NYES,&
     & NOUT,CBUOY,LNEWWMOBUFR)

! REPORT NUMBER OF MESSAGES

      IMPLICIT NONE
      INTEGER :: NTOT,NSYN,NVAL,NOUT,NSKIP(10),NSTYPE(255),NYES(255)
      CHARACTER(len=*) :: CBUOY
      LOGICAL LNEWWMOBUFR

      INTEGER :: SKIPTOT,II

      SKIPTOT=0
      DO II=1,10
        SKIPTOT=SKIPTOT + NSKIP(II)
      END DO

      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '--------------------------------------'
      WRITE (NOUT,*) 'BUFR FILE: ',CBUOY
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) 'NUMBER OF TOTAL MESSAGES: ', NTOT
      WRITE (NOUT,*) 'NUMBER OF TOTAL BUOY    : ', NSYN
      WRITE (NOUT,*) 'NUMBER OF VALID BUOY    : ', NVAL
      IF(LNEWWMOBUFR)THEN
        WRITE (NOUT,*) 'NUMBER OF TOTAL GTS BUFR BUOYS         : ', NSTYPE(25+1)
        WRITE (NOUT,*) 'NUMBER OF VALID GTS BUFR BUOYS         : ', NYES(25+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL BUFR MOORED BUOYS      : ', NSTYPE(181+1)
        WRITE (NOUT,*) 'NUMBER OF VALID BUFR MOORED BUOYS      : ', NYES(181+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL BUFR MOORED BUOYS      : ', NSTYPE(182+1)
        WRITE (NOUT,*) 'NUMBER OF VALID BUFR MOORED BUOYS      : ', NYES(182+1)
      ELSE
        WRITE (NOUT,*) 'NUMBER OF TOTAL DRIBU                  : ', NSTYPE(21+1)
        WRITE (NOUT,*) 'NUMBER OF VALID DRIBU                  : ', NYES(21+1)
      ENDIF
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '--------------------------------------'
      WRITE (NOUT,*) ' '

      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
      WRITE (NOUT,*) '   SKIPPED BUOY OBSERVATIONS REPORT    '
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
      WRITE (NOUT,*) 'NOT BUOY OBS      = ', NSKIP(2)
      WRITE (NOUT,*) 'ERROR IN BUFREX   = ', NSKIP(3)
      WRITE (NOUT,*) 'ERROR IN BUSEL    = ', NSKIP(4)
      WRITE (NOUT,*) 'DATE/TIME CHECK   = ', NSKIP(5)
      WRITE (NOUT,*) 'HEIGHT CHECK      = ', NSKIP(6)
      WRITE (NOUT,*) '3DVAR FEEDBACK    = ', NSKIP(7)
      WRITE (NOUT,*) 'DOMAIN CHECK      = ', NSKIP(8)
      WRITE (NOUT,*) 'NO VALID DATA     = ', NSKIP(9)
      WRITE (NOUT,*) '--------------------------------- '
      WRITE (NOUT,*) 'TOTAL SKIPPED     = ', SKIPTOT
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
      WRITE (NOUT,*) ' '

      END SUBROUTINE BUOY_REPORT


!-------------------------------------------------------------------------

