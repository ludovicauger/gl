SUBROUTINE EXT_SYNOP_BUFR(N_DIM_S,LAT_S,LON_S,CSTNR_S,ITYPE_S,&
                 &       IGEO_S,HEIGHT_S,PP_S,PS_S,TT_S,TD_S,&
                 &       DD_S,FF_S,NN_S,RR_S,SN_S,ITOTNUM,IDATE,&
                 &       LNEWWMOBUFR,&
                 &       CSYNOP_BUFR,IERROR,CLDATE,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE)

!
!     EXT_SYNOP_BUFR
!
!     Extraction of SYNOP DATA in BUFR FORMAT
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
!      Andrea Storto, May 2007 - Use of global variables
!                                Support for ship
!      R. Randriamampianina, October 2008 - Add extraction
!                                of total snow depth
!       
!

      IMPLICIT NONE

! INPUT AND OUTPUT PARAMETERS

      INTEGER :: N_DIM_S

      INTEGER :: IDATE(N_DIM_S,6)

      INTEGER :: STNR_S,N_TOT_MESS,IGEO_S(N_DIM_S),ITYPE_S(N_DIM_S)

      REAL :: NN_S(N_DIM_S),DD_S(N_DIM_S),FF_S(N_DIM_S),&
      &       TT_S(N_DIM_S),TD_S(N_DIM_S),PP_S(N_DIM_S),&
      &       PS_S(N_DIM_S),RR_S(N_DIM_S),LAT_S(N_DIM_S),&
      &       LON_S(N_DIM_S),HEIGHT_S(N_DIM_S),SN_S(N_DIM_S)
      CHARACTER(LEN=5) :: CSTNR_S(N_DIM_S),CSTNR

      LOGICAL :: LNEWWMOBUFR

      INTEGER :: IERROR, ITOTNUM
      CHARACTER(LEN=*) :: CSYNOP_BUFR


!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      INTEGER :: YEAR,MONTH,DAY,HOUR
      INTEGER :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      CHARACTER(len=10) :: CLDATE

      INTEGER :: STNR,NBSYNOP,N_MESS,NBSHIP,NSUBMESS(255),NOK(255)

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
      REAL*8 :: NTOTAL,DD,FF,TT,TD,PP,PS,RR,FI,PRES,NTYPE,SN
!---
      CHARACTER(len=64) :: CNAMES(KELEM)

      INTEGER :: IQCFIS
      INTEGER,PARAMETER :: JPELEM=20000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,I_NR,IJK

      LOGICAL :: SKIPTHIS
      INTEGER :: NSKIPPED(10)

      INTEGER :: ISUB,ISUBSET
      INTEGER :: IELE, KEL
      INTEGER :: J,J_STN,J_L,IERR,JLEV,NLEV_OBS
      INTEGER :: IZTYPE

      LOGICAL :: LSYNOP,LTEMP,FOUND_ANY,LBUFRVERBOSE,LSHIP

      REAL :: ZALAT,ZALON,ZHEIGHT
 
      INTEGER :: NULOUT, NULVERBOSE
      LOGICAL :: LIERR,LDEBUG
 
      REAL :: ZVERR
      INTEGER :: IVERR
      INTEGER :: NCONFIG 

      REAL :: ZALTLIMIT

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
      NBSYNOP = 0
      NBSHIP = 0
      N_MESS  = 0
      NSUBMESS = 0
      NOK=0
      NSKIPPED(:)=0
     
      ZALTLIMIT=10000.0 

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
      WRITE(NULOUT,*) 'DOMAIN CHECK FOR ',CSYNOP_BUFR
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

      INQUIRE(file=CSYNOP_BUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
        WRITE(NULOUT,'(3A)') 'BUFR INPUT', CSYNOP_BUFR, 'NOT FOUND'
        STOP 'BUFR INPUT FILE NOT FOUND'
      END IF

      IF (  trim(CSYNOP_BUFR) .eq. 'synop') then
        NCONFIG=1
      ELSE IF ( trim(CSYNOP_BUFR) .eq. 'ship') then
        NCONFIG=2
      ELSE
        WRITE(NULOUT,*) 'NCONFIG: ',NCONFIG
        STOP 'ERROR IN EXT_SYNOP_BUFR: NCONFIG'
      ENDIF

      CMODE = 'R'
      WRITE(NULOUT,*)'OPEN:',CSYNOP_BUFR
      CALL PBOPEN(IPOINT,CSYNOP_BUFR,CMODE,IERR)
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

        LSYNOP = .FALSE.
        LSHIP = .FALSE.

        CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)
        IF( IERR.EQ.-1 ) THEN
          CALL PBCLOSE(IPOINT,IERR)
          IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
            STOP 'PBCLOSE ERROR'
          END IF
          ITOTNUM = J_STN
          CALL SYNOP_REPORT(N_MESS,NBSYNOP,NBSHIP,ITOTNUM,NSKIPPED,&
         & NSUBMESS,NOK,NULOUT,CSYNOP_BUFR,NCONFIG,LNEWWMOBUFR)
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
        ELSE IF( KSEC1(6).EQ.0 ) THEN ! BUFR TYPE => SURFACE DATA - LAND
          IF( LNEWWMOBUFR ) THEN
!ECMWF:
!KSEC1(17)= 0 && KSEC1(7)=170 =>   BUFR LAND SYNOP
!KSEC1(17)= 0 && KSEC1(7)=172 =>   BUFR LAND SYNOP 2
!KSEC1(17)= 0 && KSEC1(7)=176 =>   BUFR LAND SYNOP WMO Region 6
!KSEC1(17)= 0 && KSEC1(7)=178 =>   BUFR LAND SYNOP 1 HOURLY 
!WMO:
!KSEC1(17)= 0 && KSEC1(7)=  0 =>   GTS BUFR SYNOP AT 01,02,04,05,...
!KSEC1(17)= 1 && KSEC1(7)=  0 =>   GTS BUFR SYNOP AT 03,09,15,21
!KSEC1(17)= 2 && KSEC1(7)=  0 =>   GTS BUFR SYNOP AT 00,06,12,18
            IF ( (KSEC1(7).EQ.170.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.172.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.176.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.178.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.0.AND.KSEC1(17).EQ.0) .OR.&
     &           (KSEC1(7).EQ.0.AND.KSEC1(17).EQ.1) .OR.&
     &           (KSEC1(7).EQ.0.AND.KSEC1(17).EQ.2) ) THEN
              LSYNOP = .TRUE.
              NBSYNOP = NBSYNOP + 1
            ELSE
              LSYNOP=.FALSE.
            ENDIF
!ECMWF:
!KSEC1(7)=180 =>   BUFR SHIP SYNOP
            IF ( KSEC1(7) .EQ. 180) THEN 
              LSHIP =.TRUE.
              NBSHIP=NBSHIP+1
            ELSE
              LSHIP =.FALSE.
            ENDIF
          ELSE
           LSYNOP = .TRUE.
!ECMWF:
!KSEC1(7)=1   =>   MANUAL LAND SYNOP
!KSEC1(7)=3   =>   AUTOMATIC LAND SYNOP 
           IF ( KSEC1(7) .NE. 1 .AND. KSEC1(7) .NE. 3) THEN
              LSYNOP=.FALSE.
           ELSE
              NBSYNOP = NBSYNOP + 1
            ENDIF
          ENDIF
        ELSE IF( KSEC1(6).EQ.1 ) THEN ! BUFR TYPE => SHIP
          LSHIP=.TRUE.
!ECMWF:
!KSEC1(7)=9   =>   ABBREVIATED SYNOP
!KSEC1(7)=11  =>   SHIP
!KSEC1(7)=13  =>   AUTOMATIC SHIP
!KSEC1(7)=19  =>   REDUCED SHIP 
          IF ( (KSEC1(7) .NE. 9) .AND. (KSEC1(7) .NE. 11) .AND. &
             & (KSEC1(7) .NE. 13) .AND. (KSEC1(7) .NE. 19) ) THEN       
            LSHIP =.FALSE.
          ELSE
            NBSHIP=NBSHIP+1
          ENDIF
        END IF
! CHECK IF SYNOP/SHIP

        IF (.NOT.LSYNOP .AND. NCONFIG .EQ. 1) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        END IF
        IF (.NOT.LSHIP .AND. NCONFIG .EQ. 2) THEN
          SKIPTHIS = .TRUE.
          NSKIPPED(2) = NSKIPPED(2) + 1
        END  IF
        IF(LNEWWMOBUFR) THEN
 ! GTS BUFR - USE INTERNATIONAL SUB-CATEGORY
          IF(KSEC1(17).LT.3.AND.(KSEC1(7).LT.3.OR.KSEC1(7).EQ.255))THEN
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
              I_NR=IVERR
              CSTNR=''
              AYEAR=IVERR
              AMONTH=IVERR
              ADAY=IVERR
              AHOUR=IVERR
              AMIN=IVERR
              IZTYPE=IVERR
              ZHEIGHT=ZVERR
              DO IELE=1,21
                J=IELE+(ISUB-1)*KEL
                IF( VALUES(J).LT.1.E+38 ) THEN
! GET STATION/PLATFORM INFORMATION
                  IF (NCONFIG.eq.1) THEN
                    IF( NTDEXP(IELE).EQ.1001) I_BL = NINT(VALUES(J))
                    IF( NTDEXP(IELE).EQ.1002) I_NR = NINT(VALUES(J))
                  ELSE IF (NCONFIG.eq.2) THEN
                    IF( NTDEXP(IELE).EQ.1002) CSTNR = CVALS(J)
                  END IF
! GET DATE/TIME INFORMATION
                  IF( NTDEXP(IELE).EQ.4001) AYEAR=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4002) AMONTH=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4003) ADAY=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4004) AHOUR=NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.4005) AMIN =NINT(VALUES(J))
                  IF( NTDEXP(IELE).EQ.2001) IZTYPE=NINT(VALUES(J))

                  IF (NCONFIG .EQ. 1) THEN
! GET AND CHECK HEIGHT (OF STATION) VALUE SYNOP
                    IF( LNEWWMOBUFR ) THEN
                      IF( NTDEXP(IELE).EQ.7031) ZHEIGHT=VALUES(J)
                    ELSE
                      IF( NTDEXP(IELE).EQ.7001) ZHEIGHT=VALUES(J)
                    ENDIF
                  END IF
                  IF (NCONFIG .EQ. 2) THEN
! CHECK HEIGHT VALUE SHIP
                    IF( LNEWWMOBUFR ) THEN
                      IF( NTDEXP(IELE).EQ.7031) ZHEIGHT=VALUES(J)
                    ENDIF
                  END IF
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

            IF (.NOT.SKIPTHIS) THEN
              IF (NCONFIG .EQ. 1) THEN
! CHECK HEIGHT (OF STATION) VALUE SYNOP
                IF ( ZHEIGHT > ZALTLIMIT ) THEN
                  SKIPTHIS = .TRUE.
                  NSKIPPED(6) = NSKIPPED(6) + 1
                END IF
              END IF
              IF (NCONFIG .EQ. 2) THEN
! CHECK HEIGHT VALUE SHIP
                IF( LNEWWMOBUFR ) THEN
                  IF ( ZHEIGHT > ZALTLIMIT ) THEN
                    ZHEIGHT=0.0E+00
                  END IF
                ELSE
                  ZHEIGHT=0.0E+00
                ENDIF
              END IF
            END IF ! IF (.NOT.SKIPTHIS)
            IF( .NOT.SKIPTHIS ) THEN
! RE-INITIALIZE DATA-VARIABLES FOR EACH SUBSET
              NTOTAL=ZVERR ! TOTAL CLOUD COVER
              DD=ZVERR     ! WIND DIRECTION AT 10 m
              FF=ZVERR     ! WIND SPEED AT 10 m
              TT=ZVERR     ! TEMP AT 2 m
              TD=ZVERR     ! DEWPOINT TEMP AT 2m
              PP=ZVERR     ! PRESSURE REDUCED MSL
              PS=ZVERR     ! PRESSURE
              RR=ZVERR     ! TOTAL PRECIP PAST 12H
              SN=ZVERR     ! TOTAL SNOW DEPTH
              FOUND_ANY = .FALSE.
              DO IELE=12,NTDEXL
                J=IELE+(ISUB-1)*KEL
! CHECK IF SYNOP REPORT FROM BUFR FEEDBACK 3DVAR FILE
                IF( NTDEXP(IELE).EQ.235000 .AND.&
     &              NTDEXP(IELE+1).EQ.001031       ) THEN
                  SKIPTHIS=.TRUE.
                  NSKIPPED(7) = NSKIPPED(7) + 1
                END IF
! EXTRACT REPORTED VALUES FROM SYNOP REPORT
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
                    IF( NTDEXP(IELE).EQ.12101.AND.VALUES(J).GT.0.1E+00)THEN
                      FOUND_ANY = .TRUE.
                      TT = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12103.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      TD = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10051.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      PP = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10004.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      PS = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.20010 ) THEN
                      FOUND_ANY = .TRUE.
                      NTOTAL = VALUES(J)
                    ENDIF
! FOR CONSISTENCY, ACC.RAIN PAST 12 HOURS IS KEPT
! BY THE WAY STANDARD BUFR-SYNOP CONTAIN ACC.RAIN PAST 24 HOURS
                    IF( NTDEXP(IELE).EQ.13022 ) THEN
                      FOUND_ANY = .TRUE.
                      RR = VALUES(J)
                    END IF
                    IF( NTDEXP(IELE).EQ.13013 ) THEN
                      FOUND_ANY = .TRUE.
                      SN = VALUES(J)
                    END IF
                  ELSE
                    IF( NTDEXP(IELE).EQ.11011 ) THEN
                      FOUND_ANY = .TRUE.
                      DD = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.11012 ) THEN
                      FOUND_ANY = .TRUE.
                      FF = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12004.AND.VALUES(J).GT.0.1E+00)THEN
                      FOUND_ANY = .TRUE.
                      TT = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.12006.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      TD = VALUES(J)
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10051.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      PP = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.10004.AND.VALUES(J).GT.0.1E+00) THEN
                      FOUND_ANY = .TRUE.
                      PS = VALUES(J)/100.
                    ENDIF
                    IF( NTDEXP(IELE).EQ.20010 ) THEN
                      FOUND_ANY = .TRUE.
                      NTOTAL = VALUES(J)
                    ENDIF
! FOR CONSISTENCY, ACC.RAIN PAST 12 HOURS IS KEPT
! BY THE WAY STANDARD BUFR-SYNOP CONTAIN ACC.RAIN PAST 24 HOURS
                    IF( NTDEXP(IELE).EQ.13022 ) THEN
                      FOUND_ANY = .TRUE.
                      RR = VALUES(J)
                    END IF
                    IF( NTDEXP(IELE).EQ.13013 ) THEN
                      FOUND_ANY = .TRUE.
                      SN = VALUES(J)
                    END IF
                  END IF ! IF( LNEWWMOBUFR ) 
                END IF ! IF( VALUES(J).LT.1.E+38 )
              END DO ! DO J=12,NTDEXL

              IF ( FOUND_ANY ) THEN
                J_STN=J_STN+1
                IF(LNEWWMOBUFR) THEN
! GTS BUFR - USE INTERNATIONAL SUB-CATEGORY
                  IF(KSEC1(17).LT.3.AND.(KSEC1(7).LT.3.OR.KSEC1(7).EQ.255))THEN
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
 
                IF (NCONFIG.eq.1) THEN
                  STNR_S = 1000*I_BL + I_NR
                  WRITE(CSTNR,'(I5.5)') STNR_S
                  CSTNR_S(J_STN) = CSTNR
                ELSE IF (NCONFIG.eq.2) THEN
                  CSTNR_S(J_STN) = CSTNR
                END IF
                LAT_S(J_STN) = ZALAT
                LON_S(J_STN) = ZALON
                IGEO_S(J_STN) = IVERR
                NN_S(J_STN) = NTOTAL
                DD_S(J_STN) = DD
                FF_S(J_STN) = FF
                IF(TT .LT. 10000) THEN
                  TT_S(J_STN) = TT - 273.16
                ELSE
                  TT_S(J_STN) = TT
                ENDIF
                IF(TD .LT. 10000) THEN
                 TD_S(J_STN) = TD - 273.16
                ELSE
                  TD_S(J_STN) = TD
                ENDIF
                PP_S(J_STN) = PP
                PS_S(J_STN) = PS
                RR_S(J_STN) = RR
                SN_S(J_STN) = SN
                IF ( IZTYPE .GE. 0 .AND. IZTYPE .LE. 3) THEN
                  ITYPE_S(J_STN) = IZTYPE
                ELSE
                  ITYPE_S(J_STN) = 3
                END IF
                HEIGHT_S(J_STN)=ZHEIGHT
              ELSE
                NSKIPPED(9)=NSKIPPED(9)+1
                IF (NCONFIG.eq.1) THEN
                  STNR_S = 1000*I_BL + I_NR
                  WRITE(CSTNR,'(I5.5)') STNR_S
                END IF
                WRITE(NULOUT,*) '****************WARNING***************'
                WRITE(NULOUT,*) 'NO VALID DATA FOR MESG:', N_MESS, ISUB
                IF (NCONFIG.EQ.1) THEN
                  WRITE(NULOUT,*) '               STATION:', &
                  & CSTNR
                ELSE IF (NCONFIG.EQ.2) THEN
                  WRITE(NULOUT,*) '              PLATFORM:', CSTNR
                END IF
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

       END SUBROUTINE EXT_SYNOP_BUFR

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE SYNOP_REPORT(NTOT,NSYN,NSHIP,NVAL,NSKIP,NSTYPE,NYES,&
      & NOUT,CSYNOP,NCONF,LNEWWMOBUFR)

! REPORT NUMBER OF MESSAGES

      IMPLICIT NONE
      INTEGER :: NTOT,NSYN,NVAL,NOUT,NSKIP(10),NSTYPE(255),NYES(255)
      INTEGER :: NCONF,NSHIP
      CHARACTER(len=*) :: CSYNOP
      LOGICAL LNEWWMOBUFR

      INTEGER :: SKIPTOT,II

      SKIPTOT=0
      DO II=1,10
        SKIPTOT=SKIPTOT + NSKIP(II)
      END DO

      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '--------------------------------------'
      WRITE (NOUT,*) 'BUFR FILE: ',csynop
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*)  'NUMBER OF TOTAL MESSAGES               : ', NTOT
      IF (NCONF.EQ.1) THEN
        WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP MESSAGES         : ', NSYN
        WRITE (NOUT,*) 'NUMBER OF VALID SYNOP OBSERVATIONS     : ', NVAL
        IF(LNEWWMOBUFR)THEN 
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND GTS BUFR H  : ', NSTYPE(0+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND GTS BUFR H  : ', NYES(0+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND GTS BUFR I  : ', NSTYPE(1+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND GTS BUFR I  : ', NYES(1+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND GTS BUFR M  : ', NSTYPE(2+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND GTS BUFR M  : ', NYES(2+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND BUFR        : ', NSTYPE(170+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND BUFR        : ', NYES(170+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND BUFR 2      : ', NSTYPE(172+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND BUFR 2      : ', NYES(172+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND BUFR RA VI  : ', NSTYPE(176+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND BUFR RA VI  : ', NYES(176+1)
        ELSE
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP LAND             : ', NSTYPE(1+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP LAND             : ', NYES(1+1)
          WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP AUTO             : ', NSTYPE(3+1)
          WRITE (NOUT,*) 'NUMBER OF VALID SYNOP AUTO             : ', NYES(3+1)
        ENDIF
      ELSE IF (NCONF.eq.2) THEN
        WRITE (NOUT,*) 'NUMBER OF TOTAL SHIP                   : ', NSHIP
        WRITE (NOUT,*) 'NUMBER OF VALID SHIP                   : ', NVAL
        WRITE (NOUT,*) 'NUMBER OF TOTAL SHIP ABBR.             : ', NSTYPE(9+1)
        WRITE (NOUT,*) 'NUMBER OF VALID SHIP ABBR.             : ', NYES(9+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL SYNOP SHIP             : ', NSTYPE(11+1)
        WRITE (NOUT,*) 'NUMBER OF VALID SYNOP SHIP             : ', NYES(11+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL AUTO SHIP              : ', NSTYPE(13+1)
        WRITE (NOUT,*) 'NUMBER OF VALID AUTO SHIP              : ', NYES(13+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL SHIP REDUCED           : ', NSTYPE(19+1)
        WRITE (NOUT,*) 'NUMBER OF VALID SHIP REDUCED           : ', NYES(19+1)
        WRITE (NOUT,*) 'NUMBER OF TOTAL SHIP BUFR              : ', NSTYPE(180+1)
        WRITE (NOUT,*) 'NUMBER OF VALID SHIP BUFR              : ', NYES(180+1)
      END IF
      WRITE (NOUT,*) '--------------------------------------'
      WRITE (NOUT,*) ' '

      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
      WRITE (NOUT,*) '   SKIPPED OBSERVATIONS REPORT    '
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) ' '
      WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
      WRITE (NOUT,*) 'NOT SYNOP OBS     = ', NSKIP(2)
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

      END SUBROUTINE SYNOP_REPORT


!-------------------------------------------------------------------------
