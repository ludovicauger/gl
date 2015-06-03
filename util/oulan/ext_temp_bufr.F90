      SUBROUTINE EXT_TEMP_BUFR(N_DIM_T,HEIGHT_T,LAT_T,LON_T,CSTNR_T,&
                 &       INBNIV_T,IP_T,IGEO_T,ITT_T,ITD_T,&
                 &       IDD_T,IFF_T,ISGN_T,&
                 &       ILT_T,ILN_T,&
                 &       IDATE,LNEWWMOBUFR,&
                 &       ITYPSTA_T,ITOTNUM,IERROR,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE,CLDATE,&
                 &       CBUFR)

!
!     EXT_TEMP_BUFR
!
!     Extraction of TEMP DATA in BUFR FORMAT
!
!     Called by: EXT_LAM_TEMP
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
!       READ_ELEV
!       ELEVATION
!
!      Environment:
!
!
!      Author: Andrea Storto - Jan 2007
!
!
!

      IMPLICIT NONE

! INPUT AND OUTPUT PARAMETERS

      INTEGER, PARAMETER :: N_MAX_LEVS=12000
      INTEGER :: N_DIM_T

      INTEGER :: IDATE(N_DIM_T,6)


      INTEGER :: N_TOT_MESS,IJ
      REAL :: HEIGHT
      REAL :: LAT_T(N_DIM_T),LON_T(N_DIM_T),HEIGHT_T(N_DIM_T)
      INTEGER :: INBNIV_T(N_DIM_T),ITYPSTA_T(N_DIM_T)

      INTEGER :: IP_T(N_DIM_T,N_MAX_LEVS),IGEO_T(N_DIM_T,N_MAX_LEVS),&
                 & ITT_T(N_DIM_T,N_MAX_LEVS),ITD_T(N_DIM_T,N_MAX_LEVS),&
                 & IDD_T(N_DIM_T,N_MAX_LEVS),IFF_T(N_DIM_T,N_MAX_LEVS),&
                 & ISGN_T(N_DIM_T,N_MAX_LEVS),ILT_T(N_DIM_T,N_MAX_LEVS),&
                 & ILN_T(N_DIM_T,N_MAX_LEVS)
      LOGICAL :: LNEWWMOBUFR

      INTEGER :: IERROR, ITOTNUM, ILEVOK
      CHARACTER(len=*) :: CBUFR

!-----------------------------------------------------------------------

      
! LOCAL DECLARATIONS

      REAL,PARAMETER :: ZMINPRESS=10.

      INTEGER :: YEAR,MONTH,DAY,HOUR,NNSTATID
      INTEGER :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      INTEGER :: ISTART,ISTEP,N_MESS

      LOGICAL :: LDEBUG
      LOGICAL :: LTEMPL,LTEMPS,LTEMPM,LTEMPD
      CHARACTER(len=10) :: CLDATE

      INTEGER,PARAMETER :: NSTDLEV=19
      REAL    :: ZPSTD(NSTDLEV)
      LOGICAL :: LSTD_AL
      INTEGER :: KKK
      REAL,PARAMETER :: ZEPS=1.0E+00



      INTEGER :: STNR,NTEMP_SPEC

      CHARACTER(len=1) :: CMODE

      CHARACTER(len=5) :: CSTNR, CSTNR_T(N_DIM_T)

      INTEGER :: IPOINT,II,IZALT,III,JJJ,NACTLEV

      LOGICAL :: LREADNEXT

      INTEGER,PARAMETER :: IDIM=200000

      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)
      INTEGER :: IJK

#include "oulan_yombufr.h"
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=64000
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=640000
      CHARACTER(len=80) ::  CVALS(KVALS)

!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS)
      REAL*8,DIMENSION(N_MAX_LEVS):: DD,FF,TT,TD,PS,GP,LT,LN,TM
      INTEGER,DIMENSION(N_MAX_LEVS) :: NSIGN
!---
      CHARACTER(len=64) :: CNAMES(KELEM)
      INTEGER :: IQCFIS
      INTEGER,PARAMETER :: JPELEM=320000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR
      INTEGER :: I_BL,I_NR

      LOGICAL :: LSFC,LSTD,LTRP,LMAW,LTEM,LHUM,LWIN,LTOW,LNAT,LMIS
      INTEGER :: NSFC,NSTD,NTRP,NMAW,NTEM,NHUM,NWIN,NTOW,NNAT,NMIS

      LOGICAL :: SKIPTHIS,LEVSURF,SKIPTHISLEV,LEVTOOH,LMAXWOVER

      INTEGER :: J,J_TTN,J_L,IERR,JLEV,NLEV_OBS

      LOGICAL :: LTEMP,FOUND_ANY,LBUFRVERBOSE

      INTEGER :: NULOUT
      INTEGER :: NULMVU
      LOGICAL :: LIERR

      REAL :: ZVERR
      INTEGER :: IVERR

      INTEGER :: NCONFIG
      INTEGER :: ITYPE


      INTEGER :: NSKIPPED(10)

      REAL,PARAMETER ::  GRAVIT=9.80665

      LOGICAL :: LDOMAINCHECK
      REAL :: ZLATS,ZLATN, ZLONW, ZLONE
      INTEGER,EXTERNAL :: ELEVATION
      INTEGER :: HELEV(6074),AELEV(6074)
      CHARACTER(len=5) :: INDICEDB(6074),CWMOID
      CHARACTER(len=5) :: CLATLON

      INTEGER :: NLISTLEVELS(N_MAX_LEVS)

      REAL :: ZALTLIMIT,ZALAT,ZALON

      INTEGER :: NREC
      CHARACTER(len=6) :: YARG1, YARG2

!--------------------------------------------------------------------------

! INITIALIZE CONSTANTS

      IDIMC = 8*IDIM

      NULOUT=6

      IERROR = 0

      J_TTN   = 0
      N_MESS  = 0
      NSKIPPED = 0
      NTEMP_SPEC =0


      ZALTLIMIT=2.0E+03

      ZVERR=999999.0
      IVERR=INT(ZVERR)

      CALL GETENV('LBUFRDEBUGTEMP',YARG1)
      LDEBUG = ( YARG1 == '1' )

      CALL GETENV('DEBUGMESS',YARG2)
      NREC=36
      IF ( TRIM(YARG2) /= '' ) READ(YARG2,*) NREC

      SELECT CASE(trim(CBUFR))

             CASE('temp')
                 NCONFIG=1 
             CASE('temps')
                 NCONFIG=2 
             CASE('tempd')
                 NCONFIG=3 
             CASE('tempm')
                 NCONFIG=4 
             CASE DEFAULT
                 WRITE(6,*) 'FILE ',trim(CBUFR),' UNKNOWN'
                 STOP 'ERROR IN EXT_TEMP_BUFR'

      END SELECT
      
      LDOMAINCHECK=.TRUE.

        WRITE(NULOUT,*) '#---------------------------------------------#'
        WRITE(NULOUT,*) 'DOMAIN CHECK FOR TEMP'
        WRITE(NULOUT,*) 'MINLAT: ', ZLATS,'MAXLAT: ',ZLATN
        WRITE(NULOUT,*) 'MINLON: ', ZLONW,'MAXLON: ',ZLONE
        WRITE(NULOUT,*) '#---------------------------------------------#'

        IF ( (ZLATN-ZLATS .LT. 0.0 ) .OR. (ZLONE - ZLONW .LT. 0.0) .OR. &
        &  (ZLATN.GT.90.) .OR. (ZLATS.LT.-90.) .OR. &
        &  (ZLONW.LT.-180.) .OR. (ZLONE .GT. 180.) ) THEN

               WRITE(NULOUT,*) 'DOMAIN CHECK SKIPPED: NOT VALID PARAMETERS'
               LDOMAINCHECK = .FALSE.

        END IF

      IF ( LEN(trim(CLDATE)).LT.10 ) STOP 'SYNOPTIC_DATE not set'

      READ(CLDATE,'(I4)') YEAR
      READ(CLDATE,'(4X,I2)') MONTH
      READ(CLDATE,'(6X,I2)') DAY
      READ(CLDATE,'(8X,I2)') HOUR

      WRITE(NULOUT,*) 'READING TEMP BUFR FILE FOR DATE:'
      WRITE(NULOUT,'(X,A,I4,A,I2.2,A,I2.2,A,I2.2)') 'YEAR: ', YEAR, ' - MONTH: ',&
      & MONTH, ' - DAY: ',DAY, ' - HOUR: ',HOUR

      IF ( (YEAR.EQ.0).OR.(MONTH.EQ.0).OR.(DAY.EQ.0) ) THEN
         STOP 'SYNOPTIC_DATE not set'
      END IF


DO IJK=1,N_DIM_T
      IDATE(IJK,1) = YEAR
      IDATE(IJK,2) = MONTH
      IDATE(IJK,3) = DAY
      IDATE(IJK,4) = HOUR
      IDATE(IJK,5) = 0
      IDATE(IJK,6) = 0
END DO

!---- These are the standard pressure levels

      ZPSTD( 1) = 100000.
      ZPSTD( 2) =  95000.
      ZPSTD( 3) =  92500.
      ZPSTD( 4) =  90000.
      ZPSTD( 5) =  85000.
      ZPSTD( 6) =  70000.
      ZPSTD( 7) =  60000.
      ZPSTD( 8) =  50000.
      ZPSTD( 9) =  40000.
      ZPSTD(10) =  30000.
      ZPSTD(11) =  25000.
      ZPSTD(12) =  20000.
      ZPSTD(13) =  15000.
      ZPSTD(14) =  10000.
      ZPSTD(15) =   7000.
      ZPSTD(16) =   5000.
      ZPSTD(17) =   3000.
      ZPSTD(18) =   2000.
      ZPSTD(19) =   1000.


!--------------------------------------------------------------------------

! OPEN THE BUFR FILE

      INQUIRE(file=CBUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
          STOP 'BUFR INPUT FILE NOT FOUND'
      END IF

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
!------------------------------------------------------------------------

! READ BUFR RECORD, RETURN IF END OF FILE OR READING ERROR

         LTEMP = .FALSE.

         CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)

         IF( IERR.EQ.-1 ) THEN
            CALL PBCLOSE(IPOINT,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
               STOP 'PBCLOSE ERROR'
            END IF

            ITOTNUM = J_TTN
            CALL TEMP_REPORT(N_MESS,ITOTNUM,NSKIPPED,NTEMP_SPEC,&
          & NCONFIG,CBUFR,NULOUT)
            RETURN

         ELSE IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBBUFR IERR=',IERR
            IERROR = -1
            RETURN
         END IF

            N_MESS=N_MESS + 1

! print verbose output for message number NREC
           LBUFRVERBOSE = (N_MESS == NREC .AND. LDEBUG)

!--------------------------------------------------------------------------

! DECODE BUFR SECTION 0-2 AND CHECK OBSERVATION TYPE

         CALL BUS012(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,IERR)

         SKIPTHIS = .FALSE.

         LTEMP  = .FALSE.
         LTEMPL = .FALSE.
         LTEMPS = .FALSE.
         LTEMPM = .FALSE.
         LTEMPD = .FALSE.

         IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN BUS012 IERR=',IERR
            SKIPTHIS = .TRUE.
            NSKIPPED(1) = NSKIPPED(1) + 1
         ELSE IF( .NOT. LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.101 ) THEN
            LTEMP = .TRUE.
            LTEMPL = .TRUE.
         ELSE IF( .NOT. LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.102 ) THEN
            LTEMP = .TRUE.
            LTEMPS = .TRUE.
         ELSE IF( .NOT. LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.103 ) THEN
            LTEMP = .TRUE.
            LTEMPD = .TRUE.
         ELSE IF( .NOT. LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.106 ) THEN
            LTEMP = .TRUE.
            LTEMPM = .TRUE.
         ELSE IF( LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.109 ) THEN
            LTEMP = .TRUE.
            LTEMPL = .TRUE.
         ELSE IF( LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.111 ) THEN
            LTEMP = .TRUE.
            LTEMPS = .TRUE.
         ELSE IF( LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(17).EQ.4) THEN
            LTEMP = .TRUE.
            LTEMPL = .TRUE.
         ELSE IF( LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(17).EQ.5) THEN
            LTEMP = .TRUE.
            LTEMPS = .TRUE.
         ELSE IF( LNEWWMOBUFR .AND. KSEC1(6).EQ.2 .AND. KSEC1(17).EQ.6) THEN
            LTEMP = .TRUE.
            LTEMPM = .TRUE.
         END IF


! CHECK IF TEMP

         IF (.NOT.LTEMPL .AND. NCONFIG .EQ. 1) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF

         IF (.NOT.LTEMPS .AND. NCONFIG .EQ. 2) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF

         IF (.NOT.LTEMPD .AND. NCONFIG .EQ. 3) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF
         
         IF (.NOT.LTEMPM .AND. NCONFIG .EQ. 4) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF

         IF (.NOT.SKIPTHIS) NTEMP_SPEC= NTEMP_SPEC+1

!--------------------------------------------------------------------------

! DECODE COMPLETE BUFR REPORT

         IF( .NOT.SKIPTHIS ) THEN

            CALL BUFREX(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
     &                  KELEM,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN BUFREX IERR=',IERR
               SKIPTHIS = .TRUE.
               NSKIPPED(3) = NSKIPPED(3) + 1
            END IF

         END IF
!-------------------------------------------------------------------------

! CREATE EXPANDED DESCRIPTORS LIST

         IF( .NOT.SKIPTHIS ) THEN

            CALL BUSEL(NTDLEN,NTDLST,NTDEXL,NTDEXP,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN BUSEL IERR=',IERR
               SKIPTHIS = .TRUE.
               NSKIPPED(4) = NSKIPPED(4) + 1
            END IF

         END IF

!-------------------------------------------------------------------------

! VERBOSE_OUTPUT
             IF ( LDEBUG ) THEN
               WRITE(*,*) 'RECORD NUMBER: ',N_MESS
             ENDIF
             IF(LBUFRVERBOSE) THEN
               CALL BUPRS0(KSEC0)
               CALL BUPRS1(KSEC1)
               CALL BUPRS3(KSEC3,NTDLEN,NTDLST,NTDEXL,NTDEXP,KELEM,CNAMES)
               CALL BUPRT(0,1,1000000,KELEM,CNAMES,CUNITS,CVALS,&
               & KVALS,VALUES,KSUP,KSEC1,IERR)
               WRITE(NULOUT,*) '---------------------------'
               DO II=1,13
                  WRITE(NULOUT,'(A,I2.2,A,E13.6)') 'VALUES(',II,')=',VALUES(II)
               END DO
                  WRITE(NULOUT,*) '---------------------------'
             ENDIF


!--------------------------------------------------------------------------

! GET TIME

     IF (.NOT.SKIPTHIS) THEN
         DO J=1,32

              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.4001) AYEAR=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4002) AMONTH=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4003) ADAY=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4004) AHOUR=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4005) AMIN=NINT(VALUES(J))
              END IF
          END DO

      END IF

! CHECK HEIGHT VALUE

     IF (.NOT.SKIPTHIS) THEN

     HEIGHT=ZVERR

       DO IJ=1,32
          IF(LNEWWMOBUFR) THEN
            IF (NTDEXP(IJ).EQ.7030) HEIGHT=VALUES(IJ)
          ELSE
            IF (NTDEXP(IJ).EQ.7001) HEIGHT=VALUES(IJ)
            IF (NTDEXP(IJ).EQ.7007) HEIGHT=VALUES(IJ)
          END IF
       END DO

       IF ( HEIGHT .GT. ZALTLIMIT  .OR. HEIGHT.EQ.ZVERR) THEN
          IF (NCONFIG .EQ. 1) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(6) = NSKIPPED(6) + 1
          ELSE
            SKIPTHIS = .FALSE.
            HEIGHT = 0.0E+00
          END IF
       END IF

     END IF

!-------------------------------------------------------------------------

! RUDE DOMAIN CHECK

    IF(LDOMAINCHECK) THEN

     IF (.NOT.SKIPTHIS) THEN

       ZALAT=ZVERR
       ZALON=ZVERR
!--- First, look for Coarse accuracy coordinates

          DO J=1,32
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.5002) ZALAT=VALUES(J)
                          IF( NTDEXP(J).EQ.6002) ZALON=VALUES(J)
              END IF
          END DO

!--- Then, look for High accuracy coordinates

          DO J=1,32
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.5001) ZALAT=VALUES(J)
                          IF( NTDEXP(J).EQ.6001) ZALON=VALUES(J)
              END IF
          END DO

         IF (( ZALAT .NE. ZVERR ) .AND. ( ZALON .NE. ZVERR )) THEN
           IF ( (ZALAT.LT. ZLATS) .OR. (ZALAT .GT.ZLATN) .OR. &
          & (ZALON .LT. ZLONW) .OR. (ZALON .GT. ZLONE) ) THEN
             SKIPTHIS=.TRUE.
             NSKIPPED(7) = NSKIPPED(7) + 1
           END IF
         ENDIF
      END IF

    END IF

!-------------------------------------------------------------------------

! EXTRACT REPORTED VALUES FROM TEMP REPORT

         IF( .NOT.SKIPTHIS .AND. LTEMP ) THEN


           ILEVOK=0
           LEVSURF=.FALSE.
           LEVTOOH=.FALSE.
           LMAXWOVER=.FALSE.

!---- GET RADIOSONDE LEVELS DATA
           IF (LTEMPS .OR. LTEMPM .OR. LTEMPD) ISTART=22 
           IF (LTEMPL.AND..NOT.LNEWWMOBUFR) ISTART=21 
           IF (LTEMPL.AND.LNEWWMOBUFR) ISTART=30 
           IF (LTEMPS.AND.LNEWWMOBUFR) ISTART=30 
           IF (LTEMPM.AND.LNEWWMOBUFR) ISTART=30 
           IF (LTEMPD.AND.LNEWWMOBUFR) ISTART=30 

           IF (LTEMPS .OR. LTEMPM .OR. LTEMPD) ISTEP=7
           IF (LTEMPL) ISTEP=7
           IF (LNEWWMOBUFR) ISTEP=10
           NSFC=0
           NSTD=0
           NTRP=0
           NMAW=0
           NTEM=0
           NHUM=0
           NWIN=0
           NTOW=0
           NNAT=0
           NMIS=0
           DO JLEV=1,INT(VALUES(ISTART-1))

                 DD(JLEV)=ZVERR     ! WIND DIRECTION
                 FF(JLEV)=ZVERR     ! WIND SPEED
                 TT(JLEV)=ZVERR     ! TEMP
                 TD(JLEV)=ZVERR     ! DEWPOINT TEMP
                 PS(JLEV)=ZVERR     ! PRESSURE
                 GP(JLEV)=ZVERR     ! GEOPOTENTIAL
                 LT(JLEV)=ZVERR     ! LAT INC
                 LN(JLEV)=ZVERR     ! LON INC
                 TM(JLEV)=ZVERR     ! TIME INC

                 SKIPTHISLEV=.FALSE.


                 IF (LNEWWMOBUFR) THEN
                   DO J=ISTART+(JLEV-1)*ISTEP,ISTART+JLEV*ISTEP-1
                    IF( NTDEXP(J).EQ. 7004 ) THEN
                     IF (VALUES(J) .LT. 1.E+38 ) THEN
                       PS(JLEV)   = VALUES(J)*0.01
                     ELSE
                        SKIPTHISLEV=.TRUE.
                      ENDIF
                    ENDIF
                    IF( NTDEXP(J).EQ.10009 ) GP(JLEV)   = VALUES(J)*9.81
                    IF( NTDEXP(J).EQ.12101 ) TT(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.12103 ) TD(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11001 ) DD(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11002 ) FF(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 5015 ) LT(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 6015 ) LN(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 4086 ) TM(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 8042 ) THEN
                      IF (VALUES(J) .LT. 1.E+38 ) THEN
                        NSIGN(JLEV)  = NINT(VALUES(J))
                      ELSE
                        SKIPTHISLEV=.TRUE.
                      ENDIF
                    ENDIF

                   END DO
                 ELSE
                   DO J=ISTART+(JLEV-1)*ISTEP,ISTART+JLEV*ISTEP-1
                    IF( NTDEXP(J).EQ. 7004 ) THEN
                     IF (VALUES(J) .LT. 1.E+38 ) THEN
                       PS(JLEV)   = VALUES(J)*0.01
                     ELSE
                        SKIPTHISLEV=.TRUE.
                      ENDIF
                    ENDIF
                    IF( NTDEXP(J).EQ.10003 ) GP(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.12001 ) TT(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.12003 ) TD(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11001 ) DD(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11002 ) FF(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 8001 ) THEN
                      IF (VALUES(J) .LT. 1.E+38 ) THEN
                        NSIGN(JLEV)  = NINT(VALUES(J))
                      ELSE
                        SKIPTHISLEV=.TRUE.
                      ENDIF
                    ENDIF


                   END DO
                 ENDIF

!                    IF(NINT(VALUES(1))*1000+NINT(VALUES(2)) .EQ. 06011) THEN
!                      WRITE(47,*) JLEV,PS(JLEV),GP(JLEV),TT(JLEV),TD(JLEV),&
!                                & DD(JLEV),FF(JLEV),NSIGN(JLEV)
!                    ENDIF

                 IF(.NOT.SKIPTHISLEV) THEN
                   IF(LNEWWMOBUFR)THEN
                     CALL SIGN_LEVEL_NEW(NSIGN(JLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LHUM,LWIN,LTOW,LNAT,LMIS)
                   ELSE
                     CALL SIGN_LEVEL(NSIGN(JLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LWIN,LMIS)
                   END IF
                 END IF

                 IF(LBUFRVERBOSE) WRITE(*,*) '--------------------------'

!---- CHECK LEVEL IS NOT UNDERGROUND - known PROBLEM in bufr table 8001
                  IF( (.NOT.LEVSURF) .AND. LSFC ) LEVSURF=.TRUE.
                  IF(.NOT.LEVSURF) THEN
                      SKIPTHISLEV=.TRUE.
                      IF(LBUFRVERBOSE) WRITE(*,*) 'UNDERGROUND LEVEL'
                  END IF

!---- DISCARD VERY HIGH LEVELS (tropopause or too low press or max wind level overtaken)
            IF(.NOT.SKIPTHISLEV) THEN
!---- ALL THE LEVELS ARE TAKEN: INFORMATION ABOUT MAXWINDLEVEL
!     OR LEVEL ABOVE TROPOPAUSE IS LOST (AS IN OULAN EXPORT VERSION)
!!!               IF( LTRP .OR. PS(JLEV).LT.ZMINPRESS .OR. LMAXWOVER ) THEN
                  IF( PS(JLEV).LT.ZMINPRESS) THEN
                       SKIPTHISLEV=.TRUE.
                       LEVTOOH=.TRUE.
                       IF(LBUFRVERBOSE) THEN
                         WRITE(*,*) 'HIGH LEV CHECK NOT PASSED:'
                         IF(LMAXWOVER) WRITE(*,*) 'max_WIND_overtaken'
                         IF(LTRP) WRITE(*,*) 'levtropo reached'
                         IF(PS(JLEV).LT.ZMINPRESS) WRITE(*,*) 'pszlev'
                       END IF
                  END IF
             END IF

!---- Set Max wind level Overtaken for next level


                  IF(LMAW) LMAXWOVER=.TRUE.

                  IF(LEVTOOH) SKIPTHISLEV=.TRUE.

!---- CHECK BUFR SIGNIFICANCE LEVEL CODE IS CORRECT !
           IF(.NOT.SKIPTHISLEV) THEN
              IF (LMIS) THEN
                       SKIPTHISLEV=.TRUE.
                  END IF
            END IF

!---- EVENTUALLY TAKE THE LEVEL
                  IF (.NOT. SKIPTHISLEV ) THEN
                     IF (LBUFRVERBOSE) WRITE(*,*) 'LEV', JLEV, 'ACCEPTED'
                     ILEVOK=ILEVOK+1
                     NLISTLEVELS(ILEVOK)=JLEV
                  ELSE
                     IF (LBUFRVERBOSE) WRITE(*,*) 'LEV', JLEV, 'NOT ACCEPTED'
                  END IF

!---- DEBUG
                  IF (LBUFRVERBOSE) THEN
                      WRITE(*,*) 'JLEV PRES GEOP TEMP TDEW DWIN FWIN NSIG, DLT, DLN, DTM'
                      WRITE(*,*) JLEV, PS(JLEV), GP(JLEV), TT(JLEV), TD(JLEV), DD(JLEV),&
                    & FF(JLEV), NSIGN(JLEV), LT(JLEV), LN(JLEV), TM(JLEV)
                      WRITE(*,*) 'LEVSURF',LEVSURF, 'ILEVOK', ILEVOK, &
                    & 'SKIPTHISLEV', SKIPTHISLEV,'LEVTOOH',LEVTOOH
                  END IF


              END DO

!------- REARRANGE LEVELS

           IF (LTEMPS .OR. LTEMPD) THEN
                  CSTNR = trim(CVALS(1))
                ELSE        !--- TEMP_LAND
                  I_BL = NINT(VALUES(1))
                  I_NR = NINT(VALUES(2))
                  WRITE(CSTNR,'(I5.5)') 1000*I_BL + I_NR
                END IF


           IF (ILEVOK.GT.0) THEN

                  J_TTN=J_TTN+1
                  HEIGHT_T(J_TTN) = HEIGHT
                  LAT_T(J_TTN) = ZALAT
                  LON_T(J_TTN) = ZALON

                  IDATE(J_TTN,1) = AYEAR
                  IDATE(J_TTN,2) = AMONTH
                  IDATE(J_TTN,3) = ADAY
                  IDATE(J_TTN,4) = AHOUR
                  IDATE(J_TTN,5) = AMIN
                  IDATE(J_TTN,6) = 0

                  CSTNR_T(J_TTN) = CSTNR

                  INBNIV_T(J_TTN)=ILEVOK
                  
              ITYPE=255

              DO IJK=1,12

               IF(NTDEXP(IJK).EQ.2011.AND.VALUES(IJK).LT.255 .AND.&
                 & VALUES(IJK).GE.0 ) &
                 & ITYPE=INT(VALUES(IJK))
 
              END DO

                  ITYPSTA_T(J_TTN)=ITYPE
!                  WRITE(721,*) trim(CSTNR),' ',ITYPE

               DO III=1,ILEVOK

                  IGEO_T(J_TTN,III)=IVERR
                  ITT_T(J_TTN,III)=IVERR
                  ITD_T(J_TTN,III)=IVERR
                  IDD_T(J_TTN,III)=IVERR
                  IFF_T(J_TTN,III)=IVERR
                  ILT_T(J_TTN,III)=IVERR
                  ILN_T(J_TTN,III)=IVERR
                  NACTLEV=NLISTLEVELS(III)

                  IP_T(J_TTN,III)=NINT(PS(NACTLEV)*100)

                  IF(LNEWWMOBUFR)THEN
                    CALL SIGN_LEVEL_NEW(NSIGN(NACTLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LHUM,LWIN,LTOW,LNAT,LMIS)
                  ELSE
                    CALL SIGN_LEVEL(NSIGN(NACTLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LWIN,LMIS)
                  END IF
                  ISGN_T(J_TTN,III)=2

                  LSTD_AL=.FALSE.
                  DO KKK=1,NSTDLEV
                     IF(ABS(IP_T(J_TTN,III)-ZPSTD(KKK)).LT.ZEPS) &
                     & LSTD_AL=.TRUE.
                  END DO

                  IF(LSTD .OR. LSTD_AL) ISGN_T(J_TTN,III)=1
                  IF(LSFC) ISGN_T(J_TTN,III)=0
                  IF(TT(NACTLEV).LT.1.E+38.AND.INT(TT(NACTLEV)).NE.IVERR) &
                     & ITT_T(J_TTN,III)=INT(TT(NACTLEV)*100)
                  IF(TD(NACTLEV).LT.1.E+38.AND.INT(TD(NACTLEV)).NE.IVERR) &
                     & ITD_T(J_TTN,III)=INT(TD(NACTLEV)*100)
                  IF(DD(NACTLEV).LT.1.E+38.AND.INT(DD(NACTLEV)).NE.IVERR) &
                     & IDD_T(J_TTN,III)=INT(DD(NACTLEV)*100)
                  IF(FF(NACTLEV).LT.1.E+38.AND.INT(FF(NACTLEV)).NE.IVERR) &
                     & IFF_T(J_TTN,III)=INT(FF(NACTLEV)*100)
                  IF(GP(NACTLEV).LT.1.E+38.AND.INT(GP(NACTLEV)).NE.IVERR) &
                     & IGEO_T(J_TTN,III)=INT(GP(NACTLEV)*100)
                  IF(LNEWWMOBUFR)THEN
                    IF(LT(NACTLEV).LT.1.E+38.AND.INT(LT(NACTLEV)).NE.IVERR) &
                       & ILT_T(J_TTN,III)=INT(LT(NACTLEV)*100000)
                    IF(LN(NACTLEV).LT.1.E+38.AND.INT(LN(NACTLEV)).NE.IVERR) &
                       & ILN_T(J_TTN,III)=INT(LN(NACTLEV)*100000)
                    IF(LT(NACTLEV).GE.1.E+38.AND.INT(LT(NACTLEV)).EQ.IVERR) &
                       & ILT_T(J_TTN,III)=0
                    IF(LN(NACTLEV).GE.1.E+38.AND.INT(LN(NACTLEV)).EQ.IVERR) &
                       & ILN_T(J_TTN,III)=0
                  ENDIF

                 END DO

            ELSE

                NSKIPPED(8)=NSKIPPED(8)+1

                WRITE(NULOUT,*) '****************WARNING***************'
                WRITE(NULOUT,*) 'NO VALID LEVELS FOR MESG:', N_MESS
                WRITE(NULOUT,*) 'CORRESPONDING TO STATION:', CSTNR
                WRITE(NULOUT,*) '**************************************'

            END IF

         END IF


!--------------------------------------------------------------------------

! END LOOP OVER BUFR RECORDS
        IF (J_TTN.EQ.N_DIM_T) THEN
            WRITE(NULOUT,*) 'ERROR: MAXIMUM NUMBER OF STATIONS IS &
            &TOO LITTLE', N_DIM_T
            WRITE(NULOUT,*) 'ERROR: INCREASE NBTEMP IN NANBOB NAMELIST'
            STOP '   ERROR IN NBTEMP'
        END IF

      END DO

      END SUBROUTINE EXT_TEMP_BUFR

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE TEMP_REPORT(NTOT,NVAL,NSKIP,NSPEC,NCON,CTT,NOUT)

! REPORT NUMBER OF MESSAGES

           IMPLICIT NONE
           INTEGER :: NTOT,NVAL,NOUT,NSKIP(10),NSPEC,NCON
           CHARACTER(len=*) :: CTT
           INTEGER :: SKIPTOT,II


           SKIPTOT=0
           DO II=1,10
              SKIPTOT=SKIPTOT + NSKIP(II)
           END DO

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) 'BUFR FILE: ',trim(CTT)
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'NUMBER OF TOTAL MESSAGES : ', NTOT
           IF(NCON.EQ.1) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL TEMPLAND : ', NSPEC
            WRITE (NOUT,*) 'NUMBER OF VALID TEMPLAND : ', NVAL
           ELSE IF (NCON.EQ.2) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL TEMPSHIP : ', NSPEC
            WRITE (NOUT,*) 'NUMBER OF VALID TEMPSHIP : ', NVAL
           ELSE IF (NCON.EQ.3) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL TEMPDROP : ', NSPEC
            WRITE (NOUT,*) 'NUMBER OF VALID TEMPDROP : ', NVAL
           ELSE IF (NCON.EQ.4) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL TEMPMOBIL: ', NSPEC
            WRITE (NOUT,*) 'NUMBER OF VALID TEMPMOBIL: ', NVAL
           END IF
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) ' '

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) '   SKIPPED TEMP OBSERVATIONS REPORT    '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
           WRITE (NOUT,*) 'NOT TEMP OBS      = ', NSKIP(2)
           WRITE (NOUT,*) 'ERROR IN BUFREX   = ', NSKIP(3)
           WRITE (NOUT,*) 'ERROR IN BUSEL    = ', NSKIP(4)
           WRITE (NOUT,*) 'DATE/TIME CHECK   = ', NSKIP(5)
           WRITE (NOUT,*) 'HEIGHT CHECK      = ', NSKIP(6)
           WRITE (NOUT,*) 'DOMAIN CHECK      = ', NSKIP(7)
           WRITE (NOUT,*) 'NO VALID LEVELS   = ', NSKIP(8)
           WRITE (NOUT,*) '--------------------------------- '
           WRITE (NOUT,*) 'TOTAL SKIPPED     = ', SKIPTOT
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) ' '



      END SUBROUTINE TEMP_REPORT


!-------------------------------------------------------------------------

