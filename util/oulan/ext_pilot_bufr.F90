      SUBROUTINE EXT_PILOT_BUFR(HEIGHT_T,LAT_T,LON_T,STNR_T,INBNIV_T,&
                 &       IP_T,IGEO_T,ITT_T,ITD_T,&
                 &       IDD_T,IFF_T,ISGN_T,IDATE,&
                 &       ITYPSTA_T,ITOTNUM,IERROR,CPILOT_BUFR,CLDATE,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE)

!
!     EXT_PILOT_BUFR
!
!     Extraction of PILOT DATA in BUFR FORMAT
!
!     Called by: EXT_LAM_PILOT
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

      INTEGER, PARAMETER :: N_DIM_T=10000, N_MAX_LEVS=100

      INTEGER :: IDATE(N_DIM_T,6)

      INTEGER :: N_TOT_MESS

      REAL :: LAT_T(N_DIM_T),LON_T(N_DIM_T),HEIGHT_T(N_DIM_T)
      INTEGER :: STNR_T(N_DIM_T),INBNIV_T(N_DIM_T),ITYPSTA_T(N_DIM_T)

      INTEGER :: IP_T(N_DIM_T,N_MAX_LEVS),IGEO_T(N_DIM_T,N_MAX_LEVS),&
                 & ITT_T(N_DIM_T,N_MAX_LEVS),ITD_T(N_DIM_T,N_MAX_LEVS),&
                 & IDD_T(N_DIM_T,N_MAX_LEVS),IFF_T(N_DIM_T,N_MAX_LEVS),&
                 & ISGN_T(N_DIM_T,N_MAX_LEVS)

      INTEGER :: IERROR, ITOTNUM, ILEVOK
      CHARACTER(len=4) :: CPILOT_BUFR

!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      REAL,PARAMETER :: ZMINPRESS=10.

      INTEGER :: YEAR,MONTH,DAY,HOUR
      INTEGER :: BYEAR,BMONTH,BDAY,BHOUR,BMIN
      CHARACTER(len=10) :: CLDATE

      REAL :: ZALAT,ZALON

      INTEGER,PARAMETER :: NSTDLEV=19
      REAL    :: ZPSTD(NSTDLEV)
      LOGICAL :: LSTD_AL
      INTEGER :: KKK
      REAL,PARAMETER :: ZEPS=1.0E+00



      INTEGER :: STNR,NPILOT,N_MESS

      CHARACTER(len=1) :: CMODE

      INTEGER :: IPOINT,II,IZALT,III,JJJ,NACTLEV

      LOGICAL :: LREADNEXT, LPILOT_SHIP

      INTEGER,PARAMETER :: IDIM=200000
      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)

      INTEGER :: JSUP,JSEC0,JSEC1,JSEC2,JSEC3,JSEC4
      PARAMETER (JSUP=9,JSEC0=3,JSEC1=40,JSEC2=64,JSEC3=4,JSEC4=2)
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=80000
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=80000
      CHARACTER(len=80) ::  CVALS(KVALS)


!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS)
      REAL*8,DIMENSION(N_MAX_LEVS):: DD,FF,TT,TD,PS,GP
      INTEGER,DIMENSION(N_MAX_LEVS) :: NSIGN
!---
      CHARACTER(len=64) :: CNAMES(KELEM)
      INTEGER :: IQCFIS
      INTEGER,PARAMETER :: JPELEM=20000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,I_NR

      LOGICAL :: LSFC,LSTD,LTRP,LMAW,LTEM,LWIN,LMIS

      LOGICAL :: SKIPTHIS,LEVSURF,SKIPTHISLEV,LEVTOOH,LMAXWOVER

      INTEGER :: J,J_TTN,J_L,IERR,JLEV,NLEV_OBS

      LOGICAL :: LPILOT,FOUND_ANY,LBUFRVERBOSE

      INTEGER :: NULOUT
      INTEGER :: IJK
      LOGICAL :: LIERR,LDEBUG

      REAL :: ZVERR
      INTEGER :: IVERR

      INTEGER :: NSKIPPED(10),NPILOT_SPEC(2)

      REAL,PARAMETER ::  GRAVIT=9.80665

      LOGICAL :: LDOMAINCHECK
      REAL :: ZLATS,ZLATN, ZLONW, ZLONE
      INTEGER,EXTERNAL :: ELEVATION
      INTEGER :: HELEV(6074),AELEV(6074)
      CHARACTER(len=5) :: INDICEDB(6074),CWMOID
      CHARACTER(len=5) :: CLATLON

      INTEGER :: NLISTLEVELS(N_MAX_LEVS)
      INTEGER :: NREC
      CHARACTER(len=6) :: YARG1,YARG2

!--------------------------------------------------------------------------
! INITIALIZE CONSTANTS

#ifdef  LITTLE_ENDIAN
     IDIMC = 4*IDIM
#else
     IDIMC = 8*IDIM
#endif

      NULOUT=6


      J_TTN   = 0
      NPILOT = 0
      N_MESS  = 0
      NSKIPPED = 0
      NPILOT_SPEC = 0


      ZVERR=999999.0
      IVERR=INT(ZVERR)

      LDOMAINCHECK = .TRUE.

        WRITE(NULOUT,*) '#---------------------------------------------#'
        WRITE(NULOUT,*) 'DOMAIN CHECK FOR ',CPILOT_BUFR
        WRITE(NULOUT,*) 'MINLAT: ', ZLATS,'MAXLAT: ',ZLATN
        WRITE(NULOUT,*) 'MINLON: ', ZLONW,'MAXLON: ',ZLONE
        WRITE(NULOUT,*) '#---------------------------------------------#'

        IF ( (ZLATN-ZLATS .LT. 0.0 ) .OR. (ZLONE - ZLONW .LT. 0.0) .OR. &
        &  (ZLATN.GT.90.) .OR. (ZLATS.LT.-90.) .OR. &
        &  (ZLONW.LT.-180.) .OR. (ZLONE .GT. 180.) ) THEN

               WRITE(NULOUT,*) 'DOMAIN CHECK SKIPPED: NOT VALID PARAMETERS'
               LDOMAINCHECK = .FALSE.

        END IF


      CALL GETENV('LBUFRDEBUGPILOT',YARG1)
      LDEBUG = ( YARG1 == '1' )

      CALL GETENV('DEBUGMESS',YARG2)
      READ(YARG2,*) NREC

      IF ( LEN(trim(CLDATE)) .LT. 10) THEN
         STOP 'SYNOPTIC_DATE not set'
      END IF
      READ(CLDATE,'(I4)') YEAR
      READ(CLDATE,'(4X,I2)') MONTH
      READ(CLDATE,'(6X,I2)') DAY
      READ(CLDATE,'(8X,I2)') HOUR

      WRITE(NULOUT,*) 'READING PILOT BUFR FILE FOR DATE:'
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

      INQUIRE(file=CPILOT_BUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
          WRITE(NULOUT,'(3A)') 'BUFR INPUT', CPILOT_BUFR, 'NOT FOUND'
          STOP 'BUFR INPUT FILE NOT FOUND'
      END IF

      CMODE = 'R'

      WRITE(NULOUT,*)'OPEN:',CPILOT_BUFR

      CALL PBOPEN(IPOINT,CPILOT_BUFR,CMODE,IERR)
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

         LPILOT = .FALSE.

         CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)

#ifdef LITTLE_ENDIAN
        CALL SWAB(IBUF,ILEN)
#endif

         IF( IERR.EQ.-1 ) THEN
            CALL PBCLOSE(IPOINT,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
               STOP 'PBCLOSE ERROR'
            END IF

            ITOTNUM = J_TTN
            CALL PILOT_REPORT(N_MESS,NPILOT,ITOTNUM,NSKIPPED,&
               & NPILOT_SPEC,NULOUT,CPILOT_BUFR)
            RETURN

         ELSE IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBBUFR IERR=',IERR
            IERROR = -1
            RETURN
         END IF

            N_MESS=N_MESS + 1

! print verbose output for message number 2 and 200
           LBUFRVERBOSE = (N_MESS == NREC .AND. LDEBUG)

!--------------------------------------------------------------------------

! DECODE BUFR SECTION 0-2 AND CHECK OBSERVATION TYPE

         CALL BUS012(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,IERR)

         SKIPTHIS = .FALSE.

         IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN BUS012 IERR=',IERR
            SKIPTHIS = .TRUE.
            NSKIPPED(1) = NSKIPPED(1) + 1
         ELSE IF( KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.91 ) THEN
            LPILOT = .TRUE.
            NPILOT = NPILOT + 1
            NPILOT_SPEC(1) = NPILOT_SPEC(1) + 1
!--- By the way PILOT_SHIP do not exist...
         ELSE IF( LPILOT_SHIP .AND. KSEC1(6).EQ.2 .AND. KSEC1(7).EQ.92 ) THEN
            LPILOT = .TRUE.
            NPILOT = NPILOT + 1
            NPILOT_SPEC(2) = NPILOT_SPEC(2) + 1
         END IF


! CHECK IF PILOT

         IF (.NOT.LPILOT) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF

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

             IF(LBUFRVERBOSE) THEN
               CALL BUPRS0(KSEC0)
               CALL BUPRS1(KSEC1)
               CALL BUPRS3(KSEC3,NTDLEN,NTDLST,NTDEXL,NTDEXP,KELEM,CNAMES)
               CALL BUPRT(0,1,1000000,KELEM,CNAMES,CUNITS,CVALS,&
               & KVALS,VALUES,KSUP,KSEC1,IERR)
               WRITE(NULOUT,*) '---------------------------'
               DO II=1,13
                  WRITE(NULOUT,'(A,I2.2,A,E12.6)') 'VALUES(',II,')=',VALUES(II)
               END DO
                  WRITE(NULOUT,*) '---------------------------'
             ENDIF


!--------------------------------------------------------------------------

     IF (.NOT.SKIPTHIS) THEN

         DO J=1,21
           IF( NTDEXP(J).EQ.4001) BYEAR  = VALUES(J)
           IF( NTDEXP(J).EQ.4002) BMONTH = VALUES(J)
           IF( NTDEXP(J).EQ.4003) BDAY   = VALUES(J)
           IF( NTDEXP(J).EQ.4004) BHOUR  = VALUES(J)
           IF( NTDEXP(J).EQ.4005) BMIN   = VALUES(J)
        END DO

      END IF


! CHECK HEIGHT VALUE

     IF (.NOT.SKIPTHIS) THEN
         IF ( VALUES(12) > 1.0E+6 ) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(6) = NSKIPPED(6) + 1
         END IF
      END IF

!-------------------------------------------------------------------------

! RUDE DOMAIN CHECK

    IF(LDOMAINCHECK) THEN
     IF (.NOT.SKIPTHIS) THEN

!--- First, look for Coarse accuracy coordinates

          DO J=1,21
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.5002) ZALAT=VALUES(J)
                          IF( NTDEXP(J).EQ.6002) ZALON=VALUES(J)
              END IF
          END DO

!--- Then, look for High accuracy coordinates

          DO J=1,21
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.5001) ZALAT=VALUES(J)
                          IF( NTDEXP(J).EQ.6001) ZALON=VALUES(J)
              END IF
          END DO
         IF ( (ZALAT.LT. ZLATS) .OR. (ZALAT .GT.ZLATN) .OR. &
        & (ZALON .LT. ZLONW) .OR. (ZALON .GT. ZLONE) ) THEN
           SKIPTHIS=.TRUE.
           NSKIPPED(7) = NSKIPPED(7) + 1
         END IF

      END IF

     END IF

!-------------------------------------------------------------------------

! EXTRACT REPORTED VALUES FROM PILOT REPORT

         IF( .NOT.SKIPTHIS .AND. LPILOT ) THEN


           ILEVOK=0

           LEVSURF=.FALSE.
           LEVTOOH=.FALSE.
           LMAXWOVER=.FALSE.

           DO JLEV=1,N_MAX_LEVS

!--- NOTE: extraction of Temperature and Dewp. Temperature
!    is kept only for consistency with calling subroutine!

                 DD(JLEV)=ZVERR     ! WIND DIRECTION
                 FF(JLEV)=ZVERR     ! WIND SPEED
                 TT(JLEV)=ZVERR     ! TEMP
                 TD(JLEV)=ZVERR     ! DEWPOINT TEMP AT 2m
                 PS(JLEV)=ZVERR     ! PRESSURE
                 GP(JLEV)=ZVERR     ! GEOPOTENTIAL

                 SKIPTHISLEV=.FALSE.

!---- GET PILOT LEVELS DATA
                 DO J=14+(JLEV-1)*5,14+JLEV*5-1
                    IF( NTDEXP(J).EQ. 7004 .AND. VALUES(J).LT.110000. ) &
                    & PS(JLEV)   = VALUES(J)
!                     WRITE(55,*) PS(JLEV)
                    IF( NTDEXP(J).EQ.10003 .AND. VALUES(J).LT.100000.  ) &
                    & GP(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11001 .AND. VALUES(J).LT.361. ) &
                    & DD(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ.11002 .AND. VALUES(J).LT.361.) &
                    & FF(JLEV)   = VALUES(J)
                    IF( NTDEXP(J).EQ. 8001 ) NSIGN(JLEV)  = NINT(VALUES(J))
                  END DO

                  CALL SIGN_LEVEL(NSIGN(JLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LWIN,LMIS)

                  IF(LBUFRVERBOSE) WRITE(*,*) '---------------------------------------'

!---- CHECK LEVEL IS NOT UNDERGROUND - known PROBLEM in bufr table 8001

                  IF ( (PS(JLEV) .NE. ZVERR .AND. PS(JLEV).LT.1.00E+36).OR.&
                    & (GP(JLEV) .NE. ZVERR .AND. GP(JLEV).LT.1.00E+36).OR.&
                    & (DD(JLEV) .NE. ZVERR .AND. DD(JLEV).LT.1.00E+36).OR.&
                    & (FF(JLEV) .NE. ZVERR .AND. FF(JLEV).LT.1.00E+36) ) THEN
                              SKIPTHISLEV=.FALSE.
!             WRITE(49,'(I6,I3,4F10.1)') 1000*nint(VALUES(1))+nint(values(2)),&
!                 & JLEV,PS(JLEV),GP(JLEV),DD(JLEV),FF(JLEV)
                  ELSE
                              SKIPTHISLEV=.TRUE.
                  END IF

!---- DISCARD VERY HIGH LEVELS (tropopause or too low press or max wind level overtaken)
            IF(.NOT.SKIPTHISLEV) THEN
                  IF( LTRP .OR. PS(JLEV).LT.ZMINPRESS .OR. LMAXWOVER ) THEN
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
                      WRITE(*,*) 'JLEV PRES GEOP TEMP TDEW DWIN FWIN NSIG'
                      WRITE(*,*) JLEV, PS(JLEV), GP(JLEV), TT(JLEV), TD(JLEV), DD(JLEV),&
                    & FF(JLEV), NSIGN(JLEV)
                      WRITE(*,*) 'LEVSURF',LEVSURF, 'ILEVOK', ILEVOK, &
                    & 'SKIPTHISLEV', SKIPTHISLEV,'LEVTOOH',LEVTOOH
                  END IF


              END DO

!------- REARRANGE LEVELS

           IF (ILEVOK.GT.0) THEN

                  J_TTN=J_TTN+1

                  IDATE(J_TTN,1) = BYEAR
                  IDATE(J_TTN,2) = BMONTH
                  IDATE(J_TTN,3) = BDAY
                  IDATE(J_TTN,4) = BHOUR
                  IDATE(J_TTN,5) = BMIN
                  IDATE(J_TTN,6) = 0

                  HEIGHT_T(J_TTN)=ZVERR             
                  IF ( VALUES(12) .ge. 0. .AND. VALUES(12) .lt. 1.0E+04 ) &
                  & HEIGHT_T(J_TTN) = VALUES(12)

                  LAT_T(J_TTN) = ZALAT
                  LON_T(J_TTN) = ZALON

                  I_BL = NINT(VALUES(1))
                  I_NR = NINT(VALUES(2))
                  STNR_T(J_TTN) = 1000*I_BL + I_NR
                  INBNIV_T(J_TTN)=ILEVOK
                  ITYPSTA_T(J_TTN)=3

               DO III=1,ILEVOK

                  IGEO_T(J_TTN,III)=IVERR
                  ITT_T(J_TTN,III)=IVERR
                  ITD_T(J_TTN,III)=IVERR
                  IDD_T(J_TTN,III)=IVERR
                  IFF_T(J_TTN,III)=IVERR
                  IP_T(J_TTN,III)=IVERR

                  NACTLEV=NLISTLEVELS(III)


                  CALL SIGN_LEVEL(NSIGN(NACTLEV),LSFC,LSTD,LTRP,LMAW,LTEM,LWIN,LMIS)
                  ISGN_T(J_TTN,III)=2

                  LSTD_AL=.FALSE.
                  DO KKK=1,NSTDLEV
                     IF(ABS(PS(NACTLEV)-ZPSTD(KKK)).LT.ZEPS) &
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
                  IF(PS(NACTLEV).LT.1.E+38.AND.INT(PS(NACTLEV)).NE.IVERR) &
                     & IP_T(J_TTN,III)=INT(PS(NACTLEV))

!                  WRITE(54,*) IP_T(J_TTN,III)
                 END DO

            ELSE

                NSKIPPED(8)=NSKIPPED(8)+1

                I_BL = NINT(VALUES(1))
                I_NR = NINT(VALUES(2))
                WRITE(NULOUT,*) '****************WARNING***************'
                WRITE(NULOUT,*) 'NO VALID LEVELS FOR MESG:', N_MESS
                WRITE(NULOUT,*) 'CORRESPONDING TO STATION:', 1000*I_BL + I_NR
                WRITE(NULOUT,*) '**************************************'

            END IF

         END IF


!--------------------------------------------------------------------------

! END LOOP OVER BUFR RECORDS

        IF (J_TTN.EQ.N_DIM_T) THEN
            WRITE(NULOUT,*) 'MAXIMUM NUMBER OF STATIONS IS &
            &     TOO LITTLE'
            STOP 'ERROR IN MAX_NUMBER_STATIONS'
        END IF

      END DO

      END SUBROUTINE EXT_PILOT_BUFR

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE PILOT_REPORT(NTOT,NTEM,NVAL,NSKIP,NSPEC,NOUT,CPILOT)

! REPORT NUMBER OF MESSAGES

           IMPLICIT NONE
           INTEGER :: NTOT,NTEM,NVAL,NOUT,NSKIP(10),NSPEC(2)
           CHARACTER(len=5) :: CPILOT
           INTEGER :: SKIPTOT,II


           SKIPTOT=0
           DO II=1,10
              SKIPTOT=SKIPTOT + NSKIP(II)
           END DO

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) 'BUFR FILE: ',cPILOT
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'NUMBER OF TOTAL MESSAGES: ', NTOT
           WRITE (NOUT,*) 'NUMBER OF TOTAL PILOT   : ', NTEM
           WRITE (NOUT,*) 'NUMBER OF PILOT LAND    : ', NSPEC(1)
           WRITE (NOUT,*) 'NUMBER OF PILOT SHIP    : ', NSPEC(2)
           WRITE (NOUT,*) 'NUMBER OF VALID PILOT   : ', NVAL
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) ' '

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) '   SKIPPED PILOT OBSERVATIONS REPORT    '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
           WRITE (NOUT,*) 'NOT PILOT OBS     = ', NSKIP(2)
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



      END SUBROUTINE PILOT_REPORT


!-------------------------------------------------------------------------

