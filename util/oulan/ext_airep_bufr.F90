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
!	PBOPEN
!	PBBUFR
!	PBCLOSE
!	BUS012
! 	BUFREX
! 	BUSEL
! 	BUPRS0
! 	BUPRS1
! 	BUPRS3
! 	BUPRT
!
!      Environment:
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
      INTEGER :: N_TOT_MESS,IPHASE_S(N_DIM_S),ITYPE_S(N_DIM_S),ISIST_S(N_DIM_S)

      REAL :: DD_S(N_DIM_S),FF_S(N_DIM_S),&
      &       TT_S(N_DIM_S),ZZ_S(N_DIM_S),&
      &       LAT_S(N_DIM_S),&
      &       LON_S(N_DIM_S)
      CHARACTER(len=6) :: CSTNR_S(N_DIM_S),CSTNR

      INTEGER :: IPH_COUNT(5)
      INTEGER :: IERROR, ITOTNUM
      CHARACTER(len=*) :: CBUFR

      LOGICAL VALID_CSTNR

!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      INTEGER :: YEAR,MONTH,DAY,HOUR
      CHARACTER(len=10) :: CLDATE

      INTEGER :: STNR,NBAIREP,N_MESS,NBAMDAR,NACAR

      CHARACTER(len=1) :: CMODE

      INTEGER :: IPOINT,II

      LOGICAL :: LREADNEXT,LVERBOSE

      INTEGER,PARAMETER :: IDIM=300000
      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)

#include "oulan_yombufr.h"
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=80000
      INTEGER :: KEL
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=360000
      INTEGER,PARAMETER :: JWORK=360000
      CHARACTER(len=80) ::  CVALS(KVALS)


!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS)
      REAL*8 :: DD,FF,TT,ZZ
!--- 
     
      CHARACTER(len=64) :: CNAMES(KELEM)

      INTEGER :: IQCFIS,IPHASE,ISIST,NBACAR
      INTEGER,PARAMETER :: JPELEM=80000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,I_NR

      LOGICAL :: SKIPTHIS
      INTEGER :: NSKIPPED(10)

      INTEGER :: J,J_STN,J_L,IERR,JLEV,NLEV_OBS

      LOGICAL :: LAIREP,LAMDAR,FOUND_ANY,LBUFRVERBOSE,LACAR

      REAL :: ZALAT,ZALON,ZHEIGHT

      INTEGER :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      INTEGER :: VERTVAL
 
      INTEGER :: NULOUT
      LOGICAL :: LIERR,LDEBUG
 
      REAL :: ZVERR
      INTEGER :: IVERR
      INTEGER :: NCONFIG 

      INTEGER :: NULVERBOSE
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
      NBACAR  = 0
      N_MESS  = 0


      IPH_COUNT=0
      
      NSKIPPED=0
     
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
      ELSE
         WRITE(NULOUT,*) 'NCONFIG: ',NCONFIG
         STOP 'ERROR IN EXT_SYNOP_BUFR: NCONFIG'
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

!------------------------------------------------------------------------

! READ BUFR RECORD, RETURN IF END OF FILE OR READING ERROR

         LAIREP = .FALSE.
         LAMDAR = .FALSE.
         LACAR = .FALSE.

         CALL PBBUFR(IPOINT,IBUF,IDIMC,ILEN,IERR)

         IF( IERR.EQ.-1 ) THEN
            CALL PBCLOSE(IPOINT,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN PBCLOSE IERR=',IERR
               STOP 'PBCLOSE ERROR'
            END IF

            ITOTNUM = J_STN
            CALL AIREP_REPORT(N_MESS,NBAIREP,NBAMDAR,NBACAR,ITOTNUM,NSKIPPED,&
          & NULOUT,CBUFR,NCONFIG,IPH_COUNT)
            RETURN

         ELSE IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN PBBUFR IERR=',IERR
            IERROR = -1
            RETURN
         END IF
            
            N_MESS=N_MESS + 1

! print verbose output for message number 2 and 200
           LBUFRVERBOSE = (N_MESS == NREC .AND. LDEBUG )  

!--------------------------------------------------------------------------

! DECODE BUFR SECTION 0-2 AND CHECK OBSERVATION TYPE

         CALL BUS012(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,IERR)

         SKIPTHIS = .FALSE.

         IF( IERR.NE.0 ) THEN
            WRITE(NULOUT,*)' ERROR IN BUS012 IERR=',IERR
            SKIPTHIS = .TRUE.
            NSKIPPED(1) = NSKIPPED(1) + 1
         ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 142) THEN
            LAIREP  = .TRUE.
         ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 144) THEN
            LAMDAR  = .TRUE.
         ELSE IF( KSEC1(6).EQ.4 .AND. KSEC1(7) .EQ. 145) THEN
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

!--------------------------------------------------------------------------

! DECODE COMPLETE BUFR REPORT

         IF( .NOT.SKIPTHIS ) THEN
     
	    KEL=JWORK/KSUP(6)
            IF (KEL > KELEM) KEL=KELEM
            CALL BUFREX(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
     &                  KEL,CNAMES,CUNITS,JWORK,VALUES,CVALS,IERR)
            IF( IERR.NE.0 ) THEN
               WRITE(NULOUT,*)' ERROR IN BUFREX IERR=',IERR
               WRITE(NULOUT,*)' KELEM,KVALS', KELEM,KVALS
               WRITE(NULOUT,*)' N_MESS     ', N_MESS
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
 
             IF (LVERBOSE) THEN
               WRITE(NULVERBOSE,'(A,I4,A,I1,A,5I4,A,2F7.2)')'WMO:',&
               & 1000*nint(VALUES(1))+nint(VALUES(2)),&
               & 'TYPE:',nint(VALUES(3)),'DATE:',nint(VALUES(4:8)),&
               & 'LAT,LON:',VALUES(9:10)
             END IF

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

! CHECK TIME

     IF (.NOT.SKIPTHIS) THEN
         DO J=1,21

              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.4001) AYEAR=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4002) AMONTH=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4003) ADAY=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4004) AHOUR=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.4005) AMIN=NINT(VALUES(J))
              END IF
          END DO

      END IF

!-------------------------------------------------------------------------

! CHECK IF SYNOP REPORT FROM BUFR FEEDBACK 3DVAR FILE

          IF( .NOT.SKIPTHIS ) THEN

            DO J=12,KSUP(5)
               IF( NTDEXP(J).EQ.235000 .AND.&
     &             NTDEXP(J+1).EQ.001031       ) THEN
                 SKIPTHIS=.TRUE.
                 NSKIPPED(7) = NSKIPPED(7) + 1
               END IF
            ENDDO  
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
    !--- But we prefer High accuracy coordinates ;-)
          DO J=1,21
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.5001) ZALAT=VALUES(J)
                          IF( NTDEXP(J).EQ.6001) ZALON=VALUES(J)
              END IF
          END DO

IF ( (ZALAT .LT. ZLATS) .OR. (ZALAT .GT.ZLATN) .OR. &
  & (ZALON .LT. ZLONW) .OR. (ZALON .GT. ZLONE) ) THEN
      SKIPTHIS=.TRUE.
      NSKIPPED(8) = NSKIPPED(8) + 1
      END IF
     END IF
END IF 


!-------------------------------------------------------------------------

! EXTRACT REPORTED VALUES FROM SYNOP REPORT

	 IF( .NOT.SKIPTHIS ) THEN

		DD=ZVERR     ! WIND DIRECTION
		FF=ZVERR     ! WIND SPEED
		TT=ZVERR     ! TEMP/DEWPOINT
		ZZ=ZVERR     ! HEIGHT/PRESSURE

		FOUND_ANY = .FALSE.
		DO J=11,KSUP(5)

		   IF( VALUES(J).LT.1.E+36 ) THEN

			  IF( NTDEXP(J).EQ.11001 .AND. VALUES(J).LT. 1.0E+36 &
                            & .AND. VALUES(J).GE.0.0E+00) THEN
				 FOUND_ANY = .TRUE.
				 DD = VALUES(J)
			  ENDIF

			  IF( NTDEXP(J).EQ.11002  .AND. VALUES(J).LT. 1.0E+36 &
                            & .AND. VALUES(J).GE.0.0E+00) THEN
				 FOUND_ANY = .TRUE.
				 FF = VALUES(J)
			  ENDIF

			  IF( NTDEXP(J).EQ.12001  .AND. VALUES(J).LT. 1.0E+36 &
                            & .AND. VALUES(J).GT.0.0E+00 )THEN
				 FOUND_ANY = .TRUE.
				 TT = VALUES(J) - 273.16
			  ENDIF

			  IF( NTDEXP(J).EQ.VERTVAL .AND. VALUES(J).LT. 1.0E+36 &
                            & .AND. VALUES(J).GT.0.0E+00 ) THEN
				 FOUND_ANY = .TRUE.
				 ZZ = VALUES(J)
			  ENDIF

		   END IF

		END DO

            FOUND_ANY = ( FOUND_ANY .AND. VALID_CSTNR(TRIM(CVALS(1))) )

            IF ( FOUND_ANY ) THEN
                
                J_STN=J_STN+1
                 
                I_BL = NINT(VALUES(1))

                CSTNR_S(J_STN) = CVALS(1)

                LAT_S(J_STN) = ZALAT
                LON_S(J_STN) = ZALON

                DD_S(J_STN) = DD
                FF_S(J_STN) = FF
                TT_S(J_STN) = TT
                ZZ_S(J_STN) = ZZ

!--- Aircraft phase, bufr table 8004

! 008004 0005 0003 01 LEVEL FLIGHT, ROUTINE OBSERVATION (LVR)
!             0004 01 LEVEL FLIGHT, HIGHEST WIND ENCOUNTERED (LVW)
!             0005 01 ASCENDING (ASC)
!             0006 01 DESCENDING(DES)
!             0007 01 MISSING VALUE

!OV: IPHASE and ISIST may be undefined after the loop, set them to zero (??)
                IPHASE = 0
                ISIST = 0
                DO J=1,21
                  IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.8004) IPHASE=NINT(VALUES(J))
                          IF( NTDEXP(J).EQ.2061) ISIST=NINT(VALUES(J))
                  END IF
                END DO


                IF ( IPHASE .GE. 3 .AND. IPHASE .LE. 7) THEN
                   IPHASE_S(J_STN) = IPHASE
                ELSE
                   IPHASE_S(J_STN) = 7
                END IF

                IPH_COUNT(IPHASE_S(J_STN)-2) = IPH_COUNT(IPHASE_S(J_STN)-2) + 1

            IF (NCONFIG .LT. 3) THEN
                IF ( ISIST .GE. 0 .AND. ISIST .LE. 7) THEN
                   ISIST_S(J_STN) = ISIST
                ELSE
                   ISIST_S(J_STN) = 7
                END IF
            ELSE IF (NCONFIG .EQ. 3) THEN
                IF ( ISIST .GE. 0 .AND. ISIST .LE. 15) THEN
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
                WRITE(NULOUT,*) 'NO VALID DATA FOR MESG:', N_MESS
                WRITE(NULOUT,*) 'CORRESPONDING TO AIRCRAFT:', CVALS(1)
                WRITE(NULOUT,*) '**************************************'

            END IF
            
         END IF


!--------------------------------------------------------------------------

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

      SUBROUTINE AIREP_REPORT(NTOT,NAIR,NAMD,NAC,NVAL,NSKIP,&
      & NOUT,CSYNOP,NCONF,IPC)

! REPORT NUMBER OF MESSAGES

           IMPLICIT NONE
           INTEGER :: NTOT,NAIR,NAMD,NOUT,NSKIP(10)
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
           IF (NCONF.EQ.1) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL AIREP         : ', NAIR
            WRITE (NOUT,*) 'NUMBER OF VALID AIREP         : ', NVAL
           ELSE IF (NCONF.eq.2) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL AMDAR         : ', NAMD
            WRITE (NOUT,*) 'NUMBER OF VALID AMDAR         : ', NVAL
           ELSE IF (NCONF.eq.3) THEN
            WRITE (NOUT,*) 'NUMBER OF TOTAL ACAR          : ', NAC
            WRITE (NOUT,*) 'NUMBER OF VALID ACAR          : ', NVAL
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
