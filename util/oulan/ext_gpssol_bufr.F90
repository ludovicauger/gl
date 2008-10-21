      SUBROUTINE EXT_GPSSOL_BUFR(N_DIM_S,ZDONN,CDONN,ITOTNUM,&
                 &       CGPSSOL_BUFR,IERROR,CLDATE,&
                 &       ZLATN,ZLATS,ZLONW,ZLONE)


!
!     EXT_GPSSOL_BUFR
!
!     Extraction of GPSSOL DATA in BUFR FORMAT
!
!     Called by: EXT_LAM_GPSSOL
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
!
!      Author: Andrea Storto *met.no* 2008.01.11
!
!      Modifications:
!      -------------------------------------------------
!
!       
!

      IMPLICIT NONE

! INPUT AND OUTPUT PARAMETERS

      INTEGER :: N_DIM_S


      INTEGER :: N_TOT_MESS

      REAL :: ZDONN(180,N_DIM_S)
      CHARACTER(len=80) :: CDONN(5,N_DIM_S)

      INTEGER :: IERROR, ITOTNUM
      CHARACTER(len=5) :: CGPSSOL_BUFR


!-----------------------------------------------------------------------

! LOCAL DECLARATIONS

      INTEGER :: YEAR,MONTH,DAY,HOUR
      CHARACTER(len=10) :: CLDATE

      INTEGER :: NBGPSSOL,N_MESS,NSUBMESS(19),NOK(19)

      CHARACTER(len=1) :: CMODE

      INTEGER :: IPOINT,II,IZALT
      REAL    :: ZLRABSI

      LOGICAL :: LREADNEXT,LVERBOSE

      INTEGER,PARAMETER :: IDIM=200000
      INTEGER :: IDIMC,ILEN
      INTEGER :: IBUF(IDIM)

      INTEGER :: JSUP,JSEC0,JSEC1,JSEC2,JSEC3,JSEC4,KEL
      PARAMETER (JSUP=9,JSEC0=3,JSEC1=40,JSEC2=64,JSEC3=4,JSEC4=2)
      INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
      &           KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER,PARAMETER :: KELEM=80000
      CHARACTER(len=24) :: CUNITS(KELEM)
      INTEGER,PARAMETER :: KVALS=10240000
      INTEGER,PARAMETER :: JWORK=80000
      CHARACTER(len=80) ::  CVALS(KVALS)

!--- BUFR VALUES ARE 8-BITS REAL
      REAL*8 :: VALUES(KVALS)
      REAL*8 :: AZ,EL,AP,EE,TS,TP
      REAL   :: AYEAR,AMONTH,ADAY,AHOUR,AMIN
      REAL   :: ZALAT,ZALON,ZHEIGHT
!--- 
     
      CHARACTER(len=64) :: CNAMES(KELEM)

      INTEGER :: IQCFIS
      INTEGER,PARAMETER :: JPELEM=80000
      INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
      LOGICAL :: LACTSYN,L3DVAR

      INTEGER :: I_BL,I_NR,IJK

      LOGICAL :: SKIPTHIS
      INTEGER :: NSKIPPED(10)

      INTEGER :: J,J_STN,J_L,IERR,JLEV,NLEV_OBS
      INTEGER :: IZTYPE

      LOGICAL :: LGPSSOL,FOUND_ANY,LBUFRVERBOSE,LTP

      INTEGER :: NULOUT
      LOGICAL :: LIERR,LDEBUG
 
      REAL :: ZVERR
      INTEGER :: IVERR
      INTEGER :: NCONFIG 

      REAL :: ZALTLIMIT

      INTEGER :: NULVERBOSE
      CHARACTER(LEN=5) :: clatlon
      LOGICAL :: LDOMAINCHECK
      REAL :: ZLATS,ZLATN, ZLONW, ZLONE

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

      IERROR = 0

      ZLRABSI=1.7000E+38
      ZDONN=ZLRABSI

      J_STN   = 0
      NBGPSSOL = 0
      N_MESS  = 0
      
      NSUBMESS = 0
      NOK=0
      NSKIPPED=0
     
      ZALTLIMIT=3.0E+06
    

      ZVERR=999999.0
      IVERR=INT(ZVERR)

      CALL GETENV('LBUFRDEBUGGPSSOL',YARG1)
      LDEBUG = ( YARG1  == '1' )

      CALL GETENV('DEBUGMESS',YARG2)
      READ(YARG2,*) NREC

      LVERBOSE=.FALSE.
      
      NULVERBOSE=28
      IF (LVERBOSE) OPEN(NULVERBOSE,file='VERBOSE.OUT')


      LDOMAINCHECK = .TRUE.

        WRITE(NULOUT,*) '#---------------------------------------------#'
        WRITE(NULOUT,*) 'DOMAIN CHECK FOR ',CGPSSOL_BUFR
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
      
      WRITE(NULOUT,*) 'READING GPSSOL BUFR FILE FOR DATE:'
      WRITE(NULOUT,'(X,A,I4,A,I2.2,A,I2.2,A,I2.2)') &
    & 'YEAR: ', YEAR, ' - MONTH: ',&
    & MONTH, ' - DAY: ',DAY, ' - HOUR: ',HOUR

      IF ( (YEAR.EQ.0).OR.(MONTH.EQ.0).OR.(DAY.EQ.0) ) THEN
         STOP 'SYNOPTIC_DATE not valid'
      END IF

!--------------------------------------------------------------------------

! OPEN THE BUFR FILE

      INQUIRE(file=CGPSSOL_BUFR,EXIST=LIERR)
      IF (.NOT.LIERR) THEN
          WRITE(NULOUT,'(3A)') 'BUFR INPUT', CGPSSOL_BUFR, 'NOT FOUND'
          STOP 'BUFR INPUT FILE NOT FOUND' 
      END IF

      IF (  trim(CGPSSOL_BUFR) .ne. 'gpsso') then
         WRITE(NULOUT,*) 'CGPSSOL_BUFR name must be <gpssol>'
         STOP 'ERROR IN EXT_GPSSOL_BUFR'
      ENDIF
         
         
      CMODE = 'R'

      WRITE(NULOUT,*)'OPEN:',CGPSSOL_BUFR

      CALL PBOPEN(IPOINT,CGPSSOL_BUFR,CMODE,IERR)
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

         LGPSSOL = .FALSE.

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

            ITOTNUM = J_STN

            CALL GPSSOL_REPORT(N_MESS,NBGPSSOL,ITOTNUM,NSKIPPED,&
          & NULOUT,CGPSSOL_BUFR)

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
         ELSE IF( KSEC1(6).EQ.1 .AND. KSEC1(7) .EQ. 110 ) THEN
            LGPSSOL = .TRUE.
            NBGPSSOL = NBGPSSOL + 1
        END IF



! CHECK IF GPSSOL

         IF (.NOT.LGPSSOL ) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(2) = NSKIPPED(2) + 1
         END IF

!--------------------------------------------------------------------------

! DECODE COMPLETE BUFR REPORT

         IF( .NOT.SKIPTHIS ) THEN
     
            KEL=JWORK/KSUP(6)
            CALL BUFREX(ILEN,IBUF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
     &                  KEL,CNAMES,CUNITS,JWORK,VALUES,CVALS,IERR)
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

     IF (.NOT.SKIPTHIS) THEN
         DO J=1,21

              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.4001) AYEAR=VALUES(J)
                          IF( NTDEXP(J).EQ.4002) AMONTH=VALUES(J)
                          IF( NTDEXP(J).EQ.4003) ADAY=VALUES(J)
                          IF( NTDEXP(J).EQ.4004) AHOUR=VALUES(J)
                          IF( NTDEXP(J).EQ.4005) AMIN =VALUES(J)
              END IF
          END DO

      END IF

! CHECK HEIGHT VALUE

     IF (.NOT.SKIPTHIS) THEN
          DO J=1,21
              IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.7001) ZHEIGHT=VALUES(J)
              END IF
          END DO
          IF ( ZHEIGHT > ZALTLIMIT ) THEN
            SKIPTHIS = .TRUE.
            NSKIPPED(6) = NSKIPPED(6) + 1
          END IF
     END IF

!-------------------------------------------------------------------------

! CHECK IF GPSSOL REPORT FROM BUFR FEEDBACK 3DVAR FILE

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

! EXTRACT REPORTED VALUES FROM GPSSOL REPORT

                IF( .NOT.SKIPTHIS ) THEN

                AZ=ZVERR     ! AZIMUTH
                EL=ZVERR     ! ELEVATION
                AP=ZVERR     ! ATM.DELAY
                EE=ZVERR     ! EST.ERR
!...not.used....SC=ZVERR     ! SATELL.CLASS.
!...not.used....PT=ZVERR     ! PLATFORM TRANSM.

                FOUND_ANY = .FALSE.
                DO J=12,KSUP(5)

                      IF( VALUES(J).LT.1.E+38 ) THEN

                         IF( NTDEXP(J).EQ.5021 ) THEN
                            AZ = VALUES(J)
                         ENDIF

                         IF( NTDEXP(J).EQ.7021 ) THEN
                            EL = VALUES(J)
                         ENDIF

                         IF( NTDEXP(J).EQ.15031 ) THEN
                            AP = VALUES(J)
                            FOUND_ANY = .TRUE.
                         ENDIF

                         IF( NTDEXP(J).EQ.15032 ) THEN
                            EE = VALUES(J)
                         ENDIF

                      END IF

                END DO

                LTP=.FALSE.
                DO J=1,21
                  IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.8021) TS=VALUES(J)
                          IF( NTDEXP(J).EQ.4025) THEN
                             LTP=.TRUE.
                             TP=VALUES(J)
                          ENDIF
                  END IF
                END DO


                IF(.NOT.LTP) THEN

                DO J=1,21
                  IF( VALUES(J).LT.1.E+38 ) THEN
                          IF( NTDEXP(J).EQ.4024) THEN
                             LTP=.TRUE.
                             TP=VALUES(J)*60.
                          ENDIF
                          IF( NTDEXP(J).EQ.4026) THEN
                             LTP=.TRUE.
                             TP=VALUES(J)/60.
                          ENDIF
                  END IF
                END DO

                ENDIF


            IF ( FOUND_ANY .AND. LTP  ) THEN
                
                J_STN=J_STN+1
              
                ZDONN(1,J_STN) = 0.

                ZDONN(7,J_STN) = AYEAR
                ZDONN(8,J_STN) = AMONTH
                ZDONN(9,J_STN) = ADAY
                ZDONN(10,J_STN)= AHOUR
                ZDONN(11,J_STN)= AMIN

                CDONN(1,J_STN) = CVALS(1)

                ZDONN(12,J_STN)= ZALAT
                ZDONN(13,J_STN)= ZALON
                ZDONN(14,J_STN)= ZHEIGHT
                ZDONN(15,J_STN)= TS
                ZDONN(16,J_STN)= TP
                
                ZDONN(24,J_STN)= AZ
                ZDONN(25,J_STN)= EL
                ZDONN(26,J_STN)= AP
                ZDONN(27,J_STN)= EE
                
            ELSE

                IF (.NOT. LTP) THEN
                  NSKIPPED(10)=NSKIPPED(10)+1
                ELSE

                  NSKIPPED(9)=NSKIPPED(9)+1

                  WRITE(NULOUT,*) '****************WARNING***************'
                  WRITE(NULOUT,*) 'NO VALID DATA FOR MESG:', N_MESS
                  WRITE(NULOUT,*) 'CORRESPONDING TO STAT.-CENT.:',trim(CVALS(1))
                  WRITE(NULOUT,*) '**************************************'
                ENDIF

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

      END SUBROUTINE EXT_GPSSOL_BUFR

!-------------------------------------------------------------------------

!===========================================

      SUBROUTINE GPSSOL_REPORT(NTOT,NSYN,NVAL,NSKIP,NOUT,CGPSSOL)

! REPORT NUMBER OF MESSAGES

           IMPLICIT NONE
           INTEGER :: NTOT,NSYN,NVAL,NOUT,NSKIP(10)
           CHARACTER(len=5) :: CGPSSOL

           INTEGER :: SKIPTOT,II


           SKIPTOT=0
           DO II=1,10
              SKIPTOT=SKIPTOT + NSKIP(II)
           END DO


           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) 'BUFR FILE: ',cGPSSOL
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'NUMBER OF TOTAL MESSAGES      : ', NTOT
           WRITE (NOUT,*) 'NUMBER OF TOTAL GPSSOL         : ', NSYN
           WRITE (NOUT,*) 'NUMBER OF VALID GPSSOL         : ', NVAL
           WRITE (NOUT,*) '--------------------------------------'
           WRITE (NOUT,*) ' '

           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) '   SKIPPED OBSERVATIONS REPORT    '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) 'ERROR IN BUS012   = ', NSKIP(1)
           WRITE (NOUT,*) 'NOT GPSSOL OBS    = ', NSKIP(2)
           WRITE (NOUT,*) 'ERROR IN BUFREX   = ', NSKIP(3)
           WRITE (NOUT,*) 'ERROR IN BUSEL    = ', NSKIP(4)
           WRITE (NOUT,*) 'DATE/TIME CHECK   = ', NSKIP(5)
           WRITE (NOUT,*) 'HEIGHT CHECK      = ', NSKIP(6)
           WRITE (NOUT,*) '3DVAR FEEDBACK    = ', NSKIP(7)
           WRITE (NOUT,*) 'DOMAIN CHECK      = ', NSKIP(8)
           WRITE (NOUT,*) 'NO VALID TIME PER.= ', NSKIP(10)
           WRITE (NOUT,*) 'NO VALID DATA     = ', NSKIP(9)
           WRITE (NOUT,*) '--------------------------------- '
           WRITE (NOUT,*) 'TOTAL SKIPPED     = ', SKIPTOT
           WRITE (NOUT,*) ' '
           WRITE (NOUT,*) '++++++++++++++++++++++++++++++++++++++ '
           WRITE (NOUT,*) ' '

      END SUBROUTINE GPSSOL_REPORT


!-------------------------------------------------------------------------
