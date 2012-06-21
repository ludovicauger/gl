      SUBROUTINE THITOV(PBSIZE)

!**** SUBROUTINE THITOV - THINNING OF SATELLITE DATA (TOVS/SATEM)

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (TOVS/SATEM) TO AN
!     AFFORDABLE LEVEL. ADVAR QUALITY CONTROL HAS ALREADY BEEN
!     PERFORMED AT THIS STAGE.

!**   INTERFACE
!     ---------

!     ***CALL*THITOV(PBSIZE)
!     WHERE PBSIZE = DESIRED BOXSIZE FOR THINNING (IN DEGREES)

!        THITOV IS CALLED BY SUBROUTINE THINN

!*    METHOD
!     ------

!        THINNING IS PERFORMED WITH AID OF A GLOBAL TIME-LOCATION
!     ARRAY IN EACH PROCESSOR OF A MPP-COMPUTER.
!     TIME-LOCATION ARRAY IS SORTED ACCORDING TO A KEY WITH THE 
!     FOLLOWING PRIRITIES:
!       1) THINNING BOX INDEX
!       2) CLEAR OVER CLOUDY
!       3) SEA OVER LAND
!       4) NADIR OVER LIMB
!       5) CLOSER TO THE ANALYSIS TIME
!     ONLY ONE REPORT PER BOX IS ALLOWED AND THAT HAS THE HIGHEST PRI-
!     ORITY WITHIN THE BOX.
!     AT THE FIRST CALL OF THITOV, A STRINGENT CREITERION FOR THE BOX
!     SIZE IS APPLIED (~50KM) TO ENSURE A MINIMUM DISTANCE BETWEEN RE-
!     PORTS.  AT THE SECOND CALL THE THINNING GOES DOWN TO ~250KM RE-
!     SOLUTION.

!*    EXTERNALS
!     ---------

!        REFTIM - REFERENCE DATE
!        THIBOX - THINNING BOX INDEX
!        M01DAF - NAG SORTING ROUTINE
!        M01ZAF - NAG SORTING ROUTINE
!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE REPORT EVENT

!**   MODIFICATIONS
!     -------------
!     M.Hamrud 98-06-04 Suppress prints

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMRLN
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMNMEV  , ONLY : NR1EVENT
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLTOV   ,RGLTOV
      USE YOMTHLIM , ONLY : NSCIND1  ,NSCIND2
      USE YOMMP    , ONLY : MYPROC
      USE YOMCT0   , ONLY : LALLOPR

      IMPLICIT LOGICAL(L)


      LOGICAL LLREJEC
      INTEGER,POINTER :: INDEX  (:)
      INTEGER,POINTER :: IPOINT (:)
      REAL   ,POINTER :: ZKEY   (:)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
      LLP = LALLOPR
      IU = NULOUT
      
!*
!           1.1   NUMBER OF ACTIVE TOVS-REPORTS

      IATOVS = 0
      IOWNPE = MYPROC
!*
!           1.2   ANALYSIS TIME (IN MINUTES FROM REFERENCE DATE)

      CALL REFTIM(NANDAT,NANTIM,IANRTM)
!*
!           1.3   ALLOCATE AND INITIALIZE KEY ARRAY

      ALLOCATE(INDEX(NGLTOV))
      IF(LLP)WRITE(IU,9990) 'INDEX    ',SIZE(INDEX    ),SHAPE(INDEX    )

      ALLOCATE(IPOINT(NGLTOV))
      IF(LLP)WRITE(IU,9990) 'IPOINT   ',SIZE(IPOINT   ),SHAPE(IPOINT   )

      ALLOCATE(ZKEY(NGLTOV))
      IF(LLP)WRITE(IU,9990) 'ZKEY     ',SIZE(ZKEY     ),SHAPE(ZKEY     )

      DO J = 1, NGLTOV
        INDEX(J) = 0
        ZKEY (J) = 0.
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)      
!*
!     ------------------------------------------------------------------

!        2.       SORT THE OBSERVATIONS
!                 ---------------------
!*
!           2.1   LOOP OVER ALL THE ACTIVE TOVS REPORTS

      OBS_LOOP: DO JOBS = 1, NGLTOV
!*
!           2.2   GET REPORT STATUS AND ALLOW ONLY ACTIVE REPORTS

        IRSTAT = INTREA(RGLTOV( 3,JOBS))
        IF(IRSTAT.NE.0) THEN
          CYCLE OBS_LOOP
        ENDIF
!*
!           2.3   INCREASE COUNTER AND SAVE POINTER TO ROBSAR

        IATOVS = IATOVS + 1
        IPOINT(IATOVS) = JOBS
!*
!           2.4   COLLECT THE SORTING KEY INFORMATION
!*
!              2.4.1   THINNING BOX INDEX

        ZOBLAT = RGLTOV( 4,JOBS)
        ZOBLON = RGLTOV( 5,JOBS)
        CALL THIBOX(ZOBLAT,ZOBLON,PBSIZE,IBOX)
!*
!              2.4.2   CLEAR/CLOUDY (DATA PROCESSING TECHNIQUE)
!                      (32=CLEAR, 16=PARTLY CLOUDY, 8=CLOUDY)

        ICLD = INTREA(RGLTOV( 6,JOBS))
!*
!              2.4.3   SCAN ANGLE
!                      (1,2,.. = LIMB; 9,10 = NADIR; ..17,18 = LIMB)

        ISLC = INTREA(RGLTOV( 7,JOBS))
CGM The following code is wrong (Tony McNally investigating)
        I1   = NSCIND1(MOD(ISLC,1000)/10)
        I2   = NSCIND2(MOD(ISLC,10))
        ISCA = (I1-1)*3 + I2
!*
!              2.4.4   LAND/SEA QUALIFIER

        ILSQ = INTREA(RGLTOV( 8,JOBS))
!*
!              2.4.5   OBSERVATION TIME (IN MINUTES FROM REFERENCE DATE)

        IOBDAT = INTREA(RGLTOV( 9,JOBS))
        IOBETM = INTREA(RGLTOV(10,JOBS))
        CALL REFTIM(IOBDAT,IOBETM,IOBRTM)

!*          2.5   COMPOSE THE SORTING KEY

        ZKEY(IATOVS) = REAL(IBOX*10 + (1-ILSQ))*100.
     &               + REAL(32-ICLD)
     &               + REAL(ABS(INT((IANRTM-IOBRTM)/20.)))/100.

!*          2.5   CLOSE THE LOOP

      ENDDO OBS_LOOP

!*          2.6    SORT AND CHECK FOR SORTING ERRORS

      IF(IATOVS.EQ.0) GOTO 4
      IFAIL=1
      CALL M01DAF(ZKEY,1,IATOVS,'A',INDEX,IFAIL)
      IF(IFAIL.NE.0) THEN
        WRITE(NULERR,'('' SORTING ERROR (1) THITOV '',I8)') IFAIL
        CALL ABOR1('THITOV: SORTING ERROR (1)')
      ENDIF
      IFAIL=1
      CALL M01ZAF(INDEX,1,IATOVS,IFAIL)
      IF(IFAIL.NE.0) THEN
        WRITE(NULERR,'('' SORTING ERROR (2) THITOV '',I8)') IFAIL
        CALL ABOR1('THITOV: SORTING ERROR (2)')
      ENDIF

!*          2.7    INFORM

      IF(LSCDPR) THEN
        WRITE(IU,'('' *** SORTING COMPLETED IN THITOV. IN '',
     &        ''TOTAL '',I6,'' TOVS REPORTS IN THINNING '')') IATOVS
        DO JSS = 1, MIN(IATOVS,50)
          JS = INDEX(JSS)
          ZLAT = RGLTOV( 4,IPOINT(JS))*RDEGREES
          ZLON = RGLTOV( 5,IPOINT(JS))*RDEGREES
          WRITE(IU,'('' SORTED: '',2(I8),1X,F16.2,2F8.2)')
     &                                 JSS,JS,ZKEY(JS),ZLAT,ZLON
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------

!*       3.       PERFORM THE THINNING
!                 --------------------

!*          3.1   INITIALIZE THE OLD KEY
!                 - ALLOW ONLY ONE TOVS PER SORTING BOX, PREFERABLY
!                   A CLEAR ONE. THEREFORE RECALCULATE THE SORTING
!                   BOX INDEX PLUS CLEAR SKY INDICATOR FROM COMPOSE
!                   KEY.

      IOLDKEY = NINT(ZKEY(INDEX(1))/100.)

!*          3.2   START PRINTING

      JOBS = 1
      JS = INDEX(1)
      IPOS = IPOINT(JS)
      ZLAT = RGLTOV( 4,IPOS)*RDEGREES
      ZLON = RGLTOV( 5,IPOS)*RDEGREES
      IDAT = INTREA(RGLTOV( 9,IPOS))
      ITIM = INTREA(RGLTOV(10,IPOS))
      ICLD = INTREA(RGLTOV( 6,IPOS))
      ILSQ = INTREA(RGLTOV( 8,IPOS))
      ICURPO = INTREA(RGLTOV( 2,IPOS))
      IF(LSCDPR) THEN
        WRITE(IU,'(/,1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &    ,2(1X,I10),1X,I4,1X,I2,1X,I10)') ' - OK. -   '
     &    ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &    ,IDAT,ITIM,ICLD,ILSQ,ICURPO
      ENDIF

!*          3.3   LOOP OVER ALL THE OBSERVATIONS

      ACTIVE_DATA_LOOP: DO JOBS = 2, IATOVS

!*          3.4   ALLOW ONE REPORT PER THINNING BOX ONLY

        IF(NINT(ZKEY(INDEX(JOBS))/100.).EQ.IOLDKEY) THEN

!*             3.4.1   CHECK THAT THIS PROCESSOR OWNS THE REPORT

          IPOS = IPOINT(INDEX(JOBS))
          IF(IOWNPE.EQ.INTREA(RGLTOV( 1,IPOS))) THEN
            ICURPO = INTREA(RGLTOV( 2,IPOS))
            IREPLN = INTREA(ROBSAR(ICURPO+NCMRLN))
            CALL CHRSTA(ROBSAR(ICURPO+1),IREPLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IREPLN,NR1EVENT(10))
          ENDIF
          RGLTOV( 3,IPOS) = 1.0
          LLREJEC = .TRUE.
        ELSE
          IOLDKEY = NINT(ZKEY(INDEX(JOBS))/100.)
          LLREJEC = .FALSE.
        ENDIF

!*          3.5   PRINT THINNING INFORMATION

        JS = INDEX(JOBS)
        IPOS = IPOINT(JS)
        ZLAT = RGLTOV( 4,IPOS)*RDEGREES
        ZLON = RGLTOV( 5,IPOS)*RDEGREES
        IDAT = INTREA(RGLTOV( 9,IPOS))
        ITIM = INTREA(RGLTOV(10,IPOS))
        ICLD = INTREA(RGLTOV( 6,IPOS))
        ILSQ = INTREA(RGLTOV( 8,IPOS))
        ICURPO = INTREA(RGLTOV( 2,IPOS))
        IF(LSCDPR .AND. LLREJEC) THEN
          WRITE(IU,'(1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &      ,2(1X,I10),1X,I4,1X,I2,1X,I10)') ' THINNED:  '
     &      ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &      ,IDAT,ITIM,ICLD,ILSQ,ICURPO
        ELSEIF(LSCDPR) THEN
          WRITE(IU,'(/,1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &      ,2(1X,I10),1X,I4,1X,I2,1X,I10)') ' - OK. -   '
     &      ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &      ,IDAT,ITIM,ICLD,ILSQ,ICURPO
        ENDIF

!*          3.6   CLOSE THE LOOP

      ENDDO ACTIVE_DATA_LOOP

!     ------------------------------------------------------------------

!        4.       FINISH THE JOB
!                 --------------

!*          4.1   RELEASE WORKING SPACE

 4    CONTINUE
      DEALLOCATE(INDEX)
      IF(LLP)WRITE(IU,9991) 'INDEX    '
      DEALLOCATE(IPOINT)
      IF(LLP)WRITE(IU,9991) 'IPOINT   '
      DEALLOCATE(ZKEY)
      IF(LLP)WRITE(IU,9991) 'ZKEY     '

 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE THITOV
