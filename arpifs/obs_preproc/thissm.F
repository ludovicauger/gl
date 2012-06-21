      SUBROUTINE THISSM(PBSIZE)

!**** SUBROUTINE THISSM - THINNING OF SATELLITE DATA (SSMI)

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (SSMI) TO AN
!     AFFORDABLE LEVEL. DVSSMI QUALITY CONTROL HAS ALREADY BEEN
!     PERFORMED AT THIS STAGE.

!**   INTERFACE
!     ---------

!     ***CALL*THISSM(PBSIZE)
!     WHERE PBSIZE = DESIRED BOXSIZE FOR THINNING (IN DEGREES)

!        THISSM IS CALLED BY SUBROUTINE THINN

!*    METHOD
!     ------

!        THINNING IS PERFORMED WITH AID OF A GLOBAL TIME-LOCATION
!     ARRAY IN EACH PROCESSOR OF A MPP-COMPUTER.
!     TIME-LOCATION ARRAY IS SORTED ACCORDING TO A KEY WITH THE 
!     FOLLOWING PRIRITIES:
!       1) THINNING BOX INDEX
!       2) -
!       3) -
!       4) -
!       5) CLOSER TO THE ANALYSIS TIME
!     ONLY ONE REPORT PER BOX IS ALLOWED AND THAT HAS THE HIGHEST PRI-
!     ORITY WITHIN THE BOX.
!     AT THE FIRST CALL OF THISSM, A STRINGENT CREITERION FOR THE BOX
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
      USE YOMSCREE , ONLY : NGLSSM   ,RGLSSM
      USE YOMMP    , ONLY : MYPROC
      USE YOMCT0   , ONLY : LALLOPR

      IMPLICIT LOGICAL(L)


      LOGICAL LLREJEC
      INTEGER , DIMENSION(30) :: IND1=(/
     &        1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,
     &        1,2,3,4,5,6/)
      INTEGER , DIMENSION(6)  :: IND2=(/1,2,3,1,2,3/)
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
!           1.1   NUMBER OF ACTIVE SSMI-REPORTS

      IASSMI = 0
      IOWNPE = MYPROC
!*
!           1.2   ANALYSIS TIME (IN MINUTES FROM REFERENCE DATE)

      CALL REFTIM(NANDAT,NANTIM,IANRTM)
!*
!           1.3   ALLOCATE AND INITIALIZE KEY ARRAY

      ALLOCATE(INDEX(NGLSSM))
      IF(LLP)WRITE(IU,9990) 'INDEX    ',SIZE(INDEX    ),SHAPE(INDEX    )

      ALLOCATE(IPOINT(NGLSSM))
      IF(LLP)WRITE(IU,9990) 'IPOINT   ',SIZE(IPOINT   ),SHAPE(IPOINT   )

      ALLOCATE(ZKEY(NGLSSM))
      IF(LLP)WRITE(IU,9990) 'ZKEY     ',SIZE(ZKEY     ),SHAPE(ZKEY     )

      DO J = 1, NGLSSM
        INDEX(J) = 0
        ZKEY (J) = 0.
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)      
!*
!     ------------------------------------------------------------------

!        2.       SORT THE OBSERVATIONS
!                 ---------------------
!*
!           2.1   LOOP OVER ALL THE ACTIVE SSMI REPORTS

      OBS_LOOP: DO JOBS = 1, NGLSSM
!*
!           2.2   GET REPORT STATUS AND ALLOW ONLY ACTIVE REPORTS

        IRSTAT = INTREA(RGLSSM( 3,JOBS))
        IF(IRSTAT.NE.0) THEN
          CYCLE OBS_LOOP
        ENDIF
!*
!           2.3   INCREASE COUNTER AND SAVE POINTER TO ROBSAR

        IASSMI = IASSMI + 1
        IPOINT(IASSMI) = JOBS
!*
!           2.4   COLLECT THE SORTING KEY INFORMATION
!*
!              2.4.1   THINNING BOX INDEX

        ZOBLAT = RGLSSM( 4,JOBS)
        ZOBLON = RGLSSM( 5,JOBS)
        CALL THIBOX(ZOBLAT,ZOBLON,PBSIZE,IBOX)
!*
!              2.4.2   TYPE OF SURFACE

        ILSQ = INTREA(RGLSSM( 6,JOBS))

!              2.4.3   OBSERVATION TIME (IN MINUTES FROM REFERENCE DATE)

        IOBDAT = INTREA(RGLSSM( 9,JOBS))
        IOBETM = INTREA(RGLSSM(10,JOBS))
        CALL REFTIM(IOBDAT,IOBETM,IOBRTM)

!*             2.4.4   COMPOSE THE SORTING KEY

        ZKEY(IASSMI) = REAL(IBOX*10 + (1-ILSQ))*100.
     &               + REAL(ABS(INT((IANRTM-IOBRTM)/20.)))/100.

!*          2.5   CLOSE THE LOOP

      ENDDO OBS_LOOP

!*          2.6    SORT AND CHECK FOR SORTING ERRORS

      IF(IASSMI.EQ.0) GOTO 4
      IFAIL=0
      CALL M01DAF(ZKEY,1,IASSMI,'A',INDEX,IFAIL)
      IF(IFAIL.NE.0) THEN
        WRITE(NULERR,'('' SORTING ERROR (1) THISSM '',I8)') IFAIL
        CALL ABOR1('THISSM: SORTING ERROR (1)')
      ENDIF
      IFAIL=0
      CALL M01ZAF(INDEX,1,IASSMI,IFAIL)
      IF(IFAIL.NE.0) THEN
        WRITE(NULERR,'('' SORTING ERROR (2) THISSM '',I8)') IFAIL
        CALL ABOR1('THISSM: SORTING ERROR (2)')
      ENDIF

!*          2.7    INFORM

      IF(LSCDPR) THEN
        WRITE(IU,'('' *** SORTING COMPLETED IN THISSM. IN '',
     &        ''TOTAL '',I6,'' SSMI REPORTS IN THINNING '')') IASSMI
        DO JSS = 1, MIN(IASSMI,50)
          JS = INDEX(JSS)
          ZLAT = RGLSSM( 4,IPOINT(JS))*RDEGREES
          ZLON = RGLSSM( 5,IPOINT(JS))*RDEGREES
          WRITE(IU,'('' SORTED: '',2(I8),1X,F16.2,2F8.2)')
     &                                 JSS,JS,ZKEY(JS),ZLAT,ZLON
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------

!*       3.       PERFORM THE THINNING
!                 --------------------

!*          3.1   INITIALIZE THE OLD KEY
!                 - ALLOW ONLY ONE SSMI PER SORTING BOX, PREFERABLY
!                   A CLEAR ONE. THEREFORE RECALCULATE THE SORTING
!                   BOX INDEX PLUS CLEAR SKY INDICATOR FROM COMPOSE
!                   KEY.

      IOLDKEY = NINT(ZKEY(INDEX(1))/100.)

!*          3.2   START PRINTING

      JOBS = 1
      JS = INDEX(1)
      IPOS = IPOINT(JS)
      ZLAT = RGLSSM( 4,IPOS)*RDEGREES
      ZLON = RGLSSM( 5,IPOS)*RDEGREES
      IDAT = INTREA(RGLSSM( 9,IPOS))
      ITIM = INTREA(RGLSSM(10,IPOS))
      ILSQ = INTREA(RGLSSM( 6,IPOS))
      ICURPO = INTREA(RGLSSM( 2,IPOS))
      IF(LSCDPR) THEN
        WRITE(IU,'(/,1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &    ,2(1X,I10),1X,I2,1X,I10)') ' - OK. -   '
     &    ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &    ,IDAT,ITIM,ILSQ,ICURPO
      ENDIF

!*          3.3   LOOP OVER ALL THE OBSERVATIONS

      ACTIVE_DATA_LOOP: DO JOBS = 2, IASSMI

!*          3.4   ALLOW ONE REPORT PER THINNING BOX ONLY

        IF(NINT(ZKEY(INDEX(JOBS))/100.).EQ.IOLDKEY) THEN

!*             3.4.1   CHECK THAT THIS PROCESSOR OWNS THE REPORT

          IPOS = IPOINT(INDEX(JOBS))
          IF(IOWNPE.EQ.INTREA(RGLSSM( 1,IPOS))) THEN
            ICURPO = INTREA(RGLSSM( 2,IPOS))
            IREPLN = INTREA(ROBSAR(ICURPO+NCMRLN))
            CALL CHRSTA(ROBSAR(ICURPO+1),IREPLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IREPLN,NR1EVENT(10))
          ENDIF
          RGLSSM( 3,IPOS) = 1.0
          LLREJEC = .TRUE.
        ELSE
          IOLDKEY = NINT(ZKEY(INDEX(JOBS))/100.)
          LLREJEC = .FALSE.
        ENDIF

!*          3.5   PRINT THINNING INFORMATION

        JS = INDEX(JOBS)
        IPOS = IPOINT(JS)
        ZLAT = RGLSSM( 4,IPOS)*RDEGREES
        ZLON = RGLSSM( 5,IPOS)*RDEGREES
        IDAT = INTREA(RGLSSM( 9,IPOS))
        ITIM = INTREA(RGLSSM(10,IPOS))
        ILSQ = INTREA(RGLSSM( 6,IPOS))
        ICURPO = INTREA(RGLSSM( 2,IPOS))
        IF(LSCDPR .AND. LLREJEC) THEN
          WRITE(IU,'(1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &      ,2(1X,I10),1X,I2,1X,I10)') ' THINNED:  '
     &      ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &      ,IDAT,ITIM,ILSQ,ICURPO
        ELSEIF(LSCDPR) THEN
          WRITE(IU,'(/,1X,A,2(1X,I6),1X,I8,1X,F16.2,1X,2F8.2,1X
     &      ,2(1X,I10),1X,I2,1X,I10)') ' - OK. -   '
     &      ,JOBS,JS,IOLDKEY,ZKEY(JS),ZLAT,ZLON
     &      ,IDAT,ITIM,ILSQ,ICURPO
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
      END SUBROUTINE THISSM
