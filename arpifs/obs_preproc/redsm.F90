SUBROUTINE REDSM(KLEN)

!**** SUBROUTINE REDSM - FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!          HEIKKI JARVINEN   ECMWF          31/DEC/1996
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!**   INTERFACE
!     ---------

!        CALL REDSM(KLEN)
!     WHERE KLEN  = DB LEN

!        REDSM IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE GLOBAL ARRAY OF TEMP/SYNOP REPORTS AND FIND THE
!     PAIRS.

!     REFERENCE REPORT A TEMP:

!     * SYNOP REPORT:
!       - MASS OBSERVATION IS REDUNDANT FOR TEMP MASS OBSERVATION,
!         IF TEMP DATUM BELOW (SYNOP DATUM PRESSURE - 50hPa)

!*    EXTERNALS
!     ---------

!        REFTIM - GET REFERENCE TIME
!        REDTS  - TEMP/SYNOP MASS INFO REDUNDANCY

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP
USE YOMANA   , ONLY : NANDAT   ,NANTIM
USE YOMANCS  , ONLY : RDEGREES
USE YOMSCC   , ONLY : LSCDPR
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMDB    , ONLY : ROBHDR   ,MOBHDR   ,&
            &         MDBDAT   ,MDBETM   ,MDBSID   ,MDBOTP   ,&
            &         MDBTLA   ,MDBTLO   ,MDBRST   ,MDBONM   ,&
	    &         MDBLAT   ,MDBLON
USE ecsort   , ONLY : keysort


IMPLICIT NONE

REAL_B,allocatable :: ZGLMAS(:,:)

!     DUMY INTEGER SCALARS
INTEGER_M :: KLEN

!     LOCAL INTEGER ARRAYS
INTEGER_M :: IRSTA(4)


CHARACTER (LEN=5) CLRFTYP,CLOBTYP

INTEGER_M,DIMENSION(:), ALLOCATABLE :: JSTA(:), JEND(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAN, ICU, IEND, INSQ, IOBDAT, IOBETM, IOBTYP,&
             &IRF, IRFDAT, IRFETM, IRFTYP, &
             &ISTA, ISYNPO, ITEMPO, JOBS, ICURPO, IREFPO,&
             &JREF, JSEQ, ILEN, ICOUNT, IGLMAS, INGLMAS, INADA,&
             &INSTA, INEND, IDIM, ICMONM

INTEGER_M :: iret, isize, mkey(2)


!     LOCAL REAL SCALARS
REAL_B :: ST, ZIDOBS, ZIDREF, ZOBLAT, ZOBLON, ZRFLAT, ZRFLON


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        0.       INFORM
!                 ------

WRITE(NULOUT,'(''     REDUNDANT SYNOP/TEMP MASS INFO '')')
ILEN = KLEN
!*
!     ------------------------------------------------------------------

!        1.       STUDY OBSERVATIONS
!                 ------------------

!*
!           1.1   LOOP OVER OBSERVATIONS

IGLMAS = 0
OBS_LOOP1: DO JOBS = 1, ILEN
  ICURPO    = JOBS
  IOBTYP    = MOBHDR(ICURPO,MDBOTP)
  IF(IOBTYP /= NSYNOP .AND. IOBTYP /=NTEMP) CYCLE OBS_LOOP1

!*          1.2   ACCEPT ACTIVE REPORTS ONLY

  CALL NGERSTA(MOBHDR(ICURPO,MDBRST),ICOUNT,IRSTA)
  IF(IRSTA(2) == 1.OR. IRSTA(3) == 1.OR. IRSTA(4) == 1) CYCLE OBS_LOOP1

!*          1.3   ACCEPT ONLY REPORTS CONTAINING ACTIVE DATA

  CALL NGENADA(ICURPO,INADA)
  IF(INADA == 0) CYCLE OBS_LOOP1

!*          1.4   UPDATE COUNTER

  IGLMAS = IGLMAS+ 1

!*          1.5   CLOSE THE LOOP

ENDDO OBS_LOOP1

!     ------------------------------------------------------------------

!        2.       ALLOCATE AND PRESET GLOBAL ARRAYS
!                 ---------------------------------

!*          2.0   INFORM

IF(LSCDPR) THEN
  WRITE(NULOUT,'('' *** NO. OF TEMP/SYNOP REPORTS:'',I10)') IGLMAS
ENDIF
INGLMAS = IGLMAS
IF(INGLMAS == 0)  GO TO 10

!*          2.1   PRESET

INSTA  = 1
INEND  = INGLMAS
IDIM   = INGLMAS

!*          2.2

ALLOCATE(JSTA(IDIM))
IF(LSCDPR) THEN
  WRITE(NULOUT,9990) 'JSTA  ',SIZE(JSTA),SHAPE(JSTA)
ENDIF

!*          2.3

ALLOCATE(JEND(IDIM))
IF(LSCDPR) THEN
  WRITE(NULOUT,9990) 'JEND  ',SIZE(JEND),SHAPE(JEND)
ENDIF

!*          2.4        POINTER/SORT ARRAY

ALLOCATE(ZGLMAS(3,INGLMAS))
IF(LSCDPR) THEN
  WRITE(NULOUT,9990) 'ZGLMAS   ',SIZE(ZGLMAS   ),SHAPE(ZGLMAS   )
ENDIF
ZGLMAS(:,:) = _ZERO_

!*          2.5        FORMAT

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!*
!     ------------------------------------------------------------------

!        3.       FILL GLOBAL ARRAYS

IGLMAS = 0

!*
!           3.1   LOOP OVER OBSERVATIONS

OBS_LOOP2: DO JOBS = 1, ILEN
  ICURPO    = JOBS
  IOBTYP    = MOBHDR(ICURPO,MDBOTP)
  IF(IOBTYP /= NSYNOP .AND. IOBTYP /=NTEMP) CYCLE OBS_LOOP2
  ICMONM    = MOBHDR(ICURPO,MDBONM)

!*          3.2   ACCEPT ACTIVE REPORTS ONLY

  CALL NGERSTA(MOBHDR(ICURPO,MDBRST),ICOUNT,IRSTA)
  IF(IRSTA(2) == 1.OR. IRSTA(3) == 1.OR. IRSTA(4) == 1) CYCLE OBS_LOOP2

!*          3.3   ACCEPT ONLY REPORTS CONTAINING ACTIVE DATA

  CALL NGENADA(ICURPO,INADA)
  IF(INADA == 0) CYCLE OBS_LOOP2

!*          3.4   UPDATE COUNTER

  IGLMAS = IGLMAS + 1

!           3.5   FILL ARRAY

  ZGLMAS( 1,IGLMAS) = ICURPO
  ZGLMAS( 2,IGLMAS) = ROBHDR(ICURPO,MDBSID)
  ZGLMAS( 3,IGLMAS) = ICMONM

!           3.6   CLOSE THE LOOP

ENDDO OBS_LOOP2

!           3.7   CROSS CHECK

IF(IGLMAS /= INGLMAS) THEN
  WRITE(NULERR,'('' *** ERROR IN REDSM (1): '')')
  WRITE(NULERR,'(''     IGLMAS = '',I10)') IGLMAS
  WRITE(NULERR,'(''     INGLMAS= '',I10)') INGLMAS
  CALL ABOR1('REDSM: ERROR 1')
ENDIF
!*
!     ------------------------------------------------------------------

!        4.       SORT
!                 ----

mkey(1) = 2
mkey(2) = 3
isize = INGLMAS
CALL KEYSORT(iret, ZGLMAS, isize,multikey=mkey, transposed=.TRUE.)

!*
!     ------------------------------------------------------------------

!        5.       PRECALCULATE POINTERS TO STATION SEQUENCES
!                 ------------------------------------------
!*
!           5.0   INITIALIZE

INSQ = 0
ISTA = 1
IEND = 1
ICURPO = ZGLMAS(1,1)
ST = ROBHDR(ICURPO,MDBSID)
!*
!           5.1   LOOP OVER THE GLOBAL TEMP/SYNOP ARRAY


DO JOBS = 2, INEND
  ICURPO = ZGLMAS(1,JOBS)

!*          5.2   SEARCH FOR A SEQUENCE OF MORE THAN 2 SAME STATION IDS
!                 AND COMPOSE THE INITIAL ENTRIES FOR DISTRIBUTION

  IF(ROBHDR(ICURPO,MDBSID) == ST) THEN
    IEND = JOBS
  ELSE
    IF(IEND > ISTA) THEN
      INSQ = INSQ + 1
      JSTA(INSQ) = ISTA
      JEND(INSQ) = IEND
    ENDIF
    ST = ROBHDR(ICURPO,MDBSID)
    ISTA = JOBS
    IEND = JOBS
  ENDIF
ENDDO
IF(IEND > ISTA) THEN
  INSQ = INSQ + 1
  JSTA(INSQ) = ISTA
  JEND(INSQ) = IEND
ENDIF
!*
!     ------------------------------------------------------------------

!        6.       STUDY ALL THE SEQUENCES
!                 -----------------------
!*
!           6.1   START THE LOOP OVER THE SEQUENCES

SEQUENCE_LOOP: DO JSEQ = 1, INSQ
!*
!           6.2   START THE LOOP OVER THE SEQUENCES

  OUTER_LOOP: DO JREF = JSTA(JSEQ), JEND(JSEQ)
    IREFPO = ZGLMAS(1,JREF)

!*          6.3   OBSERVATION TYPE: ONLY TEMP ALLOWED

    IRFTYP = MOBHDR(IREFPO,MDBOTP)
    IF(IRFTYP /= NTEMP) CYCLE OUTER_LOOP
!*
!           6.4   COLLECT HEADER INFORMATION OF REFERENCE REPORT

    IF (LMFSCREEN) THEN
      ZRFLAT = ROBHDR(IREFPO,MDBLAT)
      ZRFLON = ROBHDR(IREFPO,MDBLON)
    ELSE
      ZRFLAT = ROBHDR(IREFPO,MDBTLA)
      ZRFLON = ROBHDR(IREFPO,MDBTLO)
    ENDIF
    ZIDREF = ROBHDR(IREFPO,MDBSID)
!*
!           6.5   START THE INNER LOOP

    INNER_LOOP: DO JOBS = JSTA(JSEQ), JEND(JSEQ)
      ICURPO = ZGLMAS(1,JOBS)

!*          6.6   EXCLUDE INCEST

      IF(JOBS == JREF) CYCLE INNER_LOOP

!*          6.7   OBSERVATION TYPE

      IOBTYP = MOBHDR(ICURPO,MDBOTP)
      IF(IOBTYP /= NSYNOP) CYCLE INNER_LOOP

!           6.10  LATITUDE, LONGITUDE

      IF (LMFSCREEN) THEN
        ZOBLAT = ROBHDR(ICURPO,MDBLAT)
        ZOBLON = ROBHDR(ICURPO,MDBLON)
      ELSE
        ZOBLAT = ROBHDR(ICURPO,MDBTLA)
        ZOBLON = ROBHDR(ICURPO,MDBTLO)
      ENDIF
      IF(ZRFLAT /= ZOBLAT) CYCLE INNER_LOOP
      IF(ZRFLON /= ZOBLON) CYCLE INNER_LOOP
!*
!           6.11  STATION ID

      ZIDOBS = ROBHDR(ICURPO,MDBSID)
      IF(ZIDREF /= ZIDOBS) CYCLE INNER_LOOP
!*
!     ------------------------------------------------------------------

!        7.       COMPARE OBSERVATIONS
!                 --------------------

!*          7.0   INITIALIZE POINTERS TO SYNOP REPORT

      ISYNPO = ICURPO

!*          7.1   INITIALIZE POINTERS TO TEMP  REPORT

      ITEMPO = IREFPO

!*          7.2   REDUNDANT MASS INFO IN TEMP/SYNOP PAIR

      CALL REDTS(ITEMPO,ISYNPO)

!*          7.3   INFORM

      IF(LSCDPR) THEN
        CLRFTYP = ' TEMP'
        CLOBTYP = 'SYNOP'
        ITEMPO = JREF
        IRFDAT = MOBHDR(ITEMPO,MDBDAT)
        IRFETM = MOBHDR(ITEMPO,MDBETM)
        IOBDAT = MOBHDR(ISYNPO,MDBDAT)
        IOBETM = MOBHDR(ISYNPO,MDBETM)
        CALL REFTIM(IRFDAT,IRFETM,IRF)
        CALL REFTIM(IOBDAT,IOBETM,ICU)
        CALL REFTIM(NANDAT,NANTIM,IAN)
        WRITE(NULOUT,'('' REDUNDANT(2) '',A5,''/'',A5,&
         &'' AT '',2(F7.2,1X),&
         &'' AN-TIME '',I8,1X,I6,'' REF: DT '',I4,&
         &'' OBS: DT '',I4)')&
         &CLRFTYP,CLOBTYP,ZOBLAT*RDEGREES,&
         &ZOBLON*RDEGREES,NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)
      ENDIF

!     ------------------------------------------------------------------

!        8.       CLOSE THE LOOP OVER ...
!                 -----------------------

!*          8.1   ... THE OBSERVATIONS

    ENDDO INNER_LOOP

!*          8.2   ... THE OBSERVATIONS

  ENDDO OUTER_LOOP

!*          8.3   ... THE SEQUENCES

ENDDO SEQUENCE_LOOP
!*
!     ------------------------------------------------------------------

!        9.       DEALOC
!                 ------

9 CONTINUE
DEALLOCATE(JSTA)
DEALLOCATE(JEND)
DEALLOCATE(ZGLMAS)

!*
!     ------------------------------------------------------------------

!        10.      RETURN
!                 ------
10 CONTINUE
RETURN
END SUBROUTINE REDSM
