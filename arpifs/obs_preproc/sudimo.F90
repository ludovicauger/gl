SUBROUTINE SUDIMO(KULOUT)
!****-------------------------------------------------------------------
!**** *SUDIMO* - Setting up the dimensioning of the arrays related
!****            to observations.
!****-------------------------------------------------------------------
!***  Purpose. Initialisation of common YOMDIMO containing the dimensions
!***  -------  of arrays related to observations.
!**   Interface.
!**   ---------
!**   *CALL* * SUDIMO(KULOUT)*
!**         KULOUT:  logical unit for the output
!**         The common YOMDIMO is an implicit output of SUDIMO
!**   Externals.
!     ---------
!        OBADAT - GET RELEVANT INFORMATIONS FROM OBS. FILE
!     Modifications
!     -------------
!        Jean Pailleux and Drasko Vasiljevic 89 - 92
!        H. Jarvinen   : 95-09-20  New CMA- file format
!        R. Saunders   : 97-09-19  Add 1 more TOVS channel
!        Per Unden     : 97-10-23  Use TEMP significant levels
!        Erik Andersson: 98-08-18  Moved TOVS levels/chans to SURAD
!        Erik Andersson: 98-08-18  TOVS control variable
!        V. Casse      : 99-08     Cleaning
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXDEPL ,JPMXOTP  ,JPMXOCT
USE PARDIMO  , ONLY : JPXDEP   ,JPXTIM   ,JPXSOBT  ,JPXVAR   ,JPXAREA
USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,&
           &NOBTOTG  ,NACTIM   ,NMXSOBT  ,NMXAREA  ,&
           &NMXOBS   ,NMXTOV   ,NOBTOTM  ,NMXNTV   ,NMXSCA   ,&
           &NMXTIM   ,NOBSML   ,NMXSET   ,NMXLEN   ,&
           &NOBTOV   ,NOBSCA   ,NOBNTV   ,NOBFNUM  ,&
           &NOBTOVG  ,NOBTOVBP ,NOBTOVMX
USE YOMVAR   , ONLY : NSIMU    ,NUPTRA
USE YOMEROB  , ONLY : NMXXENT  ,NZA1     ,NZA2
USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LOBS     ,LSIMOB   ,&
           &LSIMUL   ,LMESSP   ,NPROC
USE YOMCT0B  , ONLY : LECMWF
USE YOMPHY   , ONLY : LSOLV
USE YOMCMA   , ONLY : NMXDEP   ,NMXNVO   ,NMXVAR   ,NMXOTP   ,&
           &NMXOCT   ,NMXDCL   ,NDEPLISL ,NODEPT   ,NRESUPD

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMAUNIT

!*    ------------------------------------------------------------------
!        1. Set up the dimensions of the obs cost-function tables, i.e.
!           number of obs types,sub-ob types,variable types, areas.
!           -------------------------------------------------------

ALLOCATE(NOBTOVBP(NPROC))
WRITE(KULOUT,9) 'NOBTOVBP',SIZE(NOBTOVBP),SHAPE(NOBTOVBP)

NMXOTP  = JPMXOTP   ! MAX. NO. OF OBS. TYPES (10) --- JPNOTP=10 !!!
NMXOCT  = JPMXOCT   ! MAX. NO. OF OBS. CODE TYPES (11)
NMXSOBT = JPXSOBT   ! MAX. NO. OF SUB-OBS. TYPES (3)
NMXVAR  = 24        ! MAX. NO. OF VARIABLES (25) ceci est provisoire est DOIT etre change !
NMXAREA = JPXAREA   ! MAX. NO. OF AREAS (20)
NMXDEP  = JPXDEP    ! MAX. NO. OF EXTRA OBS. DEP./UPDATES (100)
NDEPLISL = JPMXDEPL ! LEN. DEP. LIST PER SIMULATION (319)

! LEN. OF OBS. ERROR TABLES

NMXXENT=  9
NZA1   =  10
NZA2   =  20

!*    ------------------------------------------------------------------
!        2. Prescribe some max value
!           ------------------------

IF (LSIMOB .OR. .NOT.LOBS) THEN
  NMXOBS = 3
  NMXTOV = 1
  NMXSCA = 1
  NMXTIM = 1
  NOBSML = 1
  NMXNVO = 1
ELSE
  NMXOBS = 140000   ! MAX. NO. OF OBSERVATIONS
  NMXTOV =  40000   ! MAX. NO. OF TOVS
  NMXSCA =  40000   ! MAX. NO. OF SCATT
  NMXTIM = JPXTIM   ! MAX. NO. TIME SLOTS
  IF (NCONF == 151) NMXTIM = 7
  IF (LCANARI) NMXTIM = 1
  NOBSML = 50000000 ! MAX. LEN. OF OBS. ARRAY
  IF (LSIMUL) NOBSML = 17049600
  NMXNVO = 300      ! MAX. NO. OF LEVELS
  IF (LCANARI .AND. NCONF/100 == 3) NMXNVO = 1
  IF (LSIMUL) NMXNVO = 70
ENDIF

NMXNTV = NMXOBS - NMXTOV - NMXSCA ! MAX. NO. OF NON-(TOVS/SCA) OBS = (CONV+SATOBS)


!*          2.1  GET THE ACTUAL VALUES FOR THESE PARAMETERS AND
!                IN CASE OF VARIATIONAL JOB REDEFINE OBS. I/O UNITS


IF (LSIMOB .OR. .NOT.LOBS) THEN
  NOBTOT   = NMXOBS
  NOBTOV   = NMXTOV
  NOBNTV   = NMXNTV
  NOBTOVG  = NOBTOV
  NOBTOVBP(1)=NOBTOV
  NOBTOVMX = NOBTOV
  NOBSCA   = NMXSCA
  NACTIM   = NMXTIM
  NOBSLN   = NOBSML
  NOBFNUM  = NMXTIM
  NODEPT   = 0
  NRESUPD  = 0
ELSE
  CALL CHAOBSIO
  CALL SUCMAD1
  CALL SUCMAD2
  CALL SUCMOCTP(KULOUT)
  ICMAUNIT = 1
  NOBTOT   = 0
  NOBTOV   = 0
  NOBNTV   = 0
  NOBSCA   = 0
  NACTIM   = 0
  NOBSLN   = 0
  CALL OBADAT(ICMAUNIT)
  IF (.NOT.LMESSP) THEN
    NOBTOTG    = NOBTOT
    NOBTOVG    = NOBTOV
    NOBTOVBP(1)= NOBTOV
    NOBTOVMX   = NOBTOV
    NOBTOTM    = NOBTOT
  ENDIF
ENDIF

!*          2.2  CHECK ACTUAL VALUES AGAINST MAX.

IF (NOBTOT > NMXOBS) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBTOT  ='',I7)') NOBTOT
  WRITE(UNIT=KULOUT,FMT='('' NMXOBS  ='',I7)') NMXOBS
  CALL ABOR1('SUDIMO: ERROR 1')
ENDIF

IF (NOBTOV > NMXTOV) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBTOV  ='',I7)') NOBTOV
  WRITE(UNIT=KULOUT,FMT='('' NMXTOV  ='',I7)') NMXTOV
  CALL ABOR1('SUDIMO: ERROR 2')
ENDIF

IF (NOBNTV > NMXNTV) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBNTV  ='',I7)') NOBNTV
  WRITE(UNIT=KULOUT,FMT='('' NMXNTV  ='',I7)') NMXNTV
  CALL ABOR1('SUDIMO: ERROR 3')
ENDIF

IF (NOBSCA > NMXSCA) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBSCA  ='',I7)') NOBSCA
  WRITE(UNIT=KULOUT,FMT='('' NMXSCA  ='',I7)') NMXSCA
  CALL ABOR1('SUDIMO: ERROR 4')
ENDIF

IF (NACTIM > NMXTIM) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NACTIM  ='',I7)') NACTIM
  WRITE(UNIT=KULOUT,FMT='('' NMXTIM  ='',I7)') NMXTIM
  IF (NCONF == 151) THEN
    NACTIM = NMXTIM
    WRITE(UNIT=KULOUT,FMT='('' NACTIM RESET TO NMXTIM'')')
  ELSE
    CALL ABOR1('SUDIMO: ERROR 5')
  ENDIF
ENDIF

IF (NOBSLN > NOBSML) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBSLN  ='',I8)') NOBSLN
  WRITE(UNIT=KULOUT,FMT='('' NOBSML  ='',I8)') NOBSML
  CALL ABOR1('SUDIMO: ERROR 6')
ENDIF

IF (NOBFNUM > NMXTIM) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NOBFNUM ='',I7)') NOBFNUM
  WRITE(UNIT=KULOUT,FMT='('' NMXTIM  ='',I7)') NMXTIM
  IF(NCONF == 151)    THEN
    NOBFNUM=NMXTIM
    WRITE(UNIT=KULOUT,FMT='('' NOBFNUM RESET TO NMXTIM'')')
  ELSE
    CALL ABOR1('SUDIMO: ERROR 7')
  ENDIF
ENDIF

IF (NODEPT > NMXDEP) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NODEPT  ='',I7)') NODEPT
  WRITE(UNIT=KULOUT,FMT='('' NMXDEP  ='',I7)') NMXDEP
  CALL ABOR1('SUDIMO: ERROR 8')
ENDIF

IF (NDEPLISL < NSIMU) THEN
  WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
  WRITE(UNIT=KULOUT,FMT='('' NDEPLISL='',I7)') NDEPLISL
  WRITE(UNIT=KULOUT,FMT='('' NSIMU   ='',I7)') NSIMU
  CALL ABOR1('SUDIMO: ERROR 9')
ENDIF
!*    ------------------------------------------------------------------
!        3.        Set up the arrays organising the obs sets
!                  -----------------------------------------

IF (LSIMOB .OR. .NOT.LOBS) THEN
  NMXLEN = 1
  NMXSET = 1
ELSE
  IF (LMESSP) THEN
    NMXLEN = 511
  ELSE
    NMXLEN = 64*2
  ENDIF
  NMXSET = NOBTOT/NMXLEN + 80
ENDIF

!*    ------------------------------------------------------------------
!        6.        PRINT OUT SET-UP
!                  ----------------

WRITE(UNIT=KULOUT,FMT='('' SUDIMO SETUP:'')')
WRITE(UNIT=KULOUT,FMT='('' NMXOTP  ='',I7,'' NMXSOBT ='',I7,&
                       &'' NMXVAR  ='',I7,'' NMXAREA ='',I7)')&
                       &NMXOTP,NMXSOBT,NMXVAR,NMXAREA
WRITE(UNIT=KULOUT,FMT='('' NMXOBS  ='',I7,'' NMXTOV  ='',I7,&
                       &'' NMXNTV  ='',I7,'' NMXSCA  ='',I7,/,&
                       &'' NMXTIM  ='',I7,'' NOBSML  ='',I8)')&
                       &NMXOBS,NMXTOV,NMXNTV,NMXSCA,NMXTIM,NOBSML
WRITE(UNIT=KULOUT,FMT='('' NMXNVO  ='',I7)') NMXNVO
WRITE(UNIT=KULOUT,FMT='('' NOBTOT  ='',I7,'' NOBTOV  ='',I7,&
                       &'' NOBNTV  ='',I7,'' NOBSCA  ='',I7,/,&
                       &'' NACTIM  ='',I7,&
                       &'' NOBSLN  ='',I8,'' NOBFNUM ='',I7,&
                       &'' NOBTOVG ='',I7,'' NOBTOVMX='',I7,/,&
                       &'' NOBTOVBP='',50(2X,10I8,/))')&
                       &NOBTOT,NOBTOV,NOBNTV,NOBSCA,NACTIM,NOBSLN,NOBFNUM &
                       &,NOBTOVG,NOBTOVMX,NOBTOVBP
WRITE(UNIT=KULOUT,FMT='('' NDEPLISL='',I7,'' NMXDEP  ='',I7)')NDEPLISL,NMXDEP
WRITE(UNIT=KULOUT,FMT='('' NMXSET  ='',I7,'' NMXLEN  ='',I7)')NMXSET,NMXLEN

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!----------------------------------------------------------------------
RETURN
END SUBROUTINE SUDIMO
