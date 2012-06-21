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
!        D.Dent        : 99-05-06  allow re-ALLOCATE
!        V. Casse      : 99-08     Cleaning
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXDEPL ,JPMXOTP  ,JPMXOCT
USE PARDIMO  , ONLY : JPXDEP   ,JPXTIM   ,JPXSOBT  ,JPXVAR   ,JPXAREA
USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,&
            &NOBTOTG  ,NACTIM   ,NMXSOBT  ,NMXAREA  ,&
            &NOBTOTM  ,&
            &NMXSET   ,NMXLEN   ,&
            &NOBTOV   ,NOBSCA   ,NOBNTV   ,&
            &NOBTOVG  ,NOBTOVBP ,NOBTOVMX
USE YOMVAR   , ONLY : NSIMU    ,NUPTRA
USE YOMEROB  , ONLY : NMXXENT  ,NZA1     ,NZA2
USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LOBS     ,LSIMOB   ,&
            &LMESSP   ,NPROC
USE YOMCT0B  , ONLY : LECMWF
USE YOMPHY   , ONLY : LSOLV
USE YOMCMA   , ONLY : NMXDEP   ,NMXNVO   ,NMXVAR   ,NMXOTP   ,&
           &NMXOCT   ,NMXDCL   ,NDEPLISL ,NODEPT   ,NRESUPD

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMAUNIT, imxlen


character(len=20) env
!*    ------------------------------------------------------------------
!        1. Set up the dimensions of the obs cost-function tables, i.e.
!           number of obs types,sub-ob types,variable types, areas.
!           -------------------------------------------------------

IF(.NOT.ALLOCATED(NOBTOVBP)) THEN
  ALLOCATE(NOBTOVBP(NPROC))
  WRITE(KULOUT,9) 'NOBTOVBP',SIZE(NOBTOVBP),SHAPE(NOBTOVBP)
ENDIF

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


IF ( .NOT.LSIMOB .AND. LOBS ) THEN
  IF (LECMWF) THEN
    NMXNVO = 300
  ELSE
    NOBSCA = 1
    NMXNVO = 150
  ENDIF
ELSE
  NMXNVO = 1
ENDIF

!*          2.9   MAX. LEN. OF CMA DDR

IF (.NOT.LCANARI) THEN
  IF (.NOT.LSIMOB .AND. LOBS) THEN
    NMXDCL = 512
  ELSE
    NMXDCL = 1
  ENDIF
ENDIF

IF ( LSIMOB .OR. .NOT.LOBS ) THEN
  NOBTOT   = 1
  NOBTOV   = 1
  NOBNTV   = 1
  NOBTOVG  = NOBTOV
  NOBTOVBP(1)=NOBTOV
  NOBTOVMX = NOBTOV
  NOBSCA   = 1
  NACTIM   = 1
  NOBSLN   = 1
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
  NODEPT   = 0
  NRESUPD  = 0
  CALL OBADAT(ICMAUNIT)
  IF (.NOT.LMESSP) THEN
    NOBTOTG    = NOBTOT
    NOBTOVG    = NOBTOV
    NOBTOVBP(1)= NOBTOV
    NOBTOVMX   = NOBTOV
    NOBTOTM    = NOBTOT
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
    imxlen=0
    call getenv('NMXLEN',env)
    if (env /= ' ') then
      read(env,*,err=9999) imxlen
      if (imxlen > 0) NMXLEN = imxlen
    endif
9999 continue
    write(KULOUT,*)'SUDIMO: imxlen, NMXLEN = ',&
                       imxlen, NMXLEN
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
WRITE(UNIT=KULOUT,FMT='('' NMXNVO  ='',I7)')NMXNVO
WRITE(UNIT=KULOUT,FMT='('' NOBTOT  ='',I7,'' NOBTOV  ='',I7,&
                        &'' NOBNTV  ='',I7,'' NOBSCA  ='',I7,/,&
                        &'' NACTIM  ='',I7,&
                        &'' NOBSLN  ='',I8,&
                        &'' NOBTOVG ='',I7,'' NOBTOVMX='',I7,/,&
                        &'' NOBTOVBP='',50(2X,10I8,/))')&
        &NOBTOT,NOBTOV,NOBNTV,NOBSCA,NACTIM,NOBSLN &
       &,NOBTOVG,NOBTOVMX,NOBTOVBP
WRITE(UNIT=KULOUT,FMT='('' NDEPLISL='',I7,'' NMXDEP  ='',I7)')NDEPLISL,NMXDEP
WRITE(UNIT=KULOUT,FMT='('' NMXSET  ='',I7,'' NMXLEN  ='',I7)')NMXSET,NMXLEN

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!----------------------------------------------------------------------
RETURN
END SUBROUTINE SUDIMO
