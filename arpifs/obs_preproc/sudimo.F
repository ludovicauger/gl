      SUBROUTINE SUDIMO(KULOUT)
!****-------------------------------------------------------------------
!**** *SUDIMO* - Setting up the dimensioning of the arrays related
!****            to observations.
!****-------------------------------------------------------------------
!     Purpose. Initialisation of common YOMDIMO containing the dimensions
!     -------  of arrays related to observations.
!**   Interface.
!**   ---------
!**   *CALL* * SUDIMO(KULOUT)*
!**         KULOUT:  logical unit for the output
!**         The common YOMDIMO is an implicit output of SUDIMO

!**   Externals.
!     ---------
!        OBADAT - GET RELEVANT INFORMATIONS FROM OBS. FILE

!     Author: Jean Pailleux & Drasko Vasiljevic
!     Date  : 89-11-24

!     Modifications
!     -------------
!        Jean Pailleux : 90-05-09
!        D. VASILJEVIC : 90-11-12
!        D. VASILJEVIC : 90-01-30
!        Jean Pailleux : 91-01-14
!        D. VASILJEVIC : 91-05-23
!        Jean Pailleux : 91-07-26  modify and add things for Ts,...
!        Jean Pailleux : 91-07-26  add things for scatterometer.
!        Erik Andersson: 91-12-31  Size of obs-set made multiple of 64
!        D. Vasiljevic : 92-05-06  LOBS switch
!        D. Giard      : 95-06-06  yomdimv moved to pardimo,yomdimo
!        H. Jarvinen   : 95-09-20 : New CMA- file format
!        Ph. Caille    : 96-03-11 : CANARI adaptation to CMAfile new format
!     ------------------------------------------------------------------

      USE PARCMA   , ONLY : JPMXDEPL ,JPMXOTP  ,JPMXOCT
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NLNDD1   ,NLNDD2   ,
     &            NLATM    ,NOBTOTG  ,NACTIM   ,NMXSOBT  ,NMXAREA  ,
     &            NMXOBS   ,NMXTOV   ,NOBTOTM  ,NMXNTV   ,NMXSCA   ,
     &            NMXTIM   ,NMXOBF   ,NOBSML   ,NMXSET   ,NMXLEN   ,
     &            NOBTOV   ,NOBSCA   ,NOBNTV   ,NOBFNUM  ,NGOMV    ,
     &            NGOSV    ,NGSMV    ,NGSSV    ,NGSCAV   ,NCSTO    ,
     &            NLSAT    ,NMXTCH   ,NMXTCHU
      USE YOMVAR   , ONLY : NSIMU
      USE YOMEROB  , ONLY : NNRZPAR  ,NCZR     ,NCXR     ,NCZRCOR  ,
     &            NMXXENT  ,NMXYENT  ,NDUM     ,NNLONS   ,NZA1     ,NZA2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LOBS     ,LSIMOB   ,
     &            LSIMUL   ,LMESSP   ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCMA   , ONLY : NMXDEP   ,NMXNVO   ,NMXVAR   ,NMXOTP   ,
     &            NMXOCT   ,NMXDCL   ,NDEPLISL ,NODEPT   ,NRESUPD

      IMPLICIT LOGICAL(L)

!*    ------------------------------------------------------------------
!        1. Set up the dimensions of the obs cost-function tables, i.e.
!           -----------------------------------------------------------
!           number of obs types,sub-ob types,variable types, areas.
!           -------------------------------------------------------

      NMXOTP = JPMXOTP
      NMXOCT = JPMXOCT

!*          1.1   MAX. NO. OF OBS. TYPES

      NMXOTP   = 10

!*          1.2   MAX. NO. OF SUB-OBS. TYPES

      NMXSOBT  =  3

!*          1.3   MAX. NO. OF VARIABLES + 1

      NMXVAR   = 23

!*          1.4   MAX. NO. OF AREAS

      NMXAREA  =  10

!*          1.5   MAX. NO. OF EXTRA OBS. DEP./UPDATES

      NMXDEP = 100

!*          1.6   LEN. DEP. LIST PER SIMULATION

      NDEPLISL = JPMXDEPL

!*          1.7   LEN. OF OBS. ERROR TABLES

      NMXXENT =   9
      NMXYENT =   9

      NNRZPAR =  10
      NCZR    =   8
      NCXR    =   8
      NCZRCOR =   2

      NDUM    = 236
      NNLONS  = 200
      NZA1   =  10
      NZA2   =  20
!*    ------------------------------------------------------------------
!        2. Prescribe max value for total number of observations and
!           total number of TOVS observations. Also obs arrays.
!           --------------------------------------------------------

!*          2.1   MAX. NO. OF OBSERVATIONS

      IF (LCANARI) THEN
        NMXOBS = 60000
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF(LSCREEN) THEN
          NMXOBS = 135000
        ELSE
          NMXOBS = 60000
        ENDIF
      ELSE
        NMXOBS = 2
      ENDIF

!*          2.2   MAX. NO. OF TOVS  AND SCATTEROM. OBSERVATIONS

      IF (LCANARI) THEN
        NMXTOV = 5000
        NMXSCA = 1
        NOBSCA = 1
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF(LSCREEN) THEN
          IF (LECMWF) THEN
            NMXSCA = 50000
          ELSE
            NMXSCA = 1
          ENDIF
          NMXTOV = 30000
        ELSE
          NMXSCA = 20000
          NMXTOV = 15000
        ENDIF
      ELSE
        NMXTOV = 1
        NMXSCA = 1
      ENDIF

!*          2.3   MAX. NO. OF NON-(TOVS/SCA) OBSERVATIONS (CONV+SATOBS)

      NMXNTV   =  NMXOBS - NMXTOV - NMXSCA

!*          2.4   MAX. NO. TIME SLOTS

      IF (LCANARI) THEN
        NMXTIM = 1
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF (NCONF.EQ.151) THEN
          NMXTIM = 7
        ELSE
          NMXTIM = 25
        ENDIF
      ELSE
        NMXTIM = 1
      ENDIF

!*          2.5   MAX. LEN. OF OBS. ARRAY

      IF (LCANARI) THEN
        NOBSML = 25 000 000
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF (LSIMUL) THEN
          NOBSML = 17049600
        ELSE
          NOBSML = 38500000
        ENDIF
      ELSE
        NOBSML = 1
      ENDIF

!*          2.6   MAX. NO. OBS. FILES

      IF (LCANARI) THEN
        NMXOBF = 1
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF (NCONF.EQ.151) THEN
          NMXOBF = 7
        ELSE
          NMXOBF = 25
        ENDIF
      ELSE
        NMXOBF = 1
      ENDIF

!*          2.7   MAX. NO. OF LEVELS

      IF (LCANARI)    THEN
        IF (NCONF/100.EQ.3) THEN
          NMXNVO = 1
        ELSE
          NMXNVO = 150
        ENDIF
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        IF (LSIMUL) THEN
          NMXNVO = 70
        ELSE
          IF (LECMWF) THEN
            IF(LSCREEN) THEN
              NMXNVO = 300
            ELSE
              NMXNVO = 30
            ENDIF
          ELSE
            NMXNVO = 150
          ENDIF
        ENDIF
      ELSE
        NMXNVO = 1
      ENDIF

!*          2.8   MAX. NO. OF MODEL LATITUDES

      IF (LCANARI) THEN
        NLATM = 161
      ELSEIF (.NOT.LSIMOB .AND. LOBS) THEN
        NLATM = 161
      ELSE
        NLATM = 1
      ENDIF

!*          2.9   MAX. LEN. OF CMA DDR

      IF (.NOT.LCANARI) THEN
        IF (.NOT.LSIMOB .AND. LOBS) THEN
          NLNDD1 = 512
          NLNDD2 = 512
        ELSE
          NLNDD1 = 1
          NLNDD2 = 1
        ENDIF
        NMXDCL = MAX(NLNDD1,NLNDD2)
      ENDIF

!*          2.10  GET THE ACTUAL VALUES FOR THESE PARAMETERS AND
!                 IN CASE OF VARIATIONAL JOB REDEFINE OBS. I/O UNITS


      IF ( .NOT.LSIMOB ) THEN
        IF ( LOBS ) THEN
          CALL CHAOBSIO
          CALL SUCMAD1
          CALL SUCMAD2
          CALL SUCMOCTP(NULOUT)
          ICMAUNIT = 1
          NOBTOT   = 0
          NOBSLN   = 0
          NOBNTV   = 0
          NOBTOV   = 0
          NACTIM   = 0
          NOBSCA   = 0
          CALL OBADAT(ICMAUNIT)
          IF (.NOT.LMESSP) THEN
            NOBTOTG = NOBTOT
            NOBTOTM = NOBTOT
          ENDIF
        ELSE
          NOBTOT   = NMXOBS
          NOBTOV   = NMXTOV
          NOBNTV   = NMXNTV
          NOBSCA   = NMXSCA
          NACTIM   = NMXTIM
          NOBSLN   = NOBSML
          NOBFNUM  = NMXOBF
          NODEPT   = 0
          NRESUPD  = 0
        ENDIF
      ELSE
        NOBTOT   = NMXOBS
        NOBTOV   = NMXTOV
        NOBNTV   = NMXNTV
        NOBSCA   = NMXSCA
        NACTIM   = NMXTIM
        NOBSLN   = NOBSML
        NOBFNUM  = NMXOBF
        NODEPT   = 0
        NRESUPD  = 0
      ENDIF

!*          2.11  CHECK ACTUAL VALUES AGAINST MAX.

      IF (NOBTOT.GT.NMXOBS) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBTOT  ='',I7)') NOBTOT
        WRITE(UNIT=KULOUT,FMT='('' NMXOBS  ='',I7)') NMXOBS
        CALL ABOR1('SUDIMO: ERROR 1')
      ENDIF

      IF (NOBTOV.GT.NMXTOV) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBTOV  ='',I7)') NOBTOV
        WRITE(UNIT=KULOUT,FMT='('' NMXTOV  ='',I7)') NMXTOV
        CALL ABOR1('SUDIMO: ERROR 2')
      ENDIF

      IF (NOBNTV.GT.NMXNTV) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBNTV  ='',I7)') NOBNTV
        WRITE(UNIT=KULOUT,FMT='('' NMXNTV  ='',I7)') NMXNTV
        CALL ABOR1('SUDIMO: ERROR 3')
      ENDIF

      IF (NOBSCA.GT.NMXSCA) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBSCA  ='',I7)') NOBSCA
        WRITE(UNIT=KULOUT,FMT='('' NMXSCA  ='',I7)') NMXSCA
        CALL ABOR1('SUDIMO: ERROR 4')
      ENDIF

      IF (NACTIM.GT.NMXTIM) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NACTIM  ='',I7)') NACTIM
        WRITE(UNIT=KULOUT,FMT='('' NMXTIM  ='',I7)') NMXTIM
        IF (NCONF.EQ.151) THEN
          NACTIM = NMXTIM
          WRITE(UNIT=KULOUT,FMT='('' NACTIM RESET TO NMXTIM'')')
        ELSE
          CALL ABOR1('SUDIMO: ERROR 5')
        ENDIF
      ENDIF

      IF (NOBSLN.GT.NOBSML) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBSLN  ='',I8)') NOBSLN
        WRITE(UNIT=KULOUT,FMT='('' NOBSML  ='',I8)') NOBSML
        CALL ABOR1('SUDIMO: ERROR 6')
      ENDIF

      IF (NOBFNUM.GT.NMXOBF) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NOBFNUM ='',I7)') NOBFNUM
        WRITE(UNIT=KULOUT,FMT='('' NMXOBF  ='',I7)') NMXOBF
        IF(NCONF.EQ.151)    THEN
          NOBFNUM=NMXOBF
          WRITE(UNIT=KULOUT,FMT='('' NOBFNUM RESET TO NMXOBF'')')
        ELSE
          CALL ABOR1('SUDIMO: ERROR 7')
        ENDIF
      ENDIF

      IF (NODEPT.GT.NMXDEP) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NODEPT  ='',I7)') NODEPT
        WRITE(UNIT=KULOUT,FMT='('' NMXDEP  ='',I7)') NMXDEP
        CALL ABOR1('SUDIMO: ERROR 8')
      ENDIF

      IF (NDEPLISL.LT.NSIMU) THEN
        WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDIMO'')')
        WRITE(UNIT=KULOUT,FMT='('' NDEPLISL='',I7)') NDEPLISL
        WRITE(UNIT=KULOUT,FMT='('' NSIMU   ='',I7)') NSIMU
        CALL ABOR1('SUDIMO: ERROR 9')
      ENDIF
!*    ------------------------------------------------------------------
!        3.        Set up the dimensions for the tables of model var at
!                  obs points: GOMMV,...,.and the arrays organising the
!                  obs sets
!                  ----------------------------------------------------
!***  NON-TOVS
!     NGOMV    = 4
      NGOMV    = 6
      NGOSV    = 6
!***  TOVS
!     NGSMV    = 2
      NGSMV    = 4
      NGSSV    = 8
!***  SCATT.
      NGSCAV   = 6

      NMXSET   =   1
      NMXLEN   =   1
      IF(.NOT.LSIMOB)     THEN
        IF(LOBS)             THEN
          IF (LMESSP) THEN
            NMXLEN=511
          ELSE
            NMXLEN   = 64*2
          ENDIF
          NMXSET   = NOBTOT/NMXLEN+80
        ENDIF
      ENDIF

!*    ------------------------------------------------------------------
!        4.   Set up dimensions for special TOVS computations
!             -----------------------------------------------

      NLSAT    = 1
      NMXTCH   = 1
      NMXTCHU  = 1
      IF(.NOT.LSIMOB) THEN
        IF(LOBS)        THEN
          NLSAT    = 40
          NMXTCH   = 27
          NMXTCHU  = 19
          NMXTCHU  = MIN(NMXTCHU,NMXTCH)
        ENDIF
      ENDIF
!*    ------------------------------------------------------------------
!        5.        CONSTANT FIELD AT OBS. POINTS SET-UP
!                  ------------------------------------

      NCSTO = 6
      IF (LCANARI) THEN
        NCSTO = NCSTO + 2
        IF (LSOLV) THEN
          NCSTO = NCSTO + 4
        ENDIF
      ENDIF

!*    ------------------------------------------------------------------
!        6.        PRINT OUT SET-UP
!                  ----------------

      WRITE(UNIT=KULOUT,FMT='('' SUDIMO SETUP:'')')
      WRITE(UNIT=KULOUT,FMT='('' NMXOTP  ='',I7,'' NMXSOBT ='',I7,
     &                        '' NMXVAR  ='',I7,'' NMXAREA ='',I7)')
     &                           NMXOTP,NMXSOBT,NMXVAR,NMXAREA
      WRITE(UNIT=KULOUT,FMT='('' NMXOBS  ='',I7,'' NMXTOV  ='',I7,
     &                        '' NMXNTV  ='',I7,'' NMXSCA  ='',I7,/,
     &                        '' NMXTIM  ='',I7,'' NOBSML  ='',I8,
     &                        '' NMXTCH  ='',I7,'' NMXTCHU ='',I7)')
     &        NMXOBS,NMXTOV,NMXNTV,NMXSCA,NMXTIM,NOBSML,NMXTCH,NMXTCHU
      WRITE(UNIT=KULOUT,FMT='('' NMXOBF  ='',I7,
     &                        '' NMXNVO  ='',I7,'' NLATM   ='',I7,
     &                        '' NLNDD1  ='',I7,'' NLNDD2  ='',I7)')
     &        NMXOBF,NMXNVO,NLATM ,NLNDD1,NLNDD2
      WRITE(UNIT=KULOUT,FMT='('' NOBTOT  ='',I7,'' NOBTOV  ='',I7,
     &                        '' NOBNTV  ='',I7,'' NOBSCA  ='',I7,
     &                        '' NACTIM  ='',I7,/,
     &                        '' NOBSLN  ='',I8,'' NOBFNUM ='',I7)')
     &        NOBTOT,NOBTOV,NOBNTV,NOBSCA,NACTIM,NOBSLN,NOBFNUM
      WRITE(UNIT=KULOUT,FMT='('' NDEPLISL='',I7,'' NMXDEP  ='',I7)')
     &        NDEPLISL,NMXDEP
      WRITE(UNIT=KULOUT,FMT='('' NGOMV   ='',I7,'' NGOSV   ='',I7,
     &                        '' NGSMV   ='',I7,'' NGSSV   ='',I7,
     &                        '' NGSCAV  ='',I7,/,
     &                        '' NMXSET  ='',I7,'' NMXLEN  ='',I7)')
     &        NGOMV ,NGOSV ,NGSMV ,NGSSV ,NGSCAV,NMXSET,NMXLEN

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!----------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUDIMO
