      SUBROUTINE OBADAT(KUNITNO)

!**** SUBROUTINE OBADAT - FIND DATE AND TIME FROM OBSERVATION ARRAY

!        D. VASILJEVIC     ECMWF     24/3/90

!     PURPOSE
!     -------

!        FIND THE DATE, TIME AND OTEHR INFORMATIONS FROM A OBS. (CMA)
!     ARRAY FILE

!**   INTERFACE
!     ---------

!        CALL OBADAT(KUNITNO)
!     WHERE KUNITNO = OBS. UNIT REF.

!        OBADAT IS CALLED BY SUBROUTINE SUDIMO

!**   METHOD
!     ------

!        THE ANALYSIS DATE, TIME AND OTHER INFORMATIONS ARE EXTRACTED
!     FROM A OBS. (CMA) ARRAY FILE DDRS. FOR EXAMPLE A NUMBER OF PARAME-
!    TERS: NO. OF OBS., LENGHT OF ALL OBS. REPORTS ETC., WILL BE DONE AT
!    LATTER STAGE (AFTER PREOB IS MODIFIED).

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!        D. VASILJEVIC 23/05/91 : INTRODUCTION OF PROPER TIME SLOTS
!        H. JARVINEN   20/09/95 : NEW CMA- FILE FORMAT
!        M. HAMRUD     20/09/95 : NEW CMA- FILE FORMAT
!        Ph. Caille    10/03/96 : CANARI adaptation to CMA file new format
!        H. JARVINEN   15/07/96 : INTRODUCE SSM/I DATA
!        S. Saarinen   14/11/97 : Support for the new CMA I/O-library
!        H. Jarvinen   14/01/98 : Support re-running IFS with used CMA

!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NACTIM   ,NMXOBS   ,
     &            NMXTIM   ,NOBSML   ,NOBTOV   ,NOBSCA   ,NOBNTV   ,
     &            NOBFNUM  ,NDZLAY
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LOBSC1   ,LOBSIO   ,
     &            LMESSP   ,LNOBGON
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLLEN  ,
     &            NTSLTOV  ,NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,
     &            NTSLSCAOFF,NTSLMLO  ,NTSLN14  ,NTSLN11  ,NTSLN12  ,
     &            NTSLOTNO
      USE YOMCMDDR , ONLY : NLENCD1  ,NLEND1I  ,NLEND1R  ,NLEND1C  ,
     &            NCD1OT   ,NCD1OD   ,NCD1NS   ,NCD1OP   ,NCD1NPU  ,
     &            NCD1NUP  ,NCD1AD   ,NCD1RM   ,NCD1NF   ,NCD1TM   ,
     &            NCD1TO   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,
     &            NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,
     &            NCD1SC   ,NCD1NSSM ,NCD1AL   ,NCD11DL  ,NCD11DV  ,
     &            NCD11DS  ,NCD1MPF  ,NCD1MSV  ,NCD1MLV  ,NCD1MUV  ,
     &            NCD11DLS ,NCD11DVS ,NCD11DSS ,NCD1PV1  ,NCD1PV8  ,
     &            NLENCD2  ,NLEND2I  ,NLEND2R  ,NLEND2C  ,NCD2TL   ,
     &            NCD1SOH  ,NCD1TSL_NUMSLOTS
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMOBS   , ONLY : LINCREM
      USE YOMOBF   , ONLY : CCPREOBVN
      USE YOMVAR   , ONLY : NUPTRA   ,LTOVSCV
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL   ,NULERR
      USE YOMCUN   , ONLY : CMAFILES ,NCMA_IO
      USE YOMANCS  , ONLY : NMDI
      USE YOMCMA   , ONLY : NODEPT   ,NRESUPD  ,NUSDUPD  ,NO1DVLV  ,
     &            NO1DVVA  ,NO1DVSLV ,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,
     &            NOMODLV  ,NOMODUV  ,NOMODSV  ,LMODPRF  ,LMPSYNOP ,
     &            LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,LMPPILOT ,
     &            LMPSATEM ,LMPPAOB  ,LMPSCAT  ,LMPRRAWR ,LECFIO   ,
     &            LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,
     &            LTOBICO  ,LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,
     &            LSS1DUL  ,LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,
     &            LAT1DUL  ,LATBICO
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMMP    , ONLY : LOCKIO
      USE YOMSCC   , ONLY : LSRERUN
      USE YOMOBA   , ONLY : MOBDD1   ,MOBDD2

      IMPLICIT LOGICAL(L)

      REAL ZDDR1(NLEND1R),ZDDR2(NLEND2R)
      INTEGER IDDR1(NLEND1I),IDDR2(NLEND2I)
      CHARACTER (LEN=NLEND1C) :: CLDDR1
      CHARACTER (LEN=NLEND2C) :: CLDDR2
      CHARACTER*8 CLVN
      CHARACTER CLREM1*40,CLREM2*40,CLREM3*40,CLREM4*40,CLREM5*40
      CHARACTER CLREM6*40
      INTEGER INFO(6)
      integer ioldstat, iaddr
!     integer ioldebug, idummy, mpe_myrank

      LECFIO = .TRUE.

      CLREM1 = '****************************************'
      CLREM2 = '*                                      *'
      CLREM3 = '*  ATTENTION    EXP. SANS OBSERVATION  *'
      CLREM4 = '*  ---------                           *'
      CLREM5 = '*  WARNING    RUN WITHOUT OBSERVATION  *'
      CLREM6 = '*  -------                             *'      

!     ------------------------------------------------------------------
!*       1.       PROCESS OBS. ARRAY DDR'S
!                 ------------------------

      WRITE(NULOUT,FMT='('' ***  OBADAT ***'')')
      CALL SUANCT

!*          1.1   OPEN CMA, READ DDR'S

      IF(NCMA_IO /= 1) THEN
        iaddr = 1
        CALL READOBA(NCMAFL(KUNITNO),CMAFILES(KUNITNO),1,iaddr)
        IDDR1(:)=MOBDD1(:,1)
        IDDR2(:)=MOBDD2(:,1)
      ELSE
        CALL oldCMA_OPEN(NCMAFL(KUNITNO),CMAFILES(KUNITNO),
     &                   'R', INFO,size(INFO),IRET)
        IF (IRET /= 0) THEN
          WRITE(NULERR,'(3A,I8)') ' OBADAT:PROBLEM OPENING CMAFILE ',
     &                            CMAFILES(KUNITNO),' IRET =',IRET
          WRITE(NULERR,'(A,6I8)') 'INFO=',INFO
          LECFIO = .FALSE.
          IF ( LNOBGON ) THEN
            GOTO 2000
          ELSE
            CALL ABOR1('OBADAT: PROBLEM OPENING CMAFILE ')
          ENDIF
        ENDIF
        ILENDDRS = NLENCD1+NLENCD2
        IF(INFO(2).NE.ILENDDRS) THEN
          WRITE(NULERR,'(3A,6I8)') ' OBADAT:FUNNY DDR LENGTH ',
     &                             CMAFILES(KUNITNO),' INFO=',INFO
          LECFIO = .FALSE.
          IF ( LNOBGON ) THEN
            GOTO 2000
          ELSE
            CALL ABOR1('OBADAT: FUNNY DDR LENGTH ')
          ENDIF
        ENDIF

        CALL RDCMADDR(NCMAFL(KUNITNO),CMAFILES(KUNITNO),
     &                IDDR1,ZDDR1,CLDDR1,IDDR2,ZDDR2,CLDDR2)

        CALL oldCMA_CLOSE(NCMAFL(KUNITNO),IRET)

        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A)') ' OBADAT:PROBLEM CLOSING CMAFILE ',
     &                        CMAFILES(KUNITNO),' IRET=',IRET 
          LECFIO = .FALSE.
          IF ( LNOBGON ) THEN
            GOTO 2000
          ELSE
            CALL ABOR1('OBADAT: PROBLEM CLOSING CMAFILE ')
          ENDIF
        ENDIF
      ENDIF

!*          1.1.3 GET INFORMATION ABOUT NUMBER OF UPDATES.

      IF(LOBSC1.OR.NCONF.EQ.131) THEN
        IUPTRA = IDDR1(NCD1NUP)
        WRITE(NULOUT,*) 'NUPTRA FROM NAMELIST = ',NUPTRA
        WRITE(NULOUT,*) 'NUPTRA FROM CMA      = ',IUPTRA
        LSRERUN = .FALSE.
        IF(NUPTRA.NE.IUPTRA) THEN
          WRITE(NULOUT,*) '** WARNING NUPTRA INCONSISTENCY    **'
          WRITE(NULERR,*) '** WARNING NUPTRA INCONSISTENCY    **'
          WRITE(NULOUT,*) '** i.e. bad CMA file or job rerun  **'
          LSRERUN = .TRUE.
          WRITE(NULOUT,*) 'LSRERUN -> TRUE '
        ENDIF
        IF(LOBSC1) THEN
          NUPTRA=NUPTRA+1
          WRITE(NULOUT,*) 'NUPTRA UPDATED -> NUPTRA = ',NUPTRA
        ENDIF
      ENDIF

!*          1.2   EXTRACT DATE AND TIME

      NANDAT  = IDDR1(NCD1OD) 
      NANTIM  = IDDR1(NCD1OT)
      IHHMOD  = NSSSSS / 3600
      IMNMOD  = ( NSSSSS - IHHMOD*3600 ) / 60
      ISSMOD  = NSSSSS - IHHMOD*3600 - IMNMOD*60
      IHHMNSS = IHHMOD*10000 + IMNMOD*100 + ISSMOD

!*          1.3   DATE AND TIME CONTROL

      IF ( LCANARI .AND. (NANDAT.NE.NINDAT.OR.NANTIM.NE.IHHMNSS) ) THEN
        WRITE (NULOUT,131) NANDAT,NANTIM,NINDAT,IHHMNSS
 131    FORMAT(//,' Incoherences date ou heure ',//,' date fichier ',
     &            'd''obs. : ',I8,'     heure fichier d''obs. : ',I6,/,
     &            ' date modele         : ',I8,'     heure modele     ',
     &            '    : ',I6,//)
        LECFIO = .FALSE.
        IF ( LNOBGON ) THEN
          GOTO 2000
        ELSE
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.4.2 TOTAL NO. CMA FILES

      NOBFNUM = IDDR1(NCD1NF)

!*          1.7   PRESET OBSERVATION RELATED PARAMETERS

!*          1.7.1 TOTAL NO. CMA FILES

      DO J0 = 1 , NMXTIM
        NTSLPT (J0) = 0
        NTSLTOB(J0) = 0
        NTSLLEN(J0) = 0
        NTSLTOV(J0) = 0
        NTSLNTV(J0) = 0
        NTSLSCA(J0) = 0
        NTSLMLO(J0) = 0
        NTSLN14(J0) = 0
        NTSLN11(J0) = 0
        NTSLN12(J0) = 0
        NTSLTOBOFF(J0) = 0
        NTSLTOVOFF(J0) = 0
        NTSLNTVOFF(J0) = 0
        NTSLSCAOFF(J0) = 0
      ENDDO
      
!*          1.9.7 TOTAL NO. OF TIME SLOTS

      IF (.NOT.LMESSP) THEN
        NACTIM = 1
      ELSE
        NACTIM = IDDR1(NCD1TSL_NUMSLOTS)
      ENDIF
      WRITE(NULOUT,*) 'NACTIM: ',NACTIM,' NOBFNUM: ',NOBFNUM

!*          1.9.8 TOTAL NO. OF OBS. DEP.

      NUSDUPD = IDDR1(NCD1NUP)
      NRESUPD = IDDR1(NCD1NPU)
      NODEPT  = IDDR1(NCD1AD )
      IF(NRESUPD.EQ.0) THEN
        LINCREM = .FALSE.
      ELSE
        LINCREM = .TRUE.
      ENDIF

      IF((NCONF.EQ.131 .AND. NUPTRA+1.GT.NRESUPD) .OR.
     &   (LOBSC1       .AND. NUPTRA  .GT.NRESUPD)       ) THEN
        WRITE(NULERR,'('' *** ERROR IN OBADAT'')')
        WRITE(NULERR,'('' NUPTRA TOO BIG. CMA RE-USED? '')')
        WRITE(NULERR,*) ' NUPTRA: ',NUPTRA,' NRESUPD: ',NRESUPD
        LECFIO = .FALSE.
        IF ( LNOBGON ) THEN
          GOTO 2000
        ELSE
          CALL ABOR1('OBADAT: NUPTRA TOO BIG. CMA RE-USED? ')
        ENDIF
      ENDIF

!*          1.10.3  NUMBER OF SATEM LAYERS

      NDZLAY= IDDR2(NCD2TL)
      IF(.NOT.LECMWF)THEN
        IF ( NDZLAY.NE.14 .AND. NDZLAY.NE.7 ) NDZLAY = 7
      ENDIF

!*          1.10.4  NO. OF 1D VAR RETRIEVED LEVELS (TOVS & SSMI)

      NO1DVLV  = IDDR1(NCD11DL)
      NO1DVLVS = IDDR1(NCD11DLS)

!*          1.10.5  NO. OF 1D VAR  UPPER AIR RETRIEVED VARIABLES

      NO1DVVA  = IDDR1(NCD11DV)
      NO1DVVAS = IDDR1(NCD11DVS)

!*          1.10.6  NO. OF 1D VAR SINGLE LEVEL RETRIEVED VARIABLES

      NO1DVSLV = IDDR1(NCD11DS)
      NO1DSLVS = IDDR1(NCD11DSS)

!*          1.10.7  MODEL PROFILE IND.

      IMODPFI = IDDR1(NCD1MPF)

      LMODPRF = BTEST(IMODPFI,0)
      LMPSYNOP= BTEST(IMODPFI,1)
      LMPAIREP= BTEST(IMODPFI,2)
      LMPSATOB= BTEST(IMODPFI,3)
      LMPDRIBU= BTEST(IMODPFI,4)
      LMPTEMP = BTEST(IMODPFI,5)
      LMPPILOT= BTEST(IMODPFI,6)
      LMPSATEM= BTEST(IMODPFI,7)
      LMPPAOB = BTEST(IMODPFI,8)
      LMPSCAT = BTEST(IMODPFI,9)
      LMPRRAWR= BTEST(IMODPFI,10)

!*          1.10.8  NO. OF MODEL SURFACE VARIABLES

      NOMODSV = IDDR1(NCD1MSV)

!*          1.10.9  NO. OF MODEL LEVELS

      NOMODLV = IDDR1(NCD1MLV)

!*          1.10.10 NO. OF MODEL UPPERAIR VARIABLES

      NOMODUV = IDDR1(NCD1MUV)

!*          1.10.11 TOVS/SSMI/ATOVS OPTIONAL HEADERS
!                   (TEMPORARY SOLUTION) 

      WRITE(NULOUT,FMT='('' OBADAT; NCD1SOH,IDDR1(NCD1SOH):'',
     &                      2(I10,1x))') NCD1SOH,IDDR1(NCD1SOH)

!  switch put by FT cause problem with MF obs files (10/06/98)
      IF (LECMWF) THEN

        LTOVSOH = BTEST(IDDR1 (NCD1SOH), 0)
        LTOPASS = BTEST(IDDR1 (NCD1SOH), 1)
        LTO1DVA = BTEST(IDDR1 (NCD1SOH), 2)
        LTO1DSL = BTEST(IDDR1 (NCD1SOH), 3)
        LTO1DUL = BTEST(IDDR1 (NCD1SOH), 4)
        LTOBICO = BTEST(IDDR1 (NCD1SOH), 5)
        WRITE(NULOUT,FMT='('' OBADAT; LTOVSOH, LTOPASS, LTO1DVA,'',
     &        '' LTO1DSL, LTO1DUL, LTOBICO: '',6(L1,1x))')
     &        LTOVSOH,LTOPASS,LTO1DVA,LTO1DSL,LTO1DUL,LTOBICO
        IF(.NOT.LTOVSOH.OR.
     &     .NOT.LTOPASS.OR.
     &     .NOT.LTO1DVA.OR.
     &     .NOT.LTO1DSL.OR.
     &     .NOT.LTO1DUL.OR.
     &    (.NOT.LTOBICO .AND. LTOVSCV)    )     THEN
          CALL ABOR1('OBADAT: PROBLEM WITH TOVS OPTIONAL HEADER ')
        ENDIF

        LSSMIOH = BTEST(IDDR1 (NCD1SOH),10)
        LSSPASS = BTEST(IDDR1 (NCD1SOH),11)
        LSS1DVA = BTEST(IDDR1 (NCD1SOH),12)
        LSS1DSL = BTEST(IDDR1 (NCD1SOH),13)
        LSS1DUL = BTEST(IDDR1 (NCD1SOH),14)
        WRITE(NULOUT,FMT='('' OBADAT; LSSMIOH,'',
     &        '' LSSPASS, LSS1DVA, LSS1DSL, LSS1DUL: '',
     &        5(L1,1x))') LSSMIOH,LSSPASS,LSS1DVA,LSS1DSL,LSS1DUL
        IF(.NOT.LSSMIOH.OR.
     &     .NOT.LSSPASS.OR.
     &     .NOT.LSS1DVA.OR.
     &     .NOT.LSS1DSL.OR.
     &     .NOT.LSS1DUL    )     THEN
          CALL ABOR1('OBADAT: PROBLEM WITH SSMI OPTIONAL HEADER ')
        ENDIF

        LATOVOH = BTEST(IDDR1 (NCD1SOH),20)
        LATPASS = BTEST(IDDR1 (NCD1SOH),21)
        LAT1DVA = BTEST(IDDR1 (NCD1SOH),22)
        LAT1DSL = BTEST(IDDR1 (NCD1SOH),23)
        LAT1DUL = BTEST(IDDR1 (NCD1SOH),24)
        LATBICO = BTEST(IDDR1 (NCD1SOH),25)
        WRITE(NULOUT,FMT='('' OBADAT; LATOVOH, LATPASS, LAT1DVA,'',
     &        '' LAT1DSL, LAT1DUL, LATBICO: '',6(L1,1x))')
     &        LATOVOH,LATPASS,LAT1DVA,LAT1DSL,LAT1DUL,LATBICO

      ELSE
        LTOVSOH = .TRUE.
        LTOPASS = .TRUE.
        LTO1DVA = .TRUE.
        LTO1DSL = .TRUE.
        LTO1DUL = .TRUE.
        LTOBICO = .TRUE.
        LSSMIOH = .FALSE.
        LSSPASS = .FALSE.
        LSS1DVA = .FALSE.
        LSS1DSL = .FALSE.
        LSS1DUL = .FALSE.
        LATOVOH = .FALSE.
        LATPASS = .FALSE.
        LAT1DVA = .FALSE.
        LAT1DSL = .FALSE.
        LAT1DUL = .FALSE.
        LATBICO = .FALSE.
      ENDIF

!*          1.8   LOOP OVER ALL FILES

      IF ( .NOT. LECFIO ) GOTO 2000

      IF(LMESSP) THEN
        CALL RD_OBS_BOXES
      ELSE
        IF(NOBFNUM /= 1 .AND. NCMA_IO /= 1) THEN
          CALL ABOR1('OBADAT: INCONSISTENT NOBFNUM AND NCMA_IO')
        ENDIF
        NTSLOTNO=1
        DO JTAKE = 1 , NOBFNUM
          IUNITNO = KUNITNO + JTAKE -1
          WRITE(NULOUT,FMT='('' OBS. FILE NAME :'',A)')CMAFILES(IUNITNO)

!*          2.1   OPEN CMA, READ DDR'S

          IF(NCMA_IO == 1) THEN
            IRET = 0
            CALL oldCMA_OPEN(NCMAFL(IUNITNO),CMAFILES(IUNITNO),
     &                      'R',INFO,SIZE(INFO),IRET)
            IF(IRET /= 0) THEN
              WRITE(NULERR,'(3A,I8)')
     &              ' OBADAT:PROBLEM OPENING CMAFILE ',
     &              CMAFILES(IUNITNO),' IRET=',IRET
              WRITE(NULERR,'(A,6I8)') 'INFO=',INFO
              LECFIO = .FALSE.
              IF ( LNOBGON ) THEN
                GOTO 2000
              ELSE
                CALL ABOR1('OBADAT: PROBLEM CLOSING CMAFILE ')
              ENDIF
            ENDIF

            ILENDDRS = NLENCD1+NLENCD2
            IF(INFO(2).NE.ILENDDRS) THEN
              WRITE(NULERR,'(2A,6I8)') ' OBADAT:FUNNY DDR LENGTH ',
     &                                 CMAFILES(IUNITNO),' INFO=',INFO
              LECFIO = .FALSE.
              IF ( LNOBGON ) THEN
                GOTO 2000
              ELSE
                CALL ABOR1('OBADAT: FUNNY DDR LENGTH ')
              ENDIF
            ENDIF
          
            CALL RDCMADDR(NCMAFL(IUNITNO),CMAFILES(IUNITNO),
     &                    IDDR1,ZDDR1,CLDDR1,IDDR2,ZDDR2,CLDDR2)

            CALL oldCMA_CLOSE(NCMAFL(IUNITNO),IRET)

            IF(IRET.NE.0) THEN
              WRITE(NULERR,'(A)') ' OBADAT:PROBLEM CLOSING CMAFILE ',
     &                            CMAFILES(KUNITNO),' IRET=',IRET 
              LECFIO = .FALSE.
              IF ( LNOBGON ) THEN
                GOTO 2000
              ELSE
                CALL ABOR1('OBADAT: PROBLEM CLOSING CMAFILE ')
              ENDIF
            ENDIF
          ENDIF

!*          1.9.2 OBSERVATION DATE AND TIME

          WRITE(NULOUT,'('' OBS. DATE AND TIME OF THE MIDDLE OF THE'',
     &                   '' OBS. PERIOD, WHICH LEN. IS: '',I10,
     &                   '' MINUTES'')') IDDR1(NCD1OP)
          WRITE(NULOUT,FMT='('' OBS. DATE      :'',I10)') IDDR1(NCD1OD)

          ITIM=IDDR1(NCD1OT)*IDDR1(NCD1NS)

          IOBMIN=ITIM/60
          ISEC=ITIM-IOBMIN*60
          IHR=IOBMIN/60
          IMIN=IOBMIN-IHR*60
          IOBTIM=(IHR*100+IMIN)*100+ISEC

          WRITE(NULOUT,FMT='('' OBS. TIME      :'',I10)') IOBTIM

!*          1.9.3 EXTRACT MAXIMUM OBSERVATION LENGTH

          NTSLMLO(JTAKE) = IDDR1(NCD1RM)

!*          1.9.4 TOTAL NO. OF OBSERVATIONS

          NTSLTOB(JTAKE) = IDDR1(NCD1TO)
          NOBTOT=MAX(NOBTOT,NTSLTOB(JTAKE))

!*          1.9.5 TOTAL LEN. OF OBS.

          NTSLLEN(JTAKE) = IDDR1(NCD1AL)
          IF(LOBSIO)         THEN
            NOBSLN=MAX(NOBSLN,NTSLLEN(JTAKE))
          ELSE
            NOBSLN=NOBSLN+NTSLLEN(JTAKE)
          ENDIF

!*          1.9.6 TOTAL NO. OF TOVS/NON-TOVS DATA

          IF (IDDR1(NCD1NSSM).GE.NMDI) IDDR1(NCD1NSSM)=0
          NTSLSCA(JTAKE) = IDDR1(NCD1SC)
          NTSLTOV(JTAKE) = IDDR1(NCD1NT)  + IDDR1(NCD1NSM) +
     &                     IDDR1(NCD1NSSM)
          NTSLNTV(JTAKE) = IDDR1(NCD1NSY) + IDDR1(NCD1NAI) +
     &                     IDDR1(NCD1NSA) + IDDR1(NCD1NDB) +
     &                     IDDR1(NCD1NTE) + IDDR1(NCD1NPI) +
     &                     IDDR1(NCD1NPA)
          NOBNTV = MAX(NOBNTV,NTSLNTV(JTAKE))
          NOBSCA = MAX(NOBSCA,NTSLSCA(JTAKE))
          NOBTOV = MAX(NOBTOV,NTSLTOV(JTAKE))
          ITOTOBS = NTSLNTV(JTAKE) + NTSLSCA(JTAKE) + NTSLTOV(JTAKE)
          IF(ITOTOBS.NE.NTSLTOB(JTAKE)) THEN
            WRITE(NULERR,'(A,I8,2A,I8)') 
     &            ' TOTAL NUMB. OF OBS. ',NTSLTOB(JTAKE),' NOT EQUAL ',
     &            ' TO SUM OF SUBSETS ', ITOTOBS
            LECFIO = .FALSE.
            IF ( LNOBGON ) THEN
              GOTO 2000
            ELSE
              CALL ABOR1(
     &        'OBADAT: TOTAL NUMB. OF OBS. NOT EQUAL TO SUM OF SUBSETS')
            ENDIF
          ENDIF       

!*          1.11  CLOSE THE LOOP

        ENDDO
      ENDIF

!     ------------------------------------------------------------------
!*          2.  INITIALISATIONS AND PRINTS IF UNSUCCESSFUL READING
!*              OF CMA FILES IN OPERATIONAL MODE ( LNOBGON = .T. )
!               --------------------------------------------------

 2000 CONTINUE

      IF(LNOBGON) THEN
        IF ( .NOT. LECFIO .OR. NOBTOT.EQ.0 ) THEN
          WRITE(NULERR,*) CLREM1
          WRITE(NULERR,*) CLREM2
          WRITE(NULERR,*) CLREM3
          WRITE(NULERR,*) CLREM4
          WRITE(NULERR,*) CLREM2
          WRITE(NULERR,*) CLREM1

          WRITE(NULERR,*) CLREM1
          WRITE(NULERR,*) CLREM2
          WRITE(NULERR,*) CLREM5
          WRITE(NULERR,*) CLREM6
          WRITE(NULERR,*) CLREM2
          WRITE(NULERR,*) CLREM1

          NMXOBS = 1
          NOBTOT = 1
          NACTIM = 1
          NOBSLN = 1
          NOBSML = 1
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*          3.  OTHERS PRINTS
!               -------------

      WRITE(NULOUT,'('' LINCREM= '',L5,'' NUSDUPD= '',I4,
     &      '' NRESUPD= '',I4,'' NODEPT= '', I4,'' NUPTRA= '',I4)')
     &      LINCREM,NUSDUPD,NRESUPD,NODEPT,NUPTRA

      WRITE(NULOUT,'('' NDZLAY= '',I4,'' NO1DVLV= '',I4,
     &      '' NO1DVVA= '',I4,'' NO1DVSLV= '', I4)')
     &      NDZLAY,NO1DVLV,NO1DVVA,NO1DVSLV

      WRITE(NULOUT,'('' NO1DVLVS= '',I4,'' NO1DVVAS= '',I4,
     &      '' NO1DSLVS= '',I4)')
     &      NO1DVLVS,NO1DVVAS,NO1DSLVS

      WRITE(NULOUT,'('' NOMODSV= '',I4,'' NOMODLV= '',I4,
     &      '' NOMODUV= '',I4)')
     &      NOMODSV,NOMODLV,NOMODUV
       
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE OBADAT
