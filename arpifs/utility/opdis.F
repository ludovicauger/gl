      SUBROUTINE OPDIS(CDCONF,CDCALLER,PCP,PVCP,PRT,PACP,PAVCP,PART)

!***  *OPDIS* - SUBROUTINE TO GENERATE AN OPERATOR DISPLAY

!     D.W.DENT     E.C.M.W.F.        15/11/93

!     PURPOSE.
!     -------

!     *OPDIS* PREPARES A TEXT ARRAY CONTAINING RELEVANT INFORMATION
!     ABOUT THE CURRENT STATE OF MODEL EXECUTION.
!     THE TEXT IS WRITTEN TO A FILE SO THAT THE BUFFER IS IMMEDIATELY
!     FLUSHED.

!     INTERFACE
!     ---------

!     *CALL OPDIS*

!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK     IO handling
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform (under SCAN2M*)
!   4 : configuration of CPG        grid point computations   (under SCAN2M*)
!   5 : configuration of POS        post processing           (under SCAN2M*)
!   6 : configuration of OBS        comparison to observations(under SCAN2M*)
!   7 : configuration of FTDIR      direct Fourier transform  (under SCAN2M*)
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC,SPHDG  spectral space computations



      USE YOMCT0   , ONLY : CNMEXP   ,CNDISPP  ,NCONF    ,NTASKS   ,
     &            NCYCLE   ,NSTOP    ,NPROC    ,LMESSP
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : LNMIRQ   ,LINITER
      USE YOMSPNRM , ONLY : AVNRMDIV
      USE YOMLUN   , ONLY : NULDISP  ,NULSTAT
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL(L)
      CHARACTER*8 CDCALLER    
!     CDCONF: current configuration flags
!     CDCALLER: name of calling routine
!     PCP:   cp time of last step
!     PVCP:  vector cp time of last step
!     PRT:   real time of last step
!     PACP:  accumulated cp time
!     PAVCP: accumulated vector cp time
!     PART:  accumulated real time


      CHARACTER*9 CDCONF
      CHARACTER*100 CLMESS
      CHARACTER*10  CLCP,CLTIME
      INTEGER IVALUES(8)

      CHARACTER *72 CL(30)
      CHARACTER *4  CLSTEPS,CLDAYS
      CHARACTER *2  CLHOURS,CLMINS,CLDAYS2,CLMONTH,CLYEAR
      CHARACTER*10 CLDATEOD,CLTIMEOD,CLZONEOD
      INTEGER      :: IFIRST=0

      LOGICAL      :: LLINIT=.FALSE.

!*         1.     CHECK SWITCHES AND BLANK DISPLAY ARRAY
!                 ----- -------- --- ----- ------- -----

      IF (MYPROC.NE.1) RETURN

      IF(LNMIRQ) LLINIT=.TRUE.
!          *LLINIT* REMEMBERS IF INITIALISATION HAS BEEN REQUESTED

      DO JL=1,30
        CL(JL)=' '
      ENDDO
      I=14

      IF(IFIRST.EQ.0) THEN
        IFIRST=1
        IB=INDEX(CNDISPP,' ') -1
        IF(IB.GE.1) THEN
          IF(NCONF.EQ.1)
     &     OPEN(NULDISP,FILE=CNDISPP(1:IB)//'ifs.disp')
          OPEN(NULSTAT,FILE=CNDISPP(1:IB)//'ifs.stat',ACTION='WRITE')
        ELSE  
          IF(NCONF.EQ.1) OPEN(NULDISP,FILE='ifs.disp')
          OPEN(NULSTAT,FILE='ifs.stat',ACTION='WRITE')
        ENDIF  
        JSTEP=0
      ENDIF

!     ---------------------------------------------------------------------

!*         2.     SET UP TEXT
!                 -----------
      CL( 1)(I:)='-----------------------------------------------------'
      CL( 3)(I:)='           ECMWF   IFS    MODEL  cycle nnn'
      CL( 5)(I:)='           OPERATIONAL  RUN      at Tttt Lll'
      CL( 7)(I:)='           Using pp processors'
      CL( 9)(I:)='           Starting from dd/mm/yy at hhZ'
      CL(11)(I:)='           Start up Phase'
      CL(13)(I:)=' Forecast length is ssss Steps : dddd Days hh Hours'
      CL(15)(I:)='                                '
      CL(17)(I:)
     &         ='             Step ssss : dddd Days hh Hours mm Minutes'
      CL(19)(I:)
     &         =' Forecast will finish in dddd Days hh Hours mm Minutes'
!     CL(21)(I:)=' Next restart point   in ssss steps'
!     CL(23)(I:)=' Next post processing in ssss steps'

      WRITE(CL( 3)(I+39:I+41),'(I3)' ) NCYCLE
!cc   IF(.NOT.LOPSTYP) THEN
      CL( 5)(I:)='           Experimental run "'//
     & CNMEXP(1:4)//'"     T    L'
!cc   ENDIF
      IF(NSMAX.GT.99) THEN
        WRITE(CL(5)(I+40:I+42),'(I3.3)') NSMAX
      ELSE
        WRITE(CL(5)(I+40:I+41),'(I2.2)') NSMAX
      ENDIF
      WRITE(CL(5)(I+45:I+46),'(I2.2)') NFLEVG

      IF(LMESSP) THEN
        ITASKS=NPROC
      ELSE
        ITASKS=NTASKS
      ENDIF
      WRITE(CL(7)(I+17:I+18),'(I2)' ) ITASKS

      IYEAR=NINDAT/10000
      IMONTH=MOD(NINDAT,10000)/100
      IDAYS =MOD(NINDAT,100)
      IHOURS=NSSSSS/3600
      WRITE(CLDAYS2,'(I2)') IDAYS
      WRITE(CLMONTH,'(I2)') IMONTH
      WRITE(CLYEAR  ,'(I2)') IYEAR-1900
      WRITE(CLHOURS,'(I2)') IHOURS
      CL( 9)(I+25:I+26)=CLDAYS2
      CL( 9)(I+28:I+29)=CLMONTH
      CL( 9)(I+31:I+32)=CLYEAR
      CL( 9)(I+37:I+38)=CLHOURS

      IF(IFIRST.NE.0)THEN
        IF(.NOT.LLINIT) THEN
          CL(11)(I:)='           No initialisation'
        ENDIF
        IF(LINITER) THEN
          CL(11)(I:)='           Initialisation in progress'
        ENDIF
        IF(LLINIT.AND..NOT.LINITER) THEN
          CL(11)(I:)='           Initialisation completed'
        ENDIF
      ENDIF

      ZECONDS=NSTOP*TSTEP
      ZHOURS=ZECONDS/3600.
      IDAYS=(ZHOURS+0.5)/24.
      IHOURS=ZHOURS-IDAYS*24
      WRITE(CLDAYS, '(I4)') IDAYS
      WRITE(CLHOURS,'(I2)') IHOURS
      WRITE(CLSTEPS,'(I4)') NSTOP
      IF(LINITER) THEN
        CL(13)(I:)='  Initialising for  ssss Steps :           hh Hours'
      ELSE
        CL(13)(I+33:I+36)=CLDAYS
      ENDIF
      CL(13)(I+20:I+23)=CLSTEPS
      CL(13)(I+43:I+44)=CLHOURS

      IF(IFIRST.NE.0) THEN
        JSTEP=NSTEP
      ELSE
        JSTEP=0
!cc      IF(LRAD.AND.MOD(JSTEP,NRADFR).EQ.0) THEN
!cc        CL(15)(I:)='           This is a RADIATION step'
!cc      ELSE IF(LWUNIN.OR.LWINIT.OR.
!cc  +           (JSTEP.EQ.NWRITE-1.AND..NOT.LINITRQ)) THEN
!cc        CL(15)(I:)='           This is a HISTORY step'
!cc      ELSE IF(LPUNIN.OR.LPINIT.OR.
!cc  +           (JSTEP.EQ.NPP-1   .AND..NOT.LINITRQ)) THEN
!cc        CL(15)(I:)='           This is a POST PROCESSING step'
!cc      ENDIF
      ENDIF

      IF(JSTEP.GE.0) THEN
        ISTEP=JSTEP
      ELSE
        ISTEP=0
      ENDIF
      ZMINS=ISTEP*TSTEP/60.+0.5
      IDAYS =ZMINS/60./24.
      IHOURS=ZMINS/60.-IDAYS*24
      IMINS =ZMINS    -IDAYS*24*60-IHOURS*60
      WRITE(CLDAYS, '(I4)') IDAYS
      WRITE(CLHOURS,'(I2)') IHOURS
      WRITE(CLMINS, '(I2)') IMINS
      WRITE(CLSTEPS,'(I4)') ISTEP
      CL(17)(I+18:I+21)=CLSTEPS
      CL(17)(I+25:I+28)=CLDAYS
      CL(17)(I+35:I+36)=CLHOURS
      IF(CLMINS.NE.' '.AND.CLMINS.NE.' 0') THEN
        CL(17)(I+44:I+45)=CLMINS
      ELSE
        CL(17)(I+44:)=' '
      ENDIF

!cc    IF(LEND.AND..NOT.LINITRQ) THEN
!cc      CL(19)(I:)=' Forecast is finished'
!cc      CL(21)(I:)=' '
!cc      CL(23)(I:)=' '
!cc   ELSE IF(LINITRQ) THEN
!cc      CL(19)(I:)=' '
!cc      CL(21)(I:)=' '
!cc      CL(23)(I:)=' '
!cc   ELSE
      ZMINS=(NSTOP-JSTEP)*TSTEP/60.+0.5
      IDAYS =ZMINS/60./24.
      IHOURS=ZMINS/60.-IDAYS*24
      IMINS =ZMINS    -IDAYS*24*60-IHOURS*60
      WRITE(CLDAYS, '(I4)') IDAYS
      WRITE(CLHOURS,'(I2)') IHOURS
      WRITE(CLMINS, '(I2)') IMINS
      WRITE(CLSTEPS,'(I4)') NSTOP-JSTEP
      CL(19)(I+25:I+28)=CLDAYS
      CL(19)(I+35:I+36)=CLHOURS
      IF(CLMINS.NE.' '.AND.CLMINS.NE.' 0') THEN
        CL(19)(I+44:I+45)=CLMINS
      ELSE
        CL(19)(I+44:)=' '
      ENDIF

!cc      ISTEP=NWRITE-JSTEP
!cc      IF(ISTEP.EQ.1) THEN
!cc         CL(21)(I+21:)=' : this step'
!cc      ELSE IF(ISTEP.GE.0) THEN
!cc         WRITE(CLSTEPS,'(I4)') ISTEP
!cc         CL(21)(I+25:I+28)=CLSTEPS
!cc      ELSE
!cc         CL(21)(I:)=' No restart points'
!cc      ENDIF

!cc      ISTEP=NPP-JSTEP
!cc      IF(ISTEP.EQ.1) THEN
!cc         CL(23)(I+21:)=' : this step'
!cc      ELSE IF(ISTEP.GE.0) THEN
!cc         WRITE(CLSTEPS,'(I4)') ISTEP
!cc         CL(23)(I+25:I+28)=CLSTEPS
!cc      ELSE
!cc         CL(23)(I:)=' No more postprocessing'
!cc      ENDIF
!cc   ENDIF


!     CL(30)(I:)=
      CL(25)(I:)=
     & '------------------------------------------------------'

      IF(NCONF.EQ.1) THEN
!        DO 210 JR=1,30
        DO JR=1,25
          WRITE(NULDISP,'(A)') CL(JR)
        ENDDO
        REWIND(NULDISP)
      ENDIF

!     --------------------------------------------------------------



!*         0.5     FIND STEP TYPE

      CLMESS=' '
      CALL DATE_AND_TIME(CLDATEOD,CLTIMEOD,CLZONEOD,IVALUES)
      WRITE(CLMESS(2:9),'(A,'':'',A,'':'',A)')
     & CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6) 
      CLMESS(11:19)=CDCONF


      WRITE(CLMESS(21:),'(A,I6)') CDCALLER,JSTEP

!*         WRITE TIMING STATISTICS


      ZIT=PART
      IMIT=ZIT/60.
      ISIT=ZIT-60.*IMIT
      WRITE(CLTIME,'(I7,":",I2.2)') IMIT,ISIT
      ZCP=PACP
      IMCP=ZCP/60.
      ISCP=ZCP-60.*IMCP
      WRITE(CLCP  ,'(I7,":",I2.2)') IMCP,ISCP
      WRITE(CLMESS(36:),209) PVCP,PCP,PRT,CLCP,CLTIME,AVNRMDIV
  209 FORMAT(3F8.2,2A10,E21.14)
      WRITE(NULSTAT,'(A)') CLMESS 
      CALL FLUSH(NULSTAT)

      RETURN
      END SUBROUTINE OPDIS
