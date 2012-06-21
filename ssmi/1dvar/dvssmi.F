       SUBROUTINE DVSSMI ( NMXLEN, KLGSET, PLAT, PLON, 
     .  KSATID, KIO,  
     .  KLENBUF, PBUFSAT, 
     .  KMODLEV, PM, PTM, PQM, PQLM, 
     .  PWINUM, PWINVM, PSM, PTSM, PT2MM, PQ2MM, 
     .  PRLSM,
     .  PRMISS, 
     .  KNCH, KCH,
     .  KRTLEV, KTOPLV, KBOTLV,
     .  PTBMOD0,PTBMOD, PTBBIAS, PTBSD,
     .  KL1DOUT, P1DOUT ,
     .  ISERIES,ISATID,ISUBTYPE)
C
C ROUTINE.
C --------
C     DVSSMI
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE
C     SWITCH KMODEDV CAN BE SET TO 0, 1 ,2 3 AND 4 IN NAMELIST NAMTCWV:
C     0: COMPUTE BACKGROUND PROFILE RADIANCES FOR BIAS CORRECTION
C     1: 1 DVAR RETRIEVAL + REGRESSION PRODUCTS
C     2: REGRESSION PRODUCTS ONLY
C     3: 1 DVAR RETRIEVAL + REGRESSION PRODUCTS + TOVS BIAS CORRECTION
C     4: 1 DVAR RETRIEVAL + REGRESSION PRODUCTS + TOVS BIAS CORRECTION&
C        use non 85 channels in rain check
C
C INTERFACE.
C ----------
C
C INPUT.
C ------
C    NMXLEN    - maximum number of observations
C    KLGSET    - number of observations
C    PLAT      - latitude (deg)
C    PLON      - longitude (deg) 
C    KSATID    - satellite identification
C    KIO       - Fortran unit free for IO
C    KLENBUF   - length of array PBUFSAT
C    PBUFSAT   - array of satellite data (decoded BUFR) 
C    KMODLEV   - number of levels for supply of model profiles 
C    PM        - array of model pressure levels (Pa)   
C    PTM       - array of model temperature profile (K)
C    PQM       - array of model humidity profile (Kg/Kg)
C    PQLM      - array of model cloud liquid water profile (Kg/Kg)
C    PWINUM    - model 10m wind U component (m/s)
C    PWINVM    - model 10m wind V component (m/s)
C    PSM       - model surface pressure (Pa)
C    PTSM      - model surface skin temperature (K)
C    PT2MM     - model 2m temperature (K)
C    PQ2MM     - model 2m specific humidity (Kg/Kg)
C    PRLSM     - model land sea flag
C    PRMISS    - real missing indicator
C    KNCH      - number of channels required (length of array KCH)
C    KCH       - indices of channels required
C
C OUTPUT.
C -------
C    KRTLEV   - number of levels for RT computation 
C    KTOPLV   - first RT level of profile used in the control variable 
C    KBOTLV   - last RT level of profile used in the control variable 
C    KLASTL   - last significant (interpolated) RT level  
C    PTBMOD0  - array of Tb at the beginning of minimization (K)
C    PTBMOD   - array of Tb at the end of minimization (K)
C    PTBBIAS  - estimate of Tb bias (K)                              
C    PTBSD    - estimate of measured Tb error standard deviation (K) 
C    KL1DOUT  - length of P1DOUT
C    P1DOUT   - array containing results of 1DVAR analysis
C
C    word
C    (1) pressure on RT levels (Pa)
C    (2) background temperature on RT levels (K)
C    (3) background specific humidity on RT levels (Kg/Kg)
C    (4) background cloud liquid water on RT levels (Kg/Kg)
C         ... KRTLEV times ...
C
C    ioffset=KRTLEV*4
C    (+1)  1DVAR adjusted specific humidity ( Kg/Kg)
C    (+2)  1DVAR adjusted cloud liquid water (Kg/Kg)
C         ... KBOTLV-KTOPLV+1 times ... 
C
C    ioffset=KRTLEV*4+(KBOTLV-KTOPLV+1)*2
C    (+1)  background 2m specific humidity (Kg/Kg)
C    (+2)  1DVAR adjusted 2m specific humidity (Kg/Kg)
C 
C    (+3)  Total precipitable water background (Kg/m2)
C    (+4)  1DVAR adjusted total precipitable water (Kg/m2)
C    (+5)  SSM/I independent estimate of total precipitable water (Kg/m2)
C
C    (+6)  Cloud liquid water path background (Kg/m2)
C    (+7)  1DVAR adjusted cloud liquid water path (Kg/m2)
C    (+8)  SSM/I independent estimate cloud liquid water path (Kg/m2)
C
C    (+9)   background 10m wind U component (m/s)
C    (+10)  background 10m wind V component (m/s)
C    (+11)  1DVAR adjusted 10 m wind speed (m/s)
C    (+12)  SSM/I independent estimate wind speed (m/s)
C
C    (+13)  background surface skin temperature (K)
C    (+14)  background surface pressure (Pa)          
C    (+15)  background surface 2m temperature (K)
C
C    (+16)  SSM/I surface type 
C    (+17)  1DVAR surface type QC
C    (+18)  1DVAR number of iterations for convergence
C    (+19)  1DVAR failure indicator 
C                   
C    (+20)  1DVAR estimate of rain rate (mm/h)
C    (+21)  SSM/I independent estimate of rain rate (mm/h)
C    (+22)  1DVAR estimate of scattering (obs cost function)
C    (+23)  SSM/I independent scattering index (K)
C           
C    (+24)  1DVAR retrieved TPW error (kg/m2)   
C    (+25)  1DVAR retrieved wind speed error (m/s)    
C    (+26)  1DVAR retrieved cloud liquid water path error (kg/m2)
C    (+27)  error of independent estimate of TPW (kg/m2)    
C    (+28)  error of independent estimate of wind speed (m/s)   
C    (+29)  error of independent estimate of cloud liq wat path (kg/m2)   
C
C    (+30)  1DVAR/Regression TPW quality control (for assimilation)
C    (+31)  SSM/I 1DVAR retrieval mode switch (KMODEDV 0/1/2/3)
C    
C               
C EXTERNALS.
C ----------
C
C AUTHORS.
C -------
C Laurent Phalippou 10/07/96 : original version
C Elisabeth Gerard  11/03/97 : ClearCase library
C Elisabeth Gerard  12/01/98 : bias correction
C Elisabeth Gerard  01/04/98 : namelist NAMTCWV for bias correcting TCWV
C Elisabeth Gerard  28/07/98 : vectorisation 
C                              use of more than one DMSP satellite
C                              silent NAG soft exit
C Elisabeth Gerard  19/11/98 : computation of bias correction
C                              for satellite id not registered in FILBIASO
C Elisabeth Gerard  24/11/98 : SSM/I retrieval mode switch (KMODEDV) and
C                              debug option (KDEBUG) in namelist NAMTCWV
C Elisabeth Gerard  05/05/99 : satid switch in NAMTCWV 
C                              quadratic function for surface wind speed error
C graeme kelly      01/11/99 : add tovs bias getbias   
C
C graeme kelly      16/01/2001 add extra rain check when 85 chan fails
C......................................................................
C
      USE YOMCHAN
      USE YOMTCWV
      USE YOMLUN   , ONLY : NULOUT

      EXTERNAL INIVEC, ALITPW, GOOWIND
      EXTERNAL RAINOB, ML2FL, CHKCL
      EXTERNAL SSEATRC, E04LBF
      EXTERNAL SIMUL, HESSI, MONIT, COPYX
      EXTERNAL DMINV, SMATRIX, SU1DSSMI
      EXTERNAL TPWERR, WSPERR
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfcon.h"
#include "Sgeocon.h"
#include "dimens.h"
#include "level.h"
#include "profil.h"
#include "obs.h"
#include "modtb.h"
#include "xback.h"
#include "xbsat.h"
#include "rtpara.h"
#include "covar.h"
#include "debug.h"
#include "satcos.h"
#include "scale.h"
#include "monitor.h"
#include "dvmode.h"
#include "files.h"
#include "tbbias.h"
#include "e04lbfpar.h"
C
C             
C INPUTS:

      INTEGER NMXLEN,KLGSET
      INTEGER KSATID, KMODLEV, KIO, KLENBUF,KL1DOUT
      INTEGER KNCH, KCH(NMXLEN,KNCH)
C      
C     Geolocation
      REAL PLAT(NMXLEN), PLON(NMXLEN)
C
C     Model profiles on model levels (M)
      REAL PM(NMXLEN,KMODLEV),PTM(NMXLEN,KMODLEV)
      REAL PQM(NMXLEN,KMODLEV)
      REAL PQLM(NMXLEN,KMODLEV)
C     Model surface parameters (M)
      REAL PT2MM(NMXLEN),PQ2MM(NMXLEN),PTSM(NMXLEN)
      REAL PSM(NMXLEN),PWINUM(NMXLEN),PWINVM(NMXLEN)
      REAL PRLSM(NMXLEN)
      REAL PRMISS
C
C     Expanded BUFR SSM/I data
      REAL PBUFSAT(NMXLEN,KLENBUF)     
C
C OUTPUTS:
C     
      INTEGER KRTLEV,KTOPLV,KBOTLV
      REAL PTBMOD(NMXLEN,KNCH),PTBMOD0(NMXLEN,KNCH)
      REAL PTBBIAS(NMXLEN,KNCH),PTBSD(KNCH)
      REAL P1DOUT(NMXLEN,KL1DOUT)      
C      
C     Model profiles on fixed levels (F)
      INTEGER KCTF(KLGSET), KCBF(KLGSET)
      LOGICAL LLCL(KLGSET)
      REAL ZTF(KLGSET,JPFIXL),ZQF(KLGSET,JPFIXL)
      REAL ZQLF(KLGSET,JPFIXL),ZQLSF(KLGSET,JPFIXL)
      REAL ZQSATF(KLGSET,JPFIXL),ZRHF(KLGSET,JPFIXL)
      REAL ZTPWF(KLGSET),ZCLWF(KLGSET)
      REAL ZQ1D(KLGSET,JPFIXL),ZL1D(KLGSET,JPFIXL)
C      
C     X=Control variable
      REAL X(JPNX)
C      
C     Loop variables
      INTEGER IOBS,ICH
C      
C     Various  
      REAL PPGRAV,PPTPWCON,PPTSICE,PPDEGRAD 
      PARAMETER (PPGRAV=9.8, PPTPWCON=0.5*100./PPGRAV)
      PARAMETER (PPTSICE=273.15)
      PARAMETER (PPDEGRAD=0.0174532925)
      
      INTEGER IAUX,IOFFBK,IOFF1D,I
      INTEGER ISST(KLGSET),I1DST(KLGSET)
      INTEGER IFAILS(KLGSET),NBITERS(KLGSET)
      INTEGER KLASTL(KLGSET)
      REAL TBBIASC(KNCH)
      REAL ZTBOBSU(KLGSET,KNCH)
      REAL ZCOSTOBS(KLGSET)
      REAL ZENITH
      REAL ZPM(KLGSET,KMODLEV+1),ZPSM(KLGSET)
      REAL ZPTM(KLGSET,KMODLEV+1),ZPQM(KLGSET,KMODLEV+1)
      REAL ZPQLM(KLGSET,KMODLEV+1)
      LOGICAL LTEST(KLGSET)

      REAL ZTPWM(KLGSET),ZCLWM(KLGSET),ZWINDSPM(KLGSET)
      REAL WINDSP1D(KLGSET),CLW1D(KLGSET)
      REAL WINDSP1DR(KLGSET)
C     Independent retrieval
      REAL ZTPWREG(KLGSET),ZCLWREG(KLGSET),ZWINDREG(KLGSET)
      REAL ZRAINREG(KLGSET),ZSIREG(KLGSET)
      REAL ZTPWREGR(KLGSET),ZTPW1DVR(KLGSET)
      REAL ZTPW(KLGSET)
C
C     E04LBE and SIMUL Parameters
      INTEGER ILH, ILIWNAG, ILWNAG, IFAIL
      PARAMETER (ILH=(JPNX*(JPNX-1))/2, ILIWNAG=2, ILWNAG=7*JPNX+ILH+8)
      REAL ZHESL(ILH), ZHESD(JPNX)
      INTEGER IWNAG(ILIWNAG)
      REAL ZWNAG(ILWNAG)
      INTEGER ISTATE(JPNX)
      REAL JCOST, JCOSTG(JPNX)
C
      LOGICAL LLINIT
C     
      REAL P1DIN (110),PAV(43,4),PSSV(1),PRED(8)
      INTEGER NDVCH,KDVCH(9)

      DATA KDVCH/1,2,3,4,5,6,7,8,9/
      DATA LLINIT /.TRUE./
      SAVE LLINIT

C
C......................................................................
C
C     1.0 INITIALIZATION
C
100   CONTINUE
C
C     1.1 General initialization
C
110   CONTINUE
C
C     Initialize commons and files
      NCHAN = KNCH
      IF (LLINIT) THEN
        CALL SU1DSSMI (NMXLEN,KIO,KMODLEV)
        LLINIT=.FALSE.
      ENDIF      
C
C     Initialize index
      KRTLEV=JPFIXL
      KTOPLV=JPTOPQ
      KBOTLV=JPBOTQ
      IOFFBK=4*KRTLEV
      IOFF1D=IOFFBK+2*(KBOTLV-KTOPLV+1)
C            
C     Initialise bias correction

      IF (MODEDV.NE.0) THEN
        DO ISAT = 1, NBSATID
          IF (KIDSAT(ISAT).EQ.KSATID) THEN
            DO I=1,NCHAN
              TBBIASC(I)=TBCORRN(ISAT,I)
            ENDDO
            GOTO 115
          ENDIF
        ENDDO
115     CONTINUE
!       IF (KIDSAT(ISAT).NE.KSATID) THEN
!         PRINT*,'*** DVSSMI : SATID NOT FOUND: ',KSATID,KIDSAT(ISAT),ISAT
!      stop
!       ENDIF
      ELSE
        DO I=1,NCHAN
          TBBIASC(I)=0.
        ENDDO
      ENDIF

      IF (DEBUG.GE.2) THEN
        WRITE (6,*) 'OBSERVATION/RT BIASES '
        WRITE (6,'(9F7.2)') (TBBIASC(I),I=1,NCHAN)
      ENDIF
C
C     Initialize ouputs
      DO I=1,NCHAN
        DO IOBS=1,KLGSET
          PTBMOD0(IOBS,I)=PRMISS
          PTBMOD(IOBS,I) =PRMISS
          PTBBIAS(IOBS,I)=TBBIASC(I)
        ENDDO
        PTBSD(I)=SDE(I)      
      ENDDO
C
C     Initialize profile independent RT parameters in rtparam common
      KNPF=JNPF
      KSAT=1
      DO I=1,NCHAN
        KCHAN(I)=I
        KPROF(I)=1
      ENDDO
C     This should be changed when incidence/azimuth angles are available      
      IF (NCHAN.EQ.7) ZENITH=53.1*PPDEGRAD
      IF (NCHAN.EQ.9) ZENITH=52.8*PPDEGRAD
      ANGI(KNPF)=ASIN(SIN(ZENITH)/RATOE(KSAT))/PPDEGRAD
      ANGA(KNPF)=0.
      DO I=1,JPFIXL
        PF(I)=XPRES(I)
      ENDDO
C
C
C     WRITE(6,*)KLGSET,'IOBS loop - start'
      DO IOBS=1,KLGSET
C
        DO I=1,KL1DOUT
          P1DOUT(IOBS,I)=PRMISS
        ENDDO
        LTEST(IOBS)=.TRUE.

C       Are there any Tb observations missing ?
        DO ICH=1,NCHAN
          IF (KCH(IOBS,ICH).EQ.0) THEN
!           WRITE(6,'('' SKIP DVSSMI '',2F8.3)')                
!    .            PLAT(IOBS),PLON(IOBS)
            LTEST(IOBS)=.FALSE.
          ENDIF
        ENDDO

C       Is satellite id authorised ?
        IF ( (KSATID.EQ.8    .AND. .NOT.L241 ) .OR.
     .       (KSATID.EQ.9    .AND. .NOT.L242 ) .OR.
     .       (KSATID.EQ.10   .AND. .NOT.L243 ) .OR.
     .       (KSATID.EQ.11   .AND. .NOT.L244 ) .OR.
     .       (KSATID.EQ.12   .AND. .NOT.L245 ) .OR.
     .       (KSATID.EQ.13   .AND. .NOT.L246 ) .OR.
     .       (KSATID.EQ.14   .AND. .NOT.L247 ) .OR.
     .       (KSATID.EQ.16   .AND. .NOT.L1022)    ) THEN
           LTEST(IOBS)=.FALSE.
          print * ,' satellite id not authorised '
        ENDIF
C      
C       1.2 Initialization from model variables
C
120     CONTINUE
C
        DO I=1,KMODLEV
          ZPM(IOBS,I)=PM(IOBS,I)/100.
          ZPTM(IOBS,I)=PTM(IOBS,I)
          ZPQM(IOBS,I)=PQM(IOBS,I)
          ZPQLM(IOBS,I)=PQLM(IOBS,I)
C         WRITE(6,*)IOBS,I,
C    .    ZPM(IOBS,I),ZPTM(IOBS,I),ZPQM(IOBS,I),ZPQLM(IOBS,I)
        ENDDO
C       Add 2 meter levels
        ZPSM(IOBS)=PSM(IOBS)/100.
        ZPM(IOBS,KMODLEV+1)=ZPSM(IOBS)
        ZPTM(IOBS,KMODLEV+1)=PT2MM(IOBS)
        ZPQM(IOBS,KMODLEV+1)=PQ2MM(IOBS)
        ZPQLM(IOBS,KMODLEV+1)=0.
C       I=KMODLEV+1
C       WRITE(6,*)'IOBS=',IOBS,I,
C    .  ZPM(IOBS,I),ZPTM(IOBS,I),ZPQM(IOBS,I),ZPQLM(IOBS,I)
C
C       1.3 Initialization from observation
C
C       Get the observed brightness temperatures
        DO I=1,NCHAN
          ZTBOBSU(IOBS,I)=PBUFSAT(IOBS,I+14)
        ENDDO
C       Get the surface type
        IF (NCHAN.EQ.7) ISST(IOBS)=PBUFSAT(IOBS,13)   
C      
C       Check if surface type is ocean 
        IF (NCHAN.EQ.7 .AND. ISST(IOBS).NE.5) LTEST(IOBS)=.FALSE.
C
C.....................................................................
C
C       2.0 SURFACE TYPE QUALITY CONTROL
C
200     CONTINUE
C
C       Skip bad data i.e. out of physical bounds
        DO I=1,NCHAN
          IF (ZTBOBSU(IOBS,I).LT.70. .OR. ZTBOBSU(IOBS,I).GT.320. ) THEN
            I1DST(IOBS)=3
          ENDIF
        ENDDO
C        
C       Screen for model land surface 
        IF ( PRLSM(IOBS).LT.0.01 ) THEN        
C         Sea surface set up :
          I1DST(IOBS)=0
        ELSE
C         Land surface :
          I1DST(IOBS)=1
        ENDIF
C        
C       Screen for sea/ice using the model sea surface temperature
        IF (PTSM(IOBS).LT.PPTSICE) THEN
          I1DST(IOBS)=2
        ENDIF
C
C       Check if data are not bad
        IF (I1DST(IOBS).NE.0) LTEST(IOBS)=.FALSE.
C
      ENDDO
C     WRITE(6,*)'END 1st JOBS LOOP'
C
C     1.4 Rescale the humidity profile for bias correction computation
      IF (MODEDV.EQ.0 .AND. NCHAN.EQ.7) THEN
        CALL ALITPW (KLGSET,ZTBOBSU,LTEST,PRMISS,ZTPWREG)
        DO IOBS=1,KLGSET
          IF (LTEST(IOBS)) THEN
            ZAUX=0.
            DO I=1,KMODLEV
              ZAUX=ZAUX+(ZPQM(IOBS,I)+ZPQM(IOBS,I+1))*
     .             (ZPM(IOBS,I+1)-ZPM(IOBS,I))
            ENDDO
            ZAUX=0.5*100*ZAUX/PPGRAV
            IF (ZTPWREG(IOBS).GT.1) THEN
              DO I=1,KMODLEV+1
                ZPQM(IOBS,I)=ZPQM(IOBS,I)*ZTPWREG(IOBS)/ZAUX
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

C......................................................................
C
C     3.0 BUILD PROFILE ON FIXED RT LEVELS
C
300   CONTINUE
C
C     DO I=1,KMODLEV+1
C       WRITE(6,*)'DVSSMI 1 ',KLGSET,I,ZPM(1,I),
C    .  ZPTM(1,I),ZPQM(1,I),ZPQLM(1,I)
C     ENDDO
C     Model levels to RT levels
C     WRITE(6,*)'ML2FL - start'

      CALL ML2FL ( KLGSET, 
     .             KMODLEV+1,ZPM,ZPTM,ZPQM,ZPQLM,
     .             JPFIXL,PF,ZTF,ZQF,ZQLF,ZQLSF,
     .             ZQSATF,ZRHF, 
     .             KCTF,KCBF,KLASTL,LLCL,
     .             ZTPWM,ZTPWF,ZCLWM,ZCLWF )
C     WRITE(6,*)'ML2FL - end'
C
C
C     Check cloud profile
C     WRITE(6,*)'CHKCL - start'
      CALL CHKCL ( KLGSET,JPFIXL,KLASTL,PF,ZTF,ZRHF, 
     .             LLCL,ZQLSF, KCTF, KCBF )
C     WRITE(6,*)'CHKCL - end'
C      
C     Wind speed
      DO IOBS=1,KLGSET
        ZWINDSPM(IOBS)= SQRT ( PWINUM(IOBS)**2 + PWINVM(IOBS)**2 )
      IF(MODEDV .GE. 3 )THEN  


!    get bias correction tovs style


!    build p1din and pssv interface for get bias  see getbias for details

      P1DIN(1)= KSATID               ! satid dmsp 11 12 13 14 ect
      P1DIN(2)= PBUFSAT(IOBS,5)      ! year
      P1DIN(3)= PBUFSAT(IOBS,6)      ! month
      P1DIN(4)= PBUFSAT(IOBS,7)      ! day
      P1DIN(8)= PBUFSAT(IOBS,11)     ! lat
      P1DIN(13)= PBUFSAT(IOBS,4)/5+1 ! fov reduced to 13 positions
      NDVCH=7

!    load predictors 

      P1DIN(15)= PTSM(IOBS) 
      P1DIN(14)= PSM(IOBS) 
      P1DIN(17)= ZWINDSPM(IOBS)
      P1DIN(16)= ZTPWM(IOBS) 
!     WRITE(0,*) ' getbias ',ISERIES,ISATID,ISUBTYPE
      CALL GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCAN,P1DIN,PAV,
     *             PSSV,NDVCH ,KDVCH ,TBBIASC , PRED , IFAIL )
      IF(IFAIL .ne. 0  )PRINT * , 'ERROR IN BIAS CORRECTION ',IFAIL
!        if(iobs == 1  )print *,'pred',(p1din(i+13),i=1,4)
      ENDIF


        DO I=1,NCHAN
          TBOBS(IOBS,I)=ZTBOBSU(IOBS,I)+TBBIASC(I)
          PTBBIAS(IOBS,I)=TBBIASC(I)
        ENDDO       

      ENDDO
C
C.....................................................................
C
C    4.0 REGRESSION ALGORITHMS
C
400   CONTINUE
C
      IF (NCHAN.EQ.7) THEN
C     Apply Grody/Ferraro scattering detection over ocean
      CALL RAINOB (KLGSET,ZTBOBSU,LTEST,PRMISS,4,ZRAINREG,ZSIREG)
C
C     Compute surface rainrate from Bauer/Schluessel
      IF(KMODEDV .LE. 3 )THEN
        CALL RAINBS    (KLGSET,ZTBOBSU,LTEST,PRMISS,ZRAINREG)
       ELSE
        CALL RAINBS_85 (KLGSET,ZTBOBSU,LTEST,PRMISS,ZRAINREG)
      ENDIF
C        
C     Compute TPW using Alishouse algo
      CALL ALITPW (KLGSET,ZTBOBSU,LTEST,PRMISS,ZTPWREG)
C      
C     Compute surface wind speed using Goodberlet algo
      CALL GOOWIND(KLGSET,ZTBOBSU,LTEST,PRMISS,ZWINDREG)
C     
C     Cloud liquid water from Weng
      CALL WENGCLW(KLGSET,ZTBOBSU,LTEST,PRMISS,ZTPWREG,ZTPWM,ZCLWREG)
      ENDIF
C 
      IF (NCHAN.EQ.9) THEN
C     Apply Bauer algorithm for rain possibility detection
C     Here ZRAINREG=0 if rainrate=0 and ZRAINREG=1 otherwise
      CALL RAINTMI (KLGSET,ZTBOBSU,LTEST,PRMISS,ZRAINREG)
      ENDIF

C     Check if regression only       
      IF (MODEDV.EQ.2) GOTO 900 
C
C .....................................................................
C
C     5.0 INITIALIZE RT PARAMETERS
C
500   CONTINUE
C
C     Reflection coef table      
      CALL SSEATRC(KLGSET,JPCHAN,KNPF,KCHAN,KPROF,1,PTSM,ANGI)

C     Initialize profile dependent RT parameters in COMMON RTPARAM
C
      DO IOBS=1,KLGSET
        IF (LTEST(IOBS)) THEN
C
        SP=ZPSM(IOBS)
        ST=PTSM(IOBS)
        STA=PT2MM(IOBS)
        SQ=PQ2MM(IOBS)
        CLSS=0.
        CLT=PF(KCTF(IOBS))
        CLB=PF(KCBF(IOBS))
        DO I=1,JPFIXL
          TA(I)=ZTF(IOBS,I)
          CLS(I)=ZQLSF(IOBS,I)
        ENDDO
        DO I=1,JPFIXL-JPNXQ
          QUP(I)=ZQF(IOBS,I)
        ENDDO
C 
C
C.....................................................................
C
C       6.0 INITIALIZE THE CONTROL VARIABLE
C
600     CONTINUE
C
C       Initial point for the minimization
        DO I=1,JPFIXL
          Q(I)=ZQF(IOBS,I)
        ENDDO
        WINDSP=ZWINDSPM(IOBS)
        IF (LLCL(IOBS)) THEN
          CLW=ZCLWM(IOBS)
        ELSE
          CLW=0.1
        ENDIF
        IF (MODEDV.EQ.0) CLW=0.
C
C       Background      
        DO I=1,JPFIXL
          QB(I)=ZQF(IOBS,I)
        ENDDO
        WINDSPB=ZWINDSPM(IOBS)
        CLWB=ZCLWM(IOBS)
        IF (MODEDV.EQ.0) CLWB=0.
C
C       Set the X_B 
        CALL COPYX ( 2, XB )
C
C       Set X initial point      
        CALL COPYX ( 1, X )
C
C       Set XBSAT
        DO I=1,JPFIXL
          RHB(I)=ZRHF(IOBS,I)
        ENDDO
        DO I=1,JPNXQ
          IAUX=I+JPTOPQ-1
          XBQSAT(I)=(LOG(ZQSATF(IOBS,IAUX))+XOFF(I))/SCAX(I)
        ENDDO
C
        IF (DEBUG.GE.1) THEN   
          WRITE (6,*) 'WIND BACKGROUND ',WINDSPB
          WRITE (6,*) 'CLW BACKGROUND  ',CLWB
        ENDIF
C
C................................................................
C      
C       7.0 MINIMIZATION OF COST FUNCTION
C
700     CONTINUE
C
        NUMOBS=IOBS
        IFAIL= 1
        NBITER=0
        NBSIMU=0
        CALL E04LBF ( JPNX, SIMUL, HESSI, MONIT, NIMPRES, NSIM,
     .                ETA, DXMIN, DF1, NIBOUND, RLBOUND, RUBOUND,
     .                X, ZHESL, ILH, ZHESD,
     .                ISTATE, JCOST, JCOSTG, 
     .                IWNAG, ILIWNAG, ZWNAG, ILWNAG,
     .                IFAIL ) 
        IF ( IFAIL.EQ.-1) IFAIL=1
        IFAILS(IOBS)=IFAIL
        NBITERS(IOBS)=NBITER
C
C       Convert X to profil
        CALL COPYX ( -1, X )
C      
C................................................................
C
C       8.0 RESULTS
C
800     CONTINUE
C
C       TPW for 1DVAR 
        ZTPW(IOBS)=0.
        DO I=11,KLASTL(IOBS)-1
          ZTPW(IOBS)=ZTPW(IOBS)+(Q(I)+Q(I+1))*(PF(I+1)-PF(I))
        ENDDO
C       Add last layer
        ZTPW(IOBS)= ZTPW(IOBS)+
     .  ( (Q(KLASTL(IOBS))-Q(KLASTL(IOBS)-1))*
     .    (ZPM(IOBS,KMODLEV+1)-PF(KLASTL(IOBS)-1))/
     .    (PF(KLASTL(IOBS))-PF(KLASTL(IOBS)-1))+
     .     Q(KLASTL(IOBS)-1)+Q(KLASTL(IOBS)))*
     .    (ZPM(IOBS,KMODLEV+1)-PF(KLASTL(IOBS)))
C       factor 100. is because 1mB=100Pa
        ZTPW(IOBS)=ZTPW(IOBS)*PPTPWCON
C
        DO I=1,JPFIXL
          ZQ1D(IOBS,I)=Q(I)
          ZL1D(IOBS,I)=CLS(I)
        ENDDO
        WINDSP1D(IOBS)=WINDSP
        CLW1D(IOBS)=CLW
        DO I=1,NCHAN
          PTBMOD0(IOBS,I)=TBMOD0(I)
          PTBMOD (IOBS,I)=TBMOD (I)
        ENDDO 
C       Evaluation of the Hessian (no saturation cost)
        IF (DEBUG.GE.0) CALL SMATRIX(X)
C       Remove TPW bias for assimilation
        ZTPW(IOBS)=ZTPW(IOBS)+(1.-RSLOPE)*ZTPWM(IOBS)-ROFFSET
        ENDIF
      ENDDO
C     TPW errors
      CALL TPWERR(KLGSET,LTEST,   ZTPW,PRMISS,ZTPW1DVR)
      IF (NCHAN.EQ.7) THEN
        CALL TPWERR(KLGSET,LTEST,ZTPWREG,PRMISS,ZTPWREGR)      
      ENDIF
C     WSP errors
      CALL WSPERR(KLGSET,LTEST,WINDSP1D,PRMISS,WINDSP1DR)
C
C     Observation cost function (without the 1/2 term)
      DO IOBS=1,KLGSET
        ZCOSTOBS(IOBS)=0.
        IF (LTEST(IOBS)) THEN
        DO I=1,NCHAN
          ZCOSTOBS(IOBS)=ZCOSTOBS(IOBS)+
     .        (TBOBS(IOBS,I)-PTBMOD(IOBS,I))**2/SDE2(I)
        ENDDO
        ZCOSTOBS(IOBS)=SQRT(ZCOSTOBS(IOBS))
        ENDIF
      ENDDO
C      
C................................................................
C
C     9.0 PRINT OUTPUTS
C
900   CONTINUE      
C      
      IF ( DEBUG .GE. 0 ) THEN
        DO IOBS=1,KLGSET
        IF (LTEST(IOBS)) THEN
          WRITE (6,'(''Tb mod  '',9F8.2)') 
     .    (PTBMOD(IOBS,I),I=1,NCHAN)
          WRITE (6,'(''Obs-Mod '',9F8.2)') 
     .    (TBOBS(IOBS,I)-PTBMOD(IOBS,I),I=1,NCHAN)
          WRITE (6,'(''d polar '',F8.2,8X,8X,F8.2,8X,F8.2)')
     .(TBOBS(IOBS,1)-TBOBS(IOBS,2))-(PTBMOD(IOBS,1)-PTBMOD(IOBS,2)),
     .(TBOBS(IOBS,4)-TBOBS(IOBS,5))-(PTBMOD(IOBS,4)-PTBMOD(IOBS,5)),
     .(TBOBS(IOBS,6)-TBOBS(IOBS,7))-(PTBMOD(IOBS,6)-PTBMOD(IOBS,7))
          WRITE (6,'(''Obs COST '',F8.4)') ZCOSTOBS(IOBS)
          WRITE (6,'(A25,3F9.4)')
     .    ' Back. TCWV, CLWP, SSWS ',
     .      ZTPWM(IOBS),ZCLWM(IOBS),ZWINDSPM(IOBS)
          IF (NCHAN.EQ.7) THEN
            WRITE (6,'(A25,3F9.4)')
     .      ' Regr. TCWV, CLWP, SSWS ',
     .        ZTPWREG(IOBS),ZCLWREG(IOBS),ZWINDREG(IOBS)
          ENDIF
          WRITE (6,'(A25,3F9.4)')
     .    ' 1DVar TCWV, CLWP, SSWS ',
     .      ZTPW(IOBS),CLW1D(IOBS),WINDSP1D(IOBS)
          WRITE (6,'(A25,F9.3)') 'TPW Model Fixed Level ',
     .    ZTPWF(IOBS)
          WRITE (6,'(A25,F9.2)') 'Surface Pressure ',
     .    ZPSM(IOBS)
          IF (NCHAN.EQ.7) THEN 
            WRITE (6,*) ' Rain Grody     ', ZRAINREG(IOBS)
            WRITE (6,*) ' Scatter Index  ', ZSIREG(IOBS)
          ENDIF
        ENDIF
        ENDDO
      ENDIF        
C        
C................................................................
C
C     10.0 WRITE RESULTS IN OUPUT ARRAY:
C
1000  CONTINUE
C
C     Write collocated first guess in any case
      DO IOBS=1,KLGSET
        DO I=1,KRTLEV
          IAUX=(I-1)*4
          IF (LTEST(IOBS)) P1DOUT(IOBS,IAUX+1)=PF(I)*100.
          P1DOUT(IOBS,IAUX+2)=ZTF(IOBS,I)
          P1DOUT(IOBS,IAUX+3)=ZQF(IOBS,I)
          P1DOUT(IOBS,IAUX+4)=ZQLF(IOBS,I)
        ENDDO
        P1DOUT(IOBS,IOFF1D+1) =PQ2MM(IOBS)
        P1DOUT(IOBS,IOFF1D+3) =ZTPWM(IOBS)
        IF (MODEDV.EQ.0) THEN
          P1DOUT(IOBS,IOFF1D+6)=0.
        ELSE
          IF (LTEST(IOBS))P1DOUT(IOBS,IOFF1D+6)=ZCLWM(IOBS)*100.
        ENDIF
        P1DOUT(IOBS,IOFF1D+9) =PWINUM(IOBS)
        P1DOUT(IOBS,IOFF1D+10)=PWINVM(IOBS)
        P1DOUT(IOBS,IOFF1D+13)=PTSM(IOBS)
        P1DOUT(IOBS,IOFF1D+14)=PSM(IOBS)
        P1DOUT(IOBS,IOFF1D+15)=PT2MM(IOBS)
        P1DOUT(IOBS,IOFF1D+16)=ISST(IOBS)
        P1DOUT(IOBS,IOFF1D+17)=I1DST(IOBS)
      ENDDO
      DO IOBS=1,KLGSET
C       Only when SSM/I observations over the ocean are realistic
C       or satid allowed
        IF (LTEST(IOBS)) THEN
C         Write 1dvar output if MODEDV=1 or 3
          IF (MODEDV.EQ.1 .OR. MODEDV .GE. 3) THEN
            DO I=1,KBOTLV-KTOPLV+1
              IAUX=(I-1)*2+IOFFBK+1
              P1DOUT(IOBS,IAUX)=ZQ1D(IOBS,I-1+KTOPLV)
              P1DOUT(IOBS,IAUX+1)=CLW1D(IOBS)*ZL1D(IOBS,I-1+KTOPLV)
            ENDDO
            P1DOUT(IOBS,IOFF1D+2) =PRMISS
            P1DOUT(IOBS,IOFF1D+4) =ZTPW(IOBS)
            P1DOUT(IOBS,IOFF1D+7) =CLW1D(IOBS)
            P1DOUT(IOBS,IOFF1D+11)=WINDSP1D(IOBS)
            P1DOUT(IOBS,IOFF1D+19)=IFAILS(IOBS)
            P1DOUT(IOBS,IOFF1D+20)=PRMISS
            P1DOUT(IOBS,IOFF1D+22)=ZCOSTOBS(IOBS)
            P1DOUT(IOBS,IOFF1D+24)=ZTPW1DVR(IOBS)
            P1DOUT(IOBS,IOFF1D+25)=WINDSP1DR(IOBS)
            P1DOUT(IOBS,IOFF1D+26)=.03
          ENDIF
C
C         Write no. of iterations if MODEDV = 0 or 1 or 3
          IF (MODEDV.EQ.0 .OR. MODEDV.EQ.1 .OR. MODEDV.GE.3) THEN
            P1DOUT(IOBS,IOFF1D+18)=NBITERS(IOBS)
          ENDIF
C        
C         Write regression output in any MODEDV case
          IF (NCHAN.EQ.7) THEN
          P1DOUT(IOBS,IOFF1D+5) =ZTPWREG(IOBS)
          P1DOUT(IOBS,IOFF1D+8) =ZCLWREG(IOBS)
          P1DOUT(IOBS,IOFF1D+12)=ZWINDREG(IOBS)
          P1DOUT(IOBS,IOFF1D+21)=ZRAINREG(IOBS)
          P1DOUT(IOBS,IOFF1D+23)=ZSIREG(IOBS)
          P1DOUT(IOBS,IOFF1D+27)=ZTPWREGR(IOBS)
          P1DOUT(IOBS,IOFF1D+28)=2.
          P1DOUT(IOBS,IOFF1D+29)=.03
          ENDIF
        ENDIF
      ENDDO
C        
C................................................................
C
C     11.0 CHECK WETHER 1DVAR/REGRESSION TPW IS ASSIMILABLE OR NOT
C
1100  CONTINUE
      DO IOBS=1,KLGSET
      IF ( LTEST(IOBS)) THEN
!      print  * ,' iobs kLGSET ',IOBS ,KLGSET,IOFF1D
        P1DOUT(IOBS,IOFF1D+30)=0.
        IF ( MODEDV.EQ.0) THEN
          P1DOUT(IOBS,IOFF1D+30)=1.                            
        ELSE IF (  MODEDV.EQ.1 ) THEN
          IF ( (.NOT.LTEST(IOBS)) .OR. 
     .         (IFAILS(IOBS).NE.0).OR.(ZCOSTOBS(IOBS).GT.10.)) THEN 
            P1DOUT(IOBS,IOFF1D+30)=1.
          ENDIF

        ELSE IF (  MODEDV.GE.3 ) THEN
!      print *, IFAILS(IOBS),ZCOSTOBS(IOBS),NBITERS(IOBS)
!      print *,CLW1D(IOBS),ZRAINREG(IOBS),ZTPWREG(IOBS)

          IF (IFAILS(IOBS) /=  0.)P1DOUT(IOBS,IOFF1D+30)=1
!  q/c cost
          IF(ZCOSTOBS(IOBS) >  9.)P1DOUT(IOBS,IOFF1D+30)=1
          IF(ZCOSTOBS(IOBS) <  .2)P1DOUT(IOBS,IOFF1D+30)=1   
!  q/c 1dvar iterations
          IF(NBITERS(IOBS)  >  10)P1DOUT(IOBS,IOFF1D+30)=1
!  q/c clwINREG
          IF((CLW1D(IOBS)) > .12 )P1DOUT(IOBS,IOFF1D+30)=1.
          IF((CLW1D(IOBS)) < 0.  )P1DOUT(IOBS,IOFF1D+30)=1.
!  q/c rain p b  
          IF(ZRAINREG(IOBS) > 0.  )P1DOUT(IOBS,IOFF1D+30)=1.
       ENDIF
       ENDIF

         IF ( MODEDV.EQ.2 ) THEN
          IF ( (.NOT.LTEST(IOBS)) .OR. 
     .         (ZTPWREG(IOBS).EQ.PRMISS)  ) THEN
            P1DOUT(IOBS,IOFF1D+30)=1.
          ENDIF
        ENDIF
C................................................................
C
C     12.0 PASS SSM/I 1DVAR SWITCH INFORMATION TO IFS

      P1DOUT(IOBS,IOFF1D+31)=MODEDV
      ENDDO
9999  CONTINUE
      RETURN             
      END
