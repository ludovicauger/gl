C JOB OFF LINE FOR TESTING SSMICODE LIBRARY     
C For vectorization, add a second dimension to TBOBS
C
C ROUTINE.
C --------
C     DVSSMI
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE
C     SWITCH KMODEDV CAN BE SET TO 0, 1 OR 2
C     0: COMPUTE BACKGROUND PROFILE RADIANCES FOR BIAS CORRECTION
C     1: 1 DVAR RETRIEVAL + REGRESSION PRODUCTS
C     2: REGRESSION PRODUCTS ONLY
C
C INTERFACE.
C ----------
C
C INPUT.
C ------
C    PLAT      - latitude (deg)
C    PLON      - longitude (deg) 
C    KMODEDV   - switch for retrieval mode
C    KACCASS   - switch for assessment of accuracy (0)
C      If KACCASS=0, rerun script with exact number of data in fbssmi
C      otherwise, negative values for error variance occur...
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
C    KDEBUG    - diagnostic print option 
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
C    PTBMOD   - array of Tb at the end of minimization (K)
C    PTBMOD0  - array of Tb simulated on the first guess (K)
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
C    
C               
C EXTERNALS.
C ----------
C
C AUTHORS.
C -------
C Laurent Phalippou 10/07/96
C Elisabeth Gerard  11/03/97  
C
C......................................................................
C
C     IMPLICIT NONE
C      
      USE YOMTCWV
      EXTERNAL INIVEC, ALITPW, GOOWIND
      EXTERNAL RAINOB, CHKCL
      EXTERNAL SSEATRC, E04LBF
      EXTERNAL SIMUL, HESSI, MONIT, COPYX
      EXTERNAL DMINV, SMATRIX, SMATRIX_ACCASS, SU1DSSMI
      EXTERNAL TPWERR
      EXTERNAL READ_FB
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

      INTEGER KLGSET,KACCASS
      INTEGER KMODLEV, KMODEDV, KDEBUG, KIO, KLENBUF,KL1DOUT
      PARAMETER(KLGSET=10000,KMODEDV=0,KIO=73,KMODLEV=31)
      PARAMETER(KACCASS=0)
      PARAMETER(KLENBUF=30,KL1DOUT=500,KNCH=7,KDEBUG=-1)
      INTEGER KNCH, KCH(KLGSET,KNCH)
C      
C     Geolocation
      REAL PLAT(KLGSET), PLON(KLGSET)
C
C     Model profiles on model levels (M)
      REAL PM(KLGSET,KMODLEV),PTM(KLGSET,KMODLEV)
      REAL PQM(KLGSET,KMODLEV)
      REAL PQLM(KLGSET,KMODLEV)
C     Model surface parameters (M)
      REAL PT2MM(KLGSET),PQ2MM(KLGSET),PTSM(KLGSET)
      REAL PSM(KLGSET),PWINUM(KLGSET),PWINVM(KLGSET)
      REAL PRLSM(KLGSET)
      REAL PRMISS
C
C     Expanded BUFR SSM/I data
      REAL PBUFSAT(KLGSET,KLENBUF)     
C
C OUTPUTS:
C     
      INTEGER KRTLEV,KTOPLV,KBOTLV,KLASTL(KLGSET)
      REAL PTBMOD(KLGSET,KNCH),PTBMOD0(KLGSET,KNCH)
      REAL PTBBIAS(KNCH),PTBSD(KNCH)
      REAL P1DOUT(KLGSET,KL1DOUT)      
C      
C     Model profiles on fixed levels (F)
      INTEGER KCTF(KLGSET), KCBF(KLGSET)
      LOGICAL LLCL(KLGSET)
      REAL ZTF(KLGSET,JPFIXL),ZQF(KLGSET,JPFIXL)
      REAL ZQLF(KLGSET,JPFIXL),ZQLSF(KLGSET,JPFIXL)
      REAL ZQSATF(KLGSET,JPFIXL),ZRHF(KLGSET,JPFIXL)
      REAL ZTPWF(KLGSET),ZCLWF(KLGSET)
C      
C     X=Control variable
      REAL X(JPNX)
C      
C     Loop variables
      INTEGER I,IOBS,ICH
C      
C     Various  
      REAL PPGRAV,PPTPWCON,PPTSICE,PPDEGRAD 
      PARAMETER (PPGRAV=9.8, PPTPWCON=0.5*100./PPGRAV)
      PARAMETER (PPTSICE=273.15)
      PARAMETER (PPDEGRAD=0.0174532925)
      
      INTEGER IAUX,IOFFBK,IOFF1D
      INTEGER ISST(KLGSET),I1DST(KLGSET)
      INTEGER IFAILS(KLGSET),NBITERS(KLGSET)
      REAL ZTBOBSU(KLGSET,JPCHAN)
      REAL ZCOSTOBS(KLGSET)
      REAL ZENITH
      REAL ZPM(KLGSET,KMODLEV+1),ZPSM(KLGSET)
      REAL ZPTM(KLGSET,KMODLEV+1),ZPQM(KLGSET,KMODLEV+1)
      REAL ZPQLM(KLGSET,KMODLEV+1)

      REAL ZTPWM(KLGSET),ZCLWM(KLGSET),ZWINDSPM(KLGSET)
      REAL WINDSP1D(KLGSET),CLW1D(KLGSET)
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

C     Extra information for fbssmi file
      CHARACTER FIC*80
      REAL QC_SURF(KLGSET),QC_1DVR(KLGSET)
      REAL JO(KLGSET),SI(KLGSET),NI(KLGSET)
      REAL TPW1D(KLGSET),TPWRG(KLGSET)
      REAL WSPFG(KLGSET),WSP1D(KLGSET)
      REAL WSPRG(KLGSET),CLP1D(KLGSET),CLWRG(KLGSET)
C
      LOGICAL LLINIT
C     
      DATA LLINIT /.TRUE./
C     SAVE LLINIT
      DATA PRMISS/99.999/
C
C......................................................................
C
C     1.0 INITIALIZATION
C
C     FIC='/scratch/rd/sti/getprof_ssmi/fbssmi_as6q'
      WRITE(6,*)'ENTER FILE NAME'
      READ(5,'(A80)')FIC
      WRITE(6,*)FIC
      NOBS=KLGSET
      CALL READ_FB
     .    (FIC,NOBS,
     .     PLAT,PLON,KLENBUF,PBUFSAT,PF,ZTF,ZQF,ZQLF,
     .     PSM,PTSM,PT2MM,PQ2MM,PWINUM,PWINVM,
     .     QC_SURF,QC_1DVR,JO,SI,NI,
     .     ZTPWM,TPW1D,TPWRG,WSPFG,WSP1D,WSPRG,ZCLWM,CLP1D,CLWRG)
C
100   CONTINUE
C
C     1.1 General initialization
C
110   CONTINUE
C
C     Initialize commons and files
      MODEDV=KMODEDV
      DEBUG=KDEBUG
      LLINIT=.TRUE.
      IF (LLINIT) THEN
        CALL SU1DSSMI (KIO,KMODLEV,KNCH)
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
C     Initialize ouputs
      DO I=1,JPCHAN
        PTBBIAS(I)=TBBIAS(I)
        PTBSD(I)=SDE(I)      
      ENDDO
C
C     Initialize profile independent RT parameters in rtparam common
      KNPF=JNPF
      KSAT=1
      DO I=1,JPCHAN
        KCHAN(I)=I
        KPROF(I)=1
      ENDDO
C     This should be changed when incidence/azimuth angles are available      
      ZENITH=53.1*PPDEGRAD
      ANGI(KNPF)=ASIN(SIN(ZENITH)/RATOE(KSAT))/PPDEGRAD
      ANGA(KNPF)=0.
      DO I=1,JPFIXL
        PF(I)=XPRES(I)
      ENDDO
C
C
      DO IOBS=1,NOBS
C
        DO I=1,KL1DOUT
          P1DOUT(IOBS,I)=PRMISS
        ENDDO
        P1DOUT(IOBS,IOFF1D+30)=0
C       DO ICH=1,KNCH
C         IF (KCH(IOBS,ICH).EQ.0) THEN
C           WRITE(NULOUT,'('' SKIP DVSSMI '',2F8.3)')                
C    .            PLAT(IOBS),PLON(IOBS)
C           P1DOUT(IOBS,IOFF1D+30)=1.
C         ENDIF
C       ENDDO

C      
C       1.2 Initialization from model variables
C
120     CONTINUE
C
C       1.3 Initialization from observation
C
C       Get the observed brightness temperatures
        DO I=1,KNCH
          ZTBOBSU(IOBS,I)=PBUFSAT(IOBS,I+14)
        ENDDO
C       Get the surface type
        ISST(IOBS)=PBUFSAT(IOBS,13)   
C      
C       Bias correction:
        DO I=1,JPCHAN
          TBOBS(IOBS,I)=ZTBOBSU(IOBS,I)+TBBIAS(I)
        ENDDO       
C       Check if surface type is ocean 
C       IF (ISST(IOBS).NE.5 .OR. P1DOUT(IOBS,IOFF1D+30).EQ.1) GOTO 1000
C
C.....................................................................
C
C       2.0 SURFACE TYPE QUALITY CONTROL
C
200     CONTINUE
C
C       Skip bad data i.e. out of physical bounds
        DO I=1,JPCHAN
          IF (ZTBOBSU(IOBS,I).LT.70. .OR. ZTBOBSU(IOBS,I).GT.320. ) THEN
            I1DST(IOBS)=3
          ENDIF
        ENDDO
C        
C       Screen for model land surface 
C       IF ( PRLSM(IOBS).LT.0.01 ) THEN        
C         Sea surface set up :
C         I1DST(IOBS)=0
C       ELSE
C         Land surface :
C         I1DST(IOBS)=1
C       ENDIF
C        
C       Screen for sea/ice using the model sea surface temperature
C       IF (PTSM(IOBS).LT.PPTSICE) THEN
C         I1DST(IOBS)=2
C       ENDIF
C
C       Check if data are not bad
C       IF (I1DST(IOBS).EQ.3) GOTO 1000
C
      ENDDO
C
C     1.4 Rescale the humidity profile for bias correction computation
      IF ((KMODEDV.EQ.0) .AND. (KACCASS.NE.0)) THEN
        CALL ALITPW (NOBS,ZTBOBSU, IDUMMY, ZTPWREG)
        PRINT*,'BIAS CORRECTION ALITPW'
        DO IOBS=1,NOBS
C         ZAUX=0.
C         DO I=1,KM-1
C           ZAUX=ZAUX+(ZPQM(IOBS,I)+ZPQM(IOBS,I+1))*
C    .           (ZPM(IOBS,I+1)-ZPM(IOBS,I))
C         ENDDO
C         ZAUX=0.5*100*ZAUX/PPGRAV
          ZAUX=ZTPWM(IOBS)
          PRINT*,'ZTPWREG(IOBS)     ',ZTPWREG(IOBS)
          PRINT*,'ZAUX              ',ZAUX
          PRINT*,'ZTPWREG(IOBS)/ZAUX',ZTPWREG(IOBS)/ZAUX
          IF (ZTPWREG(IOBS).GT.1) THEN
            DO I=1,JPFIXL
              ZQF(IOBS,I)=ZQF(IOBS,I)*ZTPWREG(IOBS)/ZAUX
            ENDDO
          ENDIF
        ENDDO
      ENDIF

C......................................................................
C
C     3.0 BUILD PROFILE ON FIXED RT LEVELS
C
300   CONTINUE
C
      CALL PSATWAT (2,NOBS,JPFIXL,PF,ZTF,ZQF,ZQSATF,ZRHF)
      DO IOBS=1,NOBS
        IF (ZCLWM(IOBS).GT.0.) THEN
          LLCL(IOBS)=.TRUE.
        ENDIF
C       Check cloud profile
        KLASTL(IOBS)=0
        DO J=1,JPFIXL 
          IF (PSM(IOBS).GT.PF(J)) THEN
            KLASTL(IOBS)=J
          ENDIF 
        ENDDO
C       Cloud top and bottom
        DO I=1,JPFIXL
          IF (ZQLF(IOBS,I).GT.0.) THEN
            KCTF(IOBS)=I
            GOTO 3000
          ENDIF
        ENDDO
3000    CONTINUE
        DO I=JPFIXL,1,-1
          IF (ZQLF(IOBS,I).GT.0.) THEN
            KCBF(IOBS)=I
            GOTO 3100
          ENDIF
        ENDDO
3100    CONTINUE
C       Cloud structure
        DO I=1,JPFIXL
          ZQLSF(IOBS,I)=ZQLF(IOBS,I)/ZCLWM(IOBS)
        ENDDO
      ENDDO
C
      CALL CHKCL ( NOBS,JPFIXL,KLASTL,PF,ZTF,ZRHF, 
     .             LLCL,ZQLSF, KCTF, KCBF )
C      
C     Wind speed
      DO IOBS=1,NOBS
        ZWINDSPM(IOBS)= SQRT ( PWINUM(IOBS)**2 + PWINVM(IOBS)**2 )
      ENDDO
C
C.....................................................................
C
C    4.0 REGRESSION ALGORITHMS
C
400   CONTINUE
C
C     Apply Grody/Ferraro scattering detection over ocean
      CALL RAINOB (NOBS,ZTBOBSU,4,ZRAINREG,ZSIREG)
C        
C     Compute TPW using Alishouse algo
      CALL ALITPW (NOBS,ZTBOBSU,PRMISS,ZTPWREG)
C      
C     Compute surface wind speed using Goodberlet algo
      CALL GOOWIND (NOBS,ZTBOBSU,PRMISS,ZWINDREG)
C     
C     Cloud liquid water from Weng
      CALL WENGCLW (NOBS,ZTBOBSU,ZTPWREG,ZTPWM,ZCLWREG)
C 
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
      CALL SSEATRC (NOBS,JPCHAN,KNPF,KCHAN,KPROF,1,PTSM,ANGI)
C
C     Initialize profile dependent RT parameters in COMMON RTPARAM
C
      DO IOBS=1,NOBS
C
        SP=PSM(IOBS)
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
        IF ((KMODEDV.EQ.0) .AND. (KACCASS.NE.0)) CLW=0.
C
C       Background      
        DO I=1,JPFIXL
          QB(I)=ZQF(IOBS,I)
        ENDDO
        WINDSPB=ZWINDSPM(IOBS)
        CLWB=ZCLWM(IOBS)
        IF ((KMODEDV.EQ.0) .AND. (KACCASS.NE.0)) CLWB=0.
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
          WRITE (6,*) 'WIND BACKGROUND ',ZWINDSPM(IOBS)
          WRITE (6,*) 'CLW BACKGROUND  ',ZCLWM(IOBS)
        ENDIF
C
C................................................................
C      
C       7.0 MINIMIZATION OF COST FUNCTION
C
700     CONTINUE
C
        NUMOBS=IOBS
        IFAIL=-1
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
          ZTPW(IOBS)=ZTPW(IOBS)+
     .    (Q(I)+Q(I+1))*(PF(I+1)-PF(I))
        ENDDO
C       Add last layer
        ZTPW(IOBS)= ZTPW(IOBS)+
     .  ( (Q(KLASTL(IOBS))-Q(KLASTL(IOBS)-1))*
     .    (PSM(IOBS)-PF(KLASTL(IOBS)-1))/
     .    (PF(KLASTL(IOBS))-PF(KLASTL(IOBS)-1))+
     .     Q(KLASTL(IOBS)-1)+Q(KLASTL(IOBS)))*
     .    (PSM(IOBS)-PF(KLASTL(IOBS)))
C       factor 100. is because 1mB=100Pa
        ZTPW(IOBS)=ZTPW(IOBS)*PPTPWCON
C
        WINDSP1D(IOBS)=WINDSP
        CLW1D(IOBS)=CLW
        DO I=1,KNCH
          PTBMOD(IOBS,I)=TBMOD(I)
          PTBMOD0(IOBS,I)=TBMOD0(I)
        ENDDO 
C       Evaluation of the Hessian (no saturation cost)
        IF (KACCASS.NE.0) THEN
          CALL SMATRIX(X)
        ELSE 
          CALL SMATRIX_ACCASS(X,ZTPWM(IOBS),ZWINDSPM(IOBS),ZCLWM(IOBS))
        ENDIF
C       Remove TPW bias for assimilation
        ZTPW(IOBS)=ZTPW(IOBS)+(1.-RSLOPE)*ZTPWM(IOBS)-ROFFSET
      ENDDO
C  
C     TPW errors
      CALL TPWERR(NOBS,   ZTPW,PRMISS,ZTPW1DVR)
      CALL TPWERR(NOBS,ZTPWREG,PRMISS,ZTPWREGR)      
C
C     Observation cost function (without the 1/2 term)
      DO IOBS=1,NOBS
        ZCOSTOBS(IOBS)=0.
        DO I=1,JPCHAN
          ZCOSTOBS(IOBS)=ZCOSTOBS(IOBS)+
     .        (TBOBS(IOBS,I)-PTBMOD(IOBS,I))**2/SDE2(I)
        ENDDO
        ZCOSTOBS(IOBS)=SQRT(ZCOSTOBS(IOBS))
      ENDDO
C      
C................................................................
C
C     9.0 PRINT OUTPUTS
C
900   CONTINUE      
C      
      IF ( DEBUG .GE. 0 ) THEN
        DO IOBS=1,NOBS
          WRITE (6,'(''Tb mod  '',7F8.2)') 
     .    (PTBMOD(IOBS,I),I=1,JPCHAN)
          WRITE (6,'(''Obs-Mod '',7F8.2)') 
     .    (TBOBS(IOBS,I)-PTBMOD(IOBS,I),I=1,JPCHAN)
          WRITE (6,'(''d polar '',F8.2,8X,8X,F8.2,8X,F8.2)')
     .(TBOBS(IOBS,1)-TBOBS(IOBS,2))-(PTBMOD(IOBS,1)-PTBMOD(IOBS,2)),
     .(TBOBS(IOBS,4)-TBOBS(IOBS,5))-(PTBMOD(IOBS,4)-PTBMOD(IOBS,5)),
     .(TBOBS(IOBS,6)-TBOBS(IOBS,7))-(PTBMOD(IOBS,6)-PTBMOD(IOBS,7))
          WRITE (6,'(''Obs COST '',F8.4)') ZCOSTOBS(IOBS)
          WRITE (6,'(A25,3F9.4)')
     .    ' CLW Weng ,Dvar, Back ', 
     .    ZCLWREG(IOBS),CLW1D(IOBS),ZCLWM(IOBS)
          WRITE (6,'(A25,3F9.2)')
     .    ' TPW Alis ,Dvar, Back ', 
     .    ZTPWREG(IOBS),ZTPW(IOBS),ZTPWM(IOBS)
          WRITE (6,'(A25,3F9.2)')
     .    ' Wind Goo, Dvar, Back ', 
     .    ZWINDREG(IOBS),WINDSP1D(IOBS),ZWINDSPM(IOBS)
C         WRITE (6,'(A25,F9.3)') 'TPW Model Fixed Level ',
C    .    ZTPWF(IOBS)
          WRITE (6,'(A25,F9.2)') 'Surface Pressure ',
     .    PSM(IOBS)
          WRITE (6,*) ' Rain Grody     ', ZRAINREG(IOBS)
          WRITE (6,*) ' Scatter Index  ', ZSIREG(IOBS)
        ENDDO
      ENDIF        
C        
C................................................................
C
C     10.0 WRITE RESULTS IN OUPUT ARRAY:
C
1000  CONTINUE
C
      DO IOBS=1,NOBS
        DO I=1,KRTLEV
          IAUX=(I-1)*4
          P1DOUT(IOBS,IAUX+1)=PF(I)*100.
          P1DOUT(IOBS,IAUX+2)=ZTF(IOBS,I)
          P1DOUT(IOBS,IAUX+3)=ZQF(IOBS,I)
          P1DOUT(IOBS,IAUX+4)=ZQLF(IOBS,I)
        ENDDO
        P1DOUT(IOBS,IOFF1D+1) =PQ2MM(IOBS)
        P1DOUT(IOBS,IOFF1D+3) =ZTPWM(IOBS)
        P1DOUT(IOBS,IOFF1D+6) =ZCLWM(IOBS)
        P1DOUT(IOBS,IOFF1D+9) =PWINUM(IOBS)
        P1DOUT(IOBS,IOFF1D+10)=PWINVM(IOBS)
        P1DOUT(IOBS,IOFF1D+13)=PTSM(IOBS)
        P1DOUT(IOBS,IOFF1D+14)=PSM(IOBS)
        P1DOUT(IOBS,IOFF1D+15)=PT2MM(IOBS)
        P1DOUT(IOBS,IOFF1D+16)=ISST(IOBS)
        P1DOUT(IOBS,IOFF1D+17)=I1DST(IOBS)
C
C       Do not write outputs in some cases
C       IF ((ISST(IOBS).NE.5) .OR. (I1DST(IOBS).EQ.3)) GOTO 1100      
C
C       Write 1dvar output
        IF (KMODEDV.EQ.1) THEN
          DO I=1,KBOTLV-KTOPLV+1
            IAUX=(I-1)*2+IOFFBK+1
            P1DOUT(IOBS,IAUX)=ZQF(IOBS,I-1+KTOPLV)
            P1DOUT(IOBS,IAUX+1)=CLW1D(IOBS)*ZQLSF(IOBS,I-1+KTOPLV)
          ENDDO
          P1DOUT(IOBS,IOFF1D+2) =PRMISS
          P1DOUT(IOBS,IOFF1D+4) =ZTPW(IOBS)
          P1DOUT(IOBS,IOFF1D+7) =CLW1D(IOBS)
          P1DOUT(IOBS,IOFF1D+11)=WINDSP1D(IOBS)
          P1DOUT(IOBS,IOFF1D+18)=NBITERS(IOBS)
          P1DOUT(IOBS,IOFF1D+19)=IFAILS(IOBS)
          P1DOUT(IOBS,IOFF1D+20)=PRMISS
          P1DOUT(IOBS,IOFF1D+22)=ZCOSTOBS(IOBS)
          P1DOUT(IOBS,IOFF1D+24)=ZTPW1DVR(IOBS)
          P1DOUT(IOBS,IOFF1D+25)=2.
          P1DOUT(IOBS,IOFF1D+26)=.03
        ENDIF
C        
C       Write regression output
        P1DOUT(IOBS,IOFF1D+5) =ZTPWREG(IOBS)
        P1DOUT(IOBS,IOFF1D+8) =ZCLWREG(IOBS)
        P1DOUT(IOBS,IOFF1D+12)=ZWINDREG(IOBS)
        P1DOUT(IOBS,IOFF1D+21)=ZRAINREG(IOBS)
        P1DOUT(IOBS,IOFF1D+23)=ZSIREG(IOBS)
        P1DOUT(IOBS,IOFF1D+27)=ZTPWREGR(IOBS)
        P1DOUT(IOBS,IOFF1D+28)=2.
        P1DOUT(IOBS,IOFF1D+29)=.03
C       WRITE(NULOUT,*) PLAT(IOBS),PLON(IOBS)
C       WRITE(NULOUT,*) ISST(IOBS),I1DST(IOBS),NBITERS(IOBS), 
C                       IFAILS(IOBS),ZCOSTOBS(IOBS)
C       WRITE(NULOUT,*) ZTPWM(IOBS),ZCLWM(IOBS),ZWINDSPM(IOBS)
C       WRITE(NULOUT,*) ZTPW(IOBS),CLW1D(IOBS),WINDSP1D(IOBS)
C       WRITE(NULOUT,*) ZTPWREG(IOBS),ZCLWREG(IOBS),ZWINDREG(IOBS)
      ENDDO
C        
C................................................................
C
C     11.0 CHECK WETHER 1DVAR/REGRESSION TPW IS ASSIMILABLE OR NOT
C
1100  CONTINUE
      DO IOBS=1,NOBS
        IF ( KMODEDV.EQ.0) THEN
           P1DOUT(IOBS,IOFF1D+30)=1
        ELSE IF ( KMODEDV.EQ.1 ) THEN
          IF ( (ISST(IOBS).NE.5)  .OR.(I1DST(IOBS).NE.0)     .OR. 
     .         (IFAILS(IOBS).NE.0).OR.(ZCOSTOBS(IOBS).GT.10.) ) THEN
            P1DOUT(IOBS,IOFF1D+30)=1.
            WRITE(6,*) 'NOT ASSIMILABLE - ISST,I1DST,IFAIL,ZCOSTOBS = ',
     .      ISST(IOBS),I1DST(IOBS),IFAILS(IOBS),ZCOSTOBS(IOBS)
          ENDIF
        ELSE IF ( KMODEDV.EQ.2 ) THEN
          IF ( (ISST(IOBS).NE.5) .OR. (I1DST(IOBS).NE.0) .OR. 
     .         (ZTPWREG(IOBS).EQ.PRMISS)  ) THEN
            P1DOUT(IOBS,IOFF1D+30)=1.
            WRITE(6,*) 'NOT ASSIMILABLE - ISST,I1DST,ZTPWREG= ',
     .      ISST(IOBS),I1DST(IOBS),ZTPWREG(IOBS)
          ENDIF
        ENDIF
      ENDDO
C
      DO JOBS=1,NOBS
        WRITE(6,*)
        WRITE(6,*) '*********PROFILE ',JOBS,'************'
        WRITE(6,'(A8,7(F7.2))') 'ZTBOBSU ',(ZTBOBSU(JOBS,I),I=1,KNCH)
        WRITE(6,'(A8,7(F7.2))') 'PTBMOD0 ',(PTBMOD0(JOBS,I),I=1,KNCH)
        WRITE(6,'(A8,7(F7.2))') 'PTBMOD  ',(PTBMOD(JOBS,I),I=1,KNCH)
        WRITE(6,'(''Background TPW      (Kg/m2)'',F10.3)')
     .       P1DOUT(JOBS,3+IOFF1D)
        WRITE(6,'(''1DVAR TPW           (Kg/m2)'',F10.3)')
     .       P1DOUT(JOBS,4+IOFF1D)
        WRITE(6,'(''Regression TPW      (Kg/m2)'',F10.3)')
     .       P1DOUT(JOBS,5+IOFF1D)
        WRITE(6,*)
        WRITE(6,'(''Background CLW      (Kg/m2)'',F10.5)')
     .       P1DOUT(JOBS,6+IOFF1D)
        WRITE(6,'(''1DVAR CLW           (Kg/m2)'',F10.5)')
     .       P1DOUT(JOBS,7+IOFF1D)
        WRITE(6,'(''Regression CLW      (Kg/m2)'',F10.5)')
     .       P1DOUT(JOBS,8+IOFF1D)
        WRITE(6,*)
C       WRITE(6,'(''background 10m wind U (m/s)'',F10.3)')
C    .       P1DOUT(JOBS,9+IOFF1D)
C       WRITE(6,'(''background 10m wind V (m/s)'',F10.3)')
C    .       P1DOUT(JOBS,10+IOFF1D)
        WRITE(6,'(''Background 10m WS     (m/s)'',F10.3)')
     .       SQRT(P1DOUT(JOBS,9+IOFF1D)**2+P1DOUT(JOBS,10+IOFF1D)**2)
C       WRITE(6,*)
        WRITE(6,'(''1DVAR 10m WS          (m/s)'',F10.3)')
     .       P1DOUT(JOBS,11+IOFF1D)
        WRITE(6,'(''Regresion 19m WS      (m/s)'',F10.3)')
     .       P1DOUT(JOBS,12+IOFF1D)
        WRITE(6,*)
        WRITE(6,'(''Background surf temp    (K)'',F10.3)')
     .       P1DOUT(JOBS,13+IOFF1D)
        WRITE(6,'(''Background surf pres  (hPa)'',F10.3)')
     .       P1DOUT(JOBS,14+IOFF1D)
        WRITE(6,'(''Background 2m temp      (K)'',F10.3)')
     .       P1DOUT(JOBS,15+IOFF1D)
        WRITE(6,'(''Background 2m hum   (kg/kg)'',F10.3)')
     .       P1DOUT(JOBS,1+IOFF1D)
        WRITE(6,*)
        WRITE(6,'(''SSM/I surface type    '',I4)')
     .       NINT(P1DOUT(JOBS,16+IOFF1D))
        WRITE(6,'(''1DVAR surface type QC '',I4)')
     .       NINT(P1DOUT(JOBS,17+IOFF1D))
        WRITE(6,'(''1DVAR nb iterations   '',I4)')
     .       NINT(P1DOUT(JOBS,18+IOFF1D))
        WRITE(6,'(''1DVAR failure indic   '',I4)')
     .       NINT(P1DOUT(JOBS,19+IOFF1D))
        WRITE(6,*)
C       WRITE(6,'(''1DVAR rain rate (mm/h)'',F10.3)')
C    .       P1DOUT(JOBS,20+IOFF1D)
        WRITE(6,'(''Regression rain rate (mm/h)'',F10.3)')
     .       P1DOUT(JOBS,21+IOFF1D)
C       WRITE(6,*)
        WRITE(6,'(''1DVAR scattering           '',F10.3)')
     .       P1DOUT(JOBS,22+IOFF1D)
        WRITE(6,'(''Regression scat index   (K)'',F10.3)')
     .       P1DOUT(JOBS,23+IOFF1D)
        WRITE(6,*)
C       WRITE(6,'(''1DVAR TPW error   '',f10.3)')
C    .       P1DOUT(JOBS,24+IOFF1D)
C       WRITE(6,'(''1DVAR wind speed  '',f10.3)')
C    .       P1DOUT(JOBS,25+IOFF1D)
C       WRITE(6,'(''1DVAR CLW error   '',f10.3)')
C    .       P1DOUT(JOBS,26+IOFF1D)
C       WRITE(6,*)
C       WRITE(6,'(''Regr TPW error   '',f10.3)')
C    .       P1DOUT(JOBS,27+IOFF1D)
C       WRITE(6,'(''Regr wind speed  '',f10.3)')
C    .       P1DOUT(JOBS,28+IOFF1D)
C       WRITE(6,'(''Regr CLW error   '',f10.3)')
C    .       P1DOUT(JOBS,29+IOFF1D)
      ENDDO
9999  CONTINUE
      STOP
      END
