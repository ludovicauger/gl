       SUBROUTINE DVSSMI_P1 ( KPFVEC, PLAT, PLON,
     .  KMODEDV, KIO,
     .  KLENBUF, PBUFSAT,
     .  KMODLEV, PM, PTM, PQM, PCFRM, PQLM,
     .  PWINUM, PWINVM, PSM, PTSM, PT2MM, PQ2MM,
     .  POROM, PRLSM,
     .  KDEBUG, KIMISS, PRMISS,
     .  KNCH, KCH,
     .  KRTLEV, KTOPLV, KBOTLV, KLASTL,
     .  PTBMOD, PTBBIAS, PTBSD,
     .  KL1DOUT, P1DOUT )
C
C ROUTINE.
C --------
C     DVSSMI
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE
C     SWITCH KMODEDV CAN BE SET TO 0, 1 OR 2
C     0: COMPUTE RADIANCES FOR BACKGROUND PROFILE (BUT ADJUSTED CLOUD)
C     1: 1 DVAR RETRIEVAL + REGRESSION PRODUCTS
C     2: REGRESSION PRODUCTS ONLY
C
C INTERFACE.
C ----------
C
C INPUT.
C ------
C    KPFVEC    - number of profiles
C    PLAT      - latitude (deg)
C    PLON      - longitude (deg)
C    KMODEDV   - switch for retrieval mode
C    KIO       - Fortran unit free for IO
C    KLENBUF   - length of array PBUFSAT
C    PBUFSAT   - array of satellite data (decoded BUFR)
C    KMODLEV   - number of levels for supply of model profiles
C    PM        - array of model pressure levels (Pa)
C    PTM       - array of model temperature profile (K)
C    PQM       - array of model humidity profile (Kg/Kg)
C    PCFRM     - array of model cloud amount profile
C    PQLM      - array of model cloud liquid water profile (Kg/Kg)
C    PWINUM    - model 10m wind U component (m/s)
C    PWINVM    - model 10m wind V component (m/s)
C    PSM       - model surface pressure (Pa)
C    PTSM      - model surface skin temperature (K)
C    PT2MM     - model 2m temperature (K)
C    PQ2MM     - model 2m specific humidity (Kg/Kg)
C    POROM     - model orography (m)
C    PRLSM     - model land sea flag
C    KDEBUG    - diagnostic print option
C    KIMISS    - integer missing indicator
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
C Elisabeth Gerard  14/04/97 - Vectorization
C
C......................................................................
C
C     IMPLICIT NONE
C
      EXTERNAL INIVEC, ALITPW, GOOWIND
      EXTERNAL RAINOB, ML2FL, CHKCL
      EXTERNAL SSEATRC, E04LBF
      EXTERNAL SIMUL, HESSI, MONIT, COPYX
      EXTERNAL DMINV, SMATRIX, SU1DSSMI
      EXTERNAL TPWERR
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
#include "yomlun.h"
C
C
C INPUTS:

      INTEGER KMODLEV, KMODEDV, KDEBUG, KIO, KLENBUF,KL1DOUT
      INTEGER KNCH, KCH(KNCH)
      INTEGER KIMISS
      INTEGER KPFVEC
C
C     Geolocation
      REAL PLAT(KPFVEC),PLON(KPFVEC)
C
C     Model profile on model levels (M)
      REAL PM(KPFVEC,KMODLEV+1),PTM(KPFVEC,KMODLEV+1)
      REAL PQM(KPFVEC,KMODLEV+1)
      REAL PQLM(KPFVEC,KMODLEV+1),PCFRM(KPFVEC,KMODLEV+1)
      REAL PT2MM(KPFVEC),PQ2MM(KPFVEC),PTSM(KPFVEC),PSM(KPFVEC)
      REAL PWINUM(KPFVEC),PWINVM(KPFVEC),PRLSM(KPFVEC),POROM(KPFVEC)
      REAL PRMISS
C
C
C     Expanded BUFR SSM/I data
      REAL PBUFSAT(KPFVEC,KLENBUF)
C
C OUTPUTS:
C
      INTEGER KRTLEV,KTOPLV,KBOTLV,KLASTL
      REAL PTBMOD(KPFVEC,KNCH)
      REAL PTBBIAS(KNCH),PTBSD(KNCH)
      REAL P1DOUT(KPFVEC,KL1DOUT)
C
C     Model profile on fixed levels (F)
      INTEGER KCTF, KCBF
      LOGICAL LLCL(KPFVEC)
      REAL ZTF(KPFVEC,JPFIXL),ZQF(KPFVEC,JPFIXL)
      REAL ZQLF(KPFVEC,JPFIXL),ZQLSF(KPFVEC,JPFIXL)
      REAL ZQSATF(KPFVEC,JPFIXL),ZRHF(KPFVEC,JPFIXL)
      REAL ZTPWF(KPFVEC),ZCLWF(KPFVEC)
C
C     X=Control variable
      REAL X(JPNX)
C
C     Loop variables
      INTEGER I, J, K
      INTEGER IOBS, ILEV, ICH
C
C     Various
      REAL PPGRAV,PPTPWCON,PPTSICE,PPDEGRAD
      PARAMETER (PPGRAV=9.8, PPTPWCON=0.5*100./PPGRAV)
      PARAMETER (PPTSICE=273.15)
      PARAMETER (PPDEGRAD=0.0174532925)

      INTEGER IAUX,IOFFBK,IOFF1D
      INTEGER ISST(KPFVEC),I1DST(KPFVEC)
      REAL ZTBOBSU(KPFVEC,JPCHAN)
      REAL ZCOSTOBS(KPFVEC)
      REAL ZCLWREG(KPFVEC)
      REAL ZTPWM(KPFVEC),ZCLWM(KPFVEC),ZWINDSPM(KPFVEC)
      REAL ZAUX
      REAL ZENITH,ZENSAT
C
C     E04LBE and SIMUL Parameters
      INTEGER ILH,ILIWNAG,ILWNAG,IFAIL
      PARAMETER (ILH=(JPNX*(JPNX-1))/2,ILIWNAG=2,ILWNAG=7*JPNX+ILH+8)
      REAL    ZHESL(ILH),ZHESD(JPNX)
      INTEGER IWNAG(ILIWNAG)
      REAL    ZWNAG(ILWNAG)
      INTEGER ISTATE(JPNX)
      REAL    JCOST,JCOSTG(JPNX)
      REAL    ZA,ZB
C
C     Independent retrieval
      REAL ZTPWREG(KPFVEC) , ZWINDREG(KPFVEC), ZTPW(KPFVEC)
      REAL ZRAINREG(KPFVEC), ZSIREG(KPFVEC)
      REAL ZTPWREGR(KPFVEC), ZTPW1DVR(KPFVEC)
C
      LOGICAL LLRRALI(KPFVEC)
      LOGICAL LLINIT
C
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
      LLINIT=.TRUE.
      MODEDV=KMODEDV
      DEBUG=KDEBUG
      IF (LLINIT) THEN
        WRITE(6,*)'INITIALISE PROFILE NO: ',IOBS
        LLINIT=.FALSE.
        CALL SU1DSSMI (KIO,KMODLEV,KNCH)
      ENDIF
C
C     Initialize local dimensions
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
C     JPFVEC=KPFVEC
C     KNCHPF=JNCHPF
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
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
      DO IOBS=1,KPFVEC
C
        DO I=1,KL1DOUT
          P1DOUT(IOBS,I)=PRMISS
        ENDDO
        P1DOUT(IOBS,IOFF1D+16)=PRMISS
        P1DOUT(IOBS,IOFF1D+17)=PRMISS
        P1DOUT(IOBS,IOFF1D+18)=PRMISS
        P1DOUT(IOBS,IOFF1D+19)=PRMISS
C
C       1.2 Initialization from model variables
C
120     CONTINUE
C
C       Add 2 meter levels
        PM(IOBS,JPNMDL+1)=PSM(IOBS)
        PTM(IOBS,JPNMDL+1)=PT2MM(IOBS)
        PQM(IOBS,JPNMDL+1)=PQ2MM(IOBS)
        PQLM(IOBS,JPNMDL+1)=0.
C
C       1.3 Initialization from observation
C
C       Get the observed brightness temperatures
        DO I=1,KNCH
          ZTBOBSU(IOBS,I)=PBUFSAT(IOBS,I)
        ENDDO
C       Get the surface type
        ISST(IOBS)=KIMISS
C       ISST(IOBS)=PBUFSAT(13)
C
C       Bias correction:
        DO I=1,JPCHAN
          TBOBS(IOBS,I)=ZTBOBSU(IOBS,I)+TBBIAS(I)
        ENDDO
C       Check if surface type is ocean
C       IF (ISST(IOBS).NE.5) GOTO 1000
C
C.....................................................................
C
C        2.0 SURFACE TYPE QUALITY CONTROL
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
C       IF (I1DST(IOBS).EQ.3) GOTO 1000
C
      ENDDO
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
C
C......................................................................
C
C       3.0 BUILD PROFILE ON FIXED RT LEVELS
C
300     CONTINUE
C
C       Model levels to RT levels
        CALL ML2FL ( KPFVEC, JPNMDL+1,
     .               PM,PTM,
     .               PQM,PQLM,
     .               JPFIXL, PF, ZTF, ZQF, ZQLF, ZQLSF,
     .               ZQSATF, ZRHF,
     .               KCTF, KCBF, KLASTL, LLCL,
     .               ZTPWM, ZTPWF, ZCLWM, ZCLWF )
C
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
C     DO IOBS=1,KPFVEC
C       print*,'After ml2fl'
C       DO I=1,JPFIXL
C         print*,I,PF(I),ZTF(IOBS,I),ZQF(IOBS,I),
C    .           ZQLF(IOBS,I),ZQLSF(IOBS,I),
C    .           ZQSATF(IOBS,I),ZRHF(IOBS,I)
C       ENDDO
C
C
C       Check cloud profile
      CALL CHKCL ( KPFVEC, JPFIXL, KLASTL, PF, ZTF,
     .             ZRHF, LLCL,
     .             ZQLSF, KCTF, KCBF )
C
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
      DO IOBS=1,KPFVEC
C       Wind speed
        ZWINDSPM(IOBS)= SQRT ( PWINUM(IOBS)**2 + PWINVM(IOBS)**2 )
        print*,'IOBS,KCTF,KCBF,KLASTL,LLCL,ZTPWM ='
        print*, IOBS,KCTF,KCBF,KLASTL,LLCL(IOBS),ZTPWM(IOBS)
      ENDDO
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
C
C.....................................................................
C
C     4.0 REGRESSION ALGORITHMS
C
400   CONTINUE
C
C     Apply Grody/Ferraro scattering detection over ocean
      CALL RAINOB (KPFVEC,ZTBOBSU,4,ZRAINREG,ZSIREG)
C
C     Compute TPW using Alishouse algo
      CALL ALITPW (KPFVEC,ZTBOBSU,PRMISS,ZTPWREG)
C
C     Compute surface wind speed using Goodberlet algo
      CALL GOOWIND(KPFVEC,ZTBOBSU,PRMISS,ZWINDREG)
C
C     Cloud liquid water from Weng
      CALL WENGCLW(KPFVEC,ZTBOBSU,ZTPWREG,ZTPWM,ZCLWREG)
C
C
C     Check if regression only
C     IF (MODEDV.EQ.2) GOTO 900
C
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
C
C .....................................................................
C
C       5.0 INITIALIZE RT PARAMETERS
C
500     CONTINUE
C
C     Reflection coef table
      CALL SSEATRC (KPFVEC,JPCHAN,KNPF,KCHAN,KPROF,1,PTSM,ANGI)
C
      DO IOBS=1,KPFVEC
C       Initialize profile dependent RT parameters in COMMON RTPARAM
C
        SP=PSM(IOBS)
        ST=PTSM(IOBS)
        STA=PT2MM(IOBS)
        SQ=PQ2MM(IOBS)
        CLSS=0.
        CLT=PF(KCTF)
        CLB=PF(KCBF)
        DO I=1,JPFIXL
          TA(I)=ZTF(IOBS,I)
          CLS(I)=ZQLSF(IOBS,I)
        ENDDO
        DO I=1,JPFIXL-JPNXQ
          QUP(I)=ZQF(IOBS,I)
        ENDDO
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
C
C       Background
        DO I=1,JPFIXL
          QB(I)=ZQF(IOBS,I)
        ENDDO
        WINDSPB=ZWINDSPM(IOBS)
        CLWB=ZCLWM(IOBS)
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
        DO I=11,KLASTL-1
          ZTPW(IOBS)=ZTPW(IOBS)+(Q(I)+Q(I+1))*(PF(I+1)-PF(I))
        ENDDO
C       Add last layer
        ZTPW(IOBS)= ZTPW(IOBS)+
     .  ( (Q(KLASTL)-Q(KLASTL-1))*
     .    (PM(IOBS,JPNMDL+1)-PF(KLASTL-1))/
     .    (PF(KLASTL)-PF(KLASTL-1))+
     .     Q(KLASTL-1)+Q(KLASTL))*(PM(IOBS,JPNMDL+1)-PF(KLASTL))
C       factor 100. is because 1mB=100Pa
        ZTPW(IOBS)=ZTPW(IOBS)*PPTPWCON
C
      ENDDO
C     TPW errors
      CALL TPWERR(KPFVEC,   ZTPW,PRMISS,ZTPW1DVR)
      CALL TPWERR(KPFVEC,ZTPWREG,PRMISS,ZTPWREGR)
C
      DO IOBS=1,KPFVEC
C       Observation cost function (without the 1/2 term)
        ZCOSTOBS(IOBS)=0.
        DO I=1,JPCHAN
          ZCOSTOBS(IOBS)=ZCOSTOBS(IOBS)+
     .        (TBOBS(IOBS,I)-TBMOD(I))**2/SDE2(I)
        ENDDO
        ZCOSTOBS(IOBS)=SQRT(ZCOSTOBS(IOBS))
C
C................................................................
C
C       9.0 PRINT OUTPUTS
C
900     CONTINUE
C
        IF ( DEBUG .GE. 0 ) THEN
          write (6,'(''Tb mod  '',7F8.2)') (TBMOD(I),I=1,JPCHAN)
          write (6,'(''Obs-Mod '',7F8.2)')
     .    (TBOBS(IOBS,I)-TBMOD(I),I=1,JPCHAN)
          write (6,'(''d polar '',F8.2,8X,8X,F8.2,8X,F8.2)')
     .    (TBOBS(IOBS,1)-TBOBS(IOBS,2))-(TBMOD(1)-TBMOD(2)),
     .    (TBOBS(IOBS,4)-TBOBS(IOBS,5))-(TBMOD(4)-TBMOD(5)),
     .    (TBOBS(IOBS,6)-TBOBS(IOBS,7))-(TBMOD(6)-TBMOD(7))
          write (6,'(''Obs COST '',F8.4)') ZCOSTOBS(IOBS)
          write (6,'(A25,3F9.4)')
     .    ' CLW Weng ,Dvar, Back ',
     .      ZCLWREG(IOBS),CLW,CLWB
          write (6,'(A25,3F9.2)')
     .    ' TPW Alis ,Dvar, Back ',
     .      ZTPWREG(IOBS),ZTPW(IOBS),ZTPWM(IOBS)
          write (6,'(A25,3F9.2)')
     .    ' Wind Goo, Dvar, Back ',
     .      ZWINDREG(IOBS), WINDSP, WINDSPB
          write (6,'(A25,F9.3)') 'TPW Model Fixed Level ',
     .      ZTPWF(IOBS)
          write (6,'(A25,F9.2)') 'Surface Pressure ',
     .      PSM(IOBS)
          write (6,*) ' Rain Alishouse ', LLRRALI(IOBS)
          write (6,*) ' Rain Grody     ', ZRAINREG(IOBS)
          write (6,*) ' Scatter Index  ', ZSIREG(IOBS)
C
C         Evaluation of the Hessian (no saturation cost)
          CALL SMATRIX (X)
        ENDIF
C
C................................................................
C
C       10.0 WRITE RESULTS IN OUPUT ARRAY:
C
1000    CONTINUE
C
        DO I=1,KRTLEV
          IAUX=(I-1)*4
          P1DOUT(IOBS,IAUX+1)=PF(I)*100.
          P1DOUT(IOBS,IAUX+2)=ZTF(IOBS,I)
          P1DOUT(IOBS,IAUX+3)=ZQF(IOBS,I)
          P1DOUT(IOBS,IAUX+4)=ZQLF(IOBS,I)
        ENDDO
        P1DOUT(IOBS,IOFF1D+1) =PQ2MM(IOBS)
        P1DOUT(IOBS,IOFF1D+3) =ZTPWM(IOBS)
        P1DOUT(IOBS,IOFF1D+6) =CLWB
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
            P1DOUT(IOBS,IAUX)=Q(I-1+KTOPLV)
            P1DOUT(IOBS,IAUX+1)=CLW*CLS(I-1+KTOPLV)
          ENDDO
          P1DOUT(IOBS,IOFF1D+2) =PRMISS
          P1DOUT(IOBS,IOFF1D+4) =ZTPW(IOBS)
          P1DOUT(IOBS,IOFF1D+7) =CLW
          P1DOUT(IOBS,IOFF1D+11)=WINDSP
c          P1DOUT(IOBS,IOFF1D+18)=NBITER+100*NBSIMU
          P1DOUT(IOBS,IOFF1D+18)=NBITER
          P1DOUT(IOBS,IOFF1D+19)=IFAIL
          P1DOUT(IOBS,IOFF1D+20)=PRMISS
          P1DOUT(IOBS,IOFF1D+22)=ZCOSTOBS(IOBS)
          P1DOUT(IOBS,IOFF1D+24)=ZTPW1DVR(IOBS)
          P1DOUT(IOBS,IOFF1D+25)=2.
          P1DOUT(IOBS,IOFF1D+26)=.03
          DO I=1,KNCH
            PTBMOD(IOBS,I)=TBMOD(I)
          ENDDO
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
C       WRITE(NULOUT,*) PLAT, PLON
C       WRITE(NULOUT,*) ISST(IOBS), I1DST(IOBS), NBITER, IFAIL,
C    .              ZCOSTOBS(IOBS)
C       WRITE(NULOUT,*) ZTPWM(IOBS), CLWB, ZWINDSPM(IOBS)
C       WRITE(NULOUT,*) ZTPW(IOBS),  CLW,  WINDSP
C       WRITE(NULOUT,*) ZTPWREG(IOBS), ZCLWREG(IOBS), ZWINDREG(IOBS)
C
C................................................................
C
C       11.0 CHECK WETHER 1DVAR/REGRESSION TPW IS ASSIMILABLE OR NOT
C
1100    CONTINUE
        P1DOUT(IOBS,IOFF1D+30)=0.
        IF ( KMODEDV.EQ.1 ) THEN
          IF ( (ISST(IOBS).NE.5) .OR. (I1DST(IOBS).NE.0) .OR.
     .         (IFAIL.NE.0) .OR. (ZCOSTOBS(IOBS).GT.10.)      ) THEN
            P1DOUT(IOBS,IOFF1D+30)=1.
              WRITE(6,*) 'NOT ASSIMILABLE - ISST,I1DST,IFAIL = ',
     .      ISST(IOBS),I1DST(IOBS),IFAIL
          ENDIF
        ELSE IF ( KMODEDV.EQ.2 ) THEN
          IF ( (ISST(IOBS).NE.5) .OR. (I1DST(IOBS).NE.0) .OR.
     .         (ZTPWREG(IOBS).EQ.PRMISS) ) THEN
            P1DOUT(IOBS,IOFF1D+30)=1.
            WRITE(6,*) 'NOT ASSIMILABLE - ISST,I1DST,ZTPWREG(IOBS)= ',
     .      ISST(IOBS),I1DST(IOBS),ZTPWREG(IOBS)
          ENDIF
        ENDIF
C
      ENDDO
C*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
C
9999  CONTINUE
      RETURN
      END
