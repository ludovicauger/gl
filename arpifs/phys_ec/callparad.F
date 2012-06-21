      SUBROUTINE CALLPARAD (KIDIA,KFDIA,KLON,KLEVS
     & , KLEVXP,KFLDXP,KFLDXP2
     & , KLEVX,KFLDX,KFLDX2,KVRADF
     & , KTDIA,KLEV,KSTART,KSTEP
!-----------------------------------------------------------------------
! - INPUT (TRAJECTORY) .
     & , PT5    , PQ5
     & , PU5    , PV5    , PVERVEL5
     & , PRS15  , PRSF15 
     & , PAPRS5 , PAPRSF5, PDELP5
     & , PAPHI5 , PAPHIF5
     & , PEMTD5 , PTRSO5 , PMU0,   PMU0M
     & , PSNS5  , PTSA5  , PWL5,   PTL5
     & , PWSA5  
     & , PUSTR5 , PVSTR5 , PAHFS5 ,PEVAP5
     & , PHSTD  , PGAMMA 
     & , PTHETA , PSIG 
     & , PLSM   , PALBF  , PEMISF
     & , PCLON  , PSLON  , PRCORI
     & , PVEG   , PGZ0MCL
     & , PASQ5  , PLZ0HCL, PGEMU
     & , PGZ0M5 , PLZ0H5
! - UPDATED (TRAJECTORY)
     & , PTENT5 , PTENQ5  
     & , PTENU5 , PTENV5   
     & , PNTOP  , PNBAS  , PACPR5
!====================================================================     
! - INPUT .
     & , PT     , PQ    
     & , PU     , PV     , PVERVEL
     & , PRS1   , PRSF1
     & , PAPRS  , PAPRSF , PDELP
     & , PAPHI  , PAPHIF
     & , PSNS   , PTSA   , PWL  , PTL
     & , PWSA
     & , PUSTR  , PVSTR  , PAHFS ,PEVAP
     & , PASQ
! - UPDATED
     & , PTENT  , PTENQ   
     & , PTENU  , PTENV 
     & , PACPR
! - OUTPUT
     & , PDIFTQ , PDIFTS , PSTRTU , PSTRTV
     & , PGZ0M  , PLZ0H
     & , PTLE1                                )      

!**** *CALLPARAD * - CALL ECMWF PHYSICS (Adjoint)

!     PURPOSE.
!     --------
!     - CALL THE SUBROUTINES OF THE E.C.M.W.F. PHYSICS PACKAGE.

!**   Interface.
!     ----------
!        *CALL* *CALLPARAD*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONS ETC.

! KIDIA   : START OF HORIZONTAL LOOP
! KFDIA   : START OF HORIZONTAL LOOP
! KLON    : HORIZONTAL DIMENSION
! KLEVS   : NUMBER OF LEVELS IN SOIL
! KLEVXP  : NUMBER OF LEVELS IN EXTRA MULTI-LEVEL PROGNOSTIC FIELDS
! KFLDXP  : NUMBER OF VARIABLES IN EXTRA MULTI-LEVEL PROGNOSTIC FIELDS
! KFLDXP2 : NUMBER OF VARIABLES IN EXTRA PROGNOSTIC FIELDS
! KLEVX   : NUMBER OF LEVELS IN EXTRA MULTI-LEVEL DIAGNOSTIC FIELDS
! KFLDX   : NUMBER OF VARIABLES IN EXTRA MULTI-LEVEL DIAGNOSTIC FIELDS
! KFLDX2  : NUMBER OF VARIABLES IN EXTRA DIAGNOSTIC FIELDS
! KTDIA   : START OF THE VERTICAL LOOP IN THE PHYSICS
!            (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL).
! KLEV    : END OF VERTICAL LOOP AND VERTICAL DIMENSION
! KSTART  : FIRST STEP OF MODEL
! KSTEP   : CURRENT TIME STEP
! KVRADF  : NUMBER OF RADIATIVE VARIABLES

!-----------------------------------------------------------------------

! - 2D (0:KLEV) .

! PAPHI5     : GEOPOTENTIAL ON HALF-LEVELS.             (Trajectory)
! PAPRS5     : PRESSURE ON HALF-LEVELS.                 (Trajectory)
! PRS15      : PROVISIONAL T+DT PRESSURE ON HALF LEVELS (Trajectory)
! PEMTD5     : DOWNWARD LONGWAVE EMISSIVITY             (Trajectory)
! PTRSO5     : SHORTWAVE TRANSMISSIVITY                 (Trajectory)

! - 2D (1:KLEV) .

! PAPHIF5    : GEOPOTENTIAL ON FULL LEVELS.             (Trajectory)
! PAPRSF5    : PRESSURE ON FULL LEVELS.                 (Trajectory)
! PDELP5     : LAYER THICKNESS IN PRESSURE UNITS.       (Trajectory)
! PT5        : TEMPERATURE.                             (Trajectory)
! PQ5        : SPECIFIC HUMIDITY OF WATER VAPOUR.       (Trajectory)
! PU5        : X-COMPONENT OF WIND                      (Trajectory)
! PV5        : Y-COMPONENT OF WIND                      (Trajectory)
! PVERVEL5   : VERTICAL VELOCITY                        (Trajectory)
! PRSF15     : PROVISIONAL T+DT PRESSURE ON FULL LEVELS (Trajectory)
! PUSTR5     : U SURFACE STRESS                         (Trajectory)
! PVSTR5     : V SURFACE STRESS                         (Trajectory)
! PAHFS5     : SURFACE SENSIBLE HEAT FLUX               (Trajectory) 
! PEVAP5     : SURFACE MOISTURE FLUX                    (Trajectory) 

! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS5      : MASS OF SNOW PER UNIT SURFACE.           (Trajectory)
! PTSA5      : MULTI-LAYER SOIL TEMPERATURE             (Trajectory)
! PWSA5      : MULTI-LAYER SOIL WETNESS                 (Trajectory)
! PWL5       : SKIN RESERVOIR WATER CONTENT             (Trajectory) 
! PTL5       : SKIN (BRIGHTNESS) TEMPERATURE            (Trajectory)

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PCLON      : COSINE OF LONGITUDE
! PSLON      : SINE   OF LONGITUDE
! PALBF      : BACKGROUND SURFACE SHORTWAVE ALBEDO (SNOW-FREE).
! PRCORI     : CORIOLIS PARAMETER.
! PEMISF     : BACKGROUND SURFACE LONGWAVE EMISSIVITY (SNOW-FREE).
! PLSM       : LAND/SEA MASK.
! PVEG       : FRACTIONAL COVER BY VEGETATION.
! PGZ0MCL    : GRAVITY * ROUGHNESS LENGTH
! PMU0       : LOCAL COSINE OF INSTANTANEOUS SOLAR ZENITH ANGLE.
! PMU0M      : LOCAL COSINE OF INSTANTANEOUS MEAN SOLAR ZENITH ANGLE.
! PSIG       : MEAN SUBGRID SLOPE
! PGAMMA     : ANISOTROPY OF SUBGRID OROGRAPHY ("ASPECT RATIO")
! PTHETA     : DIRECTION (ANGLE) WHERE MEAN SQUARE GRADIENT IS LARGEST
! PHSTD      : STANDARD DEVIATION OF SUBGRID OROGRAPHY
! PLZ0HCL    : LOGARITHM OF ROUGHNESS LENGTH FOR HEAT
! PGEMU      : SINE OF LATITUDE

!-----------------------------------------------------------------------

! -   UPDATED ARGUMENTS.
!     --------------------

! - 2D (1:KLEV) .

! PTENT5     : TENDENCY OF TEMPERATURE.                 (Trajectory)
! PTENQ5     : TENDENCY OF HUMIDITY                     (Trajectory)
! PTENU5     : TENDENCY OF U-COMP. OF WIND.             (Trajectory)
! PTENV5     : TENDENCY OF U-COMP. OF WIND.             (Trajectory)
! PNTOP      : CONVECTIVE CLOUD TOP INDEX (TO BE CONVERTED TO INTEGER)
! PNBAS      : CONVECTIVE CLOUD BASE INDEX (TO BE CONVERTED TO INTEGER)
! PACPR5     : CONVECTIVE RAINFALL ACCUMULATED BETWEEN TWO
!              (FULL) RADIATION TIME STEPS

!-----------------------------------------------------------------------

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIAL ON HALF-LEVELS.
! PAPRS      : PRESSURE ON HALF-LEVELS.
! PRS1       : PROVISIONAL T+DT PRESSURE ON HALF LEVELS

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS.
! PAPRSF     : PRESSURE ON FULL LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.  
! PT         : TEMPERATURE.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PU         : X-COMPONENT OF WIND
! PV         : Y-COMPONENT OF WIND
! PVERVEL    : VERTICAL VELOCITY
! PRSF1      : PROVISIONAL T+DT PRESSURE ON FULL LEVELS.
! PUSTR      : U SURFACE STRESS            
! PVSTR      : V SURFACE STRESS            
! PAHFS      : SURFACE SENSIBLE HEAT FLUX  
! PEVAP      : SURFACE MOISTURE FLUX       

! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS       : MASS OF SNOW PER UNIT SURFACE.   
! PTSA       : MULTI-LAYER SOIL TEMPERATURE     
! PWSA       : MULTI-LAYER SOIL WETNESS         
! PWL        : SKIN RESERVOIR WATER CONTENT     
! PTL        : SKIN (BRIGHTNESS) TEMPERATURE    

!-----------------------------------------------------------------------

! -   UPDATED ARGUMENTS.
!     --------------------

! - 2D (1:KLEV) .

! PTENT      : TENDENCY OF TEMPERATURE.
! PTENQ      : TENDENCY OF HUMIDITY
! PTENU      : TENDENCY OF U-COMP. OF WIND.     
! PTENV      : TENDENCY OF U-COMP. OF WIND.     
! PACPR      : CONVECTIVE RAINFALL ACCUMULATED BETWEEN TWO
!              (FULL) RADIATION TIME STEPS

!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     --------------------

! - 2D (0:KLEV) FLUXES .

! PDIFTQ     : TURBULENT FLUX (INC. Q NEGATIVE) OF SPECIFIC HUMIDITY.
! PDIFTS     : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY).
! PSTRTU     : TURBULENT FLUX OF MOMENTUM "U".
! PSTRTV     : TURBULENT FLUX OF MOMENTUM "V".

! - 1D (TENDENCIES FROM SURFACE SCHEME)

! PTLE1      : OF SKIN TEMPERATURE

! - 1D (DIAGNOSTIC) .

! PGZ0M      : G * ROUGHNESS LENGTH (CURRENT).
! PLZ0H      : LOGARITHM OF ROUGHNESS LENGTH FOR HEAT (CURRENT)

!-----------------------------------------------------------------------

!     Externals.  
!     ----------

!     RADSRF    -
!     SATUR     -
!     CLOUD     -
!     RADHEAT   -
!     VDFMAIN   -
!     GWDRAG    -
!     CUCALLN   -
!     COND      - 
!     CONDAD    - 
!     CUCALLNAD - 
!     GWDRAGAD  -
!     VDFMAINAD -
!     RADHEATAD -
!     CLOUDAD   -
!     SATURAD   -

!     Method. See documentaion.
!     -------
!     Modifications.
!     --------------

!     J.F. MAHFOUF        E.C.M.W.F.          13/12/95

!     Adapted from CALLPAR for TL and AD versions

!     ORIGINAL 93-10-04 M.HAMRUD/P.VITERBO (FROM APLPAR)


!-----------------------------------------------------------------------


      USE YOMPHY2  , ONLY : TSPHY
      USE YOEPHY   , ONLY : LEZERO
      USE YOERAD   , ONLY : NSW      ,NTSW     ,NMODE
      USE YOERDI   , ONLY : RCARDI
      USE YOESOIL  , ONLY : RQSNCR   ,RWLMAX   ,RDAW
      USE YOEVDF   , ONLY : RCHAR    ,RTFREEZ
      USE YOEVEG   , ONLY : RVLT
      USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
      USE YOPHNC   , ONLY : LERADI2  ,LERADS2  ,LEDCLD2  ,LEVDIF2  ,
     &            LEGWDG2  ,LECUMF2  ,LECUBM2  ,LECOND2  ,LEQNGT2  ,
     &            LESURF2

      IMPLICIT LOGICAL (L)
!*
!     ------------------------------------------------------------------

      REAL PRS15(KLON,0:KLEV),PRSF15(KLON,KLEV),
     &     PT5(KLON,KLEV), PQ5(KLON,KLEV),
     &     PU5(KLON,KLEV), PV5(KLON,KLEV)
      REAL PVERVEL5(KLON,KLEV)
      REAL PTENT5(KLON,KLEV), PTENQ5(KLON,KLEV)
      REAL PTENU5(KLON,KLEV), PTENV5(KLON,KLEV)
      REAL PAPHI5(KLON,0:KLEV),PAPRS5(KLON,0:KLEV)
      REAL PAPHIF5(KLON,KLEV), PAPRSF5(KLON,KLEV)
      REAL PDELP5(KLON,KLEV)
      REAL PVDIS5 (KLON)
      REAL PVDISG5(KLON), PUSTRG5(KLON),PVSTRG5(KLON)

      REAL PRS1(KLON,0:KLEV),PRSF1(KLON,KLEV),
     &     PT(KLON,KLEV), PQ(KLON,KLEV),
     &     PU(KLON,KLEV), PV(KLON,KLEV)
      REAL PVERVEL(KLON,KLEV)
      REAL PTENT(KLON,KLEV), PTENQ(KLON,KLEV)
      REAL PTENU(KLON,KLEV), PTENV(KLON,KLEV)
      REAL PAPHI(KLON,0:KLEV),PAPRS(KLON,0:KLEV)
      REAL PAPHIF(KLON,KLEV), PAPRSF(KLON,KLEV)
      REAL PDELP(KLON,KLEV)
      REAL PVDIS (KLON)
      REAL PVDISG(KLON), PUSTRG(KLON),PVSTRG(KLON)

      REAL PSNS5(KLON),PWL5(KLON),PTL5(KLON)
      REAL PTSA5(KLON,KLEVS)  ,PWSA5(KLON,KLEVS)
      REAL PUSTR5(KLON),PVSTR5(KLON),PAHFS5(KLON),PEVAP5(KLON)
      REAL PASQ5(KLON)
      REAL PDIFTQ5(KLON,0:KLEV),PDIFTS5(KLON,0:KLEV)

      REAL PSNS(KLON),PWL(KLON),PTL(KLON)
      REAL PTSA(KLON,KLEVS)  ,PWSA(KLON,KLEVS)
      REAL PUSTR(KLON),PVSTR(KLON),PAHFS(KLON),PEVAP(KLON)
      REAL PDIFTQ(KLON,0:KLEV),PDIFTS(KLON,0:KLEV)
      REAL PALBF(KLON),
     &     PEMISF(KLON),PLSM(KLON),
     &     PMU0(KLON), PMU0M(KLON),
     &     PVEG(KLON), PGZ0MCL(KLON),
     &     PSIG(KLON), PGAMMA(KLON) , PTHETA(KLON), PHSTD(KLON), 
     &     PASQ(KLON), PLZ0HCL(KLON), PGEMU(KLON)

      REAL PCLON(KLON)   ,PSLON(KLON)
      REAL PACPR (KLON)  ,PNTOP(KLON)  ,PNBAS (KLON)
      REAL PACPR5(KLON) 
      REAL PALB5(KLON),PEMIS5(KLON)
      REAL PALB (KLON),PEMIS (KLON)
      REAL PRCORI(KLON)

      REAL PFTG125(KLON),PFTLHEV5(KLON),PFTLHSB5(KLON),
     &     PFWEV5(KLON) ,
     &     PFWG125(KLON),PFWMLT5(KLON),PGZ0M5(KLON),PFWSB5(KLON),
     &     PFWROD5(KLON),PFWRO15(KLON),PLZ0H5(KLON)

      REAL PUCFL5(KLON), PVCFL5(KLON), PTCFL5(KLON), PDCFL5(KLON),
     &     PQCFL5(KLON) 

      REAL PFTG12(KLON),PFTLHEV(KLON),PFTLHSB(KLON),
     &     PFWEV(KLON) ,
     &     PFWG12(KLON),PFWMLT(KLON),PGZ0M(KLON),PFWSB(KLON),
     &     PFWROD(KLON),PFWRO1(KLON),PLZ0H(KLON)

      REAL PUCFL(KLON), PVCFL(KLON), PTCFL(KLON), PDCFL(KLON),
     &     PQCFL(KLON)

      REAL PSNSE15(KLON),PWLE15(KLON),PTLE15(KLON)
      REAL PTSAE15(KLON,KLEVS),PWSAE15(KLON,KLEVS)

      REAL PSNSE1(KLON),PWLE1(KLON),PTLE1(KLON)
      REAL PTSAE1(KLON,KLEVS),PWSAE1(KLON,KLEVS)

      REAL PDIFCQ5(KLON,0:KLEV),
     &     PDIFCS5(KLON,0:KLEV),
     &     PFCQNG5(KLON,0:KLEV),PFPLCL5(KLON,0:KLEV),
     &     PFPLCN5(KLON,0:KLEV),
     &     PFPLSL5(KLON,0:KLEV),PFPLSN5(KLON,0:KLEV),
     &     PFHPCL5(KLON,0:KLEV),
     &     PFHPCN5(KLON,0:KLEV),PFHPSL5(KLON,0:KLEV),
     &     PFHPSN5(KLON,0:KLEV),
     &     PFRSO5 (KLON,0:KLEV),PFRTH5 (KLON,0:KLEV),
     &     PFRSOD5(KLON)       ,PFRTHD5(KLON),
     &     PSTRCU5(KLON,0:KLEV),
     &     PSTRCV5(KLON,0:KLEV),PSTRDU5(KLON,0:KLEV),
     &     PSTRDV5(KLON,0:KLEV),
     &     PSTRTU5(KLON,0:KLEV),PSTRTV5(KLON,0:KLEV)
      REAL PDIFTQN5(KLON,0:KLEV),PDIFTQL5(KLON,0:KLEV)
      REAL PFCCQN5(KLON,0:KLEV), PFCCQL5(KLON,0:KLEV)
      REAL PFCSQN5(KLON,0:KLEV), PFCSQL5(KLON,0:KLEV)
      REAL PFCQLNG5(KLON,0:KLEV),PFCQNNG5(KLON,0:KLEV)

      REAL PDIFCQ(KLON,0:KLEV),
     &     PDIFCS(KLON,0:KLEV),
     &     PFCQNG(KLON,0:KLEV),PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),
     &     PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV),PFHPCL(KLON,0:KLEV),
     &     PFHPCN(KLON,0:KLEV),PFHPSL(KLON,0:KLEV),PFHPSN(KLON,0:KLEV),
     &     PFRSO (KLON,0:KLEV),PFRTH (KLON,0:KLEV),
     &     PFRSOD(KLON)       ,PFRTHD(KLON),
     &     PSTRCU(KLON,0:KLEV),
     &     PSTRCV(KLON,0:KLEV),PSTRDU(KLON,0:KLEV),PSTRDV(KLON,0:KLEV),
     &     PSTRTU(KLON,0:KLEV),PSTRTV(KLON,0:KLEV)
      REAL PDIFTQN(KLON,0:KLEV),PDIFTQL(KLON,0:KLEV)
      REAL PFCCQN(KLON,0:KLEV), PFCCQL(KLON,0:KLEV)
      REAL PFCSQN(KLON,0:KLEV), PFCSQL(KLON,0:KLEV)
      REAL PFCQLNG(KLON,0:KLEV),PFCQNNG(KLON,0:KLEV)

      REAL PNEB5(KLON,KLEV), PQLI5(KLON,KLEV),
     &     PQSAT5(KLON,KLEV),PQICE5(KLON,KLEV),PTCC5 (KLON)
      REAL PFRSOC5(KLON,0:1),PFRTHC5(KLON,0:1)

      REAL PNEB(KLON,KLEV), PQLI(KLON,KLEV),
     &     PQSAT(KLON,KLEV),PQICE(KLON,KLEV),PTCC  (KLON)
      REAL PFRSOC(KLON,0:1),PFRTHC(KLON,0:1)

      REAL PEMTD (KLON,0:KLEV),PEMTU (KLON,0:KLEV),PTRSO (KLON,0:KLEV)
      REAL PEMTD5(KLON,0:KLEV),PEMTU5(KLON,0:KLEV),PTRSO5(KLON,0:KLEV)

!            0.2  LOCAL ARRAYS FOR ECMWF PHYSICS PACKAGE
!                 --------------------------------------


      INTEGER ITOPC(KLON), IBASC(KLON), IDX(KLON) , ITEST(KLON)
      INTEGER ITYPE(KLON), ICBOT(KLON), ICTOP(KLON), IBOTSC(KLON)

      LOGICAL LLLAND(KLON),LLSICE(KLON),LLNH(KLON),LLCUM(KLON)
      LOGICAL LLSC(KLON)

      REAL ZALBD5(KLON,NTSW), ZALBP5(KLON,NTSW)
      REAL ZAZ0H5(KLON)  , ZAZ0M5 (KLON) , ZHSTD(KLON)
      REAL ZCTLWP5(KLON) 
      REAL ZCVGHL5(KLON ), ZCVS5  (KLON) , ZCVW5   (KLON)
      REAL ZDHFQ5(KLON)  , ZDHFQS5(KLON) , ZDHFQW5(KLON) , ZDHFT5(KLON)
      REAL ZQHFLV5(KLON),  ZQHFLG5(KLON)
      REAL ZQHFL5 (KLON) , ZFWEL15(KLON) , ZFWE2345(KLON)
      REAL ZSNM1M5(KLON)
      REAL ZTHFL5(KLON)
      REAL ZWLM1M5(KLON) , ZWSAM1M5(KLON,KLEVS)
      REAL ZGEOM15(KLON,KLEV), ZGEOMH5(KLON,0:KLEV)
      REAL ZLU5(KLON,KLEV)   , ZLUDE5(KLON,KLEV), ZMFU5(KLON,KLEV)
      REAL ZMFD5(KLON,KLEV)  , ZHRSW5(KLON,KLEV), ZHRLW5(KLON,KLEV)
      REAL ZDTDIAB5(KLON,KLEV)
      REAL ZTRSOD5(KLON)     
      REAL ZCEMTR5(KLON,0:1) , ZCTRSO5(KLON,0:1)
      REAL ZEMIR5(KLON),       ZEMIW5(KLON) 
      REAL ZT5(KLON,KLEV)
!---- added for convenience                    
      REAL ZTHT5(KLON,KLEV+1), ZEMIT5(KLON)

      REAL ZALBD(KLON,NTSW), ZALBP(KLON,NTSW)
      REAL ZALBDR(KLON,NSW), ZALBPR(KLON,NSW)
      REAL ZAZ0H(KLON)  , ZAZ0M (KLON) 
      REAL ZCTLWP(KLON) 
      REAL ZCVGHL(KLON ), ZCVS  (KLON) ,ZCVW   (KLON)
      REAL ZDHFQ(KLON)  , ZDHFQS(KLON) , ZDHFQW(KLON) , ZDHFT (KLON)
      REAL ZQHFL (KLON) , ZFWEL1(KLON) , ZFWE234(KLON)
      REAL ZSNM1M(KLON)
      REAL ZTHFL(KLON)
      REAL ZWLM1M(KLON) , ZWSAM1M(KLON,KLEVS)
      REAL ZWLMX (KLON)
      REAL ZGEOM1(KLON,KLEV), ZGEOMH(KLON,0:KLEV)
      REAL ZLU(KLON,KLEV)   , ZLUDE(KLON,KLEV), ZMFU(KLON,KLEV)
      REAL ZMFD(KLON,KLEV)  , ZHRSW(KLON,KLEV), ZHRLW(KLON,KLEV)
      REAL ZDTDIAB(KLON,KLEV)
      REAL ZTRSOD(KLON)     
      REAL ZT(KLON,KLEV)
      REAL ZCEMTR(KLON,0:1) , ZCTRSO(KLON,0:1)
      REAL ZEMIR(KLON),       ZEMIW(KLON) 
      REAL ZCHAR(KLON)
!---- added for convenience                    
      REAL ZTHT(KLON,KLEV+1), ZEMIT(KLON)
      REAL ZCCC5(KLON) , ZHCC5(KLON)  , ZLCC5(KLON)  , ZMCC5(KLON)   

!          EXTRA LOCAL STORAGE FOR TRAJECTORY
!          ----- ----- ------- --- ----------

      REAL ZTLE55   (KLON) , ZAZ0M55(KLON),
     &     ZAZ0H55  (KLON) , ZASQ55 (KLON), ZLZ0H55(KLON) 
      REAL ZTENT55A (KLON,KLEV),ZTENQ55A (KLON,KLEV),
     &     ZTENU55A (KLON,KLEV),ZTENV55A (KLON,KLEV)   
      REAL ZTENT55B (KLON,KLEV),ZTENQ55B (KLON,KLEV),
     &     ZTENU55B (KLON,KLEV),ZTENV55B (KLON,KLEV)   
      REAL ZTENT55C (KLON,KLEV),ZTENQ55C (KLON,KLEV),
     &     ZTENU55C (KLON,KLEV),ZTENV55C (KLON,KLEV)   
      REAL ZTENT55D (KLON,KLEV),ZTENQ55D (KLON,KLEV),
     &     ZTENU55D (KLON,KLEV),ZTENV55D (KLON,KLEV)   
      REAL ZTENT55E (KLON,KLEV),ZTENQ55E (KLON,KLEV),
     &     ZTENU55E (KLON,KLEV),ZTENV55E (KLON,KLEV)   

!     ------------------------------------------------------------------
#include "fcttre.h"

!-----------------------------------------------------------------------

!*                  ----  TRAJECTORY COMPUTATIONS  ----

!-----------------------------------------------------------------------

!*         1.     INITIAL COMPUTATIONS.
!                 ---------------------


      ZCARDI = 0.
      ZCHAR(:)=RCHAR


!*       1.1   FIRST TIME-STEP
      IF (KSTEP.EQ.KSTART) THEN
        DO JL=KIDIA,KFDIA
          PNTOP(JL)=1.
          PNBAS(JL)=1.
          PACPR5(JL)=0.

          PGZ0M5(JL)=PGZ0MCL(JL)
          PLZ0H5(JL)=PLZ0HCL(JL)
        ENDDO
      ENDIF

!*       1.2   CHANGE UNITS/SCALINGS

      DO JL=KIDIA,KFDIA
        ZAZ0M5(JL)  = PGZ0M5(JL) /RG
        ZAZ0H5(JL)  = EXP(PLZ0H5(JL))
        ZLZ0H55(JL) = PLZ0H5(JL)
        ZSNM1M5(JL) = PSNS5(JL)*1.E-3
        ZWLM1M5(JL) = PWL5 (JL)*1.E-3
        ZHSTD  (JL) = PHSTD(JL) /RG
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          ZWSAM1M5(JL,JK)=(RDAW(1)/RDAW(JK))*PWSA5(JL,JK)*1.E-3
        ENDDO
      ENDDO

!*      1.3   GLOBAL AUXILLIARY VARIABLES

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGEOM15(JL,JK)  = PAPHIF5(JL,JK)-PAPHI5(JL,KLEV)
        ENDDO
      ENDDO
      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          ZGEOMH5(JL,JK)=PAPHI5(JL,JK)-PAPHI5(JL,KLEV)
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        LLLAND(JL) = PLSM(JL).GT.0.5
        LLSICE(JL) = .NOT.LLLAND(JL).AND.PTSA5(JL,1).LE.RTFREEZ
        LLNH(JL)   = PGEMU(JL).GT.0.
        ZCVS5(JL)   = MIN(1.,ZSNM1M5(JL)*RQSNCR)
        ZWLMX(JL)   = RWLMAX*((1.-PVEG(JL))+PVEG(JL)*RVLT)
        ZCVW5(JL)   = ZWLM1M5(JL)/ZWLMX(JL)
      ENDDO

      DO JL=KIDIA,KFDIA
        ITOPC(JL)=INT(PNTOP(JL)+0.01)
        IBASC(JL)=INT(PNBAS(JL)+0.01)
      ENDDO

!*       1.4  SET SURFACE TENDENCIES TO ZERO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PTSAE15(JL,JK)=0.0
          PWSAE15(JL,JK)=0.0
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        PTLE15(JL)=0.0
        PWLE15(JL)=0.0
        PSNSE15(JL)=0.0
      ENDDO

!*       1.5  SET FLUXES TO ZERO
      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          PDIFTQN5(JL,JK) = 0.
          PDIFTQL5(JL,JK) = 0.
          PFCQNNG5(JL,JK) = 0.
          PFCQLNG5(JL,JK) = 0.
          PFCSQN5(JL,JK) = 0.
          PFCSQL5(JL,JK) = 0.
          PFCCQL5(JL,JK) = 0.
          PFCCQN5(JL,JK) = 0.
        ENDDO
      ENDDO

!*       1.6  SET SURFACE SOLAR TRANSMISSIVITY
      PEMTU5(:,:) = 0.
      DO JL=KIDIA,KFDIA
        ZTRSOD5(JL) = PEMTU5(JL,KLEV  )
      ENDDO

!     ------------------------------------------------------------------

!*         2.     RADIATION TRANSFER
!                 ------------------


!     ***  LOCAL STORAGE OF UPDATED TENDENCIES ***

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTENT55A(JL,JK) = PTENT5(JL,JK)
          ZTENQ55A(JL,JK) = PTENQ5(JL,JK)
          ZTENU55A(JL,JK) = PTENU5(JL,JK)
          ZTENV55A(JL,JK) = PTENV5(JL,JK)
        ENDDO
      ENDDO

      IF ( LERADI2 ) THEN

!*         2.1  FULL RADIATION COMPUTATIONS


!*         2.2 SURFACE BOUNDARY CONDITIONS
        IF (LERADS2) THEN

          CALL RADSRF
     &     ( KIDIA  , KFDIA  , KLON    , KLEVS
     &     , LLLAND , LLSICE
     &     , PALBF  , PMU0M  , ZSNM1M5 , PTL5    
     &     , PVEG   , ZWLM1M5, ZWSAM1M5
     &     , ZALBDR , ZALBPR , PALB5   , ZEMIR5 , ZEMIW5  , PEMIS5
     &     )

          DO JSW=1,NSW
            DO JL=KIDIA,KFDIA
              ZALBD5(JL,JSW)=ZALBDR(JL,JSW)
              ZALBP5(JL,JSW)=ZALBPR(JL,JSW)
            ENDDO
          ENDDO
        ELSE
          DO JSW=1,NTSW
            DO JL=KIDIA,KFDIA
              ZALBD5(JL,JSW)=PALBF(JL)
              ZALBP5(JL,JSW)=PALBF(JL)
            ENDDO
          ENDDO
          DO JL=KIDIA,KFDIA
            PALB5(JL)=PALBF(JL)
            PEMIS5(JL)=PEMISF(JL)
            ZALBD5(JL,:)=PALBF(JL)
            ZALBP5(JL,:)=PALBF(JL)
            ZEMIR5(JL)=PEMISF(JL)
            ZEMIW5(JL)=PEMISF(JL)
          ENDDO
        ENDIF

        IFLAG=2
        CALL SATUR  ( KIDIA  , KFDIA  , KLON  , KTDIA , KLEV 
     &   , PAPRSF5, PT5    , PQSAT5, IFLAG) 
     
!*         2.3 CLOUD
        IF (LEDCLD2) THEN
          CALL  CLOUD ( KIDIA  , KFDIA  , KLON  , KTDIA , KLEV
     &     , IBASC  , ITOPC
     &     , PAPRSF5, PACPR5
     &     , PQ5    , PQSAT5 , PT5    , PVERVEL5
     &     , ZCCC5  , ZHCC5  , ZLCC5  , ZMCC5
     &     , PNEB5  , PTCC5  , PQICE5 , PQLI5   )
        ELSE
          PNEB5 (:,:)=0.
          PQLI5 (:,:)=0.
          PQICE5(:,:)=0.
          PTCC5 (:)  =0.
        ENDIF

!*         2.5  RADIATIVE FLUXES AT EVERY TIME-STEP

!*     DUMMY INITIALISATION

        ZCEMTR5(:,:) = 0.
        ZCTRSO5(:,:) = 0.  

        CALL RADHEAT
     &   (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV   ,LEZERO
     &   ,  PALB5  , PAPRS5 , PAPRSF5, PNEB5
     &   ,  PDELP5 , PEMIS5 , PEMTD5 , PEMTU5 , PMU0
     &   ,  PQICE5 , PQLI5  , PQ5
     &   ,  PTENT5 , PT5    , PTRSO5 , ZTRSOD5, PTL5  , TSPHY
     &   ,  PFRSO5 , PFRTH5 , PFRSOD5, PFRTHD5 
     &   ,  ZCEMTR5, ZCTRSO5, PFRSOC5, PFRTHC5
     &   )

      ELSE
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PNEB5(JL,JK)=0.
            PQLI5(JL,JK)=0.
            PQICE5(JL,JK)=0.
          ENDDO
        ENDDO
        DO JL=KIDIA,KFDIA
          PFRSOC5(JL,0)=0.
          PFRTHC5(JL,0)=0.
          PFRSOC5(JL,1)=0.
          PFRTHC5(JL,1)=0.
          PFRSOD5(JL)=0.
          PFRTHD5(JL)=0.
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFRSO5(JL,JK)=0.
            PFRTH5(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!*         3.     VERTICAL EXCHANGE OF U,V,T,Q BY TURBULENCE
!                 ------------------------------------------


!     ***  LOCAL STORAGE OF UPDATED TENDENCIES ***

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTENT55B(JL,JK) = PTENT5(JL,JK)
          ZTENQ55B(JL,JK) = PTENQ5(JL,JK)
          ZTENU55B(JL,JK) = PTENU5(JL,JK)
          ZTENV55B(JL,JK) = PTENV5(JL,JK)
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZAZ0M55(JL)=ZAZ0M5(JL)
        ZAZ0H55(JL)=ZAZ0H5(JL)
        ZASQ55(JL)=PASQ5(JL)
        ZTLE55(JL)=PTLE15(JL)
      ENDDO   

      IF ( LEVDIF2 ) THEN

        CALL VDFMAIN (KIDIA,KFDIA,KLON,KLEV,KLEVS,KSTEP
     &   , LLLAND,LLSICE ,LEZERO
     &   , TSPHY
     &   , PU5   , PV5    , PT5   , PQ5    , PAPRS5 , ZGEOM15
     &   , PTL5  , PTSA5(1,1)     , ZSNM1M5, ZWLM1M5, ZWSAM1M5
     &   , PVEG  , PFRSO5(1,KLEV) , PFRTH5(1,KLEV) , PRCORI , PEMIS5
     &   , ZCVS5 , ZCVW5  , ZWLMX , PUSTR5 , PVSTR5, PAHFS5 , PEVAP5
     &   , ZCHAR
! OUTPUT
     &   , ZAZ0M5 , ZAZ0H5 , PASQ5
     &   , PVDIS5 , PFTLHEV5
     &   , PFTLHSB5,ZTHFL5 , ZQHFL5 , ZDHFT5  , ZDHFQ5, ZDHFQW5
     &   , ZDHFQS5, ZQHFLV5, ZQHFLG5, PFWSB5
     &   , PUCFL5 , PVCFL5 , PTCFL5 , PDCFL5  , PQCFL5
! OUTPUT TENDENDCIES
     &   , PTENT5 , PTENQ5 , PTENU5  , PTENV5 , PTLE15
! FLUX OUTPUTS
     &   , PDIFTS5, PDIFTQ5, PSTRTU5 , PSTRTV5                )
      ELSE
!*         3.1     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.          
        DO JL=KIDIA,KFDIA
          ZCVGHL5(JL)=0.
          PVDIS5(JL)=0.
          PFTLHEV5(JL)=0.
          PFTLHSB5(JL)=0.
          ZTHFL5(JL)=0.
          ZDHFT5(JL)=0.
          ZQHFL5(JL)=0.
          ZDHFQ5(JL)=0.
          ZDHFQW5(JL)=0.
          ZDHFQS5(JL)=0.
          ZQHFLV5(JL)=0.
          ZQHFLG5(JL)=0.
          PUCFL5(JL)=0.
          PVCFL5(JL)=0.
          PTCFL5(JL)=0.
          PQCFL5(JL)=0.
          PDCFL5(JL)=0.
          PQCFL5(JL)=0.
          PFWSB5(JL)=0.
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFTQ5(JL,JK)=0.
            PDIFTS5(JL,JK)=0.
            PSTRTU5(JL,JK)=0.
            PSTRTV5(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------


!*         4.     GRAVITY WAVE DRAG PARAMETRIZATION
!                  ---------------------------------


!     ***  LOCAL STORAGE OF UPDATED TENDENCIES ***

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTENT55C(JL,JK) = PTENT5(JL,JK)
          ZTENQ55C(JL,JK) = PTENQ5(JL,JK)
          ZTENU55C(JL,JK) = PTENU5(JL,JK)
          ZTENV55C(JL,JK) = PTENV5(JL,JK)
        ENDDO
      ENDDO

      IF ( LEGWDG2 ) THEN

!*         4.1     CALL GWD

        CALL GWDRAG
     &   ( KIDIA   , KFDIA  , KLON  , KTDIA , KLEV
     &   , LEZERO
     &   , TSPHY   , KSTEP  , KSTART
     &   , PAPRS5  , PAPRSF5, ZGEOM15, PT5   , PU5
     &   , PV5     , ZHSTD  , PGAMMA , PTHETA, PSIG 
! OUTPUTS
     &   , PUSTRG5  , PVSTRG5 , PVDISG5, PTENV5 , PTENU5 ,PTENT5
! FLUX OUTPUTS
     &   , PSTRDU5  , PSTRDV5                                )

      ELSE

!*         4.2     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.


        PUSTRG5(:)=0.0
        PVSTRG5(:)=0.0
        PVDISG5(:)=0.0

        PSTRDU5(:,:)=0.
        PSTRDV5(:,:)=0.

      ENDIF

!     ------------------------------------------------------------------

!*         5.     CONVECTION PARAMETRIZATION
!                 --------------------------


!     ***  LOCAL STORAGE OF UPDATED TENDENCIES ***

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTENT55D(JL,JK) = PTENT5(JL,JK)
          ZTENQ55D(JL,JK) = PTENQ5(JL,JK)
          ZTENU55D(JL,JK) = PTENU5(JL,JK)
          ZTENV55D(JL,JK) = PTENV5(JL,JK)
        ENDDO
      ENDDO

      IF (LECUMF2) THEN

!*         5.1    CALL CUCALL

        IF (LECUBM2) THEN

!         CALL CUCALL
!    &     ( KIDIA   , KFDIA , KLON  , KTDIA , KLEV
!    &     , KSTEP   , KSTART, LEZERO, LLLAND
!    &     , TSPHY
!    &     , PT5     , PQ5    , PU5    , PV5
!    &     , PVERVEL5, PDIFTQ5, PDIFTS5, PAPRS5
!    &     , PRSF15  , PRS15  , ZGEOM15
!    &     , PTENT5  , PTENQ5 , PTENU5 , PTENV5 , PACPR5
!    &     , ITOPC   , IBASC  , ITYPE
!    &     , PDIFCQ5 , PDIFCS5, PFHPCL5, PFHPCN5
!    &     , PFPLCL5 , PFPLCN5, PSTRCU5, PSTRCV5              )

        ELSE

          CALL CUCALLN
     &     ( KIDIA   , KFDIA , KLON  , KTDIA , KLEV
     &     , KSTEP   , KSTART, LEZERO, LLLAND
     &     , TSPHY
     &     , PT5     , PQ5   ,  PU5    , PV5
     &     , PVERVEL5, PDIFTQ5, PDIFTS5, PAPRS5
     &     , PRSF15  , PRS15  , ZGEOM15, ZGEOMH5
     &     , PTENT5  , PTENQ5 , PTENU5 , PTENV5 , PACPR5
     &     , ITOPC   , IBASC  , ITYPE
     &     , ICBOT   , ICTOP  , IBOTSC , LLCUM  , LLSC
     &     , ZLU5    , ZLUDE5 , ZMFU5  , ZMFD5
     &     , PDIFCQ5 , PDIFCS5, PFHPCL5, PFHPCN5
     &     , PFPLCL5 , PFPLCN5, PSTRCU5, PSTRCV5
     &     , PFCCQL5 , PFCCQN5 )

        ENDIF     

!*         5.2    SET CONVECTIVE CLOUD PARAMETERS FOR NEXT TIME-STEP
        DO JL=KIDIA,KFDIA
          PNTOP(JL)=REAL ( ITOPC(JL))  + 0.01
          PNBAS(JL)=REAL ( IBASC(JL))  + 0.01
        ENDDO
      ELSE

!*         5.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFCS5(JL,JK)=0.
            PDIFCQ5(JL,JK)=0.
            PFHPCL5(JL,JK)=0.
            PFHPCN5(JL,JK)=0.
            PFPLCL5(JL,JK)=0.
            PFPLCN5(JL,JK)=0.
            PSTRCU5(JL,JK)=0.
            PSTRCV5(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         6.     LARGE SCALE WATER PHASE CHANGES
!                 -------------------------------


!     ***  LOCAL STORAGE OF UPDATED TENDENCIES ***

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTENT55E(JL,JK) = PTENT5(JL,JK)
          ZTENQ55E(JL,JK) = PTENQ5(JL,JK)
          ZTENU55E(JL,JK) = PTENU5(JL,JK)
          ZTENV55E(JL,JK) = PTENV5(JL,JK)
        ENDDO
      ENDDO

      IF ( LECOND2 ) THEN

!*         6.1    CALL COND


        CALL COND
     &   ( KIDIA , KFDIA , KLON  , KTDIA , KLEV, LEZERO
     &   , TSPHY
     &   , PT5    , PQ5    , PRS15,   PRSF15
     &   , PTENT5,  PTENQ5
     &   , PFHPSL5, PFHPSN5, PFPLSL5, PFPLSN5          )
      ELSE

!*         6.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.


        PFHPSL5(:,:)=0.
        PFHPSN5(:,:)=0.
        PFPLSL5(:,:)=0.
        PFPLSN5(:,:)=0.

      ENDIF

!     ------------------------------------------------------------------

!*         7.     ELIMINATION OF NEGATIVE SPECIFIC HUMIDITIES
!                 -------------------------------------------


      IF ( LEQNGT2 ) THEN

        CALL ABOR1 ('AD OF NEGATIVE HUMIDITIES NOT CODED')

      ELSE

!*         7.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFCQNG5(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*         8.      COMPUTATION OF NEW SURFACE VALUES
!                  ---------------------------------


      IF ( LESURF2) THEN

!*         8.1   CALL SRFMAIN

        CALL ABOR1 ('AD OF LAND SURFACE SCHEME NOT CODED')

      ELSE
        DO JL=KIDIA,KFDIA
          PFTG125(JL)=0.
          PFWROD5(JL)=0.
          PFWRO15(JL)=0.
          PFWMLT5(JL)=0.
          PFWG125(JL)=0.
          PFWEV5(JL)=0.
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*              10.     END OF E.C.M.W.F. PHYSICS
!                      -------------------------


!*              10.1    UNIT CHANGES/SCALINGS
      DO JL=KIDIA,KFDIA
        PGZ0M5 (JL)=ZAZ0M5(JL)*RG
        PLZ0H5 (JL)=LOG(ZAZ0H5(JL))
        PFWG125(JL)=PFWG125(JL)*1.E+03
        PFWMLT5(JL)=PFWMLT5(JL)*1.E+03
        PFWRO15(JL)=PFWRO15(JL)*1.E+03
        PFWROD5(JL)=PFWROD5(JL)*1.E+03
        PSNSE15(JL)=PSNSE15(JL)*1.E+03
        PWLE15 (JL)=PWLE15 (JL)*1.E+03
        PFWEV5 (JL)=PFWEV5 (JL)*1.E+03
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PWSAE15(JL,JK)=(RDAW(JK)/RDAW(1))*PWSAE15 (JL,JK)*1.E+03
        ENDDO
      ENDDO

!*      10.2  SET TENDENCY OF SKIN TEMP. TO TEND. OF SURF.TEMP. OVER SEA
      DO JL=KIDIA,KFDIA
        IF(.NOT.LLLAND(JL)) THEN
          PTLE15(JL)=PTSAE15(JL,1)
        ENDIF
      ENDDO


!-----------------------------------------------------------------------

!*                    ----  ADJOINT COMPUTATIONS  ----

!-----------------------------------------------------------------------


!*         7.     INITIALISATIONS
!                 ---------------

      ZALBD(:,:)   = 0.
      ZALBP(:,:)   = 0.
      ZEMIR(:)     = 0.
      ZEMIW(:)     = 0.
      ZAZ0H(:)     = 0.
      ZAZ0M(:)     = 0.
      ZCTLWP(:)    = 0.
      ZCVGHL(:)    = 0.
      ZCVS(:)      = 0.
      ZCVW(:)      = 0.
      ZDHFQ(:)     = 0.
      ZDHFQS(:)    = 0.
      ZDHFQW(:)    = 0.
      ZDHFT(:)     = 0.
      ZQHFL(:)     = 0.
      ZFWEL1(:)    = 0.
      ZFWE234(:)   = 0.
      ZSNM1M(:)    = 0.
      ZTHFL(:)     = 0.
      ZWLM1M(:)    = 0.
      ZWSAM1M(:,:) = 0.  
      ZGEOM1(:,:)  = 0.   
      ZGEOMH(:,:)  = 0.    
      ZLU(:,:)     = 0.   
      ZLUDE(:,:)   = 0.  
      ZMFU(:,:)    = 0.
      ZMFD(:,:)    = 0.   
      ZHRSW(:,:)   = 0. 
      ZHRLW(:,:)   = 0. 
      ZDTDIAB(:,:) = 0. 
      ZTRSOD(:)    = 0. 
      ZT(:,:)      = 0.
      ZTHT(:,:)    = 0.    
      ZEMIT(:)     = 0.
      PFWROD (:)   = 0.
      PFWRO1 (:)   = 0.
      PFWMLT (:)   = 0.
      PFWG12 (:)   = 0.
      PFWEV  (:)   = 0.
      PFRSO(:,:)   = 0.
      PFRTH(:,:)   = 0.
      PQSAT(:,:)   = 0.

!    REMARK :

!    Prognostic variables of the surface scheme need to be initialised
!    to zero as long as the TL/AD versions are not available

      PTSAE1(:,:)  = 0.
      PWSAE1(:,:)  = 0.
      PWLE1(:)     = 0.
      PSNSE1(:)    = 0.

!     ------------------------------------------------------------------

!*              10.     END OF E.C.M.W.F. PHYSICS
!                      -------------------------


!*      10.2  SET TENDENCY OF SKIN TEMP. TO TEND. OF SURF.TEMP. OVER SEA
      DO JL=KIDIA,KFDIA
        IF(.NOT.LLLAND(JL)) THEN
          PTSAE1 (JL,1) = PTSAE1 (JL,1) + PTLE1 (JL)
          PTLE1 (JL)=0.
        ENDIF
      ENDDO

!*              10.1    UNIT CHANGES/SCALINGS
      DO JL=KIDIA,KFDIA
        PFWEV  (JL)=PFWEV  (JL)*1.E+03
        PWLE1  (JL)=PWLE1  (JL)*1.E+03
        PSNSE1 (JL)=PSNSE1 (JL)*1.E+03
        PFWROD (JL)=PFWROD (JL)*1.E+03
        PFWRO1 (JL)=PFWRO1 (JL)*1.E+03
        PFWMLT (JL)=PFWMLT (JL)*1.E+03
        PFWG12 (JL)=PFWG12 (JL)*1.E+03
        ZAZ0H  (JL)=ZAZ0H(JL) + PLZ0H(JL)/ZAZ0H55(JL)
        PLZ0H  (JL)=0.
        ZAZ0M  (JL)=ZAZ0M(JL) + PGZ0M(JL)*RG
        PGZ0M  (JL)=0.
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PWSAE1 (JL,JK)=(RDAW(JK)/RDAW(1))*PWSAE1  (JL,JK)*1.E+03
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*         8.      COMPUTATION OF NEW SURFACE VALUES
!                  ---------------------------------


      IF ( LESURF2) THEN

!*         8.1   CALL SRFMAIN

        CALL ABOR1 ('AD OF LAND SURFACE SCHEME NOT CODED')

      ELSE
        DO JL=KIDIA,KFDIA
          PFTG12 (JL)=0.
          PFWROD (JL)=0.
          PFWRO1 (JL)=0.
          PFWMLT (JL)=0.
          PFWG12 (JL)=0.
          PFWEV (JL)=0.
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         7.     ELIMINATION OF NEGATIVE SPECIFIC HUMIDITIES
!                 -------------------------------------------


      IF ( LEQNGT2 ) THEN

        CALL ABOR1 ('AD OF NEGATIVE HUMIDITIES NOT CODED')

      ELSE

!*         7.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFCQNG (JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------


!*         6.     LARGE SCALE WATER PHASE CHANGES
!                 -------------------------------


!*         6.1    CALL CONDAD

!*    SET UP INPUT FLUXES TO ZERO

      PFHPSL(:,:)=0.
      PFHPSN(:,:)=0.
      PFPLSL(:,:)=0.
      PFPLSN(:,:)=0.

      IF ( LECOND2 ) THEN

        CALL CONDAD
     &   ( KIDIA , KFDIA , KLON  , KTDIA , KLEV, LEZERO
     &   , TSPHY
     &   , PT5    , PQ5    , PRS15,   PRSF15
     &   , ZTENT55E, ZTENQ55E
     &   , PFHPSL5, PFHPSN5, PFPLSL5, PFPLSN5         
     &   , PT    , PQ    , PRS1,   PRSF1
     &   , PTENT,  PTENQ
     &   , PFHPSL, PFHPSN, PFPLSL, PFPLSN          )

      ENDIF
!     ------------------------------------------------------------------

!*         5.     CONVECTION PARAMETRIZATION
!                 --------------------------


      IF (LECUMF2) THEN

        IF (LECUBM2) THEN

!            CALL CUCALLJ
!     I     (  KIDIA   , KFDIA  , KLON   , KTDIA , KLEV
!     I     ,  KSTEP   , KSTART , LEZERO , LLLAND
!     R     ,  TSPHY
!     R     ,  PT5     , PQ5    , PU5    , PV5
!     R     ,  PVERVEL5, PDIFTQ5, PDIFTS5, PAPRS5
!     R     ,  PRSF15  , PRS15  , ZGEOM15
!     R     ,  ZTENT55D,ZTENQ55D,ZTENU55D,ZTENV55D, PACPR5
!     I     ,  ITOPC   , IBASC  , ITYPE
!     R     ,  PT      , PQ     , PU     , PV
!     R     ,  PVERVEL , PDIFTQ , PDIFTS , PAPRS
!     R     ,  PRSF1   , PRS1   , ZGEOM1
!     R     ,  PTENT   , PTENQ  , PTENU  , PTENV  , PACPR
!     R     ,  'ADJ'                                       )

        ELSE     

          CALL CUCALLNAD      
     &     (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &     ,  KSTEP,    KSTART,   LEZERO,   LLLAND
     &     ,  TSPHY
     &     ,  PT5,      PQ5,      PU5,      PV5
     &     ,  PVERVEL5, PDIFTQ5,  PDIFTS5,  PAPRS5 
     &     ,  PRSF15,   PRS15,    ZGEOM15,  ZGEOMH5
     &     ,  ZTENT55D, ZTENQ55D, ZTENU55D, ZTENV55D,PACPR5 
     &     ,  ITOPC,    IBASC,    ITYPE
     &     ,  ICBOT,    ICTOP,    IBOTSC,   LLCUM,   LLSC
     &     ,  ZLU5,     ZLUDE5,   ZMFU5,    ZMFD5
     &     ,  PDIFCQ5,  PDIFCS5,  PFHPCL5,  PFHPCN5
     &     ,  PFPLCL5,  PFPLCN5,  PSTRCU5,  PSTRCV5, PFCCQL5,PFCCQN5
     &     ,  PT,       PQ,       PU,       PV  
     &     ,  PVERVEL,  PDIFTQ,   PDIFTS,   PAPRS 
     &     ,  PRSF1,    PRS1,     ZGEOM1,   ZGEOMH
     &     ,  PTENT,    PTENQ,    PTENU,    PTENV,   PACPR
     &     ,  ZLU,      ZLUDE,    ZMFU,     ZMFD
     &     ,  PDIFCQ,   PDIFCS,   PFHPCL,   PFHPCN
     &     ,  PFPLCL,   PFPLCN,   PSTRCU,   PSTRCV,  PFCCQL ,PFCCQN)

        ENDIF

!*         5.2    SET CONVECTIVE CLOUD PARAMETERS FOR NEXT TIME-STEP
      ELSE

!*         5.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFCS (JL,JK)=0.
            PDIFCQ (JL,JK)=0.
            PFHPCL (JL,JK)=0.
            PFHPCN (JL,JK)=0.
            PFPLCL (JL,JK)=0.
            PFPLCN (JL,JK)=0.
            PSTRCU (JL,JK)=0.
            PSTRCV (JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF


!*         4.     GRAVITY WAVE DRAG PARAMETRIZATION
!                  ---------------------------------

!*         4.1     SETUP INPUT FLUXES TO ZERO.


      PUSTRG (:)=0.0
      PVSTRG (:)=0.0
      PVDISG (:)=0.0

      PSTRDU (:,:)=0.
      PSTRDV (:,:)=0.

      IF ( LEGWDG2 ) THEN

!*         4.2     CALL GWDAD

        CALL GWDRAGAD
     &   ( KIDIA    , KFDIA  , KLON  , KTDIA , KLEV
     &   , LEZERO
     &   , TSPHY    , KSTEP   , KSTART
     &   , PAPRS5   , PAPRSF5 , ZGEOM15, PT5    , PU5
     &   , PV5      , ZHSTD   , PGAMMA,  PTHETA , PSIG 
     &   , PAPRS    , PAPRSF  , ZGEOM1 , PT     , PU
     &   , PV
! OUTPUTS
     &   , PUSTRG5  , PVSTRG5 , PVDISG5 
     &   , ZTENV55C , ZTENU55C, ZTENT55C
     &   , PUSTRG   , PVSTRG  , PVDISG , PTENV  , PTENU  , PTENT
! FLUX OUTPUTS
     &   , PSTRDU5  , PSTRDV5                                
     &   , PSTRDU   , PSTRDV                                )

      ENDIF  

!     ------------------------------------------------------------------

!*         3.     VERTICAL EXCHANGE OF U,V,T,Q BY TURBULENCE
!                 ------------------------------------------


!*         3.1     SETUP INPUT FLUXES TO ZERO.

      DO JL=KIDIA,KFDIA
        PVDIS (JL)=0.
        PFTLHEV (JL)=0.
        PFTLHSB (JL)=0.
        PUCFL (JL)=0.
        PVCFL (JL)=0.
        PTCFL (JL)=0.
        PQCFL (JL)=0.
        PDCFL (JL)=0.
        PFWSB (JL)=0.
      ENDDO

      IF ( LEVDIF2 ) THEN

        CALL VDFMAINAD (KIDIA,KFDIA,KLON,KLEV,KLEVS,KSTEP
     &   ,  LLLAND,LLSICE,LEZERO
     &   ,  TSPHY
     &   ,  PU5   ,PV5   ,PT5    ,PQ5    ,PAPRS5  ,ZGEOM15
     &   ,  PTL5  ,PTSA5(1,1)    ,ZWSAM1M5
     &   ,  PVEG  ,PFRSO5(1,KLEV),PFRTH5(1,KLEV)  ,PEMIS5 
     &   ,  ZCVS5 ,ZCVW5 ,ZWLMX
     &   ,  PUSTR5 ,PVSTR5 ,PAHFS5 ,PEVAP5
! OUTPUT (TRAJECTORY)           
     &   ,  ZAZ0M55,ZAZ0H55, ZASQ55
! OUTPUT TENDENCIES (TRAJECTORY)           
     &   ,  ZTENT55B,ZTENQ55B,ZTENU55B,ZTENV55B ,ZTLE55
! OUTPUT FLUXES (TRAJECTORY)           
     &   ,  PDIFTS5,PDIFTQ5,PSTRTU5,PSTRTV5
! ========         
     &   ,  PU     ,PV     ,PT     ,PQ     ,PAPRS    ,ZGEOM1
     &   ,  PTL    ,PTSA(1,1)      ,ZWSAM1M
     &   ,  PFRSO (1,KLEV) ,PFRTH (1,KLEV)  
     &   ,  ZCVS   ,ZCVW   ,PUSTR  ,PVSTR ,PAHFS    ,PEVAP
! OUTPUT           
     &   ,  ZAZ0M , ZAZ0H  , PASQ   
! OUTPUT TENDENIES           
     &   ,  PTENT  ,PTENQ  ,PTENU   ,PTENV  ,PTLE1
! OUTPUT FLUXES
     &   ,  PDIFTS ,PDIFTQ ,PSTRTU ,PSTRTV
     &   )

      ELSE    
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFTQ (JL,JK)=0.
            PDIFTS (JL,JK)=0.
            PSTRTU (JL,JK)=0.
            PSTRTV (JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         2.     RADIATION TRANSFER
!                 ------------------


      IF ( LERADI2 ) THEN

!*         2.1  FULL RADIATION COMPUTATIONS
!*         2.5  RADIATIVE FLUXES AT EVERY TIME-STEP

        PFRSO(:,:) = 0.
        PFRTH(:,:) = 0.
        PTRSO(:,:) = 0.
        PFRSOD(:)  = 0.
        PFRTHD(:)  = 0.

        CALL RADHEATAD
     &   (  KIDIA   , KFDIA   , KLON    , KTDIA   , KLEV , LEZERO
     &   ,  PAPRS5  , PAPRSF5
     &   ,  PEMIS5  , PEMTD5  , PMU0
     &   ,  PQ5   
     &   , ZTENT55A , PT5     , PTRSO5  , ZTRSOD5 , PTL5 
     &   ,  PFRSO5  , PFRTH5  , PFRSOD5 , PFRTHD5  
     &   ,  PAPRS   , PAPRSF
     &   ,  PQ   
     &   ,  PTENT   , PT      , PTRSO   , ZTRSOD  , PTL 
     &   ,  PFRSO   , PFRTH   , PFRSOD  , PFRTHD )

!*         2.3 CLOUD
        IF (LEDCLD2) THEN
          CALL CLOUDAD ( KIDIA    , KFDIA , KLON   , KTDIA  , KLEV
     &     ,   IBASC    , ITOPC
     &     ,   PQ5      , PQSAT5, PT5    , PACPR5 
     &     ,   PVERVEL5
     &     ,   PNEB5    , PTCC5 , PQICE5 , PQLI5 
     &     ,   PQ       , PQSAT , PT     , PACPR
     &     ,   PVERVEL
     &     ,   PNEB     , PTCC  , PQICE  , PQLI    )
        ELSE
          PNEB  (:,:)=0.
          PQLI  (:,:)=0.
          PQICE (:,:)=0.
          PTCC  (:)  =0.
        ENDIF
        
        CALL SATURAD (KIDIA , KFDIA , KLON  , KTDIA , KLEV 
     &   , PAPRSF5, PT5    , PQSAT5 
     &   , PAPRSF , PT     , PQSAT  )
     
      ELSE
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PNEB (JL,JK)=0.
            PQLI (JL,JK)=0.
            PQICE (JL,JK)=0.
          ENDDO
        ENDDO
        DO JL=KIDIA,KFDIA
          PFRSOC (JL,0)=0.
          PFRTHC (JL,0)=0.
          PFRSOC (JL,1)=0.
          PFRTHC (JL,1)=0.
          PFRSOD (JL)=0.
          PFRTHD (JL)=0.
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFRSO (JL,JK)=0.
            PFRTH (JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF


!*         1.     INITIAL COMPUTATIONS.
!                 ---------------------


!*       1.6  SET SURFACE SOLAR TRANSMISSIVITY
      PEMTU (:,:) = 0.
      DO JL=KIDIA,KFDIA
        PEMTU (JL,KLEV  ) = PEMTU (JL,KLEV  ) + ZTRSOD (JL)
        ZTRSOD (JL) = 0.
      ENDDO

!*       1.5  SET FLUXES TO ZERO
      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          PDIFTQN (JL,JK) = 0.
          PDIFTQL (JL,JK) = 0.
          PFCQNNG (JL,JK) = 0.
          PFCQLNG (JL,JK) = 0.
          PFCSQN (JL,JK) = 0.
          PFCSQL (JL,JK) = 0.
          PFCCQL (JL,JK) = 0.
          PFCCQN (JL,JK) = 0.
        ENDDO
      ENDDO

!*       1.4  SET SURFACE TENDENCIES TO ZERO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PTSAE1 (JL,JK)=0.0
          PWSAE1 (JL,JK)=0.0
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        PTLE1 (JL)=0.0
        PWLE1 (JL)=0.0
        PSNSE1 (JL)=0.0
      ENDDO

!*      1.3   GLOBAL AUXILLIARY VARIABLES

      DO JL=KIDIA,KFDIA
        ZCVS (JL)   = 0.
        ZCVW (JL)   = 0.
      ENDDO
      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          PAPHI (JL,JK) = PAPHI (JL,JK) + ZGEOMH (JL,JK)
          ZGEOMH (JL,JK)=0.
        ENDDO
      ENDDO
      DO JK=KLEV,1,-1
        DO JL=KIDIA,KFDIA
          PAPHIF (JL,JK) = PAPHIF (JL,JK) + ZGEOM1 (JL,JK)
          ZGEOM1 (JL,JK) = 0.  
        ENDDO
      ENDDO

!*       1.2   CHANGE UNITS/SCALINGS
      DO JL=KIDIA,KFDIA
        PWL  (JL) = PWL  (JL) + ZWLM1M (JL)*1.E-3
        ZWLM1M (JL) = 0.
        PSNS (JL) = PSNS (JL) + ZSNM1M (JL)*1.E-3
        ZSNM1M (JL) = 0.
        PLZ0H(JL) = PLZ0H(JL) + ZAZ0H (JL)*EXP(ZLZ0H55(JL))
        ZAZ0H (JL)  = 0.
        PGZ0M (JL) = PGZ0M (JL) + ZAZ0M (JL)/RG
        ZAZ0M (JL)  = 0.
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PWSA (JL,JK) = PWSA (JL,JK) +
     &     (RDAW(1)/RDAW(JK))*ZWSAM1M (JL,JK)*1.E-3
          ZWSAM1M (JL,JK)=0.
        ENDDO
      ENDDO


!*       1.1   FIRST TIME-STEP
      IF (KSTEP.EQ.KSTART) THEN
        DO JL=KIDIA,KFDIA
          PACPR (JL)=0.

          PGZ0M (JL)=0.
          PLZ0H (JL)=0.
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CALLPARAD
