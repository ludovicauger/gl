     PROGRAM ACADFA2D
#ifdef ALADIN
!
!    #include "tsmbkind.h"
!-----------------------------------------------------------------------------------
!
!     NAMELIST PARAMETERS TO BE POSSIBLY MODIFIED:
!     ============================================
!
!     LIZOT   	 if T then reference atmosphere of experiment
!               	 izothermal with temperature RT00: in this
!                        case RT00 is redefined from Brunt-Vaisala
!                        frequency
!                if F then RT00 is valid at the plane surface (0 m)
!               	 vertical change of the temperature is
!               	 with Br.Vaisala frq
!     LDENS      if T then pressure is recomputed from temperature
!                        and density
!                if F then density is given by T and p
!     LGEOST     if T then geostrophic balance ensured
!                if F then there is nothing special done to get
!                        the geostrophic balance
!     RX0        Index of X point fixing the reference vertical column
!     RY0        Index of Y point fixing the reference vertical column
!     LSIGMA     if T then purely sigma system is use glkind, only: jpim,jprb
!     LSIGMA     if T then purely sigma system is used
!                if F then normal hybrid system is used
!     LCETA      if T then coeff A and B are calculated
!                if F then they are read from namelist
!     NFLEVG   	 Number of levels 
!     NMSMAX  	 Truncation in X direction (corresponding to NDLON)
!     NSMAX  	 Truncation in Y direction (corresponding to NDGLG)
!     ELX     	 X- Domain width
!     ELY     	 Y- Domain width
!     LMPHYS  	 .T./.F. : Prepare file to run with physics
!     LREASUR 	 .T./.F. : Prepare file to run with ISBA
!     LNHDYN 	 .T./.F. : non hydrostatic fields
!     RAGNESI 	 hight of obstacle (in meters)
!     RWIDTH  	 half width of obstacle (in meters)
!     ZPOSITION  position of maximum height of obstacle u
!                	(in meters from the left edge of the domain)
!     RBRVAF 	 brunt vaisala freqency 
!     RCORI      Coriolis parameter for the f-plane cases
!     RT00 	 surface reference temperature for case of temperature
!                profil
!     RSP00 	 surface reference pressure
!     RU00 	 reference zonal wind
!     RV00  	 reference meridional wind
!     RQ00 	 reference humidity
!     RPD00 	 reference pressure departure
!     RVD00  	 reference vertical divergence
!     NDLON, NDGLG : number of longitudes, latitudes of the domain (C+I+E)
!     NDLUXG,NDGUXG: number of longitudes, latitudes of the domain (C+I)
!     NBZONL,NBZONG: number of longitudes, latitudes for relaxation zone
!     LMAP         : .F. means no mapping of the Earth is done.
!     LROROG       : read the orography from a file (on C + I) zone
!     LRORFA       : read the orography from a FA file (everywhere) 
!     LKROKP1      : the pressure thickness of the first top layer is
!                    fixed to the value of RKROKP1
!     RKROKP1      : the fixed delta p_1
!     LTROPO       : T if a tropopause is introduced
!     RZTROPO      : height of the tropopause in meters
!     ------------------------------------------------------------------
!
!     CHARACTERISTICS THE ALADIN GEOMETRY : 
!     ============================================
!
!     IROTEQ       : Rotation parameter
!     ZLONR, ZLATR : longitude, latitude of reference point of rotation
!     ZBETA        : Angle of rotation
!     ISOTRP       : Isotropy parameter
!     ZLON1, ZLAT1 : longitude, latitude of South-West corner
!     ZLON2, ZLAT2 : longitude, latitude of North-East corner
!     ZRPK         : Projection parameter
!     IGIV0        : Reference point for projection parameter
!     ZLON0, ZLAT0 : longitude, latitude of reference point of projection
!
!     The next variables should not be needed in namelist : 
!
!     NDLUNG,NDGUNG: start index for longitudes, latitudes of the domain (C+I)
!     INART        : Number of articles for FA file
!     VALH, VBH  : Vertical functions *A* and *B*
!     EXWN, EYWN   : Wave numbers in x, y
!
!     Additional variables for the file auto-documentation :
!
!     NDOM         : written domain parameter
!     ISUBTR       : unpacked subtruncation
!     CLMCA        : frame name
!
!     Constants : 
!
!     PI : Pi     
!     RG  : g
!     ZRTD: 180./Pi
!
!     EDELX, EDELY   : grid size
!
!     Miscellaneous tunable variables : 
!
!     CLFILEOUT      : Output file name
!
!
!     Logical unit numbers :       
!
!     NULNAM       : Namelist unit number
!     IULIN        : Input data file unit number
!     IULOUT       : Output file unit number
!
!

      USE glkind, ONLY: jpim,jprb
      USE YOMCST, ONLY : RG, RPI, RCPD, RD, RCVD, RKAPPA
      USE YOMCT0, ONLY : LELAM,NCONF,NPROC,LOUTPUT,LWRTCFOU,NPRTRV
      USE YOMSTA, ONLY : RDTDZ1
      USE YOMINI, ONLY : NEINI
      USE YOMDIM, ONLY : NDGLL, NDGLG, NDGSUR, NDGSAG, NDGENG,NRLEVX,&
                        &NDGUNG, NDGUXG, NDLON, NDLUNG, NDLUXG,&
                        &NDLSUR, NFLEVG, NSMAX, NMSMAX, NSEFRE,&
                        &NSPEC2, NSPEC2G, NSPECG, NDSUR1, NDLSM, NPROMA
      USE YEMDIM   , ONLY : NSECPLG , NSECPL, NDGLSUR, NBZONL, NBZONG, NFTM
      USE YOMGEM   , ONLY : NGPTOTG
      USE YOMLAP   , ONLY : NSPINDX
      USE YEMGEO   , ONLY : EDELX, EDELY, ELX, ELY, EXWN, EYWN, LMAP
      USE YOMPHY   , ONLY : LMPHYS, LREASUR
      USE YOMLUN   , ONLY : NULOUT, NULNAM
      USE YOMVV1   , ONLY : VVP00    ,DVALH    ,DVBH
   
      USE YOMMP, ONLY : NUMLL 

      USE SUFFT_MOD 
      USE SUEFFT_MOD 

!
      IMPLICIT NONE
!   
INTEGER(KIND=JPIM) :: JPLL,ISTART,IEND, ILON0, ILAT0, NEPONBT, IPROMA
INTEGER(KIND=JPIM) :: IULIN, IULOUT, IULORO,ILEVPP, IPRUSED, IREST
!
!     LOCAL INTEGER(KIND=jpim) SCALARS
!
INTEGER(KIND=JPIM) :: JM, JN, IKN, IFAX, JGL, JLON, JLEV, IROF, ILSUR1, JS                       
INTEGER(KIND=JPIM) :: IDGLSUR, IFRKUK,KULNAM

REAL(KIND=JPRB) ::    EDELZ,ZCORX,ZCORY,RX0,RY0,RKROKP1,ZZGG, ZNPL, ZNPJ
REAL(KIND=JPRB) ::    ZKROKT, ZCP0, ZCP1, ZCP2, ZCP3
REAL(KIND=JPRB) ::    RZTROPO, ZPHITR, ZTTROPO, ZPTROPO, ZCONST1, ZARG1
REAL(KIND=JPRB) ::    ZKY,ZKYD,ZKYD2,ZKYD3,ZKYD4,ZKYD5,RWIDTH2
!
!     Vertical coordinate variable for flat terrain
!
      REAL(KIND=JPRB), ALLOCATABLE :: VALH(:), VBH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSIG(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRAT(:)
      REAL(KIND=JPRB), ALLOCATABLE :: VDELB(:), VC(:)

!
!     Auxiliary variable for spectral computation
!
      INTEGER(KIND=JPIM) :: IKNTMP(0:500),IKMTMP(0:500)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOUT(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC_OUT(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZREAL(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZFFT(:)
!
!     64 Bit Convertion for fa routines
!
      INTEGER(KIND=JPIM) :: IREP, IUFD, IBARI,INIMES
      INTEGER(KIND=JPIM) :: NDATE(11)
      INTEGER(KIND=JPIM) :: IBARP
      INTEGER(KIND=JPIM) :: INGRIB,INBPDG,INBCSP, ISTRON
      INTEGER(KIND=JPIM) :: IPUILA, NDMOPL, INGRIG
      LOGICAL LLNOMM, LLERFA, LLIMST
      LOGICAL LLCOSP, LLOUT
      LOGICAL LLGARD,LDMRT

!
!     Orography (fitted and unfitted)
!     fitted is one time spectral transformed
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROG_UNFIT(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZREV(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROG2     (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROG1     (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROG_XY   (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDER1      (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDER2      (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDER3      (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDER4      (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPOROG    (:)
! 
! 3D DYNAMICS
!
!     Temperatures 
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZT1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZT2    (:,:,:)
!
!     Winds          
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZU1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZU2    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV2    (:,:,:)
!
!     Humidities     
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZQ1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZQ2    (:,:,:)
!
!     Non hydrostatism
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZPD1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVD1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPD2    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVD2    (:,:,:)
! 
! 2D DYNAMICS
!
!     surface pressures
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZPS1 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPS2 (:,:)
!
!     Obstacle characteristics
!      
      REAL(KIND=JPRB) :: RAGNESI, ZPOSITION, RWIDTH
!
!     Background variable
!
      REAL(KIND=JPRB) ::    RT00, RSP00, RHO0, VP00
      REAL(KIND=JPRB) ::    RU00, RV00, RQ00, RPD00
      REAL(KIND=JPRB) ::    RVD00
      REAL(KIND=JPRB) ::    RCORI
!
!     Working fields to set the vertical coordinate
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZHETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTETAF(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPETAF(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTHETA(:)
      REAL(KIND=JPRB) :: ZDELF,ZDLOGP,ZLNY0,ZLNY,ZYYY,ZKUKU,ZDELX,ZDELY,ZARG
      REAL(KIND=JPRB) :: ZTILD
!
!     Variable segments for APACHE         
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZTA1 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTA2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDUM1 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDUM2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZUA1 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZUA2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVA1  (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVA2  (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZQA1  (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZQA2  (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPDA1(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPDA2(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVDA1(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVDA2(:,:)

! variable IPROMA,NFLEVG segments to construct the vertical profiles 

      REAL(KIND=JPRB), ALLOCATABLE :: ZPREH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPREF(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTTEH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSSEH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDELP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRDELP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZLNPR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZALPH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRTGR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRPRE(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRPP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPHI(:,:)
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZTS1    (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTS2    (:,:)
!
      LOGICAL LDNIVP,LDPDEP,LDWHALF,LDWFULL
      LOGICAL LDHUM ,LDWAT ,LDICE  ,LDCFR
      LOGICAL LDOBS ,LDSPCH,LDNEIG1,LDNEIG2
!
!      Names of articles
!
       CHARACTER CLMCA*16,CLFILEOUT*40,CLMCO*16
       REAL(KIND=jprb)      RBRVAF
       LOGICAL   LNHDYN, LIZOT, LPRECOORD, LAPACHE, LROROG
       LOGICAL   LDENS, LGEOST, LRORFA, LSIGMA, LCETA, LKROKP1, LTROPO                            
!
!      Namelist definition
!
       NAMELIST/NAMEL/ NDLON,NDGLG,NDLUXG,NDGUXG,NSMAX,NMSMAX,&
      &NFLEVG, ELX , ELY ,NBZONL ,NBZONG ,CLFILEOUT, LMPHYS ,&
      &LREASUR, LNHDYN, LMAP, RAGNESI, ZPOSITION, RWIDTH,&
      &RT00, RSP00, RU00, RV00, RQ00, RPD00,RCORI,EDELZ,&
      &RVD00,LIZOT,RBRVAF,LPRECOORD,LAPACHE,NEPONBT,LROROG,&
      &LDENS,LGEOST,RHO0,VP00,LRORFA,LSIGMA,LCETA, RX0, RY0,&
      &LKROKP1,RKROKP1,LTROPO,RZTROPO
!
#include "namvv1.h"
!
!     Auxiliary variavble
!
       REAL(KIND=JPRB) ::     ZRTD, ZEPS, ZRPK, ZRHO
       REAL(KIND=JPRB) ::     ZCONST,ZTISO,ZBBETA,ZKN,ZKX,ZALPHA
       REAL(KIND=JPRB) ::     ZTOPPRES, ZP00, ZTOP
       REAL(KIND=JPRB) ::     ZCOEFK  , ZCOEFQ, PDPBLC, PV00
       REAL(KIND=JPRB) ::     PDTDZSG , ZKROKP
       INTEGER(KIND=JPIM) ::  IROTEQ, ISOTRP, IGIV0, NDOM, ISUBTR
       INTEGER(KIND=JPIM) ::  INART, IR,IL,IK,I,J,ISFLAM
       INTEGER(KIND=JPIM) ::  IFIRST, ISIGTOP, NITER, ITER
       INTEGER(KIND=JPIM) ::  KOPLEV, IFACTM, INDX
       INTEGER(KIND=JPIM) ::  ISHIFT,ISHIFT2,NDIMW
       REAL(KIND=JPRB) ::     ZBETA, ZLON0, ZLAT0, ZLON1, ZLAT1
       REAL(KIND=JPRB) ::     ZLON2, ZLAT2, ZLONC, ZLATC

REAL(KIND=JPRB), ALLOCATABLE :: ZRMOUT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: OROGM(:)
REAL(KIND=JPRB), ALLOCATABLE :: OROGM2(:)
REAL(KIND=JPRB), ALLOCATABLE :: OROGM3(:)
REAL(KIND=JPRB), ALLOCATABLE :: OROGM4(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZRMIN2(:,:,:)
      
INTERFACE
#include "einv_trans.h"
#include "edir_trans.h"
END INTERFACE
!
!          0.   SET UP INTERNAL CONSTANTS
!               -------------------------
      NULNAM=5
      NULOUT=6
      IULIN =11 
      IULOUT=12
      IULORO=33
      JPLL=1
      IFRKUK=20
      LELAM=.TRUE.
      LOUTPUT=.TRUE.
      LWRTCFOU=.FALSE.
      NEINI=0
      NCONF=1
      NPROC=1
!
!          1.  SET UP DEFAULT VALUES FOR THE VALUES FROM NAMELIST
!               --------------------------------------------------------
      KULNAM = 4
      LIZOT=.TRUE.
      LPRECOORD = .FALSE.
      LKROKP1   = .FALSE.
      LAPACHE   = .FALSE.
      LTROPO    = .FALSE.
      LMAP=.FALSE.
      LMPHYS=.TRUE.
      LREASUR=.TRUE.
      LNHDYN=.FALSE.
      LCETA=.TRUE.
      NDLON=1
      NDLUXG=1
      NDGLG=64
      NDGUXG=64
      RX0  =1._jprb
      RY0  =32.5_jprb
      NSMAX=21
      NMSMAX=0
      NBZONL=0
      NBZONG=4
      NFLEVG=100
      ELX=100._jprb
      ELY=6400._jprb
      CLFILEOUT='aladin.file'
      ZPOSITION = 3200._jprb
      RAGNESI = 1._jprb
      RWIDTH  = 500._jprb
      EDELZ=100._jprb
      NEPONBT=9
      RKROKP1=150._jprb
      LROROG=.FALSE.
      LRORFA=.FALSE.
      LDENS=.FALSE.
      LGEOST=.FALSE.
      LSIGMA=.FALSE.

      RZTROPO= 12000._jprb
      RT00 = 239.0_jprb
      RBRVAF = 0.02_jprb
      RSP00 = 101325._jprb
      VP00 = 101325._jprb
      RU00 = 0._jprb
      RV00 = 8.0_jprb
      RQ00 = 0._jprb
      RHO0 = 1.0_jprb
      RPD00 = 0.0_jprb
      RVD00 = 0.0_jprb
      RCORI=0.0_jprb
!
!          2.   READ THE NAMELIST
!               -----------------
      OPEN(NULNAM,FILE='fort.4',STATUS='OLD')
      REWIND(NULNAM)
      READ(NULNAM,NAMEL)
      IF (LROROG.AND.LRORFA) THEN
        WRITE(*,*) 'Bad options to read the orography'
        CALL ABOR1
      ENDIF
      IF (LKROKP1.AND..NOT.LPRECOORD) THEN
        WRITE(*,*) 'Bad options to set the top delta p'
        CALL ABOR1
      ENDIF

      CALL SUMPINI(KULNAM)
      CALL TERMO_SETUP(LNHDYN,NFLEVG)
      NPROMA=NDLUXG
      NRLEVX=100000
      CALL SUMP0(NULOUT,NULNAM)
!
!          3.   CONSTANTS 
!               -----------------
!
      ZRTD=180._jprb/RPI
      ZEPS=1.E-10_jprb

      IF(LIZOT)THEN
         RT00= RG*RG/(RCPD*RBRVAF*RBRVAF)
      ENDIF
      IF(LDENS)THEN
         RSP00=RHO0*RD*RT00
      ELSE
         RHO0 = RSP00/(RD*RT00)
      ENDIF
      WRITE(*,*) 'surface density RHO0 = ',RHO0
      WRITE(*,*) 'surface pressure RSP00 = ',RSP00

      LLGARD=.FALSE.
      LDMRT =.FALSE.
!      
!     Not tunable aladin variables => "arbitrary" values :
!
      NDLUNG=1
      NDGUNG=1
      NDGLL=NDGLG
      NDGSAG=1
      NDGENG=NDGLG
      NDGSUR=0
      NDSUR1=3 - MOD(NDLON,2)
      NDLSUR=MAX(NDLON,2*NMSMAX+1)+NDSUR1
      NDLSM=NDLSUR-1
      WRITE(*,*) 'NDLSUR = ',NDLSUR,'NDLSM = ',NDLSM
      IDGLSUR=MAX(NDGLG,2*NSMAX+1)
      NDGLSUR=IDGLSUR+3-MOD(IDGLSUR,2)
      WRITE(*,*) 'NDGLSUR =',NDGLSUR
!
      CLMCA='CADRE.STANDARD.E'
      CLMCO='KUKU'
      IROTEQ=0
      ISOTRP=1
      IGIV0 =0
      ZRPK  =1._jprb
      EXWN=2.0_jprb * RPI/ELX
      EYWN=2.0_jprb * RPI/ELY

!          2.3   Control the namelist variables

      WRITE(*,NAMEL)
!
      EDELX=ELX/FLOAT(NDLON)
      EDELY=ELY/FLOAT(NDGLG)
!
  NSEFRE=0

  CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)
  DO JM=0,NMSMAX
    IKN=IKNTMP(JM)
    NSEFRE=NSEFRE+4*(IKN+1)
  ENDDO
  NFTM=2*NMSMAX+2
  NSPECG =NSEFRE/2
  NSPEC2G=NSEFRE
  NSECPL=NSEFRE/4
  NSECPLG=NSECPL
  WRITE(*,*) 'NSPEC2G = ',NSPEC2G

!
!          2.4   Definition of other variables 

! rest of basic dimensions
      CALL SUALLO
      CALL ACADDIM
! transform package
      CALL SUETRANS
        WRITE(*,*) ' acadfa: za suetrans'
! memory distribution
!      CALL SUDIM2
      IPRUSED=MIN(NFLEVG+1,NPRTRV)
      ILEVPP=NFLEVG/NPRTRV
      IREST=NFLEVG-ILEVPP*NPRTRV

      DO JM=1,NPRTRV
       IF(JM <= IREST) THEN
        NUMLL(JM)=ILEVPP+1
       ELSE
        NUMLL(JM)=ILEVPP
      ENDIF
      ENDDO
      NUMLL(IPRUSED+1:NPRTRV+1)=0

      CALL SUEMP
        WRITE(*,*) ' acadfa: za suemp'
!
!
!  3.   SET UP NAMELIST-DEDUCTIBLE VARIABLES
!  -----------------------------------------
      NDOM=1 
!     ISUBTR=10
      ISUBTR=0
      INART= 6*NFLEVG+1
!
!  4.   ALLOCATE ARRAYS NEEDED FOR PROFILE COMPUTATION 
!  ---------------------------------------------------
!
!
! set IPROMA
      IPROMA = NDLUXG
      WRITE(6,*)'IPROMA',IPROMA,NDLUXG
!
      ALLOCATE(ZSIG (     0:NFLEVG)) 
      ALLOCATE(ZRAT (     0:NFLEVG)) 
      ALLOCATE(VALH (     0:NFLEVG)) 
      ALLOCATE(VBH  (     0:NFLEVG))
      ALLOCATE(VDELB(       NFLEVG))
      ALLOCATE(VC   (       NFLEVG))
      ALLOCATE(ZDELP(IPROMA,NFLEVG))
      ALLOCATE(ZPREH(IPROMA,0:NFLEVG))
      ALLOCATE(ZPREF(IPROMA,1:NFLEVG))
      ALLOCATE(ZTTEH(IPROMA,0:NFLEVG))
      ALLOCATE(ZSSEH(IPROMA,0:NFLEVG))
      ALLOCATE(ZRDELP(IPROMA,NFLEVG))
      ALLOCATE(ZLNPR(IPROMA,NFLEVG))
      ALLOCATE(ZALPH(IPROMA,NFLEVG))
      ALLOCATE(ZRTGR(IPROMA,NFLEVG))
      ALLOCATE(ZRPRE(IPROMA,NFLEVG))
      ALLOCATE(ZRPP(IPROMA,NFLEVG))
      ALLOCATE(ZRR (IPROMA,NFLEVG))
      ALLOCATE(ZPHI(IPROMA,0:NFLEVG))
!
!
!---------------------------------------------------------------------------------
! 2. Computing zonal limit wavenumbers along meridional wavenumbers
!---------------------------------------------------------------------------------
!             
! 2.1 fft setup
      WRITE(*,*) 'setup fft'
      CALL SUFFT
      CALL SUEFFT
      CALL ACADLAP

!
!---------------------------------------------------------------------------------
! * orography
!---------------------------------------------------------------------------------

       ALLOCATE (ZOROG_UNFIT(NGPTOTG))
       ALLOCATE (ZREV(NGPTOTG))
       ALLOCATE (ZOROG_XY(NDLUXG,NDGUXG))
       ALLOCATE (ZDER1(NDLUXG,NDGUXG))
       ALLOCATE (ZDER2(NDLUXG,NDGUXG))
       ALLOCATE (ZDER3(NDLUXG,NDGUXG))
       ALLOCATE (ZDER4(NDLUXG,NDGUXG))
       ALLOCATE(ZOROG1(NDLON,NDGLG))
       ALLOCATE (ZRMOUT(NGPTOTG,3,1))
       ALLOCATE (ZRMIN2(NGPTOTG,1,1))
       ZOROG_XY(:,:)=0.0_jprb
       ZOROG1(:,:)=0.0_jprb
       IF(LROROG) THEN
         OPEN(IULORO,FILE='wasa_orog',STATUS='OLD')
!        ILON0=29
!        ILAT0=29
!        DO JGL = 1,172
!          DO JLON= 1,172
!            READ(IULORO,333) ZOROG_XY(JLON+ILON0,JGL)
!          ENDDO
!        ENDDO
         DO JGL =1,NDGUXG
             READ (IULORO,334) ZOROG_XY(1:NDLUXG,JGL)
         ENDDO
         CLOSE(IULORO)
 333   FORMAT(F10.6)
 334   FORMAT(10F6.0)
       ELSEIF(LRORFA) THEN
         WRITE(*,*) 'Orography read from a fa file'
         INIMES =1
         IBARI = 0
! open file
         CALL FAITOU (IREP,IULORO,.TRUE.,'wasa_orog_fa','OLD',&
     &   .TRUE.,.TRUE.,INIMES,1,IBARI,CLMCO)
!
         CALL FACILE (IREP,IULORO,'SURF',1,'GEOPOTENTIEL'&
     &            ,ZOROG1,.FALSE.)
         CALL FAIRME(IREP,IULORO,'UNKNOWN')
       ELSE
         DO JLON = 1,NDLUXG
           DO JGL=1,NDGUXG
             ZKN = FLOAT(JGL-1)*EDELY - ZPOSITION
             ZKX = (ZKN/RWIDTH)**2
             ZOROG_XY(JLON,JGL)= RAGNESI/(1._jprb+ZKX) 
           ENDDO
         ENDDO
       ENDIF
!
!
! * interface to 1D array of NGPTOTG and biper                                     
!
ZOROG_UNFIT(:)=0.0_jprb
IF(LRORFA) THEN
  IROF=0
  ILSUR1=0
  DO JGL=1,NDGLG
    DO JLON=1,NDLON
      IROF=IROF+1
      ZOROG_UNFIT(IROF)=ZOROG1(JLON,JGL)
    ENDDO
    IROF=IROF+ILSUR1
  ENDDO
ELSE
  IROF=0
  ILSUR1=0
    WRITE(*,*) 'OROG prior to spectral fit'
 DO JGL=1,NDGUXG
   DO JLON=1,NDLUXG
    WRITE(*,*) JLON, JGL, ZOROG_XY(JLON,JGL)
   ENDDO
 ENDDO
  DO JGL=1,NDGUXG
    DO JLON=1,NDLUXG
      IROF=IROF+1
      ZOROG_UNFIT(IROF)=ZOROG_XY(JLON,JGL)
    ENDDO
    IROF=IROF+ILSUR1+(NDLON-NDLUXG)
  ENDDO
  CALL ETIBIHIE(NDLON,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,&
          &ZOROG_UNFIT,.TRUE.,.TRUE.,NULOUT)
    WRITE(*,*) 'BIPER OROG'
 IROF=1
 DO JGL=1,NDGLG
   DO JLON=1,NDLON
    WRITE(*,*) JLON, JGL, ZOROG_UNFIT(IROF)
   ENDDO
   IROF=IROF+1
 ENDDO
!   multiply by g:
!
ZOROG_UNFIT(:) = ZOROG_UNFIT(:)*RG
ENDIF
!
! * make your orography consistant with one spectral projection and back
!
        ALLOCATE(ZSPEC(NSEFRE))
        ALLOCATE(ZSPEC_OUT(NSEFRE))
        ALLOCATE(ZSPOROG(NSEFRE))
        ALLOCATE(ZREAL(KIND=jprb)(NGPTOTG))
        ALLOCATE(ZOROG2(NDLON,NDGLG))
 
        ZREAL(KIND=jprb)(:) = ZOROG_UNFIT(:)

CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
        ZSPOROG(:)=ZSPEC(:)
CALL ESPEREE(1,1,ZSPEC,ZREAL(KIND=jprb))


IROF=0
ILSUR1=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZOROG2(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+ILSUR1
ENDDO
ZOROG2(:,:) = ZOROG2(:,:)/RG
OPEN(9,FILE='orog_fit',STATUS='NEW')
DO JGL=1,NDGUXG
  WRITE(9,334) ZOROG2(1:NDLUXG,JGL)
ENDDO
CLOSE(9)
ZOROG2(:,:) = ZOROG2(:,:)*RG
!---------------------------------------------------------------------------------
! * reference orography into which variable are calculated
! * this is introduced for the case that variables are calculated for MSL
! * and then adjusted with APACHE
!---------------------------------------------------------------------------------
           IF(LAPACHE)THEN
              WRITE(*,*) 'Not yet ready for apache'
              CALL ABOR1
           ELSE
              ZOROG1(:,:) = ZOROG2(:,:)
           ENDIF

!---------------------------------------------------------------------------------
! * SETUP THE VERTICAL COORDINATE ETA
!---------------------------------------------------------------------------------
!
IF(LCETA) THEN
! * HALF LEVEL GEOPOTENTIAL (quasi delta_z equidistant)
!      
       ALLOCATE (ZHETAH(0:NFLEVG))
       ZHETAH(NFLEVG) = 0._jprb
       DO IL=NFLEVG-1,0,-1
          ZHETAH(IL) =  ZHETAH(IL+1) + EDELZ*RG
       ENDDO
!
! * HALF LEVEL PRESSURES and approximative half-level temperatures
!
      ALLOCATE (ZTETAH(0:NFLEVG))
      ALLOCATE (ZTETAF(NFLEVG))
      ALLOCATE (ZPETAF(NFLEVG))
      ALLOCATE (ZTHETA(0:NFLEVG))
      ALLOCATE (ZPETAH(0:NFLEVG))
      IF(.NOT.LIZOT) THEN
       ZCONST =  (RBRVAF*RBRVAF)/(RG*RG)
       ZLNY0  = ZCONST*RCPD*RT00 - 1._jprb
       ZTETAH(NFLEVG) = RT00
       ZPETAH(NFLEVG) = RSP00
       ZPETAH(0) = 0._jprb
       IF(LTROPO) THEN
          ZPHITR = RG * RZTROPO
          ZTTROPO= (1.0_jprb + ZLNY0 * EXP(ZCONST*ZPHITR))/(ZCONST*RCPD)
          ZPTROPO= RSP00*((ZTTROPO/RT00)*EXP(-ZCONST*ZPHITR))**(RCPD/RD)
          WRITE(6,*) 'value ZPTROPO = ',ZPTROPO
          WRITE(6,*) 'value ZTTROPO = ',ZTTROPO
       ENDIF
       DO JLEV = NFLEVG,1,-1
         ZDELF = EDELZ*RG*(NFLEVG-JLEV+1)
         ZLNY  = ZLNY0 * EXP(ZCONST * ZDELF)
         ZTETAH(JLEV-1) = (ZLNY + 1._jprb)/(ZCONST*RCPD)
       ENDDO
       ZDELF = EDELZ*RG
       ZCONST1=ZCONST
       DO JLEV = NFLEVG,2,-1
         IF(LTROPO) THEN
           IF(ZTETAH(JLEV-1) < ZTTROPO) THEN
             ZCONST1=ZCONST + (1.0_jprb/(RCPD*ZTTROPO) - ZCONST)* (ZTTROPO - &
                    & ZTETAH(JLEV-1))/(ZTETAH(JLEV) - ZTETAH(JLEV-1))
             ZTETAH(JLEV-1) = ZTTROPO
           ENDIF
         ENDIF
         ZDLOGP= (LOG(ZTETAH(JLEV-1)/ZTETAH(JLEV)) - ZCONST1*ZDELF)*RCPD/RD
         ZPETAH(JLEV-1) =  EXP(ZDLOGP)*ZPETAH(JLEV)
       ENDDO
      ELSE
       ZTETAH(:) = RT00
       ZPETAH(NFLEVG) = RSP00
       ZPETAH(0) = 0._jprb
       ZDELF = EDELZ*RG
       DO JLEV = NFLEVG,2,-1
         ZDLOGP= - ZDELF /(RD*RT00)
         ZPETAH(JLEV-1) =  EXP(ZDLOGP)*ZPETAH(JLEV)
       ENDDO
      ENDIF
       DO JLEV = 1,NFLEVG
         ZTHETA(JLEV)=ZTETAH(JLEV)*(ZPETAH(NFLEVG)/ZPETAH(JLEV))**RKAPPA
       ENDDO
         ZKUKU=RBRVAF*RBRVAF*EDELZ/RG
         WRITE(*,*) 'PRESCRIBED LAPSE RATE = ',ZKUKU
       DO JLEV=2,NFLEVG
         ZYYY= LOG(ZTHETA(JLEV-1)/ZTHETA(JLEV))
         WRITE(*,*) 'JLEV = ',JLEV,' verif: GRAD LOG THETA = ',ZYYY
       ENDDO
       WRITE(*,*) 'half-level temperatures heights and pressures'
       DO JLEV = NFLEVG,0,-1
        ZZGG   = ZHETAH(JLEV)/RG
        WRITE(*,*) 'JLEV = ',JLEV,' VYSKA  v metrech = ',ZZGG
        WRITE(*,*) ' TEMPERATURE = ',ZTETAH(JLEV),' PRESSURE = ',ZPETAH(JLEV)
       ENDDO
       WRITE(*,*) 'half-level potential temperatures'
       DO JLEV=1,NFLEVG
        WRITE(*,*) 'JLEV = ',JLEV,' THETA = ',ZTHETA(JLEV)
       ENDDO
!
! * calculate A and B coefficients
!
!
      VALH(0)=0.0_jprb
      VBH (0) =0.0_jprb

      VALH(NFLEVG) = 0.0_jprb
      VALH(NFLEVG-1) = 0.0_jprb
      VBH (NFLEVG) = 1.0_jprb

      ZRAT(NFLEVG)  = 1.0_jprb
      ZRAT(NFLEVG-1)= 1.0_jprb
      ZRAT(1)       = 0.0_jprb
      ZRAT(0)       = 0.0_jprb
      IF(LPRECOORD) THEN
        ZPETAH(0)   = 0._jprb
        DO JLEV = 0,NEPONBT
          VBH(JLEV) = 0._jprb
          ZRAT(JLEV)= 0._jprb
        ENDDO
        IF(LKROKP1) THEN
          IF(ZPETAH(NEPONBT) <= RKROKP1) THEN
            WRITE(*,*) 'bad value of RKROKP1 : '
            WRITE(*,*) 'RKROKP1 = ',RKROKP1
            WRITE(*,*) 'pressure at first p-level = ',ZPETAH(NEPONBT)
            CALL ABOR1
          ENDIF
          ZPETAH(1) = RKROKP1
          VALH(1)   = RKROKP1
          ZNPL      = FLOAT(NEPONBT)
          ZKROKT  = (ZPETAH(NEPONBT+1)-ZPETAH(NEPONBT))
          DO JLEV = 2,NEPONBT-1
            ZNPJ  = FLOAT(JLEV)
            ZCP0  = ZNPJ*(ZNPJ- 1.0_jprb)/ZNPL
            ZCP1  = (ZNPJ- 2.0_jprb*ZNPL)/(ZNPL - 1.0_jprb)
            ZCP2  = (ZNPJ- ZNPL)/(ZNPL + 1.0_jprb)
            ZCP3  = (3._jprb*ZNPL + 1.0_jprb - 2.0_jprb *ZNPJ)/(ZNPL*ZNPL - 1.0_jprb)
            ZPETAH(JLEV) = ZNPJ * RKROKP1 + ZCP0 * ( RKROKP1 *ZCP1 &
           &             + ZKROKT * ZCP2 + ZPETAH(NEPONBT) * ZCP3)
            VALH(JLEV)   = ZPETAH(JLEV)
          ENDDO
        ELSE
          ZKROKP  = ZPETAH(NEPONBT)/NEPONBT
          DO JLEV = NEPONBT-1,1,-1
            ZPETAH(JLEV) = ZPETAH(JLEV+1) - ZKROKP
            VALH(JLEV)   = ZPETAH(JLEV)
          ENDDO
        ENDIF
      ELSE
          NEPONBT = 1
      ENDIF

   
      ZP00   = ZPETAH(NFLEVG-1)
      ZTOP   = ZPETAH(NEPONBT)
      ZCOEFK = 1._jprb/(LOG(ZP00)-LOG(ZTOP))
      ZCOEFQ = -ZCOEFK*LOG(ZTOP)
      WRITE(*,*) 'COEFFICIENTS K AND Q FOR VERTICAL A AND B:'
      WRITE(*,*) ZCOEFK,ZCOEFQ 

      ZSIG(:)        = 0._jprb 
      ZSIG(NEPONBT)  = ZPETAH(NEPONBT)/RSP00
      ZSIG(NFLEVG)   = 1._jprb
      ZSIG(NFLEVG-1) = ZPETAH(NFLEVG-1)/RSP00
     
      DO JLEV = NEPONBT+1,NFLEVG-2
         ZRAT(JLEV)  = ZCOEFK * LOG(ZPETAH(JLEV)) + ZCOEFQ
         ZSIG(JLEV)  = ZPETAH(JLEV)/RSP00
      ENDDO

      IF(LSIGMA) THEN
        ZRAT(:) = 1.0_jprb
      ENDIF
      DO JLEV=0,NFLEVG
         VBH(JLEV) = ZRAT(JLEV)*ZSIG(JLEV)
         IF(LSIGMA) THEN
           VALH(JLEV)= 0.0_jprb
         ELSE
           VALH(JLEV)= ZPETAH(JLEV) - VBH(JLEV)*RSP00
         ENDIF
      ENDDO
      VALH(NFLEVG-1) = 0.0_jprb
      WRITE(*,*) 'LEV ','     A','           B','          SIG','   RST'
      DO JLEV = 0, NFLEVG
      WRITE(*,1010) JLEV,VALH(JLEV),VBH(JLEV),ZSIG(JLEV),ZRAT(JLEV)
      ENDDO   

1010  FORMAT(I4,F13.6,F13.10,2F10.4)

ELSE
! read A and B from namelist
   CALL POSNAM(NULNAM,'NAMVV1')
   READ (NULNAM,NAMVV1)
   VALH(:) = DVALH(:)
   VBH(:)  = DVBH(:)
ENDIF
!
! * variables derived from A and B
!
      DO IL=1,NFLEVG
         VC(IL) = VALH(IL)*VBH(IL-1) - VALH(IL-1)*VBH(IL)
         VDELB(IL) = VBH(IL) - VBH(IL-1)
      ENDDO
!---------------------------------------------------------------------------------------------------------
! * COMPUTE THE VERTICAL COLUMN TO GET THE FULL-LEVEL TEMPERATURES                                     
!---------------------------------------------------------------------------------------------------------
!     ISTART=1
!     IEND  =1
!     CALL GPPREH(1,ISTART,IEND,NFLEVG,VALH,VBH,ZPETAH)
!     CALL  GPXYB(1,ISTART,IEND,NFLEVG,VDELB,VC,&
!    &            ZPETAH,ZDELP,ZRDELP,ZLNPR,ZALPH,&
!    &            ZRTGR,ZRPRE,ZRPP)
!     CALL  GPPREF(1,ISTART,IEND,NFLEVG,VALH,VBH,ZALPH,ZPETAH,ZPETAF)
!
!---------------------------------------------------------------------------------
! * calculate full levels temperatures
!---------------------------------------------------------------------------------
!     DO JLEV = 1, NFLEVG
!       ZTETAF(JLEV) = EDELZ*RG/(RD*ZLNPR(JLEV))
!     ENDDO
!     WRITE(*,*) 'Full-level Temperatures'
!     DO JLEV = 1, NFLEVG
!      WRITE(*,*) 'JLEV = ',JLEV,' full-level T =',ZTETAF(JLEV)
!     ENDDO
!
!---------------------------------------------------------------------------------
! * input atmosphere: dynamics (adiabatic model)  
!---------------------------------------------------------------------------------
! allocations
!
        ALLOCATE(ZT1 (NDLON,NDGLG,NFLEVG))
        ALLOCATE(ZU1 (NDLON,NDGLG,NFLEVG))
        ALLOCATE(ZV1 (NDLON,NDGLG,NFLEVG))
        ALLOCATE(ZQ1 (NDLON,NDGLG,NFLEVG))
        IF (LNHDYN) THEN
          ALLOCATE(ZPD1 (NDLON,NDGLG,NFLEVG))
          ALLOCATE(ZVD1 (NDLON,NDGLG,NFLEVG))
        ENDIF
        ALLOCATE(ZPS1 (NDLON,NDGLG))
        ALLOCATE(ZPS2 (NDLON,NDGLG))
        ALLOCATE(ZTS1 (NDLON,NDGLG))
        ALLOCATE(ZTS2 (NDLON,NDGLG))
!
! winds
!
        ZU1(:,:,:) = RU00
        ZV1(:,:,:) = RV00
!
! humidity
!
        ZQ1(:,:,:) = 0.0_jprb
!
! Non-hydrostatic variables
!
        IF (LNHDYN) THEN
          ZPD1(:,:,:) = 0.0_jprb
          ZVD1(:,:,:) = 0.0_jprb
        ENDIF
!
! Surface Pressure
! Compute surface pressure and temperature at the level of orography 
! Over the zone C+I
!
  IF ( .FALSE. ) THEN
        ZCONST =  (RBRVAF*RBRVAF)/(RG*RG)
        ZCORX = RCORI * RV00
        ZCORY = RCORI * RU00
        ZTILD = RG*RG/(RBRVAF*RBRVAF*RCPD)
        ZKUKU = 1.0_jprb - ZTILD/RT00
        DO JLON = 1,NDLUXG
          ZDELX = (FLOAT(JLON)-RX0)*EDELX
            DO JGL = 1,NDGUXG
              ZDELY = (FLOAT(JGL)-RY0)*EDELY
              IF(LGEOST) THEN
                ZARG = (ZOROG1(JLON,JGL)+ZCORY*ZDELY - &
                      &                  ZCORX*ZDELX)*ZCONST
              ELSE
                ZARG = ZOROG1(JLON,JGL)*ZCONST
              ENDIF
                ZPS1(JLON,JGL) = RSP00*(ZKUKU + &
               &                 ZTILD/RT00 * EXP(-ZARG))**(RCPD/RD)
                ZTS1(JLON,JGL) = ZTILD + (RT00-ZTILD)*EXP(ZARG)
            ENDDO
        ENDDO
  ELSE
        DO JLON = 1,NDLUXG
            DO JGL = 1,NDGUXG
                ZPS1(JLON,JGL) = RSP00*(1.0_jprb - RG/(RT00*RCPD)*    &
                                 ZOROG1(JLON,JGL)/RG)**(RCPD/RD)
                ZTS1(JLON,JGL) = RT00-(RG/RCPD)*ZOROG1(JLON,JGL)/RG
                 WRITE(6,*)JLON,JGL,ZPS1(JLON,JGL),ZTS1(JLON,JGL)
            ENDDO
        ENDDO
! ULF
  ENDIF
          
! biper surface pressure
            ZREAL(KIND=jprb)(:)=0.0_jprb
            IROF=0
            ILSUR1=0
            DO JGL=1,NDGUXG
              DO JLON=1,NDLUXG
                IROF=IROF+1
                ZREAL(KIND=jprb)(IROF)=ZPS1(JLON,JGL)
              ENDDO
              IROF=IROF+ILSUR1+(NDLON-NDLUXG)
            ENDDO
            CALL ETIBIHIE(NDLON,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,&
            &ZREAL(KIND=jprb),.TRUE.,.TRUE.,NULOUT)
! spectral fit of surface pressure
            CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
            CALL ESPEREE(1,1,ZSPEC,ZREAL(KIND=jprb))
! initialize ps_1 variable everywhere
            IROF=0
            ILSUR1=0
            DO JGL=1,NDGLG
              DO JLON=1,NDLON
                IROF=IROF+1
                ZPS1(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
              ENDDO
              IROF=IROF+ILSUR1
            ENDDO
! biper surface temperature
            ZREAL(KIND=jprb)(:)=0.0_jprb
            IROF=0
            ILSUR1=0
            DO JGL=1,NDGUXG
              DO JLON=1,NDLUXG
                IROF=IROF+1
                ZREAL(KIND=jprb)(IROF)=ZTS1(JLON,JGL)
              ENDDO
              IROF=IROF+ILSUR1+(NDLON-NDLUXG)
            ENDDO
            CALL ETIBIHIE(NDLON,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,&
            &ZREAL(KIND=jprb),.TRUE.,.TRUE.,NULOUT)
            IROF=0
            ILSUR1=0
            DO JGL=1,NDGLG
              DO JLON=1,NDLON
                IROF=IROF+1
                IF(LIZOT) THEN
                   ZTS1(JLON,JGL) = RT00
                ELSE
                   ZTS1(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
                ENDIF
              ENDDO
              IROF=IROF+ILSUR1
            ENDDO
!
! Temperatures                 
!
          ZT1(:,:,:)=0.0_jprb
          IF(LIZOT) THEN
             ZT1(:,:,:)=RT00
          ELSE
             DO JGL = 1,NDGUXG
               ZDELY = (FLOAT(JGL)-RY0)*EDELY
! get half-level pressures
               DO JLON = 1,IPROMA
                ZPREH(JLON,NFLEVG) = ZPS1(JLON,JGL)
               ENDDO
               WRITE(*,*) 'kontrola surf pres'
               WRITE(*,*) 'JGL = ',JGL,' PS = ',ZPREH(IPROMA,NFLEVG)
               CALL GPPREH(IPROMA,1,IPROMA,NFLEVG,VALH,VBH,ZPREH)
! get the logarithmic thickness
               CALL  GPXYB(IPROMA,1,IPROMA,NFLEVG,VDELB,VC,&
            &            ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,&
            &            ZRTGR,ZRPRE,ZRPP)
               CALL GPPREF(IPROMA,1,IPROMA,NFLEVG,VALH,VBH,ZALPH,ZPREH,ZPREF)
               DO JLON = 1,IPROMA
                ZPREH(JLON,0) = ZPREH(JLON,1)/EXP(ZALPH(JLON,1))
               ENDDO
               IF(MOD(JGL,IFRKUK) .EQ. 0) THEN
                WRITE(*,*) 'kontrola half-pressures',JGL,IFRKUK
                DO JLEV= 0,NFLEVG
                 WRITE(*,*) 'JGL = ',JGL,' JLEV= ',JLEV,' P= ',ZPREH(IPROMA,JLEV)
                ENDDO
                WRITE(*,*) 'kontrola log pres '
                DO JLEV= 1,NFLEVG
                 WRITE(*,*) 'JGL = ',JGL,' JLEV= ',JLEV,' delta = ',ZLNPR(IPROMA,JLEV)
                ENDDO
               ENDIF
! get geopotential                    
IF ( .FALSE. ) THEN
               DO JLEV = 0,NFLEVG
                 DO JLON = 1, IPROMA
                   ZDELX = (FLOAT(JLON)-RX0)*EDELX
                   ZARG  = LOG(ZTILD/(RT00*((ZPREH(JLON,JLEV)/RSP00)**RKAPPA - &
                  &        ZKUKU)))
                   IF(LTROPO) THEN
                     ZARG1= ZCONST*(ZPHITR+RD*ZTTROPO*LOG(ZPTROPO/ZPREH(JLON,JLEV)))
                     IF(ZPTROPO > ZPREH(JLON,JLEV)) THEN
                       ZARG = ZARG1
                     ENDIF
                   ENDIF
                   IF(LGEOST) THEN
                     ZPHI(JLON,JLEV) = ZARG/ZCONST - ZCORY*ZDELY + ZCORX*ZDELX
                   ELSE
                     ZPHI(JLON,JLEV) = ZARG/ZCONST
                   ENDIF
                 ENDDO
               ENDDO
ELSE
               DO JLEV = 0,NFLEVG
                 DO JLON = 1, IPROMA
                     ZPHI(JLON,JLEV) = RG * RT00*RCPD/RG*(1.0_jprb -   &
                                       (ZPREH(JLON,JLEV)/RSP00)**(RD/RCPD))
                 ENDDO
               ENDDO

               IF(MOD(JGL,IFRKUK) .EQ. 0) THEN
                 WRITE(*,*) 'Control height at half levels'
                 DO JLEV = 0,NFLEVG
                   WRITE(*,*) 'PHI = ',JLEV,ZPHI(IPROMA,JLEV),ZPREH(IPROMA,JLEV)
                 ENDDO
               ENDIF
ENDIF
! get the full-level temperatures
               DO JLEV = 1,NFLEVG
                 DO JLON = 1, IPROMA
                 ZT1(JLON,JGL,JLEV)=(ZPHI(JLON,JLEV-1)-ZPHI(JLON,JLEV))/ &
                &                   (ZLNPR(JLON,JLEV)*RD)
                 ENDDO
               ENDDO
! top temperature got by the alpha thickness
IF ( .FALSE. ) THEN
               DO JLON = 1, IPROMA
                ZT1(JLON,JGL,1)=(ZPHI(JLON,0)-ZPHI(JLON,1))/ &
                &               (ZALPH(JLON,1)*RD)
               ENDDO
ELSE
               DO JLON = 1, IPROMA
                ZT1(JLON,JGL,1) = RT00-(RG/RCPD)*            &
                                   RT00*RCPD/RG*(1.0_jprb -   &
                             (ZPREF(JLON,1)/RSP00)**(RD/RCPD))
               ENDDO
ENDIF
               IF(MOD(JGL,IFRKUK) .EQ. 0) THEN
                 WRITE(*,*) 'kontrola teploty'
                 DO JLEV = 1,NFLEVG
                   WRITE(*,*) 'T1 = ',ZT1(IPROMA,JGL,JLEV)
                 ENDDO
               ENDIF
             ENDDO

          ENDIF
!
!
!     IF(LAPACHE)THEN
!
!     surface temperatures
!       ALLOCATE(ZTS1 (NDLON,NDGLG))
!       ALLOCATE(ZTS2 (NDLON,NDGLG))
!       ZTS1(:,:)=RT00
!       IF(LIZOT) THEN
!         ZTS2(:,:)=RT00
!       ELSE
!         ZCONST =  (RBRVAF*RBRVAF)/(RG*RG)
!         ZLNY0  = ZCONST*RCPD*RT00 - 1.
!         DO JGL = 1,NDGLG
!          DO JLON = 1,NDLON
!           ZDELF = ZOROG2(JLON,JGL)*RG
!           ZLNY  = ZLNY0 * EXP(ZCONST * ZDELF)
!           ZTS2(JLON,JGL) = (ZLNY + 1.)/(ZCONST*RCPD)
!          ENDDO
!         ENDDO
!       ENDIF
!
! initialize call to APACHE
!
!       ALLOCATE(ZTA1(NDLON,0:NFLEVG))
!       ALLOCATE(ZTA2(NDLON,NFLEVG))
!       ALLOCATE(ZUA1(NDLON,0:NFLEVG))
!       ALLOCATE(ZUA2(NDLON,NFLEVG))
!       ALLOCATE(ZVA1(NDLON,0:NFLEVG))
!       ALLOCATE(ZVA2(NDLON,NFLEVG))
!       ALLOCATE(ZQA1(NDLON,0:NFLEVG))
!       ALLOCATE(ZQA2(NDLON,NFLEVG))
!
!       LDNIVP=.FALSE.
!       KOPLEV   = NFLEVG
!       PDPBLC   = 17500.
!       PV00     = 100000.
!       PDTDZSG  = -RDTDZ1/RG
!
!       WRITE(*,*) "STANDART ATMOSPHERE VERTICAL GRADIENT"
!       WRITE(*,*)  PDTDZSG
!
!
!       LDNIVP  = .FALSE.
!       LDWFULL = .FALSE.
!       LDWHALF = .FALSE.
!       LDHUM   = .TRUE.
!       LDWAT   = .FALSE.
!       LDICE   = .FALSE.
!       LDCFR   = .FALSE.
!       LDPDEP  = .TRUE.
!       LDOBS   = .FALSE.
!       LDSPCH  = .TRUE.
!       LDNEIG1 = .FALSE.
!       LDNEIG2 = .FALSE.
!     
!       CALL APACHE(LDNIVP,NDLON,1,NDLON,NFLEVG,NFLEVG,&
!    &    ZTA1,ZQA1,ZUA1,ZVA1,ZPS1,ZOROG1,VALH,VBH,&
!    &    ZLF,ZIF,ZAF,ZPDF,ZVDF,LDPDEP,LDWHALF,LDWFULL,&
!    &    LDHUM,LDWAT,LDICE,LDCFR,&
!    &    ZTA2,ZQF_OUT,ZUF_OUT,ZVF_OUT,ZPS2,ZOROG2,VALH,VBH,&
!    &    ZLF_OUT,ZIF_OUT,ZAF_OUT,ZPDF_OUT,ZWH_OUT,ZWF_OUT,&
!    &    ZPHI_OUT,ZRH_OUT,ZEORG_OUT,LDOBS,&
!    &    ZEPR2F,ZEPR2H,ZTS1,ZTS2,ZTS00,PDPBLC,PV00,LDSPCH,&
!    &    LDNEIG1,LDNEIG2,PDTDZSG)
!     ENDIF
!---------------------------------------------------------------------------------
!
!       ZTS2(:) = ZTS1(:)  
!       ZPS2(:) = ZPS1(:)
!       ZUF_OUT(:,:) = ZUF(:,1:NFLEVG)
!       ZVF_OUT(:,:) = ZVF(:,1:NFLEVG)
!       ZTF_OUT(:,:) = ZTF(:,1:NFLEVG)
!       ZQF_OUT(:,:) = ZQF(:,1:NFLEVG)
!       ZPDF_OUT(:,:) = ZPDF(:,1:NFLEVG)
!---------------------------------------------------------------------------------
! 5.0 Preparation for GP fields
!---------------------------------------------------------------------------------
      LLCOSP =.FALSE.      
      ALLOCATE (ZOUT(NDGLG*NDLON)) 
      ZOUT(:) = 0.0_jprb
      IL = 1
      ISTART  = (NDLON*(NDGUNG-1))+NDLUNG
      ISHIFT  = NDLON-(NDLUXG-NDLUNG+1)
      ISHIFT2 = NDGLG-(NDGUXG-NDGUNG+1)
      NDIMW   =(NDGLG+1)*NDLON
 
!     WRITE(*,*) "NDGLG:",NDGLG
!     WRITE(*,*) "ISTART:",ISTART
!     WRITE(*,*) "ISHIFT:",ISHIFT
!     WRITE(*,*) "ISHIFT2:",ISHIFT2
!
!  3.1.1   Writing NAMVV1 Namelist to the listing file 
!          (useful for specifying the c001 namelist)
!            
      WRITE(*,*) ' &NAMVV1'
      WRITE(*,*) '   DVALH(0)=', VALH(0),','
      DO IL=1,NFLEVG
        WRITE(*,*) 'DVALH(',IL,')=',VALH(IL),','
      ENDDO
        WRITE(*,*) '   DVBH(0)=', VBH(0),','
      DO IL=1,NFLEVG
        WRITE(*,*) 'DVBH(',IL,')=',VBH(IL),','
      ENDDO

      WRITE(*,*)  '-----------------------------'

! * norm VALH with VP00
!
      DO IL=0,NFLEVG
         VALH(IL)=VALH(IL)/VP00
      ENDDO
!
      IF( NDLON .EQ. 1 )THEN
          ZBETA =0._jprb /ZRTD
          ZLON0 =0._jprb /ZRTD
          ZLAT0 =44._jprb/ZRTD
          ZLON1 =0._jprb/ZRTD
          ZLAT1 =43._jprb/ZRTD
          ZLON2 =0._jprb /ZRTD
          ZLAT2 =45._jprb/ZRTD
          ZLONC =0._jprb /ZRTD
          ZLATC =45._jprb/ZRTD
      ELSE
          ZBETA =0._jprb /ZRTD
          ZLON0 =1._jprb /ZRTD
          ZLAT0 =44._jprb/ZRTD
          ZLON1 =0._jprb/ZRTD
          ZLAT1 =43._jprb/ZRTD
          ZLON2 =2._jprb /ZRTD
          ZLAT2 =45._jprb/ZRTD
          ZLONC =0._jprb /ZRTD
          ZLATC =45._jprb/ZRTD
      ENDIF


!  4. PREPARE OUTPUT FILE
!  ----------------------

!  4.1 Define the frame for fa file

      WRITE(*,*) 'SUEFRAME PRED',ISUBTR

      CALL SUEFRAME(CLMCA,LMAP,NMSMAX,NSMAX,NDGLG,NDLON,&
     &               LLGARD,LDMRT,ZLON0,ZLAT0,ZLONC,ZLATC,EDELX,EDELY,&
     &               ZLON1,ZLAT1,ZLON2,ZLAT2,&
     &               ZRPK,ELX,ELY,EXWN,EYWN,&
     &               NDLUNG,NDLUXG,NDGUNG,NDGUXG,NBZONL,NBZONG,NFLEVG,&
     &               VP00,VALH,VBH,NDOM,ISUBTR)

      WRITE(*,*) 'SUEFRAME ZA'

! 4.2 Open the fa file


      IUFD   =IULOUT
      LLNOMM =.TRUE.
      LLERFA =.TRUE.
      LLIMST =.FALSE.
      INIMES =1
      IBARP  =INART
      
      IFACTM=1
      CALL LFIFMD(IFACTM)

      IBARI=0

      CALL FAITOU (IREP,IUFD,LLNOMM,CLFILEOUT,'NEW',&
     & LLERFA,LLIMST,INIMES,IBARP,IBARI,CLMCA)

! 4.3 Write an arbitrary date

      NDATE(1)= 1999
      NDATE(2)= 3 
      NDATE(3)= 27
      NDATE(4)= 0 
      NDATE(5)= 0
      NDATE(6)= 1 
      NDATE(7:11)=0

      CALL FANDAR (IREP,IUFD,NDATE)
      
! 4.4 Impose No GRIB Encoding (no packing)
          
      INGRIG=0
      CALL FAVEUR(IREP,IUFD,INGRIB,INBPDG,INBCSP,&
     &  ISTRON,IPUILA,NDMOPL)
      CALL FAGOTE(IREP,IUFD,INGRIG,INBPDG,INBCSP,&
     &  ISTRON,IPUILA,NDMOPL)


! 5. WRITE GRND-POINT DATA
! ------------------------
!

!        
! 5.1.1 Grid Point Surf. Geopotential
!
!  obstacle
!
        CALL FAIENC (IREP,IUFD,'SURF',1,'GEOPOTENTIEL'&
     &            ,ZOROG1,LLCOSP)

! 5.2 Surface fields if physics

      IF (LMPHYS) THEN
      
! 5.2.1 Surf Temperature

        CALL FAIENC (IREP,IUFD,'SURF',1,'TEMPERATURE'&
     &            ,ZTS1,LLCOSP)


! 5.2.2 Snow reservoir
 
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RESERV.NEIGE'&
     &            ,ZOUT,LLCOSP)

! 5.2.3 Water reservoir

        ZOUT(:)= 10._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RESERV.EAU'&
     &            ,ZOUT,LLCOSP)
     
! 5.2.4 Roughness length * g

        ZOUT(:)= 20._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'Z0.FOIS.G'&
     &            ,ZOUT,LLCOSP)

! 5.2.5 Albedo

        ZOUT(:)= 0.5_jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'ALBEDO'&
     &            ,ZOUT,LLCOSP)

! 5.2.6 Emissivity

        ZOUT(:)= 0.85_jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'EMISSIVITE'&
     &            ,ZOUT,LLCOSP)

! 5.2.7 Std Dev of Orography

        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'ET.GEOPOTENTIEL'&
     &            ,ZOUT,LLCOSP)

! 5.2.8 Anisotropy of orography variance

        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'VAR.GEOP.ANI'&
     &            ,ZOUT,LLCOSP)
     
! 5.2.9 Direction of orography variance

        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'VAR.GEOP.DIR'&
     &            ,ZOUT,LLCOSP)

! 5.2.10 Land/sea mask

        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'IND.TERREMER'&
     &            ,ZOUT,LLCOSP)
     
      ENDIF 
      
! 5.3 Soil fields if Physics and ISBA


      IF (LMPHYS .AND. LREASUR) THEN
      
! 5.3.1 Deep temperature

        ZOUT(:)= RT00
        CALL FAIENC (IREP,IUFD,'PROF',1,'TEMPERATURE'&
     &            ,ZOUT,LLCOSP)

! 5.3.2 Deep water reservoir

        ZOUT(:)= 8000._jprb
        CALL FAIENC (IREP,IUFD,'PROF',1,'RESERV.EAU'&
     &            ,ZOUT,LLCOSP)

!
! 5.3.2. JV addition of deep ice reservoir
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'PROF',1,'RESERV.GLACE'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of deep ice reservoir
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RESERV.GLACE'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of surface resorvoir
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RESERV.INTER'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field (indicative of surface cover)
!
        ZOUT(:)= 1._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'IND.VEG.DOMI'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field (can not be 0 !!!)
!
        ZOUT(:)= 5000._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RESI.STO.MIN'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of isba field
!
        ZOUT(:)= 30._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'PROP.ARGILE'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field
!
        ZOUT(:)= 50._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'PROP.SABLE'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field
!
        ZOUT(:)= 8._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'EPAIS.SOL'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'IND.FOLIAIRE'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of ISBA field
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'RES.EVAPOTRA'&
     &            ,ZOUT,LLCOSP)
!
! 5.3.2. JV addition of roughness length for sensible heat
!
        ZOUT(:)= 9._jprb/1000._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'GZ0.THERM'&
     &            ,ZOUT,LLCOSP)
     
! 5.3.3 Vegetation index
!
        ZOUT(:)= 0._jprb
        CALL FAIENC (IREP,IUFD,'SURF',1,'PROP.VEGETAT'&
     &            ,ZOUT,LLCOSP)
     
      ENDIF 
    
! 5.4 finish grid point data   
  
        DEALLOCATE (ZOUT)  
          
!     
! 6. WRITE 2D SPECTRAL DATA
! ----------------------
!
! 6.0 Preparation for spectral fields


      
      LLCOSP =.TRUE.   
      IL = 1 
          
! 6.1 Compulsory fields

! 6.1.1 Spectral Surface Geopotential

ZSPEC_OUT(:)=0._jprb
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPOROG(NSPINDX(JS))
      ENDDO
!
      CALL FAIENC (IREP,IUFD,'SPECSURF',1,'GEOPOTEN',&
     &            ZSPEC_OUT,LLCOSP)


! 6.1.2 Surface Pressure

ZREAL(KIND=jprb)(:)=0.0_jprb
ZSPEC(:)=0.0_jprb
ZSPEC_OUT(:)=0.0_jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = LOG(ZPS1(JLON,JGL))
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
   
      CALL FAIENC (IREP,IUFD,'SURF',1,'PRESSION',&
     &            ZSPEC_OUT,LLCOSP)

!
! 7. WRITE 3D SPECTRAL DATA
! -------------------------

! 7.1 Compulsory fields

      LLCOSP =.TRUE. 
      
      DO JLEV=1,NFLEVG
      
! 7.1.1 U-Wind
   
ZREAL(KIND=jprb)(:)=0.0_jprb
ZSPEC(:)=0.0_jprb
ZSPEC_OUT(:)=0.0_jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZU1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
        CALL FAIENC (IREP,IUFD,'S',JLEV,'WIND.U.PHYS',&
     &            ZSPEC_OUT,LLCOSP)
       
! 7.1.2 V-Wind
   
ZREAL(KIND=jprb)(:)=0.0_jprb
ZSPEC(:)=0.0_jprb
ZSPEC_OUT(:)=0.0_jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZV1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
      CALL FAIENC (IREP,IUFD,'S',JLEV,'WIND.V.PHYS',&
     &            ZSPEC_OUT,LLCOSP)
       
       
! 7.1.3 Temperature

ZREAL(KIND=jprb)(:)=0.0_jprb
ZSPEC(:)=0.0_jprb
ZSPEC_OUT(:)=0.0_jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZT1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
! biper
            CALL ETIBIHIE(NDLON,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,&
            &ZREAL(KIND=jprb),.TRUE.,.TRUE.,NULOUT)
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
       CALL FAIENC (IREP,IUFD,'S',JLEV,'TEMPERATURE',&
     &             ZSPEC_OUT,LLCOSP)
     
! 7.1.4 specific humidity
   
ZREAL(KIND=jprb)(:)=0.0_jprb
ZSPEC(:)=0.0_jprb
ZSPEC_OUT(:)=0.0_jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZQ1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
      CALL FAIENC (IREP,IUFD,'S',JLEV,'HUMI.SPECIFI',&
     &            ZSPEC_OUT,LLCOSP)

! 7.2 NH fields if LNHDYN


      IF (LNHDYN) THEN
      
! 7.2.1 Pressure Departure
      
ZREAL(KIND=jprb)(:)=0._jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZPD1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
      CALL FAIENC (IREP,IUFD,'S',JLEV,'PRESS.DEPARTURE',&
     &             ZSPEC_OUT,LLCOSP)

     
! 7.2.2 Vertical divergence

ZREAL(KIND=jprb)(:)=0._jprb
IROF=0
DO JGL=1,NDGLG
  DO JLON=1,NDLON
    IROF=IROF+1
    ZREAL(KIND=jprb)(IROF) = ZVD1(JLON,JGL,JLEV)
  ENDDO
! IROF=IROF+NDSUR1
ENDDO
!transf 
  CALL EREESPE(1,1,ZSPEC,ZREAL(KIND=jprb))
      DO JS = 1,NSEFRE
        ZSPEC_OUT(JS)=ZSPEC(NSPINDX(JS))
      ENDDO
!
      CALL FAIENC (IREP,IUFD,'S',JLEV,'VERTIC.DIVERGENC',&
     &             ZSPEC_OUT,LLCOSP)
      

      ENDIF
      
! 7.3  finish 3D-spectral data
      ENDDO 

! 8.  FINISH
!     ------

! 8.1 Close the fa file

      LLOUT=.FALSE.
      CALL LFILAF(IREP,IUFD,LLOUT)
      CALL FAIRME(IREP,IUFD,'UNKNOWN')


! 8.2 The end

      IUFD   =IULOUT
      LLNOMM =.TRUE.
      LLERFA =.TRUE.
      LLIMST =.FALSE.
      INIMES =1
      IBARP  =INART

       CALL FAITOU (IREP,IUFD,LLNOMM,CLFILEOUT,'UNKNOWN',&
     & LLERFA,LLIMST,INIMES,IBARP,IBARI,CLMCA)

      CLOSE(NULNAM)

      DEALLOCATE (VALH)
      DEALLOCATE (VBH)

      PRINT*,'ACADFA ENDS.'
      WRITE(*,*) 'ACADFA ENDS on ftn10'

      STOP
#endif
      END
