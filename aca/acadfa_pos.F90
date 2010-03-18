     SUBROUTINE  ACADFA_POS 
!
! #include "tsmbkind.h"
!-----------------------------------------------------------------------------------
!
!     NAMELIST PARAMETERS TO BE POSSIBLY MODIFIED:
!     ============================================
!
!     LNHDYN 	 .T./.F. : non hydrostatic fields
!     LINTERPOL	 .T.     : use glkind, only: jpim,jprb
!     LINTERPOL	 .T.     : use interpolation to Z - levels
!     RAGNESI 	 hight of obstacle (in meters)
!     RWIDTH  	 half width of obstacle (in meters)
!     RBRVAF 	 brunt vaisala freqency 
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
!     NDLUN, NDGUN : start index for longitudes, latitudes of the domain (C+I)
!     INART        : Number of articles for FA file
!     VALH, VBH    : Vertical functions *A* and *B*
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
!
!     Miscellaneous tunable variables : 
!
!     CLFILEIN       : Input file name
!
!
!     Logical unit numbers :       
!
!     IULNAM       : Namelist unit number
!     IULIN        : Input data file unit number
!     IULOUT       : Output file unit number
!
! General philosophy: 
! ===================
!

      USE glkind, ONLY: jpim,jprb
      USE YOMCST, ONLY : RG, RPI, RCPD, RD, RCVD, RKAPPA
      USE YOMSTA, ONLY : RDTDZ1
      USE YOMDIM, ONLY : NDGLL, NDGLG, NDGSUR, &
                        &NDLON, &
                        &NDLSUR, NFLEVG, NSMAX, NMSMAX, NSEFRE,&
                        &NSPEC2, NSPEC2G, NSPECG, NDSUR1, NDLSM, NPROMA
      USE YEMDIM   , ONLY : NSECPLG , NSECPL, NDGLSUR, NBZONL, NBZONG
!      USE YOMGEM   , ONLY : NBDYSZ  , NBDYSZG
      USE YOMLAP   , ONLY : NSPINDX
      USE YEMGEO   , ONLY : EDELX, EDELY, ELX, ELY, LMAP, EXWN, EYWN  
      USE YOMPHY   , ONLY : LMPHYS, LREASUR
      USE YOMLUN   , ONLY : NULOUT
!     USE YOMDYN   , ONLY : NLOSP 
      USE YOMCT0   , ONLY : LNHDYN

      USE SUFFT_MOD 
      USE SUEFFT_MOD 
!
      IMPLICIT NONE
!   
INTEGER(KIND=JPIM) :: JPLL,ISTART,IEND, ILON0, ILAT0
INTEGER(KIND=JPIM) :: IULNAM, IULIN, IULOUT, IULORO
!
!     LOCAL INTEGER(KIND=jpim) SCALARS
!
INTEGER(KIND=JPIM) :: JM, JN, IKN, IFAX, JGL, JLON, JLEV, IROF, JS                       
INTEGER(KIND=JPIM) :: IDGLSUR, IFRKUK, NLEVZ, ILKUK,NX,NY

REAL(KIND=JPRB) ::    RDELZ,ZGT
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
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPER(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECU(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECV(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECUL(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECUM(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECVL(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECVM(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECTL(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPECTM(:)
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
      INTEGER(KIND=JPIM) :: NDLUX,NDGL,NDGUX,NBDYSZG,NBDYSZ,NLOSP
      LOGICAL LLNOMM, LLERFA, LLIMST
      LOGICAL LLCOSP, LLOUT
      LOGICAL LLGARD
!
!     Orography (fitted and unfitted)
!     fitted is one time spectral transformed
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROG      (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROGL     (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOROGM     (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDUM       (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPOR      (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPORL     (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSPORM     (:)
! 
! 3D DYNAMICS
!
!     Temperatures 
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZT1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZT1L   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZT1M   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZT2    (:,:,:)
!
!     Winds          
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZU1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZU1L   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZU1M   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV1    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV1L   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV1M   (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZU2    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZV2    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZW2    (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTHE2  (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZOMEG2 (:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPRES2 (:,:,:)
!
!     Humidities     
!
      REAL(KIND=JPRB), ALLOCATABLE :: ZQ1    (:,:,:)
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
      REAL(KIND=JPRB), ALLOCATABLE :: ZPS1L(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPS1M(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPS2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPMER(:,:)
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
      REAL(KIND=JPRB), ALLOCATABLE :: ZZLEV (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZHETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTETAF(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPETAH(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPETAF(:)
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
      REAL(KIND=JPRB), ALLOCATABLE :: ZPROND(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVDA1(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVDA2(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVOR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDIVT(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZUA1L(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVA1L(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPSA1L (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPSA1M (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZORA1L (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZORA1M (:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZEVEL(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVVEL(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDIVP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZSDIV(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZVERD(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZWVEL(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZWA2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPREA2 (:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTHEA2 (:,:)

! variable NPROMA,NFLEVG segments to construct the vertical profiles 

      REAL(KIND=JPRB), ALLOCATABLE :: ZPREH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPREF(:,:)
! atro
      REAL(KIND=JPRB), ALLOCATABLE :: ZPTRUE(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZTT(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDELP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRDELP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZLNPR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZALPH(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRTGR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRPRE(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRPP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZRR(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZKAPPA(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPHI(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPHIL(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPHIM(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZPHIF(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZWW(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZLHU(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZLHV(:,:)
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
       CHARACTER CLMCA*16,CLFILEIN*40
       REAL(KIND=jprb)      RBRVAF   
       LOGICAL   LINTERPOL
!
!      Namelist definition
!
       NAMELIST/NAMEL/ CLFILEIN,LNHDYN,LINTERPOL,RAGNESI,RWIDTH,&
      &RDELZ,RBRVAF,RHO0,RV00,RSP00,NLEVZ,ILKUK,NX,NY
!
!     Auxiliary variavble
!
       REAL(KIND=JPRB) ::     ZRTD, ZEPS, ZRPK, ZRHO
       REAL(KIND=JPRB) ::     ZCONST,ZTISO,ZBBETA,ZKN,ZKX,ZALPHA
       REAL(KIND=JPRB) ::     ZVP00, ZZKM
       REAL(KIND=JPRB) ::     ZCOEFK  , ZCOEFQ, PDPBLC, PV00
       REAL(KIND=JPRB) ::     PDTDZSG
       INTEGER(KIND=JPIM) ::  IROTEQ, ISOTRP, IGIV0, NDOM, ISUBTR
       INTEGER(KIND=JPIM) ::  INART, IR,IL,IK,I,J,ISFLAM
       INTEGER(KIND=JPIM) ::  IFIRST, ISIGTOP, NITER, ITER
       INTEGER(KIND=JPIM) ::  KOPLEV, IFACTM, INDX, ITYPTR
       INTEGER(KIND=JPIM) ::  ISHIFT,ISHIFT2,NDIMW
       INTEGER(KIND=JPIM) ::  ITRONC,INXLON,IDGL,IFLEV
       REAL(KIND=JPRB) ::     ZBETA, ZLON0, ZLAT0, ZLON1, ZLAT1
       REAL(KIND=JPRB) ::     ZLON2, ZLAT2, ZLONR, ZLATR
! other auxiliaries for echien
INTEGER(KIND=JPIM) :: JPMXXLAT
INTEGER(KIND=JPIM) :: JPMXXLEV
INTEGER(KIND=JPIM) :: JPXGEO
INTEGER(KIND=JPIM) :: JPXIND
INTEGER(KIND=JPIM) :: JPXPAH

PARAMETER(JPMXXLEV=300,JPMXXLAT=322)
PARAMETER(JPXGEO=18, JPXPAH=8,JPXIND=1)

INTEGER(KIND=JPIM) :: INLOPA(JPXPAH),INOZPA(JPXIND)
REAL(KIND=JPRB) :: ZVALH(0:JPMXXLEV),ZVBH(0:JPMXXLEV),ZSINLA(JPXGEO)

!REAL(KIND=JPRB),  ALLOCATABLE :: ZPOM(:,:,:)

!
!          1.  SET UP DEFAULT VALUES FOR THE VALUES FROM NAMELIST
!               --------------------------------------------------------
      LNHDYN=.FALSE.
      LINTERPOL=.TRUE.
      CLFILEIN='aladin.file'
      RAGNESI = 1._jprb
      RWIDTH  = 500._jprb
      RDELZ=300._jprb
      NLEVZ=91
      ILKUK=71
      NX=45
      NY=45

      RBRVAF = 0.02_jprb
      RV00 = 8.0_jprb
      RHO0 = 1.4718_jprb
      RSP00 = 101325.0_jprb
!
!          2.   READ THE NAMELIST
!               -----------------
      IULNAM=4
      OPEN(IULNAM,FILE='fort.4',STATUS='OLD')
      REWIND(IULNAM)
      READ(IULNAM,NAMEL)
! control namelist real(kind=jprb) set-up
      WRITE(*,NAMEL)
      ALLOCATE(ZZLEV(NLEVZ))
      DO JLEV=1,NLEVZ
          ZZLEV(JLEV)=FLOAT(NLEVZ - JLEV)*RDELZ
      ENDDO

!
!          3.   READ FILE CADRE, SET UP DIMENSIONS
!               ----------------------------------
!
      CLMCA='CADRE.STANDARD.E'
      IULIN =11 
      IULOUT=12
      INIMES =1
      IBARI = 0
! open file
      CALL FAITOU (IREP,IULIN,.TRUE.,CLFILEIN,'OLD',&
     & .TRUE.,.TRUE.,INIMES,1,IBARI,CLMCA)
!
      ZEPS=1.E-10_jprb
      CALL ECHIEN(CLMCA,IULIN,ITYPTR,LMAP,&
            &ITRONC,IDGL,INXLON,INLOPA,INOZPA,ZSINLA,&
            &ZBETA,IFLEV,ZVP00,ZVALH,ZVBH,1,&
            &ZEPS,6)
! grid-point dimensions
      NDLUX=INLOPA(4)
      NDGUX=INLOPA(6)
      NDGL =IDGL
      NDLON=INXLON
      NFLEVG=IFLEV
      ELX   = ZSINLA(13)
      ELY   = ZSINLA(14)
      EDELX = ZSINLA(15)
      EDELY = ZSINLA(16)
      WRITE (*,*) 'File grid-point characteristics :'
      WRITE (*,*) 'LMAP =',LMAP
      WRITE (*,*) 'NDLUX =',NDLUX,' NDGUX =',NDGUX
      WRITE (*,*) 'NDLON =',NDLON,' NDGL  =',NDGL,' NFLEVG =',NFLEVG 
      WRITE (*,*) 'ELX =',ELX,' ELY  =',ELY 
      WRITE (*,*) 'EDELX =',EDELX,' EDELY  =',EDELY 
! spectral dimensions
      NSMAX=ITRONC
      NMSMAX=ITYPTR
      WRITE (*,*) 'File spectral characteristics :'
      WRITE (*,*) 'NSMAX =',NSMAX,' NMSMAX =',NMSMAX
! vertical coordinate
!
      ALLOCATE(VALH (     0:NFLEVG)) 
      ALLOCATE(VBH  (     0:NFLEVG))
      ALLOCATE(VDELB(       NFLEVG))
      ALLOCATE(VC   (       NFLEVG))
      DO JLEV = 0,NFLEVG
        VALH(JLEV)= ZVALH(JLEV) * ZVP00
        VBH(JLEV) = ZVBH(JLEV)
      ENDDO
      WRITE(*,*) 'LEV ','       A','           B'
      DO JLEV = 0, NFLEVG
      WRITE(*,1010) JLEV,VALH(JLEV),VBH(JLEV)
      ENDDO   
!
! * variables derived from A and B
!
      DO IL=1,NFLEVG
         VC(IL) = VALH(IL)*VBH(IL-1) - VALH(IL-1)*VBH(IL)
         VDELB(IL) = VBH(IL) - VBH(IL-1)
      ENDDO

1010  FORMAT(I4,F13.6,F13.10)
!
!          4.   CONSTANTS 
!               -----------------
!
      CALL TERMO_SETUP(LNHDYN,NFLEVG)

!      
!     Not tunable aladin variables => "arbitrary" values :
!
      EXWN=2.0_jprb*RPI/ELX
      EYWN=2.0_jprb*RPI/ELY
      NDGLL=NDGL
      NDGLG=NDGL
      NDGSUR=0
      NDSUR1=3 - MOD(NDLON,2)
      NDLSUR=MAX(NDLON,2*NMSMAX+1)+NDSUR1
      NDLSM=NDLSUR-1
      WRITE(*,*) 'NDLSUR = ',NDLSUR,'NDLSM = ',NDLSM
      IDGLSUR=MAX(NDGL,2*NSMAX+1)
      NDGLSUR=IDGLSUR+3-MOD(IDGLSUR,2)
      WRITE(*,*) 'NDGLSUR =',NDGLSUR
      NBDYSZG=NDLSUR*NDGLG
      NBDYSZ=NDLSUR*NDGLG
      WRITE(*,*) 'NBDYSZ = ',NBDYSZ
!
  NSEFRE=0
  CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)
  DO JM=0,NMSMAX
    IKN=IKNTMP(JM)
    NSEFRE=NSEFRE+4*(IKN+1)
  ENDDO
  NSPECG =NSEFRE/2
  NSPEC2G=NSEFRE
  NSECPL=NSEFRE/4
  NSECPLG=NSECPL
  WRITE(*,*) 'NSPEC2G = ',NSPEC2G

!
!          4.4   Definition of other variables for fft

      CALL ACADDIM
!             
! 2.1 fft setup
      WRITE(*,*) 'setup fft'
      CALL SUFFT
      CALL SUEFFT
      CALL ACADLAP
!
!
!  5.   READ FILE AND COMPUTE THE NECESSARY 
!  ---------------------------------------------------
!
!------------------------------------------------------------------------------
! * orography
!------------------------------------------------------------------------------
! array to read in spectral data
        ALLOCATE(ZSPEC(NSEFRE))
        ALLOCATE(ZSPER(NSPEC2G))
!
        ALLOCATE(ZSPOR(NSPEC2G))
        ALLOCATE(ZSPORL(NSPEC2G))
        ALLOCATE(ZSPORM(NSPEC2G))
!
        LLCOSP=.TRUE.
        CALL FACILE (IREP,IULIN,'SPECSURF',1,'GEOPOTEN'&
     &            ,ZSPEC,LLCOSP)
! order coefficients
      DO JS = 1,NSEFRE
        ZSPOR(NSPINDX(JS))=ZSPEC(JS)
      ENDDO
      ZSPEC(:)=ZSPOR(:)
! derivatives
      CALL ESPDXDY(1,1,ZSPEC,ZSPORL,ZSPORM)
! go to grid-point
        ALLOCATE(ZREAL(KIND=jprb)(NBDYSZ))
        ALLOCATE(ZOROG(NDLON,NDGL))
        ALLOCATE(ZOROGL(NDLON,NDGL))
        ALLOCATE(ZOROGM(NDLON,NDGL))
        ALLOCATE(ZDUM(NDLON,NDGL))
        ZDUM = 0.0_jprb
!
        CALL ESPEREE(1,1,ZSPOR,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    ZOROG(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
!
        CALL ESPEREE(1,1,ZSPORL,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    ZOROGL(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
!
        CALL ESPEREE(1,1,ZSPORM,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    ZOROGM(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
! allocations of arrays to be read
        ALLOCATE(ZT1 (NDLON,NDGL,NFLEVG))
        ALLOCATE(ZT1L(NDLON,NDGL,NFLEVG))
        ALLOCATE(ZT1M(NDLON,NDGL,NFLEVG))
        ALLOCATE(ZU1 (NDLON,NDGL,NFLEVG))
        ALLOCATE(ZU1L(NDLON,NDGL,NFLEVG))
        ALLOCATE(ZU1M(NDLON,NDGL,NFLEVG))
        ALLOCATE(ZV1 (NDLON,NDGL,NFLEVG))
        ALLOCATE(ZV1L(NDLON,NDGL,NFLEVG))
        ALLOCATE(ZV1M(NDLON,NDGL,NFLEVG))
        IF (LNHDYN) THEN
          ALLOCATE(ZPD1 (NDLON,NDGL,NFLEVG))
          ALLOCATE(ZVD1 (NDLON,NDGL,NFLEVG))
        ENDIF
        ALLOCATE(ZPS1 (NDLON,NDGL))
        ALLOCATE(ZPS1L(NDLON,NDGL))
        ALLOCATE(ZPS1M(NDLON,NDGL))
        ALLOCATE(ZPMER(NDLON,NDGL))
        ALLOCATE(ZTS1 (NDLON,NDGL))
        ALLOCATE(ZSPECU(NSPEC2G))
        ALLOCATE(ZSPECUL(NSPEC2G))
        ALLOCATE(ZSPECUM(NSPEC2G))
        ALLOCATE(ZSPECV(NSPEC2G))
        ALLOCATE(ZSPECVL(NSPEC2G))
        ALLOCATE(ZSPECVM(NSPEC2G))
        ALLOCATE(ZSPECTL(NSPEC2G))
        ALLOCATE(ZSPECTM(NSPEC2G))
! zpom
!        ALLOCATE(ZPOM(NDLON,NDGL,0:NFLEVG))
!------------------------------------------------------------------------------
! * surface pressure
!------------------------------------------------------------------------------
!
        CALL FACILE (IREP,IULIN,'SURF',1,'PRESSION'&
     &            ,ZSPEC,LLCOSP)
        IF (ZSPEC(1) < 4.E+4_jprb) THEN
          NLOSP=0
        ELSE 
          NLOSP=1
        ENDIF
        DO JS = 1,NSEFRE
          ZSPER(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        ZSPORL = 0.0_jprb
        ZSPORM = 0.0_jprb
        CALL ESPDXDY(1,1,ZSPER,ZSPORL,ZSPORM)
        CALL ESPEREE(1,1,ZSPER,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    IF (NLOSP == 0) THEN
      ZPS1(JLON,JGL) = EXP(ZREAL(KIND=jprb)(IROF))
    ELSE
      ZPS1(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
    ENDIF
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
!
        CALL ESPEREE(1,1,ZSPORL,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    IF (NLOSP == 0) THEN
      ZPS1L(JLON,JGL) = ZREAL(KIND=jprb)(IROF) * ZPS1(JLON,JGL)
    ELSE
      ZPS1L(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
    ENDIF
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
!
        CALL ESPEREE(1,1,ZSPORM,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
    IF (NLOSP == 0) THEN
      ZPS1M(JLON,JGL) = ZREAL(KIND=jprb)(IROF) * ZPS1(JLON,JGL)
    ELSE
      ZPS1M(JLON,JGL) = ZREAL(KIND=jprb)(IROF)
    ENDIF
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
! 3D fields
!
      DO JLEV = 1, NFLEVG
! winds
                  CALL FACILE(IREP,IULIN,'S',JLEV,&
     &     'WIND.U.PHYS',ZSPEC,.TRUE.)
        DO JS = 1,NSEFRE
          ZSPECU(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        CALL ESPDXDY(1,1,ZSPECU,ZSPECUL,ZSPECUM)
        CALL ESPEREE(1,1,ZSPECU,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZU1(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECUL,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZU1L(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECUM,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZU1M(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
                  CALL FACILE(IREP,IULIN,'S',JLEV,&
     &     'WIND.V.PHYS',ZSPEC,.TRUE.)
        DO JS = 1,NSEFRE
          ZSPECV(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        CALL ESPDXDY(1,1,ZSPECV,ZSPECVL,ZSPECVM)
        CALL ESPEREE(1,1,ZSPECV,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZV1(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECVL,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZV1L(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECVM,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZV1M(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
                  CALL FACILE(IREP,IULIN,'S',JLEV,&
     &     'TEMPERATURE',ZSPEC,.TRUE.)
        DO JS = 1,NSEFRE
          ZSPER(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        CALL ESPDXDY(1,1,ZSPER,ZSPECTL,ZSPECTM)
        CALL ESPEREE(1,1,ZSPER,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZT1(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECTL,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZT1L(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
        CALL ESPEREE(1,1,ZSPECTM,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZT1M(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
IF(LNHDYN) THEN
                  CALL FACILE(IREP,IULIN,'S',JLEV,&
     &     'PRESS.DEPARTURE',ZSPEC,.TRUE.)
        DO JS = 1,NSEFRE
          ZSPER(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        CALL ESPEREE(1,1,ZSPER,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZPD1(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO
                  CALL FACILE(IREP,IULIN,'S',JLEV,&
     &     'VERTIC.DIVERGENC',ZSPEC,.TRUE.)
        DO JS = 1,NSEFRE
          ZSPER(NSPINDX(JS))=ZSPEC(JS)
        ENDDO
        CALL ESPEREE(1,1,ZSPER,ZREAL(KIND=jprb))
IROF=1
DO JGL=1,NDGL
  DO JLON=1,NDLON
    IROF=IROF+1
      ZVD1(JLON,JGL,JLEV) = ZREAL(KIND=jprb)(IROF)
  ENDDO
  IROF=IROF+NDSUR1
ENDDO

ENDIF

! konec cyklu pres hladiny
      ENDDO
      CALL FAIRME(IREP,IULIN,'UNKNOWN')
!
!
!  6.   VERTICAL TRANSFORMATION 
!  ---------------------------------------------------
!
! set NPROMA
      NPROMA = NDLUX
!
      ALLOCATE(ZDELP(NPROMA,NFLEVG))
      ALLOCATE(ZPREH(NPROMA,0:NFLEVG))
      ALLOCATE(ZPREF(NPROMA,NFLEVG))
! atro 
      ALLOCATE(ZPTRUE(NPROMA,NFLEVG))
      ALLOCATE(ZRDELP(NPROMA,NFLEVG))
      ALLOCATE(ZLNPR(NPROMA,NFLEVG))
      ALLOCATE(ZALPH(NPROMA,NFLEVG))
      ALLOCATE(ZRTGR(NPROMA,NFLEVG))
      ALLOCATE(ZRPRE(NPROMA,NFLEVG))
      ALLOCATE(ZRPP(NPROMA,NFLEVG))
      ALLOCATE(ZRR (NPROMA,NFLEVG))
      ALLOCATE(ZKAPPA (NPROMA,NFLEVG))
      ALLOCATE(ZTT (NPROMA,NFLEVG))
      ALLOCATE(ZPHI(NPROMA,0:NFLEVG))
      ALLOCATE(ZPHIL(NPROMA,0:NFLEVG))
      ALLOCATE(ZPHIM(NPROMA,0:NFLEVG))
      ALLOCATE(ZPHIF(NPROMA,NFLEVG))
      ALLOCATE(ZWW(NPROMA,NFLEVG))
      ALLOCATE(ZUA1(NPROMA,NFLEVG))
      ALLOCATE(ZVA1(NPROMA,NFLEVG))
      ALLOCATE(ZLHU(NPROMA,0:NFLEVG))
      ALLOCATE(ZLHV(NPROMA,0:NFLEVG))
      ALLOCATE(ZUA1L(NPROMA,NFLEVG))
      ALLOCATE(ZVA1L(NPROMA,NFLEVG))
      ALLOCATE(ZVOR(NPROMA,NFLEVG))
      ALLOCATE(ZDIVT(NPROMA,NFLEVG))
      ALLOCATE(ZEVEL(NPROMA,0:NFLEVG))
      ALLOCATE(ZWVEL(NPROMA,0:NFLEVG))
      ALLOCATE(ZVVEL(NPROMA,NFLEVG))
      ALLOCATE(ZDIVP(NPROMA,NFLEVG))
      ALLOCATE(ZVERD(NPROMA,NFLEVG))
      ALLOCATE(ZSDIV(NPROMA,0:NFLEVG))
      ALLOCATE(ZPDA1(NPROMA,NFLEVG))
      ALLOCATE(ZPROND(NPROMA,NFLEVG))
      ALLOCATE(ZPSA1L(NPROMA))
      ALLOCATE(ZPSA1M(NPROMA))
      ALLOCATE(ZORA1L(NPROMA))
      ALLOCATE(ZORA1M(NPROMA))
!
      ALLOCATE(ZUA2(NPROMA,NLEVZ))
      ALLOCATE(ZVA2(NPROMA,NLEVZ))
      ALLOCATE(ZTA2(NPROMA,NLEVZ))
      ALLOCATE(ZWA2(NPROMA,NLEVZ))
      ALLOCATE(ZPREA2(NPROMA,NLEVZ))
      ALLOCATE(ZTHEA2(NPROMA,NLEVZ))
      ALLOCATE(ZPDA2(NPROMA,NLEVZ))
      ALLOCATE(ZU2 (NDLON,NDGL,NLEVZ))
      ALLOCATE(ZV2 (NDLON,NDGL,NLEVZ))
      ALLOCATE(ZW2 (NDLON,NDGL,NLEVZ))
      ALLOCATE(ZT2 (NDLON,NDGL,NLEVZ))
      ALLOCATE(ZTHE2(NDLON,NDGL,NLEVZ))
      ALLOCATE(ZPRES2(NDLON,NDGL,NLEVZ))
      ALLOCATE(ZOMEG2(NDLON,NDGL,NFLEVG))
!
      ZRR(:,:) = RD
      ZKAPPA(:,:) = RKAPPA
!
             DO JGL = 1,NDGUX
! start loop NPROMA
               DO JLON = 1,NPROMA
                ZPREH(JLON,NFLEVG) = ZPS1(JLON,JGL)
                ZPHI(JLON,NFLEVG)  = ZOROG(JLON,JGL)
                ZPSA1L(JLON)       = ZPS1L(JLON,JGL)
                ZPSA1M(JLON)       = ZPS1M(JLON,JGL)
                ZORA1L(JLON)       = ZOROGL(JLON,JGL)
                ZORA1M(JLON)       = ZOROGM(JLON,JGL)
               ENDDO
               DO JLEV = 1,NFLEVG
                 DO JLON = 1,NPROMA
                   ZTT(JLON,JLEV)  = ZT1(JLON,JGL,JLEV)
                   ZUA1(JLON,JLEV)  = ZU1(JLON,JGL,JLEV)
                   ZVA1(JLON,JLEV)  = ZV1(JLON,JGL,JLEV)
                   ZUA1L(JLON,JLEV)  = ZU1L(JLON,JGL,JLEV)
                   ZVA1L(JLON,JLEV)  = ZV1L(JLON,JGL,JLEV)
                   ZVOR(JLON,JLEV) = ZV1L(JLON,JGL,JLEV) - ZU1M(JLON,JGL,JLEV)
                   ZDIVT(JLON,JLEV) = ZU1L(JLON,JGL,JLEV) + ZV1M(JLON,JGL,JLEV)
                   IF (LNHDYN) THEN
                      ZPDA1(JLON,JLEV)=ZPD1(JLON,JGL,JLEV)
                      ZVERD(JLON,JLEV)=ZVD1(JLON,JGL,JLEV)
                   ENDIF
                 ENDDO
               ENDDO
! get half-level pressures
               CALL GPPREH(NPROMA,1,NPROMA,NFLEVG,VALH,VBH,ZPREH)
! get the logarithmic thickness
               CALL  GPXYB(NPROMA,1,NPROMA,NFLEVG,VDELB,VC,&
            &            ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,&
            &            ZRTGR,ZRPRE,ZRPP)
! get level pressure pi
               CALL GPPREF(NPROMA,1,NPROMA,NFLEVG,VALH,VBH,ZALPH,ZPREH,ZPREF)
! true pressure
               IF (LNHDYN ) THEN
                 DO JLEV=1,NFLEVG
                   DO JLON = 1,NPROMA
                     ZPTRUE(JLON,JLEV) = ZPREF(JLON,JLEV) + ZPD1(JLON,JGL,JLEV)
                   ENDDO
                 ENDDO
               ELSE
                 DO JLEV=1,NFLEVG
                   DO JLON = 1,NPROMA
                     ZPTRUE(JLON,JLEV) = ZPREF(JLON,JLEV)
                   ENDDO
                 ENDDO
               ENDIF
! get geopotential                    
       CALL GPGEO(NPROMA,1,NPROMA,NFLEVG,ZPHI,ZPHIF,ZTT,ZRR,ZLNPR,ZALPH)
! get half-level geopotential gradient                    
               DO JLON = 1,NPROMA
                  ZPHIL(JLON,NFLEVG)=ZOROGL(JLON,JGL)
                  ZPHIM(JLON,NFLEVG)=ZOROGM(JLON,JGL)
               ENDDO
               DO JLEV=NFLEVG,1,-1
                 DO JLON = 1,NPROMA
                   ZGT=ZTT(JLON,JLEV)*RD*VC(JLEV)*ZRPP(JLON,JLEV)
                   ZPHIL(JLON,JLEV-1)= ZPHIL(JLON,JLEV)&
                  &+ZLNPR(JLON,JLEV)*ZT1L(JLON,JGL,JLEV)*RD&
                  &-ZGT*ZPS1L(JLON,JGL)
                   ZPHIM(JLON,JLEV-1)= ZPHIM(JLON,JLEV)&
                  &+ZLNPR(JLON,JLEV)*ZT1M(JLON,JGL,JLEV)*RD&
                  &-ZGT*ZPS1M(JLON,JGL)
                 ENDDO
               ENDDO
! get half-level winds                    
               CALL GPHLWI(NPROMA,1,NPROMA,ZLNPR,ZALPH,ZWW)
               CALL GPHLUV(NPROMA,1,NPROMA,ZUA1,ZVA1,ZLHU,ZLHV,ZWW &
                           &,ZORA1L,ZORA1M,ZDUM,ZDUM,ZDUM &
                           &,ZVOR,ZDIVT,ZUA1L,ZVA1L &
                           &,ZALPH,ZTT,ZRR)
! get pressure vertical velocities                 
               CALL GPCTY(NPROMA,1,NPROMA ,NFLEVG,VDELB,VBH &
                       &,ZUA1  ,ZVA1  ,ZDIVT ,ZDUM ,.FALSE. &
                       &,ZDELP ,ZRDELP,ZLNPR,ZALPH,ZRTGR &
                       &,ZPSA1L,ZPSA1M ,ZEVEL,ZVVEL,ZSDIV &
                       &,ZDIVP)
! get vertical velocity w                 
               CALL VERDIA(NPROMA,NFLEVG,1,NPROMA&
              &    ,ZUA1,ZVA1,ZDIVT,ZVOR,ZVVEL,ZUA1L,ZVA1L&
     &             ,ZPHIL,ZPHIM,ZLHU,ZLHV,ZORA1L,ZORA1M&
     &             ,ZLNPR,ZTT,ZRR,ZKAPPA&
     &             ,ZVERD,ZWVEL)

               IF ( LINTERPOL ) THEN
! interpolate to z-levels
                CALL ZUZU(NPROMA,1,NPROMA,NFLEVG,NLEVZ&
     &              ,ZUA1,ZVA1,ZWVEL,ZPREH,ZPTRUE,ZTT,ZPHI,ZPHIF&
     &              ,ZUA2,ZVA2,ZWA2,ZPREA2,ZTA2,ZTHEA2,ZZLEV&
     &              ,RSP00)
                DO JLEV = 1,NLEVZ
                  DO JLON = 1,NPROMA
                   ZU2(JLON,JGL,JLEV) = ZUA2(JLON,JLEV)
                   ZV2(JLON,JGL,JLEV) = ZVA2(JLON,JLEV)
                   ZT2(JLON,JGL,JLEV) = ZTA2(JLON,JLEV)
                   ZW2(JLON,JGL,JLEV) = ZWA2(JLON,JLEV)
                   ZTHE2(JLON,JGL,JLEV) = ZTHEA2(JLON,JLEV)
                   ZPRES2(JLON,JGL,JLEV) = ZPREA2(JLON,JLEV)
                  ENDDO
                ENDDO
                DO JLEV = 1,NFLEVG
                  DO JLON = 1,NPROMA
                    ZOMEG2(JLON,JGL,JLEV) = ZVVEL(JLON,JLEV)*ZPREF(JLON,JLEV)
                  ENDDO
                ENDDO

             ELSE  
! no interpolation
               DO JLEV = 1,NFLEVG
                 ZU2(:,:,JLEV) = ZU1(:,:,JLEV)
                 ZV2(:,:,JLEV) = ZV1(:,:,JLEV)
                 ZT2(:,:,JLEV) = ZT1(:,:,JLEV)
                 DO JLON = 1,NPROMA 
                   ZW2(JLON,JGL,JLEV) = ZWVEL(JLON,JLEV)
                   ZPRES2(JLON,JGL,JLEV) = ZPTRUE(JLON,JLEV)
                   ZTHE2(JLON,JGL,JLEV) = ZT1(JLON,JGL,JLEV)*(RSP00/ZPTRUE(JLON,JLEV))**RKAPPA
                   ZOMEG2(JLON,JGL,JLEV) = ZVVEL(JLON,JLEV)*ZPREF(JLON,JLEV)
                 ENDDO
               ENDDO

             ENDIF 

! konec cyklu NPROMA
             ENDDO

!
!  7. PREPARE OUTPUT FILE
!  ----------------------

       JLEV = ILKUK
       IF ( LINTERPOL ) THEN
         WRITE(0,*) 'horizontal cross-section is at level z = ',ZZLEV(JLEV)
       ELSE
         WRITE(0,*) 'horizontal cross-section is at model level',ILKUK
       ENDIF
!
       OPEN(9,FILE='gmt.W.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX 
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
     &         ZW2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.U.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
     &         ZU2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.V.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
     &         ZV2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.TH.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX 
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
     &         ZTHE2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)

       OPEN(9,FILE='gmt.T.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
     &         ZT2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)

!
!      OPEN(9,FILE='gmt.omeg.dat',STATUS='UNKNOWN')
!      DO JGL=1,NDGUX 
!        DO JLON=1,NDLUX
!           WRITE(9,'(I5,I5,F18.12)') JLON,JGL,&
!    &         ZOMEG2(JLON,JGL,JLEV)
!        ENDDO
!      ENDDO
!      CLOSE(9)
!
!       OPEN(9,FILE='gmt.uv.dat',STATUS='UNKNOWN')
!       DO JGL=1,NDGUX 
!         DO JLON=1,NDLUX
!            WRITE(9,'(I5,I5,F18.12,F18.12)') JLON,JGL,&
!     &         ZU1(JLON,JGL,NFLEVG), ZV1(JLON,JGL,NFLEVG)
!         ENDDO
!       ENDDO
!       CLOSE(9)
!
       OPEN(9,FILE='gmt.pres.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX 
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.2)') JLON,JGL,&
     &         ZPRES2(JLON,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
! vertikalni rezy
!
       ZOROG(:,:) = ZOROG(:,:)/RG
       OPEN(9,FILE='gmt.orogxy.dat',STATUS='UNKNOWN')
       DO JGL=1,NDGUX
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.10)') JLON,JGL,&
     &         ZOROG(JLON,JGL)
         ENDDO
       ENDDO
       CLOSE(9)
!
       ZOROG(:,:) = ZOROG(:,:)/RDELZ
       OPEN(9,FILE='gmt.orogx.dat',STATUS='UNKNOWN')
         DO JLON=1,NDLUX
            WRITE(9,'(I5,F18.12)') JLON,&
     &         ZOROG(JLON,NY)
         ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.orogy.dat',STATUS='UNKNOWN')
         DO JGL=1,NDGUX
            WRITE(9,'(I5,F18.12)') JGL,&
     &         ZOROG(NX,JGL)
         ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.orog.diag.dat',STATUS='UNKNOWN')
         DO JGL=1,NDGUX
            WRITE(9,'(I5,F18.12)') JGL,&
     &         ZOROG(JGL,NDGUX-JGL+1)
         ENDDO
       CLOSE(9)

!
       OPEN(9,FILE='gmt.THxz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JLON=1,NDLUX 
            WRITE(9,'(I5,I5,F18.12)') JLON,IL,&
     &         ZTHE2(JLON,NY,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.THyz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX 
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZTHE2(NX,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.TH.diag.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZTHE2(JGL,NDGUX-JGL+1,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.Txz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,IL,&
     &         ZT2(JLON,NY,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.Tyz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZT2(NX,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.T.diag.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZT2(JGL,NDGUX-JGL+1,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.wxz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JLON=1,NDLUX 
            WRITE(9,'(I5,I5,F18.12)') JLON,IL,&
     &         ZW2(JLON,NY,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.wyz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX 
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZW2(NX,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.w.diag.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZW2(JGL,NDGUX-JGL+1,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.uxz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,IL,&
     &         ZU2(JLON,NY,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.uyz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZU2(NX,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.u.diag.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZU2(JGL,NDGUX-JGL+1,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.vxz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JLON=1,NDLUX
            WRITE(9,'(I5,I5,F18.12)') JLON,IL,&
     &         ZV2(JLON,NY,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.vyz.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZV2(NX,JGL,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
       OPEN(9,FILE='gmt.v.diag.dat',STATUS='UNKNOWN')
       DO JLEV=NLEVZ,1,-1
         IL = NLEVZ - JLEV +1
         ZZKM  = ZZLEV(JLEV)/1000._jprb
         DO JGL=1,NDGUX
            WRITE(9,'(I5,I5,F18.12)') JGL,IL,&
     &         ZV2(JGL,NDGUX-JGL+1,JLEV)
         ENDDO
       ENDDO
       CLOSE(9)
!
      PRINT*,'ACAD POS  ENDS.'

      RETURN
      END
