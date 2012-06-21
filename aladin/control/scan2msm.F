      SUBROUTINE SCAN2MSM (CDCONF,KWORK,KDIM2FP1,PSLBUF1,PSLBUF2,
     &                     KOBB1,POBBUF1,PFPBUF1,PFPBUF2)

!**** *SCAN2MSM* - Multi tasking interface to computations in grid-point space

!     Purpose.     Multi tasking interface to computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MSM (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KWORK  - size of work array for F.T.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   
!                  SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
!                  SC2GTP  - get pole values
!                  FTINVH  - inverse Fourier tranform
!                  CPG     - non-lagged part of grid point computations
!                  CPG2    - non-lagged part of grid point computations (2D)
!                  RADDRV  - radiation driver routine
!                  CPGLAG  - lagged part of grid point computations
!                  CPG2LAG - lagged part of grid point computations (2D)
!                  POS     - post-processing
!                  COBS    - non-lagged part of obs. computations
!                  COBSLAG - lagged part of obs. computations
!                  CAPOTX  - IO analysis CANARI
!                  FTDIRH  - direct Fourier transform
!                  INCINT  - increment under lock
!                  TSKVAL  - get task number
!                  QNEGHYP - confine humidity to physical quantity

!     Aladin Externals:
!     -----------------
!                  EXTX   - Extention to extra columns (East-West) (LSLAG)
!                 *ESTRCP*  copy of NH grid point arrays to 'GPNH' table
!                  GNHSIM   Iterative part of GP computation in NH dyn.
!                  GNHSIMLAG Lagged iterative part of GP computation in NH dyn.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 01-04-91
!        92-02-31 B.Heckley, D.Vasiljevic and M.Hamrud   io scheme
!        93-04-13 L.Labbe     new interface for SC2CGAP
!        93-11-19 M.Hamrud    use only one Fourier file
!        94-01-11 F.Rabier    obs comparisons before grid-point computations
!        94-04-05 R.El Khatib Full-POS implementation
!        94-05-11 C.Temperton Spectral RT option
!        94-05-18 J.N.Thepaut Humidity control in var. job
!        94-06-20 M.Hamrud    upper air grid-point file
!        93-11-10 R.EL Khatib Non hydrostatic variables
!        95-01-20 T.Bergot    additive argument to VPOS
!        95-12-07 F.Bouttier  change COBSLAG interface
!        95-12-13 R.EL Khatib No poles rows in post-processing
!        96-03-25 M. Fisher   Added call to VEC2GP
!        96-02-20 L. Isaksen  Trajectory handling in MP version
!        96-03    A. Untch    grid-point prognostic ozone (EC)
!        96-12-18 M. Fisher   Calls to SUSHFCE and SUSEPFCE
!        97-02    H. Jarvinen (cloud variables)
!        97-03    K. Yessad   parallelisation of FULL-POS
!        97-04-04 M.Janiskova spectral transforms for radiation coefficients
!        97-06-05 G.Mozdzynski New semi-lagrangian communication
!        97-10-09 F.Taillefer Added array ESIG in COBS calls
!        97-06-02 R.El Khatib 3 NH fields
!        97-12-02 P.Le Moigne cdconf(3:3)='2' in case of canari and Aladin
!        98-02-10 F.Taillefer change of CANARI data flux (CAPOTX call)
!        97-12-18 E. Holm     Ozone included in assimilation/Eulerian model

!        98-06-09 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGUN    ,NDGUX    ,
     &            NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            NFGPUA   ,NGTC     ,NG2D0    ,NG2D1    ,NG3D0    ,
     &            NG3D1    ,NG2D5    ,NG3D5    ,NGT0     ,NGT1     ,
     &            NPROMV   ,LGPUA    ,LSPQ     ,LSPO3    ,NFPGT0B  ,
     &            NDLUN    ,NDLUX    ,NFGPNH   ,NDGUNL   ,NDGUXL   ,
     &            NDSUR1
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LIOGPUA  ,LSLAG    ,
     &            LRPOLE   ,LMLTTH   ,LFPOS    ,LSPRT    ,LOBS     ,
     &            LOBSC1   ,LOBSREF  ,LMESSP   ,LRETC    ,LWRTC    ,
     &            LNHDYN   ,LELAM    ,LIOGPP   ,LRUBC
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMUL   , ONLY : M        ,MLAT
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGPP   ,
     &            NPCKFGP  ,NEXPBGP
      USE YEMIOS   , ONLY : NIOGPNH  ,NPCKFGN  ,NEXPBGN
      USE YOMDYN   , ONLY : NSITER
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,
     &            RATATH   ,RATATX   ,NSTAGP   ,NLOEN
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,
     &            GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM    ,
     &            OROGLL   ,OROGMM   ,OROGLM   ,GAW      ,GELAT
      USE YOMJG    , ONLY : FGMWNE   ,MAPMOCV
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSC2EV   ,
     &            NSC2EVO  ,NSC2EVH  ,NSLWIDE  ,NSLB1    ,NSLB2    ,
     &            NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,NSLBR    ,NFPB1    ,
     &            NFPB2    ,NFPWIDE  ,NOBB1    ,NBFPOB1  ,NBFPSL1
      USE YEMGNHB  , ONLY : NLENGNB  ,GPNHBUF  ,NSTAGNB
      USE YOMVRTL  , ONLY : L801TL
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMDPHY  , ONLY : NGP
      USE YOMFPC   , ONLY : CFPFMT   ,NFPCLI   ,FPBL     ,LFPUVDZ  ,
     &            LFPUVKP  ,LFPQ     ,LSNOWI   ,LSNOWO
      USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
      USE YOMFP4   , ONLY : NGT1FP   ,NAUXFPB  ,NGT0FPB  ,NDYNFPB  ,
     &            NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMVPOS  , ONLY : XFPLEV   ,NLEVSCVA ,NLVPUMOM ,NLVPDIVE ,
     &            NLVPKHI  ,NLVPVMOM ,NLVPTEMP ,NLVPGEOP ,NLVPVVEL ,
     &            NLVPSHUM ,NLVPRHUM ,NLVPLWAT ,NLVPSNOW ,NLVPCLFR ,
     &            NLVPVORT ,NLVPPSI  ,NLVPTETA ,NLVPTHPW ,NLVPWIND ,
     &            NLVPEPTH ,NLVPABSV ,NLVPSTDF ,NLVPSHDF ,NLVPPOTV ,
     &            NLVPWEPV ,NLVPPRES ,NLVPSCVA ,NLVPUA01 ,NLVPUA02 ,
     &            NLVPUA03 ,NLVPUA04 ,NLVPUA05 ,NLVPUA06 ,NLVPUA07 ,
     &            NLVPUA08 ,NLVPUA09 ,NLVPUA10 ,NLVPUA11 ,NLVPUA12 ,
     &            NLVPUA13 ,NLVPUA14 ,NLVPUA15 ,NLVPUA16 ,NLVPPDEP ,
     &            NLVPVDIV ,NLVPWVEL ,
     &            NLEVUMOM ,
     &            NLEVTEMP ,NLEVGEOP ,NLEVWIND ,NLEVSHUM ,NLEVRHUM ,
     &            NLEVLWAT ,NLEVSNOW ,NLEVCLFR ,NLEVDIVE ,NLEVPSI  ,
     &            NLEVTETA ,NLEVTHPW ,NLEVVVEL ,NLEVEPTH ,NLEVABSV ,
     &            NLEVSTDF ,NLEVSHDF ,NLEVPOTV ,NLEVWEPV ,NLEVVORT ,
     &            NLEVKHI  ,NLEVPRES ,NLEVUA01 ,NLEVUA02 ,NLEVUA03 ,
     &            NLEVUA04 ,NLEVUA05 ,NLEVUA06 ,NLEVUA07 ,NLEVUA08 ,
     &            NLEVUA09 ,NLEVUA10 ,NLEVUA11 ,NLEVUA12 ,NLEVUA13 ,
     &            NLEVUA14 ,NLEVUA15 ,NLEVUA16 ,NLEVPDEP ,NLEVVDIV ,
     &            NLEVWVEL ,
     &            NXFPLEV  ,LFPMSLP  ,LFPWWS   ,
     &            LFPSP    ,LFPORO   ,LFPGM    ,LFPFOL   ,LFPSU1   ,
     &            LFPSU2   ,LFPSU3   ,LFPSU4   ,LFPSU5   ,LFIT2    ,
     &            LFIT3
      USE YOMRINC  , ONLY : LNEGHYP
      USE PTRFPB2  , ONLY : NFPVT0
      USE YOERAD   , ONLY : NRADFR
      USE YOEPHY   , ONLY : LEPHYS   ,LERADI   ,LAGPHY
      USE YOMPHY   , ONLY : LMPHYS
      USE YOMMP    , ONLY : NPSP
      USE YOMMPAUX , ONLY : TIMARI
      USE YOMLEG   , ONLY : RSQM2
      USE YOMFPT0  , ONLY : FPTS0
      USE YOMSTOPH , ONLY : RSTOPHU  ,RSTOPHV  ,RSTOPHT  ,RSTOPHQ
      USE YOMPM3A  , ONLY : NKVERT
      USE QASSET   , ONLY : ESIG
      USE QAGPSF   , ONLY : RSGPHI   ,RSGHUM   ,RCAPER
      USE QALORI   , ONLY : QCAGUE
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL(L)

      CHARACTER*9 CDCONF
      REAL PSLBUF1(NPROMA,NFLDSLB1,NSLB1)
      REAL PSLBUF2(NPROMA,NFLDSLB2,NSLB2)
      REAL POBBUF1(NPROMA,NFLDOBB1,KOBB1)
      REAL PFPBUF1(NPROMA,KDIM2FP1,NFPB1)
      REAL PFPBUF2(NPROMA,NFPVT0,NFPB2)
      REAL ZWORK(KWORK)
      REAL ZQT0(NPROMV,NFLEVG),ZTT0(NPROMV,NFLEVG)
      REAL ZGT0(NPROMA,NGT0+NFGPUA)
      REAL ZGT1(NPROMA,NGT1+NFGPUA)
      REAL ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5)
      REAL ZGTC(NPROMA,NGTC)
      REAL ZPARFP1(KDIM2FP1), ZPARFP2(NFPVT0)
      REAL ,ALLOCATABLE :: ZGPNH(:,:)

      REAL,DIMENSION(:,:),ALLOCATABLE :: ZUT,ZVT,ZTT,ZQT,ZZGP,ZGP
      REAL,DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU
      REAL,DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
      REAL,DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM
      REAL,DIMENSION(:,:,:),ALLOCATABLE :: ZCAPER

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "user_clock.h"
      END INTERFACE

      IF (LMESSP) CALL ABOR1('SCAN2MSM: ERROR !! LMESSP=.TRUE.')

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1   INITIAL SETUP
! These indices may remain un-defined if corresponding fields
! are not allocated.
      IQT0=1
      IO3T0=1
      ILT0=1
      IIT0=1
      IAT0=1
      IQT1=1
      IO3T1=1
      ILT1=1
      IIT1=1
      IAT1=1
      IQT5=1
      IO3T5=1
      ILT5=1
      IIT5=1
      IAT5=1

      INHD=0
      ZGT0=0.
      ZGT1=0.
      LLNSIA=LNHDYN.AND.NSITER.GT.0.AND.CDCONF(4:4).EQ.'A'
      LLNSIN=(LNHDYN.OR.LRUBC).AND.CDCONF(4:4).EQ.'N'
      IF (LNHDYN.OR.LRUBC) THEN
        ALLOCATE(ZGPNH(NPROMA,NFGPNH))
        IGPNH= 1
        IGPN3Y = IGPNH
        IGPNRR = IGPN3Y+NFLEVG
        IGPNGL = IGPNRR+NFLEVG
        IGPNGM = IGPNGL+NFLEVG
        IGPNWW = IGPNGM+NFLEVG
        ZGPNH=1.
        INHD=1
      ENDIF

      CALL INI1SCAN2M(CDCONF,NCONF,LLDERR,LL2D,LLVFP,LLHFP,LLJGNR)

      LLRETC=(.NOT.LAGPHY).AND.(CDCONF(3:3).EQ.'A'
     &       .OR.CDCONF(2:2).EQ.'E').AND.LRETC
      LLWRTC0=(.NOT.LAGPHY).AND.(CDCONF(3:3).EQ.'A')
     &        .AND.(NSTEP.EQ.0).AND.LWRTC
      LLWRTC=(.NOT.LAGPHY).AND.(CDCONF(3:3).EQ.'A').AND.LWRTC

!*       1.2   CONDITIONNAL ARRAYS ALLOCATION (for OI)

      IF (CDCONF(6:6).EQ.'1') THEN
        ALLOCATE(ZUT(NPROMA,NFLEVG))
        ALLOCATE(ZVT(NPROMA,NFLEVG))
        ALLOCATE(ZTT(NPROMA,NFLEVG))
        ALLOCATE(ZQT(NPROMA,NFLEVG))
        ALLOCATE(ZPS(NPROMA))
        ALLOCATE(ZGP(NPROMA,NGP))
        ALLOCATE(ZZGP(NPROMA,NGP))
        ALLOCATE(ZRCORI(NPROMA))
        ALLOCATE(ZGM(NPROMA))
        ALLOCATE(ZGELAT(NPROMA))
        ALLOCATE(ZGELAM(NPROMA))
        ALLOCATE(ZGNORDL(NPROMA))
        ALLOCATE(ZGNORDM(NPROMA))
        ALLOCATE(ZGEMU(NPROMA))
        ALLOCATE(ZCAGUE(2,NPROMA))
        ALLOCATE(ZESIG(2*NFLEVG+1,NPROMA))
        ALLOCATE(ZSGPHI(NFLEVG,NPROMA))
        ALLOCATE(ZSGHUM(NFLEVG,NPROMA))
        ALLOCATE(ZCAPER(3,NKVERT,NPROMA))
        CALL TSKVAL(ITASK,IGPTSK)
      ENDIF

!*       1.3   LOOP CONTROL

 130  CONTINUE
      IMLAT=INCINT(MLAT,1)

!*       1.4   MULTI TASKING TRACE HISTORY

      IF (LMLTTH) THEN
        CALL BUFUSER(74,IMLAT)
      ENDIF

!    -------------------------------------------------------------------
!*       2.    READ IN FOURIER DATA, PERFORM INVERSE FOURIER TRANSFORM.
!              -------------------------------------------------------

      IF (CDCONF(3:3).EQ.'A'.OR.CDCONF(3:3).EQ.'B') THEN
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT0,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D0*NFLEVL+NG2D0*NPSP,NGT0+NFGPUA,1)
      ELSEIF (CDCONF(3:3).EQ.'P') THEN
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT0,
     &              ZGTC,ISTROW,IENDROW,NFPGT0B,NGT0+NFGPUA,1)
      ELSEIF (CDCONF(3:3).EQ.'C' .OR. CDCONF(3:3).EQ.'D') THEN
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT5,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,
     &              1)
      ELSEIF (CDCONF(3:3).EQ.'1'.OR.CDCONF(3:3).EQ.'2') THEN
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT1,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D1*NFLEVL+NG2D1*NPSP,NGT1+NFGPUA,1)
      ENDIF

!    -------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

      IF (IMLAT.LE.NSLBR) THEN

!*       3.1   COMPUTE ADRESSES

        IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
          IF (CDCONF(3:3).EQ.'A'.OR.CDCONF(3:3).EQ.'B') THEN
            CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &       ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &       ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &       ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &       ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL
     &       ,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
          ELSEIF (CDCONF(3:3).EQ.'C' .OR. CDCONF(3:3).EQ.'D') THEN
            CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L
     &       ,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5
     &       ,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L
     &       ,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M
     &       ,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL
     &       ,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
          ELSEIF (CDCONF(3:3) .EQ. '1'.OR. CDCONF(3:3) .EQ. '2') THEN
            CALL SC2CGAP(IVORT1,IDIVT1,IUT1,IVT1,IUT1L,IVT1L
     &       ,IHVT1,ITT1,IQT1,IO3T1,ILT1,IIT1,ISPD1,ISVD1
     &       ,IHVT1L,ITT1L,IQT1L,IO3T1L,ILT1L,IIT1L,ISPD1L,ISVD1L
     &       ,IHVT1M,ITT1M,IQT1M,IO3T1M,ILT1M,IIT1M,ISPD1M,ISVD1M
     &       ,ISVT1,ISVT1L,ISVT1M,ISPT1,ISPT1L,ISPT1M,INUL,IAT1,INUL
     &       ,INUL,INUL,IFLDSGT1,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

          ELSEIF (CDCONF(3:3) .EQ. 'P') THEN
            IFLDSGT0=NGT0FPB
            IFLDSFLT=NGT0FPB
          ENDIF
          IF (LLRETC.OR.LLWRTC) THEN
            CALL SC2CGAPTC(IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N
     &       ,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C
     &       ,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N
     &       ,ICOR,IAC
     &       ,IFLDSGTC)
            IFLDSFLTTC=IFLDSGTC
          ELSE
            IFLDSGTC=0
            IFLDSFLTTC=0
          ENDIF
        ENDIF

!*       3.2   READ UPPER AIR GRIDPOINT FILE

        IF (NSLBCT(3,IMLAT) .EQ. 1 .AND. LGPUA.AND..NOT.LLHFP
     &      .AND.CDCONF(4:4).NE.'N') THEN
          IPCT  = IMLAT
          IST =NCIST(ISTROW)
          IEND=NCIEND(IENDROW)
          CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &               ,GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA
     &               ,IST,IEND,NPCKFGU,NEXPBGU,ZGT0(1,IFLDSGT0+1))
        ENDIF

!*       3.24  READ NON HYDROSTATIC GRIDPOINT FILE

        IF (NSLBCT(3,IMLAT) .EQ. 1 .AND. LLNSIN .AND. .NOT. LRUBC) THEN
          IPCT = IMLAT
          LLIOGPN = .FALSE.
          IST =NCIST(ISTROW)
          IEND=NCIEND(IENDROW)
          CALL SC2RDG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA
     &               ,GPNHBUF,NLENGNB,NSTAGNB(IPCT),1,LLIOGPN
     &               ,IST,IEND,NPCKFGN,NEXPBGN,ZGPNH(1,1))
        ENDIF

!*       3.25  CONVERSION OF TTx ARRAY FROM 'TV' TO T

        IF (LSPRT) THEN
          IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
            IF (LRPOLE) THEN
              ISTROW=MAX(0,NSLBCT(1,IMLAT))
              IENDROW=MIN(NDGL+1,NSLBCT(2,IMLAT))
            ELSE
              ISTROW=MAX(1,NSLBCT(1,IMLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
            ENDIF
            IF (CDCONF(3:3).EQ.'A'.OR.CDCONF(3:3).EQ.'B') THEN
              CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM
     &                   ,ZGT0(1,ITT0),ZGT0(1,IQT0)
     &                   ,ZGT0(1,ILT0),ZGT0(1,IIT0))
            ELSEIF (CDCONF(3:3).EQ.'C'.OR.CDCONF(3:3).EQ.'D') THEN
              CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM
     &                   ,ZGT5(1,ITT5),ZGT5(1,IQT5)
     &                   ,ZGT5(1,ILT5),ZGT5(1,IIT5))
            ELSEIF (CDCONF(3:3).EQ.'1'.OR.CDCONF(3:3).EQ.'2') THEN
              CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM
     &                   ,ZGT1(1,ITT1),ZGT1(1,IQT1)
     &                   ,ZGT1(1,ILT1),ZGT1(1,IIT1))
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       3.3   COMPARISON WITH OBSERVATIONS.

      IF (CDCONF(6:6).EQ.'V'.OR.CDCONF(6:6).EQ.'C'.OR.
     &    CDCONF(6:6).EQ.'F') THEN
        IF (IMLAT.GE.NDGSA .AND. IMLAT.LE.NSLBR) THEN
          IF (NSLBCT(3,IMLAT) .EQ. 1) THEN

!*       3.3.1 NON-LAGGED PART OF COMPUTATIONS

            IOFF=NSTAGP(NSLBCT(1,IMLAT))
            IF (CDCONF(6:6) .EQ. 'C') THEN
              CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,POBBUF1
     &                 ,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)
     &                 ,GM(IOFF),OROG(IOFF),RCORI(IOFF)
     &                 ,ZGT1(1,IUT1),ZGT1(1,IVT1)
     &                 ,ZGT1(1,ITT1),ZGT1(1,IQT1),ZGT1(1,IO3T1)
     &                 ,ZGT1(1,ISPT1)
     &                 ,ZGT1(1,ILT1),ZGT1(1,IIT1),ZGT1(1,IAT1))
            ELSE
              IF (LOBS) THEN
                IF (LOBSC1 .OR. LOBSREF) THEN
                  IF (LOBSREF.AND.LNEGHYP) THEN
                    CALL COPPZ(ISTROW,IENDROW,1,IDUM
     &                        ,ZGT0(1,IQT0),ZGT0(1,ITT0)
     &                        ,ZQT0,ZTT0)
                    CALL QNEGHYP(ISTROW,IENDROW,1,IDUM
     &                          ,ZGT0(1,IQT0),ZGT0(1,ITT0)
     &                          ,ZGT0(1,ISPT0))
                  ENDIF
                  CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,POBBUF1
     &                     ,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)
     &                     ,GM(IOFF),OROG(IOFF),RCORI(IOFF)
     &                     ,ZGT0(1,IUT0),ZGT0(1,IVT0)
     &                     ,ZGT0(1,ITT0),ZGT0(1,IQT0),ZGT0(1,IO3T0)
     &                     ,ZGT0(1,ISPT0)
     &                     ,ZGT0(1,ILT0),ZGT0(1,IIT0),ZGT0(1,IAT0))
                  IF (LOBSREF.AND.LNEGHYP) THEN
                    CALL COPPZ(ISTROW,IENDROW,1,IDUM
     &                        ,ZQT0,ZTT0
     &                        ,ZGT0(1,IQT0),ZGT0(1,ITT0))
                  ENDIF
                ELSE
                  IF (LNEGHYP) THEN
                    CALL QNEGHYP(ISTROW,IENDROW,1,IDUM
     &                          ,ZGT5(1,IQT5),ZGT5(1,ITT5)
     &                          ,ZGT5(1,ISPT5))
                  ENDIF
                  CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,POBBUF1
     &                     ,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)
     &                     ,GM(IOFF),OROG(IOFF),RCORI(IOFF)
     &                     ,ZGT5(1,IUT5),ZGT5(1,IVT5)
     &                     ,ZGT5(1,ITT5),ZGT5(1,IQT5),ZGT5(1,IO3T5)
     &                     ,ZGT5(1,ISPT5)
     &                     ,ZGT5(1,ILT5),ZGT5(1,IIT5),ZGT5(1,IAT5))
                ENDIF
              ENDIF
            ENDIF

            IF (LMLTSK  .AND.  NSLWIDE.NE.0) THEN
              DO JLAT = ISTROW,IENDROW
                CALL EVPOST(NSC2EVO(JLAT))
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       3.3.3 LAGGED PART, WAIT EVENTS.

      IF (CDCONF(6:6).EQ.'V'.OR.CDCONF(6:6).EQ.'C'.OR.
     &    CDCONF(6:6).EQ.'F') THEN
        IMLATLAG = IMLAT-NSLWIDE
        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            ISTROWL = MAX(1,NSLBCT(1,IMLATLAG))
            IENDROWL= MIN(NDGL,NSLBCT(2,IMLATLAG))
            IF (LMLTSK .AND. NSLWIDE.NE.0) THEN
              DO JLAT = 1 , MIN(NDGL,IENDROWL+NSLWIDE)
                CALL EVWAIT(NSC2EVO(JLAT))
              ENDDO
            ENDIF

!*       3.3.4 LAGGED PART OF COMPUTATIONS.

            IF (LOBS.AND.IENDROWL.GE.NDGUN.AND.ISTROWL.LE.NDGUX) THEN
              IF ( LELAM ) THEN
                 CALL EXTX(ISTROWL,IENDROWL,NOBB1,NFLDOBB1,
     &                     NBFPOB1,POBBUF1)
              ENDIF
              CALL COBSLAG(ISTROWL,IENDROWL,NPROMA,.FALSE.,POBBUF1)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      IF (IMLAT.LE.NSLBR) THEN
        IF (NSLBCT(3,IMLAT) .EQ. 1) THEN

!*       3.4   NON-LAGGED PART OF GRID-POINT COMPUTAIONS

          IF (CDCONF(4:4).NE.'0') THEN
            IOFF=NSTAGP(NSLBCT(1,IMLAT))
            IF (.NOT.LL2D) THEN
              IF ((IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL.AND.
     &            CDCONF(4:4).NE.'N').OR.
     &            NCONF.EQ.401.OR.NCONF.EQ.501.OR.
     &            NCONF.EQ.601.OR.
     &            (NCONF.EQ.801.AND..NOT.L801TL)) THEN
                CALL CPG(CDCONF(4:4),ISTROW,IENDROW,IDUM,1,IDUM,KWORK
     &                ,ZWORK,IMLAT,PSLBUF1,PSLBUF2
     &                ,RCORI(IOFF),GEMU(IOFF),GSQM2(IOFF),GELAM(IOFF)
     &                ,GESLO(IOFF),GECLO(IOFF),GM(IOFF),RATATH(IOFF)
     &                ,RATATX(IOFF),RSQM2(IOFF),GOMVRL(IOFF)
     &                ,GOMVRM(IOFF),GNORDL(IOFF),GNORDM(IOFF)
     &                ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF)
     &                ,OROGMM(IOFF),OROGLM(IOFF)
     &                ,ZGT0(1,IVORT0),ZGT0(1,IDIVT0),ZGT0(1,IUT0)
     &                ,ZGT0(1,IVT0)  ,ZGT0(1,ITT0)  ,ZGT0(1,IQT0)
     &                ,ZGT0(1,IO3T0) ,ZGT0(1,ILT0)  ,ZGT0(1,IIT0)
     &                ,ZGT0(1,ISPD0),ZGT0(1,ISVD0)  ,ZGT0(1,ISVT0) 
     &                ,ZGT0(1,ISPT0)
     &                ,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L) ,ZGT0(1,ITT0L)
     &                ,ZGT0(1,IQT0L) ,ZGT0(1,IO3T0L),ZGT0(1,ILT0L) 
     &                ,ZGT0(1,IIT0L) ,ZGT0(1,ISPD0L),ZGT0(1,ISVD0L)
     &                ,ZGT0(1,ISVT0L),ZGT0(1,ISPT0L)
     &                ,ZGT0(1,ITT0M) ,ZGT0(1,IQT0M) ,ZGT0(1,IO3T0M)
     &                ,ZGT0(1,ILT0M) ,ZGT0(1,IIT0M) ,ZGT0(1,ISPD0M)
     &                ,ZGT0(1,ISVD0M),ZGT0(1,ISVT0M),ZGT0(1,ISPT0M)
     &                ,ZGT0(1,IAT0)  ,ZGT0(1,IEVT0)
     &                ,ZGTC(1,IRAB3C),ZGTC(1,IRAB4C)
     &                ,ZGTC(1,IRAB6C),ZGTC(1,IRAB3N)
     &                ,ZGTC(1,IRAB4N),ZGTC(1,IRAB6N)
     &                ,ZGTC(1,IRAT1C),ZGTC(1,IRAT2C)
     &                ,ZGTC(1,IRAT3C),ZGTC(1,IRAT4C)
     &                ,ZGTC(1,IRAT5C),ZGTC(1,IRAT1N)
     &                ,ZGTC(1,IRAT2N),ZGTC(1,IRAT3N)
     &                ,ZGTC(1,IRAT4N),ZGTC(1,IRAT5N)
     &                ,ZGTC(1,ICOR),ZGTC(1,IAC))


                  IF (LELAM.AND.LSLAG) THEN
                    CALL EXTX(ISTROW,IENDROW,NSLB1,
     &                       NFLDSLB1,NBFPSL1,PSLBUF1)
                  ENDIF
                  IF (LLNSIA) THEN
                    IPCT=IMLAT
                    LLIOGPN = .FALSE.
                    CALL ESTRCP(ISTROW,IENDROW,1,IDUM
     &                         ,ZGT0(1,ISPD0),ZGT0(1,ISVD0)
     &                         ,ZGT0(1,ISPD0L),ZGT0(1,ISPD0M)
     &                         ,ZGT0(1,ISVD0L),ZGPNH(1,IGPN3Y)
     &                         ,ZGPNH(1,IGPNRR),ZGPNH(1,IGPNGL)
     &                         ,ZGPNH(1,IGPNGM),ZGPNH(1,IGPNWW))
                    IST  = NCIST(ISTROW)
                    IEND = NCIEND(IENDROW)
                    CALL SC2WRG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA
     &                         ,GPNHBUF,NLENGNB,NSTAGNB(IPCT),1,LLIOGPN
     &                         ,IST,IEND,NPCKFGN,NEXPBGN,ZGPNH(1,IGPNH))
                  ENDIF
              ENDIF
              IF (IENDROW.GE.NDGUN.AND.ISTROW.LE.NDGUX.AND.
     &            LLNSIN) THEN
                  CALL GNHSIM(ISTROW,IENDROW,1,IDUM,1
     &             ,GM(IOFF),OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &             ,OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF)
     &             ,ZGT0(1,IUT0)   ,ZGT0(1,IVT0)  ,ZGT0(1,ITT0)
     &             ,ZGT0(1,IQT0)   ,ZGT0(1,IIT0)  ,ZGT0(1,ILT0)
     &             ,ZGT0(1,ISVD0)  ,ZGT0(1,ISPT0) ,ZGPNH(1,IGPN3Y)
     &             ,ZGPNH(1,IGPNRR),ZGPNH(1,IGPNGL)
     &             ,ZGPNH(1,IGPNGM),ZGPNH(1,IGPNWW)
     &             ,PSLBUF2
     &             ,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)
     &             ,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L))
              ENDIF

            ELSE
              CALL CPG2(CDCONF(4:4),ISTROW,IENDROW,IDUM,1
     &                 ,PSLBUF1,PSLBUF2
     &                 ,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)
     &                 ,GOMVRL(IOFF),GOMVRM(IOFF)
     &                 ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &                 ,ZGT0(1,IUT0)  ,ZGT0(1,IVT0)
     &                 ,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L)
     &                 ,ZGT0(1,IDIVT0),ZGT0(1,IVORT0)
     &                 ,ZGT0(1,ISPT0) ,ZGT0(1,ISPT0L)
     &                 ,ZGT0(1,ISPT0M))
            ENDIF

!*       3.5   POST EVENTS.

            IF (LMLTSK .AND. NSLWIDE.NE.0) THEN
              DO JLAT = ISTROW,IENDROW
                CALL EVPOST(NSC2EV(JLAT))
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       3.6   LAGGED PART,WAIT EVENTS.

      IF (CDCONF(4:4).NE.'0') THEN
        IMLATLAG = IMLAT-NSLWIDE
        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
            IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))
            IF (LMLTSK .AND. NSLWIDE.NE.0) THEN
              IF(LSLAG) THEN
                IF (LRPOLE) THEN
                  IGLN=0
                  IGLX=MIN(NDGL+1,IENDROWL+NSLWIDE)
                ELSE
                  IGLN=1
                  IGLX=MIN(NDGL,IENDROWL+NSLWIDE)
                ENDIF
              ELSE
                IF (LRPOLE) THEN
                  IGLN=0
                  IGLX=MIN(NDGL+1,IENDROWL)
                ELSE
                  IGLN=1
                  IGLX=MIN(NDGL,IENDROWL)
                ENDIF
              ENDIF
              DO JLAT = IGLN,IGLX
                CALL EVWAIT(NSC2EV(JLAT))
              ENDDO
            ENDIF

            IF (LLNSIN) THEN
              ZGT1=0.
            ENDIF

!*       3.7   CALCULATE POINTERS TO AND NUMBERS OF GT1-FIELDS

            CALL INI2SCAN2M(CDCONF(8:8),LLHFP,
     &                      IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,
     &                      IIT1,IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,
     &                      IGPUA,IFLDSGT1)

!*       3.8   LAGGED PART OF GRIDPOINT COMPUTATIONS.

            IOFF=NSTAGP(NSLBCT(1,IMLATLAG))
            IF (.NOT.LL2D) THEN
             IF ((IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL.AND.
     &           CDCONF(4:4).NE.'N').OR.
     &           NCONF.EQ.401.OR.NCONF.EQ.501.OR.
     &            NCONF.EQ.601.OR.
     &           (NCONF.EQ.801.AND..NOT.L801TL))  THEN

              LLDIAB= (LMPHYS.OR.LEPHYS) .AND. LAGPHY
              LLADNMI= CDCONF(4:4).EQ.'E' .OR. CDCONF(4:4).EQ.'F'
              IF ( LEPHYS .AND. LAGPHY .AND.
     &             LLDIAB .AND. .NOT.LLADNMI .AND.
     &             LERADI .AND. MOD(NSTEP,NRADFR).EQ.0 ) THEN
                IMLATLAGR=IMLATLAG
                CALL RADDRV(ISTROWL,IENDROWL,KWORK,ZWORK,IMLATLAGR,0
     &                     ,NFLDSLB2,NSLB2,GELAM(IOFF),GEMU(IOFF)
     &                     ,GESLO(IOFF),GECLO(IOFF),PSLBUF2)
              ENDIF

              CALL CPGLAG(CDCONF(4:4),ISTROWL,IENDROWL,IDUM,1,IDUM
     &         ,KWORK,ZWORK,IMLATLAG,NPROMA,PSLBUF1,PSLBUF2
     &         ,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)
     &         ,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)
     &         ,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)
     &         ,RINDX(IOFF),RINDY(IOFF),GAW(IOFF),RSTOPHU(IOFF)
     &         ,RSTOPHV(IOFF),RSTOPHT(IOFF),RSTOPHQ(IOFF)
     &         ,ZGT1(1,IUT1) ,ZGT1(1,IVT1) ,ZGT1(1,ITT1)
     &         ,ZGT1(1,IQT1) ,ZGT1(1,IO3T1),ZGT1(1,ILT1) 
     &         ,ZGT1(1,IIT1) ,ZGT1(1,ISPD1),ZGT1(1,ISVD1)
     &         ,ZGT1(1,ISVT1),ZGT1(1,ISPT1),ZGT1(1,IAT1) 
     &         ,ZGT1(1,IVVELPP), ZGT1(1,ITPP))
             ELSEIF (IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL.AND.
     &         LLNSIN ) THEN
               CALL GNHSIMLAG(ISTROWL,IENDROWL,1,IDUM,1
     &                       ,PSLBUF2,ZGT1(1,ISPD1),ZGT1(1,ISPT1))
             ENDIF
            ELSE
              CALL CPG2LAG(CDCONF(4:4),ISTROWL,IENDROWL,IDUM,1
     &         ,NPROMA,PSLBUF1,PSLBUF2
     &         ,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)
     &         ,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF),GNORDM(IOFF)
     &         ,RCOLON(IOFF),RSILON(IOFF),RINDX(IOFF),RINDY(IOFF)
     &         ,ZGT1(1,IUT1),ZGT1(1,IVT1),ZGT1(1,ISPT1))
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       4.    POST-PROCESSING.
!              ---------------

      IF (CDCONF(5:5).NE.'0') THEN

        IF (LLVFP) THEN

!*       4.1   VERTICAL POST-PROCESSING COMPUTATIONS.

          IMLATLAG = IMLAT
          IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
            IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
              ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))
              IOFF=NSTAGP(NSLBCT(1,IMLATLAG))
              IF (.NOT.LFPOS) THEN
                IPCT=IMLATLAG
                IST1=NCIST(ISTROWL)
                IEND1=NCIEND(IENDROWL)
                CALL ECPOS(CDCONF(5:5),IST1,IEND1,IPCT,1
     &           ,ZGT0(1,IUT0  ),ZGT0(1,IUT0L ),ZGT0(1,IDIVT0)
     &           ,ZGT0(1,IVT0  ),ZGT0(1,IVT0L ),ZGT0(1,IVORT0)
     &           ,ZGT0(1,ITT0  ),ZGT0(1,ITT0L ),ZGT0(1,ITT0M )
     &           ,ZGT0(1,IQT0  ),ZGT0(1,IQT0L ),ZGT0(1,IQT0M )
     &           ,ZGT0(1,ILT0  ),ZGT0(1,ILT0L ),ZGT0(1,ILT0M )
     &           ,ZGT0(1,IIT0  ),ZGT0(1,IIT0L ),ZGT0(1,IIT0M )
     &           ,ZGT0(1,ISPT0 ),ZGT0(1,ISPT0L),ZGT0(1,ISPT0M)
     &           ,ZGT0(1,ISVT0 ),ZGT0(1,IAT0  ),ZGT0(1,ISPD0 )
     &           ,ZGT0(1,ISVD0 )
     &           ,OROG(IOFF),RCORI(IOFF),OROGL(IOFF),OROGM(IOFF)
     &           ,GM(IOFF)
     &           ,ZGT1,IFLDSGT1)
              ELSE
                IF (CDCONF(5:5).NE.'L'.AND.CDCONF(5:5).NE.'Y') THEN
                  IPCT=IMLATLAG
                  IST1=NCIST(ISTROWL)
                  IEND1=NCIEND(IENDROWL)
                  IFLDSGT1=NGT1FP
                  CALL VPOS(CDCONF(5:5),IST1,IEND1,IPCT,1
     &             ,IFLDSGT1,NAUXFPB,LFIT2,LFIT3,LFPUVDZ,LFPUVKP
     &             ,NFPCLI,FPBL,LFPQ,LSNOWI,LSNOWO,FPVALH,FPVBH,NFPLEV
     &             ,ZGT0(1,IUT0  ),ZGT0(1,IUT0L ),ZGT0(1,IDIVT0)
     &             ,ZGT0(1,IVT0  ),ZGT0(1,IVT0L ),ZGT0(1,IVORT0)
     &             ,ZGT0(1,ITT0  ),ZGT0(1,ITT0L ),ZGT0(1,ITT0M )
     &             ,ZGT0(1,IQT0  ),ZGT0(1,IQT0L ),ZGT0(1,IQT0M )
     &             ,ZGT0(1,ILT0  ),ZGT0(1,ILT0L ),ZGT0(1,ILT0M )
     &             ,ZGT0(1,IIT0  ),ZGT0(1,IIT0L ),ZGT0(1,IIT0M )
     &             ,ZGT0(1,ISPT0 ),ZGT0(1,ISPT0L),ZGT0(1,ISPT0M)
     &             ,ZGT0(1,ISVT0 ),ZGT0(1,IAT0  ),ZGT0(1,ISPD0 )
     &             ,ZGT0(1,ISVD0 )
     &             ,OROG(IOFF)  ,RCORI(IOFF) ,GM(IOFF)
     &             ,OROGL(IOFF) ,OROGM(IOFF) ,FPTS0(IOFF)
     &             ,LFPMSLP,LFPORO,LFPGM ,LFPSP ,LFPFOL
     &             ,LFPSU1 ,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS
     &             ,NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM
     &             ,NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR
     &             ,NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL
     &             ,NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV
     &             ,NLEVWEPV,NLEVUMOM,NLEVVORT,NLEVKHI ,NLEVPRES
     &             ,NLEVUA01,NLEVUA02,NLEVUA03,NLEVUA04,NLEVUA05
     &             ,NLEVUA06,NLEVUA07,NLEVUA08,NLEVUA09,NLEVUA10
     &             ,NLEVUA11,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15
     &             ,NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL
     &             ,NLVPUMOM,NLVPTEMP,NLVPGEOP,NLVPWIND,NLVPSHUM
     &             ,NLVPRHUM,NLVPSCVA,NLVPLWAT,NLVPSNOW,NLVPCLFR
     &             ,NLVPDIVE,NLVPPSI ,NLVPTETA,NLVPTHPW,NLVPVVEL
     &             ,NLVPEPTH,NLVPABSV,NLVPSTDF,NLVPSHDF,NLVPPOTV
     &             ,NLVPWEPV,NLVPVMOM,NLVPVORT,NLVPKHI ,NLVPPRES
     &             ,NLVPUA01,NLVPUA02,NLVPUA03,NLVPUA04,NLVPUA05
     &             ,NLVPUA06,NLVPUA07,NLVPUA08,NLVPUA09,NLVPUA10
     &             ,NLVPUA11,NLVPUA12,NLVPUA13,NLVPUA14,NLVPUA15
     &             ,NLVPUA16,NLVPPDEP,NLVPVDIV,NLVPWVEL
     &             ,XFPLEV,NXFPLEV,ZGT1,NFPVT0,CFPFMT)
                ELSE
                  IPCT=IMLATLAG
                  CALL ENDVPOS(CDCONF(5:5),IPCT,1,
     &             LFPMSLP,LFPORO,LFPGM,LFPSP,LFPFOL,
     &             LFPSU1,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS,
     &             NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM,
     &             NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR,
     &             NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL,
     &             NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV,
     &             NLEVWEPV,NLEVUMOM,NLEVVORT,NLEVKHI ,NLEVPRES,
     &             NLEVUA01,NLEVUA02,NLEVUA03,NLEVUA04,NLEVUA05,
     &             NLEVUA06,NLEVUA07,NLEVUA08,NLEVUA09,NLEVUA10,
     &             NLEVUA11,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15,
     &             NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL,
     &             NLVPUMOM,NLVPTEMP,NLVPGEOP,NLVPWIND,NLVPSHUM,
     &             NLVPRHUM,NLVPSCVA,NLVPLWAT,NLVPSNOW,NLVPCLFR,
     &             NLVPDIVE,NLVPPSI ,NLVPTETA,NLVPTHPW,NLVPVVEL,
     &             NLVPEPTH,NLVPABSV,NLVPSTDF,NLVPSHDF,NLVPPOTV,
     &             NLVPWEPV,NLVPVMOM,NLVPVORT,NLVPKHI ,NLVPPRES,
     &             NLVPUA01,NLVPUA02,NLVPUA03,NLVPUA04,NLVPUA05,
     &             NLVPUA06,NLVPUA07,NLVPUA08,NLVPUA09,NLVPUA10,
     &             NLVPUA11,NLVPUA12,NLVPUA13,NLVPUA14,NLVPUA15,
     &             NLVPUA16,NLVPPDEP,NLVPVDIV,NLVPWVEL,
     &             NXFPLEV,XFPLEV)
                ENDIF
              ENDIF
            ENDIF
          ENDIF

        ELSEIF(LLHFP) THEN

!*       4.2   HORIZONTAL POST-PROCESSING COMPUTATIONS.

          IF (IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
            IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
              ISTROW  = MAX(1,NSLBCT(1,IMLAT))
              IENDROW = MIN(NDGL,NSLBCT(2,IMLAT))

!*       4.2.1 NON-LAGGED PART OF COMPUTATIONS

              IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &            CDCONF(5:5).EQ.'E') THEN
                IFLDPHY=0
                IFLDCFU=0
                IFLDXFU=0
                IFLDAUX=NAUXFPB
                IGT0FPB=NGT0FPB
              ELSEIF(CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'
     &           .OR.CDCONF(5:5).EQ.'X') THEN
                IFLDPHY=NPHYFPB
                IFLDCFU=NCFUFPB
                IFLDXFU=NXFUFPB
                IFLDAUX=0
                IGT0FPB=0
              ELSE
                CALL ABOR1('SCAN2MSM: INTERNAL ERROR CDCONF(5:5)')
              ENDIF

              IOFF=NSTAGP(NSLBCT(1,IMLAT))

              ZPARFP1(:)=1.
              ZPARFP2(:)=1.
              IF (IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL) THEN
                CALL HPOS(CDCONF(5:5),ISTROW,IENDROW,IDUM,1,
     &                    NFPB1,NFPB2,
     &                    RCORI(IOFF),GM(IOFF),
     &                    OROG(IOFF),FPTS0(IOFF),
     &                    KDIM2FP1,IGT0FPB,IFLDAUX,IFLDXFU,IFLDCFU,
     &                    IFLDPHY,ZGT0,ZPARFP1,ZPARFP2,PFPBUF1,PFPBUF2)
              ENDIF

!*       4.2.2 POST EVENTS.

              IF (LMLTSK .AND. NFPWIDE.NE.0) THEN
                DO JLAT = ISTROW,IENDROW
                  CALL EVPOST(NSC2EVH(JLAT))
                ENDDO
              ENDIF
            ENDIF
          ENDIF

!*       4.2.3 LAGGED PART, WAIT EVENTS.

          IMLATLAG = IMLAT-NFPWIDE
          IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
            IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
              ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
              IF (LMLTSK .AND. NFPWIDE.NE.0) THEN
                IGLN=1
                IGLX=MIN(NDGL,IENDROWL+NFPWIDE)
                DO JLAT = IGLN,IGLX
                  CALL EVWAIT(NSC2EVH(JLAT))
                ENDDO
              ENDIF

!*       4.2.4 LAGGED PART OF HORIZONTAL POST-PROCESSING

              IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &            CDCONF(5:5).EQ.'E') THEN
                IFPPHY=0
                IFPDYN=NDYNFPB
              ELSEIF (CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &                CDCONF(5:5).EQ.'X') THEN
                IFPPHY=NPHYFPB+NCFUFPB+NXFUFPB
                IFPDYN=0
              ELSE
                CALL ABOR1('SCAN2MSM: INTERNAL ERROR CDCONF(5:5)')
              ENDIF

              IF (IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL) THEN
                CALL HPOSLAG(ISTROWL,IENDROWL,1,NFPB1,NFPB2,
     &                       KDIM2FP1,IFPDYN,IFPPHY,NPROMA,
     &                       CDCONF(5:5),NFPVT0,PFPBUF1,PFPBUF2)
              ENDIF

            ENDIF
          ENDIF
        ELSE
          CALL ABOR1(' SCAN2MSM: UNKNOWN CONFIGURATION CDCONF(5:5)')
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       5.    GRID POINT CALCULATIONS FOR ANALYSIS.
!              ------------------------------------

!*       5.2   GRID PONT CALCULATIONS FOR JG

      IF (LLJGNR) THEN

        IMLATLAG = IMLAT
        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            ISTROWL = MAX(1,NSLBCT(1,IMLATLAG))
            IENDROWL= MIN(NDGL,NSLBCT(2,IMLATLAG))

            IVORT1   = 1
            IDIVT1   = IVORT1+NFLEVG
            ISPT1    = IDIVT1+NFLEVG
            ITT1     = ISPT1 +1
            IQT1     = ITT1  +NFLEVG
            IPTX     = IQT1
            IF( LSPO3 ) THEN
              IO3T1  = IPTX  +NFLEVG
              IPTX   = IO3T1
            ENDIF
            ISVT1    = IPTX  +NFLEVG
            IFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG

            IOFF=NSTAGP(NSLBCT(1,IMLATLAG))
            IF (CDCONF(6:6).EQ.'A' .OR. CDCONF(6:6).EQ.'B') THEN
              CALL VEC2GP (CDCONF(6:6),ISTROWL,IENDROWL,IDUM,1
     &                    ,ZGT0(1,IUT0),ZGT0(1,IVT0)
     &                    ,ZGT0(1,ITT0),ZGT0(1,IQT0)
     &                    ,ZGT0(1,IVORT0),ZGT0(1,ISPT0))
            ELSEIF (CDCONF(6:6).EQ.'Y') THEN
              CALL SUSEPFCE (ISTROWL,IENDROWL,IDUM,1,
     &                       GM(IOFF),FGMWNE(IOFF))
            ELSEIF (CDCONF(6:6).EQ.'Z') THEN
              CALL SUSHFCE (ISTROWL,IENDROWL,IDUM,1,
     &                      ZGT0(1,ITT0),ZGT0(1,IQT0),
     &                      ZGT0(1,ISPT0))
            ELSEIF (CDCONF(6:6).EQ.'G' .OR. CDCONF(6:6).EQ.'W') THEN
              CALL JGNR (CDCONF(6:6),ISTROWL,IENDROWL,IDUM,1
     &                  ,GEMU(IOFF),MAPMOCV(IOFF)
     &                  ,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)
     &                  ,ZGT0(1,ITT0),ZGT0(1,IQT0)
     &                  ,ZGT0(1,IO3T0),ZGT0(1,ISVT0)
     &                  ,ZGT0(1,ISPT0)
     &                  ,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)
     &                  ,ZGT1(1,ITT1),ZGT1(1,IQT1)
     &                  ,ZGT1(1,IO3T1),ZGT1(1,ISVT1)
     &                  ,ZGT1(1,ISPT1)) 
            ELSEIF (CDCONF(6:6).EQ.'X') THEN
              CALL JGNRI (ISTROWL,IENDROWL,IDUM,1
     &                  ,GEMU(IOFF),MAPMOCV(IOFF)
     &                  ,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)
     &                  ,ZGT0(1,ITT0),ZGT0(1,IQT0)
     &                  ,ZGT0(1,IO3T0),ZGT0(1,ISVT0)
     &                  ,ZGT0(1,ISPT0)
     &                  ,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)
     &                  ,ZGT1(1,ITT1),ZGT1(1,IQT1)
     &                  ,ZGT1(1,IO3T1),ZGT1(1,ISVT1)
     &                  ,ZGT1(1,ISPT1)) 
            ELSE
              CALL ABOR1 ('SCAN2MSM: INVALID VALUE FOR CDCONF(6:6)')
            ENDIF

          ENDIF
        ENDIF
      ENDIF

!*       5.3   GRID POINT CALCULATIONS FOR CANARI

      IF (CDCONF(6:6).EQ.'1') THEN
        IMLATLAG = IMLAT
        IF (IMLAT.GE.NDGSA .AND. IMLAT.LE.NSLBR) THEN
          IF (NSLBCT(3,IMLAT).EQ.1) THEN
            ISTROWL=MAX(1,NSLBCT(1,IMLAT))
            IENDROWL=MIN(NDGL,NSLBCT(2,IMLAT))
            IST=NCIST(ISTROWL)
            IEND=NCIEND(IENDROWL)

            CALL SC2RDG(NPROMA,IMLAT,NGP,NIOGPP,NDGSA,
     &                  GPPBUF,NLENGPPB,NSTAGPPB(IMLAT),1,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGP)

! packing analysis points according to the required domain mask
            IMBUF=MCANRI0+2
! first, change mask value (to 0.) for meridional extension area
            IF (ISTROWL.NE.IENDROWL) THEN
              INDEX=IST-1
              DO JGL = ISTROWL , IENDROWL-1
                INDEX=INDEX+NLOEN(JGL)
                ZGP(INDEX+1:INDEX+NDSUR1,IMBUF)=0.
                INDEX=INDEX+NDSUR1
              ENDDO
            ENDIF
            INDEX=0
            IOFF=NSTAGP(ISTROWL)
            DO JROF = IST , IEND
              IOFF=IOFF+1
              IF (ZGP(JROF,IMBUF).GT.0.5) THEN
                INDEX=INDEX+1
                ZUT(INDEX,:)=ZGT1(JROF,IUT1:IUT1+NFLEVG-1)
                ZVT(INDEX,:)=ZGT1(JROF,IVT1:IVT1+NFLEVG-1)
                ZTT(INDEX,:)=ZGT1(JROF,ITT1:ITT1+NFLEVG-1)
                ZQT(INDEX,:)=ZGT1(JROF,IQT1:IQT1+NFLEVG-1)
                ZPS(INDEX)=ZGT1(JROF,ISPT1)
                ZZGP(INDEX,:)=ZGP(JROF,:)
                ZGM(INDEX)=GM(IOFF)
                ZGELAT(INDEX)=GELAT(IOFF)
                ZGELAM(INDEX)=GELAM(IOFF)
                ZGNORDL(INDEX)=GNORDL(IOFF)
                ZGNORDM(INDEX)=GNORDM(IOFF)
                ZGEMU(INDEX)=GEMU(IOFF)
                ZRCORI(INDEX)=RCORI(IOFF)
                ZCAGUE(:,INDEX)=QCAGUE(:,IOFF)
                ZESIG(:,INDEX)=ESIG(:,IOFF)
                ZSGPHI(:,INDEX)=RSGPHI(:,IOFF)
                ZSGHUM(:,INDEX)=RSGHUM(:,IOFF)
              ENDIF
            ENDDO
            INBPT=INDEX
            ZCAPER(:,:,:)=0.
            IF (INBPT.GT.0) THEN
! analysis
              CALL CAPOTX(IGPTSK,INBPT,ZUT,ZVT,ZTT,ZQT,ZPS,ZZGP,
     &                    ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM,ZRCORI,
     &                    ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM,ZCAPER)
! results saving
              INDEX=0
              IOFF=NSTAGP(ISTROWL)
              DO JROF = IST , IEND
                IOFF=IOFF+1
                IF (ZGP(JROF,IMBUF).GT.0.5) THEN
                  INDEX=INDEX+1
                  ZGT1(JROF,IUT1:IUT1+NFLEVG-1)=ZUT(INDEX,:)
                  ZGT1(JROF,IVT1:IVT1+NFLEVG-1)=ZVT(INDEX,:)
                  ZGT1(JROF,ITT1:ITT1+NFLEVG-1)=ZTT(INDEX,:)
                  ZGT1(JROF,IQT1:IQT1+NFLEVG-1)=ZQT(INDEX,:)
                  ZGT1(JROF,ISPT1)=ZPS(INDEX)
                  ZGP(JROF,:)=ZZGP(INDEX,:)
                  RSGPHI(:,IOFF)=ZSGPHI(:,INDEX)
                  RSGHUM(:,IOFF)=ZSGHUM(:,INDEX)
                  DO J = 1 , NKVERT
                    RCAPER(1,J,IOFF)=ZCAPER(1,J,INDEX)
                    RCAPER(2,J,IOFF)=ZCAPER(2,J,INDEX)
                    RCAPER(3,J,IOFF)=ZCAPER(3,J,INDEX)
                  ENDDO
                ENDIF
              ENDDO
              CALL SC2WRG(NPROMA,IMLAT,NGP,NIOGPP,NDGSA,
     &                    GPPBUF,NLENGPPB,NSTAGPPB(IMLAT),1,LIOGPP,
     &                    IST,IEND,NPCKFGP,NEXPBGP,ZGP)
            ENDIF

          ENDIF
        ENDIF
      ENDIF

      CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZCLOCK)
      TIMARI(7) = TIMARI(7) + ZCLOCK

!    -------------------------------------------------------------------
!*       6.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA.
!              ----------------------------------------------------

      IF (CDCONF(7:7).NE.'0') THEN

!*       6.1   DIRECT FOURIER TRANSFORMS

        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            IIFLDSGT1=IFLDSGT1
            IIFLDSGTC=IFLDSGTC
            IIFLDSFLTTC=IFLDSFLTTC
          ELSE
            IIFLDSGT1=1
            IIFLDSGTC=1
            IIFLDSFLTTC=1
          ENDIF
        ELSE
          IIFLDSGT1=1
          IIFLDSGTC=1
          IIFLDSFLTTC=1
        ENDIF
        CALL FTDIRH(CDCONF,IMLATLAG,LLWRTC0,ISTROWL,IENDROWL,
     &              IIFLDSGT1,IIFLDSGTC,IIFLDSFLTTC,
     &              NGT1+NFGPUA,1,KWORK,ZGT1,ZGTC)

!*       6.2   WRITE OUT UPPER AIR GRID-POINT DATA

        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            IF(LGPUA.AND..NOT.LLHFP.AND..NOT.LLVFP.AND.
     &        CDCONF(4:4).NE.'N') THEN
              IPCT=IMLATLAG
!    Adiabatic NNMI iteration
              LLADNMI= CDCONF(4:4).EQ.'E' .OR. CDCONF(4:4).EQ.'F'
              LLWRITE=.NOT.(LLADNMI .OR. CDCONF(4:4).EQ.'M')
              IF(LLWRITE) THEN
                IST  = NCIST(ISTROWL)
                IEND = NCIEND(IENDROWL)
                CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &                     ,GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA
     &                     ,IST,IEND,NPCKFGU,NEXPBGU,ZGT1(1,IGPUA))


              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       7.    LOOP CONTROL.
!              ------------

!*       7.1   MULTI-TASKING TRACE HISTORY

      IF (LMLTTH) THEN
        CALL BUFUSER(75,IMLAT)
      ENDIF

!*       7.2   LOOP BACK

      IF (IMLATLAG.LT.NSLBR) THEN
        GOTO 130
      ENDIF

!*       7.3   ARRAYS CLEANING

      IF (ALLOCATED(ZGPNH)) DEALLOCATE(ZGPNH)
      IF (ALLOCATED(ZUT)) DEALLOCATE(ZUT)
      IF (ALLOCATED(ZVT)) DEALLOCATE(ZVT)
      IF (ALLOCATED(ZTT)) DEALLOCATE(ZTT)
      IF (ALLOCATED(ZQT)) DEALLOCATE(ZQT)
      IF (ALLOCATED(ZPS)) DEALLOCATE(ZPS)
      IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)
      IF (ALLOCATED(ZZGP)) DEALLOCATE(ZZGP)
      IF (ALLOCATED(ZRCORI)) DEALLOCATE(ZRCORI)
      IF (ALLOCATED(ZGM)) DEALLOCATE(ZGM)
      IF (ALLOCATED(ZGELAT)) DEALLOCATE(ZGELAT)
      IF (ALLOCATED(ZGELAM)) DEALLOCATE(ZGELAM)
      IF (ALLOCATED(ZGNORDL)) DEALLOCATE(ZGNORDL)
      IF (ALLOCATED(ZGNORDM)) DEALLOCATE(ZGNORDM)
      IF (ALLOCATED(ZCAGUE)) DEALLOCATE(ZCAGUE)
      IF (ALLOCATED(ZESIG)) DEALLOCATE(ZESIG)
      IF (ALLOCATED(ZSGPHI)) DEALLOCATE(ZSGPHI)
      IF (ALLOCATED(ZSGHUM)) DEALLOCATE(ZSGHUM)
      IF (ALLOCATED(ZCAPER)) DEALLOCATE(ZCAPER)
      
!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE SCAN2MSM
