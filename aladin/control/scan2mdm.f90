      SUBROUTINE SCAN2MDM(CDCONF,KWORK,KDIM2FP1)
!****-------------------------------------------------------------------
!**** *SCAN2MDM* - Multi tasking interface to computations in grid-point
!****              space (distributed memory version)
!****-------------------------------------------------------------------
!     Purpose.   Multi tasking interface to computations in grid-point
!     --------   space (distributed memory version)

!**   Interface.
!     ----------
!        *CALL* *SCAN2MDM (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KWORK  - size of work array for F.T.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SC2CGAP - compute pointers for gridpoint array
!     ----------   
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
!                  QNEGHYP - confine humidity to physical quantity

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        L. Isaksen  97-05-05: Distributed memory version of SCAN2MSM
!        E.Andersson 97-11-17: Introduce O3 and CIW to obs points
!        E. Holm     97-12-18: Ozone included in assimilation/Eulerian model
!     L. Isaksen  97-05-05: Distributed memory version of SCAN2MSM
!     P.Le Moigne 97-12-02: cdconf(3:3)='2' in case of canari and Aladin
!     R.El Khatib 97-06-02: 3 NH fields
!     K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!        relative to the halo.
!        - FPEXTPOL and SLEXTPOL merged into SLEXTPOL.
!        - FPREAD,FPWRIT and SLCOMM merged into SLCOMM.
!        - call to FPADD3P replaced by a simple memory transfer.
!     F.Taillefer 98-02-04: CANARI MP development (CAPOTX call)
!        P.LeMoigne 98-06-09 : Phasing with CY19 of Arpege/Ifs
!     K. YESSAD 98-07-31: Removal of useless RSQM2 in 'CALL CPG'.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of false comments about calls to SC2GTP.
!        R.El Khatib 98-08-27: cleanup adiabatic pp.
!        98-10-08 R.El Khatib remove useless ISTGLO while calling 
!                 ENDVPOS or HPOSLAG ; fullpos communications only if
!                 NFPWIDE >0
!        G. Mozdzynski 98-10-27: save grid-point trajectory
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NFLEVL   ,NFLEVG   ,
     &            NFTHER   ,NFPASS   ,NPROMA   ,NFGPUA   ,NGTC     ,
     &            NG2D0    ,NG2D1    ,NG3D0    ,NG3D1    ,NG2D5    ,
     &            NG3D5    ,NGT0     ,NGT1     ,NPROMV   ,NGPBLKS  ,
     &            LGPUA    ,LSPQ     ,LSPO3    ,NFPGT0B  ,NDGUXL   ,
     &            NDGUNL   ,NFGPNH   ,NDLUXL   ,NDLUNL
      USE YOMCT0   , ONLY : NCONF    ,NPROC    ,
     &            NMESSP   ,LIOGPUA  ,LSLAG    ,LFPOS    ,LSPRT    ,
     &            LOBS     ,LOBSC1   ,LOBSREF  ,LMESSP   ,LRETC    ,
     &            LWRTC    ,LNHDYN   ,LIOGPP   ,LELAM    ,LRUBC
      USE YOMCT1   , ONLY : LTRAJGP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMUL   , ONLY : M
      USE YEMIOS   , ONLY : NIOGPNH  ,NPCKFGN  ,NEXPBGN
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGPP   ,
     &            NPCKFGP  ,NEXPBGP
      USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,
     &            RATATH   ,RATATX   ,NGPTOT   ,NGPTOTA
      USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,
     &            GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,
     &            GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM    ,
     &            OROGLL   ,OROGMM   ,OROGLM   ,GAW      ,GELAT
      USE YOMJG    , ONLY : FGMWNE   ,MAPMOCV
      USE YOMSC2   , ONLY : NSLBCT   ,NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,
     &            NSLBR    ,NFPB1    ,NFPB2    ,NSLWIDE  ,NFPWIDE
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YEMGNHB  , ONLY : NLENGNB  ,GPNHBUF  ,NSTAGNB
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMDPHY  , ONLY : NGP
      USE YOMFPC   , ONLY : CFPFMT   ,NFPCLI   ,FPBL     ,LFPUVDZ  ,
     &            LFPUVKP  ,LFPQ     ,LSNOWI   ,LSNOWO
      USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
      USE YOMFP4   , ONLY : NGT1FP   ,NAUXFPB  ,NGT0FPB  ,NDYNFPB  ,
     &            NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMGT5B  , ONLY : GPTRAJ   ,NGPSTROW ,NGPENDROW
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
      USE YOMMP    , ONLY : NSLCORE   ,NFPCORE   ,
     &           NASLB1    ,NAFPB1    ,NSLPROCS  ,NFPPROCS  ,
     &           NSLMPBUFSZ,NFPMPBUFSZ,NSLRPT    ,NFPRPT    ,
     &           NSLSPT    ,NFPSPT    ,NSLSENDPOS,NFPSENDPOS,
     &           NSLRECVPOS,NFPRECVPOS,NSENDPTR  ,NFPSENDPTR,
     &           NRECVPTR  ,NFPRECVPTR,NSLCOMM   ,NFPCOMM   ,
     &           NSLSTA    ,NFPSTA    ,NSLONL    ,NFPONL    ,
     &           NSLOFF    ,NFPOFF    ,NPSP      ,NSLPAD
      USE YOMSTOPH , ONLY : RSTOPHU  ,RSTOPHV  ,RSTOPHT  ,RSTOPHQ
      USE YOMPM3A  , ONLY : NKVERT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDYN   , ONLY : NSITER
      USE YOMVRTL  , ONLY : L801TL
      USE QASSET   , ONLY : ESIG
      USE QAGPSF   , ONLY : RSGPHI   ,RSGHUM   ,RCAPER
      USE QALORI   , ONLY : QCAGUE
      USE PTRGP0   , ONLY : MCANRI0
      USE PTRSLB1  , ONLY : RPARSL1

      IMPLICIT LOGICAL(L)


      CHARACTER*9 CDCONF
      REAL, ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
      REAL, ALLOCATABLE :: ZOBBUF1AUX(:,:), ZOBBUF1(:,:)
      REAL, ALLOCATABLE :: ZGP(:,:,:), ZGT1(:,:,:), ZGT5(:,:,:)
      REAL, ALLOCATABLE :: ZGPIN(:,:), ZGT1A(:,:)
      REAL, ALLOCATABLE :: ZFPBUF1AUX(:,:),ZFPBUF2AUX(:,:)
      REAL, ALLOCATABLE :: ZFPBUF1(:,:),ZFPBUF2(:,:)
      REAL ZQT0(NPROMV,NFLEVG),ZTT0(NPROMV,NFLEVG)
      REAL ZGTC(NPROMA,NGTC,NGPBLKS)
      REAL ZWORK(KWORK), ZPARITY(NFLDOBB1)
      REAL ZPARFP1(KDIM2FP1), ZPARFP2(NFPVT0)
      REAL ,ALLOCATABLE :: ZGPNH(:,:,:)

      REAL,DIMENSION(:,:),ALLOCATABLE :: ZUT,ZVT,ZTT,ZQT,ZZGPD,ZGPD
      REAL,DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU
      REAL,DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
      REAL,DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM
      REAL,DIMENSION(:,:,:),ALLOCATABLE :: ZCAPER

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "user_clock.h"
      END INTERFACE

      IF (.NOT.LMESSP) CALL ABOR1('SCAN2MDM : ERROR !! LMESSP=.FALSE.')

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!              --------------------------------

!*       1.1   INITIAL SETUP

! These indices may remain undefined if corresponding fields are not allocated.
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
      LLNSIA=LNHDYN.AND.NSITER.GT.0.AND.CDCONF(4:4).EQ.'A'
      LLNSIN=(LNHDYN.OR.LRUBC).AND.CDCONF(4:4).EQ.'N'
      IF (LNHDYN.OR.LRUBC) THEN
        ALLOCATE(ZGPNH(NPROMA,NFGPNH,NGPBLKS))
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

!*       1.2   CALCULATE POINTERS TO AND NUMBERS OF GT1-FIELDS

      CALL INI2SCAN2M(CDCONF(8:8),LLHFP,
     &                IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,IIT1,
     &                IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,
     &                IFLDSGT1)

!*       1.3   CONDITIONNAL ARRAYS ALLOCATION (for OI)

      IF (CDCONF(6:6).EQ.'1') THEN
        ALLOCATE(ZUT(NPROMA,NFLEVG))
        ALLOCATE(ZVT(NPROMA,NFLEVG))
        ALLOCATE(ZTT(NPROMA,NFLEVG))
        ALLOCATE(ZQT(NPROMA,NFLEVG))
        ALLOCATE(ZPS(NPROMA))
        ALLOCATE(ZGPD(NPROMA,NGP))
        ALLOCATE(ZZGPD(NPROMA,NGP))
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
      ENDIF
      IMLAT=1
      IMLATLAG=1

!     ------------------------------------------------------------------
!*       2.    READ IN FOURIER DATA, PERFORM INVERSE FOURIER TRANSFORM.
!              -------------------------------------------------------

      IF (CDCONF(3:3).EQ.'A'.OR.CDCONF(3:3).EQ.'B') THEN
        IF (.NOT.ALLOCATED(ZGP)) THEN
          IMAXFLDS=MAX(NGT0+NFGPUA,IFLDSGT1+NFGPUA,NGT1FP,NFLDSLB2,
     &              NGT1+NFGPUA,2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG)
          ALLOCATE (ZGP(NPROMA,IMAXFLDS,NGPBLKS))
        ENDIF
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGP,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D0*NFLEVL+NG2D0*NPSP,IMAXFLDS,NGPBLKS)
      ELSEIF (CDCONF(3:3).EQ.'P') THEN
        IFPGT0BL=NFPGT0B
        IFPGT0BG=NFPGT0B
        IF (.NOT.ALLOCATED(ZGP)) THEN
          ALLOCATE (ZGP(NPROMA,IFPGT0BG,NGPBLKS))
        ENDIF
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGP,
     &              ZGTC,ISTROW,IENDROW,
     &              IFPGT0BL,IFPGT0BG,NGPBLKS)
      ELSEIF (CDCONF(3:3).EQ.'C' .OR. CDCONF(3:3).EQ.'D') THEN
        IF (.NOT.ALLOCATED(ZGT5))
     &       ALLOCATE (ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5,NGPBLKS))
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT5,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,NGPBLKS)
      ELSEIF (CDCONF(3:3).EQ.'1'.OR.CDCONF(3:3).EQ.'2') THEN
        IF (.NOT.ALLOCATED(ZGT1))
     &       ALLOCATE (ZGT1(NPROMA,NGT1+NFGPUA,NGPBLKS))
        CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT1,
     &              ZGTC,ISTROW,IENDROW,
     &              NG3D1*NFLEVL+NG2D1*NPSP,NGT1+NFGPUA,NGPBLKS)
      ENDIF

!   store grid-point trajectory
      IF (LTRAJGP .AND. CDCONF(1:1).EQ.'T') THEN
        NGPSTROW=ISTROW
        NGPENDROW=IENDROW
        IGPTRAJ=NG3D0*NFLEVG+NG2D0
        GPTRAJ(:,1:IGPTRAJ,:,NSTEP)=ZGP(:,1:IGPTRAJ,:)
      ENDIF

!     ------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------

      CALL GSTATS(8,0)

      IF (IMLAT.LE.NSLBR) THEN

!*       3.1  COMPUTE ADRESSES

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
          ELSEIF (CDCONF(3:3) .EQ. '1'.OR.CDCONF(3:3) .EQ. '2') THEN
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
     &                    ,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C
     &                    ,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N
     &                    ,ICOR,IAC
     &                    ,IFLDSGTC)
            IFLDSFLTTC=IFLDSGTC
          ELSE
            IFLDSGTC=0
            IFLDSFLTTC=0
          ENDIF
        ENDIF

!*       3.2  READ UPPER AIR GRIDPOINT FILE

        IF (NSLBCT(3,IMLAT) .EQ. 1 .AND. LGPUA .AND. .NOT.LLHFP
     &      .AND.CDCONF(4:4).NE.'N') THEN
          IPCT  = IMLAT
          DO JKGLO=1,NGPTOT,NPROMA
            IBL=(JKGLO-1)/NPROMA+1
            IST =1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,GPUABUF
     &                 ,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA
     &                 ,IST,IEND,NPCKFGU,NEXPBGU,ZGP(1,IFLDSGT0+1,IBL))

          ENDDO
        ENDIF

!*       3.24  READ NON HYDROSTATIC GRIDPOINT FILE

        IF (NSLBCT(3,IMLAT) .EQ. 1 .AND. LLNSIN .AND. .NOT. LRUBC) THEN
          IPCT  = IMLAT
          LLIOGPN = .FALSE.
          DO JKGLO=1,NGPTOT,NPROMA
            IBL=(JKGLO-1)/NPROMA+1
            IST =1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA,GPNHBUF
     &                 ,NLENGNB,NSTAGNB(IPCT),JKGLO,LIOGPNH
     &                 ,IST,IEND,NPCKFGN,NEXPBGN,ZGPNH(1,1,IBL))
          ENDDO
        ENDIF
 
!*       3.25  CONVERSION OF TTx ARRAY FROM 'TV' TO T
 
        IF (LSPRT) THEN
          IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
            DO JKGLO=1,NGPTOT,NPROMA
              ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IF     (CDCONF(3:3).EQ.'A'.OR.CDCONF(3:3).EQ.'B') THEN
                CALL CTVTOT(ISTROW,IENDROW,1,ICEND
     &                     ,ZGP(1,ITT0,IBL),ZGP(1,IQT0,IBL)
     &                     ,ZGP(1,ILT0,IBL),ZGP(1,IIT0,IBL))
              ELSEIF (CDCONF(3:3).EQ.'C'.OR.CDCONF(3:3).EQ.'D') THEN
                CALL CTVTOT(ISTROW,IENDROW,1,ICEND
     &                     ,ZGT5(1,ITT5,IBL),ZGT5(1,IQT5,IBL)
     &                     ,ZGT5(1,ILT5,IBL),ZGT5(1,IIT5,IBL))
              ELSEIF (CDCONF(3:3).EQ.'1'.OR.CDCONF(3:3).EQ.'2') THEN
                CALL CTVTOT(ISTROW,IENDROW,1,ICEND
     &                     ,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)
     &                     ,ZGT1(1,ILT1,IBL),ZGT1(1,IIT1,IBL))
              ENDIF
            ENDDO
          ENDIF
        ENDIF
      ENDIF
 
!*       3.3  COMPARISON WITH OBSERVATIONS.
 
      IF (CDCONF(6:6).EQ.'V'.OR.CDCONF(6:6).EQ.'C'.OR.
     &    CDCONF(6:6).EQ.'F') THEN
        IF (IMLAT.GE.NDGSA .AND. IMLAT.LE.NSLBR) THEN
          IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
 
!*       3.3.1 NON-LAGGED PART OF COMPUTATIONS
 
            IF (.NOT. ALLOCATED(ZOBBUF1))
     &           ALLOCATE (ZOBBUF1(NASLB1,NFLDOBB1))
           IF (.NOT.ALLOCATED(ZOBBUF1AUX))
     &           ALLOCATE (ZOBBUF1AUX(NPROMA,NFLDOBB1))
            DO JKGLO=1,NGPTOT,NPROMA
              ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=JKGLO
              IF (CDCONF(6:6) .EQ. 'C') THEN
                CALL COBS(ISTROW,IENDROW,1,ICEND,JKGLO,.FALSE.,1
     &                   ,ZOBBUF1AUX,GNORDL(IOFF),GNORDM(IOFF)
     &                   ,ESIG(1,IOFF),GM(IOFF)
     &                   ,OROG(IOFF),RCORI(IOFF)
     &                   ,ZGT1(1,IUT1,IBL),ZGT1(1,IVT1,IBL)
     &                   ,ZGT1(1,ITT1,IBL),ZGT1(1,IQT1,IBL)
     &                   ,ZGT1(1,IO3T1,IBL),ZGT1(1,ISPT1,IBL)
     &                   ,ZGT1(1,ILT1,IBL),ZGT1(1,IIT1,IBL)
     &                   ,ZGT1(1,IAT1,IBL))

              ELSE
                IF (LOBS) THEN
                  IF (LOBSC1 .OR. LOBSREF) THEN
                    IF(LOBSREF.AND.LNEGHYP) THEN
                      CALL COPPZ(ISTROW,IENDROW,1,ICEND
     &                          ,ZGP(1,IQT0,IBL),ZGP(1,ITT0,IBL)
     &                          ,ZQT0,ZTT0)
                      CALL QNEGHYP(ISTROW,IENDROW,1,ICEND
     &                            ,ZGP(1,IQT0,IBL),ZGP(1,ITT0,IBL)
     &                            ,ZGP(1,ISPT0,IBL))
                    ENDIF
                    CALL COBS(ISTROW,IENDROW,1,ICEND,JKGLO,.FALSE.,1
     &                       ,ZOBBUF1AUX,GNORDL(IOFF),GNORDM(IOFF)
     &                       ,ESIG(1,IOFF),GM(IOFF)
     &                       ,OROG(IOFF),RCORI(IOFF)
     &                       ,ZGP(1,IUT0,IBL),ZGP(1,IVT0,IBL)
     &                       ,ZGP(1,ITT0,IBL),ZGP(1,IQT0,IBL)
     &                       ,ZGP(1,IO3T0,IBL),ZGP(1,ISPT0,IBL)
     &                       ,ZGP(1,ILT0,IBL),ZGP(1,IIT0,IBL)
     &                       ,ZGP(1,IAT0,IBL))
                    IF(LOBSREF.AND.LNEGHYP) THEN
                      CALL COPPZ(ISTROW,IENDROW,1,ICEND
     &                          ,ZQT0,ZTT0
     &                          ,ZGP(1,IQT0,IBL),ZGP(1,ITT0,IBL))

                    ENDIF
                  ELSE
                    IF(LNEGHYP) THEN
                      CALL QNEGHYP(ISTROW,IENDROW,1,ICEND
     &                            ,ZGT5(1,IQT5,IBL),ZGT5(1,ITT5,IBL)
     &                            ,ZGT5(1,ISPT5,IBL))
                    ENDIF
                    CALL COBS(ISTROW,IENDROW,1,ICEND,JKGLO,.FALSE.,1
     &                       ,ZOBBUF1AUX,GNORDL(IOFF),GNORDM(IOFF)
     &                       ,ESIG(1,IOFF),GM(IOFF)
     &                       ,OROG(IOFF),RCORI(IOFF)
     &                       ,ZGT5(1,IUT5,IBL),ZGT5(1,IVT5,IBL)
     &                       ,ZGT5(1,ITT5,IBL),ZGT5(1,IQT5,IBL)
     &                       ,ZGT5(1,IO3T5,IBL),ZGT5(1,ISPT5,IBL)
     &                       ,ZGT5(1,ILT5,IBL),ZGT5(1,IIT5,IBL)
     &                       ,ZGT5(1,IAT5,IBL))
                  ENDIF
                ENDIF
              ENDIF
              DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                IF (NSLCORE(JROF).GT.0.AND.NSLCORE(JROF).LE.NASLB1)THEN
                    ZOBBUF1(NSLCORE(JROF),:)=ZOBBUF1AUX(JROF-JKGLO+1,:)
                ENDIF
              ENDDO
            ENDDO
            IF (ALLOCATED(ZGT5)) DEALLOCATE (ZGT5)
            IF (ALLOCATED(ZOBBUF1AUX)) DEALLOCATE (ZOBBUF1AUX)
 
!*       3.3.2 DISTRIBUTED MEMORY : COMMUNICATION BETWEEN PROCESSORS
 
            IF (CDCONF(6:6) .EQ. 'C'.OR.LOBS) THEN

              CALL GSTATS(8,2)
              IF (NPROC.GT.1) THEN
                CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,
     &           NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,NRECVPTR,NSLCOMM,
     &           NFLDOBB1,ZOBBUF1)
              ENDIF
              ZPARITY(1:2*NFLEVG) = -1
              ZPARITY(2*NFLEVG+1:NFLDOBB1) = 1
              CALL ESLEXTPOL(NASLB1,NFLDOBB1,ZOBBUF1)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
 
!*       3.3.3 LAGGED PART, WAIT EVENTS.
 
      IF (CDCONF(6:6).EQ.'V'.OR.CDCONF(6:6).EQ.'C'.OR.
     &    CDCONF(6:6).EQ.'F') THEN
        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
            IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
 
!*       3.3.4 LAGGED PART OF COMPUTATIONS.
 
            IF (LOBS) THEN
              IF (IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL) THEN
                CALL COBSLAG(ISTROWL,IENDROWL,NASLB1,.FALSE.,1,ZOBBUF1)
                CALL GSTATS(8,3)
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      IF (ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)
      IF (IMLAT.LE.NSLBR) THEN
        IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
 
!*       3.4  NON-LAGGED PART OF GRID-POINT COMPUTAIONS
 
          IF (CDCONF(4:4).NE.'0') THEN
            IFLDSIN=NGT0+NFGPUA
            IF (.NOT.ALLOCATED(ZSLBUF1))
     &        ALLOCATE (ZSLBUF1(NASLB1,NFLDSLB1))
            IF (.NOT.ALLOCATED(ZSLBUF1AUX))
     &        ALLOCATE (ZSLBUF1AUX(NPROMA,NFLDSLB1))
            IF (NSLPAD.GT.0) ZSLBUF1(:,:)=HUGE(ZZZ)

            IF (.NOT.ALLOCATED(ZGPIN))
     &        ALLOCATE (ZGPIN(NPROMA,IFLDSIN))
            IF (.NOT.LL2D) THEN
              IF ((IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL.AND.
     &            CDCONF(4:4).NE.'N').OR.
     &            NCONF.EQ.401.OR.NCONF.EQ.501.OR.
     &            NCONF.EQ.601.OR.
     &            (NCONF.EQ.801.AND..NOT.L801TL)) THEN
               DO JKGLO=1,NGPTOTA,NPROMA
                ICEND=MIN(NPROMA,NGPTOTA-JKGLO+1)
                ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
                IBL=(JKGLO-1)/NPROMA+1
                IOFF=JKGLO
                IIOFF=IOFF*INHD+1-INHD

!          move data from ZGP buffer to aux buffer
                ZGPIN(1:ICEND,1:IFLDSIN)=ZGP(1:ICEND,1:IFLDSIN,IBL)

                CALL CPG(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO,ICENDE
     &                  ,KWORK,ZWORK,IMLAT,ZSLBUF1AUX,ZGP(1,1,IBL)
     &                  ,RCORI(IOFF),GEMU(IOFF),GSQM2(IOFF),GELAM(IOFF)
     &                  ,GESLO(IOFF),GECLO(IOFF),GM(IOFF),RATATH(IOFF)
     &                  ,RATATX(IOFF),GOMVRL(IOFF)
     &                  ,GOMVRM(IOFF),GNORDL(IOFF),GNORDM(IOFF)
     &                  ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &                  ,OROGLL(IIOFF),OROGMM(IIOFF),OROGLM(IIOFF)
     &                  ,ZGPIN(1,IVORT0),ZGPIN(1,IDIVT0),ZGPIN(1,IUT0)
     &                  ,ZGPIN(1,IVT0)  ,ZGPIN(1,ITT0)  ,ZGPIN(1,IQT0)
     &                  ,ZGPIN(1,IO3T0) ,ZGPIN(1,ILT0)  ,ZGPIN(1,IIT0)  
     &                  ,ZGPIN(1,ISPD0) ,ZGPIN(1,ISVD0) ,ZGPIN(1,ISVT0) 
     &                  ,ZGPIN(1,ISPT0)
     &                  ,ZGPIN(1,IUT0L) ,ZGPIN(1,IVT0L) ,ZGPIN(1,ITT0L)
     &                  ,ZGPIN(1,IQT0L) ,ZGPIN(1,IO3T0L),ZGPIN(1,ILT0L)
     &                  ,ZGPIN(1,IIT0L) ,ZGPIN(1,ISPD0L),ZGPIN(1,ISVD0L)
     &                  ,ZGPIN(1,ISVT0L),ZGPIN(1,ISPT0L)
     &                  ,ZGPIN(1,ITT0M) ,ZGPIN(1,IQT0M) ,ZGPIN(1,IO3T0M)
     &                  ,ZGPIN(1,ILT0M) ,ZGPIN(1,IIT0M) ,ZGPIN(1,ISPD0M)
     &                  ,ZGPIN(1,ISVD0M),ZGPIN(1,ISVT0M),ZGPIN(1,ISPT0M)
     &                  ,ZGPIN(1,IAT0)
     &                  ,ZGPIN(1,IEVT0 )
     &                  ,ZGTC(1,IRAB3C,IBL),ZGTC(1,IRAB4C,IBL)
     &                  ,ZGTC(1,IRAB6C,IBL),ZGTC(1,IRAB3N,IBL)
     &                  ,ZGTC(1,IRAB4N,IBL),ZGTC(1,IRAB6N,IBL)
     &                  ,ZGTC(1,IRAT1C,IBL),ZGTC(1,IRAT2C,IBL)
     &                  ,ZGTC(1,IRAT3C,IBL),ZGTC(1,IRAT4C,IBL)
     &                  ,ZGTC(1,IRAT5C,IBL),ZGTC(1,IRAT1N,IBL)
     &                  ,ZGTC(1,IRAT2N,IBL),ZGTC(1,IRAT3N,IBL)
     &                  ,ZGTC(1,IRAT4N,IBL),ZGTC(1,IRAT5N,IBL)
     &                  ,ZGTC(1,ICOR,IBL),ZGTC(1,IAC,IBL))

!          move data from blocked form to latitude (NASLB1) form
                IF (LSLAG) THEN
                  DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTA)
                    ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
                  ENDDO
                ENDIF
                IF (LLNSIA) THEN
                  IPCT=IMLAT
                  LLIOGPN = .FALSE.
                    CALL ESTRCP(ISTROW,IENDROW,1,ICENDE
     &                         ,ZGPIN(1,ISPD0),ZGPIN(1,ISVD0)
     &                         ,ZGPIN(1,ISPD0L),ZGPIN(1,ISPD0M)
     &                         ,ZGPIN(1,ISVD0L),ZGPNH(1,IGPN3Y,IBL)
     &                         ,ZGPNH(1,IGPNRR,IBL),ZGPNH(1,IGPNGL,IBL)
     &                         ,ZGPNH(1,IGPNGM,IBL),ZGPNH(1,IGPNWW,IBL))
                    IST  = 1
                    IEND = ICENDE
                    IOFFGPNH = NSTAGNB(IPCT)+(JKGLO-1)*NFGPNH
                    CALL SC2WRG(NPROMA,IPCT,NFGPNH,NIOGPNH,NDGSA
     &                         ,GPNHBUF,NLENGNB,NSTAGNB(IPCT),JKGLO
     &                         ,LLIOGPN,IST,IEND,NPCKFGN,NEXPBGN
     &                         ,ZGPNH(1,IGPNH,IBL))
                ENDIF
               ENDDO 
              ENDIF
              IF ((IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL.AND.
     &            LLNSIN).OR.(LRUBC.AND.LLNSIN)) THEN
               IF (LRUBC) THEN 
                 ZGPTOT=NGPTOT
               ELSE 
                 ZGPTOT=NGPTOTA
               ENDIF 
               DO JKGLO=1,ZGPTOT,NPROMA
                 ICEND=MIN(NPROMA,ZGPTOT-JKGLO+1)
                 IBL=(JKGLO-1)/NPROMA+1
                 IOFF=JKGLO
                 ZGPIN(1:ICEND,1:IFLDSIN)=ZGP(1:ICEND,1:IFLDSIN,IBL)
                 CALL GNHSIM(ISTROW,IENDROW,1,ICEND,JKGLO
     &            ,GM(IOFF),OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &            ,OROGLL(IIOFF),OROGMM(IIOFF),OROGLM(IIOFF)
     &            ,ZGPIN(1,IUT0),ZGPIN(1,IVT0),ZGPIN(1,ITT0)
     &            ,ZGPIN(1,IQT0),ZGPIN(1,IIT0),ZGPIN(1,ILT0)
     &            ,ZGPIN(1,ISVD0),ZGPIN(1,ISPT0),ZGPNH(1,IGPN3Y,IBL)
     &            ,ZGPNH(1,IGPNRR,IBL),ZGPNH(1,IGPNGL,IBL)
     &            ,ZGPNH(1,IGPNGM,IBL),ZGPNH(1,IGPNWW,IBL)
     &            ,ZGP(1,1,IBL)
     &            ,ZGPIN(1,IVORT0),ZGPIN(1,IDIVT0)
     &            ,ZGPIN(1,IUT0L) ,ZGPIN(1,IVT0L))
               ENDDO
              ENDIF
            ELSE
              DO JKGLO=1,NGPTOTA,NPROMA
                ICEND=MIN(NPROMA,NGPTOTA-JKGLO+1)
                IBL=(JKGLO-1)/NPROMA+1
                IOFF=JKGLO
!          move data from ZGP buffer to aux buffer
                ZGPIN(1:ICEND,1:IFLDSIN)=ZGP(1:ICEND,1:IFLDSIN,IBL)
                CALL CPG2(CDCONF(4:4),ISTROW,IENDROW,ICEND,JKGLO
     &                   ,ZSLBUF1AUX,ZGP(1,1,IBL)
     &                   ,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)
     &                   ,GOMVRL(IOFF),GOMVRM(IOFF)
     &                   ,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)
     &                   ,ZGPIN(1,IUT0)  ,ZGPIN(1,IVT0)
     &                   ,ZGPIN(1,IUT0L) ,ZGPIN(1,IVT0L)
     &                   ,ZGPIN(1,IDIVT0),ZGPIN(1,IVORT0)
     &                   ,ZGPIN(1,ISPT0) ,ZGPIN(1,ISPT0L)
     &                   ,ZGPIN(1,ISPT0M))
!          move data from blocked form to latitude (NASLB) form
                IF (LSLAG) THEN
                  DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOTA)
                    ZSLBUF1(NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
            IF (ALLOCATED(ZGPIN)) DEALLOCATE(ZGPIN)
 
!*       3.5  DISTRIBUTED MEMORY : SEMI-LAGRANGIAN COMMUNICATION
 
            IF (LSLAG) THEN
              IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
              CALL GSTATS(8,2)
              CALL GSTATS(51,0)

              IF (NPROC.GT.1) THEN
                CALL SLCOMM(NSLWIDE,NASLB1,NSLPROCS,NSLMPBUFSZ,NSLRPT,
     &                      NSLSPT,NSLSENDPOS,NSLRECVPOS,NSENDPTR,
     &                      NRECVPTR,NSLCOMM,NFLDSLB1,ZSLBUF1)
              ENDIF

              IF (.NOT.LELAM) THEN
                CALL SLEXTPOL(NSLWIDE,NSLSTA,NSLONL,NSLOFF,NASLB1,
     &                        NFLDSLB1,ZSLBUF1,RPARSL1)
              ELSE
                CALL ESLEXTPOL(NASLB1,NFLDSLB1,ZSLBUF1)
              ENDIF

              CALL GSTATS(51,1)
              CALL GSTATS(8,3)
            ENDIF

          ENDIF
        ENDIF
      ENDIF

!*       3.6  LAGGED PART,WAIT EVENTS.

      IF (CDCONF(4:4).NE.'0') THEN
        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
            IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))

!*       3.7  LAGGED PART OF GRIDPOINT COMPUTATIONS.

            IF (.NOT.LL2D) THEN
              LLDIAB= (LMPHYS.OR.LEPHYS) .AND. LAGPHY
              LLADNMI= CDCONF(4:4).EQ.'E' .OR. CDCONF(4:4).EQ.'F'
              IF ( LEPHYS .AND. LAGPHY .AND. LLDIAB .AND. .NOT.LLADNMI
     &             .AND. LERADI .AND. MOD(NSTEP,NRADFR).EQ.0 ) THEN
                CALL GSTATS(8,2)
                CALL GSTATS(13,0)
                CALL RADDRV(ISTROWL,IENDROWL,KWORK,ZWORK,1,NGPTOT
     &                     ,IMAXFLDS,NGPBLKS
     &                     ,GELAM(1),GEMU(1),GESLO(1),GECLO(1),ZGP)
                CALL GSTATS(13,1)
                CALL GSTATS(8,3)
              ENDIF
            ENDIF
            IFLDSGT1A=IFLDSGT1+NFGPUA
            IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE(ZGT1A(NPROMA,IFLDSGT1A))
            IF (.NOT.LL2D) THEN
              IF ((IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL.AND.
     &            CDCONF(4:4).NE.'N').OR.
     &            NCONF.EQ.401.OR.NCONF.EQ.501.OR.
     &            NCONF.EQ.601.OR.
     &            (NCONF.EQ.801.AND..NOT.L801TL))  THEN
                DO JKGLO=1,NGPTOTA,NPROMA
                  ICEND=MIN(NPROMA,NGPTOTA-JKGLO+1)
                  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
                  IBL=(JKGLO-1)/NPROMA+1
                  IOFF=JKGLO
                  CALL CPGLAG(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO
     &                     ,ICENDE,KWORK,ZWORK,IMLATLAG,NASLB1,ZSLBUF1
     &                     ,ZGP(1,1,IBL),RCORI(IOFF),GEMU(IOFF)
     &                     ,GELAM(IOFF),GESLO(IOFF),GECLO(IOFF),GM(IOFF)
     &                     ,OROG(IOFF),GNORDL(IOFF),GNORDM(IOFF)
     &                     ,GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)
     &                     ,RINDX(IOFF),RINDY(IOFF),GAW(IOFF)
     &                     ,RSTOPHU(IOFF),RSTOPHV(IOFF)
     &                     ,RSTOPHT(IOFF),RSTOPHQ(IOFF)
     &                     ,ZGT1A(1,IUT1) ,ZGT1A(1,IVT1) ,ZGT1A(1,ITT1)
     &                     ,ZGT1A(1,IQT1) ,ZGT1A(1,IO3T1),ZGT1A(1,ILT1) 
     &                     ,ZGT1A(1,IIT1) ,ZGT1A(1,ISPD1),ZGT1A(1,ISVD1)
     &                     ,ZGT1A(1,ISVT1),ZGT1A(1,ISPT1),ZGT1A(1,IAT1)
     &                     ,ZGT1A(1,IVVELPP), ZGT1A(1,ITPP))

                 ZGP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
                ENDDO
              ELSEIF ((IENDROWL.GE.NDGUNL.AND.ISTROWL.LE.NDGUXL.AND.
     &                LLNSIN ).OR.(LRUBC.AND.LLNSIN)) THEN
                ZGT1A=0.
                IF (LRUBC) THEN
                  ZGPTOT=NGPTOT
                ELSE
                  ZGPTOT=NGPTOTA
                ENDIF
                DO JKGLO=1,ZGPTOT,NPROMA
                  ICEND=MIN(NPROMA,ZGPTOT-JKGLO+1)
                  IBL=(JKGLO-1)/NPROMA+1
                  CALL GNHSIMLAG(ISTROWL,IENDROWL,1,ICEND,JKGLO
     &                 ,ZGP(1,1,IBL),ZGT1A(1,ISPD1),ZGT1A(1,ISPT1))
                 ZGP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
                ENDDO
              ENDIF
            ELSE
              DO JKGLO=1,NGPTOTA,NPROMA
                ICEND=MIN(NPROMA,NGPTOTA-JKGLO+1)
                IBL=(JKGLO-1)/NPROMA+1
                IOFF=JKGLO
                CALL CPG2LAG(CDCONF(4:4),ISTROWL,IENDROWL,ICEND,JKGLO
     &                      ,NASLB1,ZSLBUF1,ZGP
     &                      ,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)
     &                      ,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF)
     &                      ,GNORDM(IOFF),RCOLON(IOFF)
     &                      ,RSILON(IOFF),RINDX(IOFF),RINDY(IOFF)
     &                      ,ZGT1A(1,IUT1),ZGT1A(1,IVT1),ZGT1A(1,ISPT1))
                ZGP(1:ICEND,1:IFLDSGT1A,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1A)
              ENDDO
            ENDIF
            DEALLOCATE (ZGT1A)
          ENDIF
        ENDIF
      ENDIF
      IF (LSLAG.AND.ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)

!     ------------------------------------------------------------------
!*       4.    POST-PROCESSING.
!              ---------------

      IF (CDCONF(5:5).NE.'0') THEN

!*       4.1  VERTICAL POST-PROCESSING COMPUTATIONS.

        IF (LLVFP) THEN
          IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
            IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
              ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))
              IF (.NOT.LFPOS) THEN
                IF (.NOT.ALLOCATED(ZGT1A))
     &            ALLOCATE (ZGT1A(NPROMA,NGT1+NFGPUA))
                DO JKGLO=1,NGPTOT,NPROMA
                  IBL=(JKGLO-1)/NPROMA+1
                  IOFF=JKGLO
                  IPCT=IMLATLAG
                  IST1=1
                  IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
                  CALL ECPOS(CDCONF(5:5),IST1,IEND1,IPCT,JKGLO
     &                      ,ZGP(1,IUT0  ,IBL),ZGP(1,IUT0L ,IBL)
     &                      ,ZGP(1,IDIVT0,IBL),ZGP(1,IVT0  ,IBL)
     &                      ,ZGP(1,IVT0L ,IBL),ZGP(1,IVORT0,IBL)
     &                      ,ZGP(1,ITT0  ,IBL),ZGP(1,ITT0L ,IBL)
     &                      ,ZGP(1,ITT0M ,IBL),ZGP(1,IQT0  ,IBL)
     &                      ,ZGP(1,IQT0L ,IBL),ZGP(1,IQT0M ,IBL)
     &                      ,ZGP(1,ILT0  ,IBL),ZGP(1,ILT0L ,IBL)
     &                      ,ZGP(1,ILT0M ,IBL),ZGP(1,IIT0  ,IBL)
     &                      ,ZGP(1,IIT0L ,IBL),ZGP(1,IIT0M ,IBL)
     &                      ,ZGP(1,ISPT0 ,IBL),ZGP(1,ISPT0L,IBL)
     &                      ,ZGP(1,ISPT0M,IBL),ZGP(1,ISVT0 ,IBL)
     &                      ,ZGP(1,IAT0  ,IBL),ZGP(1,ISPD0 ,IBL)
     &                      ,ZGP(1,ISVD0 ,IBL)
     &                      ,OROG(IOFF),RCORI(IOFF),OROGL(IOFF)
     &                      ,OROGM(IOFF),GM(IOFF),ZGT1A,IFLDSGT1)
                  ZGP(IST1:IEND1,1:IFLDSGT1,IBL)=
     &                 ZGT1A(IST1:IEND1,1:IFLDSGT1)
                ENDDO
              ELSE
                IF (CDCONF(5:5).NE.'L'.AND.CDCONF(5:5).NE.'Y') THEN
                  IFLDSGT1=NGT1FP
                  IF (IFLDSGT1.GT.0) THEN
                    IF(.NOT.ALLOCATED(ZGT1A))THEN
                      ALLOCATE (ZGT1A(NPROMA,IFLDSGT1))
                    ENDIF
                  ENDIF
                  DO JKGLO=1,NGPTOT,NPROMA
                    IBL=(JKGLO-1)/NPROMA+1
                    IOFF=JKGLO
                    IPCT=IMLATLAG
                    IST1=1
                    IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
                    CALL VPOS(CDCONF(5:5),IST1,IEND1,IPCT,JKGLO
     &                       ,IFLDSGT1,NAUXFPB,LFIT2,LFIT3,LFPUVDZ
     &                       ,LFPUVKP,NFPCLI,FPBL,LFPQ,LSNOWI,LSNOWO
     &                       ,FPVALH,FPVBH,NFPLEV
     &                       ,ZGP(1,IUT0  ,IBL),ZGP(1,IUT0L ,IBL)
     &                       ,ZGP(1,IDIVT0,IBL),ZGP(1,IVT0  ,IBL)
     &                       ,ZGP(1,IVT0L ,IBL),ZGP(1,IVORT0,IBL)
     &                       ,ZGP(1,ITT0  ,IBL),ZGP(1,ITT0L ,IBL)
     &                       ,ZGP(1,ITT0M ,IBL),ZGP(1,IQT0  ,IBL)
     &                       ,ZGP(1,IQT0L ,IBL),ZGP(1,IQT0M ,IBL)
     &                       ,ZGP(1,ILT0  ,IBL),ZGP(1,ILT0L ,IBL)
     &                       ,ZGP(1,ILT0M ,IBL),ZGP(1,IIT0  ,IBL)
     &                       ,ZGP(1,IIT0L ,IBL),ZGP(1,IIT0M ,IBL)
     &                       ,ZGP(1,ISPT0 ,IBL),ZGP(1,ISPT0L,IBL)
     &                       ,ZGP(1,ISPT0M,IBL),ZGP(1,ISVT0 ,IBL)
     &                       ,ZGP(1,IAT0  ,IBL),ZGP(1,ISPD0 ,IBL)
     &                       ,ZGP(1,ISVD0 ,IBL)
     &                       ,OROG(IOFF)  ,RCORI(IOFF) ,GM(IOFF)
     &                       ,OROGL(IOFF) ,OROGM(IOFF)
     &                       ,LFPMSLP,LFPORO,LFPGM ,LFPSP ,LFPFOL
     &                       ,LFPSU1 ,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS
     &                       ,NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND
     &                       ,NLEVSHUM,NLEVRHUM,NLEVSCVA,NLEVLWAT
     &                       ,NLEVSNOW,NLEVCLFR,NLEVDIVE,NLEVPSI
     &                       ,NLEVTETA,NLEVTHPW,NLEVVVEL,NLEVEPTH
     &                       ,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV
     &                       ,NLEVWEPV,NLEVUMOM,NLEVVORT,NLEVKHI
     &                       ,NLEVPRES,NLEVUA01,NLEVUA02,NLEVUA03
     &                       ,NLEVUA04,NLEVUA05,NLEVUA06,NLEVUA07
     &                       ,NLEVUA08,NLEVUA09,NLEVUA10,NLEVUA11
     &                       ,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15
     &                       ,NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL
     &                       ,NLVPUMOM,NLVPTEMP,NLVPGEOP,NLVPWIND
     &                       ,NLVPSHUM,NLVPRHUM,NLVPSCVA,NLVPLWAT
     &                       ,NLVPSNOW,NLVPCLFR,NLVPDIVE,NLVPPSI
     &                       ,NLVPTETA,NLVPTHPW,NLVPVVEL,NLVPEPTH
     &                       ,NLVPABSV,NLVPSTDF,NLVPSHDF,NLVPPOTV
     &                       ,NLVPWEPV,NLVPVMOM,NLVPVORT,NLVPKHI
     &                       ,NLVPPRES,NLVPUA01,NLVPUA02,NLVPUA03
     &                       ,NLVPUA04,NLVPUA05,NLVPUA06,NLVPUA07
     &                       ,NLVPUA08,NLVPUA09,NLVPUA10,NLVPUA11
     &                       ,NLVPUA12,NLVPUA13,NLVPUA14,NLVPUA15
     &                       ,NLVPUA16,NLVPPDEP,NLVPVDIV,NLVPWVEL
     &                       ,XFPLEV,NXFPLEV,ZGT1A(1,1),NFPVT0,CFPFMT)
                    IF( IFLDSGT1.GT.0 ) THEN
                      ZGP(IST1:IEND1,1:IFLDSGT1,IBL)=
     &                 ZGT1A(IST1:IEND1,1:IFLDSGT1)
                    ENDIF
                  ENDDO
                ELSE
                  IPCT=IMLATLAG
                  CALL ENDVPOS(CDCONF(5:5),IPCT
     &                        ,LFPMSLP,LFPORO,LFPGM,LFPSP,LFPFOL
     &                        ,LFPSU1,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS
     &                        ,NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND
     &                        ,NLEVSHUM,NLEVRHUM,NLEVSCVA,NLEVLWAT
     &                        ,NLEVSNOW,NLEVCLFR,NLEVDIVE,NLEVPSI
     &                        ,NLEVTETA,NLEVTHPW,NLEVVVEL,NLEVEPTH
     &                        ,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV
     &                        ,NLEVWEPV,NLEVUMOM,NLEVVORT,NLEVKHI
     &                        ,NLEVPRES,NLEVUA01,NLEVUA02,NLEVUA03
     &                        ,NLEVUA04,NLEVUA05,NLEVUA06,NLEVUA07
     &                        ,NLEVUA08,NLEVUA09,NLEVUA10,NLEVUA11
     &                        ,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15
     &                        ,NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL
     &                        ,NLVPUMOM,NLVPTEMP,NLVPGEOP,NLVPWIND
     &                        ,NLVPSHUM,NLVPRHUM,NLVPSCVA,NLVPLWAT
     &                        ,NLVPSNOW,NLVPCLFR,NLVPDIVE,NLVPPSI
     &                        ,NLVPTETA,NLVPTHPW,NLVPVVEL,NLVPEPTH
     &                        ,NLVPABSV,NLVPSTDF,NLVPSHDF,NLVPPOTV
     &                        ,NLVPWEPV,NLVPVMOM,NLVPVORT,NLVPKHI
     &                        ,NLVPPRES,NLVPUA01,NLVPUA02,NLVPUA03
     &                        ,NLVPUA04,NLVPUA05,NLVPUA06,NLVPUA07
     &                        ,NLVPUA08,NLVPUA09,NLVPUA10,NLVPUA11
     &                        ,NLVPUA12,NLVPUA13,NLVPUA14,NLVPUA15
     &                        ,NLVPUA16,NLVPPDEP,NLVPVDIV,NLVPWVEL
     &                        ,NXFPLEV,XFPLEV)
                ENDIF
              ENDIF
              IF (ALLOCATED(ZGT1A)) DEALLOCATE(ZGT1A)
            ENDIF
          ENDIF

        ELSEIF(LLHFP) THEN

!*          4.2  HORIZONTAL POST-PROCESSING COMPUTATIONS.
          IF (NFPWIDE.GT.0) THEN
            IAFPB1=NAFPB1
          ELSE
            IAFPB1=NPROMA*NGPBLKS
          ENDIF
          IF (IMLAT.GE.NDGSA.AND.IMLAT.LE.NSLBR) THEN
            IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
              ISTROW  = MAX(1,NSLBCT(1,IMLAT))
              IENDROW = MIN(NDGL,NSLBCT(2,IMLAT))

!*          4.2.1 NON-LAGGED PART OF COMPUTAIONS

              IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &            CDCONF(5:5).EQ.'E') THEN
                IFLDPHY=0
                IFLDCFU=0
                IFLDXFU=0
                IFLDAUX=NAUXFPB
                IGT0FPB=NGT0FPB
              ELSEIF(CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &               CDCONF(5:5).EQ.'X') THEN
                IFLDPHY=NPHYFPB
                IFLDCFU=NCFUFPB
                IFLDXFU=NXFUFPB
                IFLDAUX=0
                IGT0FPB=0
              ELSE
                CALL ABOR1('SCAN2MDM : INTERNAL ERROR CDCONF(5:5)')
              ENDIF
              IF (.NOT.ALLOCATED(ZFPBUF1AUX))
     &         ALLOCATE(ZFPBUF1AUX(NPROMA,KDIM2FP1))
              IF (.NOT.ALLOCATED(ZFPBUF2AUX))
     &         ALLOCATE(ZFPBUF2AUX(NPROMA,NFPVT0))
              IF (.NOT.ALLOCATED(ZFPBUF1))
     &         ALLOCATE(ZFPBUF1(IAFPB1,KDIM2FP1))
              IF (.NOT.ALLOCATED(ZFPBUF2))
     &         ALLOCATE(ZFPBUF2(IAFPB1,NFPVT0))
              ZPARFP1(:)=1.
              ZPARFP2(:)=1.
              IF ((IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL)
     &            .OR.NFPWIDE.EQ.0) THEN
                DO JKGLO=1,NGPTOT,NPROMA
                  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
                  IBL=(JKGLO-1)/NPROMA+1
                  IOFF=JKGLO
                  CALL HPOS(CDCONF(5:5),ISTROW,IENDROW,ICEND,JKGLO,
     &                    NFPB1,NFPB2,
     &                    RCORI(IOFF),GM(IOFF),OROG(IOFF),
     &                    KDIM2FP1,IGT0FPB,IFLDAUX,IFLDXFU,IFLDCFU,
     &                    IFLDPHY,ZGP(1,1,IBL),ZPARFP1,ZPARFP2,
     &                    ZFPBUF1AUX,ZFPBUF2AUX)
                  IF (KDIM2FP1.GT.0) THEN
                    IF (NFPWIDE.GT.0) THEN
                      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                        ZFPBUF1(NFPCORE(JROF),:)=
     &                  ZFPBUF1AUX(JROF-JKGLO+1,:)
                      ENDDO
                    ELSE
                      IOFFBL=(IBL-1)*NPROMA
                      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                        ZFPBUF1(IOFFBL+JROF-JKGLO+1,:)=
     &                  ZFPBUF1AUX(JROF-JKGLO+1,:)
                      ENDDO
                    ENDIF
                  ENDIF
                  IF (CDCONF(5:5).NE.'A'.AND.NFPVT0.GT.0) THEN
                    IF (NFPWIDE.GT.0) THEN
                      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                        ZFPBUF2(NFPCORE(JROF),:)=
     &                  ZFPBUF2AUX(JROF-JKGLO+1,:)
                      ENDDO
                    ELSE
                      IOFFBL=(IBL-1)*NPROMA
                      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
                        ZFPBUF2(IOFFBL+JROF-JKGLO+1,:)=
     &                  ZFPBUF2AUX(JROF-JKGLO+1,:)
                      ENDDO
                    ENDIF
                  ENDIF
                ENDDO
              ENDIF
              IF (ALLOCATED(ZFPBUF1AUX)) DEALLOCATE(ZFPBUF1AUX)
              IF (ALLOCATED(ZFPBUF2AUX)) DEALLOCATE(ZFPBUF2AUX)

!*          4.2.2 DISTRIBUTED MEMORY: COMMUNICATION BETWEEN PROCESSORS

              IF (NFPWIDE.GT.0) THEN
 
!               Buffer "FPBUF1":

                IF (KDIM2FP1.GT.0) THEN
                  IF (NPROC.GT.1) THEN
                    CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,
     &               NFPRPT,NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,
     &               NFPRECVPTR,NFPCOMM,KDIM2FP1,ZFPBUF1)
                  ENDIF

                  CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,
     &             KDIM2FP1,ZFPBUF1,ZPARFP1)
                ENDIF

!               Buffer "FPBUF2":

                IF (CDCONF(5:5).NE.'A'.AND.NFPVT0.GT.0) THEN
                  IF (NPROC.GT.1) THEN
                    CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,
     &               NFPRPT,NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,
     &               NFPRECVPTR,NFPCOMM,NFPVT0,ZFPBUF2)
                  ENDIF

                  CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,
     &             NFPVT0,ZFPBUF2,ZPARFP2)
                ENDIF

              ENDIF

            ENDIF
          ENDIF

!*          4.2.3 LAGGED PART, WAIT EVENTS.

          IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
            IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
              ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
              IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))

!*          4.2.4 LAGGED PART OF HORIZONTAL POST-PROCESSING

              IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &            CDCONF(5:5).EQ.'E') THEN
                IFPPHY=0
                IFPDYN=NDYNFPB
              ELSEIF (CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &                CDCONF(5:5).EQ.'X') THEN
                IFPPHY=NPHYFPB+NCFUFPB+NXFUFPB
                IFPDYN=0
              ELSE
                CALL ABOR1('SCAN2MDM : INTERNAL ERROR CDCONF(5:5)')
              ENDIF
              IF ((IENDROW.GE.NDGUNL.AND.ISTROW.LE.NDGUXL)
     &            .OR.NFPWIDE.EQ.0) THEN
               CALL HPOSLAG(ISTROWL,IENDROWL,NMESSP,NMESSP,
     &                     KDIM2FP1,IFPDYN,IFPPHY,IAFPB1,
     &                     CDCONF(5:5),NFPVT0,ZFPBUF1,ZFPBUF2)
              ENDIF
            ENDIF
          ENDIF
          IF (ALLOCATED(ZFPBUF1)) DEALLOCATE(ZFPBUF1)
          IF (ALLOCATED(ZFPBUF2)) DEALLOCATE(ZFPBUF2)
        ELSE
          CALL ABOR1('SCAN2MDM : UNKNOWN CONFIGURATION CDCONF(5:5)')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       5.    GRID POINT CALCULATIONS FOR ANALYSIS.
!              ------------------------------------

!*       5.1  GRID PONT CALCULATIONS FOR JG

      IF (LLJGNR) THEN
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
            IF (.NOT.ALLOCATED(ZGT1A)) ALLOCATE (ZGT1A(NPROMA,IFLDSGT1))
            DO JKGLO=1,NGPTOT,NPROMA
              ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
              IBL=(JKGLO-1)/NPROMA+1
              IOFF=JKGLO
              IF (CDCONF(6:6).EQ.'A' .OR. CDCONF(6:6).EQ.'B') THEN
                CALL ABOR1(
     &           'SCAN2MDM: VEC2GP CONFIGURATION NOW IN SCAN2MTL')
              ELSEIF (CDCONF(6:6).EQ.'Y') THEN
                CALL SUSEPFCE (ISTROWL,IENDROWL,ICEND,JKGLO,
     &                         GM(IOFF),FGMWNE(IOFF))
              ELSEIF (CDCONF(6:6).EQ.'Z') THEN
                CALL SUSHFCE (ISTROWL,IENDROWL,ICEND,JKGLO,
     &                        ZGP(1,ITT0,IBL),ZGP(1,IQT0,IBL),
     &                        ZGP(1,ISPT0,IBL))
              ELSEIF (CDCONF(6:6).EQ.'G' .OR. CDCONF(6:6).EQ.'W') THEN
                CALL JGNR(CDCONF(6:6),ISTROWL,IENDROWL,ICEND,JKGLO
     &                   ,GEMU(IOFF),MAPMOCV(IOFF)
     &                   ,ZGP(1,IVORT0,IBL),ZGP(1,IDIVT0,IBL)
     &                   ,ZGP(1,ITT0,IBL),ZGP(1,IQT0,IBL)
     &                   ,ZGP(1,IO3T0,IBL),ZGP(1,ISVT0,IBL)
     &                   ,ZGP(1,ISPT0,IBL)
     &                   ,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)
     &                   ,ZGT1A(1,ITT1),ZGT1A(1,IQT1)
     &                   ,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)
     &                   ,ZGT1A(1,ISPT1))
                ZGP(1:ICEND,1:IFLDSGT1,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1)
              ELSEIF (CDCONF(6:6).EQ.'X') THEN
                CALL JGNRI (ISTROWL,IENDROWL,ICEND,JKGLO
     &                     ,GEMU(IOFF),MAPMOCV(IOFF)
     &                     ,ZGP(1,IVORT0,IBL),ZGP(1,IDIVT0,IBL)
     &                     ,ZGP(1,ITT0,IBL),ZGP(1,IQT0,IBL)
     &                     ,ZGP(1,IO3T0,IBL),ZGP(1,ISVT0,IBL)
     &                     ,ZGP(1,ISPT0,IBL)
     &                     ,ZGT1A(1,IVORT1),ZGT1A(1,IDIVT1)
     &                     ,ZGT1A(1,ITT1),ZGT1A(1,IQT1)
     &                     ,ZGT1A(1,IO3T1),ZGT1A(1,ISVT1)
     &                     ,ZGT1A(1,ISPT1)) 
                ZGP(1:ICEND,1:IFLDSGT1,IBL)=ZGT1A(1:ICEND,1:IFLDSGT1)
              ELSE
                CALL ABOR1 ('SCAN2MDM: INVALID VALUE FOR CDCONF(6:6)')
              ENDIF
            ENDDO
            DEALLOCATE (ZGT1A)

          ENDIF
        ENDIF
      ENDIF

!*       5.2  GRID POINT CALCULATIONS FOR CANARI

      IF (CDCONF(6:6).EQ.'1') THEN
        ITASK=1
        IF (IMLAT.GE.NDGSA .AND. IMLAT.LE.NSLBR) THEN
          IF (NSLBCT(3,IMLAT) .EQ. 1) THEN
            IPCT=IMLAT
            DO JKGLO=1,NGPTOT,NPROMA
              IBL=(JKGLO-1)/NPROMA+1
              IST=1
              IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
              CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,NLENGPPB,
     &                    NSTAGPPB(IPCT),JKGLO,LIOGPP,IST,IEND,
     &                    NPCKFGP,NEXPBGP,ZGPD)
! packing analysis points according to the required domain mask
              IMBUF=MCANRI0+2
              INDEX=0
              IOFF=JKGLO-1
              DO JROF = 1 , IEND
                IOFF=IOFF+1
                IF (ZGPD(JROF,IMBUF).GT.0.5) THEN
                  INDEX=INDEX+1
                  ZUT(INDEX,1:NFLEVG)=ZGT1(JROF,IUT1:IUT1+NFLEVG-1,IBL)
                  ZVT(INDEX,1:NFLEVG)=ZGT1(JROF,IVT1:IVT1+NFLEVG-1,IBL)
                  ZTT(INDEX,1:NFLEVG)=ZGT1(JROF,ITT1:ITT1+NFLEVG-1,IBL)
                  ZQT(INDEX,1:NFLEVG)=ZGT1(JROF,IQT1:IQT1+NFLEVG-1,IBL)
                  ZPS(INDEX)=ZGT1(JROF,ISPT1,IBL)
                  ZZGPD(INDEX,:)=ZGPD(JROF,:)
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
                CALL CAPOTX(ITASK,INBPT,ZUT,ZVT,ZTT,ZQT,ZPS,ZZGPD,
     &                      ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM,ZRCORI,
     &                      ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM,ZCAPER)
! results saving
                IOFF=JKGLO-1
                INDEX=0
                DO JROF = 1 , IEND
                  IOFF=IOFF+1
                  IF (ZGPD(JROF,IMBUF).GT.0.5) THEN
                    INDEX=INDEX+1
                    ZGT1(JROF,IUT1:IUT1+NFLEVG-1,IBL)=
     &                                    ZUT(INDEX,1:NFLEVG)
                    ZGT1(JROF,IVT1:IVT1+NFLEVG-1,IBL)=
     &                                    ZVT(INDEX,1:NFLEVG)
                    ZGT1(JROF,ITT1:ITT1+NFLEVG-1,IBL)=
     &                                    ZTT(INDEX,1:NFLEVG)
                    ZGT1(JROF,IQT1:IQT1+NFLEVG-1,IBL)=
     &                                    ZQT(INDEX,1:NFLEVG)
                    ZGT1(JROF,ISPT1,IBL)=ZPS(INDEX)
                    ZGPD(JROF,:)=ZZGPD(INDEX,:)
                    RSGPHI(:,IOFF)=ZSGPHI(:,INDEX)
                    RSGHUM(:,IOFF)=ZSGHUM(:,INDEX)
                    DO JI = 1 , NKVERT
                      RCAPER(1,JI,IOFF)=ZCAPER(1,JI,INDEX)
                      RCAPER(2,JI,IOFF)=ZCAPER(2,JI,INDEX)
                      RCAPER(3,JI,IOFF)=ZCAPER(3,JI,INDEX)
                    ENDDO
                  ENDIF
                ENDDO
                CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,
     &                      NLENGPPB,NSTAGPPB(IPCT),JKGLO,
     &                      LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGPD)
              ENDIF
            ENDDO
          ENDIF
        ENDIF
      ENDIF

      CALL GSTATS(8,1)
!     ------------------------------------------------------------------
!*       6.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA.
!              ----------------------------------------------------

      IF (CDCONF(7:7).NE.'0') THEN

!*       6.1  DIRECT FOURIER TRANSFORMS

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
        IF (CDCONF(3:3).EQ.'1' .OR. CDCONF(3:3).EQ.'2') THEN
          CALL FTDIRH(CDCONF,IMLATLAG,LLWRTC0,ISTROWL,IENDROWL,
     &                IIFLDSGT1,IIFLDSGTC,IIFLDSFLTTC,
     &                NGT1+NFGPUA,NGPBLKS,KWORK,ZGT1,ZGTC)
        ELSE
          CALL FTDIRH(CDCONF,IMLATLAG,LLWRTC0,ISTROWL,IENDROWL,
     &                IIFLDSGT1,IIFLDSGTC,IIFLDSFLTTC,
     &                IMAXFLDS,NGPBLKS,KWORK,ZGP,ZGTC)
        ENDIF

!*       6.2  WRITE OUT UPPER AIR GRID-POINT DATA

        IF (IMLATLAG.GE.NDGSA .AND. IMLATLAG.LE.NSLBR) THEN
          IF (NSLBCT(4,IMLATLAG) .EQ. 1) THEN
            IF(LGPUA.AND..NOT.LLHFP.AND..NOT.LLVFP.AND.
     &         CDCONF(4:4).NE.'N') THEN
              IPCT=IMLATLAG
!    Adiabatic NNMI iteration
              LLADNMI= CDCONF(4:4).EQ.'E' .OR. CDCONF(4:4).EQ.'F'
              LLWRITE=.NOT.(LLADNMI .OR. CDCONF(4:4).EQ.'M')
              IF(LLWRITE) THEN
                DO JKGLO=1,NGPTOT,NPROMA
                  IBL = (JKGLO-1)/NPROMA+1
                  IST  = 1
                  IEND = MIN(NPROMA,NGPTOT-JKGLO+1)
                  CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA
     &             ,GPUABUF,NLENGUB,NSTAGUB(IPCT),JKGLO,LIOGPUA
     &             ,IST,IEND,NPCKFGU,NEXPBGU,ZGP(1,IGPUA,IBL))

                ENDDO
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)
      IF (ALLOCATED(ZGT1)) DEALLOCATE(ZGT1)
      IF (ALLOCATED(ZGT5)) DEALLOCATE(ZGT5)
      IF (ALLOCATED(ZGPNH)) DEALLOCATE(ZGPNH)
      IF (ALLOCATED(ZUT)) DEALLOCATE(ZUT)
      IF (ALLOCATED(ZVT)) DEALLOCATE(ZVT)
      IF (ALLOCATED(ZTT)) DEALLOCATE(ZTT)
      IF (ALLOCATED(ZQT)) DEALLOCATE(ZQT)
      IF (ALLOCATED(ZPS)) DEALLOCATE(ZPS)
      IF (ALLOCATED(ZGPD)) DEALLOCATE(ZGPD)
      IF (ALLOCATED(ZZGPD)) DEALLOCATE(ZZGPD)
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

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SCAN2MDM
