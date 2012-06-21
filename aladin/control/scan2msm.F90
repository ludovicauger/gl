SUBROUTINE SCAN2MSM (CDCONF,KWORK,KDIM2FP1,PSLBUF1,PSLBUF2,&
                     &KOBB1,POBBUF1,PFPBUF1)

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
!     ----------   SC2CGAPTC - compute pointers for gridpoint array
!                              corresponding to radiation coefficients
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
!        98-07-31 K. YESSAD   Removal of useless RSQM2 in 'CALL CPG'.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!          - removal of false comments about calls to SC2GTP.
!        98-08-27 R.El Khatib cleanup adiabatic pp
!        98-10-08 R.El Khatib remove useless ISTGLO while calling ENDVPOS or HPOSLAG
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        99-04-01 R.El Khatib use ZGT0(1,IEVT0) in fullpos
!        99-05-06 D.Dent      support for log surface pressure in FULL-POS
!        00-01-13 C.Fischer   call ejgnrgg/i for cdconf(6:6)=G/X
!        00-02-11 C. Temperton: computation of NVSEP.
!        00-04-12 D. Dent     Support for computation of 
!                             Montgomery geopotential in full-pos
!        00-06-15 C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        00-11-07 Y.Wang      move call to gnhsim from scan2m into cpg
!        00-07-28 R.El Khatib fullpos buffer 2 only in new conf. 'G' ;
!                 reorganize fullpos conf(5:5)
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGUN    ,NDGUX    ,&
            &NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,&
            &NFGPUA   ,NGTC     ,NG2D0    ,NG2D1    ,NG3D0    ,&
            &NG3D1    ,NG2D5    ,NG3D5    ,NGT0     ,NGT1     ,&
            &NPROMV   ,LGPUA    ,LSPQ     ,LSPO3    ,NFPGT0B  ,&
            &NDLUN    ,NDLUX    ,NFGPNH   ,NDGUNL   ,NDGUXL   ,&
            &NDSUR1
USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,&
            &LFPOS    ,LSPRT    ,LOBS     ,&
            &LOBSC1   ,LOBSREF  ,LMESSP   ,LRETC    ,LWRTC    ,&
            &LRUBC    ,LRETCFOU ,LWRTCFOU ,&
            &LNHDYN   ,LFULLIMP ,&
            &LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMMUL   , ONLY : M        ,MLAT
USE YOMDYN   , ONLY : VMAXTORO ,NCURRENT_ITER, NSITER
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,&
            &RATATH   ,RATATX   ,NSTAGP   ,NLOEN    ,NGPTOTG  ,NGPTOTMX
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
            &GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM    ,&
            &OROGLL   ,OROGMM   ,OROGLM   ,GAW      ,GELAT    ,&
            &RCORIC   ,GNORDLCL ,GNORDMCL ,GNORDMCM
USE YOMJG    , ONLY : FGMWNE   ,MAPMOCV
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSC2EV   ,&
            &NSC2EVO  ,NSC2EVH  ,NSLWIDE  ,NSLB1    ,NSLB2    ,&
            &NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1 ,NSLBR    ,NFPB1    ,&
            &NFPWIDE  ,NOBB1    ,NBFPOB1  ,NBFPSL1
USE YOMVRTL  , ONLY : L801TL
USE YOMGPUAB , ONLY : GPUABUF
USE YOMGPPB  , ONLY : GPPBUF
USE YOMDPHY  , ONLY : NGP
USE YOMFPC   , ONLY : FPBL     ,LFPQ     ,LSNOWI   ,LSNOWO
USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
USE YOMFP4   , ONLY : NGT1FP   ,NAUXFPB  ,NGT0FPB  ,NDYNFPB  ,&
            &NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMVPOS  , ONLY : XFPLEV   ,NXFPLEV
USE YOMVX    , ONLY : VMOXM
USE YOMRINC  , ONLY : LNEGHYP
USE PTRFPB2  , ONLY : NFPVT0
USE YOERAD   , ONLY : NRADFR
USE YOEPHY   , ONLY : LEPHYS   ,LERADI   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS
USE YOMMP    , ONLY : NPSP
USE YOMSTOPH , ONLY : RSTOPHU  ,RSTOPHV  ,RSTOPHT  ,RSTOPHQ
USE YOMPM3A  , ONLY : NKVERT
USE QASSET   , ONLY : ESIG
USE QAGPSF   , ONLY : RSGPHI   ,RSGHUM   ,RCAPER
USE QALORI   , ONLY : QCAGUE
USE PTRGP0   , ONLY : MCANRI0
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N ,&
           &RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C ,&
           &RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N ,&
           &RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE YOMRCOEF , ONLY : LRCOEF
USE YOMSPTC  , ONLY : SPAC
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE YEMVARGP , ONLY : GVARGP


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM2FP1
INTEGER_M :: KOBB1
INTEGER_M :: KWORK



CHARACTER*9 CDCONF
REAL_B :: PSLBUF1(NPROMA,NFLDSLB1,NSLB1)
REAL_B :: PSLBUF2(NPROMA,NFLDSLB2,NSLB2)
REAL_B :: POBBUF1(NPROMA,NFLDOBB1,KOBB1)
REAL_B :: PFPBUF1(NPROMA,KDIM2FP1,NFPB1)
REAL_B :: ZWORK(KWORK)
REAL_B :: ZQT0(NPROMV,NFLEVG),ZTT0(NPROMV,NFLEVG)
REAL_B :: ZGT0(NPROMA,NGT0+NFGPUA)
REAL_B :: ZGT1(NPROMA,NGT1+NFGPUA)
REAL_B :: ZGT5(NPROMA,NG3D5*NFLEVG+NG2D5)
REAL_B :: ZGTC(NPROMA,NGTC)
REAL_B :: ZPARFP1(KDIM2FP1)
REAL_B :: ZVMX(NFLEVG)
REAL_B :: ZGPNAUX(NGPTOTG), ZSTOBUF(NGPTOTMX)

REAL_B,DIMENSION(:,:),ALLOCATABLE :: ZUT,ZVT,ZTT,ZQT,ZZGP,ZGP
REAL_B,DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU
REAL_B,DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
REAL_B,DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM
REAL_B,DIMENSION(:,:,:),ALLOCATABLE :: ZCAPER

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAC, IAT0, IAT1, IAT5, ICOR, IDIVT0, IDIVT1,&
             &IDIVT5, IDUM, IEND, IEND1, IENDROW, IENDROWL, &
             &IEVT0, IFLDAUX, IFLDCFU, IFLDPHY, IFLDSFLT, &
             &IFLDSFLTTC, IFLDSGT0, IFLDSGT1, IFLDSGT5, &
             &IFLDSGTC, IFLDXFU, IFPDYN, IFPPHY, IGLN, &
             &IGLX, IGPN3Y, IGPNGL, IGPNGM, IGPNH, IGPNRR, &
             &IGPNWW, IGPTSK, IGPUA, IGT0FPB, IGT1, IHVT0, &
             &IHVT0L, IHVT0M, IHVT1, IHVT1L, IHVT1M, IHVT5, &
             &IHVT5L, IHVT5M, IIFLDSFLTTC, IIFLDSGT1, IIFLDSGTC, &
             &IIT0, IIT0L, IIT0M, IIT1, IIT1L, IIT1M, IIT5, &
             &IIT5L, IIT5M, ILT0, ILT0L, ILT0M, ILT1, ILT1L, &
             &ILT1M, ILT5, ILT5L, ILT5M, IMBUF, IMLAT, &
             &IMLATLAG, IMLATLAGR, INBPT, INDEX, INHD, &
             &INUL, IO3T0, IO3T0L, IO3T0M, IO3T1, IO3T1L, &
             &IO3T1M, IO3T5, IO3T5L, IO3T5M, IOFF, IPCT, IPROC, &
             &IPTX, IQT0, IQT0L, IQT0M, IQT1, IQT1L, IQT1M, &
             &IQT5, IQT5L, IQT5M, IRAB3C, IRAB3N, IRAB4C, &
             &IRAB4N, IRAB6C, IRAB6N, IRAT1C, IRAT1N, IRAT2C, &
             &IRAT2N, IRAT3C, IRAT3N, IRAT4C, IRAT4N, IRAT5C, &
             &IRAT5N, ISPD0, ISPD0L, ISPD0M, ISPD1, ISPD1L, &
             &ISPD1M, ISPD5, ISPD5L, ISPD5M, ISPT0, ISPT0L, &
             &ISPT0M, ISPT1, ISPT1L, ISPT1M, ISPT5, ISPT5L, &
             &ISPT5M, IST, IST1, ISTROW, ISTROWL, ISVD0, &
             &ISVD0L, ISVD0M, ISVD1, ISVD1L, ISVD1M, ISVD5, &
             &ISVD5L, ISVD5M, ISVT0, ISVT0L, ISVT0M, ISVT1, &
             &ISVT1L, ISVT1M, ISVT5, ISVT5L, ISVT5M, ITASK, &
             &ITPP, ITT0, ITT0L, ITT0M, ITT1, ITT1L, ITT1M, &
             &ITT5, ITT5L, ITT5M, IUT0, IUT0L, IUT1, IUT1L, &
             &IUT5, IUT5L, IVORT0, IVORT1, IVORT5, IVT0, &
             &IVT0L, IVT1, IVT1L, IVT5, IVT5L, IVVELPP, &
             &J, JGL, JLAT, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLADNMI, LLDERR, LLDIAB, LLHFP, LLJGNR,&
           &LLNSIA, LLNSIN, LLRCOEF, LLRETC, LLRETCFOU, LLVFP, LLWRITE,&
           &LLWRTC, LLWRTC0, LLWRTCFOU, LLWRTCFOU0


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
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
ZGT0=_ZERO_
ZGT1=_ZERO_
LLNSIA=LNHDYN.AND.NSITER > 0.AND.NCURRENT_ITER == 0
LLNSIN=(LNHDYN.OR.LRUBC).AND.CDCONF(4:4) == 'S'
IF (LNHDYN.OR.LRUBC) THEN
  INHD=1
ENDIF

CALL INI1SCAN2M(CDCONF,NCONF,LLDERR,LL2D,LLVFP,LLHFP,LLJGNR)

LLRETC=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E').AND.LRETC
LLRETCFOU=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E')&
 &.AND.LRETCFOU
LLWRTC0=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A').AND.(NSTEP == 1).AND.LWRTC
LLWRTC=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A').AND.LWRTC
LLWRTCFOU=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A').AND.LWRTCFOU
LLWRTCFOU0=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A').AND.(CDCONF(4:4) == 'A')&
 &.AND.(NSTEP == 1).AND.LWRTCFOU
LLRCOEF=(.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E').AND.LRCOEF

!*       1.2   CONDITIONNAL ARRAYS ALLOCATION (for OI)

IF (CDCONF(6:6) == '1') THEN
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
  ALLOCATE(ZESIG(2*NFLEVG+5,NPROMA))
  ALLOCATE(ZSGPHI(NFLEVG,NPROMA))
  ALLOCATE(ZSGHUM(NFLEVG,NPROMA))
  ALLOCATE(ZCAPER(3,NKVERT,NPROMA))
  CALL TSKVAL(ITASK,IGPTSK)
ENDIF

!*       1.3   LOOP CONTROL

130 CONTINUE
IMLAT=INCINT(MLAT,1)


!    -------------------------------------------------------------------
!*       2.    READ IN FOURIER DATA, PERFORM INVERSE FOURIER TRANSFORM.
!              -------------------------------------------------------

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B') THEN
  CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT0,&
   &ZGTC,ISTROW,IENDROW,&
   &NG3D0*NFLEVL+NG2D0*NPSP,NGT0+NFGPUA,1)
ELSEIF (CDCONF(3:3) == 'P') THEN
  CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT0,&
   &ZGTC,ISTROW,IENDROW,NFPGT0B,NGT0+NFGPUA,1)
ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
  CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT5,&
   &ZGTC,ISTROW,IENDROW,&
   &NG3D5*NFLEVL+NG2D5*NPSP,NG3D5*NFLEVG+NG2D5,&
   &1)
ELSEIF (CDCONF(3:3) == '1'.OR.CDCONF(3:3) == '2') THEN
  CALL FTINVH(CDCONF(3:3),IMLAT,LLDERR,LLRETC,ZWORK,KWORK,ZGT1,&
   &ZGTC,ISTROW,IENDROW,&
   &NG3D1*NFLEVL+NG2D1*NPSP,NGT1+NFGPUA,1)
ENDIF

!    -------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!              ----------------------


IF (IMLAT <= NSLBR) THEN

!*       3.1   COMPUTE ADRESSES

  IF (NSLBCT(3,IMLAT)  ==  1) THEN
    IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B') THEN
      CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
       &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
       &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
       &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
       &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL &
       &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
    ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
      CALL SC2CGAP(IVORT5,IDIVT5,IUT5,IVT5,IUT5L,IVT5L &
       &,IHVT5,ITT5,IQT5,IO3T5,ILT5,IIT5,ISPD5,ISVD5 &
       &,IHVT5L,ITT5L,IQT5L,IO3T5L,ILT5L,IIT5L,ISPD5L,ISVD5L &
       &,IHVT5M,ITT5M,IQT5M,IO3T5M,ILT5M,IIT5M,ISPD5M,ISVD5M &
       &,ISVT5,ISVT5L,ISVT5M,ISPT5,ISPT5L,ISPT5M,INUL,IAT5,INUL &
       &,INUL,INUL,IFLDSGT5,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)
    ELSEIF (CDCONF(3:3)  ==  '1'.OR. CDCONF(3:3)  ==  '2') THEN
      CALL SC2CGAP(IVORT1,IDIVT1,IUT1,IVT1,IUT1L,IVT1L &
       &,IHVT1,ITT1,IQT1,IO3T1,ILT1,IIT1,ISPD1,ISVD1 &
       &,IHVT1L,ITT1L,IQT1L,IO3T1L,ILT1L,IIT1L,ISPD1L,ISVD1L &
       &,IHVT1M,ITT1M,IQT1M,IO3T1M,ILT1M,IIT1M,ISPD1M,ISVD1M &
       &,ISVT1,ISVT1L,ISVT1M,ISPT1,ISPT1L,ISPT1M,INUL,IAT1,INUL &
       &,INUL,INUL,IFLDSGT1,IFLDSFLT,LLDERR,.FALSE.,LRUBC,1,NFLEVG)

    ELSEIF (CDCONF(3:3)  ==  'P') THEN
      IFLDSGT0=NGT0FPB
      IFLDSFLT=NGT0FPB
    ENDIF
    CALL SC2CGAPTC(LLRCOEF,.FALSE.,LLRETC,LLWRTC,LLRETCFOU,LLWRTCFOU &
     &,IRAB3C,IRAB4C,IRAB6C,IRAB3N,IRAB4N,IRAB6N &
     &,IRAT1C,IRAT2C,IRAT3C,IRAT4C,IRAT5C &
     &,IRAT1N,IRAT2N,IRAT3N,IRAT4N,IRAT5N &
     &,ICOR,IAC &
     &,IFLDSGTC)
    IFLDSFLTTC=IFLDSGTC
  ENDIF

!*       3.2   READ UPPER AIR GRIDPOINT FILE

  IF (NSLBCT(3,IMLAT)  ==  1.AND. LGPUA.AND..NOT.LLHFP &
   &.AND.CDCONF(4:4) /= 'S') THEN
    IPCT  = IMLAT
    IST =NCIST(ISTROW)
    IEND=NCIEND(IENDROW)
    CALL SC2RDG(GPUABUF,IPCT,1,IST,IEND,ZGT0(1,IFLDSGT0+1))
  ENDIF

!*       3.24  CONVERSION OF TTx ARRAY FROM 'TV' TO T

  IF (LSPRT) THEN
    IF (NSLBCT(3,IMLAT)  ==  1) THEN
      ISTROW=MAX(1,NSLBCT(1,IMLAT))
      IENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
      IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B') THEN
        CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM &
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,ILT0),ZGT0(1,IIT0))
      ELSEIF (CDCONF(3:3) == 'C'.OR.CDCONF(3:3) == 'D') THEN
        CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM &
         &,ZGT5(1,ITT5),ZGT5(1,IQT5)&
         &,ZGT5(1,ILT5),ZGT5(1,IIT5))
      ELSEIF (CDCONF(3:3) == '1'.OR.CDCONF(3:3) == '2') THEN
        CALL CTVTOT(ISTROW,IENDROW,IDUM,IDUM &
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,ILT1),ZGT1(1,IIT1))
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*       3.3   COMPARISON WITH OBSERVATIONS.

IF (CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F') THEN
  IF (IMLAT >= NDGSA .AND. IMLAT <= NSLBR) THEN
    IF (NSLBCT(3,IMLAT)  ==  1) THEN

!*       3.3.1 NON-LAGGED PART OF COMPUTATIONS

      IOFF=NSTAGP(NSLBCT(1,IMLAT))
      IF (CDCONF(6:6)  ==  'C') THEN
        CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,KOBB1,POBBUF1 &
         &,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)&
         &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
         &,ZGT1(1,IUT1),ZGT1(1,IVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1),ZGT1(1,IO3T1)&
         &,ZGT1(1,ISPT1)&
         &,ZGT1(1,ILT1),ZGT1(1,IIT1),ZGT1(1,IAT1))
      ELSE
        IF (LOBS) THEN
          IF (LOBSC1.OR. LOBSREF) THEN
            IF (LOBSREF.AND.LNEGHYP) THEN
              CALL COPPZ(ISTROW,IENDROW,1,IDUM &
               &,ZGT0(1,IQT0),ZGT0(1,ITT0)&
               &,ZQT0,ZTT0)
              CALL QNEGHYP(ISTROW,IENDROW,1,IDUM &
               &,ZGT0(1,IQT0),ZGT0(1,ITT0)&
               &,ZGT0(1,ISPT0))
            ENDIF
            CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,KOBB1 &
             &,POBBUF1 &
             &,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)&
             &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
             &,ZGT0(1,IUT0),ZGT0(1,IVT0)&
             &,ZGT0(1,ITT0),ZGT0(1,IQT0),ZGT0(1,IO3T0)&
             &,ZGT0(1,ISPT0)&
             &,ZGT0(1,ILT0),ZGT0(1,IIT0),ZGT0(1,IAT0))
            IF (LOBSREF.AND.LNEGHYP) THEN
              CALL COPPZ(ISTROW,IENDROW,1,IDUM &
               &,ZQT0,ZTT0 &
               &,ZGT0(1,IQT0),ZGT0(1,ITT0))
            ENDIF
          ELSE
            IF (LNEGHYP) THEN
              CALL QNEGHYP(ISTROW,IENDROW,1,IDUM &
               &,ZGT5(1,IQT5),ZGT5(1,ITT5)&
               &,ZGT5(1,ISPT5))
            ENDIF
            CALL COBS(ISTROW,IENDROW,1,IDUM,1,.FALSE.,KOBB1 &
             &,POBBUF1 &
             &,GNORDL(IOFF),GNORDM(IOFF),ESIG(1,IOFF)&
             &,GM(IOFF),OROG(IOFF),RCORI(IOFF)&
             &,ZGT5(1,IUT5),ZGT5(1,IVT5)&
             &,ZGT5(1,ITT5),ZGT5(1,IQT5),ZGT5(1,IO3T5)&
             &,ZGT5(1,ISPT5)&
             &,ZGT5(1,ILT5),ZGT5(1,IIT5),ZGT5(1,IAT5))
          ENDIF
        ENDIF
      ENDIF

      IF (LMLTSK  .AND.  NSLWIDE /= 0) THEN
        DO JLAT = ISTROW,IENDROW
          CALL EVPOST(NSC2EVO(JLAT))
        ENDDO
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*       3.3.3 LAGGED PART, WAIT EVENTS.

IF (CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F') THEN
  IMLATLAG = IMLAT-NSLWIDE
  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
      ISTROWL = MAX(1,NSLBCT(1,IMLATLAG))
      IENDROWL= MIN(NDGL,NSLBCT(2,IMLATLAG))
      IF (LMLTSK .AND. NSLWIDE /= 0) THEN
        DO JLAT = 1 , MIN(NDGL,IENDROWL+NSLWIDE)
          CALL EVWAIT(NSC2EVO(JLAT))
        ENDDO
      ENDIF

!*       3.3.4 LAGGED PART OF COMPUTATIONS.

      IF (LOBS.AND.IENDROWL >= NDGUN.AND.ISTROWL <= NDGUX) THEN
        IF ( LELAM ) THEN
          CALL EXTX(ISTROWL,IENDROWL,NOBB1,NFLDOBB1,NBFPOB1,POBBUF1)
        ENDIF
        CALL COBSLAG(ISTROWL,IENDROWL,NPROMA,.FALSE.,KOBB1,POBBUF1)
      ENDIF
    ENDIF
  ENDIF
ENDIF

IF (IMLAT <= NSLBR) THEN
  IF (NSLBCT(3,IMLAT)  ==  1) THEN

!*       3.4   NON-LAGGED PART OF GRID-POINT COMPUTAIONS

    IF (CDCONF(4:4) /= '0') THEN
      IOFF=NSTAGP(NSLBCT(1,IMLAT))
      IF (.NOT.LL2D) THEN
        IF (IENDROW >= NDGUNL.AND.ISTROW <= NDGUXL) THEN
          ZVMX(:)=-999999._JPRB

          IF (CDCONF(4:4) /= 'S' .OR. LNHDYN) THEN

            CALL CPG(NCURRENT_ITER,LFULLIMP,LNHDYN,CDCONF(4:4)&
           &,LLRETCFOU,LLWRTCFOU0,LLRETC&
           &,ISTROW,IENDROW,ISTROW,IENDROW,IOFF&
           &,IDUM,1,IDUM,KWORK&
           &,ZWORK,IMLAT,PSLBUF1,PSLBUF2 &
           &,RCORI(IOFF),RCORIC(IOFF),GEMU(IOFF),GSQM2(IOFF),GELAM(IOFF)&
           &,GESLO(IOFF),GECLO(IOFF),GM(IOFF),RATATH(IOFF)&
           &,RATATX(IOFF),GOMVRL(IOFF)&
           &,GOMVRM(IOFF),GNORDL(IOFF),GNORDM(IOFF)&
           &,GNORDLCL(IOFF),GNORDMCL(IOFF),GNORDMCM(IOFF)&
           &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF)&
           &,OROGMM(IOFF),OROGLM(IOFF)&
           &,RBASCOTC(1,IOFF),RBASSITC(1,IOFF)&
           &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0),ZGT0(1,IUT0)&
           &,ZGT0(1,IVT0)  ,ZGT0(1,ITT0)  ,ZGT0(1,IQT0)&
           &,ZGT0(1,IO3T0) ,ZGT0(1,ILT0)  ,ZGT0(1,IIT0)&
           &,ZGT0(1,ISPD0),ZGT0(1,ISVD0)  ,ZGT0(1,ISVT0)&
           &,ZGT0(1,ISPT0)&
           &,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L) ,ZGT0(1,ITT0L)&
           &,ZGT0(1,IQT0L) ,ZGT0(1,IO3T0L),ZGT0(1,ILT0L)&
           &,ZGT0(1,IIT0L) ,ZGT0(1,ISPD0L),ZGT0(1,ISVD0L)&
           &,ZGT0(1,ISVT0L),ZGT0(1,ISPT0L)&
           &,ZGT0(1,ITT0M) ,ZGT0(1,IQT0M) ,ZGT0(1,IO3T0M)&
           &,ZGT0(1,ILT0M) ,ZGT0(1,IIT0M) ,ZGT0(1,ISPD0M)&
           &,ZGT0(1,ISVD0M),ZGT0(1,ISVT0M),ZGT0(1,ISPT0M)&
           &,ZGT0(1,IAT0)  ,ZGT0(1,IEVT0)&
           &,SPAC(1,1)&
           &,RFORAB3C(1,0,ISTROW),RFORAB4C(1,0,ISTROW)&
           &,RFORAB6C(1,0,ISTROW),RFORAB3N(1,0,ISTROW)&
           &,RFORAB4N(1,0,ISTROW),RFORAB6N(1,0,ISTROW)&
           &,RFORAT1C(1,0,ISTROW),RFORAT2C(1,0,ISTROW)&
           &,RFORAT3C(1,0,ISTROW),RFORAT4C(1,0,ISTROW)&
           &,RFORAT5C(1,0,ISTROW),RFORAT1N(1,0,ISTROW)&
           &,RFORAT2N(1,0,ISTROW),RFORAT3N(1,0,ISTROW)&
           &,RFORAT4N(1,0,ISTROW),RFORAT5N(1,0,ISTROW)&
           &,RFOCOR(1,0,ISTROW),RFOAC(1,0,ISTROW)&
           &,ZGTC(1,IRAB3C),ZGTC(1,IRAB4C)&
           &,ZGTC(1,IRAB6C),ZGTC(1,IRAB3N)&
           &,ZGTC(1,IRAB4N),ZGTC(1,IRAB6N)&
           &,ZGTC(1,IRAT1C),ZGTC(1,IRAT2C)&
           &,ZGTC(1,IRAT3C),ZGTC(1,IRAT4C)&
           &,ZGTC(1,IRAT5C),ZGTC(1,IRAT1N)&
           &,ZGTC(1,IRAT2N),ZGTC(1,IRAT3N)&
           &,ZGTC(1,IRAT4N),ZGTC(1,IRAT5N)&
           &,ZGTC(1,ICOR),ZGTC(1,IAC)&
           &,ZVMX,ZGPNAUX,ZSTOBUF(IOFF)&
           &,'CPG')

          ELSE IF(LFULLIMP .AND. CDCONF(4:4) == 'S' ) THEN

            CALL CPGX(NCURRENT_ITER,LFULLIMP,LNHDYN,CDCONF(4:4)&
           &,LLRETCFOU,LLWRTCFOU0,LLRETC&
           &,ISTROW,IENDROW,ISTROW,IENDROW,IOFF&
           &,IDUM,1,IDUM,KWORK&
           &,ZWORK,IMLAT,PSLBUF1,PSLBUF2 &
           &,RCORI(IOFF),GEMU(IOFF),GSQM2(IOFF),GELAM(IOFF)&
           &,GESLO(IOFF),GECLO(IOFF),GM(IOFF),RATATH(IOFF)&
           &,RATATX(IOFF),GOMVRL(IOFF)&
           &,GOMVRM(IOFF),GNORDL(IOFF),GNORDM(IOFF)&
           &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF)&
           &,OROGMM(IOFF),OROGLM(IOFF)&
           &,RBASCOTC(1,IOFF),RBASSITC(1,IOFF)&
           &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0),ZGT0(1,IUT0)&
           &,ZGT0(1,IVT0)  ,ZGT0(1,ITT0)  ,ZGT0(1,IQT0)&
           &,ZGT0(1,IO3T0) ,ZGT0(1,ILT0)  ,ZGT0(1,IIT0)&
           &,ZGT0(1,ISPD0),ZGT0(1,ISVD0)  ,ZGT0(1,ISVT0)&
           &,ZGT0(1,ISPT0)&
           &,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L) ,ZGT0(1,ITT0L)&
           &,ZGT0(1,IQT0L) ,ZGT0(1,IO3T0L),ZGT0(1,ILT0L)&
           &,ZGT0(1,IIT0L) ,ZGT0(1,ISPD0L),ZGT0(1,ISVD0L)&
           &,ZGT0(1,ISVT0L),ZGT0(1,ISPT0L)&
           &,ZGT0(1,ITT0M) ,ZGT0(1,IQT0M) ,ZGT0(1,IO3T0M)&
           &,ZGT0(1,ILT0M) ,ZGT0(1,IIT0M) ,ZGT0(1,ISPD0M)&
           &,ZGT0(1,ISVD0M),ZGT0(1,ISVT0M),ZGT0(1,ISPT0M)&
           &,ZGT0(1,IAT0)  ,ZGT0(1,IEVT0)&
           &,SPAC(1,1)&
           &,RFORAB3C(1,0,ISTROW),RFORAB4C(1,0,ISTROW)&
           &,RFORAB6C(1,0,ISTROW),RFORAB3N(1,0,ISTROW)&
           &,RFORAB4N(1,0,ISTROW),RFORAB6N(1,0,ISTROW)&
           &,RFORAT1C(1,0,ISTROW),RFORAT2C(1,0,ISTROW)&
           &,RFORAT3C(1,0,ISTROW),RFORAT4C(1,0,ISTROW)&
           &,RFORAT5C(1,0,ISTROW),RFORAT1N(1,0,ISTROW)&
           &,RFORAT2N(1,0,ISTROW),RFORAT3N(1,0,ISTROW)&
           &,RFORAT4N(1,0,ISTROW),RFORAT5N(1,0,ISTROW)&
           &,RFOCOR(1,0,ISTROW),RFOAC(1,0,ISTROW)&
           &,ZGTC(1,IRAB3C),ZGTC(1,IRAB4C)&
           &,ZGTC(1,IRAB6C),ZGTC(1,IRAB3N)&
           &,ZGTC(1,IRAB4N),ZGTC(1,IRAB6N)&
           &,ZGTC(1,IRAT1C),ZGTC(1,IRAT2C)&
           &,ZGTC(1,IRAT3C),ZGTC(1,IRAT4C)&
           &,ZGTC(1,IRAT5C),ZGTC(1,IRAT1N)&
           &,ZGTC(1,IRAT2N),ZGTC(1,IRAT3N)&
           &,ZGTC(1,IRAT4N),ZGTC(1,IRAT5N)&
           &,ZGTC(1,ICOR),ZGTC(1,IAC)&
           &,ZVMX)

          ENDIF

!       update vmoxm
          IF(.NOT.LSLAG) THEN
            IPROC=IMLAT+(1-NDGSA)
            DO JLEV=1,NFLEVG
              VMOXM(JLEV,IPROC)=MAX(VMOXM(JLEV,IPROC),ZVMX(JLEV))
            ENDDO
          ENDIF


          IF (LELAM.AND.LSLAG.AND.(CDCONF(4:4) == 'A'.OR.&
           &CDCONF(4:4) == 'T')) THEN
            CALL EXTX(ISTROW,IENDROW,NSLB1,NFLDSLB1,NBFPSL1,PSLBUF1)
          ENDIF
        ENDIF

      ELSE
        CALL CPG2(CDCONF(4:4),ISTROW,IENDROW,IDUM,1 &
         &,PSLBUF1,PSLBUF2 &
         &,RCORI(IOFF),GM(IOFF),RATATH(IOFF),RATATX(IOFF)&
         &,GOMVRL(IOFF),GOMVRM(IOFF)&
         &,OROG(IOFF),OROGL(IOFF),OROGM(IOFF)&
         &,ZGT0(1,IUT0)  ,ZGT0(1,IVT0)&
         &,ZGT0(1,IUT0L) ,ZGT0(1,IVT0L)&
         &,ZGT0(1,IDIVT0),ZGT0(1,IVORT0)&
         &,ZGT0(1,ISPT0) ,ZGT0(1,ISPT0L)&
         &,ZGT0(1,ISPT0M))
      ENDIF

!*       3.5   POST EVENTS.

      IF (LMLTSK .AND. NSLWIDE /= 0) THEN
        DO JLAT = ISTROW,IENDROW
          CALL EVPOST(NSC2EV(JLAT))
        ENDDO
      ENDIF
    ENDIF
  ENDIF
ENDIF

!*       3.6   LAGGED PART,WAIT EVENTS.

IF (CDCONF(4:4) /= '0') THEN
  IMLATLAG = IMLAT-NSLWIDE
  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
      ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
      IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))
      IF (LMLTSK .AND. NSLWIDE /= 0) THEN
        IF(LSLAG) THEN
          IGLN=1
          IGLX=MIN(NDGL,IENDROWL+NSLWIDE)
        ELSE
          IGLN=1
          IGLX=MIN(NDGL,IENDROWL)
        ENDIF
        DO JLAT = IGLN,IGLX
          CALL EVWAIT(NSC2EV(JLAT))
        ENDDO
      ENDIF

      IF (LLNSIN) THEN
        ZGT1=_ZERO_
      ENDIF

!*       3.7   CALCULATE POINTERS TO AND NUMBERS OF GT1-FIELDS

      CALL INI2SCAN2M(CDCONF(8:8),LLHFP,&
       &IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,&
       &IIT1,IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,&
       &IGPUA,IFLDSGT1)

!*       3.8   LAGGED PART OF GRIDPOINT COMPUTATIONS.

      IOFF=NSTAGP(NSLBCT(1,IMLATLAG))
      IF (.NOT.LL2D) THEN
        IF (IENDROWL >= NDGUNL.AND.ISTROWL <= NDGUXL)  THEN

          LLDIAB= (LMPHYS.OR.LEPHYS) .AND. LAGPHY
          LLADNMI= CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'
          IF ( LEPHYS .AND. LAGPHY .AND.&
           &LLDIAB .AND. .NOT.LLADNMI .AND.&
           &LERADI .AND. MOD(NSTEP,NRADFR) == 0 ) THEN
            IMLATLAGR=IMLATLAG
            CALL RADDRV(ISTROWL,IENDROWL,KWORK,ZWORK,IMLATLAGR,0 &
             &,NFLDSLB2,NSLB2,GELAM(IOFF),GEMU(IOFF)&
             &,GESLO(IOFF),GECLO(IOFF),PSLBUF2)
          ENDIF

          IF (CDCONF(4:4) /= 'S' .OR. LNHDYN) THEN

            CALL CPGLAG(NCURRENT_ITER,LFULLIMP,LNHDYN,CDCONF(4:4)&
           &,ISTROWL,IENDROWL,IDUM,1,IDUM &
           &,NVSEPC,NVSEPL,KWORK,ZWORK,IMLATLAG,NPROMA,PSLBUF1,PSLBUF2 &
           &,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)&
           &,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)&
           &,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)&
           &,RINDX(IOFF),RINDY(IOFF),GAW(IOFF)&
           &,VMAXTORO(IOFF)&
           &,RSTOPHU(IOFF)&
           &,RSTOPHV(IOFF),RSTOPHT(IOFF),RSTOPHQ(IOFF)&
           &,ZGT1(1,IUT1) ,ZGT1(1,IVT1) ,ZGT1(1,ITT1)&
           &,ZGT1(1,IQT1) ,ZGT1(1,IO3T1),ZGT1(1,ILT1)&
           &,ZGT1(1,IIT1) ,ZGT1(1,ISPD1),ZGT1(1,ISVD1)&
           &,ZGT1(1,ISVT1),ZGT1(1,ISPT1),ZGT1(1,IAT1)&
           &,ZGT1(1,IVVELPP), ZGT1(1,ITPP))

          ELSE IF(LFULLIMP .AND. CDCONF(4:4) == 'S' ) THEN

            CALL CPGLAGX(NCURRENT_ITER,LFULLIMP,LNHDYN,CDCONF(4:4)&
           &,ISTROWL,IENDROWL,IDUM,1,IDUM &
           &,KWORK,ZWORK,IMLATLAG,NPROMA,PSLBUF1,PSLBUF2 &
           &,RCORI(IOFF),GEMU(IOFF),GELAM(IOFF),GESLO(IOFF)&
           &,GECLO(IOFF),GM(IOFF),OROG(IOFF),GNORDL(IOFF)&
           &,GNORDM(IOFF),GSQM2(IOFF),RCOLON(IOFF),RSILON(IOFF)&
           &,RINDX(IOFF),RINDY(IOFF),GAW(IOFF)&
           &,VMAXTORO(IOFF)&
           &,RSTOPHU(IOFF)&
           &,RSTOPHV(IOFF),RSTOPHT(IOFF),RSTOPHQ(IOFF)&
           &,ZGT1(1,IUT1) ,ZGT1(1,IVT1) ,ZGT1(1,ITT1)&
           &,ZGT1(1,IQT1) ,ZGT1(1,IO3T1),ZGT1(1,ILT1)&
           &,ZGT1(1,IIT1) ,ZGT1(1,ISPD1),ZGT1(1,ISVD1)&
           &,ZGT1(1,ISVT1),ZGT1(1,ISPT1),ZGT1(1,IAT1)&
           &,ZGT1(1,IVVELPP), ZGT1(1,ITPP))

          ENDIF

        ENDIF
      ELSE
        CALL CPG2LAG(CDCONF(4:4),ISTROWL,IENDROWL,IDUM,1 &
         &,NPROMA,PSLBUF1,PSLBUF2 &
         &,GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GECLO(IOFF)&
         &,GESLO(IOFF),OROG(IOFF),GNORDL(IOFF),GNORDM(IOFF)&
         &,RCOLON(IOFF),RSILON(IOFF),RINDX(IOFF),RINDY(IOFF)&
         &,ZGT1(1,IUT1),ZGT1(1,IVT1),ZGT1(1,ISPT1))
      ENDIF
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       4.    POST-PROCESSING.
!              ---------------

IF (CDCONF(5:5) /= '0') THEN

  IF (LLVFP) THEN

!*       4.1   VERTICAL POST-PROCESSING COMPUTATIONS.

    IMLATLAG = IMLAT
    IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
      IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
        ISTROWL  = MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL = MIN(NDGL,NSLBCT(2,IMLATLAG))
        IOFF=NSTAGP(NSLBCT(1,IMLATLAG))
        IF (.NOT.LFPOS) THEN
          IPCT=IMLATLAG
          IST1=NCIST(ISTROWL)
          IEND1=NCIEND(IENDROWL)
          CALL ECPOS(CDCONF(5:5),IST1,IEND1,IPCT,1 &
           &,ZGT0(1,IUT0  ),ZGT0(1,IUT0L ),ZGT0(1,IDIVT0)&
           &,ZGT0(1,IVT0  ),ZGT0(1,IVT0L ),ZGT0(1,IVORT0)&
           &,ZGT0(1,ITT0  ),ZGT0(1,ITT0L ),ZGT0(1,ITT0M )&
           &,ZGT0(1,IQT0  ),ZGT0(1,IQT0L ),ZGT0(1,IQT0M )&
           &,ZGT0(1,ILT0  ),ZGT0(1,ILT0L ),ZGT0(1,ILT0M )&
           &,ZGT0(1,IIT0  ),ZGT0(1,IIT0L ),ZGT0(1,IIT0M )&
           &,ZGT0(1,ISPT0 ),ZGT0(1,ISPT0L),ZGT0(1,ISPT0M)&
           &,ZGT0(1,ISVT0 ),ZGT0(1,IAT0  ),ZGT0(1,IO3T0 )&
           &,ZGT0(1,ISPD0 ),ZGT0(1,ISVD0 )&
           &,OROG(IOFF),RCORI(IOFF),OROGL(IOFF),OROGM(IOFF)&
           &,GM(IOFF)&
           &,ZGT1,IFLDSGT1)
        ELSE
          IF (CDCONF(5:5) /= 'Z'.AND.CDCONF(5:5) /= 'E') THEN
            IPCT=IMLATLAG
            IST1=NCIST(ISTROWL)
            IEND1=NCIEND(IENDROWL)
            IFLDSGT1=NGT1FP
            CALL VPOS(CDCONF(5:5),IST1,IEND1,IPCT,1 &
             &,IFLDSGT1,NAUXFPB&
             &,FPBL,LFPQ,LSNOWI,LSNOWO,FPVALH,FPVBH,NFPLEV &
             &,ZGT0(1,IUT0  ),ZGT0(1,IUT0L ),ZGT0(1,IDIVT0)&
             &,ZGT0(1,IVT0  ),ZGT0(1,IVT0L ),ZGT0(1,IVORT0)&
             &,ZGT0(1,ITT0  ),ZGT0(1,ITT0L ),ZGT0(1,ITT0M )&
             &,ZGT0(1,IQT0  ),ZGT0(1,IQT0L ),ZGT0(1,IQT0M )&
             &,ZGT0(1,ILT0  ),ZGT0(1,ILT0L ),ZGT0(1,ILT0M )&
             &,ZGT0(1,IIT0  ),ZGT0(1,IIT0L ),ZGT0(1,IIT0M )&
             &,ZGT0(1,ISPT0 ),ZGT0(1,ISPT0L),ZGT0(1,ISPT0M)&
             &,ZGT0(1,ISVT0 ),ZGT0(1,IAT0  ),ZGT0(1,IO3T0 )&
             &,ZGT0(1,ISPD0 ),ZGT0(1,ISVD0 ),ZGT0(1,IEVT0 )&
             &,OROG(IOFF)  ,RCORI(IOFF) ,GM(IOFF)&
             &,OROGL(IOFF) ,OROGM(IOFF)&
             &,XFPLEV,NXFPLEV,ZGT1)
          ELSE
            IPCT=IMLATLAG
            CALL ENDVPOS(CDCONF(5:5),IPCT)
          ENDIF
        ENDIF
      ENDIF
    ENDIF

  ELSEIF(LLHFP) THEN

!*       4.2   HORIZONTAL POST-PROCESSING COMPUTATIONS.

    IF (IMLAT >= NDGSA.AND.IMLAT <= NSLBR) THEN
      IF (NSLBCT(3,IMLAT)  ==  1) THEN
        ISTROW  = MAX(1,NSLBCT(1,IMLAT))
        IENDROW = MIN(NDGL,NSLBCT(2,IMLAT))

!*       4.2.1 NON-LAGGED PART OF COMPUTATIONS

        IF (CDCONF(5:5) == 'A'.OR.CDCONF(5:5) == 'I') THEN
          IFLDPHY=0
          IFLDCFU=0
          IFLDXFU=0
          IFLDAUX=NAUXFPB
          IGT0FPB=NGT0FPB
        ELSEIF(CDCONF(5:5) == 'P'.OR.CDCONF(5:5) == 'C'&
         &.OR.CDCONF(5:5) == 'X') THEN
          IFLDPHY=NPHYFPB
          IFLDCFU=NCFUFPB
          IFLDXFU=NXFUFPB
          IFLDAUX=0
          IGT0FPB=0
        ELSEIF(CDCONF(5:5) == 'G') THEN
          IFLDPHY=0
          IFLDCFU=0
          IFLDXFU=0
          IFLDAUX=0
          IGT0FPB=0
        ELSE
          CALL ABOR1('SCAN2MSM: INTERNAL ERROR CDCONF(5:5)')
        ENDIF

        IOFF=NSTAGP(NSLBCT(1,IMLAT))

        ZPARFP1(:)=_ONE_
        IF ((IENDROW >= NDGUNL.AND.ISTROW <= NDGUXL).OR.NFPWIDE == 0) THEN
          CALL HPOS(CDCONF(5:5),ISTROW,IENDROW,IDUM,1,&
           &NFPB1,&
           &RCORI(IOFF),GM(IOFF),OROG(IOFF),&
           &KDIM2FP1,IGT0FPB,IFLDAUX,IFLDXFU,IFLDCFU,&
           &IFLDPHY,ZGT0,ZPARFP1,PFPBUF1)
        ENDIF

!*       4.2.2 POST EVENTS.

        IF (LMLTSK .AND. NFPWIDE /= 0) THEN
          DO JLAT = ISTROW,IENDROW
            CALL EVPOST(NSC2EVH(JLAT))
          ENDDO
        ENDIF
      ENDIF
    ENDIF

!*       4.2.3 LAGGED PART, WAIT EVENTS.

    IMLATLAG = IMLAT-NFPWIDE
    IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
      IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
        ISTROWL=MAX(1,NSLBCT(1,IMLATLAG))
        IENDROWL=MIN(NDGL,NSLBCT(2,IMLATLAG))
        IF (LMLTSK .AND. NFPWIDE /= 0) THEN
          IGLN=1
          IGLX=MIN(NDGL,IENDROWL+NFPWIDE)
          DO JLAT = IGLN,IGLX
            CALL EVWAIT(NSC2EVH(JLAT))
          ENDDO
        ENDIF

!*       4.2.4 LAGGED PART OF HORIZONTAL POST-PROCESSING

        IF (CDCONF(5:5) == 'A'.OR.CDCONF(5:5) == 'I') THEN
          IFPPHY=0
          IFPDYN=NDYNFPB
        ELSEIF (CDCONF(5:5) == 'P'.OR.CDCONF(5:5) == 'C'.OR.&
         &CDCONF(5:5) == 'X') THEN
          IFPPHY=NPHYFPB+NCFUFPB+NXFUFPB
          IFPDYN=0
        ELSEIF (CDCONF(5:5) == 'G') THEN
          IFPPHY=NFPVT0
          IFPDYN=0 
        ELSE
          CALL ABOR1('SCAN2MSM: INTERNAL ERROR CDCONF(5:5)')
        ENDIF

        IF ((IENDROWL >= NDGUNL.AND.ISTROWL <= NDGUXL).OR.NFPWIDE == 0) THEN
          CALL HPOSLAG(ISTROWL,IENDROWL,NFPB1,&
           &KDIM2FP1,IFPDYN,IFPPHY,NPROMA,&
           &CDCONF(5:5),PFPBUF1)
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
  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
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
      IF (CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B') THEN
        CALL ABOR1('SCAN2MSM: VEC2GP CONFIGURATION NOW IN SCAN2MTL')
      ELSEIF (CDCONF(6:6) == 'S') THEN
        CALL VEC2GPFE (ISTROWL,IENDROWL,IDUM,1 &
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,IO3T0),ZGT0(1,ISPT0))
      ELSEIF (CDCONF(6:6) == 'Y') THEN
        CALL SUSEPFCE (ISTROWL,IENDROWL,IDUM,1,GM(IOFF),FGMWNE(IOFF))
      ELSEIF (CDCONF(6:6) == 'Z') THEN
        CALL SUSHFCE (ISTROWL,IENDROWL,IDUM,1,&
         &ZGT0(1,ITT0),ZGT0(1,IQT0),&
         &ZGT0(1,ISPT0))
      ELSEIF (CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'W') THEN
        IF (LELAM) THEN
          CALL EJGNRGG(.TRUE.,ISTROWL,IENDROWL,1,IDUM,GVARGP(IOFF) &
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,ISPT0)&
         &,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,ISPT1))
        ELSE
          CALL JGNR (CDCONF(6:6),ISTROWL,IENDROWL,IDUM,1 &
         &,GEMU(IOFF),MAPMOCV(IOFF)&
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,IO3T0),ZGT0(1,ISVT0)&
         &,ZGT0(1,ISPT0)&
         &,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,IO3T1),ZGT1(1,ISVT1)&
         &,ZGT1(1,ISPT1))
        ENDIF
      ELSEIF (CDCONF(6:6) == 'X') THEN
        IF (LELAM) THEN
          CALL EJGNRGGI(.TRUE.,ISTROWL,IENDROWL,1,IDUM,GVARGP(IOFF) &
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,ISPT0)&
         &,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,ISPT1))
        ELSE
          CALL JGNRI (ISTROWL,IENDROWL,IDUM,1 &
         &,GEMU(IOFF),MAPMOCV(IOFF)&
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,IO3T0),ZGT0(1,ISVT0)&
         &,ZGT0(1,ISPT0)&
         &,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,IO3T1),ZGT1(1,ISVT1)&
         &,ZGT1(1,ISPT1))
        ENDIF
      ELSEIF (CDCONF(6:6) == 'P' .OR. CDCONF(6:6) == 'Q') THEN
        CALL JBVCORG (CDCONF(6:6),ISTROWL,IENDROWL,IDUM &
         &,GELAM(IOFF),GELAT(IOFF)&
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,IO3T0),ZGT0(1,ISVT0)&
         &,ZGT0(1,ISPT0)&
         &,ZGT1(1,IVORT1),ZGT1(1,IDIVT1)&
         &,ZGT1(1,ITT1),ZGT1(1,IQT1)&
         &,ZGT1(1,IO3T1),ZGT1(1,ISVT1)&
         &,ZGT1(1,ISPT1)) 
      ELSEIF (CDCONF(6:6) == 'R') THEN
        CALL SUJBWAVVC (ISTROWL,IENDROWL,IDUM &
         &,GELAM(IOFF),GELAT(IOFF)&
         &,ZGT0(1,IVORT0),ZGT0(1,IDIVT0)&
         &,ZGT0(1,ITT0),ZGT0(1,IQT0)&
         &,ZGT0(1,IO3T0),ZGT0(1,ISVT0)&
         &,ZGT0(1,ISPT0))
      ELSE
        CALL ABOR1 ('SCAN2MSM: INVALID VALUE FOR CDCONF(6:6)')
      ENDIF

    ENDIF
  ENDIF
ENDIF

!*       5.3   GRID POINT CALCULATIONS FOR CANARI

IF (CDCONF(6:6) == '1') THEN
  IMLATLAG = IMLAT
  IF (IMLAT >= NDGSA .AND. IMLAT <= NSLBR) THEN
    IF (NSLBCT(3,IMLAT) == 1) THEN
      ISTROWL=MAX(1,NSLBCT(1,IMLAT))
      IENDROWL=MIN(NDGL,NSLBCT(2,IMLAT))
      IST=NCIST(ISTROWL)
      IEND=NCIEND(IENDROWL)

      CALL SC2RDG(GPPBUF,IMLAT,1,IST,IEND,ZGP)

! packing analysis points according to the required domain mask
      IMBUF=MCANRI0+2
! first, change mask value (to 0.) for meridional extension area
      IF (ISTROWL /= IENDROWL) THEN
        INDEX=IST-1
        DO JGL = ISTROWL , IENDROWL-1
          INDEX=INDEX+NLOEN(JGL)
          ZGP(INDEX+1:INDEX+NDSUR1,IMBUF)=_ZERO_
          INDEX=INDEX+NDSUR1
        ENDDO
      ENDIF
      INDEX=0
      IOFF=NSTAGP(ISTROWL)
      DO JROF = IST , IEND
        IOFF=IOFF+1
        IF (ZGP(JROF,IMBUF) > _HALF_) THEN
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
      ZCAPER(:,:,:)=_ZERO_
      IF (INBPT > 0) THEN
! analysis
        CALL CAPOTX(IGPTSK,INBPT,ZUT,ZVT,ZTT,ZQT,ZPS,ZZGP,&
         &ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM,ZRCORI,&
         &ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM,ZCAPER)
! results saving
        INDEX=0
        IOFF=NSTAGP(ISTROWL)
        DO JROF = IST , IEND
          IOFF=IOFF+1
          IF (ZGP(JROF,IMBUF) > _HALF_) THEN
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
        CALL SC2WRG(GPPBUF,IMLAT,1,IST,IEND,ZGP)
      ENDIF

    ENDIF
  ENDIF
ENDIF


!    -------------------------------------------------------------------
!*       6.    DIRECT FOURIER TRANSFORMS AND WRITE OUT FOURIER DATA.
!              ----------------------------------------------------

IF (CDCONF(7:7) /= '0') THEN

!*       6.1   DIRECT FOURIER TRANSFORMS

  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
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
  CALL FTDIRH(CDCONF,IMLATLAG,LLWRTC0,ISTROWL,IENDROWL,&
   &IIFLDSGT1,IIFLDSGTC,IIFLDSFLTTC,&
   &NGT1+NFGPUA,1,KWORK,ZGT1,ZGTC)

!*       6.2   WRITE OUT UPPER AIR GRID-POINT DATA

  IF (IMLATLAG >= NDGSA .AND. IMLATLAG <= NSLBR) THEN
    IF (NSLBCT(4,IMLATLAG)  ==  1) THEN
      IF(LGPUA.AND..NOT.LLHFP.AND..NOT.LLVFP.AND.CDCONF(4:4) /= 'S') THEN
        IPCT=IMLATLAG
!    Adiabatic NNMI iteration
        LLADNMI= CDCONF(4:4) == 'E' .OR. CDCONF(4:4) == 'F'
        LLWRITE=.NOT.(LLADNMI .OR. CDCONF(4:4) == 'M')
        IF(LLWRITE) THEN
          IST  = NCIST(ISTROWL)
          IEND = NCIEND(IENDROWL)
          CALL SC2WRG(GPUABUF,IPCT,1,IST,IEND,ZGT1(1,IGPUA))


        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF

!    -------------------------------------------------------------------
!*       7.    LOOP CONTROL.
!              ------------


!*       7.2   LOOP BACK

IF (IMLATLAG < NSLBR) THEN
  GOTO 130
ENDIF

!*       7.3   ARRAYS CLEANING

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
