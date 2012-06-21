SUBROUTINE HPOS(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KFPB1,KFPB2,PRCORI,&
 &PGM,POROG,KFLDFPB,KGT0FPB,KFLDAUX,KFLDXFU,KFLDCFU,KFLDPHY,PGT0,&
 &PARFP1,PARFP2,PFPBUF1,PFPBUF2)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSFSU
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LMLTSK   ,LIOGPP   ,LIOCFU   ,LIOXFU   ,&
            &LIOGAUX  ,LMESSP
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NFLEVG   ,NPROMA   ,NFPAUXB
USE YOMGEM   , ONLY : NLOENG   ,VAH      ,VBH
USE YOMSC2   , ONLY : NFPBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,&
            &NBFPFP1  ,NBFPFP2  ,NLATPBF  ,NFPB1EV  ,NFPB2EV  ,&
            &NLOCKFP1 ,NLOCKFP2
USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP  ,NIOCFU   ,&
            &NPCKFCF  ,NEXPBCF  ,NIOXFU   ,NPCKFXF  ,NEXPBXF  ,&
            &NIOGAUX  ,NPCKFGX  ,NEXPBGX
USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
USE YOMDPHY  , ONLY : NGP      ,NCSS     ,NVXTR2
USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
USE PTRGP0   , ONLY : MSOILB0  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,&
            &MCANRI0  ,&
            &MTRENU0  ,MWRENU0  ,MWAVES0  ,&
            &MTILINU0 ,MASNU0   ,MRSNU0   ,MTSNU0
USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFGETRL ,&
            &MVFITM   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVFSIG   ,&
            &MVFLZ0H  ,MVPTPC   ,MVDLSP   ,MVDCP    ,&
            &MVDSF    ,MVDBLD   ,MVDSSHF  ,MVDSLHF  ,MVDMSL   ,&
            &MVDTCC   ,MVD10U   ,MVD10V   ,MVD2T    ,MVD2D    ,&
            &MVDSSR   ,MVDSTR   ,MVDTSR   ,MVDTTR   ,MVDEWSS  ,&
            &MVDNSSS  ,MVDE     ,MVDCCC   ,MVDLCC   ,MVDMCC   ,&
            &MVDHCC   ,MVDLGWS  ,MVDMGWS  ,MVDGWD   ,MVDMX2T  ,&
            &MVDMN2T  ,MVDRO    ,MVDALB   ,MVDIEWSS ,MVDINSSS ,&
            &MVDISSHF ,MVDIE    ,MVDCSF   ,MVDLSSF  ,MVDZ0F   ,&
            &MVDLZ0H  ,MVDTCWV  ,MVDTCO3  ,MVDSSRD  ,MVDSTRD  ,&
            &MVXTSC   ,MVXWSC   ,MVXSNO   ,MVXPWS   ,MVXPWP   ,&
            &MVXORO   ,MVXTPC   ,MVEXTR2  ,MVVARG   ,MVVD2    ,&
            &MVFZ0RLF ,MVVIVEG  ,MVVSAB   ,MVVRSMIN ,MVVLAI   ,&
            &MVVZ0H   ,MVFALBSF ,MVXSAB   ,MVXD2    ,MVVHV    ,&
            &MVFSST   ,MVFCI    ,MVFCVL   ,MVFCVH   ,MVFTVL   ,&
            &MVFTVH   ,MVDTCW   ,&
            &MVDTTRC  ,MVDTSRC  ,MVDSTRC  ,MVDSSRC  ,&
            &MVDES    ,MVDSMLT  ,MVD10FG  ,MVDLSPF
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LHMTO    ,LOZONE   ,LSOLV
USE YOEPHY   , ONLY : LEPHYS
USE YOMCFU   , ONLY : NFDCFU   ,LTSTRD   ,LTSTRC   ,LTSTRT   ,&
            &LTFPLC   ,LTFPLS   ,LTFR     ,LTNEB
USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,&
            &MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,&
            &MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,&
            &MFRSO    ,MFRSOLU  ,MFRTH    ,MFNEB    ,MWS      ,MSNS     ,&
            &MQTOT    ,MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,&
            &MFCS     ,MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,&
            &MFRSOC   ,MFRTHC   ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,&
            &MFRTHDS  ,MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,&
            &MFONTE   ,MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,&
            &MRUISL   ,MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,&
            &MFCAPE   ,MFMOCON  ,&
            &MNEBMOY  ,MNEBBAS
USE YOMXFU   , ONLY : NFDXFU   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,&
            &LTXPLC   ,LTXPLS   ,LTXR     ,LTXNEB
USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,&
            &MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,&
            &MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,&
            &MXRSO    ,MXRTH    ,MXNEB    ,MXNEBT   ,MXTS     ,&
            &MXTP     ,MXWS     ,MXWP     ,MXSNS    ,MXUCLS   ,&
            &MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXPHIFB  ,&
            &MXUB     ,MXVB     ,MXTB     ,MXQB     ,MXTN     ,&
            &MXCAPE   ,MXMOCON  ,MXGCLP   ,MXGUST   ,MXUGST   ,MXVGST   ,&
            &MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNLSM    ,&
            &CNGFIS   ,CNST     ,CNDST    ,CNRDST   ,CNSSW    ,&
            &CNDSW    ,CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,&
            &CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,&
            &CNDPAT   ,CNSTL1   ,CNSTL2   ,CNSTL3   ,CNSTL4   ,&
            &CNSWL1   ,CNSWL2   ,CNSWL3   ,CNSWL4   ,CNISOR   ,&
            &CNANOR   ,CNSLOR   ,CNLSRH   ,CNSRC    ,&
            &CNSKT    ,CNLSP    ,CNCP     ,CNSF     ,CNBLD    ,&
            &CNSSHF   ,CNSLHF   ,CNMSLD   ,CNTCC    ,CN10U    ,&
            &CN10V    ,CN2T     ,CN2D     ,CNSSR    ,CNSTR    ,&
            &CNTSR    ,CNTTR    ,CNEWSS   ,CNNSSS   ,CNE      ,&
            &CNCCC    ,CNLCC    ,CNMCC    ,CNHCC    ,CNLGWS   ,&
            &CNMGWS   ,CNGWD    ,CNMX2T   ,CNMN2T   ,CNRO     ,&
            &CNALB    ,CNIEWSS  ,CNINSSS  ,CNISSHF  ,CNIE     ,&
            &CNCSF    ,CNLSF    ,CNZ0F    ,CNLZ0H   ,CNTCW    ,&
            &CNPSRHU  ,CNPADOU  ,CNPADOV  ,CNPCAAG  ,CNPCAPG  ,&
            &CNPVX2   ,CNPFSU   ,&
            &CNSSRD   ,CNSTRD   ,CNTCO3   ,CNCHAR   ,&
            &CNCLSP   ,CNCCP    ,&
            &CNCLSS   ,CNCCSF   ,CNCUSS   ,CNCVSS   ,CNCSSH   ,&
            &CNCSLH   ,CNCTSP   ,CNCTCC   ,CNCBLD   ,CNCSSR   ,&
            &CNCSTR   ,CNCTSR   ,CNCTTR   ,CNCCCC   ,CNCHCC   ,&
            &CNCMCC   ,CNCLCC   ,CNCUGW   ,CNCVGW   ,CNCE     ,&
            &CNCS     ,CNCLHE   ,CNCLHS   ,CNCC     ,CNCWS    ,&
            &CNCSNS   ,CNCQTO   ,CNCTO3   ,CNCTME   ,CNCICE   ,&
            &CNCLI    ,CNCCVU   ,CNCCVV   ,CNCCVQ   ,CNCCVS   ,&
            &CNCTUQ   ,CNCTUS   ,CNCSOC   ,CNCTHC   ,CNCSOP   ,&
            &CNCTOP   ,CNCSOD   ,CNCTHD   ,CNCFON   ,CNCCHS   ,&
            &CNCEAS   ,CNCSRU   ,CNCDRU   ,CNCIRU   ,CNCETP   ,&
            &CNCTSOC  ,CNCTTHC  ,CNCCAPE  ,CNCMOCO  ,&
            &CNCTP    ,CNXTCC   ,CNX10U   ,CNX10V   ,CNX2T    ,&
            &CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,&
            &CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,CNXCVU   ,&
            &CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,CNXTUV   ,&
            &CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,CNXLSP   ,&
            &CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,CNXSTR   ,&
            &CNX10FF  ,CNXCAPE  ,CNXMOCO  ,CNXPBLG  ,CNXGUST  ,&
            &CNXUGST  ,CNXVGST  ,&
            &CNXTSR   ,CNXTTR   ,&
            &CNBAAL   ,CNBSR    ,CNSNDE   ,&
            &CNALSN   ,CNIC     ,CNZ0H    ,CNHV     ,CNLAI    ,&
            &CND2     ,CNSAB    ,CNARG    ,CNRSMIN  ,CNIVEG   ,&
            &CNFSSW   ,CNFDSW   ,CNAM3DS  ,CNAM2DS  ,CNSP     ,&
            &CNSU1    ,CNSU2    ,CNU      ,CNV      ,CNSTD    ,&
            &CNSHD    ,CNVOR    ,CNDIV    ,CNABS    ,CNCSMR   ,&
            &CNTCWV   ,CNLNSP   ,CNTSN    ,CNASN    ,CNRSN    ,&
            &CNCI     ,CNSST    ,CNISTL1  ,CNISTL2  ,CNISTL3  ,&
            &CNISTL4  ,CNCVL    ,CNCVH    ,CNTVL    ,CNTVH    ,&
            &CNTSRC   ,CNTTRC   ,CNSSRC   ,CNSTRC   ,&
            &CNES     ,CNSMLT   ,CN10FG   ,CNLSPF
USE YOMFPC   , ONLY : NFPDOM   ,NFPCLI   ,LFPLOSP,&
            &WSXI     ,WDXI     ,RFPCORR  ,RFPCSAB  ,RFPCD2
USE YOMFP4   , ONLY : NAUX3FP  ,NGT03FP
USE PTRFP4   , ONLY : NFLDFPP  ,NFLDFPX
USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVSTDF ,&
            &NLEVSHDF ,NLEVVORT ,LFPSP    ,LFPSU1   ,LFPSU2   ,&
            &LFIT2    ,LFIT3    ,LFPLNSP
USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,&
            &MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS
USE YOMCST   , ONLY : RPI      ,RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMDYN   , ONLY : NLOSP
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMPHY1  , ONLY : GCONV    ,RD1

#ifdef DOC

!**** *HPOS*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        FILL THE "SEMI-LAGRANGIAN" BUFFERS WITH THE FIELDS TO TRANSFER
!        OR INTERPOLATE

!**   INTERFACE.
!     ----------
!       *CALL* *HPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT:
!          CDCONF : configuration of work
!          KGL1   : first latitude of computation
!          KGL2   : last latitude of computation
!          KNUMB  : number of elements of arrays for which computations
!                   are performed (used in message passing version)
!          KSTGLO : global offset (used in message passing version)
!          KFPB1  : number of 'buffers' (third dimension) of array PFPBUF1
!          KFPB2  : number of 'buffers' (third dimension) of array PFPBUF2
!          PRCORI : Coriolis parameter
!          PGM    : mapping factor
!          POROG  : orography.
!          KFLDFPB: number of fields in the output post-processing buffer
!          KGT0FPB: number of input fitted fields
!          KFLDAUX: number of input unfitted fields
!          KFLDXFU: number of instantaneous fields to extract
!          KFLDCFU: number of cumulated fields to extract
!          KFLDPHY: number of physical fields to extract
!          PGT0   : input fitted fields array (for dynamics only)

!         OUTPUT:
!          PARFP1 : parity for interpolation buffer PFPBUF1.
!                   1=scalar; -1=vector.
!          PARFP2 : parity for interpolation buffer PFPBUF2.
!          PFPBUF1: interpolation buffer containing the fields to interpolate
!          PFPBUF2: interpolation buffer containing auxillary surface fields
!                   to interpolate.

!        IMPLICIT ARGUMENTS
!        --------------------
!        se #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     MGETBUF,EXTMERB,EXTPOLB,INIPEX if SM
!     SC2RDG,CVLANISO,ACSOLW

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-22 R. El Khatib (no poles rows)
!        Modified : 96-02-07 R. El Khatib (use NLOSP )
!        Modified : 96-02-07 R. El Khatib (interpolate Hollman wind times
!                   map factor).
!        Modified FEB 1997 by K. YESSAD:
!         - PFPBUF1 and PFPBUF2 dimensioned with NPROMA, remove KPROMH.
!         - parallelisation of FULL-POS.
!        Modified OCT 1997 by K. YESSAD: correction of false comments
!           and bad phasing features.
!        Modified : 96-02-07 R. El Khatib (interpolate Hollman wind times map factor)
!        Modified : 97-07-29 Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-01 by Adam Dziedzic (ISBA schema Douville Fields in FULL-POS)
!        Modified : 97-12-16 by Dominique Giard (frozen deep soil water)
!        Modified : 98-03-12 by R. El Khatib (interpolated orography in buffer 2)
!        Modified : 98-02-04 by K. YESSAD: IB1 and IB2 always = 1 for DM,
!           due to removal of FPADD3P.
!        Modified : 98-03-12 by R. El Khatib (cleanup adiabatic pp.)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and in 'CALL INIPEX'.
!        Modified : 98-09-10 by R. El Khatib CVLANISO ; full case LFPOSHOR=.F.
!        Modified : 99-03-15 by D. Giard (Wdf,Hu,Wsf,ACSOLW)
!        Modified : 99-03-26 by J. Teixeira/P. Viterbo: Surface tiling
!        Modified : 99-04-19 by J.M. Piriou (Moon radiation).
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps)
!    R. El Khatib : 00-03-22 Support for new phys. fields
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF



!     DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KGL1,KGL2,KNUMB,KSTGLO,KFPB1,KFPB2
INTEGER_M,INTENT(IN) :: KFLDFPB,KGT0FPB
INTEGER_M,INTENT(IN) :: KFLDAUX,KFLDXFU,KFLDCFU,KFLDPHY
REAL_B,INTENT(IN) :: PRCORI(NPROMA)
REAL_B,INTENT(IN) :: PGM(NPROMA)
REAL_B,INTENT(IN) :: POROG(NPROMA)
REAL_B,INTENT(IN) :: PGT0(NPROMA,KGT0FPB)
REAL_B,INTENT(OUT) :: PARFP1(KFLDFPB), PARFP2(NFPVT0)
REAL_B,INTENT(OUT) :: PFPBUF1(NPROMA,KFLDFPB,KFPB1)
REAL_B,INTENT(OUT) :: PFPBUF2(NPROMA,NFPVT0,KFPB2)

!     LOCAL:
CHARACTER*7 CLLOCK
REAL_B :: ZAUX(NPROMA,NFPAUXB)
REAL_B :: ZGPP(NPROMA,NGP)
REAL_B :: ZGFU(NPROMA,NFDCFU)
REAL_B :: ZXFU(NPROMA,NFDXFU)
REAL_B :: ZDIF(NPROMA)
REAL_B :: ZWFC(NPROMA),ZWPMX(NPROMA),ZWSAT(NPROMA),ZWSMX(NPROMA),&
     &ZWWILT(NPROMA)
REAL_B :: ZDUMM(NPROMA)
CHARACTER  CL2FIELD*16, CL3FIELD*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDABS, IADDDIV, IADDEND, IADDSHD, IADDSTD,&
             &IADDPS, IADDLNPS,&
             &IADDVOR, IB1, IB1Y, IB2, IB2Y, IEND, IENDM, &
             &IFLD, IGL1, IGL2, INFLEV, IPCT, IPCTY, IPCTY2, &
             &IST, ISTM, ITS0, IUSE, IUSE2, IUSEY, &
             &JVAR, IVARSU, IEXTR2, &
             &IUSEY2, IX, IY, JFLD, JGL, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBUF2, LLCONV, LLHMT, LLIO, LLNEWB, LLU, LLV

!     LOCAL REAL SCALARS
REAL_B :: Z1SWDX, Z1SWSX, ZDIFMAX, ZDTSGDZ



!     Interface for using sc2rdg and sc2wrg

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     IPCT    : model packet pointer
!     IST     : first adress in post-processing buffers to read
!     IEND    : last  adress in post-processing buffers to read
!     ISTM    : first adress in model buffers to read
!     IENDM   : last  adress in model buffers to read
!     IB1     : index in PFPBUF1 of the row which will receive the packet IPCT
!     IB2     : index in PFPBUF2 of the row which will receive the packet IPCT
!     ZAUX    : unfitted fields array
!     IADDSTD : start adress of stretching def.
!     IADDSHD : start adress of shearing def.
!     IADDABS : start adress of absolute vorticity
!     IADDVOR : start adress of relative vorticity
!     IADDDIV : start adress of divergence
!     IADDEND : adress of the last 3D-field +1
!     ------------------------------------------------------------------

!*       1. PRELIMINARY INITIALISATIONS.
!           ----------------------------

ZDUMM(:)=_ONE_

LLBUF2=(CDCONF /= 'A'.AND.NFPVT0 > 0)

IPCT=NLATPBF(KGL1)

IF (LMESSP) THEN
  IGL1=KGL1
  IGL2=KGL2
  IST=1
  ISTM=1
  IEND=KNUMB
  IENDM=KNUMB
ELSE
  IGL1 =MAX(1,KGL1)
  IGL2 =MIN(NDGLG,KGL2)
  IST  =NCIST(IGL1)
  ISTM =NCIST(KGL1)
  IEND =NCIEND(IGL2)
  IENDM=NCIEND(KGL2)
ENDIF

IFLD=0
IF (LFIT3) THEN
  IADDSTD=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV+NLEVSHDF+NLEVSTDF)+1
  IADDSHD=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV+NLEVSHDF)+1
  IADDABS=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV)+1
  IADDVOR=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT)+1
  IADDDIV=NGT03FP-NFPDOM*(NLEVDIVE)+1
  IADDEND=NGT03FP+1
ELSE
  IADDSTD=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV+NLEVSHDF+NLEVSTDF)+1
  IADDSHD=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV+NLEVSHDF)+1
  IADDABS=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV)+1
  IADDVOR=NAUX3FP-(NLEVDIVE+NLEVVORT)+1
  IADDDIV=NAUX3FP-(NLEVDIVE)+1
  IADDEND=NAUX3FP+1
ENDIF
IF (LFIT2) THEN
  IF (LFPSP) THEN
    IADDPS=NGT03FP+1
    IF (LFPLNSP) THEN
      IADDLNPS=NGT03FP+2 
    ELSE
      IADDLNPS=-999
    ENDIF
  ELSE
    IADDPS=-999
    IF (LFPLNSP) THEN
      IADDLNPS=NGT03FP+1
    ELSE
      IADDLNPS=-999
    ENDIF
  ENDIF
ELSE
  IADDPS=-999
  IADDLNPS=-999
ENDIF

!     ------------------------------------------------------------------

!*       2. FIND FREE BUFFER
!           ----------------

IF (LMESSP) THEN
  IB1=1
  IB2=1
ELSE
  IUSE=NFPBCT(1,IPCT)
  IB1=MGETBUF(IPCT,IUSE,NBFPFP1,KFPB1,NLOCKFP1,NFPB1EV,LMLTSK,LLNEWB)
  IF (LLBUF2) THEN
    IUSE2=NFPBCT(2,IPCT)
    IB2=MGETBUF(IPCT,IUSE2,NBFPFP2,KFPB2,NLOCKFP2,NFPB2EV,LMLTSK,LLNEWB)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3. COPY FITTED FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           -----------------------------------------------------------------

DO JFLD=1,KGT0FPB

  IFLD=IFLD+1
  IF (LFIT3.AND.NLEVUMOM > 0.AND.JFLD <= NLEVUMOM) THEN
!           u momentum :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
    PARFP1(IFLD)=-_ONE_
  ELSEIF (LFIT3.AND.NLEVUMOM > 0.AND.&
   &NLEVUMOM < JFLD.AND.JFLD <= 2*NLEVUMOM) THEN
!           v momentum :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
    PARFP1(IFLD)=-_ONE_
  ELSEIF (LFIT3.AND.NLEVSTDF > 0.AND.IADDSTD <= JFLD.AND.JFLD < IADDSHD) THEN
!           stretching deformation :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &*PGM(IST:IEND)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSEIF (LFIT3.AND.NLEVSHDF > 0.AND.IADDSHD <= JFLD.AND.JFLD < IADDABS) THEN
!           shearing deformation :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &*PGM(IST:IEND)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSEIF (LFIT3.AND.NLEVABSV > 0.AND.IADDABS <= JFLD.AND.JFLD < IADDVOR) THEN
!           absolute vorticity :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &*PGM(IST:IEND)*PGM(IST:IEND)&
       &+ PRCORI(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &+ PRCORI(IST:IEND)/PGM(IST:IEND)/PGM(IST:IEND)
    ENDIF
  ELSEIF (LFIT3.AND.NLEVVORT > 0.AND.IADDVOR <= JFLD.AND.JFLD < IADDDIV) THEN
!           relative vorticity :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &*PGM(IST:IEND)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSEIF (LFIT3.AND.NLEVDIVE > 0.AND.IADDDIV <= JFLD.AND.JFLD < IADDEND) THEN
!           divergence :
    IF (LFPOSHOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)&
       &*PGM(IST:IEND)*PGM(IST:IEND)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSEIF(JFLD == IADDPS ) THEN
!           Ps :
    IF (LFPOSHOR) THEN
!     True interpolations => store Ln(Ps) : 
      IF (LFPLOSP .AND. NLOSP == 0) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=LOG(PGT0(IST:IEND,JFLD))
      ENDIF
    ELSE
!     Sampling or identity => store Ps as it is
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSEIF(JFLD == IADDLNPS ) THEN
    IF (LFPOSHOR) THEN
!     True interpolations => store Ln(Ps) :
      IF (.NOT.LFPLOSP .AND. NLOSP == 1) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=LOG(PGT0(IST:IEND,JFLD))
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
      ENDIF
    ELSE
!     Sampling or identity => store Ln(Ps) as it is
      PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
    ENDIF
  ELSE
!           other fields :
    PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       4. COPY UNFITTED FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           -------------------------------------------------------------------

IF (KFLDAUX > 0) THEN

!*       4.1 Read vertically post-processed fields

  LLIO=LIOGAUX.AND.NFPAUXB > 0
  CALL SC2RDG(NPROMA,IPCT,NFPAUXB,NIOGAUX,NDGSAL,GAUXBUF,NLENAUXB,&
   &NSTAAUXB(IPCT),KSTGLO,LLIO,&
   &IST,IEND,NPCKFGX,NEXPBGX,ZAUX)

!*       4.2 Initialize parity array and fill buffer

  DO JFLD=1,NAUX3FP
    CL3FIELD=CNAM3DS(NFLDFPX(JFLD))
    IFLD=IFLD+1
    IF (CL3FIELD == CNU.OR.CL3FIELD == CNV) THEN
!           Vector, 1st order derivatives
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL3FIELD == CNSTD.OR.CL3FIELD == CNSHD.OR.&
     &CL3FIELD == CNVOR.OR.CL3FIELD == CNDIV) THEN
!           Scalars, 2nd order derivatives
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)&
         &*PGM(IST:IEND)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
      ENDIF
    ELSEIF (CL3FIELD == CNABS) THEN
!           Absolute vorticity => add Coriolis parameter
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)&
         &*PGM(IST:IEND)*PGM(IST:IEND)&
         &+ PRCORI(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)&
         &+ PRCORI(IST:IEND)/PGM(IST:IEND)/PGM(IST:IEND)
      ENDIF
    ELSE
!           other fields :
      PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
    ENDIF
  ENDDO
  DO JFLD=NAUX3FP+1,KFLDAUX
    CL2FIELD=CNAM2DS(NFLDFPX(JFLD))
    IFLD=IFLD+1
    IF (CL2FIELD == CNSP) THEN
      IF (LFPOSHOR) THEN
!       True interpolations => store Ln(Ps) : 
        IF (LFPLOSP .AND. NLOSP == 0) THEN
          PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
        ELSE
          PFPBUF1(IST:IEND,IFLD,IB1)=LOG(ZAUX(IST:IEND,JFLD))
        ENDIF
      ELSE
!       Sampling or identity => store Ps as it is
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
      ENDIF
    ELSEIF(CL2FIELD == CNLNSP) THEN
      IF (LFPOSHOR) THEN
!       True interpolations => store Ln(Ps) :
        IF (.NOT.LFPLOSP .AND. NLOSP == 1) THEN
          PFPBUF1(IST:IEND,IFLD,IB1)=LOG(ZAUX(IST:IEND,JFLD))
        ELSE
          PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
        ENDIF
      ELSE
!       Sampling or identity => store Ln(Ps) as it is
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
      ENDIF
    ELSEIF(CL2FIELD == CNSU1.OR.CL2FIELD == CNSU2) THEN
!           ICAO jet wind :
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSE
!           other fields :
      PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
    ENDIF
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       5. COPY PHYSICAL FIELDS AND AUXILARY SURFACE FIELDS
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

ZDTSGDZ=RDTDZ1/RG

IF (NGP > 0.AND.(KFLDPHY > 0.OR.KFLDXFU > 0.OR.LLBUF2)) THEN

!*       5.1 Read model fields.

  CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,&
   &NSTAGPPB(IPCT),KSTGLO,LIOGPP,ISTM,IENDM,&
   &NPCKFGP,NEXPBGP,ZGPP)

  IF (NFPCLI >= 2) THEN
    ZDIF(IST:IEND)=ABS(POROG(IST:IEND)-ZGPP (IST:IEND,MVXORO))
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCORR) THEN
      WRITE (NULOUT,FMT='(&
       &'' MAX. DIFFERENCE ENCOUNTERED '',&
       &''BETWEEN SOURCE AND MODEL OROGRAPHIES :  '',&
       &F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',&
       &F9.2,'' J/kg '')') RFPCORR
      WRITE (NULOUT,FMT='(&
       &'' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',&
       &''OR INCREASE RFPCORR IN NAMELIST NAMFPC '')')
      CALL ABOR1(' HPOS: SOURCE AND MODEL OROGRAPHIES MISMATCH ')
    ENDIF
  ENDIF
  IF (NFPCLI >= 3 .AND. LMPHYS) THEN
    ZDIF(IST:IEND)=ABS(ZGPP(IST:IEND,MVVSAB)-ZGPP(IST:IEND,MVXSAB))
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCSAB) THEN
      WRITE (NULOUT,FMT='(&
       &'' MAX. DIFFERENCE ENCOUNTERED '',&
       &''BETWEEN SOURCE AND MODEL PERCENTAGE OF SAND :  '',&
       &F9.6, '' % '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.6,'' % '')') RFPCSAB
      WRITE (NULOUT,FMT='(&
       &'' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',&
       &''OR INCREASE RFPCSAB IN NAMELIST NAMFPC '')')
      CALL ABOR1(' HPOS: SOURCE AND MODEL SAND MISMATCH ')
    ENDIF
    ZDIF(IST:IEND)=ABS(ZGPP(IST:IEND,MVVD2)-ZGPP (IST:IEND,MVXD2))
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCD2) THEN
      WRITE (NULOUT,FMT='(&
       &'' MAX. DIFFERENCE ENCOUNTERED '',&
       &''BETWEEN SOURCE AND MODEL SOIL DEPTH :  '',&
       &F9.4, '' m '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.4,'' m '')') RFPCD2
      WRITE (NULOUT,FMT='(&
       &'' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',&
       &''OR INCREASE RFPCD2 IN NAMELIST NAMFPC '')')
      CALL ABOR1(' HPOS: SOURCE AND MODEL SOIL DEPTH MISMATCH ')
    ENDIF
  ENDIF

ENDIF


IF (KFLDPHY > 0) THEN
!*       5.2 Initialize parity array and fill buffer.

  DO JFLD=1,KFLDPHY

    IFLD=IFLD+1
    CL2FIELD=CNAMPDS(NFLDFPP(IFLD))
    IVARSU=0
    DO JVAR=1,JPOSFSU
      IF (CL2FIELD == CNPFSU(JVAR)) THEN
        IVARSU=JVAR
        EXIT
      ENDIF
    ENDDO
    IEXTR2=0
    DO JVAR=1,NVXTR2
      IF (CL2FIELD == CNPVX2(JVAR)) THEN
        IEXTR2=JVAR
        EXIT
      ENDIF
    ENDDO
    IF     (CL2FIELD == CNLSM) THEN
!           Land-sea mask
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFITM)
    ELSEIF (CL2FIELD == CNRDST) THEN
!           Interpolated surface temperature
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
    ELSEIF (CL2FIELD == CNST ) THEN
!           Surface temperature
      IF (NFPCLI <= 1) THEN
!             Interpolation of Ts
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
      ELSE
!              Interpolation of the anomaly Ts-Ts*
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)&
         &-ZGPP(IST:IEND,MVXTSC)&
         &-ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
      ENDIF

!        ECMWF extra fields (CNSKT to CNDPAT).

    ELSEIF (CL2FIELD == CNSKT ) THEN
!           Interpolation of skin temp.
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
    ELSEIF (CL2FIELD == CNSTL1 ) THEN
!           Interpolation of TsLev1
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0)
    ELSEIF (CL2FIELD == CNSTL2 ) THEN
!           Interpolation of TsLev2
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+1)
    ELSEIF (CL2FIELD == CNSTL3 ) THEN
!           Interpolation of TsLev3
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+2)
    ELSEIF (CL2FIELD == CNSTL4 ) THEN
!           Interpolation of TsLev4
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+3)
    ELSEIF (CL2FIELD == CNSRC ) THEN
!           Interpolation of SRC
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)
    ELSEIF (CL2FIELD == CNSWL1 ) THEN
!           Interpolation of SWLev1
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)
    ELSEIF (CL2FIELD == CNSWL2 ) THEN
!           Interpolation of SWLev2
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+1)
    ELSEIF (CL2FIELD == CNSWL3 ) THEN
!           Interpolation of SWLev3
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+2)
    ELSEIF (CL2FIELD == CNSWL4 ) THEN
!           Interpolation of SWLev4
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+3)
    ELSEIF (CL2FIELD == CNISTL1 ) THEN
!              Interpolation of ISTLev1
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTILINU0)
    ELSEIF (CL2FIELD == CNISTL2 ) THEN
!              Interpolation of ISTLev2
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTILINU0+1)
    ELSEIF (CL2FIELD == CNISTL3 ) THEN
!              Interpolation of ISTLev3
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTILINU0+2)
    ELSEIF (CL2FIELD == CNISTL4 ) THEN
!              Interpolation of ISTLev4
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTILINU0+3)
    ELSEIF (CL2FIELD == CNCI ) THEN
!              Interpolation of ice cover.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFCI)
    ELSEIF (CL2FIELD == CNCVL ) THEN
!              Interpolation of CVL.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFCVL)
    ELSEIF (CL2FIELD == CNCVH ) THEN
!              Interpolation of CVH.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFCVH)
    ELSEIF (CL2FIELD == CNTVL ) THEN
!              Interpolation of TVL.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFTVL)
    ELSEIF (CL2FIELD == CNTVH ) THEN
!              Interpolation of TVH.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFTVH)
    ELSEIF (CL2FIELD == CNTSN ) THEN
!              Interpolation of snow temperature.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSNU0)
    ELSEIF (CL2FIELD == CNASN ) THEN
!              Interpolation of snow albedo.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MASNU0)
    ELSEIF (CL2FIELD == CNRSN ) THEN
!              Interpolation of snow density.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MRSNU0)
    ELSEIF (CL2FIELD == CNSST ) THEN
!              Interpolation of sea surface temperature.                                
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFSST)
    ELSEIF (CL2FIELD == CNDST) THEN
      IF (NFPCLI == 0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)
      ELSEIF (NFPCLI <= 1) THEN
!             Interpolation of Tp-Ts
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)&
         &-ZGPP(IST:IEND,MTRENU0)
      ELSE
!             Interpolation of the anomaly Tp-Ts*
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)&
         &-ZGPP(IST:IEND,MVXTPC)&
         &-ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
      ENDIF
    ELSEIF (CL2FIELD == CNSSW) THEN
      Z1SWSX=_ONE_/WSXI
      IF (NFPCLI == 0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)
      ELSEIF (NFPCLI <= 1) THEN
!             Interpolation of relative value Ws/Wsmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)*Z1SWSX
      ELSEIF(NFPCLI <= 2)THEN
!              Interpolation of the anomaly of Ws/Wsmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)*&
                                  &Z1SWSX-ZGPP(IST:IEND,MVXPWS)
      ELSE
!              ISBA option
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
!              Interpolation of the anomaly of Ws/Wsmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)&
         &/ZWSMX(IST:IEND)-ZGPP(IST:IEND,MVXPWS)
      ENDIF
    ELSEIF (CL2FIELD == CNDSW) THEN
      Z1SWDX=_ONE_/WDXI
      IF (NFPCLI == 0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)
      ELSEIF (NFPCLI <= 1) THEN
!             Interpolation of relative value Wd/Wdmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)*Z1SWDX
      ELSEIF(NFPCLI <= 2)THEN
!              Interpolation of the anomaly of Wd/Wdmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)*Z1SWDX&
                                 &-ZGPP(IST:IEND,MVXPWP)
      ELSE
!              ISBA option
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
!              Interpolation of the anomaly of Wd/Wdmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)&
         &/ZWPMX(IST:IEND)-ZGPP(IST:IEND,MVXPWP)
      ENDIF
    ELSEIF (CL2FIELD == CNFSSW) THEN
      IF (NFPCLI <= 2) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0+2)
      ELSE
!              ISBA option
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
!             Interpolation of Wsf/Wsmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0+2)/ZWSMX(IST:IEND)
      ENDIF
    ELSEIF (CL2FIELD == CNFDSW) THEN
      IF (NFPCLI <= 2) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+NCSS)
      ELSE
!              ISBA option
        LLHMT=.FALSE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
!             Interpolation of Wdf/Wdmax
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+NCSS)/ZWPMX(IST:IEND)
      ENDIF
    ELSEIF (CL2FIELD == CNCSSW) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVXWSC)
    ELSEIF (CL2FIELD == CNCDSW) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVPTPC)
    ELSEIF (CL2FIELD == CNSD  ) THEN
      IF (NFPCLI <= 1) THEN
!             Interpolation of absolute snow depth
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0)
      ELSE
!             Interpolation of snow depth anomaly
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0)&
         &-ZGPP(IST:IEND,MVXSNO)
      ENDIF
    ELSEIF (CL2FIELD == CNSR  ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFZ0F)
    ELSEIF (CL2FIELD == CNAL  ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFALBF)
    ELSEIF (CL2FIELD == CNEMIS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFEMISF)
    ELSEIF (CL2FIELD == CNSDOG) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFGETRL)
    ELSEIF (CL2FIELD == CNVEG ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVEG)
    ELSEIF (CL2FIELD == CNISOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLAN)
    ELSEIF (CL2FIELD == CNANOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLDI)
    ELSEIF (CL2FIELD == CNSLOR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFSIG)
    ELSEIF (CL2FIELD == CNLSRH) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFLZ0H)
    ELSEIF (CL2FIELD == CNGFIS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=POROG(IST:IEND)
    ELSEIF (CL2FIELD == CNACOT) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLAN)
    ELSEIF (CL2FIELD == CNDPAT) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLDI)
    ELSEIF (CL2FIELD == CNIVEG)  THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVIVEG)
    ELSEIF (CL2FIELD == CNRSMIN) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVRSMIN)
    ELSEIF (CL2FIELD == CNARG)   THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVARG)
    ELSEIF (CL2FIELD == CNSAB) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVSAB)
    ELSEIF (CL2FIELD == CND2) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVD2)
    ELSEIF (CL2FIELD == CNLAI) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVLAI)
    ELSEIF (CL2FIELD == CNHV) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVHV)
    ELSEIF (CL2FIELD == CNZ0H) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVZ0H)
    ELSEIF (CL2FIELD == CNIC)  THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0+1)
    ELSEIF (CL2FIELD == CNALSN) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0+1)
    ELSEIF (CL2FIELD == CNSNDE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0+2)
    ELSEIF (CL2FIELD == CNBSR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFZ0RLF)
    ELSEIF (CL2FIELD == CNBAAL) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFALBSF)
    ELSEIF (CL2FIELD == CNPADOU) THEN
!           first component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,&
       &ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),PFPBUF1(1,JFLD,IB1),&
       &ZDUMM,ZGPP(1,MVFGETRL))
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNPADOV) THEN
!           Second component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.FALSE.
      LLV=.TRUE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,&
       &ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),ZDUMM,&
       &PFPBUF1(1,JFLD,IB1),ZGPP(1,MVFGETRL))
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNPSRHU) THEN
!           Relative surface moisture
      IF(NFPCLI <= 2) THEN
        Z1SWSX=_ONE_/WSXI
        PFPBUF1(IST:IEND,JFLD,IB1)=&
       &_HALF_*(_ONE_-COS(RPI*ZGPP(IST:IEND,MWRENU0)*Z1SWSX))
      ELSE
!             ISBA option
        LLHMT=.TRUE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=IST,IEND
          Z1SWSX=_ONE_/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,JFLD,IB1)=&
           &_HALF_*(_ONE_-COS(RPI*MIN(ZGPP(JROF,MWRENU0)*Z1SWSX,_ONE_)))
        ENDDO
      ENDIF
    ELSEIF (CL2FIELD == CNPCAPG) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MCANRI0)
    ELSEIF (CL2FIELD == CNPCAAG) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MCANRI0+1)

!        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).

    ELSEIF (CL2FIELD == CNLSP) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLSP)
    ELSEIF (CL2FIELD == CNCP) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCP)
    ELSEIF (CL2FIELD == CNSF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSF)
    ELSEIF (CL2FIELD == CNBLD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDBLD)
    ELSEIF (CL2FIELD == CNSSHF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSHF)
    ELSEIF (CL2FIELD == CNSLHF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSLHF)
    ELSEIF (CL2FIELD == CNMSLD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMSL)
    ELSEIF (CL2FIELD == CNTCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCC)
    ELSEIF (CL2FIELD == CN10U) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD10U)
    ELSEIF (CL2FIELD == CN10V) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD10V)
    ELSEIF (CL2FIELD == CN2T) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD2T)
    ELSEIF (CL2FIELD == CN2D) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD2D)
    ELSEIF (CL2FIELD == CNSSR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSR)
    ELSEIF (CL2FIELD == CNSTR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSTR)
    ELSEIF (CL2FIELD == CNTSR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTSR)
    ELSEIF (CL2FIELD == CNTTR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTTR)
    ELSEIF (CL2FIELD == CNEWSS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDEWSS)
    ELSEIF (CL2FIELD == CNNSSS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDNSSS)
    ELSEIF (CL2FIELD == CNE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDE)
    ELSEIF (CL2FIELD == CNCCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCCC)
    ELSEIF (CL2FIELD == CNLCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLCC)
    ELSEIF (CL2FIELD == CNMCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMCC)
    ELSEIF (CL2FIELD == CNHCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDHCC)
    ELSEIF (CL2FIELD == CNLGWS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLGWS)
    ELSEIF (CL2FIELD == CNMGWS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMGWS)
    ELSEIF (CL2FIELD == CNGWD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDGWD)
    ELSEIF (CL2FIELD == CNMX2T) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMX2T)
    ELSEIF (CL2FIELD == CNMN2T) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMN2T)
    ELSEIF (CL2FIELD == CNRO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDRO)
    ELSEIF (CL2FIELD == CNALB) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDALB)
    ELSEIF (CL2FIELD == CNIEWSS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDIEWSS)
    ELSEIF (CL2FIELD == CNINSSS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDINSSS)
    ELSEIF (CL2FIELD == CNISSHF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDISSHF)
    ELSEIF (CL2FIELD == CNIE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDIE)
    ELSEIF (CL2FIELD == CNCSF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCSF)
    ELSEIF (CL2FIELD == CNLSF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLSSF)
    ELSEIF (CL2FIELD == CNZ0F) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDZ0F)
    ELSEIF (CL2FIELD == CNLZ0H) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLZ0H)
    ELSEIF (CL2FIELD == CNTCW) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCW)
    ELSEIF (CL2FIELD == CNTCWV) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCWV)
    ELSEIF (CL2FIELD == CNSSRD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSRD)
    ELSEIF (CL2FIELD == CNSTRD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSTRD)
    ELSEIF (CL2FIELD == CNTSRC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTSRC)
    ELSEIF (CL2FIELD == CNTTRC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTTRC)
    ELSEIF (CL2FIELD == CNSSRC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSRC)
    ELSEIF (CL2FIELD == CNSTRC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSTRC)
    ELSEIF (CL2FIELD == CNES) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDES)
    ELSEIF (CL2FIELD == CNSMLT) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSMLT)
    ELSEIF (CL2FIELD == CN10FG) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD10FG)
    ELSEIF (CL2FIELD == CNLSPF) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLSPF)
    ELSEIF (CL2FIELD == CNTCO3) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCO3)
    ELSEIF (CL2FIELD == CNCHAR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWAVES0)
    ELSEIF (IVARSU > 0) THEN
!     Compute here !
      PFPBUF1(IST:IEND,IFLD,IB1)=_ZERO_
    ELSEIF (IEXTR2 > 0) THEN
!     Additional extra physics fields
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVEXTR2+IEXTR2-1)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=_ZERO_
    ENDIF
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       6. AUXILARY SURFACE FIELDS IN BUFFER 2
!           -----------------------------------

IF (LLBUF2) THEN

  IF (LMPHYS) THEN
    ITS0=MTRENU0
  ELSEIF(LEPHYS) THEN
    ITS0=MSOILB0
  ENDIF

  DO JFLD=1,NFPVT0

    IF (JFLD == MATS0) THEN
!           Output surface temperature
      IF (NFPCLI <= 1) THEN
!             Interpolation of Ts
        PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)
      ELSE
!             Interpolation of the anomaly of Ts-Ts*
        PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)&
         &-ZGPP(IST:IEND,MVXTSC)&
         &-ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
      ENDIF
    ELSEIF (JFLD == MATSI) THEN
!           Interpolated surface temperature
      PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)
    ELSEIF (JFLD == MAHS0) THEN
!           Relative surface moisture
      IF(NFPCLI <= 2) THEN
        Z1SWSX=_ONE_/WSXI
        PFPBUF2(IST:IEND,JFLD,IB2)=&
         &_HALF_*(_ONE_-COS(RPI*ZGPP(IST:IEND,MWRENU0)*Z1SWSX))
      ELSE
!             ISBA option
        LLHMT=.TRUE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=IST,IEND
          Z1SWSX=_ONE_/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF2(JROF,JFLD,IB2)=&
           &_HALF_*(_ONE_-COS(RPI*MIN(ZGPP(JROF,MWRENU0)*Z1SWSX,_ONE_)))
        ENDDO
      ENDIF
    ELSEIF (JFLD == MASDO) THEN
!           Standard deviation of orography (times g)
      PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,MVFGETRL)
    ELSEIF (JFLD == MADOU) THEN
!           first component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,&
       &ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),PFPBUF2(1,JFLD,IB2),&
       &ZDUMM,ZGPP(1,MVFGETRL))
      PARFP2(JFLD)=-_ONE_
    ELSEIF (JFLD == MADOV) THEN
!           Second component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.FALSE.
      LLV=.TRUE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,&
       &ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),ZDUMM,&
       &PFPBUF2(1,JFLD,IB2),ZGPP(1,MVFGETRL))
      PARFP2(JFLD)=-_ONE_
    ELSEIF (JFLD == MAACT) THEN
!           Interpolated land-sea mask
      PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,MVFITM)
    ELSEIF (JFLD == MAFIS) THEN
!           Interpolated orography
      PFPBUF2(IST:IEND,JFLD,IB2)=POROG(IST:IEND)
    ELSE
      CALL ABOR1 (' HPOS : INTERNAL ERROR IN NFPVT0/MA POINTERS')
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       7. COPY CUMULATED FLUXES
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

IF (KFLDCFU > 0) THEN

!*       7.1 Read model fields

  CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSAL,GFUBUF,NLENGFUB,&
   &NSTAGFUB(IPCT),KSTGLO,LIOCFU,ISTM,IENDM,&
   &NPCKFCF,NEXPBCF,ZGFU)

!*       7.2 Fill buffer

  DO JFLD=1,KFLDCFU

    IFLD=IFLD+1
    CL2FIELD=CNAMCDS(NFLDFPP(IFLD))
    IF     (CL2FIELD == CNCLSP) THEN
!           Stratiform precipitations
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLSL)
    ELSEIF (CL2FIELD == CNCCP ) THEN
!           Convective precipitations
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLCL)
    ELSEIF (CL2FIELD == CNCLSS.AND.LNEIGE) THEN
!           Stratiform snow
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLSN)
    ELSEIF (CL2FIELD == CNCCSF.AND.LNEIGE) THEN
!           Convective snow
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLCN)
    ELSEIF (CL2FIELD == CNCUSS) THEN
!           Turbulence on U
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCVSS) THEN
!           Turbulence on V
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCSSH) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCS)
    ELSEIF (CL2FIELD == CNCSMR) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOLU)
    ELSEIF (CL2FIELD == CNCSLH) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCL)
    ELSEIF (CL2FIELD == CNCTSP) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MSPRES)
    ELSEIF (CL2FIELD == CNCTCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFNEBT)
    ELSEIF (CL2FIELD == CNCBLD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFDISH)
    ELSEIF (CL2FIELD == CNCSSR) THEN
!           Surface solar radiative flux
      IF(LTFR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFRSO)
    ELSEIF (CL2FIELD == CNCSTR) THEN
!           Surface thermic radiative flux
      IF(LTFR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFRTH)
    ELSEIF (CL2FIELD == CNCTSR) THEN
!           Top solar radiative flux
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSO)
    ELSEIF (CL2FIELD == CNCTTR) THEN
!           Top thermic radiative flux
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTH)
    ELSEIF (CL2FIELD == CNCCCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBCON)
    ELSEIF (CL2FIELD == CNCHCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBHAU)
    ELSEIF (CL2FIELD == CNCMCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBMOY)
    ELSEIF (CL2FIELD == CNCLCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBBAS)
    ELSEIF (CL2FIELD == CNCUGW) THEN
!           Gravity wave drag on U
      IF(LTSTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCVGW) THEN
!           Gravity wave drag on V
      IF(LTSTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVL)
    ELSEIF (CL2FIELD == CNCS  ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVN)
    ELSEIF (CL2FIELD == CNCLHE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCLL)
    ELSEIF (CL2FIELD == CNCLHS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCLN)
    ELSEIF (CL2FIELD == CNCC) THEN
!           Cloudiness from ARANEB
      IF(LTNEB)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFNEB-1)
    ELSEIF (CL2FIELD == CNCWS ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MWS)
    ELSEIF (CL2FIELD == CNCSNS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MSNS)
    ELSEIF (CL2FIELD == CNCQTO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQTOT)
    ELSEIF (CL2FIELD == CNCTO3.AND.LOZONE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MOZONT)
    ELSEIF (CL2FIELD == CNCTME) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFTOPH)
    ELSEIF (CL2FIELD == CNCICE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQICE)
    ELSEIF (CL2FIELD == CNCLI ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQLI)
    ELSEIF (CL2FIELD == CNCCVU) THEN
!           Convection on U
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCCVV) THEN
!           Convection on V
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNCCVQ) THEN
!           Convection on Q
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDICQ)
    ELSEIF (CL2FIELD == CNCCVS) THEN
!           Convection on Cp.T
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDICS)
    ELSEIF (CL2FIELD == CNCTUQ) THEN
!           Turbulence on Q
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDITQ)
    ELSEIF (CL2FIELD == CNCTUS) THEN
!           Turbulence on Cp.T
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDITS)
    ELSEIF (CL2FIELD == CNCTSOC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOC)
    ELSEIF (CL2FIELD == CNCSOC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOC+1)
    ELSEIF (CL2FIELD == CNCTTHC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTHC)
    ELSEIF (CL2FIELD == CNCTHC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTHC+1)
    ELSEIF (CL2FIELD == CNCSOP) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOPS)
    ELSEIF (CL2FIELD == CNCTOP) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOPT)
    ELSEIF (CL2FIELD == CNCSOD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSODS)
    ELSEIF (CL2FIELD == CNCTHD) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTHDS)
    ELSEIF (CL2FIELD == CNCFON) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFONTE)
    ELSEIF (CL2FIELD == CNCCHS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCHSP)
    ELSEIF (CL2FIELD == CNCEAS) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFLWSP)
    ELSEIF (CL2FIELD == CNCSRU) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISS)
    ELSEIF (CL2FIELD == CNCDRU) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISP)
    ELSEIF (CL2FIELD == CNCIRU.AND.LSOLV) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISL)
    ELSEIF (CL2FIELD == CNCETP.AND.LSOLV) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVV)
    ELSEIF (CL2FIELD == CNCTP.AND.LSOLV ) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFTR)
    ELSEIF (CL2FIELD == CNCCAPE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCAPE)
    ELSEIF (CL2FIELD == CNCMOCO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFMOCON)
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=_ZERO_
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       8. COPY INSTANTANEOUS FLUXES
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

IF (KFLDXFU > 0) THEN

!*       8.1 Read model fields

  CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSAL,XFUBUF,NLENXFUB,&
   &NSTAXFUB(IPCT),KSTGLO,LIOXFU,ISTM,IENDM,&
   &NPCKFXF,NEXPBXF,ZXFU)

!*       8.2 Initialize parity array and fill buffer

  DO JFLD=1,KFLDXFU

    IFLD=IFLD+1
    CL2FIELD=CNAMXDS(NFLDFPP(IFLD))
    IF     (CL2FIELD == CNXTCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNEBT)
    ELSEIF (CL2FIELD == CNX10U.AND.LHMTO) THEN
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUCLS)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUCLS)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNX10V.AND.LHMTO) THEN
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVCLS)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVCLS)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNX10FF.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=SQRT(&
       &(ZXFU(IST:IEND,MXUCLS)*PGM(IST:IEND))**2+&
       &(ZXFU(IST:IEND,MXVCLS)*PGM(IST:IEND))**2)
    ELSEIF (CL2FIELD == CNX2T.AND.LHMTO ) THEN
      IF (.NOT.LFPOSHOR.AND.NFPCLI==0) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTCLS)
      ELSE
!           Interpolation of T2m-Ts
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTCLS)-ZGPP(IST:IEND,MTRENU0)
      ENDIF
    ELSEIF (CL2FIELD == CNX2SH.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXQCLS)
    ELSEIF (CL2FIELD == CNX2RH.AND.LHMTO) THEN
!           Interpolation of HU2m-HUs rather than HU2m
      IF(NFPCLI <= 2) THEN
        Z1SWSX=_ONE_/WSXI
        IF (.NOT.LFPOSHOR.AND.NFPCLI==0) THEN
           PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRHCLS)
        ELSE
          PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRHCLS)-&
           &_HALF_*(_ONE_-COS(RPI*ZGPP(IST:IEND,MWRENU0)*Z1SWSX))
        ENDIF
      ELSE
!              ISBA option
        LLHMT=.TRUE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),&
         &ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,&
         &ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=IST,IEND
          Z1SWSX=_ONE_/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,IFLD,IB1)=ZXFU(JROF,MXRHCLS)-&
           &_HALF_*(_ONE_-COS(RPI*MIN(ZGPP(JROF,MWRENU0)*Z1SWSX,_ONE_)))
        ENDDO
      ENDIF
    ELSEIF (CL2FIELD == CNXCCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBCON)
    ELSEIF (CL2FIELD == CNXHCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBHAU)
    ELSEIF (CL2FIELD == CNXMCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBMOY)
    ELSEIF (CL2FIELD == CNXLCC) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBBAS)
    ELSEIF (CL2FIELD == CNXX2T.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTX)
    ELSEIF (CL2FIELD == CNXN2T.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTN)
    ELSEIF (CL2FIELD == CNXC  ) THEN
!           Cloudiness from ARANEB
      IF(LTXNEB)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXNEB-1)
    ELSEIF (CL2FIELD == CNXCVU) THEN
!           Convection on U
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXCVV) THEN
!           Convection on V
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXCVQ) THEN
!           Convection on Q
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDICQ)
    ELSEIF (CL2FIELD == CNXCVS) THEN
!           Convection on Cp.T
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDICS)
    ELSEIF (CL2FIELD == CNXTUU) THEN
!           Turbulence on U
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXTUV) THEN
!           Turbulence on V
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXTUQ) THEN
!           Turbulence on Q
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDITQ)
    ELSEIF (CL2FIELD == CNXTUS) THEN
!           Turbulence on Cp.T
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDITS)
    ELSEIF (CL2FIELD == CNXGDU) THEN
!           Gravity wave drag on U
      IF(LTXTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDU)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDU)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXGDV) THEN
!           Gravity wave drag on V
      IF(LTXTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDV)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDV)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXLSP) THEN
!           Stratiform precipitations
      IF(LTXPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLSL)
    ELSEIF (CL2FIELD == CNXCP ) THEN
!           Convective precipitations
      IF(LTXPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLCL)
    ELSEIF (CL2FIELD == CNXLSS.AND.LNEIGE) THEN
!           Stratiform snow
      IF(LTXPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLSN)
    ELSEIF (CL2FIELD == CNXCSF.AND.LNEIGE) THEN
!           Convective snow
      IF(LTXPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLCN)
    ELSEIF (CL2FIELD == CNXSSR) THEN
!           Surface solar radiative flux
      IF(LTXR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV-1+MXRSO)
    ELSEIF (CL2FIELD == CNXSTR) THEN
!           Surface thermic radiative flux
      IF(LTXR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV-1+MXRTH)
    ELSEIF (CL2FIELD == CNXTSR) THEN
!           Top solar radiative flux
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRSO)
    ELSEIF (CL2FIELD == CNXTTR) THEN
!           Top thermic radiative flux
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRTH)
    ELSEIF (CL2FIELD == CNXCAPE) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXCAPE)
    ELSEIF (CL2FIELD == CNXMOCO) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXMOCON)
    ELSEIF (CL2FIELD == CNXPBLG) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXGCLP)
    ELSEIF (CL2FIELD == CNXGUST) THEN
      PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXGUST)
    ELSEIF (CL2FIELD == CNXUGST) THEN
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUGST)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUGST)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSEIF (CL2FIELD == CNXVGST) THEN
      IF (LFPOSHOR) THEN
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVGST)*PGM(IST:IEND)
      ELSE
        PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVGST)
      ENDIF
      PARFP1(IFLD)=-_ONE_
    ELSE
      PFPBUF1(IST:IEND,IFLD,IB1)=_ZERO_
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       9. INTERNAL CONTROL.
!           -----------------

IF (IFLD /= KFLDFPB) THEN
  CALL ABOR1(' HPOS : INTERNAL ERROR : FIELDS ARE MISSING !!')
ENDIF

!     ------------------------------------------------------------------

!*       10. ZONAL AND EXTRA-POLAR EXTENSIONS.
!            ---------------------------------

IF (.NOT.LMESSP) THEN

  CALL EXTMERB(IGL1,IGL2,NPROMA,KFLDFPB,NDGSAG,NDGENG,NSTABUF,&
   &NLOENG,PFPBUF1(1,1,IB1))
  IF (LLBUF2)&
   &CALL EXTMERB(IGL1,IGL2,NPROMA,NFPVT0,NDGSAG,NDGENG,NSTABUF,&
   &NLOENG,PFPBUF2(1,1,IB2))

  IF(NDGSUR > 0) THEN

    DO JGL=IGL1,IGL2

      CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

      IF(IX /= -999)THEN
        IPCTY=NLATPBF(IY)
        IUSEY=NFPBCT(1,IPCTY)
        IB1Y=MGETBUF(IPCTY,IUSEY,NBFPFP1,KFPB1,&
         &NLOCKFP1,NFPB1EV,LMLTSK,LLNEWB)
        CALL EXTPOLB(IX,IY,NPROMA,KFLDFPB,NSTABUF,NLOENG(IX),&
         &PFPBUF1(1,1,IB1),PFPBUF1(1,1,IB1Y),PARFP1)
        CALL EXTMERB(IY,IY,NPROMA,KFLDFPB,NDGSAG,NDGENG,&
         &NSTABUF,NLOENG,PFPBUF1(1,1,IB1Y))
      ENDIF

      IF(IX /= -999.AND.LLBUF2) THEN
        IPCTY2=NLATPBF(IY)
        IUSEY2=NFPBCT(2,IPCTY2)
        IB2Y=MGETBUF(IPCTY2,IUSEY2,NBFPFP2,KFPB2,&
         &NLOCKFP2,NFPB2EV,LMLTSK,LLNEWB)
        CALL EXTPOLB(IX,IY,NPROMA,NFPVT0,NSTABUF,NLOENG(IX),&
         &PFPBUF2(1,1,IB2),PFPBUF2(1,1,IB2Y),PARFP2)
        CALL EXTMERB(IY,IY,NPROMA,NFPVT0,NDGSAG,NDGENG,&
         &NSTABUF,NLOENG,PFPBUF2(1,1,IB2Y))
      ENDIF

    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HPOS
