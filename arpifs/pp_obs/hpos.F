      SUBROUTINE HPOS(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KFPB1,KFPB2,PRCORI,
     & PGM,POROG,KFLDFPB,KGT0FPB,KFLDAUX,KFLDXFU,KFLDCFU,KFLDPHY,PGT0,
     & PARFP1,PARFP2,PFPBUF1,PFPBUF2)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LMLTSK   ,LIOGPP   ,LIOCFU   ,LIOXFU   ,
     &            LIOGAUX  ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NFLEVG   ,NPROMA   ,NFPAUXB
      USE YOMGEM   , ONLY : NLOENG   ,VAH      ,VBH
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NBFPFP1  ,NBFPFP2  ,NLATPBF  ,NFPB1EV  ,NFPB2EV  ,
     &            NLOCKFP1 ,NLOCKFP2
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP  ,NIOCFU   ,
     &            NPCKFCF  ,NEXPBCF  ,NIOXFU   ,NPCKFXF  ,NEXPBXF  ,
     &            NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMDPHY  , ONLY : NGP      ,NCSS
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE PTRGP0   , ONLY : MSOILB0  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,
     &            MTRENU0  ,MWRENU0  ,MWAVES0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFGETRL ,
     &            MVFITM   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVFSIG   ,
     &            MVFASQ   ,MVFLZ0H  ,MVPTPC   ,MVDLSP   ,MVDCP    ,
     &            MVDSF    ,MVDBLD   ,MVDSSHF  ,MVDSLHF  ,MVDMSL   ,
     &            MVDTCC   ,MVD10U   ,MVD10V   ,MVD2T    ,MVD2D    ,
     &            MVDSSR   ,MVDSTR   ,MVDTSR   ,MVDTTR   ,MVDEWSS  ,
     &            MVDNSSS  ,MVDE     ,MVDCCC   ,MVDLCC   ,MVDMCC   ,
     &            MVDHCC   ,MVDLGWS  ,MVDMGWS  ,MVDGWD   ,MVDMX2T  ,
     &            MVDMN2T  ,MVDRO    ,MVDALB   ,MVDIEWSS ,MVDINSSS ,
     &            MVDISSHF ,MVDIE    ,MVDCSF   ,MVDLSSF  ,MVDZ0F   ,
     &            MVDLZ0H  ,MVDTCWV  ,MVDTCO3  ,MVDSSRD  ,MVDSTRD  ,
     &            MVXTSC   ,MVXWSC   ,MVXSNO   ,MVXPWS   ,MVXPWP   ,
     &            MVXORO   ,MVXTPC   ,MVEXTR2  ,MVVARG   ,MVVD2    ,
     &            MVFZ0RLF ,MVVIVEG  ,MVVSAB   ,MVVRSMIN ,MVVLAI   ,
     &            MVVZ0H   ,MVFALBSF ,MVXSAB   ,MVXD2    ,MVVHV
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LHMTO    ,LOZONE   ,
     &            LSOLV
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMCFU   , ONLY : NFDCFU   ,LTSTRD   ,LTSTRC   ,LTSTRT   ,
     &            LTFPLC   ,LTFPLS   ,LTFR     ,LTNEB
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,
     &            MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,
     &            MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,
     &            MFRSO    ,MFRTH    ,MFNEB    ,MWS      ,MSNS     ,
     &            MQTOT    ,MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,
     &            MFCS     ,MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,
     &            MFRSOC   ,MFRTHC   ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,
     &            MFRTHDS  ,MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,
     &            MFONTE   ,MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,
     &            MRUISL   ,MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,
     &            MNEBMOY  ,MNEBBAS
      USE YOMXFU   , ONLY : NFDXFU   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,
     &            LTXPLC   ,LTXPLS   ,LTXR     ,LTXNEB
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,
     &            MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,
     &            MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,
     &            MXRSO    ,MXRTH    ,MXNEB    ,MXNEBT   ,MXTS     ,
     &            MXTP     ,MXWS     ,MXWP     ,MXSNS    ,MXUCLS   ,
     &            MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXPHIFB  ,
     &            MXUB     ,MXVB     ,MXTB     ,MXQB     ,MXTN     ,
     &            MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS
      USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNLSM    ,
     &            CNGFIS   ,CNST     ,CNDST    ,CNRDST   ,CNSSW    ,
     &            CNDSW    ,CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,
     &            CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,
     &            CNDPAT   ,CNSTL1   ,CNSTL2   ,CNSTL3   ,CNSTL4   ,
     &            CNSWL1   ,CNSWL2   ,CNSWL3   ,CNSWL4   ,CNISOR   ,
     &            CNANOR   ,CNSLOR   ,CNLSRH   ,CNSRC    ,CNASQ    ,
     &            CNSKT    ,CNLSP    ,CNCP     ,CNSF     ,CNBLD    ,
     &            CNSSHF   ,CNSLHF   ,CNMSLD   ,CNTCC    ,CN10U    ,
     &            CN10V    ,CN2T     ,CN2D     ,CNSSR    ,CNSTR    ,
     &            CNTSR    ,CNTTR    ,CNEWSS   ,CNNSSS   ,CNE      ,
     &            CNCCC    ,CNLCC    ,CNMCC    ,CNHCC    ,CNLGWS   ,
     &            CNMGWS   ,CNGWD    ,CNMX2T   ,CNMN2T   ,CNRO     ,
     &            CNALB    ,CNIEWSS  ,CNINSSS  ,CNISSHF  ,CNIE     ,
     &            CNCSF    ,CNLSF    ,CNZ0F    ,CNLZ0H   ,CNTCW    ,
     &            CNSSRD   ,CNSTRD   ,CNTCO3   ,CNPSU1   ,CNCHAR   ,
     &            CNPSU3   ,CNPSU4   ,CNPSU5   ,CNPSU6   ,CNPSU7   ,
     &            CNPSU8   ,CNPSU9   ,CNPSU10  ,CNPSU11  ,CNPSU12  ,
     &            CNPSU13  ,CNPSU14  ,CNPSU15  ,CNPSU16  ,CNPSU17  ,
     &            CNPSU18  ,CNPSU19  ,CNPSU20  ,CNPSU21  ,CNPSU22  ,
     &            CNPSU23  ,CNPSU24  ,CNPSU25  ,CNPSU26  ,CNPSU27  ,
     &            CNPSU28  ,CNPSU29  ,CNPSU30  ,CNCLSP   ,CNCCP    ,
     &            CNCLSS   ,CNCCSF   ,CNCUSS   ,CNCVSS   ,CNCSSH   ,
     &            CNCSLH   ,CNCTSP   ,CNCTCC   ,CNCBLD   ,CNCSSR   ,
     &            CNCSTR   ,CNCTSR   ,CNCTTR   ,CNCCCC   ,CNCHCC   ,
     &            CNCMCC   ,CNCLCC   ,CNCUGW   ,CNCVGW   ,CNCE     ,
     &            CNCS     ,CNCLHE   ,CNCLHS   ,CNCC     ,CNCWS    ,
     &            CNCSNS   ,CNCQTO   ,CNCTO3   ,CNCTME   ,CNCICE   ,
     &            CNCLI    ,CNCCVU   ,CNCCVV   ,CNCCVQ   ,CNCCVS   ,
     &            CNCTUQ   ,CNCTUS   ,CNCSOC   ,CNCTHC   ,CNCSOP   ,
     &            CNCTOP   ,CNCSOD   ,CNCTHD   ,CNCFON   ,CNCCHS   ,
     &            CNCEAS   ,CNCSRU   ,CNCDRU   ,CNCIRU   ,CNCETP   ,
     &            CNCTP    ,CNXTCC   ,CNX10U   ,CNX10V   ,CNX2T    ,
     &            CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,
     &            CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,CNXCVU   ,
     &            CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,CNXTUV   ,
     &            CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,CNXLSP   ,
     &            CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,CNXSTR   ,
     &            CNXTSR   ,CNXTTR   ,CNXUBL   ,CNXVBL   ,CNXTBL   ,
     &            CNXQBL   ,CNXGBL   ,CNXST    ,CNXDT    ,CNXSW    ,
     &            CNXDW    ,CNXSNS   ,CNBAAL   ,CNBSR    ,CNSNDE   ,
     &            CNALSN   ,CNIC     ,CNZ0H    ,CNHV     ,CNLAI    ,
     &            CND2     ,CNSAB    ,CNARG    ,CNRSMIN  ,CNIVEG   ,
     &            CNFDSW   ,CNAM3DS  ,CNAM2DS  ,CNSP     ,CNSU1    ,
     &            CNSU2    ,CNU      ,CNV      ,CNSTD    ,CNSHD    ,
     &            CNVOR    ,CNDIV    ,CNABS
      USE YOMFPC   , ONLY : NFPDOM   ,NFPCLI   ,
     &            WSXI     ,WDXI     ,RFPCORR  ,RFPCSAB  ,RFPCD2
      USE YOMFP4   , ONLY : NAUX3FP  ,NGT03FP
      USE PTRFP4   , ONLY : NFLDFPP  ,NFLDFPX
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVSTDF ,
     &            NLEVSHDF ,NLEVVORT ,LFPSP    ,LFPSU1   ,LFPSU2   ,
     &            LFIT2    ,LFIT3
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMDYN   , ONLY : NLOSP
      USE YOMFPG   , ONLY : LFPOSHOR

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
!     SC2RDG,CVLANISO 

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF
      INTEGER,INTENT(IN) :: KGL1,KGL2,KNUMB,KSTGLO,KFPB1,KFPB2
      INTEGER,INTENT(IN) :: KFLDFPB,KGT0FPB
      INTEGER,INTENT(IN) :: KFLDAUX,KFLDXFU,KFLDCFU,KFLDPHY
      REAL,INTENT(IN) :: PRCORI(NPROMA)
      REAL,INTENT(IN) :: PGM(NPROMA)
      REAL,INTENT(IN) :: POROG(NPROMA)
      REAL,INTENT(IN) :: PGT0(NPROMA,KGT0FPB)
      REAL,INTENT(OUT) :: PARFP1(KFLDFPB), PARFP2(NFPVT0)
      REAL,INTENT(OUT) :: PFPBUF1(NPROMA,KFLDFPB,KFPB1)
      REAL,INTENT(OUT) :: PFPBUF2(NPROMA,NFPVT0,KFPB2)

!     LOCAL:
      CHARACTER*7 CLLOCK
      REAL ZAUX(NPROMA,NFPAUXB)
      REAL ZGPP(NPROMA,NGP)
      REAL ZGFU(NPROMA,NFDCFU)
      REAL ZXFU(NPROMA,NFDXFU)
      REAL ZDIF(NPROMA)
      REAL ZC1(NPROMA),ZC2(NPROMA),ZC3(NPROMA),ZCG(NPROMA),
     &     ZCN(NPROMA),ZCT(NPROMA),ZNEIJG(NPROMA),ZNEIJV(NPROMA),
     &     ZWFC(NPROMA),ZWPMX(NPROMA),ZWSEQ(NPROMA),ZWSMX(NPROMA),
     &     ZWWILT(NPROMA)
      REAL ZDUMM(NPROMA)
      CHARACTER  CL2FIELD*16, CL3FIELD*12


!     Interface for using sc2rdg and sc2wrg

      INTERFACE
#include "sc2rdg.h"
#include "mgetbuf.h"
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

      ZDUMM(:)=1.

      LLBUF2=(CDCONF.NE.'A'.AND.NFPVT0.GT.0)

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
        IADDSTD=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV
     &   +NLEVSHDF+NLEVSTDF)+1
        IADDSHD=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV
     &   +NLEVSHDF)+1
        IADDABS=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT+NLEVABSV)+1
        IADDVOR=NGT03FP-NFPDOM*(NLEVDIVE+NLEVVORT)+1
        IADDDIV=NGT03FP-NFPDOM*(NLEVDIVE)+1
        IADDEND=NGT03FP+1
      ELSE
        IADDSTD=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV
     &   +NLEVSHDF+NLEVSTDF)+1
        IADDSHD=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV
     &   +NLEVSHDF)+1
        IADDABS=NAUX3FP-(NLEVDIVE+NLEVVORT+NLEVABSV)+1
        IADDVOR=NAUX3FP-(NLEVDIVE+NLEVVORT)+1
        IADDDIV=NAUX3FP-(NLEVDIVE)+1
        IADDEND=NAUX3FP+1
      ENDIF

!     ------------------------------------------------------------------

!*       2. FIND FREE BUFFER
!           ----------------

      IF (LMESSP) THEN
        IB1=1
        IB2=1
      ELSE
        IUSE=NSLBCT(7,IPCT)
        IB1=MGETBUF(IPCT,IUSE,NBFPFP1,KFPB1,NLOCKFP1,NFPB1EV,
     &                LMLTSK,LLNEWB)
        IF (LLBUF2) THEN
          IUSE2=NSLBCT(8,IPCT)
          IB2=MGETBUF(IPCT,IUSE2,NBFPFP2,KFPB2,NLOCKFP2,NFPB2EV,
     &                  LMLTSK,LLNEWB)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3. COPY FITTED FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           -----------------------------------------------------------------

      DO JFLD=1,KGT0FPB

        IFLD=IFLD+1
        IF (LFIT3.AND.NLEVUMOM.GT.0.AND.JFLD.LE.NLEVUMOM) THEN
!           u momentum :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)	  
          ENDIF
          PARFP1(IFLD)=-1.
        ELSEIF (LFIT3.AND.NLEVUMOM.GT.0.AND.
     &   NLEVUMOM.LT.JFLD.AND.JFLD.LE.2*NLEVUMOM) THEN
!           v momentum :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
          PARFP1(IFLD)=-1.
        ELSEIF (LFIT3.AND.NLEVSTDF.GT.0.AND.IADDSTD.LE.JFLD.AND.
     &   JFLD.LT.IADDSHD) THEN
!           stretching deformation :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &                                *PGM(IST:IEND)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
        ELSEIF (LFIT3.AND.NLEVSHDF.GT.0.AND.IADDSHD.LE.JFLD.AND.
     &   JFLD.LT.IADDABS) THEN
!           shearing deformation :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &                                *PGM(IST:IEND)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
        ELSEIF (LFIT3.AND.NLEVABSV.GT.0.AND.IADDABS.LE.JFLD.AND.
     &   JFLD.LT.IADDVOR) THEN
!           absolute vorticity :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &                                *PGM(IST:IEND)*PGM(IST:IEND)
     &                                + PRCORI(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &               + PRCORI(IST:IEND)/PGM(IST:IEND)/PGM(IST:IEND)
          ENDIF
        ELSEIF (LFIT3.AND.NLEVVORT.GT.0.AND.IADDVOR.LE.JFLD.AND.
     &   JFLD.LT.IADDDIV) THEN
!           relative vorticity :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &                                *PGM(IST:IEND)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
        ELSEIF (LFIT3.AND.NLEVDIVE.GT.0.AND.IADDDIV.LE.JFLD.AND.
     &   JFLD.LT.IADDEND) THEN
!           divergence :
          IF (LFPOSHOR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
     &                                *PGM(IST:IEND)*PGM(IST:IEND)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
        ELSEIF(JFLD.EQ.NGT03FP+1.AND.LFPSP.AND.LFIT2) THEN
!           Log(Ps) :
          IF (LFPOSHOR) THEN
            IF (NLOSP.EQ.1) THEN
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=LOG(PGT0(JROF,JFLD))
              ENDDO
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
            ENDIF
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDIF
        ELSE
!           other fields :
          DO JROF=IST,IEND
            PFPBUF1(IST:IEND,IFLD,IB1)=PGT0(IST:IEND,JFLD)
          ENDDO
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       4. COPY UNFITTED FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           -------------------------------------------------------------------

      IF (KFLDAUX.GT.0) THEN

!*       4.1 Read vertically post-processed fields

        LLIO=LIOGAUX.AND.NFPAUXB.GT.0
        CALL SC2RDG(NPROMA,IPCT,NFPAUXB,NIOGAUX,NDGSAL,GAUXBUF,NLENAUXB,
     &              NSTAAUXB(IPCT),KSTGLO,LLIO,
     &              IST,IEND,NPCKFGX,NEXPBGX,ZAUX)

!*       4.2 Initialize parity array and fill buffer

        DO JFLD=1,NAUX3FP
          CL3FIELD=CNAM3DS(NFLDFPX(JFLD))
          IFLD=IFLD+1
          IF (CL3FIELD.EQ.CNU.OR.CL3FIELD.EQ.CNV) THEN
!           Vector, 1st order derivatives
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL3FIELD.EQ.CNSTD.OR.CL3FIELD.EQ.CNSHD.OR.
     &            CL3FIELD.EQ.CNVOR.OR.CL3FIELD.EQ.CNDIV) THEN
!           Scalars, 2nd order derivatives
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
     &                                  *PGM(IST:IEND)*PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDIF
          ELSEIF (CL3FIELD.EQ.CNABS) THEN
!           Absolute vorticity => add Coriolis parameter
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
     &                                  *PGM(IST:IEND)*PGM(IST:IEND)
     &                                  + PRCORI(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
     &                    + PRCORI(IST:IEND)/PGM(IST:IEND)/PGM(IST:IEND)
            ENDIF
          ELSE
!           other fields :
            DO JROF=IST,IEND
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDDO
          ENDIF
        ENDDO
        DO JFLD=NAUX3FP+1,KFLDAUX
          CL2FIELD=CNAM2DS(NFLDFPX(JFLD))
          IFLD=IFLD+1
          IF (CL2FIELD.EQ.CNSP.AND.NLOSP.EQ.1) THEN
            IF (LFPOSHOR) THEN
!             Interpolate Log(Ps) rather than Ps : 
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=LOG(ZAUX(JROF,JFLD))
              ENDDO
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDIF
          ELSEIF(CL2FIELD.EQ.CNSU1.OR.CL2FIELD.EQ.CNSU2) THEN
!           ICAO jet wind : 
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSE
!           other fields :
            DO JROF=IST,IEND
              PFPBUF1(IST:IEND,IFLD,IB1)=ZAUX(IST:IEND,JFLD)
            ENDDO
          ENDIF
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       5. COPY PHYSICAL FIELDS AND AUXILARY SURFACE FIELDS 
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

      ZDTSGDZ=RDTDZ1/RG

      IF (NGP.GT.0.AND.(KFLDPHY.GT.0.OR.KFLDXFU.GT.0.OR.LLBUF2)) THEN

!*       5.1 Read model fields.

        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,
     &              NSTAGPPB(IPCT),KSTGLO,LIOGPP,ISTM,IENDM,
     &              NPCKFGP,NEXPBGP,ZGPP)

        IF (NFPCLI.GE.2) THEN
          DO JROF=IST,IEND
            ZDIF(JROF)=ABS(POROG(JROF)-ZGPP (JROF,MVXORO))
          ENDDO
          ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
          IF (ZDIFMAX.GT.RFPCORR) THEN
            WRITE (NULOUT,FMT='(
     &       '' MAX. DIFFERENCE ENCOUNTERED '',
     &       ''BETWEEN SOURCE AND MODEL OROGRAPHIES :  '',
     &       F9.2, '' J/kg '')') ZDIFMAX
            WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &       F9.2,'' J/kg '')') RFPCORR
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPCORR IN NAMELIST NAMFPC '')')
            CALL ABOR1 
     &       (' HPOS: SOURCE AND MODEL OROGRAPHIES MISMATCH ')
          ENDIF
        ENDIF
        IF (NFPCLI.GE.3) THEN
          DO JROF=IST,IEND
            ZDIF(JROF)=ABS(ZGPP(JROF,MVVSAB)-ZGPP(JROF,MVXSAB))
          ENDDO
          ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
          IF (ZDIFMAX.GT.RFPCSAB) THEN
            WRITE (NULOUT,FMT='(
     &       '' MAX. DIFFERENCE ENCOUNTERED '',
     &       ''BETWEEN SOURCE AND MODEL PERCENTAGE OF SAND :  '',
     &       F9.6, '' % '')') ZDIFMAX
            WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &       F9.6,'' % '')') RFPCSAB
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPCSAB IN NAMELIST NAMFPC '')')
            CALL ABOR1 
     &       (' HPOS: SOURCE AND MODEL SAND MISMATCH ')
          ENDIF
          DO JROF=IST,IEND
            ZDIF(JROF)=ABS(ZGPP(JROF,MVVD2)-ZGPP (JROF,MVXD2))
          ENDDO
          ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
          IF (ZDIFMAX.GT.RFPCD2) THEN
            WRITE (NULOUT,FMT='(
     &       '' MAX. DIFFERENCE ENCOUNTERED '',
     &       ''BETWEEN SOURCE AND MODEL SOIL DEPTH :  '',
     &       F9.4, '' m '')') ZDIFMAX
            WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &       F9.4,'' m '')') RFPCD2
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPCD2 IN NAMELIST NAMFPC '')')
            CALL ABOR1 
     &       (' HPOS: SOURCE AND MODEL SOIL DEPTH MISMATCH ')
          ENDIF
        ENDIF

      ENDIF


      IF (KFLDPHY.GT.0) THEN
!*       5.2 Initialize parity array and fill buffer.

        IPTR=MVEXTR2
        DO JFLD=1,KFLDPHY

          IFLD=IFLD+1
          CL2FIELD=CNAMPDS(NFLDFPP(IFLD))
          IF     (CL2FIELD.EQ.CNLSM) THEN
!           Land-sea mask
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFITM)
          ELSEIF (CL2FIELD.EQ.CNRDST) THEN
!           Interpolated surface temperature
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
          ELSEIF (CL2FIELD.EQ.CNST ) THEN
!           Surface temperature
            IF (NFPCLI.LE.1) THEN
!             Interpolation of Ts
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
            ELSE
!              Interpolation of the anomaly Ts-Ts*
                PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
     &           -ZGPP(IST:IEND,MVXTSC)
     &           -ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
            ENDIF

!        ECMWF extra fields (CNSKT to CNDPAT).

          ELSEIF (CL2FIELD.EQ.CNSKT ) THEN
!           Interpolation of skin temp.
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTRENU0)
          ELSEIF (CL2FIELD.EQ.CNSTL1 ) THEN    
!           Interpolation of TsLev1	       
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0)
          ELSEIF (CL2FIELD.EQ.CNSTL2 ) THEN    
!           Interpolation of TsLev2	       
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+1)
          ELSEIF (CL2FIELD.EQ.CNSTL3 ) THEN    
!           Interpolation of TsLev3	       
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+2)
          ELSEIF (CL2FIELD.EQ.CNSTL4 ) THEN    
!           Interpolation of TsLev4	       
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MSOILB0+3)
          ELSEIF (CL2FIELD.EQ.CNSRC ) THEN     
!           Interpolation of SRC	       
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)
          ELSEIF (CL2FIELD.EQ.CNSWL1 ) THEN
!           Interpolation of SWLev1
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)
          ELSEIF (CL2FIELD.EQ.CNSWL2 ) THEN
!           Interpolation of SWLev2
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+1)
          ELSEIF (CL2FIELD.EQ.CNSWL3 ) THEN 
!           Interpolation of SWLev3	    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+2)
          ELSEIF (CL2FIELD.EQ.CNSWL4 ) THEN 
!           Interpolation of SWLev4	    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+3)
          ELSEIF (CL2FIELD.EQ.CNDST) THEN
            IF (NFPCLI.EQ.0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)
            ELSEIF (NFPCLI.LE.1) THEN
!             Interpolation of Tp-Ts
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)
     &                                  -ZGPP(IST:IEND,MTRENU0)
            ELSE
!             Interpolation of the anomaly Tp-Ts*
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MTSLNU0)
     &                                  -ZGPP(IST:IEND,MVXTPC)
     &           -ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNSSW) THEN
            Z1SWSX=1./WSXI
            IF (NFPCLI.EQ.0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0)
            ELSEIF (NFPCLI.LE.1) THEN
!             Interpolation of relative value Ws/Wsmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MWRENU0)*Z1SWSX
              ENDDO
            ELSEIF(NFPCLI.LE.2)THEN
!              Interpolation of the anomaly of Ws/Wsmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MWRENU0)
     &           *Z1SWSX-ZGPP(JROF,MVXPWS)
              ENDDO
            ELSE
!              ISBA option
              LLHMT=.FALSE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZDUMM,ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
!              Interpolation of the anomaly of Ws/Wsmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MWRENU0)
     &           /ZWSMX(JROF)-ZGPP(JROF,MVXPWS)
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNDSW) THEN
            Z1SWDX=1./WDXI
            IF (NFPCLI.EQ.0.AND..NOT.LFPOSHOR) THEN
!             Buffer transfer
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0)
            ELSEIF (NFPCLI.LE.1) THEN
!             Interpolation of relative value Wd/Wdmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0)*Z1SWDX
              ENDDO
            ELSEIF(NFPCLI.LE.2)THEN
!              Interpolation of the anomaly of Wd/Wdmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0)
     &           *Z1SWDX-ZGPP(JROF,MVXPWP)
              ENDDO
            ELSE
!              ISBA option
              LLHMT=.FALSE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZDUMM,ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
!              Interpolation of the anomaly of Wd/Wdmax
              DO JROF=IST,IEND
                 PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0)
     &           /ZWPMX(JROF)-ZGPP(JROF,MVXPWP)
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNFDSW) THEN
!           Interpolation of Wdf
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MQLINU0+NCSS)
          ELSEIF (CL2FIELD.EQ.CNCSSW) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVXWSC)
          ELSEIF (CL2FIELD.EQ.CNCDSW) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVPTPC)
          ELSEIF (CL2FIELD.EQ.CNSD  ) THEN
            IF (NFPCLI.LE.1) THEN
!             Interpolation of absolute snow depth
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0)
            ELSE
!             Interpolation of snow depth anomaly
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0)
     &                                  -ZGPP(IST:IEND,MVXSNO)
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNSR  ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFZ0F)
          ELSEIF (CL2FIELD.EQ.CNAL  ) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFALBF)
          ELSEIF (CL2FIELD.EQ.CNEMIS) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFEMISF)
          ELSEIF (CL2FIELD.EQ.CNSDOG) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFGETRL)
          ELSEIF (CL2FIELD.EQ.CNVEG ) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVEG)
          ELSEIF (CL2FIELD.EQ.CNASQ) THEN     
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFASQ)
          ELSEIF (CL2FIELD.EQ.CNISOR) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLAN)
          ELSEIF (CL2FIELD.EQ.CNANOR) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLDI)
          ELSEIF (CL2FIELD.EQ.CNSLOR) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFSIG)
          ELSEIF (CL2FIELD.EQ.CNLSRH) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFLZ0H)
          ELSEIF (CL2FIELD.EQ.CNGFIS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=POROG(IST:IEND)
          ELSEIF (CL2FIELD.EQ.CNACOT) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLAN)
          ELSEIF (CL2FIELD.EQ.CNDPAT) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFVRLDI)
          ELSEIF (CL2FIELD.EQ.CNIVEG)  THEN 
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVIVEG)
          ELSEIF (CL2FIELD.EQ.CNRSMIN) THEN 
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVRSMIN)
          ELSEIF (CL2FIELD.EQ.CNARG)   THEN 
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVARG)
          ELSEIF (CL2FIELD.EQ.CNSAB) THEN   
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVSAB)
          ELSEIF (CL2FIELD.EQ.CND2) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVD2)
          ELSEIF (CL2FIELD.EQ.CNLAI) THEN   
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVLAI)
          ELSEIF (CL2FIELD.EQ.CNHV) THEN    
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVHV)
          ELSEIF (CL2FIELD.EQ.CNZ0H) THEN   
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVVZ0H)
          ELSEIF (CL2FIELD.EQ.CNIC)  THEN   
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWRENU0+1)
          ELSEIF (CL2FIELD.EQ.CNALSN) THEN  
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0+1)
          ELSEIF (CL2FIELD.EQ.CNSNDE) THEN  
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MFSNNU0+2)
          ELSEIF (CL2FIELD.EQ.CNBSR) THEN   
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFZ0RLF)
          ELSEIF (CL2FIELD.EQ.CNBAAL) THEN  
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVFALBSF)
          ELSEIF (CL2FIELD.EQ.'SURF.U.ANISO.DIR') THEN
!           first component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
            LLCONV=.TRUE.
            LLU=.TRUE.
            LLV=.FALSE.
            CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,
     &       ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),PFPBUF1(1,JFLD,IB1),
     &       ZDUMM,ZGPP(1,MVFGETRL))
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.'SURF.V.ANISO.DIR') THEN
!           Second component of vector
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
!                 alpha = Direction of the principal axis of the topography
            LLCONV=.TRUE.
            LLU=.FALSE.
            LLV=.TRUE.
            CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,
     &       ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),ZDUMM,
     &       PFPBUF1(1,JFLD,IB1),ZGPP(1,MVFGETRL))
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.'SURFHUMI.RELATIV') THEN
!           Relative surface moisture
            Z1SWSX=1./WSXI
            IF(NFPCLI.LE.2) THEN
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB1)=
     &                 0.5*(1.-COS(RPI*ZGPP(JROF,MWRENU0)*Z1SWSX))
              ENDDO
            ELSE
!             ISBA option
              LLHMT=.TRUE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZDUMM,ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB1)=
     &          0.5*(1.-COS(RPI*MIN(ZGPP(JROF,MWRENU0)/ZWFC(JROF),1.)))
              ENDDO
            ENDIF

!        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).

          ELSEIF (CL2FIELD.EQ.CNLSP) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLSP)
          ELSEIF (CL2FIELD.EQ.CNCP) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCP)
          ELSEIF (CL2FIELD.EQ.CNSF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSF)
          ELSEIF (CL2FIELD.EQ.CNBLD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDBLD)
          ELSEIF (CL2FIELD.EQ.CNSSHF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSHF)
          ELSEIF (CL2FIELD.EQ.CNSLHF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSLHF)
          ELSEIF (CL2FIELD.EQ.CNMSLD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMSL)
          ELSEIF (CL2FIELD.EQ.CNTCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCC)
          ELSEIF (CL2FIELD.EQ.CN10U) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD10U)
          ELSEIF (CL2FIELD.EQ.CN10V) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD10V)
          ELSEIF (CL2FIELD.EQ.CN2T) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD2T)
          ELSEIF (CL2FIELD.EQ.CN2D) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVD2D)
          ELSEIF (CL2FIELD.EQ.CNSSR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSR)
          ELSEIF (CL2FIELD.EQ.CNSTR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSTR)
          ELSEIF (CL2FIELD.EQ.CNTSR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTSR)
          ELSEIF (CL2FIELD.EQ.CNTTR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTTR)
          ELSEIF (CL2FIELD.EQ.CNEWSS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDEWSS)
          ELSEIF (CL2FIELD.EQ.CNNSSS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDNSSS)
          ELSEIF (CL2FIELD.EQ.CNE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDE)
          ELSEIF (CL2FIELD.EQ.CNCCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCCC)
          ELSEIF (CL2FIELD.EQ.CNLCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLCC)
          ELSEIF (CL2FIELD.EQ.CNMCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMCC)
          ELSEIF (CL2FIELD.EQ.CNHCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDHCC)
          ELSEIF (CL2FIELD.EQ.CNLGWS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLGWS)
          ELSEIF (CL2FIELD.EQ.CNMGWS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMGWS)
          ELSEIF (CL2FIELD.EQ.CNGWD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDGWD)
          ELSEIF (CL2FIELD.EQ.CNMX2T) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMX2T)
          ELSEIF (CL2FIELD.EQ.CNMN2T) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDMN2T)
          ELSEIF (CL2FIELD.EQ.CNRO) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDRO)
          ELSEIF (CL2FIELD.EQ.CNALB) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDALB)
          ELSEIF (CL2FIELD.EQ.CNIEWSS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDIEWSS)
          ELSEIF (CL2FIELD.EQ.CNINSSS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDINSSS)
          ELSEIF (CL2FIELD.EQ.CNISSHF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDISSHF)
          ELSEIF (CL2FIELD.EQ.CNIE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDIE)
          ELSEIF (CL2FIELD.EQ.CNCSF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDCSF)
          ELSEIF (CL2FIELD.EQ.CNLSF) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLSSF)
          ELSEIF (CL2FIELD.EQ.CNZ0F) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDZ0F)
          ELSEIF (CL2FIELD.EQ.CNLZ0H) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDLZ0H)
          ELSEIF (CL2FIELD.EQ.CNTCW) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCWV)
          ELSEIF (CL2FIELD.EQ.CNSSRD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSSRD)
          ELSEIF (CL2FIELD.EQ.CNSTRD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDSTRD)
          ELSEIF (CL2FIELD.EQ.CNTCO3) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MVDTCO3)
          ELSEIF (CL2FIELD.EQ.CNCHAR) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,MWAVES0)
!         additional extra physics fields
          ELSEIF( (CL2FIELD.EQ.CNPSU1).OR.
     &     (CL2FIELD.EQ.CNPSU3).OR.(CL2FIELD.EQ.CNPSU4).OR.
     &     (CL2FIELD.EQ.CNPSU5).OR.(CL2FIELD.EQ.CNPSU6).OR.
     &     (CL2FIELD.EQ.CNPSU7).OR.(CL2FIELD.EQ.CNPSU8).OR.
     &     (CL2FIELD.EQ.CNPSU9).OR.(CL2FIELD.EQ.CNPSU10).OR.
     &     (CL2FIELD.EQ.CNPSU11).OR.(CL2FIELD.EQ.CNPSU12).OR.
     &     (CL2FIELD.EQ.CNPSU13).OR.(CL2FIELD.EQ.CNPSU14).OR.
     &     (CL2FIELD.EQ.CNPSU15).OR.(CL2FIELD.EQ.CNPSU16).OR.
     &     (CL2FIELD.EQ.CNPSU17).OR.(CL2FIELD.EQ.CNPSU18).OR.
     &     (CL2FIELD.EQ.CNPSU19).OR.(CL2FIELD.EQ.CNPSU20).OR.
     &     (CL2FIELD.EQ.CNPSU21).OR.(CL2FIELD.EQ.CNPSU22).OR.
     &     (CL2FIELD.EQ.CNPSU23).OR.(CL2FIELD.EQ.CNPSU24).OR.
     &     (CL2FIELD.EQ.CNPSU25).OR.(CL2FIELD.EQ.CNPSU26).OR.
     &     (CL2FIELD.EQ.CNPSU27).OR.(CL2FIELD.EQ.CNPSU28).OR.
     &     (CL2FIELD.EQ.CNPSU29).OR.(CL2FIELD.EQ.CNPSU30) ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGPP(IST:IEND,IPTR)
            IPTR=IPTR+1

          ELSE
            DO JROF=IST,IEND
              PFPBUF1(IST:IEND,IFLD,IB1)=0.
            ENDDO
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

          IF (JFLD.EQ.MATS0) THEN
!           Output surface temperature
            IF (NFPCLI.LE.1) THEN
!             Interpolation of Ts
              PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)
            ELSE
!             Interpolation of the anomaly of Ts-Ts*
              PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)
     &         -ZGPP(IST:IEND,MVXTSC)
     &         -ZDTSGDZ*(POROG(IST:IEND)-ZGPP(IST:IEND,MVXORO))
            ENDIF
          ELSEIF (JFLD.EQ.MATSI) THEN
!           Interpolated surface temperature
            PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,ITS0)
          ELSEIF (JFLD.EQ.MAHS0) THEN
!           Relative surface moisture
            Z1SWSX=1./WSXI
            IF(NFPCLI.LE.2) THEN
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=
     &                 0.5*(1.-COS(RPI*ZGPP(JROF,MWRENU0)*Z1SWSX))
              ENDDO
            ELSE
!             ISBA option
              LLHMT=.TRUE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZDUMM,ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=
     &          0.5*(1.-COS(RPI*MIN(ZGPP(JROF,MWRENU0)/ZWFC(JROF),1.)))
              ENDDO
            ENDIF
          ELSEIF (JFLD.EQ.MASDO) THEN
!           Standard deviation of orography (times g)
            PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,MVFGETRL)
          ELSEIF (JFLD.EQ.MADOU) THEN
!           first component of vector 
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))  
!           where sigma = standard deviation of orography    
!                 gamma = Anisotropy coefficient of topography    
!                 alpha = Direction of the principal axis of the topography 
            LLCONV=.TRUE.
            LLU=.TRUE.
            LLV=.FALSE.
            CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,
     &       ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),PFPBUF2(1,JFLD,IB2),
     &       ZDUMM,ZGPP(1,MVFGETRL))
            PARFP2(JFLD)=-1.
          ELSEIF (JFLD.EQ.MADOV) THEN
!           Second component of vector 
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))  
!           where sigma = standard deviation of orography     
!                 gamma = Anisotropy coefficient of topography    
!                 alpha = Direction of the principal axis of the topography
            LLCONV=.TRUE.
            LLU=.FALSE.
            LLV=.TRUE.
            CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,
     &       ZGPP(1,MVFVRLAN),ZGPP(1,MVFVRLDI),ZDUMM,
     &       PFPBUF2(1,JFLD,IB2),ZGPP(1,MVFGETRL))
            PARFP2(JFLD)=-1.
          ELSEIF (JFLD.EQ.MAACT) THEN
!           Interpolated land-sea mask
            PFPBUF2(IST:IEND,JFLD,IB2)=ZGPP(IST:IEND,MVFITM)
          ELSEIF (JFLD.EQ.MAFIS) THEN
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

      IF (KFLDCFU.GT.0) THEN

!*       7.1 Read model fields

        CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSAL,GFUBUF,NLENGFUB,
     &              NSTAGFUB(IPCT),KSTGLO,LIOCFU,ISTM,IENDM,
     &              NPCKFCF,NEXPBCF,ZGFU)

!*       7.2 Fill buffer

        DO JFLD=1,KFLDCFU

          IFLD=IFLD+1
          CL2FIELD=CNAMCDS(NFLDFPP(IFLD))
          IF     (CL2FIELD.EQ.CNCLSP) THEN
!           Stratiform precipitations
            IF(LTFPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLSL)
          ELSEIF (CL2FIELD.EQ.CNCCP ) THEN
!           Convective precipitations
            IF(LTFPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLCL)
          ELSEIF (CL2FIELD.EQ.CNCLSS.AND.LNEIGE) THEN
!           Stratiform snow
            IF(LTFPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLSN)
          ELSEIF (CL2FIELD.EQ.CNCCSF.AND.LNEIGE) THEN
!           Convective snow
            IF(LTFPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFPLCN)
          ELSEIF (CL2FIELD.EQ.CNCUSS) THEN
!           Turbulence on U
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCVSS) THEN
!           Turbulence on V
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRTV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCSSH) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCS)
          ELSEIF (CL2FIELD.EQ.CNCSLH) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCL)
          ELSEIF (CL2FIELD.EQ.CNCTSP) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MSPRES)
          ELSEIF (CL2FIELD.EQ.CNCTCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFNEBT)
          ELSEIF (CL2FIELD.EQ.CNCBLD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFDISH)
          ELSEIF (CL2FIELD.EQ.CNCSSR) THEN
!           Surface solar radiative flux
            IF(LTFR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFRSO)
          ELSEIF (CL2FIELD.EQ.CNCSTR) THEN
!           Surface thermic radiative flux
            IF(LTFR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFRTH)
          ELSEIF (CL2FIELD.EQ.CNCTSR) THEN
!           Top solar radiative flux
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSO)
          ELSEIF (CL2FIELD.EQ.CNCTTR) THEN
!           Top thermic radiative flux
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTH)
          ELSEIF (CL2FIELD.EQ.CNCCCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBCON)
          ELSEIF (CL2FIELD.EQ.CNCHCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBHAU)
          ELSEIF (CL2FIELD.EQ.CNCMCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBMOY)
          ELSEIF (CL2FIELD.EQ.CNCLCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MNEBBAS)
          ELSEIF (CL2FIELD.EQ.CNCUGW) THEN
!           Gravity wave drag on U
            IF(LTSTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCVGW) THEN
!           Gravity wave drag on V
            IF(LTSTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRDV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVL)
          ELSEIF (CL2FIELD.EQ.CNCS  ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVN)
          ELSEIF (CL2FIELD.EQ.CNCLHE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCLL)
          ELSEIF (CL2FIELD.EQ.CNCLHS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCLN)
          ELSEIF (CL2FIELD.EQ.CNCC) THEN
!           Cloudiness from ARANEB
            IF(LTNEB)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFNEB-1)
          ELSEIF (CL2FIELD.EQ.CNCWS ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MWS)
          ELSEIF (CL2FIELD.EQ.CNCSNS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MSNS)
          ELSEIF (CL2FIELD.EQ.CNCQTO) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQTOT)
          ELSEIF (CL2FIELD.EQ.CNCTO3.AND.LOZONE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MOZONT)
          ELSEIF (CL2FIELD.EQ.CNCTME) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFTOPH)
          ELSEIF (CL2FIELD.EQ.CNCICE) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQICE)
          ELSEIF (CL2FIELD.EQ.CNCLI ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MQLI)
          ELSEIF (CL2FIELD.EQ.CNCCVU) THEN
!           Convection on U
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCCVV) THEN
!           Convection on V
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MSTRCV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCCVQ) THEN
!           Convection on Q
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDICQ)
          ELSEIF (CL2FIELD.EQ.CNCCVS) THEN
!           Convection on Cp.T
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDICS)
          ELSEIF (CL2FIELD.EQ.CNCTUQ) THEN
!           Turbulence on Q
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDITQ)
          ELSEIF (CL2FIELD.EQ.CNCTUS) THEN
!           Turbulence on Cp.T
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,INFLEV+MFDITS)
          ELSEIF (CL2FIELD.EQ.CNCSOC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOC+1)
          ELSEIF (CL2FIELD.EQ.CNCTHC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTHC+1)
          ELSEIF (CL2FIELD.EQ.CNCSOP) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOPS)
          ELSEIF (CL2FIELD.EQ.CNCTOP) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSOPT)
          ELSEIF (CL2FIELD.EQ.CNCSOD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRSODS)
          ELSEIF (CL2FIELD.EQ.CNCTHD) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFRTHDS)
          ELSEIF (CL2FIELD.EQ.CNCFON) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFONTE)
          ELSEIF (CL2FIELD.EQ.CNCCHS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFCHSP)
          ELSEIF (CL2FIELD.EQ.CNCEAS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFLWSP)
          ELSEIF (CL2FIELD.EQ.CNCSRU) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISS)
          ELSEIF (CL2FIELD.EQ.CNCDRU) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISP)
          ELSEIF (CL2FIELD.EQ.CNCIRU.AND.LSOLV) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MRUISL)
          ELSEIF (CL2FIELD.EQ.CNCETP.AND.LSOLV) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFEVV)
          ELSEIF (CL2FIELD.EQ.CNCTP.AND.LSOLV ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZGFU(IST:IEND,MFTR)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=0.
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       8. COPY INSTANTANEOUS FLUXES
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

      IF (KFLDXFU.GT.0) THEN

!*       8.1 Read model fields

        CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSAL,XFUBUF,NLENXFUB,
     &              NSTAXFUB(IPCT),KSTGLO,LIOXFU,ISTM,IENDM,
     &              NPCKFXF,NEXPBXF,ZXFU)

!*       8.2 Initialize parity array and fill buffer

        DO JFLD=1,KFLDXFU

          IFLD=IFLD+1
          CL2FIELD=CNAMXDS(NFLDFPP(IFLD))
          IF     (CL2FIELD.EQ.CNXTCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNEBT)
          ELSEIF (CL2FIELD.EQ.CNX10U.AND.LHMTO) THEN
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUCLS)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUCLS)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNX10V.AND.LHMTO) THEN
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVCLS)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVCLS)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNX2T.AND.LHMTO ) THEN
!           Interpolation of T2m-Ts
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTCLS)
     &                               -ZGPP (IST:IEND,MTRENU0)
          ELSEIF (CL2FIELD.EQ.CNX2SH.AND.LHMTO) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXQCLS)
          ELSEIF (CL2FIELD.EQ.CNX2RH.AND.LHMTO) THEN
!           Interpolation of HU2m-HUs rather than HU2m
            Z1SWSX=1./WSXI
            IF(NFPCLI.LE.2) THEN
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZXFU(JROF,MXRHCLS)-
     &             0.5*(1.-COS(RPI*ZGPP (JROF,MWRENU0)*Z1SWSX))
              ENDDO
            ELSE
!              ISBA option
              LLHMT=.TRUE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZDUMM,ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZXFU(JROF,MXRHCLS)-
     &          0.5*(1.-COS(RPI*MIN(ZGPP(JROF,MWRENU0)/ZWFC(JROF),1.)))
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNXCCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBCON)
          ELSEIF (CL2FIELD.EQ.CNXHCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBHAU)
          ELSEIF (CL2FIELD.EQ.CNXMCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBMOY)
          ELSEIF (CL2FIELD.EQ.CNXLCC) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXNBBAS)
          ELSEIF (CL2FIELD.EQ.CNXX2T.AND.LHMTO) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTX)
          ELSEIF (CL2FIELD.EQ.CNXN2T.AND.LHMTO) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTN)
          ELSEIF (CL2FIELD.EQ.CNXC  ) THEN
!           Cloudiness from ARANEB
            IF(LTXNEB)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXNEB-1)
          ELSEIF (CL2FIELD.EQ.CNXCVU) THEN
!           Convection on U
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXCVV) THEN
!           Convection on V
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRCV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXCVQ) THEN
!           Convection on Q
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDICQ)
          ELSEIF (CL2FIELD.EQ.CNXCVS) THEN
!           Convection on Cp.T
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDICS)
          ELSEIF (CL2FIELD.EQ.CNXTUU) THEN
!           Turbulence on U
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTUV) THEN
!           Turbulence on V
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRTV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTUQ) THEN
!           Turbulence on Q
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDITQ)
          ELSEIF (CL2FIELD.EQ.CNXTUS) THEN
!           Turbulence on Cp.T
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXDITS)
          ELSEIF (CL2FIELD.EQ.CNXGDU) THEN
!           Gravity wave drag on U
            IF(LTXTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDU)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDU)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXGDV) THEN
!           Gravity wave drag on V
            IF(LTXTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDV)
     &                                  *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXTRDV)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXLSP) THEN
!           Stratiform precipitations
            IF(LTXPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLSL)
          ELSEIF (CL2FIELD.EQ.CNXCP ) THEN
!           Convective precipitations
            IF(LTXPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLCL)
          ELSEIF (CL2FIELD.EQ.CNXLSS.AND.LNEIGE) THEN
!           Stratiform snow
            IF(LTXPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLSN)
          ELSEIF (CL2FIELD.EQ.CNXCSF.AND.LNEIGE) THEN
!           Convective snow
            IF(LTXPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV+MXPLCN)
          ELSEIF (CL2FIELD.EQ.CNXSSR) THEN
!           Surface solar radiative flux
            IF(LTXR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV-1+MXRSO)
          ELSEIF (CL2FIELD.EQ.CNXSTR) THEN
!           Surface thermic radiative flux
            IF(LTXR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,INFLEV-1+MXRTH)
          ELSEIF (CL2FIELD.EQ.CNXTSR) THEN
!           Top solar radiative flux
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRSO)
          ELSEIF (CL2FIELD.EQ.CNXTTR) THEN
!           Top thermic radiative flux
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXRTH)
          ELSEIF (CL2FIELD.EQ.CNXUBL) THEN
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUB)
     &                                   *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXUB)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXVBL) THEN
            IF (LFPOSHOR) THEN
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVB)
     &                                   *PGM(IST:IEND)
            ELSE
              PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXVB)
            ENDIF
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTBL) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTB)
          ELSEIF (CL2FIELD.EQ.CNXQBL) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXQB)
          ELSEIF (CL2FIELD.EQ.CNXGBL) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXPHIFB)
          ELSEIF (CL2FIELD.EQ.CNXST ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTS)
          ELSEIF (CL2FIELD.EQ.CNXDT ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXTP)
          ELSEIF (CL2FIELD.EQ.CNXSW ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXWS)
          ELSEIF (CL2FIELD.EQ.CNXDW ) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXWP)
          ELSEIF (CL2FIELD.EQ.CNXSNS) THEN
            PFPBUF1(IST:IEND,IFLD,IB1)=ZXFU(IST:IEND,MXSNS)
          ELSE
            PFPBUF1(IST:IEND,IFLD,IB1)=0.
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       9. INTERNAL CONTROL.
!           -----------------

      IF (IFLD.NE.KFLDFPB) THEN
        CALL ABOR1(' HPOS : INTERNAL ERROR : FIELDS ARE MISSING !!')
      ENDIF

!     ------------------------------------------------------------------

!*       10. ZONAL AND EXTRA-POLAR EXTENSIONS.
!            ---------------------------------

      IF (.NOT.LMESSP) THEN

        CALL EXTMERB(IGL1,IGL2,NPROMA,KFLDFPB,NDGSAG,NDGENG,NSTABUF,
     &   NLOENG,PFPBUF1(1,1,IB1))
        IF (LLBUF2)
     &   CALL EXTMERB(IGL1,IGL2,NPROMA,NFPVT0,NDGSAG,NDGENG,NSTABUF,
     &   NLOENG,PFPBUF2(1,1,IB2))

        IF(NDGSUR.GT.0) THEN

          DO JGL=IGL1,IGL2

            CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN
              IPCTY=NLATPBF(IY)
              IUSEY=NSLBCT(7,IPCTY)
              IB1Y=MGETBUF(IPCTY,IUSEY,NBFPFP1,KFPB1,
     &         NLOCKFP1,NFPB1EV,LMLTSK,LLNEWB)
              CALL EXTPOLB(IX,IY,NPROMA,KFLDFPB,NSTABUF,NLOENG(IX),
     &         PFPBUF1(1,1,IB1),PFPBUF1(1,1,IB1Y),PARFP1)
              CALL EXTMERB(IY,IY,NPROMA,KFLDFPB,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,PFPBUF1(1,1,IB1Y))
            ENDIF

            IF(IX.NE.-999.AND.LLBUF2) THEN
              IPCTY2=NLATPBF(IY)
              IUSEY2=NSLBCT(8,IPCTY2)
              IB2Y=MGETBUF(IPCTY2,IUSEY2,NBFPFP2,KFPB2,
     &         NLOCKFP2,NFPB2EV,LMLTSK,LLNEWB)
              CALL EXTPOLB(IX,IY,NPROMA,NFPVT0,NSTABUF,NLOENG(IX),
     &         PFPBUF2(1,1,IB2),PFPBUF2(1,1,IB2Y),PARFP2)
              CALL EXTMERB(IY,IY,NPROMA,NFPVT0,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,PFPBUF2(1,1,IB2Y))
            ENDIF

          ENDDO

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE HPOS
