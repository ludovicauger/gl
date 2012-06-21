      SUBROUTINE HPOS(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KFPB1,KFPB2,
     &            PRCORI,PGM,POROG,PFPTS0,
     &            KFLDFPB,KGT0FPB,KFLDAUX,KFLDXFU,KFLDCFU,KFLDPHY,PGT0,
     &            PARFP1,PARFP2,PFPBUF1,PFPBUF2)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LMLTSK   ,LIOGPP   ,LIOCFU   ,LIOXFU   ,
     &            LRPOLE   ,LIOGAUX  ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NFLEVG   ,NPROMA   ,NFPAUXB
      USE YOMGEM   , ONLY : NLOENG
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
     &            MTRENU0  ,MWRENU0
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
     &            MVXORO   ,MVXTPC   ,MVVARG   ,MVVD2    ,MVFZ0RLF ,
     &            MVVIVEG  ,MVVSAB   ,MVVRSMIN ,MVVLAI   ,MVVZ0H   ,
     &            MVFALBSF ,MVXSAB   ,MVXD2
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LHMTO    ,LOZONE   ,
     &            LSOLV    ,LFGEL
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
     &            CNFDSW
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,NFPCLI   ,NKORR2   ,
     &            WSXI     ,WDXI     ,RFPCORR  ,RFPCSAB  ,RFPCD2
      USE YOMFP4   , ONLY : NAUX3FP  ,NGT03FP
      USE PTRFP4   , ONLY : NFLDFPP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVSTDF ,
     &            NLEVSHDF ,NLEVVORT ,LFPSP    ,LFPSU1   ,LFPSU2   ,
     &            LFIT2    ,LFIT3
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMDYN   , ONLY : NLOSP

#ifdef DOC

!**** *HPOS*  - FULL-POS:
!               PREPARATION FOR HORIZONTAL INTERPOLATION AT PP. POINTS

!               Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        FILL THE "SEMI-LAGRANGIAN" BUFFERS WITH THE FIELDS TO INTERPOLATE

!**   INTERFACE.
!     ----------
!       *CALL* *HPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables CDCONF,KFPB1,KFPB2,KFLDFPB,KGT0FPB,KFLDAUX,KFLDXFU,
!         KFLDCFU,KFLDPHY,PARFP1,PARFP2 are DM-global. 
!        Variables KGL1,KGL2,KNUMB,KSTGLO,PRCORI,PGM,
!         POROG,PFPTS0,PGT0,PFPBUF1,PFPBUF2 are DM-local. 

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
!          PFPTS0 : adiabatic surface temperature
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
!     Calls MGETBUF,EXTMERB,EXTPOLB,INIPEX if not distributed memory.
!     Calls SC2RDG.
!     Is called by SCAN2MSM and SCAN2MDM.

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
      REAL,INTENT(IN) :: PFPTS0(NPROMA)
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
      CHARACTER  CL2FIELD*16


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
        IB1=(KSTGLO-1)/NPROMA+1
        IB2=(KSTGLO-1)/NPROMA+1
      ELSE
        IUSE=NSLBCT(7,IPCT)
        IB1=MGETBUF(IPCT,IUSE,NBFPFP1,KFPB1,NLOCKFP1,NFPB1EV,
     &                LMLTSK,LLNEWB)
        IF (CDCONF.NE.'A'.AND.NFPVT0.GT.0) THEN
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
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=PGT0(JROF,JFLD)*PGM(JROF)
          ENDDO
          PARFP1(IFLD)=-1.
        ELSEIF (LFIT3.AND.NLEVUMOM.GT.0.AND.
     &   NLEVUMOM.LT.JFLD.AND.JFLD.LE.2*NLEVUMOM) THEN
!           v momentum :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=PGT0(JROF,JFLD)*PGM(JROF)
          ENDDO
          PARFP1(IFLD)=-1.
        ELSEIF (LFIT3.AND.NLEVSTDF.GT.0.AND.IADDSTD.LE.JFLD.AND.
     &   JFLD.LT.IADDSHD) THEN
!           stretching deformation :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=(PGT0(JROF,JFLD)
     &       *(PGM(JROF)**2))
          ENDDO
        ELSEIF (LFIT3.AND.NLEVSHDF.GT.0.AND.IADDSHD.LE.JFLD.AND.
     &   JFLD.LT.IADDABS) THEN
!           shearing deformation :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=(PGT0(JROF,JFLD)
     &       *(PGM(JROF)**2))
          ENDDO
        ELSEIF (LFIT3.AND.NLEVABSV.GT.0.AND.IADDABS.LE.JFLD.AND.
     &   JFLD.LT.IADDVOR) THEN
!           absolute vorticity :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=(PGT0(JROF,JFLD)
     &       *(PGM(JROF)**2))+PRCORI(JROF)
          ENDDO
        ELSEIF (LFIT3.AND.NLEVVORT.GT.0.AND.IADDVOR.LE.JFLD.AND.
     &   JFLD.LT.IADDDIV) THEN
!           relative vorticity :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=(PGT0(JROF,JFLD)
     &       *(PGM(JROF)**2))
          ENDDO
        ELSEIF (LFIT3.AND.NLEVDIVE.GT.0.AND.IADDDIV.LE.JFLD.AND.
     &   JFLD.LT.IADDEND) THEN
!           divergence :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=(PGT0(JROF,JFLD)
     &       *(PGM(JROF)**2))
          ENDDO
        ELSEIF(JFLD.EQ.NGT03FP+1.AND.LFPSP.AND.LFIT2) THEN
!           Log(Ps) :
          IF (NLOSP.EQ.1) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=LOG(PGT0(JROF,JFLD))
            ENDDO
          ELSE
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=PGT0(JROF,JFLD)
            ENDDO
          ENDIF
        ELSE
!           other fields :
          DO JROF=IST,IEND
            PFPBUF1(JROF,IFLD,IB1)=PGT0(JROF,JFLD)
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
     &              NSTAAUXB(IPCT)+(KSTGLO-1)*NFPAUXB,LLIO,
     &              IST,IEND,NPCKFGX,NEXPBGX,ZAUX)

!*       4.2 Initialize parity array and fill buffer

        DO JFLD=1,KFLDAUX

          IFLD=IFLD+1
          IF (.NOT.LFIT3.AND.NLEVUMOM.GT.0.AND.JFLD.LE.NLEVUMOM) THEN
!           u momentum :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (.NOT.LFIT3.AND.NLEVUMOM.GT.0.AND.
     &     NLEVUMOM.LT.JFLD.AND.JFLD.LE.2*NLEVUMOM) THEN
!           v momentum :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (.NOT.LFIT3.AND.NLEVSTDF.GT.0.AND.IADDSTD.LE.JFLD.AND.
     &     JFLD.LT.IADDSHD) THEN
!           stretching deformation :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=(ZAUX(JROF,JFLD)
     &                                    *(PGM(JROF)**2))
            ENDDO
          ELSEIF (.NOT.LFIT3.AND.NLEVSHDF.GT.0.AND.IADDSHD.LE.JFLD.AND.
     &     JFLD.LT.IADDABS) THEN
!           shearing deformation :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=(ZAUX(JROF,JFLD)
     &                                    *(PGM(JROF)**2))
            ENDDO
          ELSEIF (.NOT.LFIT3.AND.NLEVABSV.GT.0.AND.IADDABS.LE.JFLD.AND.
     &     JFLD.LT.IADDVOR) THEN
!           absolute vorticity :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=(ZAUX(JROF,JFLD)
     &                                    *(PGM(JROF)**2))+PRCORI(JROF)
            ENDDO
          ELSEIF (.NOT.LFIT3.AND.NLEVVORT.GT.0.AND.IADDVOR.LE.JFLD.AND.
     &     JFLD.LT.IADDDIV) THEN
!           relative vorticity :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=(ZAUX(JROF,JFLD)
     &                                    *(PGM(JROF)**2))
            ENDDO
          ELSEIF (.NOT.LFIT3.AND.NLEVDIVE.GT.0.AND.IADDDIV.LE.JFLD.AND.
     &     JFLD.LT.IADDEND) THEN
!           divergence :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=(ZAUX(JROF,JFLD)
     &                                    *(PGM(JROF)**2))
            ENDDO
          ELSEIF(JFLD.EQ.NAUX3FP+1.AND.LFPSP.AND..NOT.LFIT2) THEN
!           Log(Ps) :
            IF (NLOSP.EQ.1) THEN
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=LOG(ZAUX(JROF,JFLD))
              ENDDO
            ELSE
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)
              ENDDO
            ENDIF  
          ELSEIF(JFLD.EQ.KFLDAUX-1.AND.LFPSU1) THEN
!           U jet :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF(JFLD.EQ.KFLDAUX.AND.LFPSU2) THEN
!           V jet :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSE
!           other fields :
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZAUX(JROF,JFLD)
            ENDDO
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       5. COPY PHYSICAL FIELDS AND AUXILARY SURFACE FIELDS 
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------

      ZDTSGDZ=RDTDZ1/RG

      IF (LMPHYS.OR.LEPHYS.AND.
     &  (KFLDPHY.GT.0.OR.KFLDXFU.GT.0.OR.
     &  (CDCONF.NE.'A'.AND.NFPVT0.GT.0))) THEN

!*       5.1 Read model fields.

        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,
     &              NSTAGPPB(IPCT)+(KSTGLO-1)*NGP,LIOGPP,ISTM,IENDM,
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
     &       (' HPOS: SOURCE AND MODEL OROGRAPHIES MISMATCH ')
          ENDIF
        ENDIF


!*       5.2 Initialize parity array and fill buffer.

        DO JFLD=1,KFLDPHY

          IFLD=IFLD+1
          CL2FIELD=CNAMPDS(NFLDFPP(IFLD))
          IF     (CL2FIELD.EQ.CNLSM) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP (JROF,MVFITM)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNRDST) THEN
!           post-processing of interpolated surface temperature
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MTRENU0)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNST ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of Ts
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MTRENU0)
              ENDDO
            ELSE
!              Interpolation of the anomaly of Ts-Ts*
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MTRENU0)
     &           -ZGPP(JROF,MVXTSC)
     &           -ZDTSGDZ*(POROG(JROF)-ZGPP(JROF,MVXORO))
              ENDDO
            ENDIF

!        ECMWF extra fields (CNSKT to CNDPAT).
          ELSEIF (CL2FIELD.EQ.CNSKT ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of skin temp.
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MTRENU0)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSTL1 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of TsLev1
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MSOILB0)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSTL2 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of TsLev2
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MSOILB0+1)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSTL3 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of TsLev3
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MSOILB0+2)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSTL4 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of TsLev4
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MSOILB0+3)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSRC ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of SRC
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MWRENU0)
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNSWL1 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of SWLev1
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSWL2 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of SWLev2
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0+1)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSWL3 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of SWLev3
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0+2)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNSWL4 ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of SWLev4
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0+3)
              ENDDO      
            ENDIF    
          ELSEIF (CL2FIELD.EQ.CNDST) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of Tp-Ts
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MTSLNU0)
     &           -ZGPP(JROF,MTRENU0)
              ENDDO
            ELSE
!              Interpolation of the anomaly of Tp-Ts*
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MTSLNU0)
     &           -ZGPP(JROF,MVXTPC)
     &           -ZDTSGDZ*(POROG(JROF)-ZGPP(JROF,MVXORO))
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNSSW) THEN
            Z1SWSX=1./WSXI
            IF (NFPCLI.LE.1) THEN
!              Interpolation of relative value Ws/Wsmax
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
     &         ZGPP(1,MVFZ0RLF),ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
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
            IF (NFPCLI.LE.1) THEN
!              Interpolation of relative value Wd/Wdmax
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
     &         ZGPP(1,MVFZ0RLF),ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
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
          ELSEIF (CL2FIELD.EQ.CNFDSW.AND.LSOLV.AND.LFGEL) THEN
            Z1SWDX=1./WDXI
            IF (NFPCLI.LE.1) THEN
!              Interpolation of relative value Wdf/Wdmax
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0+NCSS)*Z1SWDX
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              WRITE(NULOUT,*) 
     &         'NFPCLI=2 INCOMPATIBLE WITH FROZEN DEEP SOIL WETNESS'
              CALL ABOR1('HPOS : ABOR1 CALLED')
            ELSE
!              ISBA option
              LLHMT=.FALSE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZGPP(1,MVFZ0RLF),ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
!              Interpolation of Wdf/Wdmax
              DO JROF=IST,IEND
                 PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MQLINU0+NCSS)
     &           /ZWPMX(JROF)
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNCSSW) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MVXWSC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCDSW) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP (JROF,MVPTPC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSD  ) THEN
            IF (NFPCLI.LE.1) THEN
!              Interpolation of absolute snow depth
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP  (JROF,MFSNNU0)
              ENDDO
            ELSE
!              Interpolation of snow depth anomaly
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MFSNNU0)
     &           -ZGPP(JROF,MVXSNO)
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNSR  ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFZ0F)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNAL  ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFALBF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNEMIS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFEMISF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSDOG) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFGETRL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNVEG ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFVEG)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNASQ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFASQ)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNISOR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFVRLAN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNANOR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFVRLDI)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSLOR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFSIG)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLSRH) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFLZ0H)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNGFIS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=POROG(JROF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNACOT.AND.CFPFMT.EQ.'MODEL') THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFVRLAN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNDPAT.AND.CFPFMT.EQ.'MODEL') THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFVRLDI)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNIVEG)  THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVIVEG)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNRSMIN) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVRSMIN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNARG)   THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVARG)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSAB) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVSAB)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CND2) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVD2)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLAI) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVLAI)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNHV) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=1.
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNZ0H) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVVZ0H)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNIC)  THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=0.
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNALSN) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MFSNNU0+1)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSNDE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MFSNNU0+2)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNBSR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFZ0RLF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNBAAL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVFALBSF)
            ENDDO

!        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).
          ELSEIF (CL2FIELD.EQ.CNLSP) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDLSP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCP) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDCP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNBLD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDBLD)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSSHF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSSHF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSLHF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSLHF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNMSLD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDMSL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNTCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDTCC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CN10U) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVD10U)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CN10V) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVD10V)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CN2T) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVD2T)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CN2D) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVD2D)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSSR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSSR)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSTR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSTR)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNTSR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDTSR)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNTTR) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDTTR)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNEWSS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDEWSS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNNSSS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDNSSS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDE)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDCCC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDLCC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNMCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDMCC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNHCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDHCC)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLGWS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDLGWS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNMGWS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDMGWS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNGWD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDGWD)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNMX2T) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDMX2T)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNMN2T) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDMN2T)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNRO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDRO)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNALB) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDALB)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNIEWSS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDIEWSS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNINSSS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDINSSS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNISSHF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDISSHF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNIE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDIE)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDCSF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLSF) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDLSSF)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNZ0F) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDZ0F)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNLZ0H) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDLZ0H)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNTCW) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDTCWV)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSSRD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSSRD)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNSTRD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDSTRD)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNTCO3) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,MVDTCO3)
            ENDDO

!        additional extra physics fields
          ELSEIF( (CL2FIELD.EQ.CNPSU1).OR.(CL2FIELD.EQ.CNCHAR).OR.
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
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGPP(JROF,IPTR)
            ENDDO
            IPTR=IPTR+1

          ELSE
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=0.
            ENDDO
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       6. COPY PHYSICAL FIELDS AND AUXILARY SURFACE FIELDS
!           FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF2.
!           ------------------------------------------------

      IF (CDCONF.NE.'A'.AND.NFPVT0.GT.0) THEN

        DO JFLD=1,NFPVT0

          IF (JFLD.EQ.MATS0) THEN
!           Output surface temperature
            IF (LMPHYS.OR.LEPHYS) THEN
              IF (NFPCLI.LE.1) THEN
!                Interpolation of Ts
                IF (NKORR2.EQ.1) THEN 
                  DO JROF=IST,IEND
                    PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MSOILB0)
                  ENDDO
                ELSEIF (NKORR2.EQ.2) THEN
                  DO JROF=IST,IEND
                    PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MTRENU0)
                  ENDDO
                ENDIF
              ELSE
!                Interpolation of the anomaly of Ts-Ts*
                DO JROF=IST,IEND
                  PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MTRENU0)
     &             -ZGPP(JROF,MVXTSC)
     &             -ZDTSGDZ*(POROG(JROF)-ZGPP(JROF,MVXORO))
                ENDDO
              ENDIF
            ELSE
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=PFPTS0(JROF)
              ENDDO
            ENDIF
          ELSEIF (JFLD.EQ.MATSI) THEN
!           Interpolated surface temperature
            IF (NKORR2.EQ.1) THEN 
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MSOILB0)
              ENDDO
            ELSEIF (NKORR2.EQ.2) THEN
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MTRENU0)
              ENDDO
            ENDIF
          ELSEIF (JFLD.EQ.MAHS0) THEN
!           Relative surface moisture
            Z1SWSX=1./WSXI
            IF(NFPCLI.LE.2) THEN
              DO JROF=IST,IEND
                PFPBUF2(JROF,JFLD,IB2)=
     &                 0.5*(1.-COS(RPI*ZGPP(JROF,MWRENU0)*Z1SWSX))
              ENDDO
            ELSE
!              ISBA option
              LLHMT=.TRUE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZGPP(1,MVFZ0RLF),ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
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
!           Standard deviation of orography (times g) **2
            DO JROF=IST,IEND
              PFPBUF2(JROF,JFLD,IB2)=ZGPP(JROF,MVFGETRL)**2
            ENDDO
          ELSEIF (JFLD.EQ.MADOU) THEN
!           first component of real geographic vector 
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))  
!           where sigma = standard deviation of orography    
!                 gamma = Anisotropy coefficient of topography    
!                 alpha = Direction of the principal axis of the topography 
            DO JROF=IST,IEND
              PFPBUF2(JROF,JFLD,IB2)=
     &         ZGPP(JROF,MVFGETRL)*ZGPP(JROF,MVFGETRL)*
     &         (1.-ZGPP(JROF,MVFVRLAN))/(1.+ZGPP(JROF,MVFVRLAN))*
     &         (COS(ZGPP(JROF,MVFVRLDI))**2
     &         -SIN(ZGPP(JROF,MVFVRLDI))**2)
            ENDDO
          ELSEIF (JFLD.EQ.MADOV) THEN
!           Second component of real geographic vector 
!              (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))  
!           where sigma = standard deviation of orography     
!                 gamma = Anisotropy coefficient of topography    
!                 alpha = Direction of the principal axis of the topography
            DO JROF=IST,IEND
              PFPBUF2(JROF,JFLD,IB2)=
     &         ZGPP(JROF,MVFGETRL)*ZGPP(JROF,MVFGETRL)*
     &         (1.-ZGPP(JROF,MVFVRLAN))/(1.+ZGPP(JROF,MVFVRLAN))*
     &         (2.*SIN(ZGPP(JROF,MVFVRLDI))
     &            *COS(ZGPP(JROF,MVFVRLDI)))
            ENDDO
          ELSEIF (JFLD.EQ.MAACT) THEN
!           Module of real geographic vector
!              (sigma**2)*(1-gamma)/(1+gamma)
!           where sigma = standard deviation of orography
!                 gamma = Anisotropy coefficient of topography
            DO JROF=IST,IEND
              PFPBUF2(JROF,JFLD,IB2)=
     &         ZGPP(JROF,MVFGETRL)*ZGPP(JROF,MVFGETRL)*
     &         (1.-ZGPP(JROF,MVFVRLAN))/(1.+ZGPP(JROF,MVFVRLAN))
            ENDDO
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
     &              NSTAGFUB(IPCT)+(KSTGLO-1)*NFDCFU,LIOCFU,ISTM,IENDM,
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
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU(JROF,INFLEV+MFPLSL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCP ) THEN
!           Convective precipitations
            IF(LTFPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFPLCL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCLSS.AND.LNEIGE) THEN
!           Stratiform snow
            IF(LTFPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFPLSN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCSF.AND.LNEIGE) THEN
!           Convective snow
            IF(LTFPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFPLCN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCUSS) THEN
!           Turbulence on U
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MSTRTU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCVSS) THEN
!           Turbulence on V
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MSTRTV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCSSH) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU(JROF,MFCS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSLH) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU(JROF,MFCL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTSP) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MSPRES)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFNEBT)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCBLD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFDISH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSSR) THEN
!           Surface solar radiative flux
            IF(LTFR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFRSO)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSTR) THEN
!           Surface thermic radiative flux
            IF(LTFR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFRTH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTSR) THEN
!           Top solar radiative flux
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFRSO)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTTR) THEN
!           Top thermic radiative flux
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFRTH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MNEBCON)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCHCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MNEBHAU)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCMCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MNEBMOY)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCLCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MNEBBAS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCUGW) THEN
!           Gravity wave drag on U
            IF(LTSTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MSTRDU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCVGW) THEN
!           Gravity wave drag on V
            IF(LTSTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MSTRDV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFEVL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCS  ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFEVN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCLHE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFCLL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCLHS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFCLN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCC) THEN
!           Cloudiness from ARANEB
            IF(LTNEB)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFNEB-1)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCWS ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MWS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSNS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MSNS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCQTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MQTOT)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTO3.AND.LOZONE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MOZONT)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTME) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFTOPH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCICE) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MQICE)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCLI ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MQLI)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCVU) THEN
!           Convection on U
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU(JROF,INFLEV+MSTRCU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCCVV) THEN
!           Convection on V
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU(JROF,INFLEV+MSTRCV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNCCVQ) THEN
!           Convection on Q
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFDICQ)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCVS) THEN
!           Convection on Cp.T
            IF(LTSTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFDICS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTUQ) THEN
!           Turbulence on Q
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFDITQ)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTUS) THEN
!           Turbulence on Cp.T
            IF(LTSTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,INFLEV+MFDITS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSOC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFRSOC+1)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTHC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFRTHC+1)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSOP) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU  (JROF,MFRSOPS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTOP) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU  (JROF,MFRSOPT)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSOD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU  (JROF,MFRSODS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTHD) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU  (JROF,MFRTHDS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCFON) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFONTE)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCCHS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFCHSP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCEAS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFLWSP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCSRU) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MRUISS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCDRU) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MRUISP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCIRU.AND.LSOLV) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MRUISL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCETP.AND.LSOLV) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFEVV)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNCTP.AND.LSOLV ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZGFU (JROF,MFTR)
            ENDDO
          ELSE
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=0.
            ENDDO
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
     &              NSTAXFUB(IPCT)+(KSTGLO-1)*NFDXFU,LIOXFU,ISTM,IENDM,
     &              NPCKFXF,NEXPBXF,ZXFU)

!*       8.2 Initialize parity array and fill buffer

        DO JFLD=1,KFLDXFU

          IFLD=IFLD+1
          CL2FIELD=CNAMXDS(NFLDFPP(IFLD))
          IF     (CL2FIELD.EQ.CNXTCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXNEBT)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNX10U.AND.LHMTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXUCLS)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNX10V.AND.LHMTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXVCLS)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNX2T.AND.LHMTO ) THEN
!           Interpolation of T2m-Ts
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTCLS)
     &                                  -ZGPP (JROF,MTRENU0)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNX2SH.AND.LHMTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXQCLS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNX2RH.AND.LHMTO) THEN
!           Interpolation of HU2m-HUs rather than HU2m
            Z1SWSX=1./WSXI
            IF(NFPCLI.LE.2) THEN
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXRHCLS)-
     &             0.5*(1.-COS(RPI*ZGPP (JROF,MWRENU0)*Z1SWSX))
              ENDDO
            ELSE
!              ISBA option
              LLHMT=.TRUE.
              CLLOCK='ACSOL  '
              CALL ACSOL(IST,IEND,NPROMA,
     &         ZGPP(1,MVVARG),ZGPP(1,MVVD2),ZGPP(1,MVFZ0F),
     &         ZGPP(1,MVFZ0RLF),ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),
     &         ZGPP(1,MFSNNU0+2),ZGPP(1,MVVSAB),ZGPP(1,MFSNNU0),
     &         ZGPP(1,MTRENU0),ZGPP(1,MVFVEG),
     &         ZGPP(1,MQLINU0),ZGPP(1,MQLINU0+NCSS),ZGPP(1,MWRENU0),
     &         LLHMT,
     &         ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &         ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              DO JROF=IST,IEND
                PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXRHCLS)-
     &          0.5*(1.-COS(RPI*MIN(ZGPP(JROF,MWRENU0)/ZWFC(JROF),1.)))
              ENDDO
            ENDIF
          ELSEIF (CL2FIELD.EQ.CNXCCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXNBCON)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXHCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXNBHAU)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXMCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXNBMOY)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXLCC) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXNBBAS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXX2T.AND.LHMTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTX)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXN2T.AND.LHMTO) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXC  ) THEN
!           Cloudiness from ARANEB
            IF(LTXNEB)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU  (JROF,INFLEV+MXNEB-1)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXCVU) THEN
!           Convection on U
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXTRCU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXCVV) THEN
!           Convection on V
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXTRCV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXCVQ) THEN
!           Convection on Q
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXDICQ)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXCVS) THEN
!           Convection on Cp.T
            IF(LTXTRC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU  (JROF,INFLEV+MXDICS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXTUU) THEN
!           Turbulence on U
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXTRTU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTUV) THEN
!           Turbulence on V
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXTRTV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTUQ) THEN
!           Turbulence on Q
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXDITQ)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXTUS) THEN
!           Turbulence on Cp.T
            IF(LTXTRT)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXDITS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXGDU) THEN
!           Gravity wave drag on U
            IF(LTXTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXTRDU)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXGDV) THEN
!           Gravity wave drag on V
            IF(LTXTRD)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU(JROF,INFLEV+MXTRDV)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXLSP) THEN
!           Stratiform precipitations
            IF(LTXPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXPLSL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXCP ) THEN
!           Convective precipitations
            IF(LTXPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXPLCL)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXLSS.AND.LNEIGE) THEN
!           Stratiform snow
            IF(LTXPLS)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXPLSN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXCSF.AND.LNEIGE) THEN
!           Convective snow
            IF(LTXPLC)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=0
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV+MXPLCN)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXSSR) THEN
!           Surface solar radiative flux
            IF(LTXR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,INFLEV-1+MXRSO)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXSTR) THEN
!           Surface thermic radiative flux
            IF(LTXR)THEN
              INFLEV=NFLEVG
            ELSE
              INFLEV=1
            ENDIF
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU  (JROF,INFLEV-1+MXRTH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXTSR) THEN
!           Top solar radiative flux
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU  (JROF,MXRSO)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXTTR) THEN
!           Top thermic radiative flux
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU  (JROF,MXRTH)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXUBL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXUB)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXVBL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXVB)*PGM(JROF)
            ENDDO
            PARFP1(IFLD)=-1.
          ELSEIF (CL2FIELD.EQ.CNXTBL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTB)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXQBL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXQB)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXGBL) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXPHIFB)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXST ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXDT ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXTP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXSW ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXWS)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXDW ) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXWP)
            ENDDO
          ELSEIF (CL2FIELD.EQ.CNXSNS) THEN
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=ZXFU (JROF,MXSNS)
            ENDDO
          ELSE
            DO JROF=IST,IEND
              PFPBUF1(JROF,IFLD,IB1)=0.
            ENDDO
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
        IF (CDCONF.NE.'A'.AND.NFPVT0.GT.0)
     &   CALL EXTMERB(IGL1,IGL2,NPROMA,NFPVT0,NDGSAG,NDGENG,NSTABUF,
     &   NLOENG,PFPBUF2(1,1,IB2))

        IF(NDGSUR.GT.0) THEN

          DO JGL=IGL1,IGL2

            CALL INIPEX(JGL,LRPOLE,NDGLG,NDGSUR,IX,IY)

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

            IF(IX.NE.-999.AND.CDCONF.NE.'A'.AND.NFPVT0.GT.0) THEN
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
