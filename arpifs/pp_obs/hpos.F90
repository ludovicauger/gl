SUBROUTINE HPOS(CDCONF,KNUMB,KSTGLO,PRCORI,PGM,POROG,PARFP1,PFPBUF1)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSFSU  ,JPOSVX2
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT ,NFPGT0B  ,NFPAUXB
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMDPHY  , ONLY : NGP      ,NCSS     ,NVXTR2
USE YOMGPPB  , ONLY : GPPBUF
USE PTRGP0   , ONLY : MSOILB0  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MCANRI0  , &
          & MTRENU0  ,MWRENU0  ,MWAVES0  ,MTILINU0 ,MASNU0   ,MRSNU0   , &
          & MTSNU0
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
            &MVFTVH   ,MVDTCW   ,MVVALS   ,MVVALV   ,MVDBLH   ,&
            &MVDSUND  ,MVDTTRC  ,MVDTSRC  ,MVDSTRC  ,MVDSSRC  ,&
            &MVDSPAR  ,MVDSUVB  ,MVDCAPE  ,&
            &MVDES    ,MVDSMLT  ,MVD10FG  ,MVDLSPF
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LHMTO    ,LOZONE   ,LSOLV, LFGEL
USE YOEPHY   , ONLY : LEPHYS
USE YOMCFU   , ONLY : NFDCFU   ,LTSTRD   ,LTSTRC   ,LTSTRT   ,&
           & LTFPLC   ,LTFPLS   ,LTFR
USE YOMGFUB  , ONLY : GFUBUF
USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,&
            &MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,&
            &MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,&
            &MFRSO    ,MFRSOLU  ,MFRTH    ,MWS      ,MSNS     ,&
            &MQTOT    ,MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,&
            &MFCS     ,MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,&
            &MFRSOC0  ,MFRTHC0  ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,&
            &MFRTHDS  ,MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,&
            &MFONTE   ,MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,&
            &MRUISL   ,MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,&
            &MFRSOC1  ,MFRTHC1  ,MNEBMOY  ,MNEBBAS  ,MFDUTP
USE YOMXFU   , ONLY : NFDXFU   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,LTXR
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,&
            &MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,&
            &MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,&
            &MXRSO    ,MXRTH    ,MXNEBT   ,MXUCLS   ,&
            &MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXTN     ,&
            &MXCAPE   ,MXMOCON  ,MXCLPH   ,MXUGST   ,MXVGST   ,&
            &MXHUX    ,MXHUN    ,&
            &MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_SP   ,TFP_ABS  ,GFP_PHYDS,GFP_LSM  , &
          & GFP_GFIS ,GFP_ST   ,GFP_DST  ,GFP_RDST ,GFP_SSW  ,GFP_ISTL3, &
          & GFP_DSW  ,GFP_CSSW ,GFP_CDSW ,GFP_SD   ,GFP_SR   ,GFP_ISTL2, &
          & GFP_AL   ,GFP_EMIS ,GFP_SDOG ,GFP_VEG  ,GFP_ACOT ,GFP_ISTL1, &
          & GFP_DPAT ,GFP_STL1 ,GFP_STL2 ,GFP_STL3 ,GFP_STL4 ,GFP_SST  , &
          & GFP_SWL1 ,GFP_SWL2 ,GFP_SWL3 ,GFP_SWL4 ,GFP_ISOR ,GFP_CI   , &
          & GFP_ANOR ,GFP_SLOR ,GFP_LSRH ,GFP_SRC  ,GFP_TTRC ,GFP_ISTL4, &
          & GFP_SKT  ,GFP_LSP  ,GFP_CP   ,GFP_SF   ,GFP_BLD  ,GFP_RSN  , &
          & GFP_SSHF ,GFP_SLHF ,GFP_MSLD ,GFP_TCC  ,GFP_10U  ,GFP_ASN  , &
          & GFP_10V  ,GFP_2T   ,GFP_2D   ,GFP_SSR  ,GFP_STR  ,GFP_TSN  , &
          & GFP_TSR  ,GFP_TTR  ,GFP_EWSS ,GFP_NSSS ,GFP_E    ,GFP_TCWV , &
          & GFP_CCC  ,GFP_LCC  ,GFP_MCC  ,GFP_HCC  ,GFP_LGWS ,GFP_CVL  , &
          & GFP_MGWS ,GFP_GWD  ,GFP_MX2T ,GFP_MN2T ,GFP_RO   ,GFP_SSRC , &
          & GFP_ALB  ,GFP_IEWSS,GFP_INSSS,GFP_ISSHF,GFP_IE   ,GFP_CSMR , &
          & GFP_CSF  ,GFP_LSF  ,GFP_Z0F  ,GFP_LZ0H ,GFP_TCW  ,GFP_FDSW , &
          & GFP_PSRHU,GFP_PADOU,GFP_PADOV,GFP_PCAAG,GFP_PCAPG,GFP_FSSW , &
          & GFP_FSU  ,GFP_SSRD ,GFP_STRD ,GFP_TCO3 ,GFP_CHAR ,GFP_IVEG , &
          & GFP_CLSP ,GFP_CCP  ,GFP_CDUTP,GFP_SMLT ,GFP_TSRC ,GFP_RSMIN, &
          & GFP_CLSS ,GFP_CCSF ,GFP_CUSS ,GFP_CVSS ,GFP_CSSH ,GFP_ARG  , &
          & GFP_CSLH ,GFP_CTSP ,GFP_CTCC ,GFP_CBLD ,GFP_CSSR ,GFP_SAB  , &
          & GFP_CSTR ,GFP_CTSR ,GFP_CTTR ,GFP_CCCC ,GFP_CHCC ,GFP_D2   , &
          & GFP_CMCC ,GFP_CLCC ,GFP_CUGW ,GFP_CVGW ,GFP_CE   ,GFP_LAI  , &
          & GFP_CS   ,GFP_CLHE ,GFP_CLHS ,GFP_CWS  ,GFP_SUND ,GFP_HV   , &
          & GFP_CSNS ,GFP_CQTO ,GFP_CTO3 ,GFP_CTME ,GFP_CICE ,GFP_Z0H  , &
          & GFP_CLI  ,GFP_CCVU ,GFP_CCVV ,GFP_CCVQ ,GFP_CCVS ,GFP_IC   , &
          & GFP_CTUQ ,GFP_CTUS ,GFP_CSOC ,GFP_CTHC ,GFP_CSOP ,GFP_ALSN , &
          & GFP_CTOP ,GFP_CSOD ,GFP_CTHD ,GFP_CFON ,GFP_CCHS ,GFP_ALV  , &
          & GFP_CEAS ,GFP_CSRU ,GFP_CDRU ,GFP_CIRU ,GFP_CETP ,GFP_ALS  , &
          & GFP_CTSOC,GFP_CTTHC,GFP_LSPF ,GFP_ES   ,GFP_BLH  ,GFP_SNDE , &
          & GFP_CTP  ,GFP_XTCC ,GFP_X10U ,GFP_X10V ,GFP_X2T  ,GFP_BSR  , &
          & GFP_X2SH ,GFP_X2RH ,GFP_XCCC ,GFP_XHCC ,GFP_XMCC ,GFP_BAAL , &
          & GFP_XLCC ,GFP_XX2T ,GFP_XN2T ,GFP_XCVU ,GFP_TVH  ,GFP_CVH  , &
          & GFP_XCVV ,GFP_XCVQ ,GFP_XCVS ,GFP_XTUU ,GFP_XTUV ,GFP_STRC , &
          & GFP_XTUQ ,GFP_XTUS ,GFP_XGDU ,GFP_XGDV ,GFP_XLSP ,GFP_10FG , &
          & GFP_XCP  ,GFP_XLSS ,GFP_XCSF ,GFP_XSSR ,GFP_XSTR ,GFP_XTTR , &
          & GFP_X10FF,GFP_XCAPE,GFP_XMOCO,GFP_XCLPH,GFP_XGUST,GFP_XTSR , &
          & GFP_XUGST,GFP_XVGST,GFP_XX2HU,GFP_XN2HU,GFP_TVL  ,GFP_IDZ0 , &
          & GFP_ITZ0 ,GFP_INCTX,GFP_INCTN,GFP_INCHX,GFP_INCHN,GFP_VX2  , &
          & GFP_SFIS ,GFP_SPAR ,GFP_SUVB ,GFP_CAPE
USE YOMFPC   , ONLY : NFPCLI   ,LFPLOSP  ,WSXI     ,WDXI     ,RFPCORR  , &
          & RFPCSAB  ,RFPCD2
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN 
USE YOMCST   , ONLY : RPI      ,RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMPHY1  , ONLY : GCONV    ,RD1
USE PTRFPB2  , ONLY : MFPVT0
USE PTRFP4   , ONLY : YRQGFP
USE YOMOMPDIST , ONLY : GPP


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
!          KNUMB  : number of elements of arrays for which computations
!                   are performed (used in message passing version)
!          KSTGLO : global offset (used in message passing version)
!          PRCORI : Coriolis parameter
!          PGM    : mapping factor
!          POROG  : orography.

!         OUTPUT:
!          PARFP1 : parity for interpolation buffer PFPBUF1.
!                   1=scalar; -1=vector.
!          PFPBUF1: interpolation buffer containing the fields to interpolate

!        IMPLICIT ARGUMENTS
!        --------------------
!        se #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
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
!        Modified : 00-10-25 by D. Giard (als,alv)
!    R. El Khatib : 00-07-24 debug Tx - Tn
!    R. El Khatib : 00-07-28 Buffer 2 only if fields exists inside
!    R. El Khatib : 00-08-07 conf 'G' for auxilary surface fields
!    R. El Khatib : 01-04-03 Derived type  - cleanings
!    R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    D.Dent       : 02-05-15 Improve handling of 2D extra fields
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!    JJMorcrette  : 021104   PAR, UV-B, CAPE
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KNUMB,KSTGLO
REAL_B,INTENT(IN) :: PRCORI(KNUMB), PGM(KNUMB), POROG(KNUMB)
REAL_B,INTENT(OUT) :: PARFP1(NFPBFIN)
REAL_B,INTENT(OUT) :: PFPBUF1(NPROMA,NFPBFIN)

!     LOCAL:
CHARACTER*7 CLLOCK
REAL_B, ALLOCATABLE :: ZAUX(:,:)
REAL_B :: ZGPP(NPROMA,NGP)
REAL_B :: ZGFU(NPROMA,NFDCFU)
REAL_B :: ZXFU(NPROMA,NFDXFU)
REAL_B :: ZDIF(NPROMA)
REAL_B :: ZWFC(NPROMA),ZWPMX(NPROMA),ZWSAT(NPROMA),ZWSMX(NPROMA),ZWWILT(NPROMA)
REAL_B :: ZDUMM(NPROMA)
REAL_B :: ZGM2(NPROMA)
REAL_B :: ZRCORI(NPROMA), ZGM(NPROMA), ZOROG(NPROMA)

!     LOCAL INTEGER SCALARS

INTEGER_M :: INC, I0, IORDER, IG0, IGX, IFLD, IPCT, IST, IEND, IJ
INTEGER_M :: INFLEV, IVARSU, IEXTR2
INTEGER_M :: IBL, J, JVAR, JFLD, JROF, JL, IC, JI, IANO

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCONV, LLHMT, LLU, LLV

!     LOCAL REAL SCALARS
REAL_B :: Z1SWDX, Z1SWSX, ZDIFMAX, ZDTSGDZ



!     Interface for using sc2rdg and sc2wrg

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     IPCT    : model packet pointer
!     IST     : first adress in post-processing buffers to read
!     IEND    : last  adress in post-processing buffers to read
!     ZAUX    : unfitted fields array
!     ------------------------------------------------------------------

!*       1. PRELIMINARY INITIALISATIONS.
!           ----------------------------


IBL=(KSTGLO-1)/NPROMA+1
IPCT=1

IST=1
IEND=KNUMB

ZRCORI(1:KNUMB)=PRCORI(1:KNUMB)
ZGM   (1:KNUMB)=PGM   (1:KNUMB)
ZOROG (1:KNUMB)=POROG (1:KNUMB)

!     ------------------------------------------------------------------

!*       3. DYNAMICS
!           --------

IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN

  IF (.NOT.ALLOCATED(GPP)) CALL ABOR1('HPOS : GPP NOT ALLOCATED')
  IF (NFPGT0B /= SIZE(GPP,2)) CALL ABOR1('HPOS : GPP WRONG SECOND DIMENSION')

  IF (NFPAUXB > 0) THEN
    ALLOCATE(ZAUX(NPROMA,NFPAUXB))
    CALL SC2RDG(GAUXBUF,IPCT,KSTGLO,IST,IEND,ZAUX)
  ENDIF

  DO JI=IST,IEND
    ZGM2(JI)=ZGM(JI)**2
  ENDDO

  IG0=1
  IGX=NFPGT0B+1
  DO J=1, NFPOSDYN
    IJ=NFPTRDYN(J)
    INC=0
    DO  JL=1, QFPTYPE%ILEV(IJ)
      INC=INC+QFPTYPE%ISPD(JL,IJ)
    ENDDO
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
!     Spectrally fitted data
      I0=QFPTYPE%IGT1(IJ,0)
      IFLD=IG0
      DO JI=IST,IEND
        PFPBUF1(JI,IFLD:IFLD+INC-1)=GPP(JI,I0:I0+INC-1,IBL)
      ENDDO
      IG0=IG0+INC
    ELSE
!     Non-spectrally fitted data
      I0=QFPTYPE%IGPX(IJ)
      IFLD=IGX
      DO JI=IST,IEND
        PFPBUF1(JI,IFLD:IFLD+INC-1)=ZAUX(JI,I0:I0+INC-1)
      ENDDO
      IGX=IGX+INC
    ENDIF
!   Tensors aspects : 
    IORDER=ABS(TFP_DYNDS(IJ)%IORDR)
    IF (IORDER == 1) THEN
      PARFP1(IFLD:IFLD+INC-1)=-_ONE_
    ELSE
      PARFP1(IFLD:IFLD+INC-1)=+_ONE_
    ENDIF
    IF (LFPOSHOR .AND. IORDER > 0) THEN
      SELECT CASE (IORDER)
        CASE (1) 
!         Vectors => multiply by map factor if actual horizontal interpolations
          DO JFLD=IFLD,IFLD+INC-1
            DO JI=IST,IEND
              PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)*ZGM(JI)
            ENDDO
          ENDDO
        CASE (2)
!         2nd order derivatives => multiply by square map factor 
!         if actual horizontal interpolations
          DO JFLD=IFLD,IFLD+INC-1
            DO JI=IST,IEND
              PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)*ZGM2(JI)
            ENDDO
          ENDDO
        CASE (3:)
          DO JFLD=IFLD,IFLD+INC-1
            DO JI=IST,IEND
              PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)*ZGM(JI)**IORDER
            ENDDO
          ENDDO
      END SELECT
    ENDIF 
!   Particular cases :
    IF (IJ==TFP_ABS%ICOD .AND. LFPOSHOR) THEN
!     Absolute vorticity => add Coriolis parameter
      DO JFLD=IFLD,IFLD+INC-1
        DO JI=IST,IEND
          PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)+ZRCORI(JI)
        ENDDO
      ENDDO
    ELSEIF (IJ==TFP_ABS%ICOD .AND. .NOT.LFPOSHOR) THEN
!     (Reduced) Absolute vorticity => add (Reduced) Coriolis parameter
      DO JFLD=IFLD,IFLD+INC-1
        DO JI=IST,IEND
          PFPBUF1(JI,JFLD)=PFPBUF1(JI,JFLD)+ZRCORI(JI)/ZGM2(JI)
        ENDDO
      ENDDO
    ELSEIF (IJ==TFP_SP%ICOD .AND. LFPOSHOR .AND.(.NOT.LFPLOSP) ) THEN
!     Ps => Ln(Ps)
      DO JFLD=IFLD,IFLD+INC-1
        DO JI=IST,IEND
          PFPBUF1(JI,JFLD)=LOG(PFPBUF1(JI,JFLD))
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF (NFPAUXB > 0) DEALLOCATE(ZAUX)

ENDIF

!     ------------------------------------------------------------------

!*       5. COPY PHYSICAL FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------------------------

ZDTSGDZ=RDTDZ1/RG

IF (NGP > 0) THEN

!*       5.1 Read model fields.

  CALL SC2RDG(GPPBUF,IPCT,KSTGLO,IST,IEND,ZGPP)

  IF (NFPCLI >= 2) THEN
    DO JI=IST,IEND
      ZDIF(JI)=ABS(ZOROG(JI)-ZGPP (JI,MVXORO))
    ENDDO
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
    DO JI=IST,IEND
      ZDIF(JI)=ABS(ZGPP(JI,MVVSAB)-ZGPP(JI,MVXSAB))
    ENDDO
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
    DO JI=IST,IEND
      ZDIF(JI)=ABS(ZGPP(JI,MVVD2)-ZGPP (JI,MVXD2))
    ENDDO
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

IF (CDCONF == 'P'.AND. NFDCFU > 0) THEN
  CALL SC2RDG(GFUBUF,IPCT,KSTGLO,IST,IEND,ZGFU)
ENDIF


IF (CDCONF == 'P' .OR. CDCONF == 'G') THEN

  IF (NFDXFU > 0) THEN
    CALL SC2RDG(XFUBUF,IPCT,KSTGLO,IST,IEND,ZXFU)
  ENDIF

!*       5.2 Initialize parity array and fill buffer.

  ZDUMM(:)=_ONE_
  IEXTR2=0

  DO JFLD=1,NFPBFOUT

    IFLD=JFLD
    IF (CDCONF == 'P') THEN
      IC=YRQGFP%ICOD(IFLD)
    ELSE
      IC=MFPVT0(JFLD)
    ENDIF

    IF (LFPOSHOR) THEN
      IANO=GFP_PHYDS(IC)%IANO
    ELSE
!     No interpolation => only buffers transfers
      IANO=0
    ENDIF

    IVARSU=0
    DO JVAR=1,JPOSFSU
      IF (IC == GFP_FSU(JVAR)%ICOD) THEN
        IVARSU=JVAR
        EXIT
      ENDIF
    ENDDO

    DO JVAR=1,JPOSVX2
      IF (IC == GFP_VX2(JVAR)%ICOD) THEN
        IEXTR2=IEXTR2+1
      ENDIF
    ENDDO 

    IF     (IC == GFP_LSM%ICOD) THEN
!     Land-sea mask
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFITM)
    ELSEIF (IC == GFP_RDST%ICOD) THEN
!     Interpolated surface temperature
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTRENU0)
    ELSEIF (IC == GFP_ST%ICOD) THEN
!     Surface temperature
      IF (IANO == 0 .OR. NFPCLI <= 1) THEN
!       Interpolation of Ts
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTRENU0)
      ELSE
!       Interpolation of the anomaly Ts-Ts*
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MTRENU0)-ZGPP(JI,MVXTSC) &
           & -ZDTSGDZ*(ZOROG(JI)-ZGPP(JI,MVXORO))
        ENDDO
      ENDIF

!        ECMWF extra fields (CNSKT to CNDPAT).

    ELSEIF (IC == GFP_SKT%ICOD) THEN
!           Interpolation of skin temp.
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTRENU0)
    ELSEIF (IC == GFP_STL1%ICOD) THEN
!           Interpolation of TsLev1
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MSOILB0)
    ELSEIF (IC == GFP_STL2%ICOD) THEN
!           Interpolation of TsLev2
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MSOILB0+1)
    ELSEIF (IC == GFP_STL3%ICOD ) THEN
!           Interpolation of TsLev3
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MSOILB0+2)
    ELSEIF (IC == GFP_STL4%ICOD ) THEN
!           Interpolation of TsLev4
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MSOILB0+3)
    ELSEIF (IC == GFP_SRC%ICOD ) THEN
!           Interpolation of SRC
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0)
    ELSEIF (IC == GFP_SWL1%ICOD ) THEN
!           Interpolation of SWLev1
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0)
    ELSEIF (IC == GFP_SWL2%ICOD ) THEN
!           Interpolation of SWLev2
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0+1)
    ELSEIF (IC == GFP_SWL3%ICOD ) THEN
!           Interpolation of SWLev3
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0+2)
    ELSEIF (IC == GFP_SWL4%ICOD ) THEN
!           Interpolation of SWLev4
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0+3)
    ELSEIF (IC == GFP_ISTL1%ICOD ) THEN
!              Interpolation of ISTLev1
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTILINU0)
    ELSEIF (IC == GFP_ISTL2%ICOD ) THEN
!              Interpolation of ISTLev2
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTILINU0+1)
    ELSEIF (IC == GFP_ISTL3%ICOD ) THEN
!              Interpolation of ISTLev3
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTILINU0+2)
    ELSEIF (IC == GFP_ISTL4%ICOD ) THEN
!              Interpolation of ISTLev4
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTILINU0+3)
    ELSEIF (IC == GFP_CI%ICOD ) THEN
!              Interpolation of ice cover.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFCI)
    ELSEIF (IC == GFP_CVL%ICOD ) THEN
!              Interpolation of CVL.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFCVL)
    ELSEIF (IC == GFP_CVH%ICOD ) THEN
!              Interpolation of CVH.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFCVH)
    ELSEIF (IC == GFP_TVL%ICOD ) THEN
!              Interpolation of TVL.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFTVL)
    ELSEIF (IC == GFP_TVH%ICOD ) THEN
!              Interpolation of TVH.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFTVH)
    ELSEIF (IC == GFP_TSN%ICOD ) THEN
!              Interpolation of snow temperature.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MTSNU0)
    ELSEIF (IC == GFP_ASN%ICOD ) THEN
!              Interpolation of snow albedo.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MASNU0)
    ELSEIF (IC == GFP_RSN%ICOD ) THEN
!              Interpolation of snow density.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MRSNU0)
    ELSEIF (IC == GFP_SST%ICOD ) THEN
!              Interpolation of sea surface temperature.                                
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFSST)
    ELSEIF (IC == GFP_DST%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Tp
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MTSLNU0)
        ENDDO
      ELSEIF (NFPCLI <= 1) THEN
!       Interpolation of Tp-Ts
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MTSLNU0)-ZGPP(JI,MTRENU0)
        ENDDO
      ELSE
!       Interpolation of Tp-Tp*
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MTSLNU0)-ZGPP(JI,MVXTPC) &
           & -ZDTSGDZ*(ZOROG(JI)-ZGPP(JI,MVXORO))
        ENDDO 
      ENDIF
    ELSEIF (IC == GFP_SSW%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Ws
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MWRENU0)
        ENDDO
      ELSE
!       Compute Wsmax 
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CLLOCK='ACSOLW '
          CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),          &
         &   ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         &   ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        ELSE
          ZWSMX(IST:IEND)=WSXI
        ENDIF
        IF (NFPCLI <= 1) THEN
!         Interpolation of relative value Ws/Wsmax
          PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0)/ZWSMX(IST:IEND)
        ELSE
!         Interpolation of the anomaly of Ws/Wsmax 
          PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0)/ZWSMX(IST:IEND) &
         & -ZGPP(IST:IEND,MVXPWS)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_DSW%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Wd
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=ZGPP(JI,MQLINU0)
        ENDDO
      ELSE
!       Compute Wdmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CLLOCK='ACSOLW '
          CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),          &
         &   ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         &   ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        ELSE
          ZWPMX(IST:IEND)=WDXI
        ENDIF
        IF (NFPCLI <= 1) THEN
!         Interpolation of relative value Wd/Wdmax
          PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0)/ZWPMX(IST:IEND)
        ELSE
!         Interpolation of the anomaly of Wd/Wdmax
          PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0)/ZWPMX(IST:IEND) &
           & -ZGPP(IST:IEND,MVXPWP)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_FSSW%ICOD) THEN
      IF (.NOT.LFGEL) THEN
        PFPBUF1(IST:IEND,IFLD)=_ZERO_  
      ELSEIF (IANO == 0) THEN
!       Interpolation of Wsf
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0+2)
      ELSE
!       Interpolation of Wsf/Wsmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CLLOCK='ACSOLW '
          CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),          &
         &   ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         &   ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        ELSE
          ZWSMX(IST:IEND)=WSXI
        ENDIF
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0+2)/ZWSMX(IST:IEND)
      ENDIF
    ELSEIF (IC == GFP_FDSW%ICOD) THEN
      IF (.NOT.LFGEL) THEN
        PFPBUF1(IST:IEND,IFLD)=_ZERO_
      ELSEIF (IANO == 0) THEN
!       Interpolation of Wdf
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0+NCSS)
      ELSE
!       Interpolation of Wdf/Wdmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CLLOCK='ACSOLW '
          CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),          &
         &   ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         &   ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        ELSE
          ZWPMX(IST:IEND)=WDXI
        ENDIF
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MQLINU0+NCSS)/ZWPMX(IST:IEND)
      ENDIF
    ELSEIF (IC == GFP_CSSW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVXWSC)
    ELSEIF (IC == GFP_CDSW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVPTPC)
    ELSEIF (IC == GFP_SD%ICOD) THEN
      IF (IANO == 0 .OR. NFPCLI <= 1) THEN
!       Interpolation of absolute snow depth
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MFSNNU0)
      ELSE
!       Interpolation of snow depth anomaly
        PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MFSNNU0)-ZGPP(IST:IEND,MVXSNO)
      ENDIF
    ELSEIF (IC == GFP_SR%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFZ0F)
    ELSEIF (IC == GFP_IDZ0%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFZ0F)
    ELSEIF (IC == GFP_ITZ0%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVZ0H)
    ELSEIF (IC == GFP_Z0H%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVZ0H)
    ELSEIF (IC == GFP_AL%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFALBF)
    ELSEIF (IC == GFP_EMIS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFEMISF)
    ELSEIF (IC == GFP_SDOG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFGETRL)
    ELSEIF (IC == GFP_VEG%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFVEG)
    ELSEIF (IC == GFP_ISOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFVRLAN)
    ELSEIF (IC == GFP_ANOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFVRLDI)
    ELSEIF (IC == GFP_SLOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFSIG)
    ELSEIF (IC == GFP_LSRH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFLZ0H)
    ELSEIF (IC == GFP_GFIS%ICOD .OR. IC == GFP_SFIS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZOROG(IST:IEND)
    ELSEIF (IC == GFP_ACOT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFVRLAN)
    ELSEIF (IC == GFP_DPAT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFVRLDI)
    ELSEIF (IC == GFP_IVEG%ICOD)  THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVIVEG)
    ELSEIF (IC == GFP_RSMIN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVRSMIN)
    ELSEIF (IC == GFP_ARG%ICOD)   THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVARG)
    ELSEIF (IC == GFP_SAB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVSAB)
    ELSEIF (IC == GFP_D2%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVD2)
    ELSEIF (IC == GFP_LAI%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVLAI)
    ELSEIF (IC == GFP_HV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVHV)
    ELSEIF (IC == GFP_ALS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVALS)
    ELSEIF (IC == GFP_ALV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVVALV)
    ELSEIF (IC == GFP_IC%ICOD)  THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWRENU0+1)
    ELSEIF (IC == GFP_ALSN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MFSNNU0+1)
    ELSEIF (IC == GFP_SNDE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MFSNNU0+2)
    ELSEIF (IC == GFP_BSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFZ0RLF)
    ELSEIF (IC == GFP_BAAL%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVFALBSF)
    ELSEIF (IC == GFP_PADOU%ICOD) THEN
!     first component of vector
!        (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!     where sigma = standard deviation of orography
!           gamma = Anisotropy coefficient of topography
!           alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,ZGPP(1,MVFVRLAN), &
       & ZGPP(1,MVFVRLDI),PFPBUF1(1,JFLD),ZDUMM,ZGPP(1,MVFGETRL))
      IF (LFPOSHOR) THEN
!       Simulate a "reduced" field :
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)/ZGM(JI)
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_PADOV%ICOD) THEN
!     Second component of vector
!        (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!     where sigma = standard deviation of orography
!           gamma = Anisotropy coefficient of topography
!           alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.FALSE.
      LLV=.TRUE.
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,ZGPP(1,MVFVRLAN), &
       & ZGPP(1,MVFVRLDI),ZDUMM,PFPBUF1(1,JFLD),ZGPP(1,MVFGETRL))
      IF (LFPOSHOR) THEN
!       Simulate a "reduced" field :
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)/ZGM(JI)
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_PSRHU%ICOD) THEN
!     Relative surface moisture
      IF (NFPCLI <= 2) THEN
        Z1SWSX=_ONE_/WSXI
        PFPBUF1(IST:IEND,JFLD)=_HALF_* &
         & (_ONE_-COS(RPI*ZGPP(IST:IEND,MWRENU0)*Z1SWSX))
      ELSE
!       ISBA option
        LLHMT=.TRUE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2), &
         & ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         & ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=IST,IEND
          Z1SWSX=_ONE_/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,JFLD)=_HALF_* &
           & (_ONE_-COS(RPI*MIN(ZGPP(JROF,MWRENU0)*Z1SWSX,_ONE_)))
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_PCAPG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MCANRI0)
    ELSEIF (IC == GFP_PCAAG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MCANRI0+1)

!        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).

    ELSEIF (IC == GFP_LSP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLSP)
    ELSEIF (IC == GFP_CP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDCP)
    ELSEIF (IC == GFP_SF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSF)
    ELSEIF (IC == GFP_BLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDBLD)
    ELSEIF (IC == GFP_SSHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSSHF)
    ELSEIF (IC == GFP_SLHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSLHF)
    ELSEIF (IC == GFP_MSLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDMSL)
    ELSEIF (IC == GFP_TCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTCC)
    ELSEIF (IC == GFP_10U%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVD10U)
    ELSEIF (IC == GFP_10V%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVD10V)
    ELSEIF (IC == GFP_2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVD2T)
    ELSEIF (IC == GFP_2D%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVD2D)
    ELSEIF (IC == GFP_SSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSSR)
    ELSEIF (IC == GFP_STR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSTR)
    ELSEIF (IC == GFP_TSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTSR)
    ELSEIF (IC == GFP_TTR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTTR)
    ELSEIF (IC == GFP_EWSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDEWSS)
    ELSEIF (IC == GFP_NSSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDNSSS)
    ELSEIF (IC == GFP_E%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDE)
    ELSEIF (IC == GFP_CCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDCCC)
    ELSEIF (IC == GFP_LCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLCC)
    ELSEIF (IC == GFP_MCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDMCC)
    ELSEIF (IC == GFP_HCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDHCC)
    ELSEIF (IC == GFP_LGWS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLGWS)
    ELSEIF (IC == GFP_MGWS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDMGWS)
    ELSEIF (IC == GFP_GWD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDGWD)
    ELSEIF (IC == GFP_MX2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDMX2T)
    ELSEIF (IC == GFP_MN2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDMN2T)
    ELSEIF (IC == GFP_RO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDRO)
    ELSEIF (IC == GFP_ALB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDALB)
    ELSEIF (IC == GFP_IEWSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDIEWSS)
    ELSEIF (IC == GFP_INSSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDINSSS)
    ELSEIF (IC == GFP_ISSHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDISSHF)
    ELSEIF (IC == GFP_IE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDIE)
    ELSEIF (IC == GFP_CSF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDCSF)
    ELSEIF (IC == GFP_LSF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLSSF)
    ELSEIF (IC == GFP_Z0F%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDZ0F)
    ELSEIF (IC == GFP_LZ0H%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLZ0H)
    ELSEIF (IC == GFP_TCW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTCW)
    ELSEIF (IC == GFP_TCWV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTCWV)
    ELSEIF (IC == GFP_SSRD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSSRD)
    ELSEIF (IC == GFP_STRD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSTRD)
    ELSEIF (IC == GFP_BLH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDBLH)
    ELSEIF (IC == GFP_SUND%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSUND)
    ELSEIF (IC == GFP_TSRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTSRC)
    ELSEIF (IC == GFP_TTRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTTRC)
    ELSEIF (IC == GFP_SSRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSSRC)
    ELSEIF (IC == GFP_STRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSTRC)
    ELSEIF (IC == GFP_ES%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDES)
    ELSEIF (IC == GFP_SMLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSMLT)
    ELSEIF (IC == GFP_10FG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVD10FG)
    ELSEIF (IC == GFP_LSPF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDLSPF)
    ELSEIF (IC == GFP_TCO3%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDTCO3)
    ELSEIF (IC == GFP_CHAR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MWAVES0)
    ELSEIF (IC == GFP_SPAR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSPAR)
    ELSEIF (IC == GFP_SUVB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDSUVB)
    ELSEIF (IC == GFP_CAPE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVDCAPE)
    ELSEIF (IVARSU > 0) THEN
!     Compute here !
      PFPBUF1(IST:IEND,IFLD)=_ZERO_
    ELSEIF (IEXTR2 > 0) THEN
!     Additional extra physics fields
      PFPBUF1(IST:IEND,IFLD)=ZGPP(IST:IEND,MVEXTR2+IEXTR2-1)
    ELSEIF (IC == GFP_CLSP%ICOD) THEN
!           Stratiform precipitations
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLSL)
    ELSEIF (IC == GFP_CCP%ICOD ) THEN
!           Convective precipitations
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLCL)
    ELSEIF (IC == GFP_CLSS%ICOD.AND.LNEIGE) THEN
!           Stratiform snow
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLSN)
    ELSEIF (IC == GFP_CCSF%ICOD.AND.LNEIGE) THEN
!           Convective snow
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLCN)
    ELSEIF (IC == GFP_CUSS%ICOD) THEN
!           Turbulence on U
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRTU)
    ELSEIF (IC == GFP_CVSS%ICOD) THEN
!           Turbulence on V
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRTV)
    ELSEIF (IC == GFP_CSSH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCS)
    ELSEIF (IC == GFP_CSMR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSOLU)
    ELSEIF (IC == GFP_CSLH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCL)
    ELSEIF (IC == GFP_CTSP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MSPRES)
    ELSEIF (IC == GFP_CTCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFNEBT)
    ELSEIF (IC == GFP_CBLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFDISH)
    ELSEIF (IC == GFP_CSSR%ICOD) THEN
!           Surface solar radiative flux
      IF(LTFR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFRSO)
    ELSEIF (IC == GFP_CSTR%ICOD) THEN
!           Surface thermic radiative flux
      IF(LTFR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFRTH)
    ELSEIF (IC == GFP_CTSR%ICOD) THEN
!           Top solar radiative flux
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSO)
    ELSEIF (IC == GFP_CTTR%ICOD) THEN
!           Top thermic radiative flux
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRTH)
    ELSEIF (IC == GFP_CCCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MNEBCON)
    ELSEIF (IC == GFP_CHCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MNEBHAU)
    ELSEIF (IC == GFP_CMCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MNEBMOY)
    ELSEIF (IC == GFP_CLCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MNEBBAS)
    ELSEIF (IC == GFP_CUGW%ICOD) THEN
!           Gravity wave drag on U
      IF(LTSTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRDU)
    ELSEIF (IC == GFP_CVGW%ICOD) THEN
!           Gravity wave drag on V
      IF(LTSTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRDV)
    ELSEIF (IC == GFP_CE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVL)
    ELSEIF (IC == GFP_CS%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVN)
    ELSEIF (IC == GFP_CLHE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCLL)
    ELSEIF (IC == GFP_CLHS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCLN)
    ELSEIF (IC == GFP_CWS%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MWS)
    ELSEIF (IC == GFP_CSNS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MSNS)
    ELSEIF (IC == GFP_CQTO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MQTOT)
    ELSEIF (IC == GFP_CTO3%ICOD.AND.LOZONE) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MOZONT)
    ELSEIF (IC == GFP_CTME%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFTOPH)
    ELSEIF (IC == GFP_CICE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MQICE)
    ELSEIF (IC == GFP_CLI%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MQLI)
    ELSEIF (IC == GFP_CCVU%ICOD) THEN
!           Convection on U
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRCU)
    ELSEIF (IC == GFP_CCVV%ICOD) THEN
!           Convection on V
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MSTRCV)
    ELSEIF (IC == GFP_CCVQ%ICOD) THEN
!           Convection on Q
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFDICQ)
    ELSEIF (IC == GFP_CCVS%ICOD) THEN
!           Convection on Cp.T
      IF(LTSTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFDICS)
    ELSEIF (IC == GFP_CTUQ%ICOD) THEN
!           Turbulence on Q
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFDITQ)
    ELSEIF (IC == GFP_CTUS%ICOD) THEN
!           Turbulence on Cp.T
      IF(LTSTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFDITS)
    ELSEIF (IC == GFP_CTSOC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSOC0)
    ELSEIF (IC == GFP_CSOC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSOC1)
    ELSEIF (IC == GFP_CTTHC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRTHC0)
    ELSEIF (IC == GFP_CTHC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRTHC1)
    ELSEIF (IC == GFP_CSOP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSOPS)
    ELSEIF (IC == GFP_CTOP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSOPT)
    ELSEIF (IC == GFP_CSOD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSODS)
    ELSEIF (IC == GFP_CTHD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRTHDS)
    ELSEIF (IC == GFP_CFON%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFONTE)
    ELSEIF (IC == GFP_CCHS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCHSP)
    ELSEIF (IC == GFP_CEAS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFLWSP)
    ELSEIF (IC == GFP_CSRU%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MRUISS)
    ELSEIF (IC == GFP_CDRU%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MRUISP)
    ELSEIF (IC == GFP_CIRU%ICOD.AND.LSOLV) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MRUISL)
    ELSEIF (IC == GFP_CETP%ICOD.AND.LSOLV) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVV)
    ELSEIF (IC == GFP_CTP%ICOD.AND.LSOLV ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFTR)
    ELSEIF (IC == GFP_CDUTP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFDUTP)
    ELSEIF (IC == GFP_XTCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNEBT)
    ELSEIF (IC == GFP_X10U%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXUCLS)
    ELSEIF (IC == GFP_X10V%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXVCLS)
    ELSEIF (IC == GFP_X10FF%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=SQRT(&
       &(ZXFU(IST:IEND,MXUCLS)*ZGM(IST:IEND))**2+&
       &(ZXFU(IST:IEND,MXVCLS)*ZGM(IST:IEND))**2)
    ELSEIF (IC == GFP_X2T%ICOD.AND.LHMTO ) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTCLS)
      ELSE
!       Interpolation of T2m-Ts
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTCLS)-ZGPP(IST:IEND,MTRENU0)
      ENDIF
    ELSEIF (IC == GFP_X2SH%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXQCLS)
    ELSEIF (IC == GFP_X2RH%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRHCLS)
      ELSEIF(NFPCLI <= 2) THEN
!       Interpolation of HU2m-HUs
        Z1SWSX=_ONE_/WSXI
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRHCLS) &
         & - _HALF_*(_ONE_-COS(RPI*ZGPP(IST:IEND,MWRENU0)*Z1SWSX))
      ELSE
!       ISBA option
        LLHMT=.TRUE.
        CLLOCK='ACSOLW '
        CALL ACSOLW(IST,IEND,NPROMA,ZGPP(1,MVVARG),ZGPP(1,MVVD2),          &
         & ZGPP(1,MVFITM),ZGPP(1,MVVIVEG),ZGPP(1,MVVSAB),LLHMT,ZWFC,ZWPMX, &
         & ZWSAT,ZWSMX,ZWWILT,CLLOCK)
        DO JROF=IST,IEND
          Z1SWSX=_ONE_/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,IFLD)=ZXFU(JROF,MXRHCLS) &
           & - _HALF_*(_ONE_-COS(RPI*MIN(ZGPP(JROF,MWRENU0)*Z1SWSX,_ONE_)))
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_XCCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNBCON)
    ELSEIF (IC == GFP_XHCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNBHAU)
    ELSEIF (IC == GFP_XMCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNBMOY)
    ELSEIF (IC == GFP_XLCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNBBAS)
    ELSEIF (IC == GFP_XX2T%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTX)
      ELSE
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTX)-ZXFU(IST:IEND,MXTCLS)
      ENDIF 
    ELSEIF (IC == GFP_XN2T%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTN)
      ELSE
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTN)-ZXFU(IST:IEND,MXTCLS)
      ENDIF
    ELSEIF (IC == GFP_XX2HU%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUX)
      ELSE
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUX)-ZXFU(IST:IEND,MXRHCLS)
      ENDIF
    ELSEIF (IC == GFP_XN2HU%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUN)
      ELSE
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUN)-ZXFU(IST:IEND,MXRHCLS)
      ENDIF
    ELSEIF (IC == GFP_INCTX%ICOD .AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTX)-ZXFU(IST:IEND,MXTCLS)
    ELSEIF (IC == GFP_INCTN%ICOD .AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTN)-ZXFU(IST:IEND,MXTCLS)
    ELSEIF (IC == GFP_INCHN%ICOD .AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUN)-ZXFU(IST:IEND,MXRHCLS)
    ELSEIF (IC == GFP_INCHX%ICOD .AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXHUX)-ZXFU(IST:IEND,MXRHCLS)
    ELSEIF (IC == GFP_XCVU%ICOD) THEN
!           Convection on U
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRCU)
    ELSEIF (IC == GFP_XCVV%ICOD) THEN
!           Convection on V
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRCV)
    ELSEIF (IC == GFP_XCVQ%ICOD) THEN
!           Convection on Q
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXDICQ)
    ELSEIF (IC == GFP_XCVS%ICOD) THEN
!           Convection on Cp.T
      IF(LTXTRC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXDICS)
    ELSEIF (IC == GFP_XTUU%ICOD) THEN
!           Turbulence on U
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRTU)
    ELSEIF (IC == GFP_XTUV%ICOD) THEN
!           Turbulence on V
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRTV)
    ELSEIF (IC == GFP_XTUQ%ICOD) THEN
!           Turbulence on Q
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXDITQ)
    ELSEIF (IC == GFP_XTUS%ICOD) THEN
!           Turbulence on Cp.T
      IF(LTXTRT)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXDITS)
    ELSEIF (IC == GFP_XGDU%ICOD) THEN
!           Gravity wave drag on U
      IF(LTXTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRDU)
    ELSEIF (IC == GFP_XGDV%ICOD) THEN
!           Gravity wave drag on V
      IF(LTXTRD)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV+MXTRDV)
    ELSEIF (IC == GFP_XLSP%ICOD) THEN
!     Stratiform precipitations
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLSL)
    ELSEIF (IC == GFP_XCP%ICOD ) THEN
!     Convective precipitations
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLCL)
    ELSEIF (IC == GFP_XLSS%ICOD.AND.LNEIGE) THEN
!     Stratiform snow
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLSN)
    ELSEIF (IC == GFP_XCSF%ICOD.AND.LNEIGE) THEN
!     Convective snow
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLCN)
    ELSEIF (IC == GFP_XSSR%ICOD) THEN
!           Surface solar radiative flux
      IF(LTXR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV-1+MXRSO)
    ELSEIF (IC == GFP_XSTR%ICOD) THEN
!           Surface thermic radiative flux
      IF(LTXR)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=1
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,INFLEV-1+MXRTH)
    ELSEIF (IC == GFP_XTSR%ICOD) THEN
!           Top solar radiative flux
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRSO)
    ELSEIF (IC == GFP_XTTR%ICOD) THEN
!           Top thermic radiative flux
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRTH)
    ELSEIF (IC == GFP_XCAPE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXCAPE)
    ELSEIF (IC == GFP_XMOCO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXMOCON)
    ELSEIF (IC == GFP_XCLPH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXCLPH)
    ELSEIF (IC == GFP_XUGST%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXUGST)
    ELSEIF (IC == GFP_XVGST%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXVGST)
    ELSEIF (CDCONF /='G') THEN
      PFPBUF1(IST:IEND,IFLD)=_ZERO_
    ENDIF

!   Tensors aspects :
    IORDER=ABS(GFP_PHYDS(IC)%IORDR)
    IF (IORDER == 1) THEN
      PARFP1(IFLD)=-_ONE_
    ELSE
      PARFP1(IFLD)=+_ONE_
    ENDIF
    IF (LFPOSHOR .AND. IORDER > 0) THEN
      SELECT CASE (IORDER)
        CASE (1)
!         Vectors => multiply by map factor if actual horizontal interpolations
          DO JI=IST,IEND
            PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)*ZGM(JI)
          ENDDO
        CASE (2)
!         2nd order derivatives => multiply by square map factor
!         if actual horizontal interpolations
          DO JI=IST,IEND
            PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)*ZGM2(JI)
          ENDDO
        CASE (3:)
          DO JI=IST,IEND
            PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)*ZGM(JI)**IORDER
          ENDDO
      END SELECT
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HPOS
