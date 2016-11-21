SUBROUTINE HPOS(YDGEOMETRY,YDSURF,CDCONF,KNUMB,KSTGLO,LDCHECK_CLIM,&
 & PSP_SB, PSP_SG, PSP_SL, PSP_RR, PSP_CI, PSD_WS, PSD_VD, PSD_VX,&
 & PSD_VF, PSD_VV, PSD_VP, PSD_VA, PSD_VC, PSD_X2, PSD_SM,&
 & PARFP1,PFPBUF1,PAUX)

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
!          CDCONF     : configuration of work
!          KNUMB      : number of elements of arrays for which computations
!                       are performed (used in message passing version)
!          KSTGLO     : global offset (used in message passing version)
!          LDCHECK_CLIM : .TRUE. if the difference between model and 
!                       auxilary climatological datasets should be checked
!          PSP_SB     : soil prognostic quantities for the different reservoirs
!          PSP_SG     : surface snow prognostic quantities
!          PSP_SL     : lake prognostic quantities
!          PSP_RR     : surface prognostic quantities 
!          PSP_CI     : 2-d prognostic fields for CANARI
!          PSD_WS     : surface prognostic quantities over sea 
!          PSD_VD     : (ECMWF) diagnostic fields
!          PSD_VX     : auxilary climatological diagnostic fields
!          PSD_VV     : vegetation diagnostic fields
!          PSD_VP     : deep soil diagnostic fields
!          PSD_VA     : aerosol diagnostic fields
!          PSD_VC     : climatological ozone profiles diagnostic fields
!          PSD_X2     : extra 2-d diagnostic fields
!          PSD_SM     : simulated satellite images
!          PSD_VF     : climatological/geographical diagnostic fields

!         INPUT/OUTPUT:
!          PFPBUF1    : interpolation buffer containing the fields to interpolate

!         OUTPUT:
!          PARFP1     : parity for interpolation buffer PFPBUF1 1=scalar; -1=vector.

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
!        ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 01-04-03 Derived type  - cleanings
!    R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    D.Dent       : 02-05-15 Improve handling of 2D extra fields
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!    JJMorcrette  : 02-11-04 PAR, UV-B, CAPE
!    M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!    F.Taillefer  : 23-Jun-2004 Add O3 and aerosols fields
!    Y.Bouteloup  : 2004-03-26 introduction of MTS radiance
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    A. Tompkins  : 11-02-04 TCLW,TCIW
!    M.Hamrud      01-Jul-2006 Revised surface fields
!    S.Serrar     : 26-09-2005  total column for CO2 and SF6
!    S. Serrar    : 07-Sep-06 include tracers for diagnostics (GEMS)
!    R. Engelen   : 02-Jun_06 CO2 and SF6 replaced by generic GHG
!    JJMorcrette 20060721 PP of clear-sky PAR and TOA solar incident radiation
!    JJMorcrette 20060807 PP of VIMD
!    JJMorcrette  : 20060625 MODIS albedo
!    R. El Khatib : 02-21-20 Bugfix on the ordering of dynamic fields
!    JJMorcrette  : 20060925 DU, BC, OM, SO2, SOA climatological fields
!    G. Balsamo   : 20070115 Soil type
!    S. Serrar    : 20070717 methane surface fields
!    Y. Seity     : 07-01-15 Add graupel and hail precipitations 
!    H. Hersbach  : 20080606 Add ocean current
!    P. Lopez     : 26-Jun-2009 Added 100 m zonal and meridional wind fields
!    P. Lopez     : 22-Oct-2008 Added ducting diagnostic fields
!    K. Yessad (Jul 2009): remove CDLOCK + some cleanings
!    JJMorcrette  : 20091201 Total and clear-sky direct SW radiation flux at surface 
!    H. Hersbach  : 04-Dec-2009 Introduce 10m-neutral wind and friction velocity
!    S. Boussetta/G.Balsamo  05-June-2009   Added variable LAI fields
!    R. Forbes    : 01-Mar-2010: Add TCRW, TCSW diagnostics
!    JJMorcrette  : 20100212  PP of CBASE, 0DEGL and VISIH
!    T. Wilhelmsson : 25-Mar-10 Add 6 hourly min/max fields
!    T. Wilhelmsson : 20-Dec-10 Add 3 hourly min/max fields
!    G.Balsamo/S.Boussetta : 17-Apr-11 Add land carbon dioxide
!    R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!    M. Ahlgrimm 31 Oct 2011   Clear-sky downward radiation at surface
!    R.Engelen    (Oct 2011): Clean-up SF6
!    A. Inness    : 23-Mar-2012 Add total column CHEM fields
!    R. El Khatib  04-Dec-2012 Fix bounds checking issues created by recent "cleanings"
!    JJMorcrette 20130213 PP optical depths GEMS/MACC aerosols
!    G. Balsamo   : 14-Jan-2014 Add lake model fields
!    R. Forbes     01-Mar-2014 Added precip rates/type,TCSLW,I10FG,PEV
!    T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!    JJMorcrette 20130730 15-aerosol variable model + oceanic DMS
!    A. Agusti-Panareda (3 Nov 2013): Add GPP and REC flux adjustment coefficients
!    P.Marguinaud 20141001 Call HPOSSFX for PREP fields
!    P.Marguinaud 20141010 More fields
!    R. Forbes     10-Jan-2015 Added freezing rain FZRA
!    P. Lopez 16-Nov-2015 Added lightning density fields
!    P. Bechtold: 10-Nov-2015 Add CBASEA, CTOPC, ZTWETB
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARFPOS  , ONLY : JPOSFSU  ,JPOSVX2
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT ,NFPGT0B  ,NFPAUXB
USE YOMPHY   , ONLY : YRPHY
USE YOEPHY   , ONLY : YREPHY
USE YOMCFU   , ONLY : YRCFU
USE YOMGFUB  , ONLY : GFUBUF
USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,&
 & MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,&
 & MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,&
 & MFPLCG   ,MFPLSG   ,MFPLCH   ,MFPLSH   ,&
 & MFRSO    ,MFRSOLU  ,MFRTH    ,MWS      ,MSNS     ,&
 & MQTOT    ,MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,&
 & MFCS     ,MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,&
 & MFRSOC0  ,MFRTHC0  ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,&
 & MFRTHDS  ,MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,&
 & MFONTE   ,MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,&
 & MRUISL   ,MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,&
 & MFRSOC1  ,MFRTHC1  ,MNEBMOY  ,MNEBBAS  ,MFDUTP   ,&
 & MFRSDNI
USE YOMXFU   , ONLY : YRXFU
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,&
 & MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,&
 & MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,&
 & MXPLCG   ,MXPLSG   ,MXPLCH   ,MXPLSH   ,&
 & MXRSO    ,MXRTH    ,MXNEBT   ,MXUCLS   ,&
 & MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXTN     ,&
 & MXCAPE   ,MXMOCON  ,MXCLPH   ,MXUGST   ,MXVGST   ,&
 & MXHUX    ,MXHUN    ,MXXDIAGH ,&
 & MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS  
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_SP   ,TFP_ABS  ,GFP_PHYDS ,&
 & GFP_LSM  ,GFP_CVL  ,GFP_CVH  ,GFP_TVH  ,GFP_TVL  ,&
 & GFP_LAIH ,GFP_LAIL , GFP_SOTY ,&
 & GFP_CLK  ,GFP_DL   ,GFP_LMLT ,&
 & GFP_LMLD ,GFP_LBLT ,GFP_LTLT ,GFP_LSHF ,GFP_LICT ,GFP_LICD ,&
 & GFP_GFIS ,GFP_ST   ,GFP_DST  ,GFP_RDST ,GFP_SSW  ,GFP_ISTL3,&
 & GFP_DSW  ,GFP_CSSW ,GFP_CDSW ,GFP_SD   ,GFP_SR   ,GFP_ISTL2,&
 & GFP_AL   ,GFP_EMIS ,GFP_SDOG ,GFP_VEG  ,GFP_ACOT ,GFP_ISTL1,&
 & GFP_DPAT ,GFP_STL1 ,GFP_STL2 ,GFP_STL3 ,GFP_STL4 ,GFP_SST  ,&
 & GFP_SWL1 ,GFP_SWL2 ,GFP_SWL3 ,GFP_SWL4 ,GFP_ISOR ,GFP_CI   ,&
 & GFP_ANOR ,GFP_SLOR ,GFP_LSRH ,GFP_SRC  ,GFP_TTRC ,GFP_ISTL4,&
 & GFP_SKT  ,GFP_LSP  ,GFP_CP   ,GFP_SF   ,GFP_FZRA ,GFP_BLD  ,GFP_RSN  ,&
 & GFP_SSHF ,GFP_SLHF ,GFP_MSLD ,GFP_TCC  ,GFP_10U  ,GFP_ASN  ,&
 & GFP_10V  ,GFP_2T   ,GFP_2D   ,GFP_SSR  ,GFP_STR  ,GFP_TSN  ,&
 & GFP_TSR  ,GFP_TTR  ,GFP_EWSS ,GFP_NSSS ,GFP_E    ,GFP_PEV  ,&
 & GFP_TCWV ,GFP_CCC  ,GFP_LCC  ,GFP_MCC  ,GFP_HCC  ,GFP_LGWS ,&
 & GFP_MGWS ,GFP_GWD  ,GFP_MX2T ,GFP_MN2T ,GFP_MX2T3,GFP_MN2T3,&
 & GFP_MX2T6,GFP_MN2T6,GFP_RO   ,GFP_SRO  ,GFP_SSRO ,GFP_SSRC ,&
 & GFP_NEE  ,GFP_GPP  ,GFP_REC  ,GFP_INEE ,GFP_IGPP ,GFP_IREC ,&
 & GFP_XXDIAGH,&
 & GFP_ALB  ,GFP_IEWSS,GFP_INSSS,GFP_ISSHF,GFP_IE   ,GFP_CSMR ,&
 & GFP_MXTPR ,GFP_MNTPR ,GFP_MXTPR3,GFP_MNTPR3,GFP_MXTPR6,GFP_MNTPR6,&
 & GFP_LSRR, GFP_CRR, GFP_LSSFR, GFP_CSFR,&
 & GFP_PTYPE,GFP_ILSPF,&
 & GFP_CSF  ,GFP_LSF  ,GFP_Z0F  ,GFP_LZ0H ,GFP_TCW  ,GFP_FDSW ,&
 & GFP_PSRHU,GFP_PADOU,GFP_PADOV,GFP_PCAAG,GFP_PCAPG,GFP_FSSW ,&
 & GFP_FSU  ,GFP_SSRD ,GFP_STRD ,GFP_SSRDC,GFP_STRDC,&
 & GFP_TCO3 ,GFP_CLBT ,GFP_CSBT ,GFP_TCGHG,GFP_TCCHEM,GFP_TCAERO,&
 & GFP_TCTRAC,GFP_CHAR,GFP_IVEG ,GFP_TP   ,GFP_SP   ,&
 & GFP_CLSP ,GFP_CCP  ,GFP_CDUTP,GFP_SMLT ,GFP_TSRC ,GFP_RSMIN,&
 & GFP_CLSS ,GFP_CCSF ,GFP_CLSG ,GFP_CCSG ,GFP_CLSH ,GFP_CCSH ,&
 & GFP_CUSS ,GFP_CVSS ,GFP_CSSH ,GFP_ARG  ,&
 & GFP_CSLH ,GFP_CTSP ,GFP_CTCC ,GFP_CBLD ,GFP_CSSR ,GFP_SAB  ,&
 & GFP_CSTR ,GFP_CTSR ,GFP_CTTR ,GFP_CCCC ,GFP_CHCC ,GFP_D2   ,&
 & GFP_CMCC ,GFP_CLCC ,GFP_CUGW ,GFP_CVGW ,GFP_CE   ,GFP_LAI  ,&
 & GFP_CS   ,GFP_CLHE ,GFP_CLHS ,GFP_CWS  ,GFP_SUND ,GFP_HV   ,&
 & GFP_CSNS ,GFP_CQTO ,GFP_CTO3 ,GFP_CTME ,GFP_CICE ,GFP_Z0H  ,&
 & GFP_CLI  ,GFP_CCVU ,GFP_CCVV ,GFP_CCVQ ,GFP_CCVS ,GFP_IC   ,&
 & GFP_CTUQ ,GFP_CTUS ,GFP_CSOC ,GFP_CTHC ,GFP_CSOP ,GFP_ALSN ,&
 & GFP_CTOP ,GFP_CSOD ,GFP_CTHD ,GFP_CFON ,GFP_CCHS ,GFP_ALV  ,&
 & GFP_CEAS ,GFP_CSRU ,GFP_CDRU ,GFP_CIRU ,GFP_CETP ,GFP_ALS  ,&
 & GFP_CTSOC,GFP_CTTHC,GFP_LSPF ,GFP_ES   ,GFP_BLH  ,GFP_SNDE ,&
 & GFP_CTP  ,GFP_XTCC ,GFP_X10U ,GFP_X10V ,GFP_X2T  ,GFP_BSR  ,&
 & GFP_X2SH ,GFP_X2RH ,GFP_XCCC ,GFP_XHCC ,GFP_XMCC ,GFP_BAAL ,&
 & GFP_XLCC ,GFP_XX2T ,GFP_XN2T ,GFP_XCVU ,GFP_CLHT ,GFP_CT   ,&
 & GFP_XCVV ,GFP_XCVQ ,GFP_XCVS ,GFP_XTUU ,GFP_XTUV ,GFP_STRC ,&
 & GFP_XTUQ ,GFP_XTUS ,GFP_XGDU ,GFP_XGDV ,GFP_XLSP ,GFP_10FG ,&
 & GFP_10FG3,GFP_10FG6,GFP_I10FG,GFP_XCP  ,GFP_XLSS ,GFP_XLSG ,GFP_XLSH ,&
 & GFP_XCSF ,GFP_XCSG ,GFP_XCSH ,GFP_XSSR ,GFP_XSTR ,GFP_XTTR ,&
 & GFP_X10FF,GFP_XCAPE,GFP_XMOCO,GFP_XCLPH,GFP_XTSR ,GFP_LAN  ,&
 & GFP_XUGST,GFP_XVGST,GFP_XX2HU,GFP_XN2HU,GFP_IDZ0 ,&
 & GFP_ITZ0 ,GFP_INCTX,GFP_INCTN,GFP_INCHX,GFP_INCHN,GFP_VX2  ,&
 & GFP_SFIS ,GFP_SPAR ,GFP_SUVB ,GFP_CAPE ,GFP_CAPES,GFP_TCLW ,GFP_TCIW ,&
 & GFP_TCRW ,GFP_TCSW ,GFP_CUTO ,GFP_CVTO, GFP_TCSLW,&
 & GFP_ASEA ,GFP_ALAN ,GFP_ASOO ,GFP_ADES ,GFP_O3A  ,GFP_O3B  ,&
 & GFP_O3C  ,GFP_SDFOR,GFP_SFDIR,GFP_SCDIR,GFP_CBASE,GFP_0DEGL,GFP_VISIH,GFP_SDSRP,&
 & GFP_CIN  ,GFP_KINDEX,GFP_TTINDEX,&
 & GFP_CBASEA,GFP_CTOPC,GFP_ZTWETB0,GFP_ZTWETB1,&
 & GFP_CO2NBF,GFP_CO2OF,GFP_CO2APF,GFP_CO2FIRE,GFP_SPARC,GFP_STINC,GFP_VIMD,&
 & GFP_CGPP, GFP_CREC,&
 & GFP_CH4AG,GFP_CH4F,GFP_ALUVP,GFP_ALUVD,GFP_ALNIP,GFP_ALNID,&
 & GFP_BCBF ,GFP_BCFF ,GFP_BCGF ,GFP_OMBF ,GFP_OMFF ,GFP_OMGF ,&
 & GFP_SO2L ,GFP_SO2H ,GFP_SOGF ,GFP_VOLC ,GFP_VOLE ,GFP_SOA  ,&
 & GFP_DMSO ,GFP_AERDEP,GFP_AERLTS,GFP_AERSCC                 ,&
 & GFP_ODTO ,GFP_ODSS ,GFP_ODDU ,GFP_ODOM ,GFP_ODBC ,GFP_ODSU ,&
 & GFP_ODNI, GFP_ODAM, &
 & GFP_ODTO469 ,GFP_ODTO670 ,GFP_ODTO865 ,GFP_ODTO1240 ,&
 & GFP_ODVFA,GFP_ODVSU,&
 & GFP_AEPM1,GFP_AEPM25,GFP_AEPM10 ,&
 & GFP_UVBED,GFP_UVBEDCS ,&
 & GFP_UCUR,GFP_VCUR,GFP_TRACFLX,&
 & GFP_DNDZN,GFP_DNDZA,GFP_DCTB,GFP_TPLB,GFP_TPLT,&
 & GFP_100U,GFP_100V,GFP_10NU,GFP_10NV,GFP_10SI,GFP_100SI,GFP_ZUST,GFP_CDNI, &
 & GFP_LITOTI, GFP_LITOTA, GFP_LICGI, GFP_LICGA
USE YOMFPC   , ONLY : NFPCLI   ,LFPLOSP  ,WSXI     ,WDXI     ,RFPCORR  ,&
 & RFPCSAB  ,RFPCD2
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN
USE YOMCST   , ONLY : RPI      ,RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMPHY1  , ONLY : YRPHY1
USE YOMOMPDIST,ONLY : GPP
USE PTRFP4   , ONLY : YRQGFP
USE YOMARPHY , ONLY : YRARPHY
USE YOM_YGFL , ONLY : YGFL, JPGHG, JPTRAC
USE YOMGRIB  , ONLY : NGRBGHG,NGRBTRAC
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LECMWF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDCHECK_CLIM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SB(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SG(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SL(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_RR(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_CI(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_WS(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VX(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VF(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VV(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VP(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VA(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VC(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_X2(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_SM(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PARFP1(NFPBFIN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPBUF1(YDGEOMETRY%YRDIM%NPROMA,NFPBFIN) 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZGFU(YDGEOMETRY%YRDIM%NPROMA,YRCFU%NFDCFU)
REAL(KIND=JPRB) :: ZXFU(YDGEOMETRY%YRDIM%NPROMA,YRXFU%NFDXFU)
REAL(KIND=JPRB) :: ZDIF(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWFC(YDGEOMETRY%YRDIM%NPROMA),ZWPMX(YDGEOMETRY%YRDIM%NPROMA),ZWSAT(YDGEOMETRY%YRDIM%NPROMA),&
 & ZWSMX(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWWILT(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDUMM(YDGEOMETRY%YRDIM%NPROMA),ZGAMMA(YDGEOMETRY%YRDIM%NPROMA), ZALFA(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGM2(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZRCORI(YDGEOMETRY%YRDIM%NPROMA), ZGM(YDGEOMETRY%YRDIM%NPROMA), ZOROG(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZU(YDGEOMETRY%YRDIM%NPROMA), ZV(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: INC, I0, IORDER, IG0, IFLD, IST, IEND, IJ
INTEGER(KIND=JPIM) :: INFLEV, ICLBT, ICSBT, INFLEVD, INFLEVT, IVARSU, IEXTR2, II, I3DIM
INTEGER(KIND=JPIM) :: IBL, J, JVAR, JFLD, JROF, JL, IC, JI, IANO
INTEGER(KIND=JPIM) :: JGHG,IGHG,JTRAC,ITRAC,JCHEM,JAERO,INDEX

LOGICAL :: LLCONV, LLHMT, LLU, LLV

REAL(KIND=JPRB) ::  Z1SWSX, ZDIFMAX, ZDTSGDZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "acsolw.intfb.h"
#include "cvlaniso.intfb.h"
#include "sc2rdg.intfb.h"
#include "hpossfx.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, NTRAC=>YGFL%NTRAC, NACTAERO=>YGFL%NACTAERO, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, YTRAC=>YGFL%YTRAC, YAERO=>YGFL%YAERO, &
 & LTFPLC=>YRCFU%LTFPLC, LTFPLS=>YRCFU%LTFPLS, LTFR=>YRCFU%LTFR, &
 & LTSTRC=>YRCFU%LTSTRC, LTSTRD=>YRCFU%LTSTRD, LTSTRT=>YRCFU%LTSTRT, &
 & NFDCFU=>YRCFU%NFDCFU, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LEPHYS=>YREPHY%LEPHYS, &
 & YSD_SM=>YDSURF%YSD_SM, YSD_VA=>YDSURF%YSD_VA, YSD_VC=>YDSURF%YSD_VC, &
 & YSD_VD=>YDSURF%YSD_VD, YSD_VF=>YDSURF%YSD_VF, YSD_VP=>YDSURF%YSD_VP, &
 & YSD_VV=>YDSURF%YSD_VV, YSD_VX=>YDSURF%YSD_VX, YSD_WS=>YDSURF%YSD_WS, &
 & YSD_X2=>YDSURF%YSD_X2, YSP_CI=>YDSURF%YSP_CI, YSP_RR=>YDSURF%YSP_RR, &
 & YSP_SB=>YDSURF%YSP_SB, YSP_SG=>YDSURF%YSP_SG, YSP_SL=>YDSURF%YSP_SL, &
 & LTXR=>YRXFU%LTXR, LTXTRC=>YRXFU%LTXTRC, LTXTRD=>YRXFU%LTXTRD, &
 & LTXTRT=>YRXFU%LTXTRT, NFDXFU=>YRXFU%NFDXFU, &
 & LMSE=>YRARPHY%LMSE, LFGEL=>YRPHY%LFGEL, &
 & LHMTO=>YRPHY%LHMTO, LMPHYS=>YRPHY%LMPHYS, LNEIGE=>YRPHY%LNEIGE, &
 & LOZONE=>YRPHY%LOZONE, LSOLV=>YRPHY%LSOLV, GCONV=>YRPHY1%GCONV, &
 & RD1=>YRPHY1%RD1)
!     ------------------------------------------------------------------

!*       1. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!     IST     : first adress in post-processing buffers to read
!     IEND    : last  adress in post-processing buffers to read

IBL=(KSTGLO-1)/NPROMA+1

IST=1
IEND=KNUMB

ZRCORI(1:KNUMB)=YDGEOMETRY%YRGSGEOM(IBL)%RCORI(1:KNUMB)
ZGM   (1:KNUMB)=YDGEOMETRY%YRGSGEOM(IBL)%GM   (1:KNUMB)
ZOROG (1:KNUMB)=YDGEOMETRY%YROROG(IBL)%OROG   (1:KNUMB)

!     ------------------------------------------------------------------

!*       3. DYNAMICS
!           --------

IF (CDCONF == 'A' .OR. CDCONF == 'I') THEN

  IF (.NOT.ALLOCATED(GPP)) CALL ABOR1('HPOS : GPP NOT ALLOCATED')
  IF (NFPGT0B /= SIZE(GPP,2)) CALL ABOR1('HPOS : GPP WRONG SECOND DIMENSION')

  DO JI=IST,IEND
    ZGM2(JI)=ZGM(JI)**2
  ENDDO

  IG0=1
  DO J=1, NFPOSDYN
    IJ=NFPTRDYN(J)
    INC=0
    DO  JL=1, QFPTYPE%ILEV(IJ)
      INC=INC+QFPTYPE%ISPD(JL,IJ)
    ENDDO
    IFLD=IG0
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
!     Spectrally fitted data
      I0=QFPTYPE%IGT1(IJ,0)
      DO JFLD=IFLD,IFLD+INC-1
        II=I0+JFLD-IFLD
        DO JI=IST,IEND
          PFPBUF1(JI,JFLD)=GPP(JI,II,IBL)
        ENDDO
      ENDDO
    ELSE
!     Non-spectrally fitted data
      I0=QFPTYPE%IGPX(IJ)
      DO JFLD=IFLD,IFLD+INC-1
        II=I0+JFLD-IFLD
        DO JI=IST,IEND
          PFPBUF1(JI,JFLD)=PAUX(JI,II)
        ENDDO
      ENDDO
    ENDIF
    IG0=IG0+INC
!   Tensors aspects : 
    IORDER=ABS(TFP_DYNDS(IJ)%IORDR)
    IF (IORDER == 1) THEN
      PARFP1(IFLD:IFLD+INC-1)=-1.0_JPRB
    ELSE
      PARFP1(IFLD:IFLD+INC-1)=+1.0_JPRB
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

ENDIF

!     ------------------------------------------------------------------

!*       5. COPY PHYSICAL FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------------------------

ZDTSGDZ=RDTDZ1/RG

IF (LDCHECK_CLIM) THEN

!*       5.1 Read model fields.


  IF (NFPCLI >= 2) THEN
    DO JI=IST,IEND
      ZDIF(JI)=ABS(ZOROG(JI)-PSD_VX(JI,YSD_VX%YORO%MP))
    ENDDO
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCORR) THEN
      WRITE (NULOUT,'(A,F9.2,A)')&
       & ' MAX. DIFFERENCE BETWEEN SOURCE AND MODEL OROGRAPHIES :  ',&
       & ZDIFMAX,' J/kg '  
      WRITE (NULOUT,'(A,F9.2,A)')' ALLOWED DIFFERENCE : ', RFPCORR,' J/kg '
      WRITE (NULOUT,'(A)')' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923',&
       & ' OR INCREASE RFPCORR IN NAMELIST NAMFPC '
      CALL ABOR1(' HPOS: SOURCE AND MODEL OROGRAPHIES MISMATCH ')
    ENDIF
  ENDIF
  IF (NFPCLI >= 3 .AND. LMPHYS) THEN
    DO JI=IST,IEND
      ZDIF(JI)=ABS(PSD_VV(JI,YSD_VV%YSAB%MP)-PSD_VX(JI,YSD_VX%YSAB%MP))
    ENDDO
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCSAB) THEN
      WRITE (NULOUT,'(A,F9.6,A)')&
       & ' MAX. DIFFERENCE BETWEEN SOURCE AND MODEL PERCENTAGE OF SAND :  ',&
       & ZDIFMAX,' % '  
      WRITE (NULOUT,'(A,F9.6,A)')' ALLOWED DIFFERENCE : ',RFPCSAB,' % '
      WRITE (NULOUT,'(A)')' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923',&
       & ' OR INCREASE RFPCSAB IN NAMELIST NAMFPC ' 
      CALL ABOR1(' HPOS: SOURCE AND MODEL SAND MISMATCH ')
    ENDIF
    DO JI=IST,IEND
      ZDIF(JI)=ABS(PSD_VV(JI,YSD_VV%YD2%MP)-PSD_VX(JI,YSD_VX%YXD2%MP))
    ENDDO
    ZDIFMAX=MAXVAL(ZDIF(IST:IEND))
    IF (ZDIFMAX > RFPCD2) THEN
      WRITE (NULOUT,'(A,F9.4,A)')&
       & ' MAX. DIFFERENCE BETWEEN SOURCE AND MODEL SOIL DEPTH :  ',&
       & ZDIFMAX,' m ' 
      WRITE (NULOUT,'(A,F9.4,A)')' ALLOWED DIFFERENCE : ',RFPCD2,' m '
      WRITE (NULOUT,'(A)')' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923',&
       & ' OR INCREASE RFPCD2 IN NAMELIST NAMFPC ' 
      CALL ABOR1(' HPOS: SOURCE AND MODEL SOIL DEPTH MISMATCH ')
    ENDIF
  ENDIF

ENDIF

IF (CDCONF == 'P'.AND. NFDCFU > 0) THEN
  CALL SC2RDG(YDGEOMETRY%YRDIM,GFUBUF,KSTGLO,IST,IEND,ZGFU)
ENDIF

IF (CDCONF == 'P' .OR. CDCONF == 'G') THEN

  IF (NFDXFU > 0) THEN
    CALL SC2RDG(YDGEOMETRY%YRDIM,XFUBUF,KSTGLO,IST,IEND,ZXFU)
  ENDIF

!*       5.2 Initialize parity array and fill buffer.

  ZDUMM(:)=1.0_JPRB
  IEXTR2=0
  ICLBT=0
  ICSBT=0

  DO JFLD=1,NFPBFOUT

    IFLD=JFLD
    IC=YRQGFP%ICOD(IFLD)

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

    PFPBUF1(IST:IEND,IFLD)=0.0_JPRB

    IF     (IC == GFP_LSM%ICOD .OR.&
     &     (IC == GFP_LAN%ICOD .AND. NFPCLI == 0)) THEN
!     Land-sea mask
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YLSM%MP)
    ELSEIF (IC == GFP_RDST%ICOD) THEN
!     Interpolated surface temperature
      PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YT%MP0)
    ELSEIF (IC == GFP_ST%ICOD .OR. (LMPHYS .AND. IC == GFP_SST%ICOD)) THEN
!     Surface temperature
      IF (IANO == 0 .OR. NFPCLI <= 1) THEN
!       Interpolation of Ts
        PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YT%MP0)
      ELSE
!       Interpolation of the anomaly Ts-Ts*
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_RR(JI,YSP_RR%YT%MP0)-PSD_VX(JI,YSD_VX%YTSC%MP)&
           & -ZDTSGDZ*(ZOROG(JI)-PSD_VX(JI,YSD_VX%YORO%MP))  
        ENDDO
      ENDIF
    ELSEIF (LEPHYS .AND. (IC == GFP_SST%ICOD)) THEN
!     Sea surface temperature.
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSST%MP)

!        ECMWF extra fields (CNSKT to CNDPAT).

    ELSEIF (IC == GFP_SKT%ICOD) THEN
!           Interpolation of skin temp.
      PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YT%MP0)
    ELSEIF (IC == GFP_STL1%ICOD) THEN
!           Interpolation of TsLev1
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL2%ICOD) THEN
!           Interpolation of TsLev2
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,2,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL3%ICOD ) THEN
!           Interpolation of TsLev3
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,3,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL4%ICOD ) THEN
!           Interpolation of TsLev4
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,4,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_SRC%ICOD ) THEN
!           Interpolation of SRC
      PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YW%MP0)
    ELSEIF (IC == GFP_SWL1%ICOD ) THEN
!           Interpolation of SWLev1
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL2%ICOD ) THEN
!           Interpolation of SWLev2
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,2,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL3%ICOD ) THEN
!           Interpolation of SWLev3
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,3,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL4%ICOD ) THEN
!           Interpolation of SWLev4
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,4,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_ISTL1%ICOD ) THEN
!              Interpolation of ISTLev1
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL2%ICOD ) THEN
!              Interpolation of ISTLev2
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,2,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL3%ICOD ) THEN
!              Interpolation of ISTLev3
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,3,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL4%ICOD ) THEN
!              Interpolation of ISTLev4
      PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,4,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_CI%ICOD ) THEN
!              Interpolation of ice cover.                                
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCI%MP)
    ELSEIF (IC == GFP_CVL%ICOD ) THEN
!              Interpolation of CVL.                                
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCVL%MP)
    ELSEIF (IC == GFP_CVH%ICOD ) THEN
!              Interpolation of CVH.                                
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCVH%MP)
    ELSEIF (IC == GFP_TVL%ICOD ) THEN
!              Interpolation of TVL.                                
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YTVL%MP)
    ELSEIF (IC == GFP_TVH%ICOD ) THEN
!              Interpolation of TVH.                                
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YTVH%MP)
    ELSEIF (IC == GFP_TSN%ICOD ) THEN
!              Interpolation of snow temperature
      PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YT%MP0)
    ELSEIF (IC == GFP_ASN%ICOD ) THEN
!              Interpolation of snow albedo.                                
      PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YA%MP0)
    ELSEIF (IC == GFP_RSN%ICOD ) THEN
!              Interpolation of snow density.                                
      PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YR%MP0)
    ELSEIF (IC == GFP_LICT%ICOD ) THEN
!              Interpolation of lake ice-layer T.                                
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLICT%MP0)     
    ELSEIF (IC == GFP_LTLT%ICOD ) THEN
!              Interpolation of lake total-layer T.                     
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLTLT%MP0)
    ELSEIF (IC == GFP_LMLT%ICOD ) THEN
!              Interpolation of lake mixed-layer T.                     
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLMLT%MP0)
    ELSEIF (IC == GFP_LBLT%ICOD ) THEN
!              Interpolation of lake bottom-layer T.                      
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLBLT%MP0)
    ELSEIF (IC == GFP_LSHF%ICOD ) THEN
!              Interpolation of lake shape factor                                
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLSHF%MP0)
    ELSEIF (IC == GFP_LICD%ICOD ) THEN
!              Interpolation of lake ice depth                                
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLICD%MP0)
    ELSEIF (IC == GFP_LMLD%ICOD ) THEN
!              Interpolation of lake mixed-layer depth
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLMLD%MP0)
    ELSEIF (IC == GFP_DST%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Tp
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YT%MP0)
        ENDDO
      ELSEIF (NFPCLI <= 1) THEN
!       Interpolation of Tp-Ts
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YT%MP0)-PSP_RR(JI,YSP_RR%YT%MP0)
        ENDDO
      ELSE
!       Interpolation of Tp-Tp*
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YT%MP0)-PSD_VX(JI,YSD_VX%YTPC%MP)&
           & -ZDTSGDZ*(ZOROG(JI)-PSD_VX(JI,YSD_VX%YORO%MP))  
        ENDDO 
      ENDIF
    ELSEIF (IC == GFP_SSW%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Ws
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_RR(JI,YSP_RR%YW%MP0)
        ENDDO
      ELSE
!       Compute Wsmax 
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSEIF (LMSE) THEN
!         SURFEX option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSE
          ZWSMX(IST:IEND)=WSXI
        ENDIF
        IF (NFPCLI <= 1) THEN
!         Interpolation of relative value Ws/Wsmax
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YW%MP0)/ZWSMX(IST:IEND)
        ELSE
!         Interpolation of the anomaly of Ws/Wsmax 
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YW%MP0)/ZWSMX(IST:IEND)&
           & -PSD_VX(IST:IEND,YSD_VX%YPWS%MP)  
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_DSW%ICOD) THEN
      IF (IANO == 0) THEN
!       Interpolation of Wd
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YQ%MP0)
        ENDDO
      ELSE
!       Compute Wdmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSEIF (LMSE) THEN
!         SURFEX option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSE
          ZWPMX(IST:IEND)=WDXI
        ENDIF
        IF (NFPCLI <= 1) THEN
!         Interpolation of relative value Wd/Wdmax
          PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YQ%MP0)/ZWPMX(IST:IEND)
        ELSE
!         Interpolation of the anomaly of Wd/Wdmax
          PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YQ%MP0)/ZWPMX(IST:IEND)&
           & -PSD_VX(IST:IEND,YSD_VX%YPWP%MP)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_FSSW%ICOD) THEN
      IF (.NOT.LFGEL.AND..NOT.LMSE) THEN
        PFPBUF1(IST:IEND,IFLD)=0.0_JPRB  
      ELSEIF (IANO == 0) THEN
!       Interpolation of Wsf
        IF(.NOT.LMSE) THEN
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YRR(4)%MP0)
        ELSE
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YRR(3)%MP0)
        ENDIF
      ELSE
!       Interpolation of Wsf/Wsmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSEIF (LMSE) THEN
!         SURFEX option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSE
          ZWSMX(IST:IEND)=WSXI
        ENDIF
        IF (.NOT.LMSE) THEN
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YRR(4)%MP0)/ZWSMX(IST:IEND)
        ELSE
          PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YRR(3)%MP0)/ZWSMX(IST:IEND)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_FDSW%ICOD) THEN
      IF (.NOT.LFGEL.AND..NOT.LMSE) THEN
        PFPBUF1(IST:IEND,IFLD)=0.0_JPRB
      ELSEIF (IANO == 0) THEN
!       Interpolation of Wdf
        PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YSB(3)%MP0)
      ELSE
!       Interpolation of Wdf/Wdmax
        IF (LSOLV) THEN
!         ISBA option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSEIF (LMSE) THEN
!         SURFEX option
          LLHMT=.FALSE.
          CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
           & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
           & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        ELSE
          ZWPMX(IST:IEND)=WDXI
        ENDIF
        PFPBUF1(IST:IEND,IFLD)=PSP_SB(IST:IEND,1,YSP_SB%YSB(3)%MP0)/ZWPMX(IST:IEND)
      ENDIF
    ELSEIF (IC == GFP_CSSW%ICOD) THEN
      CALL ABOR1('THIS RIGHT HAND SIDE FIELD IS NEVER SET, I HAVE REMOVED IT/MH')
!      PFPBUF1(IST:IEND,IFLD)=PSD_VX(IST:IEND,YSD_VX%YWSC%MP)
    ELSEIF (IC == GFP_CDSW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VP(IST:IEND,YSD_VP%YTPC%MP)
    ELSEIF (IC == GFP_SD%ICOD) THEN
      IF (IANO == 0 .OR. NFPCLI <= 1) THEN
!       Interpolation of absolute snow depth
        PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YF%MP0)
      ELSE
!       Interpolation of snow depth anomaly
        PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YF%MP0)-&
         & PSD_VX(IST:IEND,YSD_VX%YSNO%MP)
      ENDIF
    ELSEIF (IC == GFP_SR%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YZ0F%MP)
    ELSEIF (IC == GFP_IDZ0%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YZ0F%MP)
    ELSEIF (IC == GFP_ITZ0%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YZ0H%MP)
    ELSEIF (IC == GFP_Z0H%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YZ0H%MP)
    ELSEIF (IC == GFP_AL%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALBF%MP)

    ELSEIF (IC == GFP_ALUVP%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALUVP%MP)
    ELSEIF (IC == GFP_ALUVD%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALUVD%MP)
    ELSEIF (IC == GFP_ALNIP%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALNIP%MP)
    ELSEIF (IC == GFP_ALNID%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALNID%MP)

! aerosol climatological fields
    ELSEIF (IC == GFP_AERDEP%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YAERDEP%MP)
    ELSEIF (IC == GFP_AERLTS%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YAERLTS%MP)
    ELSEIF (IC == GFP_AERSCC%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YAERSCC%MP)

    ELSEIF (IC == GFP_BCBF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YBCBF%MP)
    ELSEIF (IC == GFP_BCFF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YBCFF%MP)
    ELSEIF (IC == GFP_BCGF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YBCGF%MP)

    ELSEIF (IC == GFP_OMBF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YOMBF%MP)
    ELSEIF (IC == GFP_OMFF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YOMFF%MP)
    ELSEIF (IC == GFP_OMGF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YOMGF%MP)

    ELSEIF (IC == GFP_SO2L%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSO2L%MP)
    ELSEIF (IC == GFP_SO2H%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSO2H%MP)
    ELSEIF (IC == GFP_SOGF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSOGF%MP)

    ELSEIF (IC == GFP_VOLC%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVOLC%MP)
    ELSEIF (IC == GFP_VOLE%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVOLE%MP)
    ELSEIF (IC == GFP_SOA%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSOA%MP)
    ELSEIF (IC == GFP_DMSO%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YDMSO%MP)

    ELSEIF (ANY(IC == GFP_TRACFLX(:)%ICOD)) THEN
     DO JTRAC=1,NTRAC
        IF (IC == GFP_TRACFLX(JTRAC)%ICOD) THEN
         PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VF%YTRACFLX(JTRAC)%MP)
       ENDIF
      ENDDO
    ELSEIF (IC == GFP_SDFOR%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSDFOR%MP)
    ELSEIF (IC == GFP_CO2NBF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCO2B%MP)
    ELSEIF (IC == GFP_CO2OF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCO2O%MP)
    ELSEIF (IC == GFP_CO2APF%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCO2A%MP)
    ELSEIF (IC == GFP_CO2FIRE%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCO2F%MP)
    ELSEIF (IC == GFP_CH4AG%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCH4AG%MP)
    ELSEIF (IC == GFP_CH4F%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCH4F%MP)
    ELSEIF (IC == GFP_EMIS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YEMISF%MP)
! GPP/REC flux adjustment coefficient
    ELSEIF (IC == GFP_CGPP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCGPP%MP)
    ELSEIF (IC == GFP_CREC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCREC%MP)

! LAI variable fields 
    ELSEIF (IC == GFP_LAIH%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YLAIH%MP)
    ELSEIF (IC == GFP_LAIL%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YLAIL%MP)
! LAKE ancillary
    ELSEIF (IC == GFP_CLK%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YCLK%MP)
    ELSEIF (IC == GFP_DL%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YDL%MP)
! LAKE prognostic     
    ELSEIF (IC == GFP_LMLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLMLT%MP)
    ELSEIF (IC == GFP_LMLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLMLD%MP)
    ELSEIF (IC == GFP_LBLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLBLT%MP)
    ELSEIF (IC == GFP_LTLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLTLT%MP)
    ELSEIF (IC == GFP_LSHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLSHF%MP)      
    ELSEIF (IC == GFP_LICT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLICT%MP)
    ELSEIF (IC == GFP_LICD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SL(IST:IEND,YSP_SL%YLICD%MP)

    ELSEIF (IC == GFP_SOTY%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSOTY%MP)
    ELSEIF (IC == GFP_SDOG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YGETRL%MP)
    ELSEIF (IC == GFP_VEG%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVEG%MP)
    ELSEIF (IC == GFP_ISOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVRLAN%MP)
    ELSEIF (IC == GFP_ANOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVRLDI%MP)
    ELSEIF (IC == GFP_SLOR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YSIG%MP)
    ELSEIF (IC == GFP_LSRH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YLZ0H%MP)
    ELSEIF (IC == GFP_GFIS%ICOD .OR. IC == GFP_SFIS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZOROG(IST:IEND)
    ELSEIF (IC == GFP_ACOT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVRLAN%MP)
    ELSEIF (IC == GFP_DPAT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVRLDI%MP)
    ELSEIF (IC == GFP_IVEG%ICOD)  THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YIVEG%MP)
    ELSEIF (IC == GFP_RSMIN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YRSMIN%MP)
    ELSEIF (IC == GFP_ARG%ICOD)   THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YARG%MP)
    ELSEIF (IC == GFP_SAB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YSAB%MP)
    ELSEIF (IC == GFP_D2%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YD2%MP)
    ELSEIF (IC == GFP_LAI%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YLAI%MP)
    ELSEIF (IC == GFP_HV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YHV%MP)
    ELSEIF (IC == GFP_ALS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YALS%MP)
    ELSEIF (IC == GFP_ALV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VV(IST:IEND,YSD_VV%YALV%MP)
    ELSEIF (IC == GFP_IC%ICOD)  THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_RR(IST:IEND,YSP_RR%YRR(3)%MP0)
    ELSEIF (IC == GFP_ALSN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YSG(2)%MP0)
    ELSEIF (IC == GFP_SNDE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_SG(IST:IEND,YSP_SG%YSG(3)%MP0)
    ELSEIF (IC == GFP_BSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YZ0RLF%MP)
    ELSEIF (IC == GFP_BAAL%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YALBSF%MP)
    ELSEIF (IC == GFP_ASEA%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VA(IST:IEND,YSD_VA%YSEA%MP)
    ELSEIF (IC == GFP_ALAN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VA(IST:IEND,YSD_VA%YLAN%MP)
    ELSEIF (IC == GFP_ASOO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VA(IST:IEND,YSD_VA%YSOO%MP)
    ELSEIF (IC == GFP_ADES%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VA(IST:IEND,YSD_VA%YDES%MP)
    ELSEIF (IC == GFP_O3A%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VC(IST:IEND,YSD_VC%YA%MP)
    ELSEIF (IC == GFP_O3B%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VC(IST:IEND,YSD_VC%YB%MP)
    ELSEIF (IC == GFP_O3C%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VC(IST:IEND,YSD_VC%YC%MP)
    ELSEIF (IC == GFP_PADOU%ICOD) THEN
!     first component of vector
!        (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!     where sigma = standard deviation of orography
!           gamma = Anisotropy coefficient of topography
!           alpha = Direction of the principal axis of the topography
      LLCONV=.TRUE.
      LLU=.TRUE.
      LLV=.FALSE.
      ZGAMMA(IST:IEND)=PSD_VF(IST:IEND,YSD_VF%YVRLAN%MP)
      ZALFA(IST:IEND)=PSD_VF(IST:IEND,YSD_VF%YVRLDI%MP)
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,ZGAMMA(:),ZALFA(:),&
       & PFPBUF1(1,JFLD),ZDUMM,PSD_VF(:,YSD_VF%YGETRL%MP))  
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
      ZGAMMA(IST:IEND)=PSD_VF(IST:IEND,YSD_VF%YVRLAN%MP)
      ZALFA(IST:IEND)=PSD_VF(IST:IEND,YSD_VF%YVRLDI%MP)
      CALL CVLANISO(IST,IEND,NPROMA,LLCONV,LLU,LLV,ZGAMMA(:),ZALFA(:),&
       & ZDUMM,PFPBUF1(1,JFLD),PSD_VF(:,YSD_VF%YGETRL%MP))  
      IF (LFPOSHOR) THEN
!       Simulate a "reduced" field :
        DO JI=IST,IEND
          PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)/ZGM(JI)
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_PSRHU%ICOD) THEN
!     Relative surface moisture
      IF (NFPCLI <= 2) THEN
        Z1SWSX=1.0_JPRB/WSXI
        PFPBUF1(IST:IEND,JFLD)=0.5_JPRB*&
         & (1.0_JPRB-COS(RPI*PSP_RR(IST:IEND,YSP_RR%YW%MP0)*Z1SWSX))  
      ELSE
!       ISBA option
        LLHMT=.TRUE.
        CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
         & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
         & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        DO JROF=IST,IEND
          Z1SWSX=1.0_JPRB/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,JFLD)=0.5_JPRB*&
           & (1.0_JPRB-COS(RPI*MIN(PSP_RR(JROF,YSP_RR%YW%MP0)*Z1SWSX,1.0_JPRB)))
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_PCAPG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_CI(IST:IEND,YSP_CI%YCI(1)%MP0)
    ELSEIF (IC == GFP_PCAAG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSP_CI(IST:IEND,YSP_CI%YCI(2)%MP0)

!        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).

    ELSEIF (IC == GFP_LSP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSP%MP)
    ELSEIF (IC == GFP_CP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCP%MP)
!           Total precipitation
    ELSEIF (IC == GFP_TP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSP%MP)+PSD_VD(IST:IEND,YSD_VD%YCP%MP)
    ELSEIF (IC == GFP_SF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSF%MP)
    ELSEIF (IC == GFP_FZRA%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YFZRA%MP)
    ELSEIF (IC == GFP_BLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YBLD%MP)
    ELSEIF (IC == GFP_SSHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSHF%MP)
    ELSEIF (IC == GFP_SLHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSLHF%MP)
    ELSEIF (IC == GFP_MSLD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMSL%MP)
    ELSEIF (IC == GFP_SP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSP%MP)
    ELSEIF (IC == GFP_TCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCC%MP)
    ELSEIF (IC == GFP_10U%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y10U%MP)
    ELSEIF (IC == GFP_10V%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y10V%MP)
    ELSEIF (IC == GFP_10SI%ICOD) THEN
      ZU(IST:IEND) = PSD_VD(IST:IEND,YSD_VD%Y10U%MP)
      ZV(IST:IEND) = PSD_VD(IST:IEND,YSD_VD%Y10V%MP)
      PFPBUF1(IST:IEND,IFLD)=SQRT(ZU(IST:IEND)*ZU(IST:IEND) + ZV(IST:IEND)*ZV(IST:IEND))
    ELSEIF (IC == GFP_2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y2T%MP)
    ELSEIF (IC == GFP_2D%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y2D%MP)
    ELSEIF (IC == GFP_SSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSR%MP)
    ELSEIF (IC == GFP_STR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSTR%MP)
    ELSEIF (IC == GFP_TSR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTSR%MP)
    ELSEIF (IC == GFP_TTR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTTR%MP)
    ELSEIF (IC == GFP_EWSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YEWSS%MP)
    ELSEIF (IC == GFP_NSSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YNSSS%MP)
    ELSEIF (IC == GFP_E%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YE%MP)
    ELSEIF (IC == GFP_PEV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YPEV%MP)
    ELSEIF (IC == GFP_CCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCCC%MP)
    ELSEIF (IC == GFP_LCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLCC%MP)
    ELSEIF (IC == GFP_MCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMCC%MP)
    ELSEIF (IC == GFP_HCC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YHCC%MP)
    ELSEIF (IC == GFP_LGWS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLGWS%MP)
    ELSEIF (IC == GFP_MGWS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMGWS%MP)
    ELSEIF (IC == GFP_GWD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YGWD%MP)
    ELSEIF (IC == GFP_MX2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMX2T%MP)
    ELSEIF (IC == GFP_MN2T%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMN2T%MP)
    ELSEIF (IC == GFP_MX2T3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMX2T6)/2
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%YMX2T6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MN2T3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMN2T6)/2
      PFPBUF1(IST:IEND,IFLD)=MINVAL(PSD_VD(IST:IEND,YSD_VD%YMN2T6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MX2T6%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%YMX2T6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_MN2T6%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=MINVAL(PSD_VD(IST:IEND,YSD_VD%YMN2T6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_RO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YRO%MP)
    ELSEIF (IC == GFP_SRO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSRO%MP)    
    ELSEIF (IC == GFP_SSRO%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSRO%MP)  
    ELSEIF (IC == GFP_NEE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YNEE%MP)
    ELSEIF (IC == GFP_GPP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YGPP%MP)
    ELSEIF (IC == GFP_REC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YREC%MP)
    ELSEIF (IC == GFP_INEE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YINEE%MP)
    ELSEIF (IC == GFP_IGPP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YIGPP%MP)
    ELSEIF (IC == GFP_IREC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YIREC%MP)
    ELSEIF (IC == GFP_ALB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YALB%MP)
    ELSEIF (IC == GFP_IEWSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YIEWSS%MP)
    ELSEIF (IC == GFP_INSSS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YINSSS%MP)
    ELSEIF (IC == GFP_ISSHF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YISSHF%MP)
    ELSEIF (IC == GFP_IE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YIE%MP)
    ELSEIF (IC == GFP_CSF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCSF%MP)
    ELSEIF (IC == GFP_LSF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSSF%MP)
   ELSEIF (IC == GFP_MXTPR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMXTPR%MP)
    ELSEIF (IC == GFP_MNTPR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YMNTPR%MP)
    ELSEIF (IC == GFP_MXTPR3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMXTPR6)/2
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%YMXTPR6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MNTPR3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMNTPR6)/2
      PFPBUF1(IST:IEND,IFLD)=MINVAL(PSD_VD(IST:IEND,YSD_VD%YMNTPR6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MXTPR6%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%YMXTPR6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_MNTPR6%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=MINVAL(PSD_VD(IST:IEND,YSD_VD%YMNTPR6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_LSRR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSRR%MP)
    ELSEIF (IC == GFP_CRR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCRR%MP)
    ELSEIF (IC == GFP_LSSFR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSSFR%MP)
    ELSEIF (IC == GFP_CSFR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCSFR%MP)
    ELSEIF (IC == GFP_PTYPE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YPTYPE%MP)
    ELSEIF (IC == GFP_ILSPF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YILSPF%MP)
    ELSEIF (IC == GFP_Z0F%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YZ0F%MP)
    ELSEIF (IC == GFP_LZ0H%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLZ0H%MP)
    ELSEIF (IC == GFP_TCW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCW%MP)
    ELSEIF (IC == GFP_TCWV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCWV%MP)
    ELSEIF (IC == GFP_TCLW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCLW%MP)
    ELSEIF (IC == GFP_TCIW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCIW%MP)
    ELSEIF (IC == GFP_TCRW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCRW%MP)
    ELSEIF (IC == GFP_TCSW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCSW%MP)
    ELSEIF (IC == GFP_TCSLW%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCSLW%MP)
    ELSEIF (IC == GFP_SSRD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSRD%MP)
    ELSEIF (IC == GFP_STRD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSTRD%MP)
    ELSEIF (IC == GFP_SSRDC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSRDC%MP)
    ELSEIF (IC == GFP_STRDC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSTRDC%MP)
    ELSEIF (IC == GFP_BLH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YBLH%MP)
    ELSEIF (IC == GFP_SUND%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSUND%MP)
    ELSEIF (IC == GFP_TSRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTSRC%MP)
    ELSEIF (IC == GFP_TTRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTTRC%MP)
    ELSEIF (IC == GFP_SSRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSSRC%MP)
    ELSEIF (IC == GFP_STRC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSTRC%MP)
    ELSEIF (IC == GFP_ES%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YES%MP)
    ELSEIF (IC == GFP_SMLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSMLT%MP)
    ELSEIF (IC == GFP_10FG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y10FG%MP)
    ELSEIF (IC == GFP_10FG3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%Y10FG6)/2
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%Y10FG6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_10FG6%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=MAXVAL(PSD_VD(IST:IEND,YSD_VD%Y10FG6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_I10FG%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YI10FG%MP)
    ELSEIF (IC == GFP_LSPF%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLSPF%MP)
    ELSEIF (IC == GFP_VIMD%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YVIMD%MP)
    ELSEIF (IC == GFP_TCO3%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCO3%MP)

!- aerosol optical depths
    ELSEIF (IC == GFP_ODTO%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODTO%MP)
    ELSEIF (IC == GFP_ODSS%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODSS%MP)
    ELSEIF (IC == GFP_ODDU%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODDU%MP)
    ELSEIF (IC == GFP_ODOM%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODOM%MP)
    ELSEIF (IC == GFP_ODBC%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODBC%MP)
    ELSEIF (IC == GFP_ODSU%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODSU%MP)
    ELSEIF (IC == GFP_ODNI%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODNI%MP)
    ELSEIF (IC == GFP_ODAM%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODAM%MP)
    ELSEIF (IC == GFP_ODTO469%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODTO469%MP)
    ELSEIF (IC == GFP_ODTO670%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODTO670%MP)
    ELSEIF (IC == GFP_ODTO865%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODTO865%MP)
    ELSEIF (IC == GFP_ODTO1240%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODTO1240%MP)
    ELSEIF (IC == GFP_ODVFA%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODVFA%MP)
    ELSEIF (IC == GFP_ODVSU%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YODVSU%MP)
!- aerosol (PM) particulate matter 
    ELSEIF (IC == GFP_AEPM1%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YAEPM1%MP)
    ELSEIF (IC == GFP_AEPM25%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YAEPM25%MP)
    ELSEIF (IC == GFP_AEPM10%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YAEPM10%MP)
    ELSEIF (IC == GFP_UVBED%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YUVBED%MP)
    ELSEIF (IC == GFP_UVBEDCS%ICOD ) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YUVBEDCS%MP)

    ELSEIF (ANY(IC == GFP_TCGHG(:)%ICOD)) THEN
       DO JGHG=1,JPGHG
         IF (IC == GFP_TCGHG(JGHG)%ICOD) THEN
           DO IGHG=1,NGHG
             IF(YGHG(IGHG)%IGRBCODE == NGRBGHG(JGHG)) INDEX=IGHG
           ENDDO
           PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCGHG(INDEX)%MP)
         ENDIF
       ENDDO
    ELSEIF (ANY(IC == GFP_TCTRAC(:)%ICOD)) THEN
       DO JTRAC=1,JPTRAC
         IF (IC == GFP_TCTRAC(JTRAC)%ICOD) THEN
           DO ITRAC=1,NTRAC
             IF(YTRAC(ITRAC)%IGRBCODE == NGRBTRAC(JTRAC)) INDEX=ITRAC
           ENDDO
           PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCTRAC(INDEX)%MP)
         ENDIF
       ENDDO
    ELSEIF (ANY(IC == GFP_TCCHEM(:)%ICOD)) THEN
      DO JCHEM=1,NCHEM
        IF (IC == GFP_TCCHEM(JCHEM)%ICOD) THEN
          IF(YCHEM(JCHEM)%IGRIBTC > 0._JPRB )  PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCCHEM(JCHEM)%MP)
        ENDIF
      ENDDO
    ELSEIF (ANY(IC == GFP_TCAERO(:)%ICOD)) THEN
      DO JAERO=1,NACTAERO
        IF (IC == GFP_TCAERO(JAERO)%ICOD) THEN
          IF(YAERO(JAERO)%IGRIBTC > 0._JPRB )  PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTCAERO(JAERO)%MP)
        ENDIF
      ENDDO
    ELSEIF (IC == GFP_CHAR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_WS(IST:IEND,YSD_WS%YCHAR%MP)
    ELSEIF (IC == GFP_SPAR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSPAR%MP)
    ELSEIF (IC == GFP_SUVB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSUVB%MP)
    ELSEIF (IC == GFP_CAPE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCAPE%MP)
    ELSEIF (IC == GFP_CAPES%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCAPES%MP)
    ELSEIF (IC == GFP_SPARC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSPARC%MP)
    ELSEIF (IC == GFP_STINC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSTINC%MP)
    ELSEIF (IC == GFP_SFDIR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSFDIR%MP)
    ELSEIF (IC == GFP_SCDIR%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSCDIR%MP)
    ELSEIF (IC == GFP_CBASE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCBASE%MP)
    ELSEIF (IC == GFP_0DEGL%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y0DEGL%MP)
    ELSEIF (IC == GFP_VISIH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YVISIH%MP)
    ELSEIF (IC == GFP_CIN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCIN%MP)
    ELSEIF (IC == GFP_KINDEX%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YKINDEX%MP)
    ELSEIF (IC == GFP_TTINDEX%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTTINDEX%MP)
    ELSEIF (IC == GFP_CBASEA%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCBASEA%MP)
    ELSEIF (IC == GFP_CTOPC%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YCTOPC%MP)
    ELSEIF (IC == GFP_ZTWETB0%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YZTWETB0%MP)
    ELSEIF (IC == GFP_ZTWETB1%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YZTWETB1%MP)
    ELSEIF (IC == GFP_100U%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y100U%MP)
    ELSEIF (IC == GFP_100V%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y100V%MP)
    ELSEIF (IC == GFP_100SI%ICOD) THEN
      ZU(IST:IEND) = PSD_VD(IST:IEND,YSD_VD%Y100U%MP)
      ZV(IST:IEND) = PSD_VD(IST:IEND,YSD_VD%Y100V%MP)
      PFPBUF1(IST:IEND,IFLD)=SQRT(ZU(IST:IEND)*ZU(IST:IEND) + ZV(IST:IEND)*ZV(IST:IEND))
    ELSEIF (IC == GFP_ZUST%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YZUST%MP)
    ELSEIF (IC == GFP_10NU%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y10NU%MP)
    ELSEIF (IC == GFP_10NV%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%Y10NV%MP)
    ELSEIF (IC == GFP_DNDZN%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YDNDZN%MP)
    ELSEIF (IC == GFP_DNDZA%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YDNDZA%MP)
    ELSEIF (IC == GFP_DCTB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YDCTB%MP)
    ELSEIF (IC == GFP_TPLB%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTPLB%MP)
    ELSEIF (IC == GFP_TPLT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTPLT%MP)
    ELSEIF (IC == GFP_CLBT%ICOD) THEN
!     Cloudy brightness temperatures
      ICLBT = ICLBT + 1
      PFPBUF1(IST:IEND,IFLD)=PSD_SM(IST:IEND,ICLBT,YSD_SM%YCLBT%MP)
    ELSEIF (IC == GFP_CSBT%ICOD) THEN
!     Clear-sky brightness temperatures
      ICSBT = ICSBT + 1
      PFPBUF1(IST:IEND,IFLD)=PSD_SM(IST:IEND,ICSBT,YSD_SM%YCSBT%MP)
    ELSEIF (IVARSU > 0) THEN
!     Compute here !
      PFPBUF1(IST:IEND,IFLD)=0.0_JPRB
    ELSEIF (IEXTR2 > 0) THEN
!     Additional extra physics fields
      PFPBUF1(IST:IEND,IFLD)=PSD_X2(IST:IEND,YSD_X2%YX2(IEXTR2)%MP)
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
    ELSEIF (IC == GFP_CLSG%ICOD.AND.LNEIGE) THEN
!           Stratiform graupel
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLSG)
    ELSEIF (IC == GFP_CCSG%ICOD.AND.LNEIGE) THEN
!           Convective graupel
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLCG)
    ELSEIF (IC == GFP_CLSH%ICOD.AND.LNEIGE) THEN
!           Stratiform hail
      IF(LTFPLS)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLSH)
    ELSEIF (IC == GFP_CCSH%ICOD.AND.LNEIGE) THEN
!           Convective hail
      IF(LTFPLC)THEN
        INFLEV=NFLEVG
      ELSE
        INFLEV=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEV+MFPLCH)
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
    ELSEIF (IC == GFP_CUTO%ICOD) THEN
!           Total drag on U
      IF(LTSTRD)THEN
        INFLEVD=NFLEVG
      ELSE
        INFLEVD=0
      ENDIF
      IF(LTSTRT)THEN
        INFLEVT=NFLEVG
      ELSE
        INFLEVT=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEVD+MSTRDU)+ZGFU(IST:IEND,INFLEVT+MSTRTU)
    ELSEIF (IC == GFP_CVTO%ICOD) THEN
!           Total drag on V
      IF(LTSTRD)THEN
        INFLEVD=NFLEVG
      ELSE
        INFLEVD=0
      ENDIF
      IF(LTSTRT)THEN
        INFLEVT=NFLEVG
      ELSE
        INFLEVT=0
      ENDIF
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,INFLEVD+MSTRDV)+ZGFU(IST:IEND,INFLEVT+MSTRTV)
    ELSEIF (IC == GFP_CE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVL)
    ELSEIF (IC == GFP_CS%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVN)
    ELSEIF (IC == GFP_CT%ICOD  ) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFEVN)+ZGFU(IST:IEND,MFEVL)
    ELSEIF (IC == GFP_CLHE%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCLL)
    ELSEIF (IC == GFP_CLHS%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCLN)
    ELSEIF (IC == GFP_CLHT%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFCLN)+ZGFU(IST:IEND,MFCLL)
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
    ELSEIF (IC == GFP_CDNI%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZGFU(IST:IEND,MFRSDNI)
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
       & (ZXFU(IST:IEND,MXUCLS)*ZGM(IST:IEND))**2+&
       & (ZXFU(IST:IEND,MXVCLS)*ZGM(IST:IEND))**2)  
    ELSEIF (IC == GFP_X2T%ICOD.AND.LHMTO ) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTCLS)
      ELSE
!       Interpolation of T2m-Ts
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXTCLS)-PSP_RR(IST:IEND,YSP_RR%YT%MP0)
      ENDIF
    ELSEIF (IC == GFP_X2SH%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXQCLS)
    ELSEIF (IC == GFP_X2RH%ICOD.AND.LHMTO) THEN
      IF (IANO == 0) THEN
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRHCLS)
      ELSEIF(NFPCLI <= 2) THEN
!       Interpolation of HU2m-HUs
        Z1SWSX=1.0_JPRB/WSXI
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRHCLS)&
         & - 0.5_JPRB*(1.0_JPRB-COS(RPI*PSP_RR(IST:IEND,YSP_RR%YW%MP0)*Z1SWSX))  
      ELSE
!       ISBA option
        LLHMT=.TRUE.
        CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
         & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
         & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        DO JROF=IST,IEND
          Z1SWSX=1.0_JPRB/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,IFLD)=ZXFU(JROF,MXRHCLS)- 0.5_JPRB&
           & *(1.0_JPRB-COS(RPI*MIN(PSP_RR(JROF,YSP_RR%YW%MP0)*Z1SWSX,1.0_JPRB)))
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
    ELSEIF (IC == GFP_XXDIAGH%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXXDIAGH)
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
    ELSEIF (IC == GFP_XLSG%ICOD.AND.LNEIGE) THEN
!     Stratiform graupel
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLSG)
    ELSEIF (IC == GFP_XCSG%ICOD.AND.LNEIGE) THEN
!     Convective graupel
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLCG)
    ELSEIF (IC == GFP_XLSH%ICOD.AND.LNEIGE) THEN
!     Stratiform hail
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLSH)
    ELSEIF (IC == GFP_XCSH%ICOD.AND.LNEIGE) THEN
!     Convective hail
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXPLCH)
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
    ELSEIF (IC == GFP_UCUR%ICOD) THEN
!     u-component of ocean current.
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YUCUR%MP)
    ELSEIF (IC == GFP_VCUR%ICOD) THEN
!     v-component of ocean current.
      PFPBUF1(IST:IEND,IFLD)=PSD_VF(IST:IEND,YSD_VF%YVCUR%MP)
    ELSEIF (IC == GFP_LITOTI%ICOD) THEN
!     Total lightning flash density (instantaneous)
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLITOTI%MP)
    ELSEIF (IC == GFP_LITOTA%ICOD) THEN
!     Total lightning flash density (averaged)
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLITOTA%MP)
    ELSEIF (IC == GFP_LICGI%ICOD) THEN
!     Cloud-to-ground lightning flash density (instantaneous)
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLICGI%MP)
    ELSEIF (IC == GFP_LICGA%ICOD) THEN
!     Cloud-to-ground lightning flash density (averaged)
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YLICGA%MP)
    ELSEIF (IC == GFP_SDSRP%ICOD) THEN
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YSDSRP%MP)

    ELSE
      IF(.NOT.LECMWF)THEN
        CALL HPOSSFX(YDGEOMETRY%YRDIM,CDCONF, KNUMB, KSTGLO, IC, PARFP1 (IFLD), PFPBUF1 (:,IFLD))
      ENDIF
    ENDIF

!   Tensors aspects :
    IORDER=ABS(GFP_PHYDS(IC)%IORDR)
    IF (IORDER == 1) THEN
      PARFP1(IFLD)=-1.0_JPRB
    ELSE
      PARFP1(IFLD)=+1.0_JPRB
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

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HPOS',1,ZHOOK_HANDLE)
END SUBROUTINE HPOS

