SUBROUTINE HPOS(LDFPOSHOR,YDGEOMETRY,YDSURF,YDMODEL,KEND,KSTGLO,KFPCLI,&
 & PSP_SB, PSP_SG, PSP_SL, PSP_RR, PSP_CI, PSD_WS, PSD_VD, PSD_VX,&
 & PSD_VF, PSD_VV, PSD_VP, PSD_VA, PSD_VC, PSD_X2,PSD_SM,&
 & PFPBUF1)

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
!          LDFPOSHOR  : .true. if actual horizontal interpolations
!          KEND       : last  adress in post-processing buffers to read
!          KSTGLO     : global offset (used in message passing version)
!          KFPCLI     : level of climatology usage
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
!    R. El Khatib 17-Aug-2016 Interoperability IFS vs ARPEGE
!    R. El Khatib 09-Sep-2016 More interoperability + cleanings
!    R. El Khatib 20-Sep-2016 Split HPOS too big
!    R. El Khatib 13-Sep-2017 Interoperability Surfex -> ISBA (following Bouyssel, Fischer & Degrauwe, 2017)
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
<<<<<<< HEAD
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK    ,DR_HOOK
USE PARFPOS            , ONLY : JPOSFSU  ,JPOSVX2
USE YOMFPDIM           , ONLY : NFPBFOUT
USE YOMAFN             , ONLY : GFP_PHYDS ,&
=======
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARFPOS  , ONLY : JPOSFSU  ,JPOSVX2
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMPHY   , ONLY : YRPHY
USE YOEPHY   , ONLY : YREPHY
USE YOMDPHY  , ONLY : YRDPHY
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU
USE YOMAFN   , ONLY : GFP_PHYDS ,&
>>>>>>> modifs pour assim globale surfex
 & GFP_LSM  ,GFP_CVL  ,GFP_CVH  ,GFP_TVH  ,GFP_TVL  ,GFP_ARG  ,&
 & GFP_LAIH ,GFP_LAIL ,GFP_SOTY ,GFP_CLK  ,GFP_DL   ,GFP_LMLT ,&
 & GFP_LMLD ,GFP_LBLT ,GFP_LTLT ,GFP_LSHF ,GFP_LICT ,GFP_LICD ,&
 & GFP_GFIS ,GFP_ST   ,GFP_DST  ,GFP_RDST ,GFP_SSW  ,GFP_ISTL3,&
 & GFP_DSW  ,GFP_CSSW ,GFP_CDSW ,GFP_SD   ,GFP_SR   ,GFP_ISTL2,&
 & GFP_AL   ,GFP_EMIS ,GFP_SDOG ,GFP_VEG  ,GFP_ACOT ,GFP_ISTL1,&
 & GFP_DPAT ,GFP_STL1 ,GFP_STL2 ,GFP_STL3 ,GFP_STL4 ,GFP_SST  ,&
 & GFP_SWL1 ,GFP_SWL2 ,GFP_SWL3 ,GFP_SWL4 ,GFP_ISOR ,GFP_CI   ,&
 & GFP_ANOR ,GFP_SLOR ,GFP_LSRH ,GFP_SRC  ,GFP_TTRC ,GFP_ISTL4,&
 & GFP_SKT  ,GFP_LSP  ,GFP_CP   ,GFP_SF   ,GFP_FZRA ,GFP_BLD  ,&
 & GFP_SSHF ,GFP_SLHF ,GFP_MSLD ,GFP_TCC  ,GFP_10U  ,GFP_ASN  ,&
 & GFP_10V  ,GFP_2T   ,GFP_2D   ,GFP_SSR  ,GFP_STR  ,GFP_TSN  ,&
 & GFP_TSR  ,GFP_TTR  ,GFP_EWSS ,GFP_NSSS ,GFP_E    ,GFP_PEV  ,&
 & GFP_TCWV ,GFP_CCC  ,GFP_LCC  ,GFP_MCC  ,GFP_HCC  ,GFP_LGWS ,&
 & GFP_MGWS ,GFP_GWD  ,GFP_MX2T ,GFP_MN2T ,GFP_MX2T3,GFP_MN2T3,&
 & GFP_MX2T6,GFP_MN2T6,GFP_RO   ,GFP_SRO  ,GFP_SSRO ,GFP_SSRC ,&
 & GFP_NEE  ,GFP_GPP  ,GFP_REC  ,GFP_INEE ,GFP_IGPP ,GFP_IREC ,&
 & GFP_ALB  ,GFP_IEWSS,GFP_INSSS,GFP_ISSHF,GFP_IE   ,GFP_RSN  ,&
 & GFP_MXTPR,GFP_MNTPR,GFP_MXTPR3,GFP_MNTPR3,GFP_MXTPR6,GFP_MNTPR6,&
 & GFP_LSRR, GFP_CRR, GFP_LSSFR, GFP_CSFR,GFP_PTYPE,GFP_ILSPF,&
 & GFP_CSF  ,GFP_LSF  ,GFP_Z0F  ,GFP_LZ0H ,GFP_TCW  ,GFP_FDSW ,&
 & GFP_PSRHU,GFP_PADOU,GFP_PADOV,GFP_PCAAG,GFP_PCAPG,GFP_FSSW ,&
 & GFP_FSU  ,GFP_SSRD ,GFP_STRD ,GFP_SSRDC,GFP_STRDC,GFP_SAB  ,&
 & GFP_TCTRAC,GFP_CHAR,GFP_IVEG ,GFP_TP   ,GFP_SP   ,GFP_D2   ,&
 & GFP_SMLT ,GFP_TSRC ,GFP_RSMIN,GFP_TCO3 ,GFP_TCGHG,GFP_TCCHEM,&
 & GFP_LSPF ,GFP_ES   ,GFP_BLH  ,GFP_SNDE ,GFP_CGPP ,GFP_CREC  ,&
 & GFP_BSR  ,GFP_BAAL ,GFP_STRC ,GFP_SUND ,GFP_HV   ,GFP_ALS  ,&
 & GFP_10FG ,GFP_10FG3,GFP_10FG6,GFP_I10FG,GFP_LAN  ,GFP_IDZ0 ,&
 & GFP_ITZ0 ,GFP_VX2  ,GFP_CIN  ,GFP_KINDEX,GFP_TTINDEX,&
 & GFP_CLBT ,GFP_CSBT ,GFP_TCAERO,&
 & GFP_SFIS ,GFP_SPAR ,GFP_SUVB ,GFP_CAPE ,GFP_CAPES,GFP_TCLW ,GFP_TCIW ,&
 & GFP_TCRW ,GFP_TCSW ,GFP_TCSLW,GFP_IC   ,GFP_ALSN ,GFP_ALV  ,&
 & GFP_ASEA ,GFP_ALAN ,GFP_ASOO ,GFP_ADES ,GFP_O3A  ,GFP_O3B  ,&
<<<<<<< HEAD
<<<<<<< HEAD
 & GFP_O3C  ,GFP_SDFOR,GFP_SFDIR,GFP_SCDIR,GFP_CBASE,GFP_0DEGL,GFP_VISIH,GFP_SDSRP,&
 & GFP_CBASEA,GFP_CTOPC,GFP_ZTWETB0,GFP_ZTWETB1,&
=======
=======
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,&
 & MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,&
 & MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,&
 & MXPLCG   ,MXPLSG   ,MXPLCH   ,MXPLSH   ,&
 & MXRSO    ,MXRTH    ,MXNEBT   ,MXUCLS   ,MXVCLS ,&
 & MXNUCLS  ,MXNVCLS  ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXTN     ,&
 & MXCAPE   ,MXMOCON  ,MXCLPH   ,MXUGST   ,MXVGST   ,&
 & MXHUX    ,MXHUN    ,MXXDIAGH ,&
 & MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS  
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_SP   ,TFP_ABS  ,GFP_PHYDS , &
 & GFP_LSM  ,GFP_CVL  ,GFP_CVH  ,GFP_TVH  ,GFP_TVL  , &
 & GFP_LAIH ,GFP_LAIL , GFP_SOTY , &
 & GFP_CLK  ,GFP_DL   ,GFP_LMLT , &
 & GFP_LMLD ,GFP_LBLT ,GFP_LTLT ,GFP_LSHF ,GFP_LICT ,GFP_LICD , &
 & GFP_GFIS ,GFP_ST   ,GFP_DST  ,GFP_RDST ,GFP_SSW  ,GFP_ISTL3, &
 & GFP_DSW  ,GFP_CSSW ,GFP_CDSW ,GFP_SD   ,GFP_SR   ,GFP_ISTL2, &
 & GFP_AL   ,GFP_EMIS ,GFP_SDOG ,GFP_VEG  ,GFP_ACOT ,GFP_ISTL1, &
 & GFP_DPAT ,GFP_STL1 ,GFP_STL2 ,GFP_STL3 ,GFP_STL4 ,GFP_SST  , &
 & GFP_SWL1 ,GFP_SWL2 ,GFP_SWL3 ,GFP_SWL4 ,GFP_ISOR ,GFP_CI   , &
 & GFP_ANOR ,GFP_SLOR ,GFP_LSRH ,GFP_SRC  ,GFP_TTRC ,GFP_ISTL4, &
 & GFP_SKT  ,GFP_LSP  ,GFP_CP   ,GFP_SF   ,GFP_FZRA ,GFP_BLD  ,GFP_RSN  , &
 & GFP_SSHF ,GFP_SLHF ,GFP_MSLD ,GFP_TCC  ,GFP_10U  ,GFP_ASN  , &
 & GFP_10V  ,GFP_2T   ,GFP_2D   ,GFP_SSR  ,GFP_STR  ,GFP_TSN  , &
 & GFP_TSR  ,GFP_TTR  ,GFP_EWSS ,GFP_NSSS ,GFP_E    ,GFP_PEV  , &
 & GFP_TCWV ,GFP_CCC  ,GFP_LCC  ,GFP_MCC  ,GFP_HCC  ,GFP_LGWS , &
 & GFP_MGWS ,GFP_GWD  ,GFP_MX2T ,GFP_MN2T ,GFP_MX2T3,GFP_MN2T3, &
 & GFP_MX2T6,GFP_MN2T6,GFP_RO   ,GFP_SRO  ,GFP_SSRO ,GFP_SSRC , &
 & GFP_NEE  ,GFP_GPP  ,GFP_REC  ,GFP_INEE ,GFP_IGPP ,GFP_IREC , &
 & GFP_XXDIAGH, &
 & GFP_ALB  ,GFP_IEWSS,GFP_INSSS,GFP_ISSHF,GFP_IE   ,GFP_CSMR , &
 & GFP_MXTPR ,GFP_MNTPR ,GFP_MXTPR3,GFP_MNTPR3,GFP_MXTPR6,GFP_MNTPR6, &
 & GFP_LSRR, GFP_CRR, GFP_LSSFR, GFP_CSFR,&
 & GFP_PTYPE,GFP_ILSPF,&
 & GFP_CSF  ,GFP_LSF  ,GFP_Z0F  ,GFP_LZ0H ,GFP_TCW  ,GFP_FDSW , &
 & GFP_PSRHU,GFP_PADOU,GFP_PADOV,GFP_PCAAG,GFP_PCAPG,GFP_FSSW , &
 & GFP_FSU  ,GFP_SSRD ,GFP_STRD ,GFP_SSRDC,GFP_STRDC, &
 & GFP_TCO3 ,GFP_TCGHG,GFP_TCCHEM, &
 & GFP_TCTRAC,GFP_CHAR,GFP_IVEG ,GFP_TP   ,GFP_SP   , &
 & GFP_CLSP ,GFP_CCP  ,GFP_CDUTP,GFP_SMLT ,GFP_TSRC ,GFP_RSMIN, &
 & GFP_CLSS ,GFP_CCSF ,GFP_CLSG ,GFP_CCSG ,GFP_CLSH ,GFP_CCSH , &
 & GFP_CUSS ,GFP_CVSS ,GFP_CSSH ,GFP_ARG  , &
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
 & GFP_CTP  ,GFP_XTCC ,GFP_X10U ,GFP_X10V ,GFP_X10NU,GFP_X10NV, &
 & GFP_X2T  ,GFP_BSR  , &
 & GFP_X2SH ,GFP_X2RH ,GFP_XCCC ,GFP_XHCC ,GFP_XMCC ,GFP_BAAL , &
 & GFP_XLCC ,GFP_XX2T ,GFP_XN2T ,GFP_XCVU ,GFP_CLHT ,GFP_CT   , &
 & GFP_XCVV ,GFP_XCVQ ,GFP_XCVS ,GFP_XTUU ,GFP_XTUV ,GFP_STRC , &
 & GFP_XTUQ ,GFP_XTUS ,GFP_XGDU ,GFP_XGDV ,GFP_XLSP ,GFP_10FG , &
 & GFP_10FG3,GFP_10FG6,GFP_I10FG,GFP_XCP  ,GFP_XLSS ,GFP_XLSG ,GFP_XLSH , &
 & GFP_XCSF ,GFP_XCSG ,GFP_XCSH ,GFP_XSSR ,GFP_XSTR ,GFP_XTTR , &
 & GFP_X10FF,GFP_XCAPE,GFP_XMOCO,GFP_XCLPH,GFP_XTSR ,GFP_LAN  , &
 & GFP_XUGST,GFP_XVGST,GFP_XX2HU,GFP_XN2HU,GFP_IDZ0 , &
 & GFP_ITZ0 ,GFP_INCTX,GFP_INCTN,GFP_INCHX,GFP_INCHN,GFP_VX2  , &
 & GFP_SFIS ,GFP_SPAR ,GFP_SUVB ,GFP_CAPE ,GFP_TCLW ,GFP_TCIW , &
 & GFP_TCRW ,GFP_TCSW ,GFP_CUTO ,GFP_CVTO, GFP_TCSLW, &
 & GFP_ASEA ,GFP_ALAN ,GFP_ASOO ,GFP_ADES ,GFP_O3A  ,GFP_O3B  , &
>>>>>>> modifs pour assim globale surfex
=======
>>>>>>> tailefer_cy42_sfx branch catchup toward 43t2_bf
 & GFP_O3C  ,GFP_SDFOR,GFP_SFDIR,GFP_SCDIR,GFP_CBASE,GFP_0DEGL,GFP_VISIH,&
>>>>>>> modifs pour assim globale surfex
 & GFP_CO2NBF,GFP_CO2OF,GFP_CO2APF,GFP_CO2FIRE,GFP_SPARC,GFP_STINC,GFP_VIMD,&
 & GFP_CH4AG,GFP_CH4F,GFP_ALUVP,GFP_ALUVD,GFP_ALNIP,GFP_ALNID,&
 & GFP_BCBF ,GFP_BCFF ,GFP_BCGF ,GFP_OMBF ,GFP_OMFF ,GFP_OMGF ,&
 & GFP_SO2L ,GFP_SO2H ,GFP_SOGF ,GFP_VOLC ,GFP_VOLE ,GFP_SOA  ,&
 & GFP_DMSO ,GFP_AERDEP,GFP_AERLTS,GFP_AERSCC                 ,&
 & GFP_ODTO ,GFP_ODSS ,GFP_ODDU ,GFP_ODOM ,GFP_ODBC ,GFP_ODSU ,&
 & GFP_ODNI, GFP_ODAM, &
 & GFP_ODTO469 ,GFP_ODTO670 ,GFP_ODTO865 ,GFP_ODTO1240 ,&
 & GFP_ODVFA,GFP_ODVSU,GFP_AEPM1,GFP_AEPM25,GFP_AEPM10 ,&
 & GFP_LAI  ,GFP_Z0H  ,GFP_UCUR,GFP_VCUR,GFP_TRACFLX,&
 & GFP_UVBED,GFP_UVBEDCS ,&
 & GFP_DNDZN,GFP_DNDZA,GFP_DCTB,GFP_TPLB,GFP_TPLT,&
 & GFP_100U,GFP_100V,GFP_10NU,GFP_10NV,GFP_10SI,GFP_100SI,GFP_ZUST, &
 & GFP_LITOTI, GFP_LITOTA, GFP_LICGI, GFP_LICGA
USE YOMFPC   , ONLY : TSRESERV2, TDELTA2, NFPSWI,  RWPITPN, RWPITPX, RSNSTPN, RSNSTPX, RSNSMOD
USE YOMCST   , ONLY : RPI      ,RG
USE YOMSTA   , ONLY : RDTDZ1
USE PTRFP4   , ONLY : YRQGFP
USE YOM_YGFL , ONLY : JPGHG,JPTRAC
USE YOMGRIB  , ONLY : NGRBGHG,NGRBTRAC
USE YOMCLI   , ONLY : SMASK, NTPDES, NTPMER
USE YOMRFPDS , ONLY : MOFPTR
USE YOMRFPB  , ONLY : WSXI, WDXI

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(MODEL)       ,INTENT(IN)    :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCLI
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPBUF1(YDGEOMETRY%YRDIM%NPROMA,NFPBFOUT) 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZTD(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWFC(YDGEOMETRY%YRDIM%NPROMA),ZWPMX(YDGEOMETRY%YRDIM%NPROMA),ZWSAT(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWSMX(YDGEOMETRY%YRDIM%NPROMA), ZIVG(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWWILT(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDUMM(YDGEOMETRY%YRDIM%NPROMA),ZGAMMA(YDGEOMETRY%YRDIM%NPROMA), ZALFA(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGM(YDGEOMETRY%YRDIM%NPROMA), ZOROG(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZECWSAT(YDGEOMETRY%YRDIM%NPROMA), ZECWCAP(YDGEOMETRY%YRDIM%NPROMA), ZECWWILT(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZFSWL(YDMODEL%YRML_PHY_G%YRDPHY%NCSS), ZICEL(YDMODEL%YRML_PHY_G%YRDPHY%NCSS), &
 &  ZRDAT(YDMODEL%YRML_PHY_G%YRDPHY%NCSS),ZTETA_H(YDMODEL%YRML_PHY_G%YRDPHY%NCSS),ZTETA_L(YDMODEL%YRML_PHY_G%YRDPHY%NCSS)
REAL(KIND=JPRB), ALLOCATABLE :: ZRVCOV(:), ZRVROOTSA(:,:), ZRWSATM(:), ZRWPWPM(:), ZRWCAPM(:), ZRVLAI(:), ZRVRSMIN(:)

REAL(KIND=JPRB) :: ZRSMIN_LAI_H, ZRSMIN_LAI_L, ZLAISCAL, ZRSMIN_LAI_IFS, ZRSMIN_LAI_ISBA, ZVEG_ISBA

INTEGER(KIND=JPIM) :: IEXTR2, I3DIM, JVAR, JFLD, IC, JI, IANO, IFLD, IST, &
                    & IBL, ICLBT, ICSBT, JAERO
INTEGER(KIND=JPIM) :: JGHG,IGHG,JTRAC,ITRAC,JCHEM,INDEX,IVTYPES, ISOILTYPE, JCSS, ITVH, ITVL, ISOTY
REAL(KIND=JPRB) :: ZU(YDGEOMETRY%YRDIM%NPROMA), ZV(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZEPS, ZWPI(YDGEOMETRY%YRDIM%NPROMA), ZSNS(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWPL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZSCALWPI(YDGEOMETRY%YRDIM%NPROMA), ZSCALSNS(YDGEOMETRY%YRDIM%NPROMA)

LOGICAL :: LLCONV, LLHMT, LLU, LLV
LOGICAL :: LLSCALWPI, LLSCALSNS

REAL(KIND=JPRB) :: Z1SWSX, ZDTSGDZ, ZPSOL
REAL(KIND=JPRB) :: ZVEGH, ZVEGL, ZTETA_MEAN_H, ZTETA_MEAN_L, ZEVH, ZEVL, ZEVIFS, ZECSWI, ZDELTA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "acsolw.intfb.h"
#include "cvlaniso.intfb.h"

#include "surf_inq.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, &
 & YDDPHY=>YDMODEL%YRML_PHY_G%YRDPHY,YDPHY1=>YDMODEL%YRML_PHY_MF%YRPHY1, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, NTRAC=>YGFL%NTRAC, NACTAERO=>YGFL%NACTAERO, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, YTRAC=>YGFL%YTRAC, YAERO=>YGFL%YAERO, &
 & NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG, &
 & LEPHYS=>YDEPHY%LEPHYS, YSURF=>YDEPHY%YSURF, NCSS=>YDDPHY%NCSS, &
 & YSD_SM=>YDSURF%YSD_SM, YSD_VA=>YDSURF%YSD_VA, YSD_VC=>YDSURF%YSD_VC, &
 & YSD_VD=>YDSURF%YSD_VD, YSD_VF=>YDSURF%YSD_VF, YSD_VP=>YDSURF%YSD_VP, &
 & YSD_VV=>YDSURF%YSD_VV, YSD_VX=>YDSURF%YSD_VX, YSD_WS=>YDSURF%YSD_WS, &
 & YSD_X2=>YDSURF%YSD_X2, YSP_CI=>YDSURF%YSP_CI, YSP_RR=>YDSURF%YSP_RR, &
 & YSP_SB=>YDSURF%YSP_SB, YSP_SG=>YDSURF%YSP_SG, YSP_SL=>YDSURF%YSP_SL, &
 & LMPHYS=>YDPHY%LMPHYS,GCONV=>YDPHY1%GCONV,RD1=>YDPHY1%RD1,NTVGLA=>YDPHY1%NTVGLA)
!     ------------------------------------------------------------------

!*       1. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!     IST     : first adress in post-processing buffers to read

IBL=(KSTGLO-1)/NPROMA+1
IST=1


!*       5. COPY PHYSICAL FIELDS FROM MODEL ARRAYS/WORKFILES TO BUFFER PFPBUF1.
!           ------------------------------------------------------------------

!*       5.1 various preinitializations

ZDTSGDZ=RDTDZ1/RG
ZGM(IST:KEND)=YDGEOMETRY%YRGSGEOM(IBL)%GM(IST:KEND)
ZOROG (1:KEND)=YDGEOMETRY%YROROG(IBL)%OROG (1:KEND)
ZDUMM(1:KEND)=1.0_JPRB
ICLBT=0
ICSBT=0

IF (LEPHYS) THEN
  ! prepare to convert from TESSEL to ISBA
  DO JFLD=1,NFPBFOUT
    IFLD=JFLD
    IC=YRQGFP%ICOD(IFLD)
    IF (IC == GFP_SSW%ICOD .OR. IC == GFP_DSW%ICOD .OR. IC == GFP_VEG%ICOD&
     & .OR. IC == GFP_FSSW%ICOD .OR. IC == GFP_FDSW%ICOD) THEN
      CALL SURF_INQ(YSURF,KNVTYPES=IVTYPES)
      ALLOCATE(ZRVCOV(0:IVTYPES))
      ALLOCATE(ZRVLAI(0:IVTYPES))
      ALLOCATE(ZRVRSMIN(0:IVTYPES))
      ALLOCATE(ZRVROOTSA(NCSS,0:IVTYPES))
      CALL SURF_INQ(YSURF,PRVCOV=ZRVCOV,PRVROOTSA=ZRVROOTSA,PRDAT=ZRDAT,PRVLAI=ZRVLAI,PRVRSMIN=ZRVRSMIN)
      IF (YSD_VF%YSOTY%LSET) THEN
        CALL SURF_INQ(YSURF,KNSOTY=ISOTY)
        ALLOCATE(ZRWPWPM(0:ISOTY))
        ALLOCATE(ZRWCAPM(0:ISOTY))
        ALLOCATE(ZRWSATM(0:ISOTY))
        CALL SURF_INQ(YSURF,PRWPWPM=ZRWPWPM,PRWCAPM=ZRWCAPM,PRWSATM=ZRWSATM)
        IF (NFPSWI > 0) THEN
          DO JI=IST,KEND
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            ZECWWILT(JI)=ZRWPWPM(ISOILTYPE)
            ZECWCAP(JI)=ZRWCAPM(ISOILTYPE)
          ENDDO
        ELSE
          DO JI=IST,KEND
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            ZECWWILT(JI)=ZRWPWPM(ISOILTYPE)
            ZECWSAT(JI) =ZRWSATM(ISOILTYPE)
          ENDDO
        ENDIF
        DEALLOCATE(ZRWCAPM)
        DEALLOCATE(ZRWSATM)
        DEALLOCATE(ZRWPWPM)
      ELSE
        ZECWWILT(IST:KEND)=0.171_JPRB ! conventional wilting point for TESSEL ?
        ZECWSAT(IST:KEND)=0.472_JPRB ! conventional field capacity for TESSEL ?
      ENDIF
      EXIT
    ENDIF
  ENDDO
  ! Notice : the value anterior to June 2000 = 1._JPRB/ZRDAT(1) is not supported here
  ! The variable below is used to keep the history of the code
  ZPSOL=1._JPRB
ENDIF

ZEPS=EPSILON(1._JPRB)*1000._JPRB
IF (LMPHYS) THEN
  ! prepare to convert from SURFEX to ISBA
  LLSCALWPI=(RWPITPX-RWPITPN > ZEPS)
  IF (LLSCALWPI) THEN
    IF (YSP_SB%YT%LSET.AND.NCSS>=1) THEN
      ZSCALWPI(IST:KEND)=(0.5_JPRB+0.5_JPRB*COS(RPI*(MAX(RWPITPN,MIN(PSP_SB(IST:KEND,1,YSP_SB%YT%MP0),RWPITPX))-RWPITPN)/(RWPITPX-RWPITPN)))
    ELSE
      CALL ABOR1('HPOS : Tp IS NEEDED FOR CORRECTION SURFEX -> ISBA !')
    ENDIF
  ENDIF
  LLSCALSNS=(RSNSTPX-RSNSTPN > ZEPS .AND. ABS(RSNSMOD-1._JPRB) > ZEPS)
  IF (LLSCALSNS) THEN
    IF (YSP_SB%YT%LSET.AND.NCSS>=1) THEN
      ZSCALSNS(IST:KEND)=(0.5_JPRB+0.5_JPRB*COS(RPI*(MAX(RSNSTPN,MIN(PSP_SB(IST:KEND,1,YSP_SB%YT%MP0),RSNSTPX))-RSNSTPN)/(RSNSTPX-RSNSTPN)))
    ELSE
      CALL ABOR1('HPOS : Tp IS NEEDED FOR CORRECTION SURFEX -> ISBA !')
    ENDIF
  ENDIF
ELSE
  LLSCALWPI=.FALSE.
  LLSCALSNS=.FALSE. 
ENDIF


!*       5.2 Fill buffer.

! preset to zero because fields can be unknown to the post-processing
PFPBUF1(:,:)=0.0_JPRB

IEXTR2=0

DO JFLD=1,NFPBFOUT

  IFLD=JFLD
  IC=YRQGFP%ICOD(IFLD)

  IF (LDFPOSHOR.OR.KFPCLI > 0) THEN
    IANO=GFP_PHYDS(IC)%IANO
  ELSE
    ! No interpolation nor change of physiography <=> only buffers transfers
    IANO=0
  ENDIF

    IF   (IC == GFP_LSM%ICOD .OR.(IC == GFP_LAN%ICOD .AND. KFPCLI == 0)) THEN
      IF (YSD_VF%YLSM%LSET) THEN
      ! Land-sea mask
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YLSM%MP)
      ELSEIF (MOFPTR(GFP_LSM%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING LAND-SEA MASK IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_RDST%ICOD) THEN
      IF (LMPHYS.AND.YSP_RR%YT%LSET) THEN
        ! Interpolated surface temperature
        PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YT%MP0)
      ELSEIF (LEPHYS.AND.YSP_SB%YT%LSET.AND.NCSS>=1) THEN
        ! Interpolated TsLev1
        PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YT%MP0)
      ENDIF
    ELSEIF (IC == GFP_ST%ICOD .OR. (IC == GFP_SST%ICOD.AND..NOT.YSD_VF%YSST%LSET)) THEN
      ! Ts or pseudo-SST
      IF (LMPHYS.AND.YSP_RR%YT%LSET) THEN
        ! Surface temperature
        IF (IANO == 0.OR.KFPCLI <=2) THEN
          ! Interpolation of Ts
          PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YT%MP0)
        ELSEIF (YSD_VX%YTSC%LSET .AND. YSD_VX%YORO%LSET) THEN
          ! Interpolation of the anomaly Ts-Ts*
          DO JI=IST,KEND
            PFPBUF1(JI,IFLD)=PSP_RR(JI,YSP_RR%YT%MP0)-PSD_VX(JI,YSD_VX%YTSC%MP)&
             & -ZDTSGDZ*(ZOROG(JI)-PSD_VX(JI,YSD_VX%YORO%MP))  
          ENDDO
        ELSE
          CALL ABOR1('HPOS : MISSING FIELDS TO COMPUTE TS ANOMALY')
        ENDIF
      ELSEIF (LEPHYS.AND.YSP_SB%YT%LSET.AND.NCSS>=1) THEN
        ! TsLev1
        IF (IANO == 0.OR.KFPCLI <=2) THEN
          ! Interpolation of TsLev1
          PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YT%MP0)
        ELSEIF (YSD_VX%YTSC%LSET .AND. YSD_VX%YORO%LSET) THEN
          ! Interpolation of the anomaly Ts-Ts*
          DO JI=IST,KEND
            PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YT%MP0)-PSD_VX(JI,YSD_VX%YTSC%MP)&
             & -ZDTSGDZ*(ZOROG(JI)-PSD_VX(JI,YSD_VX%YORO%MP))  
          ENDDO
        ELSE
          CALL ABOR1('HPOS : MISSING FIELDS TO COMPUTE TSLEV1 ANOMALY')
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_SST%ICOD .AND. YSD_VF%YSST%LSET) THEN
      ! True SST (ECMWF)
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSST%MP)

      !        ECMWF extra fields (CNSKT to CNDPAT).

    ELSEIF (IC == GFP_SKT%ICOD .AND.YSP_RR%YT%LSET) THEN
      !  Interpolation of skin temp.
      PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YT%MP0)
    ELSEIF (IC == GFP_STL1%ICOD) THEN
      !  Interpolation of TsLev1
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL2%ICOD) THEN
      !  Interpolation of TsLev2
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,2,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL3%ICOD ) THEN
      !  Interpolation of TsLev3
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,3,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_STL4%ICOD ) THEN
      !  Interpolation of TsLev4
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,4,YSP_SB%YT%MP0)
    ELSEIF (IC == GFP_SRC%ICOD .AND.YSP_RR%YW%LSET ) THEN
      !  Interpolation of SRC
      PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YW%MP0)
    ELSEIF (IC == GFP_SWL1%ICOD ) THEN
      !  Interpolation of SWLev1
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL2%ICOD ) THEN
      !  Interpolation of SWLev2
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,2,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL3%ICOD ) THEN
      !  Interpolation of SWLev3
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,3,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_SWL4%ICOD ) THEN
      !  Interpolation of SWLev4
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,4,YSP_SB%YQ%MP0)
    ELSEIF (IC == GFP_ISTL1%ICOD ) THEN
      !  Interpolation of ISTLev1
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL2%ICOD ) THEN
      !  Interpolation of ISTLev2
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,2,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL3%ICOD ) THEN
      !  Interpolation of ISTLev3
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,3,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_ISTL4%ICOD ) THEN
      !  Interpolation of ISTLev4
      PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,4,YSP_SB%YTL%MP0)
    ELSEIF (IC == GFP_CI%ICOD ) THEN
      !  Interpolation of ice cover.                                
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCI%MP)
    ELSEIF (IC == GFP_CVL%ICOD ) THEN
      !  Interpolation of CVL.                                
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCVL%MP)
    ELSEIF (IC == GFP_CVH%ICOD ) THEN
      !  Interpolation of CVH.                                
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCVH%MP)
    ELSEIF (IC == GFP_TVL%ICOD ) THEN
      !  Interpolation of TVL.                                
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YTVL%MP)
    ELSEIF (IC == GFP_TVH%ICOD ) THEN
      !  Interpolation of TVH.                                
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YTVH%MP)
    ELSEIF (IC == GFP_TSN%ICOD ) THEN
      !  Interpolation of snow temperature
      PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YT%MP0)
    ELSEIF (IC == GFP_ASN%ICOD ) THEN
      !  Interpolation of snow albedo.                                
      PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YA%MP0)
    ELSEIF (IC == GFP_RSN%ICOD.AND.YSP_SG%YR%LSET) THEN
      !  Interpolation of snow density.                                
      IF (LMPHYS) THEN
        ! Snow density (adimensional : in kg/kg)
        PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YR%MP0)*1000._JPRB
      ELSEIF (LEPHYS) THEN
      ! Snow mass per unit of volume in kg.m-3
        PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YR%MP0)
      ENDIF
    ELSEIF (IC == GFP_LICT%ICOD ) THEN
      !  Interpolation of lake ice-layer T.                                
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLICT%MP0)     
    ELSEIF (IC == GFP_LTLT%ICOD ) THEN
      !  Interpolation of lake total-layer T.                     
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLTLT%MP0)
    ELSEIF (IC == GFP_LMLT%ICOD ) THEN
      !  Interpolation of lake mixed-layer T.                     
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLMLT%MP0)
    ELSEIF (IC == GFP_LBLT%ICOD ) THEN
      !  Interpolation of lake bottom-layer T.                      
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLBLT%MP0)
    ELSEIF (IC == GFP_LSHF%ICOD ) THEN
      !  Interpolation of lake shape factor                                
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLSHF%MP0)
    ELSEIF (IC == GFP_LICD%ICOD ) THEN
      !  Interpolation of lake ice depth                                
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLICD%MP0)
    ELSEIF (IC == GFP_LMLD%ICOD ) THEN
      !  Interpolation of lake mixed-layer depth
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLMLD%MP0)
    ELSEIF (IC == GFP_DST%ICOD .AND. YSP_SB%YT%LSET.AND.NCSS>=1) THEN
      IF (LMPHYS) THEN
        ZTD(IST:KEND)=PSP_SB(IST:KEND,1,YSP_SB%YT%MP0)
        IF (IANO==0) THEN
          ! Interpolation of Tp
          PFPBUF1(IST:KEND,IFLD)=ZTD(IST:KEND)
        ELSEIF(KFPCLI <= 2 .AND. YSP_RR%YT%LSET) THEN
          ! Interpolation of Tp-Ts
          PFPBUF1(IST:KEND,IFLD)=ZTD(IST:KEND)-PSP_RR(IST:KEND,YSP_RR%YT%MP0)
        ELSEIF (YSD_VX%YTPC%LSET.AND.YSD_VX%YORO%LSET) THEN
          ! Interpolation of Tp-Tp*
          PFPBUF1(IST:KEND,IFLD)=ZTD(IST:KEND)-PSD_VX(IST:KEND,YSD_VX%YTPC%MP)&
           & -ZDTSGDZ*(ZOROG(IST:KEND)-PSD_VX(IST:KEND,YSD_VX%YORO%MP))  
        ELSE
          CALL ABOR1('HPOS : SOMETHING IS MISSING FOR THE INTERPOLATION OF TD')
        ENDIF
      ELSEIF (LEPHYS) THEN
        IF (NFPSWI==0.AND.NCSS>=4) THEN
          ! Mean of TSL3 and TSL4
          ZTD(IST:KEND)=(PSP_SB(IST:KEND,3,YSP_SB%YT%MP0)+PSP_SB(IST:KEND,4,YSP_SB%YT%MP0))*0.5_JPRB
        ELSEIF(NCSS>=3) THEN
          ! Mean of TSL2 and TSL3
          ZTD(IST:KEND)=(PSP_SB(IST:KEND,2,YSP_SB%YT%MP0)+PSP_SB(IST:KEND,3,YSP_SB%YT%MP0))*0.5_JPRB
        ELSE
          CALL ABOR1('HPOS : NCSS TOO SMALL')
        ENDIF
        IF (IANO==0) THEN
          ! Interpolation of Tp
          PFPBUF1(IST:KEND,IFLD)=ZTD(IST:KEND)
        ELSE
          ! Interpolation of Tp-Ts with Ts=Tslev1
          PFPBUF1(IST:KEND,IFLD)=ZTD(IST:KEND)-PSP_SB(IST:KEND,1,YSP_SB%YT%MP0)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_SSW%ICOD) THEN
      IF (LMPHYS.AND.YSP_RR%YW%LSET) THEN
        IF (IANO == 0) THEN
          ! Interpolation of Ws
          DO JI=IST,KEND
            PFPBUF1(JI,IFLD)=PSP_RR(JI,YSP_RR%YW%MP0)
          ENDDO
        ELSE
          IF (YSD_VV%YARG%LSET.AND.YSD_VV%YD2%LSET.AND.YSD_VV%YSAB%LSET) THEN
            ! Compute Wsmax 
            LLHMT=.FALSE.
            IF (YSD_VX%YLSM%LSET.AND.YSD_VX%YIVEG%LSET.AND.&
               & .NOT.(YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET)) THEN
              ! Use extra land-sea mask and vegetation index (SURFEX case)
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSEIF (YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET) THEN
              ! Current ISBA case
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSE
              ZWSMX(IST:KEND)=WSXI
            ENDIF
          ELSE
            ZWSMX(IST:KEND)=WSXI
          ENDIF
          IF (KFPCLI <= 2) THEN
            ! Interpolation of relative value Ws/Wsmax
            PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YW%MP0)/ZWSMX(IST:KEND)
          ELSEIF (YSD_VX%YPWS%LSET) THEN
            ! Interpolation of the anomaly of Ws/Wsmax 
            PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YW%MP0)/ZWSMX(IST:KEND)&
             & -PSD_VX(IST:KEND,YSD_VX%YPWS%MP)  
          ELSE
            CALL ABOR1('HPOS : MISSING CLIM. RELATIVE SOIL WATER CONTENT')
          ENDIF
        ENDIF
      ELSEIF(LEPHYS.AND.YSP_SB%YQ%LSET.AND.YSD_VF%YSOTY%LSET.AND.NCSS >= 1) THEN
        IF (IANO==0) THEN
          CALL ABOR1('HPOS : Surface water content needs IANO /= or LDFPOSHOR or KFPCLI > 0')
        ELSEIF (NFPSWI == 0) THEN
          ! Relative soil water content
          DO JI=IST,KEND
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            IF (ISOILTYPE==0) THEN
              PFPBUF1(JI,IFLD)=ZPSOL
            ELSE
              PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YQ%MP0)*ZPSOL/ZECWSAT(JI)
            ENDIF
          ENDDO
        ELSE
          ! Soil Wetness Index
          PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YQ%MP0)*ZPSOL/ZECWCAP(IST:KEND)
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_DSW%ICOD) THEN
      IF (LMPHYS.AND.YSP_SB%YQ%LSET.AND.NCSS>=1) THEN
        IF (LLSCALWPI.AND.YSP_SB%YTL%LSET) THEN
          ZWPL(IST:KEND)=PSP_SB(IST:KEND,1,YSP_SB%YQ%MP0)+(1._JPRB-ZSCALWPI(IST:KEND))*PSP_SB(IST:KEND,1,YSP_SB%YTL%MP0)
        ELSE
          ZWPL(IST:KEND)=PSP_SB(IST:KEND,1,YSP_SB%YQ%MP0)
        ENDIF
        IF (LLSCALSNS.AND.YSP_SG%YF%LSET) THEN
          ZSNS(IST:KEND)=PSP_SG(IST:KEND,YSP_SG%YF%MP0)*(MIN(1._JPRB,ZSCALSNS(IST:KEND)/(1._JPRB+PSP_SG(IST:KEND,YSP_SG%YF%MP0)/RSNSMOD)))
          ! No correction on sea ice
          IF (YSD_VV%YIVEG%LSET) THEN
            DO JI=IST,KEND
              IF (NINT(PSD_VV(JI,YSD_VV%YIVEG%MP)) == NTVGLA ) THEN
                ZSNS(JI)=PSP_SG(JI,YSP_SG%YF%MP0)
              ENDIF
            ENDDO
          ELSEIF (YSD_VX%YIVEG%LSET) THEN
            DO JI=IST,KEND
              IF (NINT(PSD_VX(JI,YSD_VX%YIVEG%MP)) == NTVGLA ) THEN
                ZSNS(JI)=PSP_SG(JI,YSP_SG%YF%MP0)
              ENDIF
            ENDDO
          ENDIF
          ZWPL(IST:KEND)=ZWPL(IST:KEND) + PSP_SG(IST:KEND,YSP_SG%YF%MP0) - ZSNS(IST:KEND)
        ENDIF
        IF (IANO == 0) THEN
          ! Interpolation of Wd
          PFPBUF1(IST:KEND,IFLD)=ZWPL(IST:KEND)
        ELSE
          ! Compute Wdmax
          IF (YSD_VV%YARG%LSET.AND.YSD_VV%YD2%LSET.AND.YSD_VV%YSAB%LSET) THEN
            LLHMT=.FALSE.
            IF (YSD_VX%YLSM%LSET.AND.YSD_VX%YIVEG%LSET.AND.&
               & .NOT.(YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET)) THEN
              ! Use extra land-sea mask and vegetation index (SURFEX case)
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSEIF (YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET) THEN
              ! Current ISBA case
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSE
              ZWPMX(IST:KEND)=WDXI
            ENDIF
          ELSE
            ZWPMX(IST:KEND)=WDXI
          ENDIF
          IF (KFPCLI <= 2) THEN
            ! Interpolation of relative value Wd/Wdmax
            PFPBUF1(IST:KEND,IFLD)=ZWPL(IST:KEND)/ZWPMX(IST:KEND)
          ELSEIF (YSD_VX%YPWP%LSET) THEN
            ! Interpolation of the anomaly of Wd/Wdmax
            PFPBUF1(IST:KEND,IFLD)=ZWPL(IST:KEND)/ZWPMX(IST:KEND)&
             & -PSD_VX(IST:KEND,YSD_VX%YPWP%MP)
          ELSE
            CALL ABOR1('HPOS : MISSING CLIM. RELATIVE DEEP SOIL WATER CONTENT')
          ENDIF
        ENDIF
      ELSEIF(LEPHYS.AND.YSP_SB%YQ%LSET.AND.YSP_SB%YT%LSET.AND.YSD_VF%YSOTY%LSET.AND.NCSS>=1) THEN
        IF (NFPSWI==2) THEN
          IF (YSD_VX%YARG%LSET.AND.YSD_VX%YXD2%LSET.AND.YSD_VX%YSAB%LSET.AND.&
            & YSD_VX%YRSMIN%LSET.AND. YSD_VX%YLAI%LSET.AND.YSD_VX%YVEG%LSET.AND.&
            & YSD_VF%YLSM%LSET) THEN
            ! "binary" index to compute the soil water/ice content from TESSEL to ISBA
            DO JI=IST,KEND
              IF (PSD_VF(JI,YSD_VF%YLSM%MP) > SMASK) THEN
                ZIVG(JI)=NTPDES
              ELSE
                ZIVG(JI)=NTPMER
              ENDIF
            ENDDO
            LLHMT=.FALSE.
            CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VX(:,YSD_VX%YARG%MP),PSD_VX(:,YSD_VX%YXD2%MP),&
             & PSD_VF(:,YSD_VF%YLSM%MP),ZIVG(:),PSD_VX(:,YSD_VX%YSAB%MP),LLHMT,&
             & ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
          ELSE
            CALL ABOR1('HPOS : MISSING FIELDS FOR LAI SCALING')
          ENDIF
        ENDIF
        DO JI=IST,KEND
          IF (IANO==0) THEN
            CALL ABOR1('HPOS : deep soil water content needs IANO /= or LDFPOSHOR or KFPCLI > 0')
          ELSEIF (NFPSWI == 0) THEN
            ! Ponderated mean value of relative deep soil water content
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            IF (ISOILTYPE==0) THEN
              PFPBUF1(JI,IFLD)=ZPSOL
            ELSE
              DO JCSS = 1,NCSS
                ZFSWL(JCSS) = PSP_SB(JI,JCSS,YSP_SB%YQ%MP0)*ZRDAT(JCSS)*ZPSOL
              ENDDO
              PFPBUF1(JI,IFLD)=SUM(ZFSWL(:))/ZECWSAT(JI)/SUM(ZRDAT(1:NCSS))
            ENDIF
          ELSE
            IF (YSD_VF%YCVL%LSET.AND.YSD_VF%YCVH%LSET.AND.&
             &  YSD_VF%YTVL%LSET.AND.YSD_VF%YTVH%LSET.AND.YSD_VF%YLSM%LSET) THEN
              IF (PSD_VF(JI,YSD_VF%YLSM%MP) > SMASK) THEN
                DO JCSS = 1,NCSS
                  IF (PSP_SB(JI,JCSS,YSP_SB%YT%MP0) > (TSRESERV2+TDELTA2)) THEN
                    ZICEL(JCSS) = 0.0_JPRB
                  ELSEIF (PSP_SB(JI,JCSS,YSP_SB%YT%MP0) < (TSRESERV2-TDELTA2)) THEN
                    ZICEL(JCSS)=1.0_JPRB
                  ELSE
                    ZDELTA=RPI*(PSP_SB(JI,JCSS,YSP_SB%YT%MP0)-TSRESERV2)/(2.0_JPRB*TDELTA2)
                    ZICEL(JCSS) = 0.5_JPRB * (1.0_JPRB - SIN(ZDELTA))
                  ENDIF
                ENDDO
                ITVH=NINT(PSD_VF(JI,YSD_VF%YTVH%MP))
                ITVL=NINT(PSD_VF(JI,YSD_VF%YTVL%MP))
                DO JCSS = 1,NCSS
                  ! Liquid water on each layer
                  ZFSWL(JCSS) = (1.0_JPRB-ZICEL(JCSS))*PSP_SB(JI,JCSS,YSP_SB%YQ%MP0)*ZPSOL
                  ! Pseudo evaporation of vegetation (high and low)
                  ZTETA_H(JCSS)=MAX(ZFSWL(JCSS),ZECWWILT(JI))*ZRVROOTSA(JCSS,ITVH)
                  ZTETA_L(JCSS)=MAX(ZFSWL(JCSS),ZECWWILT(JI))*ZRVROOTSA(JCSS,ITVL)
                ENDDO
                ZTETA_MEAN_H=SUM(ZTETA_H(:))
                ZTETA_MEAN_L=SUM(ZTETA_L(:))
                IF (ZTETA_MEAN_H > ZECWCAP(JI)) THEN
                  ZEVH = 1.0_JPRB
                ELSEIF (ZTETA_MEAN_H > ZECWWILT(JI)) THEN
                  ZEVH = (ZTETA_MEAN_H - ZECWWILT(JI))/(ZECWCAP(JI) - ZECWWILT(JI))
                ELSE
                  ZEVH = 0.0_JPRB
                ENDIF
                IF (ZTETA_MEAN_L > ZECWCAP(JI)) THEN
                  ZEVL = 1.0_JPRB
                ELSEIF (ZTETA_MEAN_L > ZECWWILT(JI)) THEN
                  ZEVL = (ZTETA_MEAN_L - ZECWWILT(JI))/(ZECWCAP(JI) - ZECWWILT(JI))
                ELSE
                  ZEVL = 0.0_JPRB
                ENDIF
                IF (ZFSWL(1) > ZECWCAP(JI)) THEN
                  ZECSWI = 1.0_JPRB
                ELSEIF (ZFSWL(1) > ZECWWILT(JI)) THEN
                  ZECSWI= ((ZFSWL(1))-ZECWWILT(JI))/(ZECWCAP(JI)-ZECWWILT(JI))
                ELSE
                  ZECSWI = 0.0_JPRB
                ENDIF
                ! Total pseudo evaporation IFS
                ! Land-sea mask is considered in this formula as land proportion, used to take into account the bare soil
                ZVEGH=PSD_VF(JI,YSD_VF%YCVH%MP)*ZRVCOV(ITVH)
                ZVEGL=PSD_VF(JI,YSD_VF%YCVL%MP)*ZRVCOV(ITVL)
                ZEVIFS = (ZVEGH*ZEVH+ZVEGL*ZEVL+(PSD_VF(JI,YSD_VF%YLSM%MP)-ZVEGH-ZVEGL)*ZECSWI)/PSD_VF(JI,YSD_VF%YLSM%MP)
                IF (NFPSWI == 1) THEN
                  PFPBUF1(JI,IFLD)=ZEVIFS
                ELSE
                  IF ( PSD_VX(JI,YSD_VX%YLAI%MP)==0._JPRB .OR. PSD_VX(JI,YSD_VX%YRSMIN%MP)==0._JPRB .OR.&
                   &   ZRVLAI(ITVH)==0._JPRB  .OR. ZRVLAI(ITVL)==0._JPRB .OR.&
                   &   ZVEGH+ZVEGL == 0._JPRB) THEN
                     ZLAISCAL = 1.0_JPRB
                   ELSE
                     ZRSMIN_LAI_H = ZRVRSMIN(ITVH)/ZRVLAI(ITVH)
                     ZRSMIN_LAI_L = ZRVRSMIN(ITVL)/ZRVLAI(ITVL)
                     ZRSMIN_LAI_IFS = (ZRSMIN_LAI_H * ZVEGH + ZRSMIN_LAI_L * ZVEGL ) / (ZVEGH + ZVEGL)
                     ZRSMIN_LAI_ISBA = PSD_VX(JI,YSD_VX%YRSMIN%MP) / PSD_VX(JI,YSD_VX%YLAI%MP)
                     ZLAISCAL = ZRSMIN_LAI_IFS / ZRSMIN_LAI_ISBA
                   ENDIF
                   ZVEG_ISBA=PSD_VX(JI,YSD_VX%YVEG%MP)
                   PFPBUF1(JI,IFLD)= (ZEVIFS*(ZWFC(JI)-ZWWILT(JI)) + ZLAISCAL*ZVEG_ISBA*ZWWILT(JI))*ZWFC(JI) /&
                    &( ZVEG_ISBA*ZWFC(JI)*(ZLAISCAL-1._JPRB) + ZWFC(JI) + (ZVEG_ISBA-1._JPRB)*ZWWILT(JI)  )
                ENDIF
              ELSE
                PFPBUF1(JI,IFLD)=1._JPRB
              ENDIF
            ELSE
              CALL ABOR1('HPOS : MISSING FIELDS IF YCVL OR YCVH OR YTVL OR YTVH OR YLSM')
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ELSEIF (IC == GFP_FSSW%ICOD) THEN
      IF (LMPHYS .AND. YSP_RR%YIC%LSET) THEN
        IF (IANO == 0) THEN
        ! Interpolation of Wsf
          PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YIC%MP0)
        ELSE
          ! Interpolation of Wsf/Wsmax
          IF (YSD_VV%YARG%LSET.AND.YSD_VV%YD2%LSET.AND.YSD_VV%YSAB%LSET) THEN
            LLHMT=.FALSE.
            IF (YSD_VX%YLSM%LSET.AND.YSD_VX%YIVEG%LSET.AND.&
               & .NOT.(YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET)) THEN
              ! Use extra land-sea mask and vegetation index (SURFEX case)
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSEIF (YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET) THEN
              ! Current ISBA case
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSE
              ZWSMX(IST:KEND)=WSXI
            ENDIF
          ELSE
            ZWSMX(IST:KEND)=WSXI
          ENDIF
          PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YIC%MP0)/ZWSMX(IST:KEND)
        ENDIF
      ELSEIF(LEPHYS.AND.YSP_SB%YQ%LSET.AND.NCSS >= 1) THEN
        IF (IANO==0) THEN
          CALL ABOR1('HPOS : Surface frost needs IANO /= or LDFPOSHOR or KFPCLI > 0')
        ELSEIF (NFPSWI == 0) THEN
          ! Computed from Relative soil water content
          DO JI=IST,KEND
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            IF (ISOILTYPE==0) THEN
              PFPBUF1(JI,IFLD)=ZPSOL
            ELSE
              PFPBUF1(JI,IFLD)=PSP_SB(JI,1,YSP_SB%YQ%MP0)*ZPSOL/ZECWSAT(JI)
            ENDIF
          ENDDO
        ELSE
          ! Soil Wetness Index
          PFPBUF1(IST:KEND,IFLD)=PSP_SB(IST:KEND,1,YSP_SB%YQ%MP0)*ZPSOL/ZECWCAP(IST:KEND)
        ENDIF
      ELSE
        ! No surface frost
        PFPBUF1(IST:KEND,IFLD)=0._JPRB
      ENDIF
    ELSEIF (IC == GFP_FDSW%ICOD) THEN
      IF (LMPHYS.AND.YSP_SB%YTL%LSET.AND.NCSS>=1) THEN
        IF (LLSCALWPI) THEN
          ZWPI(IST:KEND)=PSP_SB(IST:KEND,1,YSP_SB%YTL%MP0)*ZSCALWPI(IST:KEND)
        ELSE
          ZWPI(IST:KEND)=PSP_SB(IST:KEND,1,YSP_SB%YTL%MP0)
        ENDIF
        IF (IANO == 0) THEN
          ! Interpolation of Wdf
          PFPBUF1(IST:KEND,IFLD)=ZWPI(IST:KEND)
        ELSE
          ! Interpolation of Wdf/Wdmax
          IF (YSD_VV%YARG%LSET.AND.YSD_VV%YD2%LSET.AND.YSD_VV%YSAB%LSET) THEN
            LLHMT=.FALSE.
            IF (YSD_VX%YLSM%LSET.AND.YSD_VX%YIVEG%LSET.AND.&
               & .NOT.(YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET)) THEN
              ! Use extra land-sea mask and vegetation index (SURFEX case)
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VX(:,YSD_VX%YLSM%MP),PSD_VX(:,YSD_VX%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSEIF (YSD_VF%YLSM%LSET.AND.YSD_VV%YIVEG%LSET) THEN
              ! Current ISBA case
              CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
               & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
               & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            ELSE
              ZWPMX(IST:KEND)=WDXI
            ENDIF
          ELSE
            ZWPMX(IST:KEND)=WDXI
          ENDIF
          PFPBUF1(IST:KEND,IFLD)=ZWPI(IST:KEND)/ZWPMX(IST:KEND)
        ENDIF
      ELSEIF(LEPHYS.AND.YSP_SB%YQ%LSET.AND.YSD_VF%YSOTY%LSET.AND.NCSS>=1) THEN
        DO JI=IST,KEND
          IF (IANO==0) THEN
            CALL ABOR1('HPOS : Deep soil frost needs IANO /= or LDFPOSHOR or KFPCLI > 0')
          ELSEIF (NFPSWI == 0) THEN
          ! Computed from Relative deep soil water content
            ISOILTYPE=NINT(PSD_VF(JI,YSD_VF%YSOTY%MP))
            IF (ISOILTYPE==0) THEN
              PFPBUF1(JI,IFLD)=ZPSOL
            ELSE
              DO JCSS = 1,NCSS
                ZFSWL(JCSS) = PSP_SB(JI,JCSS,YSP_SB%YQ%MP0)*ZRDAT(JCSS)*ZPSOL
              ENDDO
              PFPBUF1(JI,IFLD)=SUM(ZFSWL(:))/ZECWSAT(JI)/SUM(ZRDAT(1:NCSS))
            ENDIF
          ELSE
            IF (YSP_SB%YT%LSET) THEN
              DO JCSS = 1,NCSS
                IF (PSP_SB(JI,JCSS,YSP_SB%YT%MP0) > (TSRESERV2+TDELTA2)) THEN
                  ZICEL(JCSS) = 0.0_JPRB
                ELSEIF (PSP_SB(JI,JCSS,YSP_SB%YT%MP0) < (TSRESERV2-TDELTA2)) THEN
                  ZICEL(JCSS)=1.0_JPRB
                ELSE
                  ZDELTA=RPI*(PSP_SB(JI,JCSS,YSP_SB%YT%MP0)-TSRESERV2)/(2.0_JPRB*TDELTA2)
                  ZICEL(JCSS) = 0.5_JPRB * (1.0_JPRB - SIN(ZDELTA))
                ENDIF
              ENDDO
              ! Ponderated mean frost
              DO JCSS = 1,NCSS
                ZFSWL(JCSS)=ZICEL(JCSS)*PSP_SB(JI,JCSS,YSP_SB%YQ%MP0)*ZRDAT(JCSS)
              ENDDO
              PFPBUF1(JI,IFLD)=SUM(ZFSWL(:))/SUM(ZRDAT(1:NCSS))
            ELSE
              CALL ABOR1('HPOS : TS NEEDED')
            ENDIF
          ENDIF
        ENDDO
      ELSE
        ! No deep soil frost
        PFPBUF1(IST:KEND,IFLD)=0._JPRB
      ENDIF
    ELSEIF (IC == GFP_CSSW%ICOD) THEN
      IF (YSD_VX%YPWS%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VX(IST:KEND,YSD_VX%YPWS%MP)
      ELSEIF(MOFPTR(GFP_CSSW%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFPROP.RMAX.EAU IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_CDSW%ICOD) THEN
      IF (YSD_VX%YPWP%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VX(IST:KEND,YSD_VX%YPWP%MP)
      ELSEIF(MOFPTR(GFP_CDSW%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING PROFPROP.RMAX.EAU IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_SD%ICOD.AND.YSP_SG%YF%LSET) THEN
      IF (LLSCALSNS) THEN
        ZSNS(IST:KEND)=PSP_SG(IST:KEND,YSP_SG%YF%MP0)*(MIN(1._JPRB,ZSCALSNS(IST:KEND)/(1._JPRB+PSP_SG(IST:KEND,YSP_SG%YF%MP0)/RSNSMOD)))
        ! No correction on sea ice
        IF (YSD_VV%YIVEG%LSET) THEN
          DO JI=IST,KEND
            IF (NINT(PSD_VV(JI,YSD_VV%YIVEG%MP)) == NTVGLA ) THEN
              ZSNS(JI)=PSP_SG(JI,YSP_SG%YF%MP0)
            ENDIF
          ENDDO
        ELSEIF (YSD_VX%YIVEG%LSET) THEN
          DO JI=IST,KEND
            IF (NINT(PSD_VX(JI,YSD_VX%YIVEG%MP)) == NTVGLA ) THEN
              ZSNS(JI)=PSP_SG(JI,YSP_SG%YF%MP0)
            ENDIF
          ENDDO
        ENDIF
      ELSE
        ZSNS(IST:KEND)=PSP_SG(IST:KEND,YSP_SG%YF%MP0)
      ENDIF
      IF (IANO == 0.OR.KFPCLI <=2) THEN
        ! Interpolation of absolute snow depth
        PFPBUF1(IST:KEND,IFLD)=ZSNS(IST:KEND)
      ELSEIF (YSD_VX%YSNO%LSET) THEN
        ! Interpolation of snow depth anomaly
        PFPBUF1(IST:KEND,IFLD)=ZSNS(IST:KEND)-PSD_VX(IST:KEND,YSD_VX%YSNO%MP)
      ELSE
        CALL ABOR1('HPOS : CLIM. SNOW DEPTH NEEDED')
      ENDIF
    ELSEIF (IC == GFP_SR%ICOD  ) THEN
      IF (YSD_VF%YZ0F%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YZ0F%MP)
      ELSEIF (MOFPTR(GFP_SR%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFZ0.FOIS.G IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_IDZ0%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YZ0F%MP)
    ELSEIF (IC == GFP_ITZ0%ICOD) THEN
      IF (YSD_VV%YZ0H%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YZ0H%MP)
      ELSE
        CALL ABOR1('HPOS : MISSING THERMAL ROUGHNESS LENGTH IN INPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_Z0H%ICOD) THEN
      IF (YSD_VV%YZ0H%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YZ0H%MP)
      ELSEIF (MOFPTR(GFP_Z0H%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING THERMAL ROUGHNESS LENGTH IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_AL%ICOD  ) THEN
      IF (YSD_VF%YALBF%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALBF%MP)
      ELSEIF (MOFPTR(GFP_AL%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFALBEDO IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ALUVP%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALUVP%MP)
    ELSEIF (IC == GFP_ALUVD%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALUVD%MP)
    ELSEIF (IC == GFP_ALNIP%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALNIP%MP)
    ELSEIF (IC == GFP_ALNID%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALNID%MP)

      ! aerosol climatological fields
    ELSEIF (IC == GFP_AERDEP%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YAERDEP%MP)
    ELSEIF (IC == GFP_AERLTS%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YAERLTS%MP)
    ELSEIF (IC == GFP_AERSCC%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YAERSCC%MP)

    ELSEIF (IC == GFP_BCBF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YBCBF%MP)
    ELSEIF (IC == GFP_BCFF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YBCFF%MP)
    ELSEIF (IC == GFP_BCGF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YBCGF%MP)

    ELSEIF (IC == GFP_OMBF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YOMBF%MP)
    ELSEIF (IC == GFP_OMFF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YOMFF%MP)
    ELSEIF (IC == GFP_OMGF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YOMGF%MP)

    ELSEIF (IC == GFP_SO2L%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSO2L%MP)
    ELSEIF (IC == GFP_SO2H%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSO2H%MP)
    ELSEIF (IC == GFP_SOGF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSOGF%MP)

    ELSEIF (IC == GFP_VOLC%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVOLC%MP)
    ELSEIF (IC == GFP_VOLE%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVOLE%MP)
    ELSEIF (IC == GFP_SOA%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSOA%MP)
    ELSEIF (IC == GFP_DMSO%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YDMSO%MP)

    ELSEIF (ANY(IC == GFP_TRACFLX(:)%ICOD)) THEN
     DO JTRAC=1,NTRAC
        IF (IC == GFP_TRACFLX(JTRAC)%ICOD) THEN
         PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VF%YTRACFLX(JTRAC)%MP)
       ENDIF
      ENDDO
    ELSEIF (IC == GFP_SDFOR%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSDFOR%MP)
    ELSEIF (IC == GFP_CO2NBF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCO2B%MP)
    ELSEIF (IC == GFP_CO2OF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCO2O%MP)
    ELSEIF (IC == GFP_CO2APF%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCO2A%MP)
    ELSEIF (IC == GFP_CO2FIRE%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCO2F%MP)
    ELSEIF (IC == GFP_CH4AG%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCH4AG%MP)
    ELSEIF (IC == GFP_CH4F%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCH4F%MP)
    ELSEIF (IC == GFP_EMIS%ICOD) THEN
      IF (YSD_VF%YEMISF%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YEMISF%MP)
      ELSEIF (MOFPTR(GFP_EMIS%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFEMISSIVITY IN INPUT/OUTPUT DATA')
      ENDIF
! GPP/REC flux adjustment coefficient
    ELSEIF (IC == GFP_CGPP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCGPP%MP)
    ELSEIF (IC == GFP_CREC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCREC%MP)

      ! LAI variable fields 
    ELSEIF (IC == GFP_LAIH%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YLAIH%MP)
    ELSEIF (IC == GFP_LAIL%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YLAIL%MP)
      ! LAKE ancillary
    ELSEIF (IC == GFP_CLK%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YCLK%MP)
    ELSEIF (IC == GFP_DL%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YDL%MP)
      ! LAKE prognostic     
    ELSEIF (IC == GFP_LMLT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLMLT%MP)
    ELSEIF (IC == GFP_LMLD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLMLD%MP)
    ELSEIF (IC == GFP_LBLT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLBLT%MP)
    ELSEIF (IC == GFP_LTLT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLTLT%MP)
    ELSEIF (IC == GFP_LSHF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLSHF%MP)      
    ELSEIF (IC == GFP_LICT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLICT%MP)
    ELSEIF (IC == GFP_LICD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSP_SL(IST:KEND,YSP_SL%YLICD%MP)

    ELSEIF (IC == GFP_SOTY%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSOTY%MP)
    ELSEIF (IC == GFP_SDOG%ICOD) THEN
      IF (YSD_VF%YGETRL%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YGETRL%MP)
      ELSEIF (MOFPTR(GFP_SDOG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFET.GEOPOTENT IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_VEG%ICOD) THEN
      IF (LMPHYS.AND.YSD_VF%YVEG%LSET) THEN
        ! MF field
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVEG%MP)
      ELSEIF (LEPHYS .AND. YSD_VF%YCVL%LSET .AND. YSD_VF%YCVH%LSET .AND. YSD_VF%YTVL%LSET .AND. YSD_VF%YTVH%LSET) THEN
        ! Conversion from EC fields
        DO JI=IST,KEND
          PFPBUF1(JI,IFLD)=PSD_VF(JI,YSD_VF%YCVH%MP)*ZRVCOV(NINT(PSD_VF(JI,YSD_VF%YTVH%MP))) +&
           & (PSD_VF(JI,YSD_VF%YCVL%MP)*ZRVCOV(NINT(PSD_VF(JI,YSD_VF%YTVL%MP))))
        ENDDO
      ELSEIF (LMPHYS.AND.MOFPTR(GFP_VEG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFPROP.VEGETAT IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ISOR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVRLAN%MP)
    ELSEIF (IC == GFP_ANOR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVRLDI%MP)
    ELSEIF (IC == GFP_SLOR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YSIG%MP)
    ELSEIF (IC == GFP_LSRH%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YLZ0H%MP)
    ELSEIF (IC == GFP_GFIS%ICOD .OR. IC == GFP_SFIS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=ZOROG(IST:KEND)
    ELSEIF (IC == GFP_ACOT%ICOD) THEN
      IF (YSD_VF%YVRLAN%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVRLAN%MP)
      ELSEIF (MOFPTR(GFP_ACOT%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFVAR.GEOP.ANI IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_DPAT%ICOD) THEN
      IF (YSD_VF%YVRLDI%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVRLDI%MP)
      ELSEIF (MOFPTR(GFP_DPAT%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFVAR.GEOP.DIR IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_IVEG%ICOD) THEN
      IF (YSD_VV%YIVEG%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YIVEG%MP)
      ELSEIF (MOFPTR(GFP_IVEG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING VEGETATION INDEX IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_RSMIN%ICOD) THEN
      IF (YSD_VV%YRSMIN%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YRSMIN%MP)
      ELSEIF (MOFPTR(GFP_RSMIN%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING MIN. STOMATAL RESISTANCE IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ARG%ICOD) THEN
      IF (YSD_VV%YARG%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YARG%MP)
      ELSEIF (MOFPTR(GFP_ARG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING CLAY PROPORTION IN INPUT/OUTPUT DATA') 
      ENDIF
    ELSEIF (IC == GFP_SAB%ICOD) THEN
      IF (YSD_VV%YSAB%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YSAB%MP)
      ELSEIF (MOFPTR(GFP_SAB%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING PROPORTION OF SAND IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_D2%ICOD) THEN
      IF (YSD_VV%YD2%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YD2%MP)
      ELSEIF (MOFPTR(GFP_D2%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SOIL DEPTH IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_LAI%ICOD) THEN
      IF (YSD_VV%YLAI%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YLAI%MP)
      ELSEIF (MOFPTR(GFP_LAI%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING LEAF AREA INDEX IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_HV%ICOD) THEN
      IF (YSD_VV%YHV%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YHV%MP)
      ELSE
        ! Default value had better be 1. like over sea
        PFPBUF1(IST:KEND,IFLD)=1._JPRB
      ENDIF
    ELSEIF (IC == GFP_ALS%ICOD) THEN
      IF (YSD_VV%YALS%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YALS%MP)
      ELSEIF (MOFPTR(GFP_ALS%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING ALBEDO OF BARE GROUND IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ALV%ICOD) THEN
      IF (YSD_VV%YALV%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VV(IST:KEND,YSD_VV%YALV%MP)
      ELSEIF (MOFPTR(GFP_ALV%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING ALBEDO OF VEGETATION IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_IC%ICOD) THEN
      IF (YSP_RR%YFC%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSP_RR(IST:KEND,YSP_RR%YFC%MP0)
      ELSE
        PFPBUF1(IST:KEND,IFLD)=0._JPRB
      ENDIF
    ELSEIF (IC == GFP_ALSN%ICOD) THEN
      IF (YSP_SG%YA%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YA%MP0)
      ELSE
        CALL ABOR1('HPOS : MISSING SURFALBEDO NEIGE IN INPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_SNDE%ICOD) THEN
      ! Snow density (adimensional : in kg/kg)
      IF (LMPHYS.AND.YSP_SG%YR%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YR%MP0)
      ELSEIF (LEPHYS.AND.YSP_SG%YR%LSET) THEN
      ! Snow mass per unit of volume in kg.m-3
        PFPBUF1(IST:KEND,IFLD)=PSP_SG(IST:KEND,YSP_SG%YR%MP0)*0.001_JPRB
      ELSEIF(LMPHYS) THEN
        CALL ABOR1('HPOS : MISSING SURFDENSIT.NEIGE IN INPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_BSR%ICOD) THEN
      IF (YSD_VF%YZ0RLF%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YZ0RLF%MP)
      ELSEIF (MOFPTR(GFP_BSR%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING REL. ROUGHNESS LENGTH IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_BAAL%ICOD) THEN
      IF (YSD_VF%YALBSF%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YALBSF%MP)
      ELSEIF (MOFPTR(GFP_BAAL%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SOIL SHORTWAVE ALBEDO IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ASEA%ICOD) THEN
      IF (YSD_VA%YSEA%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VA(IST:KEND,YSD_VA%YSEA%MP)
      ELSEIF(MOFPTR(GFP_ASEA%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFAEROS.SEA IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ALAN%ICOD) THEN
      IF (YSD_VA%YLAN%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VA(IST:KEND,YSD_VA%YLAN%MP)
      ELSEIF(MOFPTR(GFP_ALAN%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFAEROS.LAND IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ASOO%ICOD) THEN
      IF (YSD_VA%YSOO%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VA(IST:KEND,YSD_VA%YSOO%MP)
      ELSEIF(MOFPTR(GFP_ASOO%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFAEROS.SOOT IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_ADES%ICOD) THEN
      IF (YSD_VA%YDES%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VA(IST:KEND,YSD_VA%YDES%MP)
      ELSEIF(MOFPTR(GFP_ADES%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFAEROS.DESERT IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_O3A%ICOD) THEN
      IF (YSD_VC%YA%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VC(IST:KEND,YSD_VC%YA%MP)
      ELSEIF (MOFPTR(GFP_O3A%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFA.OF.OZONE IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_O3B%ICOD) THEN
      IF (YSD_VC%YB%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VC(IST:KEND,YSD_VC%YB%MP)
      ELSEIF (MOFPTR(GFP_O3B%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFB.OF.OZONE IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_O3C%ICOD) THEN
      IF (YSD_VC%YC%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_VC(IST:KEND,YSD_VC%YC%MP)
      ELSEIF (MOFPTR(GFP_O3C%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFC.OF.OZONE IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_PADOU%ICOD) THEN
      IF (YSD_VF%YVRLAN%LSET.AND.YSD_VF%YVRLDI%LSET.AND.YSD_VF%YGETRL%LSET) THEN
        !     first component of vector
        !        (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
        !     where sigma = standard deviation of orography
        !           gamma = Anisotropy coefficient of topography
        !           alpha = Direction of the principal axis of the topography
        LLCONV=.TRUE.
        LLU=.TRUE.
        LLV=.FALSE.
        ZGAMMA(IST:KEND)=PSD_VF(IST:KEND,YSD_VF%YVRLAN%MP)
        ZALFA(IST:KEND)=PSD_VF(IST:KEND,YSD_VF%YVRLDI%MP)
        CALL CVLANISO(IST,KEND,NPROMA,LLCONV,LLU,LLV,ZGAMMA(:),ZALFA(:),&
         & PFPBUF1(1,JFLD),ZDUMM,PSD_VF(:,YSD_VF%YGETRL%MP))  
        IF (LDFPOSHOR) THEN
        !       Simulate a "reduced" field :
          DO JI=IST,KEND
            PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)/ZGM(JI)
          ENDDO
        ENDIF
      ELSEIF (MOFPTR(GFP_ACOT%ICOD) <= 0 .AND. MOFPTR(GFP_DPAT%ICOD) <= 0 .AND. MOFPTR(GFP_SDOG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFET.GEOPOTENT/SURFVAR.GEOP.ANI/SURFVAR.GEOP.DIR IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_PADOV%ICOD) THEN
      IF (YSD_VF%YVRLAN%LSET.AND.YSD_VF%YVRLDI%LSET.AND.YSD_VF%YGETRL%LSET) THEN
        !     Second component of vector
        !        (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
        !     where sigma = standard deviation of orography
        !           gamma = Anisotropy coefficient of topography
        !           alpha = Direction of the principal axis of the topography
        LLCONV=.TRUE.
        LLU=.FALSE.
        LLV=.TRUE.
        ZGAMMA(IST:KEND)=PSD_VF(IST:KEND,YSD_VF%YVRLAN%MP)
        ZALFA(IST:KEND)=PSD_VF(IST:KEND,YSD_VF%YVRLDI%MP)
        CALL CVLANISO(IST,KEND,NPROMA,LLCONV,LLU,LLV,ZGAMMA(:),ZALFA(:),&
         & ZDUMM,PFPBUF1(1,JFLD),PSD_VF(:,YSD_VF%YGETRL%MP))  
        IF (LDFPOSHOR) THEN
        !       Simulate a "reduced" field :
          DO JI=IST,KEND
            PFPBUF1(JI,IFLD)=PFPBUF1(JI,IFLD)/ZGM(JI)
          ENDDO
        ENDIF
      ELSEIF (MOFPTR(GFP_ACOT%ICOD) <= 0 .AND. MOFPTR(GFP_DPAT%ICOD) <= 0 .AND. MOFPTR(GFP_SDOG%ICOD) <= 0) THEN
        CALL ABOR1('HPOS : MISSING SURFET.GEOPOTENT/SURFVAR.GEOP.ANI/SURFVAR.GEOP.DIR IN INPUT/OUTPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_PSRHU%ICOD .AND.YSP_RR%YW%LSET) THEN
      !     Relative surface moisture
      IF (KFPCLI <= 2) THEN
        Z1SWSX=1.0_JPRB/WSXI
        PFPBUF1(IST:KEND,JFLD)=0.5_JPRB*&
         & (1.0_JPRB-COS(RPI*PSP_RR(IST:KEND,YSP_RR%YW%MP0)*Z1SWSX))  
      ELSE
        IF (YSD_VV%YARG%LSET) THEN
          LLHMT=.TRUE. ! no need for vegetation index, d2, sand
          IF (YSD_VX%YLSM%LSET.AND..NOT.YSD_VF%YLSM%LSET) THEN
            ! Use extra land-sea mask (SURFEX case)
            CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),ZDUMM,&
             & PSD_VX(:,YSD_VX%YLSM%MP),ZDUMM,ZDUMM,LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            DO JI=IST,KEND
              Z1SWSX=1.0_JPRB/(ZWFC(JI)*GCONV*RD1)
              PFPBUF1(JI,JFLD)=0.5_JPRB*&
               & (1.0_JPRB-COS(RPI*MIN(PSP_RR(JI,YSP_RR%YW%MP0)*Z1SWSX,1.0_JPRB)))
            ENDDO
          ELSEIF (YSD_VF%YLSM%LSET) THEN
            ! Current ISBA case
            CALL ACSOLW(YDPHY1,IST,KEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),ZDUMM,&
             & PSD_VF(:,YSD_VF%YLSM%MP),ZDUMM,ZDUMM,LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)
            DO JI=IST,KEND
              Z1SWSX=1.0_JPRB/(ZWFC(JI)*GCONV*RD1)
              PFPBUF1(JI,JFLD)=0.5_JPRB*&
               & (1.0_JPRB-COS(RPI*MIN(PSP_RR(JI,YSP_RR%YW%MP0)*Z1SWSX,1.0_JPRB)))
            ENDDO
          ELSE
            Z1SWSX=1.0_JPRB/WSXI
            PFPBUF1(IST:KEND,JFLD)=0.5_JPRB*&
             & (1.0_JPRB-COS(RPI*PSP_RR(IST:KEND,YSP_RR%YW%MP0)*Z1SWSX))  
          ENDIF
        ELSE
          Z1SWSX=1.0_JPRB/WSXI
          PFPBUF1(IST:KEND,JFLD)=0.5_JPRB*&
           & (1.0_JPRB-COS(RPI*PSP_RR(IST:KEND,YSP_RR%YW%MP0)*Z1SWSX))  
        ENDIF
      ENDIF
    ELSEIF (IC == GFP_PCAPG%ICOD) THEN
      IF (YSP_CI%YCI(1)%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSP_CI(IST:KEND,YSP_CI%YCI(1)%MP0)
      ELSE
        CALL ABOR1('HPOS : MISSING SURFETP.GEOPOTEN IN INPUT DATA')
      ENDIF
    ELSEIF (IC == GFP_PCAAG%ICOD) THEN
      IF (YSP_CI%YCI(2)%LSET) THEN
        PFPBUF1(IST:KEND,IFLD)=PSP_CI(IST:KEND,YSP_CI%YCI(2)%MP0)
      ELSE
        CALL ABOR1('HPOS : MISSING SURFETA.GEOPOTEN IN INPUT DATA')
      ENDIF

      !        add the ECMWF diagnostics/physics fields (CNLSP to CNTCO3).

    ELSEIF (IC == GFP_LSP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSP%MP)
    ELSEIF (IC == GFP_CP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCP%MP)
      !           Total precipitation
    ELSEIF (IC == GFP_TP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSP%MP)+PSD_VD(IST:KEND,YSD_VD%YCP%MP)
    ELSEIF (IC == GFP_SF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSF%MP)
    ELSEIF (IC == GFP_FZRA%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YFZRA%MP)
    ELSEIF (IC == GFP_BLD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YBLD%MP)
    ELSEIF (IC == GFP_SSHF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSHF%MP)
    ELSEIF (IC == GFP_SLHF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSLHF%MP)
    ELSEIF (IC == GFP_MSLD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMSL%MP)
    ELSEIF (IC == GFP_SP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSP%MP)
    ELSEIF (IC == GFP_TCC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCC%MP)
    ELSEIF (IC == GFP_10U%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y10U%MP)
    ELSEIF (IC == GFP_10V%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y10V%MP)
    ELSEIF (IC == GFP_10SI%ICOD) THEN
      ZU(IST:KEND) = PSD_VD(IST:KEND,YSD_VD%Y10U%MP)
      ZV(IST:KEND) = PSD_VD(IST:KEND,YSD_VD%Y10V%MP)
      PFPBUF1(IST:KEND,IFLD)=SQRT(ZU(IST:KEND)*ZU(IST:KEND) + ZV(IST:KEND)*ZV(IST:KEND))
    ELSEIF (IC == GFP_2T%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y2T%MP)
    ELSEIF (IC == GFP_2D%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y2D%MP)
    ELSEIF (IC == GFP_SSR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSR%MP)
    ELSEIF (IC == GFP_STR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSTR%MP)
    ELSEIF (IC == GFP_TSR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTSR%MP)
    ELSEIF (IC == GFP_TTR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTTR%MP)
    ELSEIF (IC == GFP_EWSS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YEWSS%MP)
    ELSEIF (IC == GFP_NSSS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YNSSS%MP)
    ELSEIF (IC == GFP_E%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YE%MP)
    ELSEIF (IC == GFP_PEV%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YPEV%MP)
    ELSEIF (IC == GFP_CCC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCCC%MP)
    ELSEIF (IC == GFP_LCC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLCC%MP)
    ELSEIF (IC == GFP_MCC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMCC%MP)
    ELSEIF (IC == GFP_HCC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YHCC%MP)
    ELSEIF (IC == GFP_LGWS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLGWS%MP)
    ELSEIF (IC == GFP_MGWS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMGWS%MP)
    ELSEIF (IC == GFP_GWD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YGWD%MP)
    ELSEIF (IC == GFP_MX2T%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMX2T%MP)
    ELSEIF (IC == GFP_MN2T%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMN2T%MP)
    ELSEIF (IC == GFP_MX2T3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMX2T6)/2
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%YMX2T6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MN2T3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMN2T6)/2
      PFPBUF1(IST:KEND,IFLD)=MINVAL(PSD_VD(IST:KEND,YSD_VD%YMN2T6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MX2T6%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%YMX2T6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_MN2T6%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=MINVAL(PSD_VD(IST:KEND,YSD_VD%YMN2T6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_RO%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YRO%MP)
    ELSEIF (IC == GFP_SRO%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSRO%MP)    
    ELSEIF (IC == GFP_SSRO%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSRO%MP)  
    ELSEIF (IC == GFP_NEE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YNEE%MP)
    ELSEIF (IC == GFP_GPP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YGPP%MP)
    ELSEIF (IC == GFP_REC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YREC%MP)
    ELSEIF (IC == GFP_INEE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YINEE%MP)
    ELSEIF (IC == GFP_IGPP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YIGPP%MP)
    ELSEIF (IC == GFP_IREC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YIREC%MP)
    ELSEIF (IC == GFP_ALB%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YALB%MP)
    ELSEIF (IC == GFP_IEWSS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YIEWSS%MP)
    ELSEIF (IC == GFP_INSSS%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YINSSS%MP)
    ELSEIF (IC == GFP_ISSHF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YISSHF%MP)
    ELSEIF (IC == GFP_IE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YIE%MP)
    ELSEIF (IC == GFP_CSF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCSF%MP)
    ELSEIF (IC == GFP_LSF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSSF%MP)
    ELSEIF (IC == GFP_MXTPR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMXTPR%MP)
    ELSEIF (IC == GFP_MNTPR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YMNTPR%MP)
    ELSEIF (IC == GFP_MXTPR3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMXTPR6)/2
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%YMXTPR6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MNTPR3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%YMNTPR6)/2
      PFPBUF1(IST:KEND,IFLD)=MINVAL(PSD_VD(IST:KEND,YSD_VD%YMNTPR6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_MXTPR6%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%YMXTPR6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_MNTPR6%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=MINVAL(PSD_VD(IST:KEND,YSD_VD%YMNTPR6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_LSRR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSRR%MP)
    ELSEIF (IC == GFP_CRR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCRR%MP)
    ELSEIF (IC == GFP_LSSFR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSSFR%MP)
    ELSEIF (IC == GFP_CSFR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCSFR%MP)
    ELSEIF (IC == GFP_PTYPE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YPTYPE%MP)
    ELSEIF (IC == GFP_ILSPF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YILSPF%MP)
    ELSEIF (IC == GFP_Z0F%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YZ0F%MP)
    ELSEIF (IC == GFP_LZ0H%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLZ0H%MP)
    ELSEIF (IC == GFP_TCW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCW%MP)
    ELSEIF (IC == GFP_TCWV%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCWV%MP)
    ELSEIF (IC == GFP_TCLW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCLW%MP)
    ELSEIF (IC == GFP_TCIW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCIW%MP)
    ELSEIF (IC == GFP_TCRW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCRW%MP)
    ELSEIF (IC == GFP_TCSW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCSW%MP)
    ELSEIF (IC == GFP_TCSLW%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCSLW%MP)
    ELSEIF (IC == GFP_SSRD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSRD%MP)
    ELSEIF (IC == GFP_STRD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSTRD%MP)
    ELSEIF (IC == GFP_SSRDC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSRDC%MP)
    ELSEIF (IC == GFP_STRDC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSTRDC%MP)
    ELSEIF (IC == GFP_BLH%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YBLH%MP)
    ELSEIF (IC == GFP_SUND%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSUND%MP)
    ELSEIF (IC == GFP_TSRC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTSRC%MP)
    ELSEIF (IC == GFP_TTRC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTTRC%MP)
    ELSEIF (IC == GFP_SSRC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSSRC%MP)
    ELSEIF (IC == GFP_STRC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSTRC%MP)
    ELSEIF (IC == GFP_ES%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YES%MP)
    ELSEIF (IC == GFP_SMLT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSMLT%MP)
    ELSEIF (IC == GFP_10FG%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y10FG%MP)
    ELSEIF (IC == GFP_10FG3%ICOD) THEN
      I3DIM = SIZE(YSD_VD%Y10FG6)/2
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%Y10FG6(1:I3DIM)%MP),DIM=2)
    ELSEIF (IC == GFP_10FG6%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=MAXVAL(PSD_VD(IST:KEND,YSD_VD%Y10FG6(:)%MP),DIM=2)
    ELSEIF (IC == GFP_I10FG%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YI10FG%MP)
    ELSEIF (IC == GFP_LSPF%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLSPF%MP)
    ELSEIF (IC == GFP_VIMD%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YVIMD%MP)
    ELSEIF (IC == GFP_TCO3%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCO3%MP)

      !- aerosol optical depths
    ELSEIF (IC == GFP_ODTO%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODTO%MP)
    ELSEIF (IC == GFP_ODSS%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODSS%MP)
    ELSEIF (IC == GFP_ODDU%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODDU%MP)
    ELSEIF (IC == GFP_ODOM%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODOM%MP)
    ELSEIF (IC == GFP_ODBC%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODBC%MP)
    ELSEIF (IC == GFP_ODSU%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODSU%MP)
    ELSEIF (IC == GFP_ODNI%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODNI%MP)
    ELSEIF (IC == GFP_ODAM%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODAM%MP)
    ELSEIF (IC == GFP_ODTO469%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODTO469%MP)
    ELSEIF (IC == GFP_ODTO670%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODTO670%MP)
    ELSEIF (IC == GFP_ODTO865%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODTO865%MP)
    ELSEIF (IC == GFP_ODTO1240%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODTO1240%MP)
    ELSEIF (IC == GFP_ODVFA%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODVFA%MP)
    ELSEIF (IC == GFP_ODVSU%ICOD  ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YODVSU%MP)
      !- aerosol (PM) particulate matter 
    ELSEIF (IC == GFP_AEPM1%ICOD ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YAEPM1%MP)
    ELSEIF (IC == GFP_AEPM25%ICOD ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YAEPM25%MP)
    ELSEIF (IC == GFP_AEPM10%ICOD ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YAEPM10%MP)
    ELSEIF (IC == GFP_UVBED%ICOD ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YUVBED%MP)
    ELSEIF (IC == GFP_UVBEDCS%ICOD ) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YUVBEDCS%MP)

    ELSEIF (ANY(IC == GFP_TCGHG(:)%ICOD)) THEN
       DO JGHG=1,JPGHG
         IF (IC == GFP_TCGHG(JGHG)%ICOD) THEN
           DO IGHG=1,NGHG
             IF(YGHG(IGHG)%IGRBCODE == NGRBGHG(JGHG)) INDEX=IGHG
           ENDDO
           PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCGHG(INDEX)%MP)
         ENDIF
       ENDDO
    ELSEIF (ANY(IC == GFP_TCTRAC(:)%ICOD)) THEN
       DO JTRAC=1,JPTRAC
         IF (IC == GFP_TCTRAC(JTRAC)%ICOD) THEN
           DO ITRAC=1,NTRAC
             IF(YTRAC(ITRAC)%IGRBCODE == NGRBTRAC(JTRAC)) INDEX=ITRAC
           ENDDO
           PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCTRAC(INDEX)%MP)
         ENDIF
       ENDDO
    ELSEIF (ANY(IC == GFP_TCCHEM(:)%ICOD)) THEN
      DO JCHEM=1,NCHEM
        IF (IC == GFP_TCCHEM(JCHEM)%ICOD) THEN
          IF(YCHEM(JCHEM)%IGRIBTC > 0._JPRB )  PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCCHEM(JCHEM)%MP)
        ENDIF
      ENDDO
    ELSEIF (ANY(IC == GFP_TCAERO(:)%ICOD)) THEN
      DO JAERO=1,NACTAERO
        IF (IC == GFP_TCAERO(JAERO)%ICOD) THEN
          IF(YAERO(JAERO)%IGRIBTC > 0._JPRB )  PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTCAERO(JAERO)%MP)
        ENDIF
      ENDDO
    ELSEIF (IC == GFP_CHAR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_WS(IST:KEND,YSD_WS%YCHAR%MP)
    ELSEIF (IC == GFP_SPAR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSPAR%MP)
    ELSEIF (IC == GFP_SUVB%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSUVB%MP)
    ELSEIF (IC == GFP_CAPE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCAPE%MP)
    ELSEIF (IC == GFP_CAPES%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCAPES%MP)
    ELSEIF (IC == GFP_SPARC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSPARC%MP)
    ELSEIF (IC == GFP_STINC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSTINC%MP)
    ELSEIF (IC == GFP_SFDIR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSFDIR%MP)
    ELSEIF (IC == GFP_SCDIR%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSCDIR%MP)
    ELSEIF (IC == GFP_CBASE%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCBASE%MP)
    ELSEIF (IC == GFP_0DEGL%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y0DEGL%MP)
    ELSEIF (IC == GFP_VISIH%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YVISIH%MP)
    ELSEIF (IC == GFP_CIN%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCIN%MP)
    ELSEIF (IC == GFP_KINDEX%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YKINDEX%MP)
    ELSEIF (IC == GFP_TTINDEX%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTTINDEX%MP)
    ELSEIF (IC == GFP_CBASEA%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCBASEA%MP)
    ELSEIF (IC == GFP_CTOPC%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YCTOPC%MP)
    ELSEIF (IC == GFP_ZTWETB0%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YZTWETB0%MP)
    ELSEIF (IC == GFP_ZTWETB1%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YZTWETB1%MP)
    ELSEIF (IC == GFP_100U%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y100U%MP)
    ELSEIF (IC == GFP_100V%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y100V%MP)
    ELSEIF (IC == GFP_100SI%ICOD) THEN
      ZU(IST:KEND) = PSD_VD(IST:KEND,YSD_VD%Y100U%MP)
      ZV(IST:KEND) = PSD_VD(IST:KEND,YSD_VD%Y100V%MP)
      PFPBUF1(IST:KEND,IFLD)=SQRT(ZU(IST:KEND)*ZU(IST:KEND) + ZV(IST:KEND)*ZV(IST:KEND))
    ELSEIF (IC == GFP_ZUST%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YZUST%MP)
    ELSEIF (IC == GFP_10NU%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y10NU%MP)
    ELSEIF (IC == GFP_10NV%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%Y10NV%MP)
    ELSEIF (IC == GFP_DNDZN%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YDNDZN%MP)
    ELSEIF (IC == GFP_DNDZA%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YDNDZA%MP)
    ELSEIF (IC == GFP_DCTB%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YDCTB%MP)
    ELSEIF (IC == GFP_TPLB%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTPLB%MP)
    ELSEIF (IC == GFP_TPLT%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YTPLT%MP)
<<<<<<< HEAD
<<<<<<< HEAD
    ELSEIF (IC == GFP_CLBT%ICOD) THEN
!     Cloudy brightness temperatures
      ICLBT = ICLBT + 1
      IF (YSD_SM%YCLBT%LSET .AND. ICLBT <= SIZE(PSD_SM,DIM=2)) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_SM(IST:KEND,ICLBT,YSD_SM%YCLBT%MP)
      ELSE
        CALL ABOR1('HPOS : ERROR IN CLOUDY BRIGHTNESS TEMPERATURES')
      ENDIF
    ELSEIF (IC == GFP_CSBT%ICOD) THEN
!     Clear-sky brightness temperatures
      ICSBT = ICSBT + 1
      IF (YSD_SM%YCSBT%LSET .AND. ICSBT <= SIZE(PSD_SM,DIM=2)) THEN
        PFPBUF1(IST:KEND,IFLD)=PSD_SM(IST:KEND,ICSBT,YSD_SM%YCSBT%MP)
      ELSE
        CALL ABOR1('HPOS : ERROR IN CLEAR SKY BRIGHTNESS TEMPERATURES')
      ENDIF
=======
=======
      PFPBUF1(IST:IEND,IFLD)=PSD_VD(IST:IEND,YSD_VD%YTPLT%MP)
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
    ELSEIF (IC == GFP_X10NU%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNUCLS)
    ELSEIF (IC == GFP_X10NV%ICOD.AND.LHMTO) THEN
      PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXNVCLS)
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
        PFPBUF1(IST:IEND,IFLD)=ZXFU(IST:IEND,MXRHCLS) &
         & - 0.5_JPRB*(1.0_JPRB-COS(RPI*PSP_RR(IST:IEND,YSP_RR%YW%MP0)*Z1SWSX))  
      ELSE
!       ISBA option
        LLHMT=.TRUE.
        CALL ACSOLW(IST,IEND,NPROMA,PSD_VV(:,YSD_VV%YARG%MP),PSD_VV(:,YSD_VV%YD2%MP),&
         & PSD_VF(:,YSD_VF%YLSM%MP),PSD_VV(:,YSD_VV%YIVEG%MP),PSD_VV(:,YSD_VV%YSAB%MP),&
         & LLHMT,ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT)  
        DO JROF=IST,IEND
          Z1SWSX=1.0_JPRB/(ZWFC(JROF)*GCONV*RD1)
          PFPBUF1(JROF,IFLD)=ZXFU(JROF,MXRHCLS)- 0.5_JPRB &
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
>>>>>>> modifs pour assim globale surfex
>>>>>>> modifs pour assim globale surfex
=======
>>>>>>> tailefer_cy42_sfx branch catchup toward 43t2_bf
    ELSEIF (IC == GFP_UCUR%ICOD) THEN
      !     u-component of ocean current.
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YUCUR%MP)
    ELSEIF (IC == GFP_VCUR%ICOD) THEN
      !     v-component of ocean current.
      PFPBUF1(IST:KEND,IFLD)=PSD_VF(IST:KEND,YSD_VF%YVCUR%MP)
    ELSEIF (IC == GFP_LITOTI%ICOD) THEN
!     Total lightning flash density (instantaneous)
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLITOTI%MP)
    ELSEIF (IC == GFP_LITOTA%ICOD) THEN
!     Total lightning flash density (averaged)
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLITOTA%MP)
    ELSEIF (IC == GFP_LICGI%ICOD) THEN
!     Cloud-to-ground lightning flash density (instantaneous)
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLICGI%MP)
    ELSEIF (IC == GFP_LICGA%ICOD) THEN
!     Cloud-to-ground lightning flash density (averaged)
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YLICGA%MP)
    ELSEIF (IC == GFP_SDSRP%ICOD) THEN
      PFPBUF1(IST:KEND,IFLD)=PSD_VD(IST:KEND,YSD_VD%YSDSRP%MP)
    ELSE

      DO JVAR=1,JPOSFSU
        IF (IC == GFP_FSU(JVAR)%ICOD) THEN
          !     Compute here !
          PFPBUF1(IST:KEND,IFLD)=0.0_JPRB
          EXIT
        ENDIF
      ENDDO

      IF (JPOSVX2 >= YDMODEL%YRML_PHY_G%YRDPHY%NVXTR2) THEN
        DO JVAR=1,JPOSVX2
          IF (IC == GFP_VX2(JVAR)%ICOD) THEN
            IEXTR2=IEXTR2+1
            !     Additional extra physics fields
            PFPBUF1(IST:KEND,IFLD)=PSD_X2(IST:KEND,YSD_X2%YX2(IEXTR2)%MP)
          ENDIF
        ENDDO
      ELSE
        CALL ABOR1('HPOS : JPOSVX2 SMALLER THAN NVXTR2 !')
      ENDIF

    ENDIF

  ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HPOS',1,ZHOOK_HANDLE)
END SUBROUTINE HPOS
