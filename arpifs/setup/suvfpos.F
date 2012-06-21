!OCL  SCALAR
      SUBROUTINE SUVFPOS(CDCONF,KFLDGT1,KFLDPDG,KSPA,KSPD,KSPB,KFLDGT0,
     &                   KFLDYN,KAVEC,KBVEC,KASCA,KBSCA,KLEI,KLED,
     &                   KAUX3,KGT03,KFLDFPD,PLEVD,KBITFPD,KDOMFPD,
     &                   KINDFPD,KFLDAFP,KFLDDFP,PLEVAFP,PLEVDFP,
     &                   KFLDFPX,PLEVFPX,KBITFPX)


      USE YOMDIM   , ONLY : NFPASS   ,NFPGT1   ,NFPAUXB  ,NFPSPA   ,
     &            NFPSPD   ,NFPSPB   ,NFPDYNB
      USE PARFPOS  , ONLY : JPOS3DF  ,JPOS2DF  ,JPOS3P   ,JPOS3H   ,
     &            JPOS3TH  ,JPOS3PV  ,JPOS3S
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LFPUVDZ
      USE YOM4FPOS , ONLY : NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,
     &            NOFPTH   ,NCPFP    ,NCHFP    ,NCTFP    ,NCVFP    ,
     &            NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,
     &            NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,
     &            NISFP    ,NPFP     ,NHFP     ,NTFP     ,NVFP     ,
     &            NSFP     ,NOFP2A   ,NC2FP    ,NI2FP    ,NOFP2F   ,
     &            NTFPP    ,NTFPH    ,NTFPTH   ,NTFPPV   ,NTFPS
      USE YOMVPOS  , ONLY : XFPLEV   ,NLEVSCVA ,NLVPUMOM ,NLVPDIVE ,
     &            NLVPKHI  ,NLVPVMOM ,NLVPTEMP ,NLVPGEOP ,NLVPVVEL ,
     &            NLVPSHUM ,NLVPRHUM ,NLVPLWAT ,NLVPSNOW ,NLVPCLFR ,
     &            NLVPVORT ,NLVPPSI  ,NLVPTETA ,NLVPTHPW ,NLVPWIND ,
     &            NLVPEPTH ,NLVPABSV ,NLVPSTDF ,NLVPSHDF ,NLVPPOTV ,
     &            NLVPWEPV ,NLVPPRES ,NLVPSCVA ,NLVPUA01 ,NLVPUA02 ,
     &            NLVPUA03 ,NLVPUA04 ,NLVPUA05 ,NLVPUA06 ,NLVPUA07 ,
     &            NLVPUA08 ,NLVPUA09 ,NLVPUA10 ,NLVPUA11 ,NLVPUA12 ,
     &            NLVPUA13 ,NLVPUA14 ,NLVPUA15 ,NLVPUA16 ,NSDOUMOM ,
     &            NSDODIVE ,NSDOKHI  ,NSDOVMOM ,NSDOTEMP ,NSDOGEOP ,
     &            NSDOVVEL ,NSDOSHUM ,NSDORHUM ,NSDOLWAT ,NSDOSNOW ,
     &            NSDOCLFR ,NSDOVORT ,NSDOPSI  ,NSDOTETA ,NSDOTHPW ,
     &            NSDOWIND ,NSDOEPTH ,NSDOABSV ,NSDOSTDF ,NSDOSHDF ,
     &            NSDOPOTV ,NSDOWEPV ,NSDOPRES ,NSDOSCVA ,NSDOUA01 ,
     &            NSDOUA02 ,NSDOUA03 ,NSDOUA04 ,NSDOUA05 ,NSDOUA06 ,
     &            NSDOUA07 ,NSDOUA08 ,NSDOUA09 ,NSDOUA10 ,NSDOUA11 ,
     &            NSDOUA12 ,NSDOUA13 ,NSDOUA14 ,NSDOUA15 ,NSDOUA16 ,
     &            NSDPUMOM ,NSDPDIVE ,NSDPKHI  ,NSDPGEOP ,NSDPVMOM ,
     &            NSDPTEMP ,NSDPVVEL ,NSDPSHUM ,NSDPRHUM ,NSDPCLFR ,
     &            NSDPLWAT ,NSDPSNOW ,NSDPVORT ,NSDPPSI  ,NSDPTETA ,
     &            NSDPEPTH ,NSDPTHPW ,NSDPWIND ,NSDPABSV ,NSDPSTDF ,
     &            NSDPSHDF ,NSDPPRES ,NSDPPOTV ,NSDPWEPV ,NSDPSCVA ,
     &            NSDPUA01 ,NSDPUA02 ,NSDPUA03 ,NSDPUA04 ,NSDPUA05 ,
     &            NSDPUA06 ,NSDPUA07 ,NSDPUA08 ,NSDPUA09 ,NSDPUA10 ,
     &            NSDPUA11 ,NSDPUA12 ,NSDPUA13 ,NSDPUA14 ,NSDPUA15 ,
     &            NSDPUA16 ,NSDPMSLP ,NSDPSP   ,NSDPORO  ,NSDPGM   ,
     &            NSDPFOL  ,NSDPSU1  ,NSDPSU2  ,NSDPSU3  ,NSDPSU4  ,
     &            NSDPSU5  ,NLEVUMOM ,NLEVTEMP ,NLEVGEOP ,NLEVWIND ,
     &            NLEVSHUM ,NLEVRHUM ,NLEVLWAT ,NLEVSNOW ,NLEVCLFR ,
     &            NLEVVMOM ,NLEVDIVE ,NLEVPSI  ,NLEVTETA ,NLEVTHPW ,
     &            NLEVVVEL ,NLEVEPTH ,NLEVABSV ,NLEVSTDF ,NLEVSHDF ,
     &            NLEVPOTV ,NLEVWEPV ,NLEVVORT ,NLEVKHI  ,NLEVPRES ,
     &            NLEVUA01 ,NLEVUA02 ,NLEVUA03 ,NLEVUA04 ,NLEVUA05 ,
     &            NLEVUA06 ,NLEVUA07 ,NLEVUA08 ,NLEVUA09 ,NLEVUA10 ,
     &            NLEVUA11 ,NLEVUA12 ,NLEVUA13 ,NLEVUA14 ,NLEVUA15 ,
     &            NLEVUA16 ,NXFPLEV  ,NADDWIND ,NADDPSI  ,NADDDIV  ,
     &            NADDVOR  ,NADDABS  ,NSDOMSLP ,NSDOSP   ,NSDOORO  ,
     &            NSDOGM   ,NSDOFOL  ,NSDOSU1  ,NSDOSU2  ,NSDOSU3  ,
     &            NSDOSU4  ,NSDOSU5  ,LFPMSLP  ,LFPSP    ,LFPORO   ,
     &            LFPGM    ,LFPFOL   ,LFPSU1   ,LFPSU2   ,LFPSU3   ,
     &            LFPSU4   ,LFPSU5   ,LFPWWS   ,LFIT2    ,LFIT3    ,
     &            NLEVPDEP ,NLEVVDIV ,NLEVWVEL ,
     &            NLVPPDEP ,NLVPVDIV ,NLVPWVEL ,
     &            NSDOPDEP ,NSDOVDIV ,NSDOWVEL ,
     &            NSDPPDEP ,NSDPVDIV ,NSDPWVEL ,
     &            NSDOWWS  ,NSDPWWS 
      USE YOMAFN   , ONLY : NBIT3DS  ,NBIT2DS

#ifdef DOC

!**** *SUVFPOS*  - Initialize Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        To initialise and sort the list of the dynamic fields to post-process  lds
!        for a given level type of post-processing
!        Fields are stored as follows :
!     ---------------------------------------------------------------------
!     |             FITTED FIELDS                      | UNFITTED FIELDS  |
!     ---------------------------------------------------------------------
!     |           3D                 |       2D        |   3D    |   2D   |
!     ---------------------------------------------------------------------
!     |    UNDERIVED    |  DERIVED   |UNDERIVED|DERIVED|        -         |
!     ---------------------------------------------------------------------
!     |LEV1  LEV2  LEVn |LEV1  LEVn  |       -         |LEV1 LEVq|    -   |
!     ---------------------------------------------------------------------
!     |D1 Dn D1 Dq D1 Dr|   ...      |      ...        |  ...    |  ...   |
!     ---------------------------------------------------------------------


!**   INTERFACE.
!     ----------
!       *CALL* *SUVFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        CDCONF   : Configuration for vertical post-processing
!            OUTPUT:
!        KFLDGT1  : number of post-processed fields to be fitted
!        KFLDPDG  : number of post-processed fields to remain unfitted
!        KSPA     : number of underived pp. fields to be fited
!        KSPD     : number of derived pp. fields to be fited, given one subdom.
!        KSPB     : number of derived pp. fields to be fited
!        KFLDGT0  : number of fitted fields to be horizontally post-processed
!        KFLDYN   : number of post-processed dynamic fields.
!        KAVEC    : number of scalar underived vertically pp. fields to be fited
!        KBVEC    : number of vectorial derived vertically pp. fields to be fite
!        KASCA    : number of scalar underived vertically pp. fields to be fited
!        KBSCA    : number of scalar derived vertically pp. fields to be fited
!        KLEI     : number of fields for the inverse Legendre transforms
!        KLED     : number of fields computed from wind for the dir. Leg. transf
!        KAUX3    : number of  3D post-processed fields to remain unfitted
!        KGT03    : number of  3D post-processed fields to be fitted
!        KFLDFPD  : field pointer in all-fields array
!        KBITFPD  : number of bit when writing output file in all-fields array
!        KDOMFPD  : number of subdomains for each field in all-fields array
!        KINDFPD  : indexes of subdomains for each field in all-fields array
!        PLEVD    : level value in all-fields array
!        KFLDAFP  : field pointers in SPAFP
!        KFLDDFP  : field pointers in SPDFP
!        PLEVAFP  : level values in SPAFP
!        PLEVDFP  : level values in SPDFP
!        KFLDFPX  : field pointers in GAUXBUF
!        PLEVFPX  : level values in GAUXBUF
!        KBITFPX  : number of bit when writing out GAUXBUF

!        IMPLICIT ARGUMENTS
!        --------------------
!           YOM4FPOS YOMVPOS YOMAFN

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      LOGICAL LLSCVA(NFPASS)
      INTEGER ISVPP(NFPASS)
      CHARACTER*1 CDCONF
      INTEGER KFLDFPD(NFPDYNB), KBITFPD(NFPDYNB), KDOMFPD(NFPDYNB)
      INTEGER KINDFPD(NFPDOM,NFPDYNB)
      REAL PLEVD(NFPDYNB), PLEVFPX(NFPAUXB)
      INTEGER KBITFPX(NFPAUXB), KFLDFPX(NFPAUXB)

!     IFLDGT1: field pointers in GT1
!     IFLDSPB: field pointers in SPBFP
!     IFLDAUX: field pointers in GAUXBUF

!     ILEVGT1: level pointers in GT1
!     ILEVSPA: level pointers in SPAFP
!     ILEVSPD: level pointers in SPDFP
!     ILEVSPB: level pointers in SPBFP
!     ILEVAUX: level pointers in GAUXBUF

!     ISDOGT1: number of subdomains for each field in GT1
!     ISDOSPA: number of subdomains for each field in SPAFP
!     ISDOSPD: number of subdomains for each field in SPDFP
!     ISDOSPB: number of subdomains for each field in SPBFP
!     ISDOAUX: number of subdomains for each field in GAUXBUF

!     ISDOGT1: subdomains indexes for each field in GT1
!     ISDOSPA: subdomains indexes for each field in SPAFP
!     ISDOSPD: subdomains indexes for each field in SPDFP
!     ISDOSPB: subdomains indexes for each field in SPBFP
!     ISDOAUX: subdomains indexes for each field in GAUXBUF

      INTEGER IFLDGT1(NFPGT1),IFLDAUX(NFPAUXB)
      INTEGER KFLDAFP(NFPSPA),KFLDDFP(NFPSPD),IFLDSPB(NFPSPB)
      INTEGER ILEVGT1(NFPGT1),ILEVAUX(NFPAUXB)
      INTEGER ILEVSPA(NFPSPA),ILEVSPD(NFPSPD),ILEVSPB(NFPSPB)
      INTEGER ISDOGT1(NFPGT1),ISDOAUX(NFPAUXB)
      INTEGER ISDOSPA(NFPSPA),ISDOSPD(NFPSPD),ISDOSPB(NFPSPB)
      INTEGER ISDPGT1(NFPDOM,NFPGT1),ISDPAUX(NFPDOM,NFPAUXB)
      INTEGER ISDPSPA(NFPDOM,NFPSPA),ISDPSPD(NFPDOM,NFPSPD)
      INTEGER ISDPSPB(NFPDOM,NFPSPB)
      REAL PLEVAFP(NFPSPA),PLEVDFP(NFPSPD)


!*       1. INITIALIZE THE LIST OF FIELDS TO POST-PROCESS

      CALL UPDVPOS(CDCONF,
     &             NTFPP,NTFPH,NTFPTH,NTFPPV,NTFPS,NOFP2F,
     &             NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPS,
     &             NAFPP,NAFPH,NAFPT,NAFPV,NAFPS,NOFP2A,
     &             NCPFP,NCHFP,NCTFP,NCVFP,NCSFP,NC2FP,
     &             NPFP,NHFP,NTFP,NVFP,NSFP,
     &             NIPFP,NIHFP,NITFP,NIVFP,NISFP,NI2FP,
     &             LFPMSLP,LFPORO,LFPGM,LFPSP,LFPFOL,
     &             LFPSU1,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS,
     &             NSDOMSLP,NSDOSP,NSDOORO,NSDOGM,NSDOFOL,NSDOSU1,
     &             NSDOSU2,NSDOSU3,NSDOSU4,NSDOSU5,NSDOWWS,
     &             NSDPMSLP,NSDPSP,NSDPORO,NSDPGM,NSDPFOL,NSDPSU1,
     &             NSDPSU2,NSDPSU3,NSDPSU4,NSDPSU5,NSDPWWS,
     &             NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM,
     &             NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR,
     &             NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL,
     &             NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV,
     &             NLEVWEPV,NLEVVMOM,NLEVVORT,NLEVKHI ,NLEVPRES,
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
     &             NSDOUMOM,NSDOTEMP,NSDOGEOP,NSDOWIND,NSDOSHUM,
     &             NSDORHUM,NSDOSCVA,NSDOLWAT,NSDOSNOW,NSDOCLFR,
     &             NSDODIVE,NSDOPSI ,NSDOTETA,NSDOTHPW,NSDOVVEL,
     &             NSDOEPTH,NSDOABSV,NSDOSTDF,NSDOSHDF,NSDOPOTV,
     &             NSDOWEPV,NSDOVMOM,NSDOVORT,NSDOKHI ,NSDOPRES,
     &             NSDOUA01,NSDOUA02,NSDOUA03,NSDOUA04,NSDOUA05,
     &             NSDOUA06,NSDOUA07,NSDOUA08,NSDOUA09,NSDOUA10,
     &             NSDOUA11,NSDOUA12,NSDOUA13,NSDOUA14,NSDOUA15,
     &             NSDOUA16,NSDOPDEP,NSDOVDIV,NSDOWVEL,
     &             NSDPUMOM,NSDPTEMP,NSDPGEOP,NSDPWIND,NSDPSHUM,
     &             NSDPRHUM,NSDPSCVA,NSDPLWAT,NSDPSNOW,NSDPCLFR,
     &             NSDPDIVE,NSDPPSI ,NSDPTETA,NSDPTHPW,NSDPVVEL,
     &             NSDPEPTH,NSDPABSV,NSDPSTDF,NSDPSHDF,NSDPPOTV,
     &             NSDPWEPV,NSDPVMOM,NSDPVORT,NSDPKHI ,NSDPPRES,
     &             NSDPUA01,NSDPUA02,NSDPUA03,NSDPUA04,NSDPUA05,
     &             NSDPUA06,NSDPUA07,NSDPUA08,NSDPUA09,NSDPUA10,
     &             NSDPUA11,NSDPUA12,NSDPUA13,NSDPUA14,NSDPUA15,
     &             NSDPUA16,NSDPPDEP,NSDPVDIV,NSDPWVEL,
     &             XFPLEV,NXFPLEV)


!*       2. SORT FIELDS NICELY AND COMPUTE DIMENSIONS

      IGPP=1
      IMAXLEV=MAX(JPOS3P,JPOS3H,JPOS3TH,JPOS3PV,JPOS3S)
      IGPAUX=-(JPOS3DF*IMAXLEV+JPOS2DF+1)
      IPROMA=1
      CALL SUFPFIT(CDCONF,LFIT2,LFIT3)
      LLDER=(CDCONF.EQ.'V').AND.(CFPFMT.NE.'MODEL')
      LLDIM=.TRUE.
      LLUVDZ=LFPUVDZ.AND.LFIT3
      CALL CPVPOSPR(LLDIM,IGPP,IGPAUX,IPROMA,LFIT2,LFIT3,LLUVDZ,
     &              LFPMSLP,LFPORO ,LFPGM  ,LFPSP  ,LFPFOL ,
     &              LFPSU1 ,LFPSU2 ,LFPSU3 ,LFPSU4 ,LFPSU5 ,LFPWWS,
     &              NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM,
     &              NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR,
     &              NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL,
     &              NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV,
     &              NLEVWEPV,NLEVVMOM,NLEVVORT,NLEVKHI ,NLEVPRES,
     &              NLEVUA01,NLEVUA02,NLEVUA03,NLEVUA04,NLEVUA05,
     &              NLEVUA06,NLEVUA07,NLEVUA08,NLEVUA09,NLEVUA10,
     &              NLEVUA11,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15,
     &              NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL,
     &              LLUMOM,LLVMOM,LLTEMP,LLLWAT,LLSNOW,LLCLFR,LLGEOP,
     &              LLWIND,LLSHUM,LLRHUM,LLDIVE,LLVORT,LLPSI ,LLKHI ,
     &              LLTETA,LLTHPW,LLVVEL,LLEPTH,LLABSV,LLSTDF,LLSHDF,
     &              LLPOTV,LLWEPV,LLSCVA,LLPRES,LLUA01,LLUA02,LLUA03,
     &              LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,LLUA10,
     &              LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,
     &              LLVDIV,LLWVEL,
     &              IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IGEOP,
     &              IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,
     &              IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,
     &              IABSB,ISTDF,ISHDF,IPOTV,IWEPV,ISEAP,IORO ,IGM  ,
     &              ISP  ,IFOL ,IPRES,IUA01,IUA02,IUA03,IUA04,IUA05,
     &              IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,IUA13,
     &              IUA14,IUA15,IUA16,IPDEP,IVDIV,IWVEL,
     &              ISU01,ISU02,ISU03,ISU04,ISU05,IWWS ,
     &              KFLDGT1,KFLDPDG,KSPA,KSPD,KSPB,KFLDGT0,KFLDYN,
     &              KAVEC,KBVEC,KASCA,KBSCA,KLEI,KLED,
     &              KAUX3,KGT03,LLDER)
      ISEAP = 0
      IORO  = 0
      IGM   = 0
      ISP   = 0
      IFOL  = 0
      ISU01 = 0
      ISU02 = 0
      ISU03 = 0
      ISU04 = 0
      ISU05 = 0
      IWWS  = 0
      IUPP  = 0
      IVBB  = 0
      ITPP  = 0
      IGEOP = 0
      IVVEL = 0
      IWIND = 0
      IQPP  = 0
      IHRL  = 0
      DO JVAR=1,NFPASS
        ISVPP(JVAR) = 0
      ENDDO
      IWPP  = 0
      ISPP  = 0
      IAPP  = 0
      IDIV  = 0
      IVORB = 0
      IVOR  = 0
      IDIVB = 0
      IPSI  = 0
      IKHIB = 0
      IKHI  = 0
      IPSIB = 0
      ITETA = 0
      ITHPW = 0
      IEPTH = 0
      IABSV = 0
      IABSB = 0
      ISTDF = 0
      ISHDF = 0
      IPOTV = 0
      IWEPV = 0
      IPRES = 0
      IUA01 = 0
      IUA02 = 0
      IUA03 = 0
      IUA04 = 0
      IUA05 = 0
      IUA06 = 0
      IUA07 = 0
      IUA08 = 0
      IUA09 = 0
      IUA10 = 0
      IUA11 = 0
      IUA12 = 0
      IUA13 = 0
      IUA14 = 0
      IUA15 = 0
      IUA16 = 0
      IPDEP = 0
      IVDIV = 0
      IWVEL = 0
      LLDIM=.FALSE.
      LLUVDZ=.FALSE.
      CALL CPVPOSPR(LLDIM,IGPP,IGPAUX,IPROMA,LFIT2,LFIT3,LLUVDZ,
     &              LFPMSLP,LFPORO ,LFPGM  ,LFPSP  ,LFPFOL ,
     &              LFPSU1 ,LFPSU2 ,LFPSU3 ,LFPSU4 ,LFPSU5 ,LFPWWS,
     &              NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM,
     &              NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR,
     &              NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL,
     &              NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV,
     &              NLEVWEPV,NLEVVMOM,NLEVVORT,NLEVKHI ,NLEVPRES,
     &              NLEVUA01,NLEVUA02,NLEVUA03,NLEVUA04,NLEVUA05,
     &              NLEVUA06,NLEVUA07,NLEVUA08,NLEVUA09,NLEVUA10,
     &              NLEVUA11,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15,
     &              NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL,
     &              LLUMOM,LLVMOM,LLTEMP,LLLWAT,LLSNOW,LLCLFR,LLGEOP,
     &              LLWIND,LLSHUM,LLRHUM,LLDIVE,LLVORT,LLPSI ,LLKHI ,
     &              LLTETA,LLTHPW,LLVVEL,LLEPTH,LLABSV,LLSTDF,LLSHDF,
     &              LLPOTV,LLWEPV,LLSCVA,LLPRES,LLUA01,LLUA02,LLUA03,
     &              LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,LLUA10,
     &              LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,
     &              LLVDIV,LLWVEL,
     &              IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IGEOP,
     &              IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,
     &              IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,
     &              IABSB,ISTDF,ISHDF,IPOTV,IWEPV,ISEAP,IORO ,IGM  ,
     &              ISP  ,IFOL ,IPRES,IUA01,IUA02,IUA03,IUA04,IUA05,
     &              IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,IUA13,
     &              IUA14,IUA15,IUA16,IPDEP,IVDIV,IWVEL,
     &              ISU01,ISU02,ISU03,ISU04,ISU05,IWWS ,
     &              KFLDGT1,KFLDPDG,KSPA,KSPD,KSPB,KFLDGT0,KFLDYN,
     &              KAVEC,KBVEC,KASCA,KBSCA,KLEI,KLED,
     &              KAUX3,KGT03,LLDER)


!*       3. ADRESSES FOR SPECTRAL TRANSFORMS

      NADDWIND=IUPP -1
      NADDPSI =IPSI -1
      NADDDIV =IDIV -1
      NADDVOR =IVOR -1
      NADDABS =IABSV-1


!*       4. INITIALIZE DESCRIPTORS FOR EACH WORKING ARRAY


!*       4.1 DESCRIPTORS FOR GT1 (FITTED FIELDS) AND GAUXBUF (UNFITTED FIELDS)

      CALL CPFPDS(IGPP  ,IFLDGT1,ILEVGT1,ISDOGT1,ISDPGT1,
     &            IGPAUX,IFLDAUX,ILEVAUX,ISDOAUX,ISDPAUX,
     &            IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IGEOP,IWIND,
     &            IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,IKHIB,IPSIB,
     &            IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,IABSB,ISTDF,ISHDF,
     &            IPOTV,IWEPV,ISEAP,IORO ,IGM  ,ISP  ,IFOL ,IPRES,IUA01,
     &            IUA02,IUA03,IUA04,IUA05,IUA06,IUA07,IUA08,IUA09,IUA10,
     &            IUA11,IUA12,IUA13,IUA14,IUA15,IUA16,IPDEP,IVDIV,ISU01,
     &            ISU02,ISU03,ISU04,ISU05,IWWS ,IWVEL,
     &            LLSCVA)


!*       4.2 DESCRIPTORS FOR FITTED FIELDS IN SPECTRAL SPACE

      ISPA2=KFLDGT0-KGT03
      ISPA3=KSPA-ISPA2
      DO JFLD=1,ISPA3
        KFLDAFP(JFLD)=IFLDGT1(JFLD)
        ILEVSPA(JFLD)=ILEVGT1(JFLD)
        ISDOSPA(JFLD)=ISDOGT1(JFLD)
      ENDDO
      DO JFLD=1,ISPA3
        DO JDOM=1,ISDOSPA(JFLD)
          ISDPSPA(JDOM,JFLD)=ISDPGT1(JDOM,JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,KSPD
        KFLDDFP(JFLD)=IFLDGT1(ISPA3+JFLD)
        ILEVSPD(JFLD)=ILEVGT1(ISPA3+JFLD)
        ISDOSPD(JFLD)=ISDOGT1(ISPA3+JFLD)
      ENDDO
      DO JFLD=1,KSPD
        DO JDOM=1,ISDOSPD(JFLD)
          ISDPSPD(JDOM,JFLD)=ISDPGT1(JDOM,ISPA3+JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,ISPA2
        KFLDAFP(ISPA3+JFLD)=IFLDGT1(ISPA3+KSPD+JFLD)
        ILEVSPA(ISPA3+JFLD)=ILEVGT1(ISPA3+KSPD+JFLD)
        ISDOSPA(ISPA3+JFLD)=ISDOGT1(ISPA3+KSPD+JFLD)
      ENDDO
      DO JFLD=1,ISPA2
        DO JDOM=1,ISDOSPA(ISPA3+JFLD)
          ISDPSPA(JDOM,ISPA3+JFLD)=ISDPGT1(JDOM,ISPA3+KSPD+JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,KSPD
        DO JDOM=1,NFPDOM
          IFLDSPB((JFLD-1)*NFPDOM+JDOM)=KFLDDFP(JFLD)
          ILEVSPB((JFLD-1)*NFPDOM+JDOM)=ILEVSPD(JFLD)
          ISDOSPB((JFLD-1)*NFPDOM+JDOM)=0
        ENDDO
        DO JDOM=1,ISDOSPD(JFLD)
          ISDOSPB((JFLD-1)*NFPDOM+ISDPSPD(JDOM,JFLD))=1
          ISDPSPB(1,(JFLD-1)*NFPDOM+ISDPSPD(JDOM,JFLD))=ISDPSPD(JDOM,
     &     JFLD)
        ENDDO
      ENDDO


!*       4.3 DESCRIPTORS FOR ALL FIELDS TO BE HORIZONTALLY POST-PROCESSED

!     3-D FITTED UNDERIVED :
      DO JFLD=1,ISPA3
        KFLDFPD(JFLD)=KFLDAFP(JFLD)
        PLEVD  (JFLD)=XFPLEV(ILEVSPA(JFLD))
        PLEVAFP(JFLD)=XFPLEV(ILEVSPA(JFLD))
        KDOMFPD(JFLD)=ISDOSPA(JFLD)
        DO JDOM=1,KDOMFPD(JFLD)
          KINDFPD(JDOM,JFLD)=ISDPSPA(JDOM,JFLD)
        ENDDO
      ENDDO
!     3-D FITTED DERIVED :
      DO JFLD=1,KSPD
        KFLDFPD(ISPA3+JFLD)=KFLDDFP(JFLD)
        PLEVD  (ISPA3+JFLD)=XFPLEV(ILEVSPD(JFLD))
        KDOMFPD(ISPA3+JFLD)=ISDOSPD(JFLD)
      ENDDO
      DO JFLD=1,KSPD
        DO JDOM=1,ISDOSPD(JFLD)
          KINDFPD(JDOM,ISPA3+JFLD)=ISDPSPD(JDOM,JFLD)
        ENDDO
      ENDDO
      DO JFLD=1,KSPD
        PLEVDFP(JFLD)=XFPLEV(ILEVSPD(JFLD))
      ENDDO
!     2-D FITTED :
      DO JFLD=1,ISPA2
        KFLDFPD(ISPA3+KSPD+JFLD)=KFLDAFP(ISPA3+JFLD)
        PLEVD  (ISPA3+KSPD+JFLD)=0.
        PLEVAFP(ISPA3+JFLD)=0.
        KDOMFPD(ISPA3+KSPD+JFLD)=ISDOSPA(ISPA3+JFLD)
        DO JDOM=1,KDOMFPD(ISPA3+KSPD+JFLD)
          KINDFPD(JDOM,ISPA3+KSPD+JFLD)=ISDPSPA(JDOM,ISPA3+JFLD)
        ENDDO
      ENDDO
!     UNFITTED :
      DO JFLD=1,KAUX3
        KFLDFPD(ISPA3+KSPD+ISPA2+JFLD)=IFLDAUX(JFLD)
        KFLDFPX(JFLD)=IFLDAUX(JFLD)
        PLEVD  (ISPA3+KSPD+ISPA2+JFLD)=XFPLEV(ILEVAUX(JFLD))
        PLEVFPX(JFLD)=XFPLEV(ILEVAUX(JFLD))
        KDOMFPD(ISPA3+KSPD+ISPA2+JFLD)=ISDOAUX(JFLD)
        DO JDOM=1,KDOMFPD(ISPA3+KSPD+ISPA2+JFLD)
          KINDFPD(JDOM,ISPA3+KSPD+ISPA2+JFLD)=ISDPAUX(JDOM,JFLD)
        ENDDO
      ENDDO
      DO JFLD=KAUX3+1,KFLDPDG
        KFLDFPD(ISPA3+KSPD+ISPA2+JFLD)=IFLDAUX(JFLD)
        KFLDFPX(JFLD)=IFLDAUX(JFLD)
        PLEVD  (ISPA3+KSPD+ISPA2+JFLD)=0.
        PLEVFPX(JFLD)=0.
        KDOMFPD(ISPA3+KSPD+ISPA2+JFLD)=ISDOAUX(JFLD)
        DO JDOM=1,KDOMFPD(ISPA3+KSPD+ISPA2+JFLD)
          KINDFPD(JDOM,ISPA3+KSPD+ISPA2+JFLD)=ISDPAUX(JDOM,JFLD)
        ENDDO
      ENDDO


!     3-D FITTED UNDERIVED :
      DO JFLD=1,ISPA3
        KBITFPD(JFLD)=NBIT3DS(KFLDFPD(JFLD))
      ENDDO
!     3-D FITTED DERIVED :
      DO JFLD=ISPA3+1,ISPA3+KSPD
        KBITFPD(JFLD)=NBIT3DS(KFLDFPD(JFLD))
      ENDDO
!     2-D FITTED :
      DO JFLD=ISPA3+KSPD+1,ISPA3+KSPD+ISPA2
        KBITFPD(JFLD)=NBIT2DS(KFLDFPD(JFLD))
      ENDDO
!     3-D UNFITTED :
      DO JFLD=ISPA3+KSPD+ISPA2+1,ISPA3+KSPD+ISPA2+KAUX3
        KBITFPD(JFLD)=NBIT3DS(KFLDFPD(JFLD))
        KBITFPX(JFLD-(ISPA3+KSPD+ISPA2))=NBIT3DS(KFLDFPD(JFLD))
      ENDDO
!     2-D UNFITTED :
      DO JFLD=ISPA3+KSPD+ISPA2+KAUX3+1,KFLDYN
        KBITFPD(JFLD)=NBIT2DS(KFLDFPD(JFLD))
        KBITFPX(JFLD-(ISPA3+KSPD+ISPA2))=NBIT2DS(KFLDFPD(JFLD))
      ENDDO


      RETURN
      END SUBROUTINE SUVFPOS
