SUBROUTINE ENDVPOS(CDCONF,KPCT,&
                &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
                &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
                &KLEVUMOM,KLEVTEMP,KLEVGEOP,KLEVWIND,KLEVSHUM,&
                &KLEVRHUM,KLEVSCVA,KLEVLWAT,KLEVSNOW,KLEVCLFR,KLEVO3MX,&
                &KLEVDIVE,KLEVPSI ,KLEVTETA,KLEVTHPW,KLEVVVEL,&
                &KLEVEPTH,KLEVABSV,KLEVSTDF,KLEVSHDF,KLEVPOTV,&
                &KLEVWEPV,KLEVVMOM,KLEVVORT,KLEVKHI ,KLEVPRES,&
                &KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,&
                &KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,&
                &KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,&
                &KLEVUA16,KLEVPDEP,KLEVVDIV,KLEVWVEL,&
                &KLEVMG  ,&
                &KLVPUMOM,KLVPTEMP,KLVPGEOP,KLVPWIND,KLVPSHUM,&
                &KLVPRHUM,KLVPSCVA,KLVPLWAT,KLVPSNOW,KLVPCLFR,KLVPO3MX,&
                &KLVPDIVE,KLVPPSI ,KLVPTETA,KLVPTHPW,KLVPVVEL,&
                &KLVPEPTH,KLVPABSV,KLVPSTDF,KLVPSHDF,KLVPPOTV,&
                &KLVPWEPV,KLVPVMOM,KLVPVORT,KLVPKHI ,KLVPPRES,&
                &KLVPUA01,KLVPUA02,KLVPUA03,KLVPUA04,KLVPUA05,&
                &KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,&
                &KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,&
                &KLVPUA16,KLVPPDEP,KLVPVDIV,KLVPWVEL,&
                &KLVPMG,&
                &KOPLEV,PXLEV)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPASS   ,NFPXLEV  ,NFPDYNB
USE YOMFPC   , ONLY : NFP3H    ,NFP3S
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSTAP
USE YOMFPIOS , ONLY : NPCKFFPD ,NEXPBFPD ,NPCKFFPA ,NEXPBFPA
USE YOMAFPDS , ONLY : NFPALEV  ,NAFPOS   ,MFPUT2   ,MFPVT2   ,&
            &MFPTT2   ,MFPQT2   ,MFPWT2   ,MFPST2   ,MFPSVT2  ,&
            &MFPSPT2  ,MFPAPT2  ,MFPO3T2  ,MFPUPT2  ,MFPPDE2  ,&
            &MFPVDI2  ,MFPWVE2  ,MFPFI2
USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF   ,NSTAAFPB
USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB

#ifdef DOC

!**** *ENDVPOS*  - END OF VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        TRANSFER OR COMPUTE POST-PROCESSED FIELDS ON HEIGT LEVELS OR ETA
!        LEVELS FROM THE BASIC FIELDS PRE-COMPUTED ON HEIGT LEVELS OR ETA
!        LEVELS AND IN OUTPUT HORIZONTAL GEOMETRY

!**   INTERFACE.
!     ----------
!       *CALL* *ENDVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!     CDCONF    : configuration of work
!     KPCT      : packet number
!     LDMSLP    : .TRUE. if pp of mean sea level pressure
!     LDORO     : .TRUE. if pp of orography in the model
!     LDGM      : .TRUE. if pp of map factor
!     LDSP      : .TRUE. if pp of surface pressure
!     LDLNSP    : .TRUE. if pp of log. surface pressure
!     LDFOL     : .TRUE. if pp of tropopause folding ind.
!     LDSU1     : .TRUE. if pp of surface field nr 1
!     LDSU2     : .TRUE. if pp of surface field nr 2
!     LDSU3     : .TRUE. if pp of surface field nr 3
!     LDSU4     : .TRUE. if pp of surface field nr 4
!     LDSU5     : .TRUE. if pp of surface field nr 5
!     LDWWS     : .TRUE. if pp of surface vertical velocity
!     KLEVUMOM  : number of pp levels for U momentum
!     KLEVVMOM  : number of pp levels for V momentum
!     KLEVTEMP  : number of pp levels for temperature
!     KLEVGEOP  : number of pp levels for geopotential
!     KLEVMG    : number of pp levels for Montgomery geopotential
!     KLEVWIND  : number of pp levels for wind     velocity
!     KLEVSHUM  : number of pp levels for specific humidity
!     KLEVRHUM  : number of pp levels for relative humidity
!     KLEVSCVA  : number of pp levels for passive scalar
!     KLEVLWAT  : number of pp levels for liquid water
!     KLEVSNOW  : number of pp levels for snow
!     KLEVCLFR  : number of pp levels for cloud fraction
!     KLEVO3MX  : number of pp levels for ozone mixing ratio
!     KLEVDIVE  : number of pp levels for Divergence
!     KLEVVORT  : number of pp levels for Vorticity
!     KLEVPSI   : number of pp levels for Potential velocity
!     KLEVKHI   : number of pp levels for Stream function
!     KLEVTETA  : number of pp levels for Potential temperature
!     KLEVTHPW  : number of pp levels for theta'w
!     KLEVVVEL  : number of pp levels for vertical velocity omega
!     KLEVEPTH  : number of pp levels for Equivalent potential temperature
!     KLEVABSV  : number of pp levels for Absolute Vorticity
!     KLEVSTDF  : number of pp levels for Stretching Deformation
!     KLEVSHDF  : number of pp levels for Shearing Deformation
!     KLEVPOTV  : number of pp levels for Potential Vorticity
!     KLEVWEPV  : number of pp levels for Wet Potential Vorticity
!     KLEVPRES  : number of pp levels for Pressure
!     KLEVUA01  : number of pp levels for Upper air field nr 01
!     KLEVUA02  : number of pp levels for Upper air field nr 02
!     KLEVUA03  : number of pp levels for Upper air field nr 03
!     KLEVUA04  : number of pp levels for Upper air field nr 04
!     KLEVUA05  : number of pp levels for Upper air field nr 05
!     KLEVUA06  : number of pp levels for Upper air field nr 06
!     KLEVUA07  : number of pp levels for Upper air field nr 07
!     KLEVUA08  : number of pp levels for Upper air field nr 08
!     KLEVUA09  : number of pp levels for Upper air field nr 09
!     KLEVUA10  : number of pp levels for Upper air field nr 10
!     KLEVUA11  : number of pp levels for Upper air field nr 11
!     KLEVUA12  : number of pp levels for Upper air field nr 12
!     KLEVUA13  : number of pp levels for Upper air field nr 13
!     KLEVUA14  : number of pp levels for Upper air field nr 14
!     KLEVUA15  : number of pp levels for Upper air field nr 15
!     KLEVUA16  : number of pp levels for Upper air field nr 16
!     KLEVPDEP  : number of pp levels for n.-h. pressure departur
!     KLEVVDIV  : number of pp levels for vertical divergence  
!     KLEVWVEL  : number of pp levels for true vertical velocity w
!     KLVPUMOM  : level pointers for U momentum
!     KLVPVMOM  : level pointers for V momentum
!     KLVPTEMP  : level pointers for temperature
!     KLVPGEOP  : level pointers for geopotential
!     KLVPMG    : level pointers for Montgomery geopotential
!     KLVPWIND  : level pointers for wind     velocity
!     KLVPSHUM  : level pointers for specific humidity
!     KLVPRHUM  : level pointers for relative humidity
!     KLVPSCVA  : level pointers for passive scalar
!     KLVPLWAT  : level pointers for liquid water
!     KLVPSNOW  : level pointers for snow
!     KLVPCLFR  : level pointers for cloud fraction
!     KLVPO3MX  : level pointers for ozone mixing ratio
!     KLVPDIVE  : level pointers for Divergence
!     KLVPVORT  : level pointers for Vorticity
!     KLVPPSI   : level pointers for Potential velocity
!     KLVPKHI   : level pointers for Stream function
!     KLVPTETA  : level pointers for Potential temperature
!     KLVPTHPW  : level pointers for theta'w
!     KLVPVVEL  : level pointers for vertical velocity omega
!     KLVPEPTH  : level pointers for Equivalent potential temperature
!     KLVPABSV  : level pointers for Absolute Vorticity
!     KLVPSTDF  : level pointers for Stretching Deformation
!     KLVPSHDF  : level pointers for Shearing Deformation
!     KLVPPOTV  : level pointers for Potential Vorticity
!     KLVPWEPV  : level pointers for Wet Potential Vorticity
!     KLVPPRES  : level pointers for Pressure
!     KLVPUA01  : level pointers for Upper air field nr 01
!     KLVPUA02  : level pointers for Upper air field nr 02
!     KLVPUA03  : level pointers for Upper air field nr 03
!     KLVPUA04  : level pointers for Upper air field nr 04
!     KLVPUA05  : level pointers for Upper air field nr 05
!     KLVPUA06  : level pointers for Upper air field nr 06
!     KLVPUA07  : level pointers for Upper air field nr 07
!     KLVPUA08  : level pointers for Upper air field nr 08
!     KLVPUA09  : level pointers for Upper air field nr 09
!     KLVPUA10  : level pointers for Upper air field nr 10
!     KLVPUA11  : level pointers for Upper air field nr 11
!     KLVPUA12  : level pointers for Upper air field nr 12
!     KLVPUA13  : level pointers for Upper air field nr 13
!     KLVPUA14  : level pointers for Upper air field nr 14
!     KLVPUA15  : level pointers for Upper air field nr 15
!     KLVPUA16  : level pointers for Upper air field nr 16
!     KLVPPDEP  : level pointers for n.-h. pressure departure
!     KLVPVDIV  : level pointers for vertical divergence  
!     KLVPWVEL  : level pointers for true vertical velocity w
!     KOPLEV    : maximum number of post-processing levels
!     PXLEV     : values of the post-processing levels

!        IMPLICIT ARGUMENTS
!        --------------------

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
!        Modified by K. YESSAD (MARCH 1997):
!          - parallelisation of FULL-POS.
!        97-06-02 R.El Khatib 3 NH fields
!        R. El Khatib : 98-10-07 Simplified scanning
!        D.Dent       : 99-05-06 Support for log surface pressure
!        D. Dent      : 00-04-12 Support for computation of 
!                                Montgomery geopotential in full-pos
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVABSV
INTEGER_M :: KLEVCLFR
INTEGER_M :: KLEVO3MX
INTEGER_M :: KLEVDIVE
INTEGER_M :: KLEVEPTH
INTEGER_M :: KLEVGEOP
INTEGER_M :: KLEVMG  
INTEGER_M :: KLEVKHI
INTEGER_M :: KLEVLWAT
INTEGER_M :: KLEVPDEP
INTEGER_M :: KLEVPOTV
INTEGER_M :: KLEVPRES
INTEGER_M :: KLEVPSI
INTEGER_M :: KLEVRHUM
INTEGER_M :: KLEVSHDF
INTEGER_M :: KLEVSHUM
INTEGER_M :: KLEVSNOW
INTEGER_M :: KLEVSTDF
INTEGER_M :: KLEVTEMP
INTEGER_M :: KLEVTETA
INTEGER_M :: KLEVTHPW
INTEGER_M :: KLEVUA01
INTEGER_M :: KLEVUA02
INTEGER_M :: KLEVUA03
INTEGER_M :: KLEVUA04
INTEGER_M :: KLEVUA05
INTEGER_M :: KLEVUA06
INTEGER_M :: KLEVUA07
INTEGER_M :: KLEVUA08
INTEGER_M :: KLEVUA09
INTEGER_M :: KLEVUA10
INTEGER_M :: KLEVUA11
INTEGER_M :: KLEVUA12
INTEGER_M :: KLEVUA13
INTEGER_M :: KLEVUA14
INTEGER_M :: KLEVUA15
INTEGER_M :: KLEVUA16
INTEGER_M :: KLEVUMOM
INTEGER_M :: KLEVVDIV
INTEGER_M :: KLEVVMOM
INTEGER_M :: KLEVVORT
INTEGER_M :: KLEVVVEL
INTEGER_M :: KLEVWEPV
INTEGER_M :: KLEVWIND
INTEGER_M :: KLEVWVEL
INTEGER_M :: KOPLEV
INTEGER_M :: KPCT

!     DUMMY LOGICAL SCALARS
LOGICAL LDFOL
LOGICAL LDGM
LOGICAL LDLNSP
LOGICAL LDMSLP
LOGICAL LDORO
LOGICAL LDSP
LOGICAL LDSU1
LOGICAL LDSU2
LOGICAL LDSU3
LOGICAL LDSU4
LOGICAL LDSU5
LOGICAL LDWWS



!     ==== CONTROL VARIABLES ===

!     IFPCT   : pointer of the subrow
!     LLUMOM  : .TRUE. if U momentum                         pp is requested
!     LLVMOM  : .TRUE. if V momentum                         pp is requested
!     LLTEMP  : .TRUE. if temperature                        pp is requested
!     LLGEOP  : .TRUE. if geopotential                       pp is requested
!     LLMG    : .TRUE. if Montgomery geopotential            pp is requested
!     LLVVEL  : .TRUE. if vertical velocity omega            pp is requested
!     LLSHUM  : .TRUE. if specific humidity                  pp is requested
!     LLRHUM  : .TRUE. if relative humidity                  pp is requested
!     LLSCVA  : .TRUE. if passive scalar                     pp is requested
!     LLLWAT  : .TRUE. if liquid water                       pp is requested
!     LLSNOW  : .TRUE. if snow                               pp is requested
!     LLCLFR  : .TRUE. if cloud fraction                     pp is requested
!     LLO3    : .TRUE. if ozone mixing ratio                 pp is requested
!     LLTHPW  : .TRUE. if theta'w                            pp is requested
!     LLWIND  : .TRUE. if wind     velocity                  pp is requested
!     LLDIVE  : .TRUE. if Divergence                         pp is requested
!     LLVORT  : .TRUE. if Vorticity                          pp is requested
!     LLPSI   : .TRUE. if Potential velocity                 pp is requested
!     LLKHI   : .TRUE. if Stream function                    pp is requested
!     LLTETA  : .TRUE. if Potential temperature              pp is requested
!     LLEPTH  : .TRUE. if Equivalent potential temperature   pp is requested
!     LLABSV  : .TRUE. if Absolute Vorticity                 pp is requested
!     LLSTDF  : .TRUE. if Stretching Deformation             pp is requested
!     LLSHDF  : .TRUE. if Shearing Deformation               pp is requested
!     LLPOTV  : .TRUE. if Potential Vorticity                pp is requested
!     LLWEPV  : .TRUE. if Wet Potential Vorticity            pp is requested
!     LLPRES  : .TRUE. if Pressure                           pp is requested
!     LLUA01  : .TRUE. if upper air field nr 1               pp is requested
!     LLUA02  : .TRUE. if upper air field nr 2               pp is requested
!     LLUA03  : .TRUE. if upper air field nr 3               pp is requested
!     LLUA04  : .TRUE. if upper air field nr 4               pp is requested
!     LLUA05  : .TRUE. if upper air field nr 5               pp is requested
!     LLUA06  : .TRUE. if upper air field nr 6               pp is requested
!     LLUA07  : .TRUE. if upper air field nr 7               pp is requested
!     LLUA08  : .TRUE. if upper air field nr 8               pp is requested
!     LLUA09  : .TRUE. if upper air field nr 9               pp is requested
!     LLUA10  : .TRUE. if upper air field nr 10              pp is requested
!     LLUA11  : .TRUE. if upper air field nr 11              pp is requested
!     LLUA12  : .TRUE. if upper air field nr 12              pp is requested
!     LLUA13  : .TRUE. if upper air field nr 13              pp is requested
!     LLUA14  : .TRUE. if upper air field nr 14              pp is requested
!     LLUA15  : .TRUE. if upper air field nr 15              pp is requested
!     LLUA16  : .TRUE. if upper air field nr 16              pp is requested
!     LLPDEP  : .TRUE. if n.-h. pressure departure           pp is requested
!     LLVDIV  : .TRUE. if vertical divergence                pp is requested
!     LLWVEL  : .TRUE. if true vertical velocity w           pp is requested
!     IGT2    : pointer of GT2 (input data)
!     IDFP    : pointer of GDFP (output data)

CHARACTER*1 CDCONF
LOGICAL LLSCVA(NFPASS)
REAL_B :: PXLEV(KOPLEV)
INTEGER_M :: ISVPP(NFPASS)
INTEGER_M :: KLEVSCVA(NFPASS)
INTEGER_M :: KLVPUMOM(KLEVUMOM), KLVPTEMP(KLEVTEMP), KLVPGEOP(KLEVGEOP)
INTEGER_M :: KLVPMG  (KLEVMG)
INTEGER_M :: KLVPWIND(KLEVWIND), KLVPSHUM(KLEVSHUM), KLVPRHUM(KLEVRHUM)
INTEGER_M :: KLVPLWAT(KLEVLWAT), KLVPSNOW(KLEVSNOW), KLVPCLFR(KLEVCLFR)
INTEGER_M :: KLVPDIVE(KLEVDIVE), KLVPPSI (KLEVPSI ), KLVPTETA(KLEVTETA)
INTEGER_M :: KLVPVORT(KLEVVORT), KLVPKHI (KLEVKHI ), KLVPPRES(KLEVPRES)
INTEGER_M :: KLVPTHPW(KLEVTHPW), KLVPVVEL(KLEVVVEL), KLVPEPTH(KLEVEPTH)
INTEGER_M :: KLVPABSV(KLEVABSV), KLVPSTDF(KLEVSTDF), KLVPSHDF(KLEVSHDF)
INTEGER_M :: KLVPPOTV(KLEVPOTV), KLVPWEPV(KLEVWEPV), KLVPVMOM(KLEVVMOM)
INTEGER_M :: KLVPPDEP(KLEVPDEP), KLVPVDIV(KLEVVDIV), KLVPWVEL(KLEVWVEL)
INTEGER_M :: KLVPUA01(KLEVUA01), KLVPUA02(KLEVUA02), KLVPUA03(KLEVUA03)
INTEGER_M :: KLVPUA04(KLEVUA04), KLVPUA05(KLEVUA05), KLVPUA06(KLEVUA06)
INTEGER_M :: KLVPUA07(KLEVUA07), KLVPUA08(KLEVUA08), KLVPUA09(KLEVUA09)
INTEGER_M :: KLVPUA10(KLEVUA10), KLVPUA11(KLEVUA11), KLVPUA12(KLEVUA12)
INTEGER_M :: KLVPUA13(KLEVUA13), KLVPUA14(KLEVUA14), KLVPUA15(KLEVUA15)
INTEGER_M :: KLVPUA16(KLEVUA16), KLVPO3MX(KLEVO3MX)
INTEGER_M :: KLVPSCVA(NFPXLEV,NFPASS)


!     ==== PRE-PROCESSED FIELDS ===

REAL_B ::    ZDFP(NFPROMAL,NFPDYNB)



!     ==== WORKING ARRAYS ===

REAL_B :: ZSVPP(NFPROMAL,NFPXLEV,NFPASS)
REAL_B :: ZOROG(NFPROMAL), ZVALH(0:NFPALEV), ZVBH(0:NFPALEV)


!     ==== PRE-PROCESSED FIELDS ===

REAL_B :: ZGT2(NFPROMAL,NAFPOS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABSB, IABSV, IAPP, IO3PP, IASCAFP, IAUX3FP, IAVECFP,&
             &IBSCAFP, IBVECFP, IDFP, IDIV, IDIVB, IDUM, &
             &IEND, IEPTH, IFLDGT0, IFLDGT1, IFLDPDG, IFLDYN, &
             &IFOL, IFPCT, IFPROMA, IGEOP, IGM, IGT03FP, &
             &IHRL, IKHI, IKHIB, ILED, ILEI, ILEV, IORO, &
             &IP, IPDEP, IPOTV, IPRES, IPSI, IPSIB, IQPP, &
             &ISEAP, ISHDF, ISP, ISPAFP, ISPBFP, ISPDFP, &
             &ISPP, IST, ISTDF, ISU01, ISU02, ISU03, ISU04, &
             &ISU05, ISVPP0, ITETA, ITHPW, ITPP, IUA01, &
             &IUA02, IUA03, IUA04, IUA05, IUA06, IUA07, &
             &IUA08, IUA09, IUA10, IUA11, IUA12, IUA13, &
             &IUA14, IUA15, IUA16, IUPP, IVBB, IVDIV, IVOR, &
             &IVORB, IVVEL, IWEPV, IWIND, IWPP, IWVEL, &
             &IMG  ,&
             &IWWS, JBSR, JFLD, JG, JGL, JLEV, JVAR, ILNSP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABSV, LLCLFR, LLDIM, LLDIVE, LLEPTH, LLFIT2,&
           &LLFIT3, LLGEOP, LLKHI, LLLWAT, LLPDEP, LLPOTV, &
           &LLMG  ,&
           &LLPRES, LLPSI, LLRHUM, LLSHDF, LLSHUM, LLSNOW, &
           &LLSTDF, LLTEMP, LLTETA, LLTHPW, LLUA01, LLUA02, &
           &LLUA03, LLUA04, LLUA05, LLUA06, LLUA07, LLUA08, &
           &LLUA09, LLUA10, LLUA11, LLUA12, LLUA13, LLUA14, &
           &LLUA15, LLUA16, LLUMOM, LLUVDZ, LLVDIV, LLVMOM, &
           &LLVORT, LLVVEL, LLWEPV, LLWIND, LLWVEL, LLO3



!     Interface for using sc2rdg and sc2wrg

INTERFACE
#include "sc2rdgfp.h"
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1. PREPARATIONS
!           ------------


!*       2. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

DO JBSR=1,NFPBSR(KPCT)
  IFPCT=NFPSTAP(KPCT)+JBSR
  IST =NFPINT(IFPCT,1)
  IEND=NFPINT(IFPCT,2)

!        2.1 READ INPUT DATA

  CALL SC2RDGFP(NFPROMAL,IFPCT,NAFPOS,1,AFPBUF,NLENAFPBL,&
   &NSTAAFPB(IFPCT),1,IST,IEND,NPCKFFPA,NEXPBFPA,ZGT2)


!        2.2 SPLIT WORKING ARRAY FOR OUTPUT FIELDS

  LLDIM=.FALSE.
  LLUVDZ=.FALSE.
  LLFIT2=.FALSE.
  LLFIT3=.FALSE.
  IDUM=9999
  IDFP=1
  IFPROMA=1
  CALL CPVPOSPR(LLDIM,IDUM,IDFP,IFPROMA,LLFIT2,LLFIT3,LLUVDZ,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KLEVUMOM,KLEVTEMP,KLEVGEOP,KLEVWIND,KLEVSHUM,&
   &KLEVRHUM,KLEVSCVA,KLEVLWAT,KLEVSNOW,KLEVCLFR,KLEVO3MX,&
   &KLEVDIVE,KLEVPSI ,KLEVTETA,KLEVTHPW,KLEVVVEL,&
   &KLEVEPTH,KLEVABSV,KLEVSTDF,KLEVSHDF,KLEVPOTV,&
   &KLEVWEPV,KLEVVMOM,KLEVVORT,KLEVKHI ,KLEVPRES,&
   &KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,&
   &KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,&
   &KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,&
   &KLEVUA16,KLEVPDEP,KLEVVDIV,KLEVWVEL,&
   &KLEVMG  ,&
   &LLUMOM,LLVMOM,LLTEMP,LLLWAT,LLSNOW,LLCLFR,LLO3,LLGEOP,&
   &LLWIND,LLSHUM,LLRHUM,LLDIVE,LLVORT,LLPSI ,LLKHI ,&
   &LLTETA,LLTHPW,LLVVEL,LLEPTH,LLABSV,LLSTDF,LLSHDF,&
   &LLPOTV,LLWEPV,LLSCVA,LLPRES,LLUA01,LLUA02,LLUA03,&
   &LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,LLUA10,&
   &LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,&
   &LLVDIV,LLWVEL,&
   &LLMG,&
   &IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IO3PP,IGEOP,&
   &IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,&
   &IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,&
   &IABSB,ISTDF,ISHDF,IPOTV,IWEPV,ISEAP,IORO ,IGM  ,&
   &IMG  ,&
   &ISP  ,ILNSP,IFOL ,IPRES,IUA01,IUA02,IUA03,IUA04,IUA05,&
   &IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,IUA13,&
   &IUA14,IUA15,IUA16,IPDEP,IVDIV,IWVEL,&
   &ISU01,ISU02,ISU03,ISU04,ISU05,IWWS,&
   &IFLDGT1,IFLDPDG,ISPAFP,ISPDFP,ISPBFP,IFLDGT0,IFLDYN,&
   &IAVECFP,IBVECFP,IASCAFP,IBSCAFP,ILEI,ILED,&
   &IAUX3FP,IGT03FP,.FALSE.)

  DO JVAR = NFPASS, 1, -1
    IF (LLSCVA(JVAR)) THEN
      ISVPP0 = ISVPP(JVAR)
    ENDIF
  ENDDO
  DO JFLD= 1, NFPDYNB
    DO JGL = IST, IEND
      ZDFP(JGL,JFLD) = _ZERO_
    ENDDO
  ENDDO

!        2.3 TRANSFER OR COMPUTE OUTPUT FIELDS

  IF (CDCONF == 'L') THEN
    ILEV=NFP3H
  ELSEIF (CDCONF == 'Y') THEN
    ILEV=NFP3S
  ELSE
    CALL ABOR1 (' ENDVPOS : UNKNOWN CONFIGURATION')
  ENDIF
  CALL ENDPOS(NFPROMAL,IST,IEND,ILEV,NFPASS,KOPLEV,PXLEV,NFPALEV,&
   &LLUMOM,LLTEMP,LLSHUM,LLLWAT,LLSNOW,LLSCVA,LLPRES,&
   &LDSP  ,LDLNSP,LLCLFR,LLO3,LLGEOP,LLWIND,LLTETA,LLTHPW,LLRHUM,&
   &LLEPTH,LLUA01,LLUA02,LLUA03,LLUA04,LLUA05,LLUA06,&
   &LLUA07,LLUA08,LLUA09,LLUA10,LLUA11,LLUA12,LLUA13,&
   &LLUA14,LLUA15,LLUA16,LLPDEP,LLVDIV,LLWVEL,&
   &LLMG  ,&
   &KLEVUMOM,KLEVTEMP,KLEVSHUM,KLEVLWAT,KLEVSNOW,&
   &KLEVSCVA,KLEVPRES,KLEVCLFR,KLEVO3MX,KLEVGEOP,KLEVWIND,&
   &KLEVTETA,KLEVTHPW,KLEVRHUM,KLEVEPTH,KLEVWVEL,&
   &KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,&
   &KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,&
   &KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,&
   &KLEVUA16,KLEVPDEP,KLEVVDIV,&
   &KLEVMG  ,&
   &KLVPUMOM,KLVPTEMP,KLVPSHUM,KLVPLWAT,KLVPSNOW,&
   &KLVPSCVA,KLVPPRES,KLVPCLFR,KLVPO3MX,KLVPGEOP,KLVPWIND,&
   &KLVPTETA,KLVPTHPW,KLVPRHUM,KLVPEPTH,KLVPWVEL,&
   &KLVPUA01,KLVPUA02,KLVPUA03,KLVPUA04,KLVPUA05,&
   &KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,&
   &KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,&
   &KLVPUA16,KLVPPDEP,KLVPVDIV,&
   &KLVPMG  ,&
   &ZGT2(1,MFPUT2) ,ZGT2(1,MFPVT2) ,ZGT2(1,MFPTT2) ,&
   &ZGT2(1,MFPQT2) ,ZGT2(1,MFPWT2) ,ZGT2(1,MFPST2) ,&
   &ZGT2(1,MFPSVT2),ZGT2(1,MFPUPT2),ZGT2(1,MFPSPT2),&
   &ZGT2(1,MFPAPT2),ZGT2(1,MFPO3T2),ZGT2(1,MFPPDE2),&
   &ZGT2(1,MFPVDI2),ZGT2(1,MFPWVE2),ZGT2(1,MFPFI2 ),&
   &ZDFP(1,IUPP) ,ZDFP(1,IVBB) ,ZDFP(1,ITPP) ,&
   &ZDFP(1,IQPP) ,ZDFP(1,IWPP) ,ZDFP(1,ISPP) ,&
   &ZSVPP        ,ZDFP(1,IPRES),ZDFP(1,ISP)  ,&
   &ZDFP(1,IAPP) ,ZDFP(1,IO3PP),ZDFP(1,IGEOP),ZDFP(1,IWIND),&
   &ZDFP(1,ITETA),ZDFP(1,ITHPW),ZDFP(1,IHRL) ,&
   &ZDFP(1,IEPTH),ZDFP(1,IMG)  ,&
   &ZDFP(1,IUA01),ZDFP(1,IUA02),&
   &ZDFP(1,IUA03),ZDFP(1,IUA04),ZDFP(1,IUA05),&
   &ZDFP(1,IUA06),ZDFP(1,IUA07),ZDFP(1,IUA08),&
   &ZDFP(1,IUA09),ZDFP(1,IUA10),ZDFP(1,IUA11),&
   &ZDFP(1,IUA12),ZDFP(1,IUA13),ZDFP(1,IUA14),&
   &ZDFP(1,IUA15),ZDFP(1,IUA16),ZDFP(1,IPDEP),&
   &ZDFP(1,IVDIV),ZDFP(1,IWVEL),&
   &ZVALH,ZVBH,ZOROG,ZDFP(1,ILNSP))

  IP=0
  DO JVAR=1,NFPASS
    IF (LLSCVA(JVAR)) THEN
      DO JLEV=1,KLEVSCVA(JVAR)
        IP=IP+1
        DO JG=IST,IEND
          ZDFP(JG,ISVPP0-1+IP)=ZSVPP(JG,JLEV,JVAR)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF (LDMSLP.OR.LDORO.OR.LDGM.OR.LDFOL.OR.LDSU1.OR.LDSU2.OR.LDSU3 &
   &.OR.LDSU4.OR.LDSU5.OR.LLVVEL.OR.LLDIVE.OR.LLVORT.OR.LLPSI.OR.&
   &LLKHI.OR.LLABSV.OR.LLSTDF.OR.LLSHDF.OR.LLPOTV.OR.LLWEPV &
   &.OR.LDWWS) THEN
    CALL ABOR1 ('INTERNAL ERROR IN ENDVPOS')
  ENDIF

!        2.4 WRITE OUT OUTPUT FIELDS IN ARRAY/WORKFILE

  CALL SC2WRGFP(NFPROMAL,IFPCT,NFPDYNB,1,GDFPBUF,NLENDFPBL,&
   &NSTADFPB(IFPCT),1,IST,IEND,NPCKFFPD,NEXPBFPD,ZDFP)


ENDDO

RETURN
END SUBROUTINE ENDVPOS
