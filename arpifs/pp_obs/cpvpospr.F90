SUBROUTINE CPVPOSPR(LDDIM,KGPP,KGPAUX,KPROMA,LDFIT2,LDFIT3,LDUVDZ,&
                &LDMSLP,LDORO ,LDGM  ,LDSP  ,LDLNSP ,LDFOL ,&
                &LDSU1 ,LDSU2 ,LDSU3 ,LDSU4 ,LDSU5 , LDWWS ,&
                &KLEVUMOM,KLEVTEMP,KLEVGEOP,KLEVWIND,KLEVSHUM,&
                &KLEVRHUM,KLEVSCVA,KLEVLWAT,KLEVSNOW,KLEVCLFR,&
                &KLEVO3MX,&
                &KLEVDIVE,KLEVPSI ,KLEVTETA,KLEVTHPW,KLEVVVEL,&
                &KLEVEPTH,KLEVABSV,KLEVSTDF,KLEVSHDF,KLEVPOTV,&
                &KLEVWEPV,KLEVVMOM,KLEVVORT,KLEVKHI ,KLEVPRES,&
                &KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,&
                &KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,&
                &KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,&
                &KLEVUA16,KLEVPDEP,KLEVVDIV,KLEVWVEL,&
                &KLEVMG,&
                &LDUMOM,LDVMOM,LDTEMP,LDLWAT,LDSNOW,LDCLFR,LDO3,LDGEOP,&
                &LDWIND,LDSHUM,LDRHUM,LDDIVE,LDVORT,LDPSI ,LDKHI ,&
                &LDTETA,LDTHPW,LDVVEL,LDEPTH,LDABSV,LDSTDF,LDSHDF,&
                &LDPOTV,LDWEPV,LDSCVA,LDPRES,LDUA01,LDUA02,LDUA03,&
                &LDUA04,LDUA05,LDUA06,LDUA07,LDUA08,LDUA09,LDUA10,&
                &LDUA11,LDUA12,LDUA13,LDUA14,LDUA15,LDUA16,LDPDEP,&
                &LDVDIV,LDWVEL,&
                &LDMG,&
                &KUPP ,KVBB ,KTPP ,KQPP ,KWPP ,KSPP ,KAPP ,KO3PP,KGEOP,&
                &KWIND,KHRL ,KSVPP,KDIV ,KVORB,KDIVB,KVOR ,KPSI ,&
                &KKHIB,KPSIB,KKHI ,KTETA,KTHPW,KVVEL,KEPTH,KABSV,&
                &KABSB,KSTDF,KSHDF,KPOTV,KWEPV,KMSLP,KORO ,KGM  ,&
                &KMG  ,&
                &KSP  ,KLNSP,KFOL ,KPRES,KUA01,KUA02,KUA03,KUA04,&
                &KUA05,KUA06,KUA07,KUA08,KUA09,KUA10,KUA11,KUA12,&
                &KUA13,KUA14,KUA15,KUA16,KPDEP,KVDIV,KWVEL,&
                &KSU01,KSU02,KSU03,KSU04,KSU05,KWWS ,&
                &KFLDGT1,KFLDPDG,KSPA,KSPD,KSPB,KFLDGT0,KFLDYN,&
                &KAVEC,KBVEC,KASCA,KBSCA,KLEI,KLED,KAUX3,KGT03,&
                &LDDER)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPASS   ,NUNDEFLD
USE YOMFPC   , ONLY : NFPDOM   ,LFPUVKP ,LFPGPQ   ,LFPGPL   ,LFPGPI   ,LFPGPA&
                     &,LFPGPO3

#ifdef DOC

!**** *CPVPOSPR*  - COMPUTE FIELD POINTERS FOR VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        Compute the pointers of the post-processing fields so that
!        the fields are stored one after the others in the arrays
!        GT0 (fitted fields) and GAUX (unfited fields).
!        The fields are stored in the following order :
!        1/Underived fields
!           1.1/3D fields
!           1.2/2D fields
!        2/Derived fields
!           2.1/3D fields

!**   INTERFACE.
!     ----------
!       *CALL* *CPVPOSPR*

!        EXPLICIT ARGUMENTS
!        --------------------
!           INPUT  :
!        LDDIM    : .TRUE. if dimensionning should be computed
!        KGPP     : Start pointer for fitted fields
!        KGPAUX   : Start pointer for unfitted fields
!        KPROMA   : Horizontal dimension
!        LDFIT2   : .TRUE. if fit on 2D spectral field
!        LDFIT3   : .TRUE. if fit on 3D spectral field
!        LDUVDZ   : .TRUE. div. and Vor. are computed from wind
!        LDMSLP   : .TRUE. if pp of mean sea level pressure
!        LDORO    : .TRUE. if pp of orography in the model
!        LDGM     : .TRUE. if pp of map factor
!        LDSP     : .TRUE. if pp of surface pressure
!        LDLNSP   : .TRUE. if pp of log. surface pressure
!        LDFOL    : .TRUE. if pp of tropopause folding ind.
!        LDSU1    : .TRUE. if pp of surface field nr 1
!        LDSU2    : .TRUE. if pp of surface field nr 2
!        LDSU3    : .TRUE. if pp of surface field nr 3
!        LDSU4    : .TRUE. if pp of surface field nr 4
!        LDSU5    : .TRUE. if pp of surface field nr 5
!        LDWWS    : .TRUE. if pp of surface vertical velocity
!        KLEVUMOM : number of pp levels for U momentum
!        KLEVVMOM : number of pp levels for V momentum
!        KLEVTEMP : number of pp levels for temperature
!        KLEVGEOP : number of pp levels for geopotential
!        KLEVMG   : number of pp levels for Montgomery geopotential
!        KLEVWIND : number of pp levels for wind     velocity
!        KLEVSHUM : number of pp levels for specific humidity
!        KLEVRHUM : number of pp levels for relative humidity
!        KLEVSCVA : number of pp levels for passive scalar
!        KLEVLWAT : number of pp levels for liquid water
!        KLEVSNOW : number of pp levels for snow
!        KLEVCLFR : number of pp levels for cloud fraction
!        KLEVO3MX : number of pp levels for ozone mixing ratio
!        KLEVDIVE : number of pp levels for Divergence
!        KLEVVORT : number of pp levels for Vorticity
!        KLEVPSI  : number of pp levels for Potential velocity
!        KLEVKHI  : number of pp levels for Stream function
!        KLEVTETA : number of pp levels for Potential temperature
!        KLEVTHPW : number of pp levels for theta'w
!        KLEVVVEL : number of pp levels for vertical velocity omega
!        KLEVEPTH : number of pp levels for Equivalent potential temperature
!        KLEVABSV : number of pp levels for Absolute Vorticity
!        KLEVSTDF : number of pp levels for Stretching Deformation
!        KLEVSHDF : number of pp levels for Shearing Deformation
!        KLEVPOTV : number of pp levels for Potential Vorticity
!        KLEVWEPV : number of pp levels for Wet Potential Vorticity
!        KLEVPRES : number of pp levels for Pressure
!        KLEVUA01 : number of pp levels for Upper air field nr 01
!        KLEVUA02 : number of pp levels for Upper air field nr 02
!        KLEVUA03 : number of pp levels for Upper air field nr 03
!        KLEVUA04 : number of pp levels for Upper air field nr 04
!        KLEVUA05 : number of pp levels for Upper air field nr 05
!        KLEVUA06 : number of pp levels for Upper air field nr 06
!        KLEVUA07 : number of pp levels for Upper air field nr 07
!        KLEVUA08 : number of pp levels for Upper air field nr 08
!        KLEVUA09 : number of pp levels for Upper air field nr 09
!        KLEVUA10 : number of pp levels for Upper air field nr 10
!        KLEVUA11 : number of pp levels for Upper air field nr 11
!        KLEVUA12 : number of pp levels for Upper air field nr 12
!        KLEVUA13 : number of pp levels for Upper air field nr 13
!        KLEVUA14 : number of pp levels for Upper air field nr 14
!        KLEVUA15 : number of pp levels for Upper air field nr 15
!        KLEVUA16 : number of pp levels for Upper air field nr 16
!        KLEVPDEP : number of pp levels for n.-h. pressure departure
!        KLEVVDIV : number of pp levels for vertical divergence
!        KLEVWVEL : number of pp levels for true vertical velocity w
!           OUTPUT:
!        KMSLP    : pointer for mean sea level pressure
!        KORO     : pointer for orography in the model
!        KGM      : pointer for map factor
!        KSP      : pointer for surface pressure
!        KLNSP    : pointer for log. surface pressure
!        KFOL     : pointer for tropopause folding ind.
!        KWWS     : pointer for surface vertical velocity
!        KUPP     : pointer for U momentum
!        KVBB     : pointer for V counterpart of U momentum
!        KTPP     : pointer for temperature
!        KGEOP    : pointer for geopotential
!        KMG      : pointer for Montgomery geopotential
!        KVVEL    : pointer for vertical velocity omega
!        KQPP     : pointer for specific humidity
!        KHRL     : pointer for relative humidity
!        KSVPP    : pointer for passive scalar
!        KWPP     : pointer for liquid water
!        KSPP     : pointer for snow
!        KAPP     : pointer for cloud fraction
!        KO3PP    : pointer for ozone mixing ratio
!        KDIV     : pointer for Divergence
!        KVORB    : pointer for Vorticity counterpart of Divergence
!        KVOR     : pointer for Vorticity
!        KDIVB    : pointer for Divergence counterpart of Vorticity
!        KPSI     : pointer for Potential velocity
!        KKHIB    : pointer for Stream function counterpart of pot. velocity
!        KKHI     : pointer for Stream function
!        KPSIB    : pointer for pot. velocity counterpart of Stream function
!        KTETA    : pointer for Potential temperature
!        KTHPW    : pointer for theta'w
!        KWIND    : pointer for Wind velocity
!        KEPTH    : pointer for Equivalent potential temperature
!        KABSV    : pointer for Absolute Vorticity
!        KABSV    : pointer for Divergence counterpart of Absolute Vorticity
!        KSTDF    : pointer for Stretching Deformation
!        KSHDF    : pointer for Shearing Deformation
!        KPOTV    : pointer for Potential Vorticity
!        KWEPV    : pointer for Wet Potential Vorticity
!        KPRES    : pointer for Pressure
!        KUA01    : pointer for upper air field nr 1
!        KUA02    : pointer for upper air field nr 2
!        KUA03    : pointer for upper air field nr 3
!        KUA04    : pointer for upper air field nr 4
!        KUA05    : pointer for upper air field nr 5
!        KUA06    : pointer for upper air field nr 6
!        KUA07    : pointer for upper air field nr 7
!        KUA08    : pointer for upper air field nr 8
!        KUA09    : pointer for upper air field nr 9
!        KUA10    : pointer for upper air field nr 10
!        KUA11    : pointer for upper air field nr 11
!        KUA12    : pointer for upper air field nr 12
!        KUA13    : pointer for upper air field nr 13
!        KUA14    : pointer for upper air field nr 14
!        KUA15    : pointer for upper air field nr 15
!        KUA16    : pointer for upper air field nr 16
!        KPDEP    : pointer for nh pressure departure 
!        KVDIV    : pointer for vertical divergence
!        KWVEL    : pointer for true vertical velocity w
!        KSU01    : pointer for surface field nr 1
!        KSU02    : pointer for surface field nr 2
!        KSU03    : pointer for surface field nr 3
!        KSU04    : pointer for surface field nr 4
!        KSU05    : pointer for surface field nr 5
!        LDUMOM   : .TRUE. if U momentum                     pp is requested
!        LDVMOM   : .TRUE. if V momentum                     pp is requested
!        LDTEMP   : .TRUE. if temperature                    pp is requested
!        LDGEOP   : .TRUE. if geopotential                   pp is requested
!        LDMG     : .TRUE. if Montgomery geopotential        pp is requested
!        LDWIND   : .TRUE. if wind     velocity              pp is requested
!        LDSHUM   : .TRUE. if specific humidity              pp is requested
!        LDRHUM   : .TRUE. if relative humidity              pp is requested
!        LDSCVA   : .TRUE. if passive scalar                 pp is requested
!        LDLWAT   : .TRUE. if liquid water                   pp is requested
!        LDSNOW   : .TRUE. if snow                           pp is requested
!        LDCLFR   : .TRUE. if cloud fraction                 pp is requested
!        LDO3     : .TRUE. if ozone mixing ratio             pp is requested
!        LDDIVE   : .TRUE. if Divergence                     pp is requested
!        LDVORT   : .TRUE. if Vorticity                      pp is requested
!        LDPSI    : .TRUE. if Potential velocity             pp is requested
!        LDKHI    : .TRUE. if Stream function                pp is requested
!        LDTETA   : .TRUE. if Potential temperature          pp is requested
!        LDTHPW   : .TRUE. if theta'w                        pp is requested
!        LDVVEL   : .TRUE. if vertical velocity omega        pp is requested
!        LDEPTH   : .TRUE. if Equivalent pot. temperature    pp is requested
!        LDABSV   : .TRUE. if Absolute Vorticity             pp is requested
!        LDSTDF   : .TRUE. if Stretching Deformation         pp is requested
!        LDSHDF   : .TRUE. if Shearing Deformation           pp is requested
!        LDPOTV   : .TRUE. if Potential Vorticity            pp is requested
!        LDWEPV   : .TRUE. if Wet Potential Vorticity        pp is requested
!        LDPRES   : .TRUE. if Pressure                       pp is requested
!        LDUA01   : .TRUE. if upper air field nr 1           pp is requested
!        LDUA02   : .TRUE. if upper air field nr 2           pp is requested
!        LDUA03   : .TRUE. if upper air field nr 3           pp is requested
!        LDUA04   : .TRUE. if upper air field nr 4           pp is requested
!        LDUA05   : .TRUE. if upper air field nr 5           pp is requested
!        LDUA06   : .TRUE. if upper air field nr 6           pp is requested
!        LDUA07   : .TRUE. if upper air field nr 7           pp is requested
!        LDUA08   : .TRUE. if upper air field nr 8           pp is requested
!        LDUA09   : .TRUE. if upper air field nr 8           pp is requested
!        LDUA10   : .TRUE. if upper air field nr 10          pp is requested
!        LDUA11   : .TRUE. if upper air field nr 11          pp is requested
!        LDUA12   : .TRUE. if upper air field nr 12          pp is requested
!        LDUA13   : .TRUE. if upper air field nr 13          pp is requested
!        LDUA14   : .TRUE. if upper air field nr 14          pp is requested
!        LDUA15   : .TRUE. if upper air field nr 15          pp is requested
!        LDUA16   : .TRUE. if upper air field nr 16          pp is requested
!        LDPDEP   : .TRUE. if n.-h. pressure departure       pp is requested
!        LDVDIV   : .TRUE. if vertical divergence            pp is requested
!        LDWVEL   : .TRUE. if true vertical velocity         pp is requested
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
!        LDDER    : .TRUE. to compute all 3D fields (except wind components and
!                   Psi, Khi) as horizontal derivatives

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
!        Modified : 95-01-20 Thierry Bergot (spectral filtering for all
!                   3D fields if LDDER=.TRUE., except wind component and Psi/Khi)
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-12-11 Cleanup pp of liquid water
!    D.Dent       : 99-05-06 Support for log surface pressure
!    A.Beljaars   : 00-03-06 Extra field 2 and 3 moved from spectral to gp
!    D. Dent      : 00-04-12 Support for computation of Montgomery geopotential
!    R. El Khatib : 99-12-01 Enable processing of spectral ozone
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KABSB
INTEGER_M :: KABSV
INTEGER_M :: KAPP
INTEGER_M :: KO3PP
INTEGER_M :: KASCA
INTEGER_M :: KAUX3
INTEGER_M :: KAVEC
INTEGER_M :: KBSCA
INTEGER_M :: KBVEC
INTEGER_M :: KDIV
INTEGER_M :: KDIVB
INTEGER_M :: KEPTH
INTEGER_M :: KFLDGT0
INTEGER_M :: KFLDGT1
INTEGER_M :: KFLDPDG
INTEGER_M :: KFLDYN
INTEGER_M :: KFOL
INTEGER_M :: KGEOP
INTEGER_M :: KMG
INTEGER_M :: KGM
INTEGER_M :: KGPAUX
INTEGER_M :: KGPP
INTEGER_M :: KGT03
INTEGER_M :: KHRL
INTEGER_M :: KKHI
INTEGER_M :: KKHIB
INTEGER_M :: KLED
INTEGER_M :: KLEI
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
INTEGER_M :: KLNSP
INTEGER_M :: KMSLP
INTEGER_M :: KORO
INTEGER_M :: KPDEP
INTEGER_M :: KPOTV
INTEGER_M :: KPRES
INTEGER_M :: KPROMA
INTEGER_M :: KPSI
INTEGER_M :: KPSIB
INTEGER_M :: KQPP
INTEGER_M :: KSHDF
INTEGER_M :: KSP
INTEGER_M :: KSPA
INTEGER_M :: KSPB
INTEGER_M :: KSPD
INTEGER_M :: KSPP
INTEGER_M :: KSTDF
INTEGER_M :: KSU01
INTEGER_M :: KSU02
INTEGER_M :: KSU03
INTEGER_M :: KSU04
INTEGER_M :: KSU05
INTEGER_M :: KTETA
INTEGER_M :: KTHPW
INTEGER_M :: KTPP
INTEGER_M :: KUA01
INTEGER_M :: KUA02
INTEGER_M :: KUA03
INTEGER_M :: KUA04
INTEGER_M :: KUA05
INTEGER_M :: KUA06
INTEGER_M :: KUA07
INTEGER_M :: KUA08
INTEGER_M :: KUA09
INTEGER_M :: KUA10
INTEGER_M :: KUA11
INTEGER_M :: KUA12
INTEGER_M :: KUA13
INTEGER_M :: KUA14
INTEGER_M :: KUA15
INTEGER_M :: KUA16
INTEGER_M :: KUPP
INTEGER_M :: KVBB
INTEGER_M :: KVDIV
INTEGER_M :: KVOR
INTEGER_M :: KVORB
INTEGER_M :: KVVEL
INTEGER_M :: KWEPV
INTEGER_M :: KWIND
INTEGER_M :: KWPP
INTEGER_M :: KWVEL
INTEGER_M :: KWWS

!     DUMMY LOGICAL SCALARS
LOGICAL LDABSV
LOGICAL LDCLFR
LOGICAL LDO3
LOGICAL LDDER
LOGICAL LDDIM
LOGICAL LDDIVE
LOGICAL LDEPTH
LOGICAL LDFIT2
LOGICAL LDFIT3
LOGICAL LDFOL
LOGICAL LDGEOP
LOGICAL LDMG
LOGICAL LDGM
LOGICAL LDKHI
LOGICAL LDLNSP
LOGICAL LDLWAT
LOGICAL LDMSLP
LOGICAL LDORO
LOGICAL LDPDEP
LOGICAL LDPOTV
LOGICAL LDPRES
LOGICAL LDPSI
LOGICAL LDRHUM
LOGICAL LDSHDF
LOGICAL LDSHUM
LOGICAL LDSNOW
LOGICAL LDSP
LOGICAL LDSTDF
LOGICAL LDSU1
LOGICAL LDSU2
LOGICAL LDSU3
LOGICAL LDSU4
LOGICAL LDSU5
LOGICAL LDTEMP
LOGICAL LDTETA
LOGICAL LDTHPW
LOGICAL LDUA01
LOGICAL LDUA02
LOGICAL LDUA03
LOGICAL LDUA04
LOGICAL LDUA05
LOGICAL LDUA06
LOGICAL LDUA07
LOGICAL LDUA08
LOGICAL LDUA09
LOGICAL LDUA10
LOGICAL LDUA11
LOGICAL LDUA12
LOGICAL LDUA13
LOGICAL LDUA14
LOGICAL LDUA15
LOGICAL LDUA16
LOGICAL LDUMOM
LOGICAL LDUVDZ
LOGICAL LDVDIV
LOGICAL LDVMOM
LOGICAL LDVORT
LOGICAL LDVVEL
LOGICAL LDWEPV
LOGICAL LDWIND
LOGICAL LDWVEL
LOGICAL LDWWS



LOGICAL LDSCVA(NFPASS)
INTEGER_M :: KSVPP(NFPASS), KLEVSCVA(NFPASS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX2, IGPP2, INSPA2, INSPA3, IPDG, IPTR,&
             &ISPA, ISPA2, ISPA3, ISPD, ISPE, JVAR


!     INSPA3 : number of 3D underived fitted fields
!     INSPA2 : number of 2D fitted fields
!     ------------------------------------------------------------------

!*       1.    FIND 3D FIELDS TO BE POST-PROCESS
!              ---------------------------------

LDUMOM=KLEVUMOM > 0
LDVMOM=KLEVVMOM > 0
LDTEMP=KLEVTEMP > 0
LDLWAT=KLEVLWAT > 0
LDSNOW=KLEVSNOW > 0
LDCLFR=KLEVCLFR > 0
LDO3  =KLEVO3MX > 0
LDGEOP=KLEVGEOP > 0
LDMG  =KLEVMG   > 0
LDWIND=KLEVWIND > 0
LDSHUM=KLEVSHUM > 0
LDRHUM=KLEVRHUM > 0
LDDIVE=KLEVDIVE > 0
LDVORT=KLEVVORT > 0
LDPSI =KLEVPSI  > 0
LDKHI =KLEVKHI  > 0
LDTETA=KLEVTETA > 0
LDTHPW=KLEVTHPW > 0
LDVVEL=KLEVVVEL > 0
LDEPTH=KLEVEPTH > 0
LDABSV=KLEVABSV > 0
LDSTDF=KLEVSTDF > 0
LDSHDF=KLEVSHDF > 0
LDPOTV=KLEVPOTV > 0
LDWEPV=KLEVWEPV > 0
LDPRES=KLEVPRES > 0
LDUA01=KLEVUA01 > 0
LDUA02=KLEVUA02 > 0
LDUA03=KLEVUA03 > 0
LDUA04=KLEVUA04 > 0
LDUA05=KLEVUA05 > 0
LDUA06=KLEVUA06 > 0
LDUA07=KLEVUA07 > 0
LDUA08=KLEVUA08 > 0
LDUA09=KLEVUA09 > 0
LDUA10=KLEVUA10 > 0
LDUA11=KLEVUA11 > 0
LDUA12=KLEVUA12 > 0
LDUA13=KLEVUA13 > 0
LDUA14=KLEVUA14 > 0
LDUA15=KLEVUA15 > 0
LDUA16=KLEVUA16 > 0
LDPDEP=KLEVPDEP > 0
LDVDIV=KLEVVDIV > 0
LDWVEL=KLEVWVEL > 0
DO JVAR=1,NFPASS
  LDSCVA(JVAR)=KLEVSCVA(JVAR) > 0
ENDDO

!*       3.    COMPUTE ADRESS FOR EACH FIELD
!              -----------------------------

IPDG=KGPAUX
ISPE=KGPP
ISPA2=0
ISPA3=0


!*       3.1   3D FIELDS


!*       3.1.1    SPECTRAL UNDERIVED FIELDS


!        3.1.1.1 Choose start adress
IF (LDFIT3) THEN
  IPTR=ISPE
  ISPA3=ISPE
ELSE
  IPTR=IPDG
ENDIF

!        3.1.1.2 Compute field pointers
!     *****************************************************
!     * FULL POS RULE NR 1 : WIND AHEAD !!!               *
!     *****************************************************

KUPP  =NUNDEFLD
KVBB  =NUNDEFLD
KKHIB =NUNDEFLD
KPSI  =NUNDEFLD
KKHI  =NUNDEFLD
KTPP  =NUNDEFLD
KQPP  =NUNDEFLD
KWPP  =NUNDEFLD
KSPP  =NUNDEFLD
KAPP  =NUNDEFLD
KGEOP =NUNDEFLD
KWIND =NUNDEFLD
KHRL  =NUNDEFLD
KTETA =NUNDEFLD
KTHPW =NUNDEFLD
KEPTH =NUNDEFLD
KPRES =NUNDEFLD
KUA01 =NUNDEFLD
KUA02 =NUNDEFLD
KUA03 =NUNDEFLD
KUA04 =NUNDEFLD
KUA05 =NUNDEFLD
KUA06 =NUNDEFLD
KUA07 =NUNDEFLD
KUA08 =NUNDEFLD
KUA09 =NUNDEFLD
KUA10 =NUNDEFLD
KUA11 =NUNDEFLD
KUA12 =NUNDEFLD
KUA13 =NUNDEFLD
KUA14 =NUNDEFLD
KUA15 =NUNDEFLD
KUA16 =NUNDEFLD
KPDEP =NUNDEFLD
KVDIV =NUNDEFLD
KWVEL =NUNDEFLD
KPOTV =NUNDEFLD
KWEPV =NUNDEFLD
KVVEL =NUNDEFLD
KSTDF =NUNDEFLD
KSHDF =NUNDEFLD
KABSV =NUNDEFLD
KABSB =NUNDEFLD
KVOR  =NUNDEFLD
KDIVB =NUNDEFLD
KVORB =NUNDEFLD
KDIV  =NUNDEFLD
KO3PP =NUNDEFLD
KSP   =NUNDEFLD
KLNSP =NUNDEFLD
KMSLP =NUNDEFLD
KORO  =NUNDEFLD
KWWS  =NUNDEFLD
KSU01 =NUNDEFLD
KSU02 =NUNDEFLD
KSU03 =NUNDEFLD
KSU04 =NUNDEFLD
KSU05 =NUNDEFLD
KGM   =NUNDEFLD
KFOL  =NUNDEFLD
DO JVAR=1,NFPASS
  KSVPP(JVAR)=NUNDEFLD
ENDDO


IF (LDUMOM.AND.LDVMOM) THEN
  KUPP=IPTR
  IPTR=IPTR+KPROMA*KLEVUMOM
  KVBB=IPTR
  IPTR=IPTR+KPROMA*KLEVUMOM
ELSEIF(LDUMOM.OR.LDVMOM) THEN
  CALL ABOR1('CPVPOSPR : ONE COMPONENT (U OR V) IS MISSING !')
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 2 : PSI/KHI AFTER WIND !!!       *
!     *****************************************************
IF (LFPUVKP.AND.LDFIT3) THEN
  IF (LDPSI.AND.LDKHI) THEN
    KKHIB=IPTR
    IPTR=IPTR+KPROMA*KLEVPSI
    KPSI=IPTR
    IPTR=IPTR+KPROMA*KLEVPSI
  ELSEIF (LDPSI.OR.LDKHI) THEN
    CALL ABOR1('ONE COMPONENT (PSI OR KHI) IS MISSING !')
  ENDIF
ELSE
  IF (LDPSI ) THEN
    KPSI=IPTR
    IPTR=IPTR+KPROMA*KLEVPSI
  ENDIF
  IF (LDKHI ) THEN
    KKHI=IPTR
    IPTR=IPTR+KPROMA*KLEVKHI
  ENDIF
ENDIF
IF (.NOT.LDDER) THEN
  IF (LDTEMP) THEN
    KTPP=IPTR
    IPTR=IPTR+KPROMA*KLEVTEMP
  ENDIF
  IF (LDSHUM.AND..NOT.LFPGPQ) THEN
    KQPP=IPTR
    IPTR=IPTR+KPROMA*KLEVSHUM
  ENDIF
  IF (LDO3.AND..NOT.LFPGPO3) THEN
    KO3PP=IPTR
    IPTR=IPTR+KPROMA*KLEVO3MX
  ENDIF
  IF (LDLWAT.AND..NOT.LFPGPL) THEN
    KWPP=IPTR
    IPTR=IPTR+KPROMA*KLEVLWAT
  ENDIF
  IF (LDSNOW.AND..NOT.LFPGPI) THEN
    KSPP=IPTR
    IPTR=IPTR+KPROMA*KLEVSNOW
  ENDIF
  IF (LDCLFR.AND..NOT.LFPGPA) THEN
    KAPP=IPTR
    IPTR=IPTR+KPROMA*KLEVCLFR
  ENDIF
  IF (LDGEOP) THEN
    KGEOP=IPTR
    IPTR=IPTR+KPROMA*KLEVGEOP
  ENDIF
  IF (LDMG) THEN
    KMG=IPTR
    IPTR=IPTR+KPROMA*KLEVMG
  ENDIF
  IF (LDWIND) THEN
    KWIND=IPTR
    IPTR=IPTR+KPROMA*KLEVWIND
  ENDIF
  IF (LDRHUM) THEN
    KHRL=IPTR
    IPTR=IPTR+KPROMA*KLEVRHUM
  ENDIF
  DO JVAR=1,NFPASS
    IF (LDSCVA(JVAR)) THEN
      KSVPP(JVAR)=IPTR
      IPTR=IPTR+KPROMA*KLEVSCVA(JVAR)
    ENDIF
  ENDDO
  IF (LDTETA) THEN
    KTETA=IPTR
    IPTR=IPTR+KPROMA*KLEVTETA
  ENDIF
  IF (LDTHPW) THEN
    KTHPW=IPTR
    IPTR=IPTR+KPROMA*KLEVTHPW
  ENDIF
  IF (LDEPTH) THEN
    KEPTH=IPTR
    IPTR=IPTR+KPROMA*KLEVEPTH
  ENDIF
  IF (LDPRES) THEN
    KPRES=IPTR
    IPTR=IPTR+KPROMA*KLEVPRES
  ENDIF
! Only 1 extra spectral fields left here (2 and 3 moved to gp)
  IF (LDUA01) THEN
    KUA01=IPTR
    IPTR=IPTR+KPROMA*KLEVUA01
  ENDIF
  IF (LDPDEP) THEN
    KPDEP=IPTR
    IPTR=IPTR+KPROMA*KLEVPDEP
  ENDIF
  IF (LDVDIV) THEN
    KVDIV=IPTR
    IPTR=IPTR+KPROMA*KLEVVDIV
  ENDIF

ENDIF

!        3.1.1.3 Update start adress for each array PGPP, GAUX
IF (LDFIT3) THEN
  ISPE=IPTR
  INSPA3=(IPTR-ISPA3)/KPROMA
ELSE
  IPDG=IPTR
  INSPA3=0
ENDIF


!*       3.1.2 DERIVED SPECTRAL FIELDS


!        3.1.2.1 Choose start adress
IF (LDFIT3) THEN
  IPTR=ISPE
ELSE
  IPTR=IPDG
ENDIF

!        3.1.2.2 Compute field pointers
IF (LDDER) THEN
  IF (LDTEMP) THEN
    KTPP=IPTR
    IPTR=IPTR+KPROMA*KLEVTEMP
  ENDIF
  IF (LDSHUM.AND..NOT.LFPGPQ) THEN
    KQPP=IPTR
    IPTR=IPTR+KPROMA*KLEVSHUM
  ENDIF
  IF (LDO3.AND..NOT.LFPGPO3) THEN
    KO3PP=IPTR
    IPTR=IPTR+KPROMA*KLEVO3MX
  ENDIF
  IF (LDLWAT.AND..NOT.LFPGPL) THEN
    KWPP=IPTR
    IPTR=IPTR+KPROMA*KLEVLWAT
  ENDIF
  IF (LDSNOW.AND..NOT.LFPGPI) THEN
    KSPP=IPTR
    IPTR=IPTR+KPROMA*KLEVSNOW
  ENDIF
  IF (LDCLFR.AND..NOT.LFPGPA) THEN
    KAPP=IPTR
    IPTR=IPTR+KPROMA*KLEVCLFR
  ENDIF
  IF (LDGEOP) THEN
    KGEOP=IPTR
    IPTR=IPTR+KPROMA*KLEVGEOP
  ENDIF
  IF (LDMG) THEN
    KMG=IPTR
    IPTR=IPTR+KPROMA*KLEVMG
  ENDIF
  IF (LDWIND) THEN
    KWIND=IPTR
    IPTR=IPTR+KPROMA*KLEVWIND
  ENDIF
  IF (LDRHUM) THEN
    KHRL=IPTR
    IPTR=IPTR+KPROMA*KLEVRHUM
  ENDIF
  DO JVAR=1,NFPASS
    IF (LDSCVA(JVAR)) THEN
      KSVPP(JVAR)=IPTR
      IPTR=IPTR+KPROMA*KLEVSCVA(JVAR)
    ENDIF
  ENDDO
  IF (LDTETA) THEN
    KTETA=IPTR
    IPTR=IPTR+KPROMA*KLEVTETA
  ENDIF
  IF (LDTHPW) THEN
    KTHPW=IPTR
    IPTR=IPTR+KPROMA*KLEVTHPW
  ENDIF
  IF (LDEPTH) THEN
    KEPTH=IPTR
    IPTR=IPTR+KPROMA*KLEVEPTH
  ENDIF
  IF (LDPRES) THEN
    KPRES=IPTR
    IPTR=IPTR+KPROMA*KLEVPRES
  ENDIF
! Only 1 extra spectral fields left here (2 and 3 moved to gp)
  IF (LDUA01) THEN
    KUA01=IPTR
    IPTR=IPTR+KPROMA*KLEVUA01
  ENDIF
  IF (LDPDEP) THEN
    KPDEP=IPTR
    IPTR=IPTR+KPROMA*KLEVPDEP
  ENDIF
  IF (LDVDIV) THEN
    KVDIV=IPTR
    IPTR=IPTR+KPROMA*KLEVVDIV
  ENDIF
ENDIF
!     *****************************************************
!     * IF YOU WISH TO ADD NEW DERIVED FIELDS, ADD THEM   *
!     * JUST BELOW THIS COMMENT                           *
!     *****************************************************
IF (LDWVEL) THEN
  KWVEL=IPTR
  IPTR=IPTR+KPROMA*KLEVWVEL
ENDIF
IF (LDPOTV) THEN
  KPOTV=IPTR
  IPTR=IPTR+KPROMA*KLEVPOTV
ENDIF
IF (LDWEPV) THEN
  KWEPV=IPTR
  IPTR=IPTR+KPROMA*KLEVWEPV
ENDIF
IF (LDVVEL) THEN
  KVVEL=IPTR
  IPTR=IPTR+KPROMA*KLEVVVEL
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 6 : STRET. DEF. BEFORE SHEER.DEF *
!     *****************************************************
IF (LDSTDF) THEN
  KSTDF=IPTR
  IPTR=IPTR+KPROMA*KLEVSTDF
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 6 : SHEER. DEF. BEFORE ABS. VOR. *
!     *****************************************************
IF (LDSHDF) THEN
  KSHDF=IPTR
  IPTR=IPTR+KPROMA*KLEVSHDF
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 5 : ABS. VORTICITY BEFORE VORT.  *
!     *****************************************************
IF (LDUVDZ) THEN
  IF (LDABSV) THEN
    KABSV=IPTR
    IPTR=IPTR+KPROMA*KLEVABSV
    KABSB=IPTR
    IPTR=IPTR+KPROMA*KLEVABSV
  ENDIF
ELSE
  IF (LDABSV) THEN
    KABSV=IPTR
    IPTR=IPTR+KPROMA*KLEVABSV
  ENDIF
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 4 : VORTICITY BEFORE DIVERGENCE  *
!     *****************************************************
IF (LDUVDZ) THEN
  IF (LDVORT) THEN
    KVOR=IPTR
    IPTR=IPTR+KPROMA*KLEVVORT
    KDIVB=IPTR
    IPTR=IPTR+KPROMA*KLEVVORT
  ENDIF
ELSE
  IF (LDVORT) THEN
    KVOR=IPTR
    IPTR=IPTR+KPROMA*KLEVVORT
  ENDIF
ENDIF
!     *****************************************************
!     * FULL POS RULE NR 3 : DIVERGENCE LAST    !!!       *
!     *****************************************************
IF (LDUVDZ) THEN
  IF (LDDIVE) THEN
    KDIV=IPTR
    IPTR=IPTR+KPROMA*KLEVDIVE
    KVORB=IPTR
    IPTR=IPTR+KPROMA*KLEVDIVE
  ENDIF
ELSE
  IF (LDDIVE) THEN
    KDIV=IPTR
    IPTR=IPTR+KPROMA*KLEVDIVE
  ENDIF
ENDIF

!        3.1.2.3 Update start adress for each array PGPP, GAUX
IF (LDFIT3) THEN
  ISPE=IPTR
ELSE
  IPDG=IPTR
ENDIF

!*       3.1.3  GRID POINT 3D FIELDS


IPTR=IPDG

IF (LDSHUM.AND.LFPGPQ) THEN
  KQPP=IPTR
  IPTR=IPTR+KPROMA*KLEVSHUM
ENDIF
IF (LDO3.AND.LFPGPO3) THEN
  KO3PP=IPTR
  IPTR=IPTR+KPROMA*KLEVO3MX
ENDIF
IF (LDLWAT.AND.LFPGPL) THEN
  KWPP=IPTR
  IPTR=IPTR+KPROMA*KLEVLWAT
ENDIF
IF (LDSNOW.AND.LFPGPI) THEN
  KSPP=IPTR
  IPTR=IPTR+KPROMA*KLEVSNOW
ENDIF
IF (LDCLFR.AND.LFPGPA) THEN
  KAPP=IPTR
  IPTR=IPTR+KPROMA*KLEVCLFR
ENDIF
! fileds 2 and 3 are here now for ERA40 (spectral before)
IF (LDUA02) THEN
  KUA02=IPTR
  IPTR=IPTR+KPROMA*KLEVUA02
ENDIF
IF (LDUA03) THEN
  KUA03=IPTR
  IPTR=IPTR+KPROMA*KLEVUA03
ENDIF
IF (LDUA04) THEN
  KUA04=IPTR
  IPTR=IPTR+KPROMA*KLEVUA04
ENDIF
IF (LDUA05) THEN
  KUA05=IPTR
  IPTR=IPTR+KPROMA*KLEVUA05
ENDIF
IF (LDUA06) THEN
  KUA06=IPTR
  IPTR=IPTR+KPROMA*KLEVUA06
ENDIF
IF (LDUA07) THEN
  KUA07=IPTR
  IPTR=IPTR+KPROMA*KLEVUA07
ENDIF
IF (LDUA08) THEN
  KUA08=IPTR
  IPTR=IPTR+KPROMA*KLEVUA08
ENDIF
IF (LDUA09) THEN
  KUA09=IPTR
  IPTR=IPTR+KPROMA*KLEVUA09
ENDIF
IF (LDUA10) THEN
  KUA10=IPTR
  IPTR=IPTR+KPROMA*KLEVUA10
ENDIF
IF (LDUA11) THEN
  KUA11=IPTR
  IPTR=IPTR+KPROMA*KLEVUA11
ENDIF
IF (LDUA12) THEN
  KUA12=IPTR
  IPTR=IPTR+KPROMA*KLEVUA12
ENDIF
IF (LDUA13) THEN
  KUA13=IPTR
  IPTR=IPTR+KPROMA*KLEVUA13
ENDIF
IF (LDUA14) THEN
  KUA14=IPTR
  IPTR=IPTR+KPROMA*KLEVUA14
ENDIF
IF (LDUA15) THEN
  KUA15=IPTR
  IPTR=IPTR+KPROMA*KLEVUA15
ENDIF
IF (LDUA16) THEN
  KUA16=IPTR
  IPTR=IPTR+KPROMA*KLEVUA16
ENDIF

IPDG=IPTR


!*       3.2   2D FIELDS




!*       3.2.1   SPECTRAL 2D FIELDS


!        3.2.1.1 Choose start adress
IF (LDFIT2) THEN
  IPTR=ISPE
  ISPA2=ISPE
ELSE
  IPTR=IPDG
ENDIF

!        3.2.1.2 Compute field pointers
!     *****************************************************
!     * BRICOLAGE : SURF.PRESSURE AHEAD !!!               *
!     *****************************************************
IF (LDSP) THEN
  KSP =IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDLNSP) THEN
  KLNSP =IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDMSLP) THEN
  KMSLP=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDORO) THEN
  KORO=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDWWS) THEN
  KWWS=IPTR
  IPTR=IPTR+KPROMA
ENDIF

!        3.2.1.3 Update start adress for each array PGPP, GAUX
IF (LDFIT2) THEN
  ISPE=IPTR
  INSPA2=(IPTR-ISPA2)/KPROMA
ELSE
  IPDG=IPTR
  INSPA2=0
ENDIF



!*    3.2.2   GRID-POINT 2D FIELDS

IPTR=IPDG

IF (LDSU3) THEN
  KSU03=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDSU4) THEN
  KSU04=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDSU5) THEN
  KSU05=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDGM) THEN
  KGM=IPTR
  IPTR=IPTR+KPROMA
ENDIF
IF (LDFOL) THEN
  KFOL=IPTR
  IPTR=IPTR+KPROMA
ENDIF
!     *****************************************************
!     * JET WIND AT BOTTOM !!!                            *
!     *****************************************************
IF (LDSU1.AND.LDSU2) THEN
  KSU01=IPTR
  IPTR=IPTR+KPROMA
  KSU02=IPTR
  IPTR=IPTR+KPROMA
ELSEIF(LDSU1.OR.LDSU2) THEN
  CALL ABOR1('CPVPOSPR : ONE COMPONENT OF JET IS MISSING !')
ENDIF


IPDG=IPTR


!*       4.    COUNT THE NUMBER OF FIELDS IN EACH ARRAY
!              ----------------------------------------


IF (LDDIM) THEN
  KFLDGT1=(ISPE-KGPP)/KPROMA
  KFLDPDG=(IPDG-KGPAUX)/KPROMA
  ISPA=INSPA2+INSPA3
  KSPA   =ISPA
  ISPD   =KFLDGT1-ISPA
  IF (LDUVDZ) THEN
!           2 fields in GT1 : U and V, but only one in SPDFP
    IF (LDDIVE) THEN
      ISPD=ISPD-KLEVDIVE
    ENDIF
    IF (LDVORT) THEN
      ISPD=ISPD-KLEVVORT
    ENDIF
    IF (LDABSV) THEN
      ISPD=ISPD-KLEVABSV
    ENDIF
  ENDIF
  KSPD   =ISPD
  KSPB   =KSPD*NFPDOM
  KFLDGT0=(KSPA+KSPB)
  KFLDYN =KSPA+KSPD+KFLDPDG
  IF (LDFIT3) THEN
    KAVEC =KLEVUMOM*2
    KBVEC =0
  ELSE
    KAVEC =0
    KBVEC =0
  ENDIF
  KASCA  =KSPA-KAVEC
  KBSCA  =KSPB-KBVEC
  KLEI   =2*KFLDGT0
!        Overdimensionning for Legendre inverse transforms on wind :
  IF (LDFIT3) THEN
    KLEI=KLEI+4*KLEVUMOM
  ENDIF
  KLED   =0
!        Overdimensionning for Leg. direct transforms on wind and derivatives
  IF (LDFIT3) THEN
    KLED=KLED+4*KLEVUMOM
    IF (LFPUVKP) THEN
      KLED=KLED+4*KLEVPSI
    ENDIF
    IF (LDUVDZ) THEN
      KLED=KLED+4*(KLEVABSV+KLEVVORT+KLEVDIVE)
    ENDIF
  ENDIF


  IAUX2=0
  IGPP2=0

  IF (LDFOL) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDGM) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDSU1) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDSU2) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDSU3) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDSU4) THEN
    IAUX2=IAUX2+1
  ENDIF
  IF (LDSU5) THEN
    IAUX2=IAUX2+1
  ENDIF

  IF (LDFIT2) THEN
    IF (LDORO) THEN
      IGPP2=IGPP2+1
    ENDIF
    IF (LDSP) THEN
      IGPP2=IGPP2+1
    ENDIF
    IF (LDLNSP) THEN
      IGPP2=IGPP2+1
    ENDIF
    IF (LDMSLP) THEN
      IGPP2=IGPP2+1
    ENDIF
    IF (LDWWS) THEN
      IGPP2=IGPP2+1
    ENDIF
  ELSE
    IF (LDORO) THEN
      IAUX2=IAUX2+1
    ENDIF
    IF (LDSP) THEN
      IAUX2=IAUX2+1
    ENDIF
    IF (LDLNSP) THEN
      IAUX2=IAUX2+1
    ENDIF
    IF (LDMSLP) THEN
      IAUX2=IAUX2+1
    ENDIF
    IF (LDWWS) THEN
      IAUX2=IAUX2+1
    ENDIF
  ENDIF


  KAUX3  =KFLDPDG-IAUX2
  KGT03  =KFLDGT0-IGPP2

ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CPVPOSPR
