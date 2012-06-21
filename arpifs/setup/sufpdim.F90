SUBROUTINE SUFPDIM(KFPGT1,KFPAUXB,KFPSPA,KFPSPD,KFPSPB,KFPGT0B,&
                   &KFPDYNB,KFPAVEC,KFPBVEC,KFPASCA,KFPBSCA,&
                   &KFPLEI,KFPLED,KFPXLEV)


#include "tsmbkind.h"

USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NFPASS
USE PARFPOS  , ONLY : JPOS3DF  ,JPOS2DF  ,JPOS3P   ,JPOS3H   ,&
            &JPOS3TH  ,JPOS3PV  ,JPOS3S
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,NFP3DF   ,NFP2DF   ,&
            &NFP3DFS  ,NFP3DFP  ,NFP3DFH  ,NFP3DFT  ,NFP3DFV  ,&
            &NFP3P    ,NFP3H    ,NFP3TH   ,NFP3PV   ,NFP3S    ,&
            &LFPUVDZ

#ifdef DOC

!**** *SUFPDIM*  - INITIALIZE FULL-POS DIMENSIONING FOR DYNAMICS

!     PURPOSE.
!     --------
!        Computes number of derived/underived fields,
!        number of fitted/unfitted fields,number of scalar/vector fields
!        as if for a given post-processing time step, all the fields were
!        requested at all levels for all subdomains.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDIM*

!        EXPLICIT ARGUMENTS
!        --------------------
! KFPGT1 : max. number of fields to be vertically post-processed
! KFPAUXB: max. number of vertically post-processed fields to remain unfited
! KFPSPA : max. number of underived vertically pp. fields to be fited
! KFPSPD : max. number of derived vertically pp. fields to be fited, given one
!          horizontal subdomain.
! KFPSPB : max. number of derived vertically pp. fields to be fited, given the
!          max. number of horizontal subdomains.
! KFPGT0B: max. number of fields to be horizontally post-processed
! KFPDYNB: max. number of post-processed dynamic fields.
! KFPAVEC: max. number of vectorial underived vertically pp. fields to be fited
! KFPBVEC: max. number of vectorial derived vertically pp. fields to be fited,
!          given the max. number of horizontal subdomains.
! KFPASCA: max. number of scalar underived vertically pp. fields to be fited
! KFPBSCA: max. number of scalar derived vertically pp. fields to be fited,
!          given the max. number of horizontal subdomains.
! KFPLEI : max. number of useful fields in the working arrays for the inverse
!          Legendre transforms.
! KFPLED : max. number of fields computed from wind in the working arrays for
!          the direct Legendre transforms.
! KFPXLEV: max. number of post-processing levels


!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC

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
!                   fields in PV levels except wind component and Psi/Khi)
!        R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 98-08-14 reestablish missing preliminary scan 'M' if 
!                       post-processing on height or eta levels exists.
!        R. El Khatib 98-08-14 Simplify scan controls
!        R. El Khatib : 99-03-09 Simplify fullpos control
!        D.Dent       99-05-06 Support for log surface pressure
!  x     D. Dent      00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFPASCA
INTEGER_M :: KFPAUXB
INTEGER_M :: KFPAVEC
INTEGER_M :: KFPBSCA
INTEGER_M :: KFPBVEC
INTEGER_M :: KFPDYNB
INTEGER_M :: KFPGT0B
INTEGER_M :: KFPGT1
INTEGER_M :: KFPLED
INTEGER_M :: KFPLEI
INTEGER_M :: KFPSPA
INTEGER_M :: KFPSPB
INTEGER_M :: KFPSPD
INTEGER_M :: KFPXLEV



!     ==== DUMMY FOR YOM4FPOS ===

!     ITFPP  : total number of fields in P levels
!     ITFPH  : total number of fields in H levels
!     ITFPTH : total number of fields in THETA levels
!     ITFPPV : total number of fields in PV levels
!     ITFPS  : total number of fields in eta levels

!     IOFPP  : total number of P levels for each field
!     IOFPH  : total number of H levels for each field
!     IOFPTH : total number of THETA levels for each field
!     IOFPPV : total number of PV levels for each field
!     IOFPS  : total number of eta levels for each field

!     IAFPP  : total number of subdomains for each P level of each field
!     IAFPH  : total number of subdomains for each H level of each field
!     IAFPT  : total number of subdomains for each THETA level of each field
!     IAFPV  : total number of subdomains for each PV level of each field
!     IAFPS  : total number of subdomains for each eta level of each field

!     IOFP2F : total number of 2D fields
!     IOFP2A : total number of subdomains for each 2D field

!     ICPFP : field pointers in P levels
!     ICHFP : field pointers in H levels
!     ICTFP : field pointers in THETA levels
!     ICVFP : field pointers in PV levels
!     ICSFP : field pointers in eta levels

!     IPFP : P level pointers for each field
!     IHFP : H level pointers for each field
!     ITFP : THETA level pointers for each field
!     IVFP : PV level pointers for each field
!     ISFP : eta level pointers for each field

!     IIPFP : subdomain index for each P level of each field
!     IIHFP : subdomain index for each H level of each field
!     IITFP : subdomain index for each THETA level of each field
!     IIVFP : subdomain index for each PV level of each field
!     IISFP : subdomain index for each eta level of each field

!     IC2FP : 2-D field pointers
!     II2FP : subdomain index for each 2D field

INTEGER_M :: IOFPP(NFP3DFP), IOFPH(NFP3DFH), IOFPTH(NFP3DFT),&
        &IOFPPV(NFP3DFV), IOFPS(NFP3DFS)
INTEGER_M :: IAFPP(NFP3P,NFP3DFP), IAFPH(NFP3H,NFP3DFH),&
        &IAFPT(NFP3TH,NFP3DFT) ,IAFPV(NFP3PV,NFP3DFV),&
        &IAFPS(NFP3S,NFP3DFS)
INTEGER_M :: ICPFP(NFP3DFP),ICHFP(NFP3DFH),ICTFP(NFP3DFT)
INTEGER_M :: ICVFP(NFP3DFV),ICSFP(NFP3DFS)
INTEGER_M :: IIPFP(NFPDOM,NFP3P,NFP3DFP), IIHFP(NFPDOM,NFP3H,NFP3DFH),&
        &IITFP(NFPDOM,NFP3TH,NFP3DFT),IIVFP(NFPDOM,NFP3PV,NFP3DFV),&
        &IISFP(NFPDOM,NFP3S,NFP3DFS)
INTEGER_M :: IPFP(NFP3P,NFP3DFP),IHFP(NFP3H,NFP3DFH)
INTEGER_M :: ITFP(NFP3TH,NFP3DFT)
INTEGER_M :: ISFP(NFP3S,NFP3DFS),IVFP(NFP3PV,NFP3DFV)

INTEGER_M :: IOFP2A(NFP2DF), IC2FP(NFP2DF), II2FP(NFPDOM,NFP2DF)



!     ==== DUMMY FOR YOMVPOS ===

!     ZFPLEV    : values of post-processing levels

!     ILEVGEOP  : number of pp levels for geopotential
!     ILEVMG    : number of pp levels for Montgomery geopotential
!     ILEVTEMP  : number of pp levels for temperature
!     ILEVUMOM  : number of pp levels for U momentum
!     ILEVVMOM  : number of pp levels for V momentum
!     ILEVSHUM  : number of pp levels for specific humidity
!     ILEVRHUM  : number of pp levels for relative humidity
!     ILEVWIND  : number of pp levels for wind velocity
!     ILEVLWAT  : number of pp levels for liquid water
!     ILEVSNOW  : number of pp levels for snow
!     ILEVCLFR  : number of pp levels for cloud fraction
!     ILEVO3MX  : number of pp levels for ozone mixing ratio
!     ILEVSCVA  : number of pp levels for passive scalar
!     ILEVDIVE  : number of pp levels for Divergence
!     ILEVVORT  : number of pp levels for relative Vorticity
!     ILEVPSI   : number of pp levels for Potential velocity
!     ILEVKHI   : number of pp levels for Stream function
!     ILEVTETA  : number of pp levels for Potential temperature
!     ILEVTHPW  : number of pp levels for theta'w
!     ILEVVVEL  : number of pp levels for Vertical velocity
!     ILEVEPTH  : number of pp levels for Equivalent potential temperature
!     ILEVABSV  : number of pp levels for Absolute Vorticity
!     ILEVSTDF  : number of pp levels for Stretching Deformation
!     ILEVSHDF  : number of pp levels for Shearing Deformation
!     ILEVPOTV  : number of pp levels for Potential Vorticity
!     ILEVWEPV  : number of pp levels for Wet Potential Vorticity
!     ILEVPRES  : number of pp levels for Pressure
!     ILEVUA01  : number of pp levels for upper air field nr 01
!     ILEVUA02  : number of pp levels for upper air field nr 02
!     ILEVUA03  : number of pp levels for upper air field nr 03
!     ILEVUA04  : number of pp levels for Upper air field nr 04
!     ILEVUA05  : number of pp levels for Upper air field nr 05
!     ILEVUA06  : number of pp levels for Upper air field nr 06
!     ILEVUA07  : number of pp levels for Upper air field nr 07
!     ILEVUA08  : number of pp levels for Upper air field nr 08
!     ILEVUA09  : number of pp levels for Upper air field nr 09
!     ILEVUA10  : number of pp levels for Upper air field nr 10
!     ILEVUA11  : number of pp levels for Upper air field nr 11
!     ILEVUA12  : number of pp levels for Upper air field nr 12
!     ILEVUA13  : number of pp levels for Upper air field nr 13
!     ILEVUA14  : number of pp levels for Upper air field nr 14
!     ILEVUA15  : number of pp levels for Upper air field nr 15
!     ILEVUA16  : number of pp levels for Upper air field nr 16
!     ILEVPDEP  : number of pp levels for n.-h. pressure departure
!     ILEVVDIV  : number of pp levels for vertical divergence
!     ILEVWVEL  : number of pp levels for true vertical velocity w

!     ILVPUMOM  : level pointers for U momentum
!     ILVPVMOM  : level pointers for V momentum
!     ILVPTEMP  : level pointers for temperature
!     ILVPSHUM  : level pointers for specific humidity
!     ILVPLWAT  : level pointers for liquid water
!     ILVPSNOW  : level pointers for snow
!     ILVPCLFR  : level pointers for cloud fraction
!     ILVPO3MX  : level pointers for ozone mixing ratio
!     ILVPGEOP  : level pointers for geopotential
!     ILVPMG    : level pointers for Montgomery geopotential
!     ILVPWIND  : level pointers for wind velocity
!     ILVPRHUM  : level pointers for relative humidity
!     ILVPSCVA  : level pointers for passive scalar
!     ILVPDIVE  : level pointers for Divergence
!     ILVPVORT  : level pointers for relative vorticity
!     ILVPPSI   : level pointers for Potential velocity
!     ILVPKHI   : level pointers for Stream function
!     ILVPTETA  : level pointers for Potential temperature
!     ILVPTHPW  : level pointers for theta'w
!     ILVPVVEL  : level pointers for Vertical velocity
!     ILVPEPTH  : level pointers for Equivalent potential temperature
!     ILVPABSV  : level pointers for Absolute Vorticity
!     ILVPSTDF  : level pointers for Stretching Deformation
!     ILVPSHDF  : level pointers for Shearing Deformation
!     ILVPPOTV  : level pointers for Potential Vorticity
!     ILVPWEPV  : level pointers for Wet Potential Vorticity
!     ILVPPRES  : level pointers for Pressure
!     ILVPUA01  : level pointers for upper air field nr 01
!     ILVPUA02  : level pointers for upper air field nr 02
!     ILVPUA03  : level pointers for upper air field nr 03
!     ILVPUA04  : level pointers for Upper air field nr 04
!     ILVPUA05  : level pointers for Upper air field nr 05
!     ILVPUA06  : level pointers for Upper air field nr 06
!     ILVPUA07  : level pointers for Upper air field nr 07
!     ILVPUA08  : level pointers for Upper air field nr 08
!     ILVPUA09  : level pointers for Upper air field nr 09
!     ILVPUA10  : level pointers for Upper air field nr 10
!     ILVPUA11  : level pointers for Upper air field nr 11
!     ILVPUA12  : level pointers for Upper air field nr 12
!     ILVPUA13  : level pointers for Upper air field nr 13
!     ILVPUA14  : level pointers for Upper air field nr 14
!     ILVPUA15  : level pointers for Upper air field nr 15
!     ILVPUA16  : level pointers for Upper air field nr 16
!     ILVPPDEP  : level pointers for n.-h. pressure departure
!     ILVPVDIV  : level pointers for vertical divergence
!     ILVPWVEL  : level pointers for true vertical velocity w

!     ISDOGEOP  : number of subdomains for each level of geopotential
!     ISDOMG    : number of subdomains for each level of Montgomery geopotential
!     ISDOTEMP  : number of subdomains for each level of temperature
!     ISDOUMOM  : number of subdomains for each level of U momentum
!     ISDOVMOM  : number of subdomains for each level of V momentum
!     ISDOSHUM  : number of subdomains for each level of specific humidity
!     ISDORHUM  : number of subdomains for each level of relative humidity
!     ISDOVVEL  : number of subdomains for each level of vertical velocity
!     ISDOLWAT  : number of subdomains for each level of liquid water
!     ISDOSNOW  : number of subdomains for each level of snow
!     ISDOCLFR  : number of subdomains for each level of cloud fraction
!     ISDOO3MX  : number of subdomains for each level of ozone mixing ratio
!     ISDOSCVA  : number of subdomains for each level of passive scalar
!     ISDODIVE  : number of subdomains for each level of Divergence
!     ISDOVORT  : number of subdomains for each level of relative Vorticity
!     ISDOPSI   : number of subdomains for each level of Potential velocity
!     ISDOKHI   : number of subdomains for each level of Stream function
!     ISDOTETA  : number of subdomains for each level of Potential temperature
!     ISDOTHPW  : number of subdomains for each level of theta'w
!     ISDOWIND  : number of subdomains for each level of Wind velocity
!     ISDOEPTH  : number of subdomains for each level of Equivalent potential temperature
!     ISDOABSV  : number of subdomains for each level of Absolute Vorticity
!     ISDOSTDF  : number of subdomains for each level of Stretching Deformation
!     ISDOSHDF  : number of subdomains for each level of Shearing Deformation
!     ISDOPOTV  : number of subdomains for each level of Potential Vorticity
!     ISDOWEPV  : number of subdomains for each level of Wet Potential Vorticity
!     ISDOPRES  : number of subdomains for each level of Pressure
!     ISDOUA01  : number of subdomains for each level of Upper air field nr 01
!     ISDOUA02  : number of subdomains for each level of Upper air field nr 02
!     ISDOUA03  : number of subdomains for each level of Upper air field nr 03
!     ISDOUA04  : number of subdomains for each level of Upper air field nr 04
!     ISDOUA05  : number of subdomains for each level of Upper air field nr 05
!     ISDOUA06  : number of subdomains for each level of Upper air field nr 06
!     ISDOUA07  : number of subdomains for each level of Upper air field nr 07
!     ISDOUA08  : number of subdomains for each level of Upper air field nr 08
!     ISDOUA09  : number of subdomains for each level of Upper air field nr 09
!     ISDOUA10  : number of subdomains for each level of Upper air field nr 10
!     ISDOUA11  : number of subdomains for each level of Upper air field nr 11
!     ISDOUA12  : number of subdomains for each level of Upper air field nr 12
!     ISDOUA13  : number of subdomains for each level of Upper air field nr 13
!     ISDOUA14  : number of subdomains for each level of Upper air field nr 14
!     ISDOUA15  : number of subdomains for each level of Upper air field nr 15
!     ISDOUA16  : number of subdomains for each level of Upper air field nr 16
!     ISDOPDEP  : number of subdomains for each level of n.-h. pressure depart
!     ISDOVDIV  : number of subdomains for each level of vertical divergence
!     ISDOWVEL  : number of subdomains for each level of true vertical velocity w

!     ISDPUMOM  : subdomains pointers for U momentum
!     ISDPVMOM  : subdomains pointers for V momentum
!     ISDPTEMP  : subdomains pointers for temperature
!     ISDPSHUM  : subdomains pointers for specific humidity
!     ISDPLWAT  : subdomains pointers for liquid water
!     ISDPSNOW  : subdomains pointers for snow
!     ISDPCLFR  : subdomains pointers for cloud fraction
!     ISDPO3MX  : subdomains pointers for ozone mixing ratio
!     ISDPGEOP  : subdomains pointers for geopotential
!     ISDPMG    : subdomains pointers for Montgomery geopotential
!     ISDPVVEL  : subdomains pointers for vertical velocity
!     ISDPRHUM  : subdomains pointers for relative humidity
!     ISDPSCVA  : subdomains pointers for passive scalar
!     ISDPDIVE  : subdomains pointers for Divergence
!     ISDPVORT  : subdomains pointers for relative vorticity
!     ISDPPSI   : subdomains pointers for Potential velocity
!     ISDPKHI   : subdomains pointers for Stream function
!     ISDPTETA  : subdomains pointers for Potential temperature
!     ISDPTHPW  : subdomains pointers for theta'w
!     ISDPWIND  : subdomains pointers for Wind velocity
!     ISDPEPTH  : subdomains pointers for Equivalent potential temperature
!     ISDPABSV  : subdomains pointers for Absolute Vorticity
!     ISDPSTDF  : subdomains pointers for Stretching Deformation
!     ISDPSHDF  : subdomains pointers for Shearing Deformation
!     ISDPPOTV  : subdomains pointers for Potential Vorticity
!     ISDPWEPV  : subdomains pointers for Wet Potential Vorticity
!     ISDPPRES  : subdomains pointers for Pressure
!     ISDPUA01  : subdomains pointers for Upper air field nr 01
!     ISDPUA02  : subdomains pointers for Upper air field nr 02
!     ISDPUA03  : subdomains pointers for Upper air field nr 03
!     ISDPUA04  : subdomains pointers for Upper air field nr 04
!     ISDPUA05  : subdomains pointers for Upper air field nr 05
!     ISDPUA06  : subdomains pointers for Upper air field nr 06
!     ISDPUA07  : subdomains pointers for Upper air field nr 07
!     ISDPUA08  : subdomains pointers for Upper air field nr 08
!     ISDPUA09  : subdomains pointers for Upper air field nr 09
!     ISDPUA10  : subdomains pointers for Upper air field nr 10
!     ISDPUA11  : subdomains pointers for Upper air field nr 11
!     ISDPUA12  : subdomains pointers for Upper air field nr 12
!     ISDPUA13  : subdomains pointers for Upper air field nr 13
!     ISDPUA14  : subdomains pointers for Upper air field nr 14
!     ISDPUA15  : subdomains pointers for Upper air field nr 15
!     ISDPUA16  : subdomains pointers for Upper air field nr 16
!     ISDPPDEP  : subdomains pointers for n.-h. pressure departure
!     ISDPVDIV  : subdomains pointers for vertical divergence
!     ISDPWVEL  : subdomains pointers for true vertical velocity w

!     LLMSLP   : .TRUE. if pp of mean sea level pressure
!     LLSP     : .TRUE. if pp of surface pressure
!     LLLNSP   : .TRUE. if pp of surface pressure
!     LLORO    : .TRUE. if pp of orography in the model
!     LLGM     : .TRUE. if pp of map factor             (GRID POINT ONLY)
!     LLFOL    : .TRUE. if pp of tropopause folding ind.(GRID POINT ONLY)
!     LLSU1    : .TRUE. if pp of surface field nr 1
!     LLSU2    : .TRUE. if pp of surface field nr 2
!     LLSU3    : .TRUE. if pp of surface field nr 3
!     LLSU4    : .TRUE. if pp of surface field nr 4
!     LLSU5    : .TRUE. if pp of surface field nr 5
!     LLWWS    : .TRUE. if pp of surface vertical velocity

!     ISDOMSLP   : number of subdomains for mean sea level pressure
!     ISDOSP     : number of subdomains for surface pressure
!     ISDOLNSP   : number of subdomains for log. surface pressure
!     ISDOORO    : number of subdomains for orography in the model
!     ISDOGM     : number of subdomains for map factor
!     ISDOFOL    : number of subdomains for tropopause folding ind.
!     ISDOSU1    : number of subdomains for surface field nr 1
!     ISDOSU2    : number of subdomains for surface field nr 2
!     ISDOSU3    : number of subdomains for surface field nr 3
!     ISDOSU4    : number of subdomains for surface field nr 4
!     ISDOSU5    : number of subdomains for surface field nr 5
!     ISDOWWS    : number of subdomains for surface vertical velocity

!     ISDPMSLP   : subdomain pointers for mean sea level pressure
!     ISDPSP     : subdomain pointers for surface pressure
!     ISDPLNSP   : subdomain pointers for surface pressure
!     ISDPORO    : subdomain pointers for orography in the model
!     ISDPGM     : subdomain pointers for map factor
!     ISDPFOL    : subdomain pointers for tropopause folding ind.
!     ISDPSU1    : subdomain pointers for surface field nr 1
!     ISDPSU2    : subdomain pointers for surface field nr 2
!     ISDPSU3    : subdomain pointers for surface field nr 3
!     ISDPSU4    : subdomain pointers for surface field nr 4
!     ISDPSU5    : subdomain pointers for surface field nr 5
!     ISDPWWS    : subdomain pointers for surface vertical velocity


REAL_B :: ZFPLEV(KFPXLEV)

INTEGER_M :: ILEVSCVA(NFPASS)
INTEGER_M :: ILVPUMOM(KFPXLEV), ILVPDIVE(KFPXLEV), ILVPKHI (KFPXLEV)
INTEGER_M :: ILVPVMOM(KFPXLEV), ILVPTEMP(KFPXLEV), ILVPGEOP(KFPXLEV)
INTEGER_M :: ILVPMG  (KFPXLEV)
INTEGER_M :: ILVPWIND(KFPXLEV), ILVPSHUM(KFPXLEV), ILVPRHUM(KFPXLEV)
INTEGER_M :: ILVPLWAT(KFPXLEV), ILVPSNOW(KFPXLEV), ILVPCLFR(KFPXLEV)
INTEGER_M :: ILVPVORT(KFPXLEV), ILVPPSI (KFPXLEV), ILVPTETA(KFPXLEV)
INTEGER_M :: ILVPTHPW(KFPXLEV), ILVPVVEL(KFPXLEV), ILVPEPTH(KFPXLEV)
INTEGER_M :: ILVPABSV(KFPXLEV), ILVPSTDF(KFPXLEV), ILVPSHDF(KFPXLEV)
INTEGER_M :: ILVPPOTV(KFPXLEV), ILVPWEPV(KFPXLEV), ILVPPRES(KFPXLEV)
INTEGER_M :: ILVPPDEP(KFPXLEV), ILVPVDIV(KFPXLEV), ILVPWVEL(KFPXLEV)
INTEGER_M :: ILVPUA01(KFPXLEV), ILVPUA02(KFPXLEV), ILVPUA03(KFPXLEV)
INTEGER_M :: ILVPUA04(KFPXLEV), ILVPUA05(KFPXLEV), ILVPUA06(KFPXLEV)
INTEGER_M :: ILVPUA07(KFPXLEV), ILVPUA08(KFPXLEV), ILVPUA09(KFPXLEV)
INTEGER_M :: ILVPUA10(KFPXLEV), ILVPUA11(KFPXLEV), ILVPUA12(KFPXLEV)
INTEGER_M :: ILVPUA13(KFPXLEV), ILVPUA14(KFPXLEV), ILVPUA15(KFPXLEV)
INTEGER_M :: ILVPUA16(KFPXLEV), ILVPO3MX(KFPXLEV)
INTEGER_M :: ILVPSCVA(KFPXLEV,NFPASS)

INTEGER_M :: ISDOUMOM(KFPXLEV), ISDODIVE(KFPXLEV), ISDOKHI (KFPXLEV)
INTEGER_M :: ISDOVMOM(KFPXLEV), ISDOTEMP(KFPXLEV), ISDOGEOP(KFPXLEV)
INTEGER_M :: ISDOMG  (KFPXLEV)
INTEGER_M :: ISDOVVEL(KFPXLEV), ISDOSHUM(KFPXLEV), ISDORHUM(KFPXLEV)
INTEGER_M :: ISDOLWAT(KFPXLEV), ISDOSNOW(KFPXLEV), ISDOCLFR(KFPXLEV)
INTEGER_M :: ISDOVORT(KFPXLEV), ISDOPSI (KFPXLEV), ISDOTETA(KFPXLEV)
INTEGER_M :: ISDOTHPW(KFPXLEV), ISDOWIND(KFPXLEV), ISDOEPTH(KFPXLEV)
INTEGER_M :: ISDOABSV(KFPXLEV), ISDOSTDF(KFPXLEV), ISDOSHDF(KFPXLEV)
INTEGER_M :: ISDOPOTV(KFPXLEV), ISDOWEPV(KFPXLEV), ISDOPRES(KFPXLEV)
INTEGER_M :: ISDOPDEP(KFPXLEV), ISDOVDIV(KFPXLEV), ISDOWVEL(KFPXLEV)
INTEGER_M :: ISDOO3MX(KFPXLEV), ISDOSCVA(KFPXLEV,NFPASS)
INTEGER_M :: ISDOUA01(KFPXLEV), ISDOUA02(KFPXLEV), ISDOUA03(KFPXLEV)
INTEGER_M :: ISDOUA04(KFPXLEV), ISDOUA05(KFPXLEV), ISDOUA06(KFPXLEV)
INTEGER_M :: ISDOUA07(KFPXLEV), ISDOUA08(KFPXLEV), ISDOUA09(KFPXLEV)
INTEGER_M :: ISDOUA10(KFPXLEV), ISDOUA11(KFPXLEV), ISDOUA12(KFPXLEV)
INTEGER_M :: ISDOUA13(KFPXLEV), ISDOUA14(KFPXLEV), ISDOUA15(KFPXLEV)
INTEGER_M :: ISDOUA16(KFPXLEV)

INTEGER_M :: ISDPUMOM(NFPDOM,KFPXLEV), ISDPDIVE(NFPDOM,KFPXLEV),&
        &ISDPKHI (NFPDOM,KFPXLEV), ISDPGEOP(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPMG  (NFPDOM,KFPXLEV)
INTEGER_M :: ISDPVMOM(NFPDOM,KFPXLEV), ISDPTEMP(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPVVEL(NFPDOM,KFPXLEV), ISDPSHUM(NFPDOM,KFPXLEV),&
        &ISDPRHUM(NFPDOM,KFPXLEV), ISDPCLFR(NFPDOM,KFPXLEV)    ,&
        &ISDPO3MX(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPLWAT(NFPDOM,KFPXLEV), ISDPSNOW(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPVORT(NFPDOM,KFPXLEV), ISDPPSI (NFPDOM,KFPXLEV),&
        &ISDPTETA(NFPDOM,KFPXLEV), ISDPEPTH(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPTHPW(NFPDOM,KFPXLEV), ISDPWIND(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPABSV(NFPDOM,KFPXLEV), ISDPSTDF(NFPDOM,KFPXLEV),&
        &ISDPSHDF(NFPDOM,KFPXLEV), ISDPPRES(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPPOTV(NFPDOM,KFPXLEV), ISDPWEPV(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPWVEL(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPPDEP(NFPDOM,KFPXLEV), ISDPVDIV(NFPDOM,KFPXLEV)
INTEGER_M :: ISDPSCVA(NFPDOM,KFPXLEV,NFPASS)
INTEGER_M :: ISDPUA01(NFPDOM,KFPXLEV), ISDPUA02(NFPDOM,KFPXLEV),&
        &ISDPUA03(NFPDOM,KFPXLEV), ISDPUA04(NFPDOM,KFPXLEV),&
        &ISDPUA05(NFPDOM,KFPXLEV), ISDPUA06(NFPDOM,KFPXLEV),&
        &ISDPUA07(NFPDOM,KFPXLEV), ISDPUA08(NFPDOM,KFPXLEV),&
        &ISDPUA09(NFPDOM,KFPXLEV), ISDPUA10(NFPDOM,KFPXLEV),&
        &ISDPUA11(NFPDOM,KFPXLEV), ISDPUA12(NFPDOM,KFPXLEV),&
        &ISDPUA13(NFPDOM,KFPXLEV), ISDPUA14(NFPDOM,KFPXLEV),&
        &ISDPUA15(NFPDOM,KFPXLEV), ISDPUA16(NFPDOM,KFPXLEV)

INTEGER_M :: ISDPMSLP(NFPDOM), ISDPSP (NFPDOM), ISDPORO(NFPDOM)
INTEGER_M :: ISDPGM  (NFPDOM), ISDPFOL(NFPDOM), ISDPSU1(NFPDOM)
INTEGER_M :: ISDPSU2 (NFPDOM), ISDPSU3(NFPDOM), ISDPSU4(NFPDOM)
INTEGER_M :: ISDPSU5 (NFPDOM), ISDPWWS(NFPDOM), ISDPLNSP(NFPDOM)


!     ===== DUMMY FOR YOMFP4 ===

!     IGT1FP : number of fields in GT1 (fields to be fited)
!     IAUXFPB: number of fields in GAUXBUF (fields to remain unfited)
!     ISPAFP : number of useful fields in SPAFP
!     ISPBFP : number of useful fields in SPBFP
!     ISPDFP : number of useful fields in SPDFP
!     IGT0FPB: number of fields in GT0BUF during an horizontal pp. time step
!     IDYNFPB: number of fields in GDFPBUF
!     IAVECFP: number of vectorial underived vertically pp. fields to be fited
!     IBVECFP: number of vectorial derived vertically pp. fields to be fited
!     IASCAFP: number of scalar underived vertically pp. fields to be fited
!     IBSCAFP: number of scalar derived vertically pp. fields to be fited,
!     ILEIFP : number of fields in the working arrays for the inverse
!          Legendre transforms.
!     ILEDFP : number of fields in the working arrays for the direct
!          Legendre transforms.

!     ===== OTHER LOCAL VARIABLES =====

CHARACTER*1 CLVFP,CLHFP,CLLFP,CLWFP, CL
CHARACTER*120 CLYFILE
LOGICAL LLSCVA(NFPASS)
INTEGER_M :: ISVPP(NFPASS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABSB, IABSV, IAPP, IO3PP, IASCAFP, IAUX3FP, IAUXFPB,&
             &IAVECFP, IBSCAFP, IBVECFP, IDIV, IDIVB, IDYNFPB, &
             &IEN, IEPTH, IFOL, IFPLEV, IGEOP, IGM, IGPAUX, &
             &IMG, &
             &IGPP, IGT03FP, IGT0FPB, IGT1FP, IHRL, IKHI, &
             &IKHIB, ILEDFP, ILEIFP, ILEVABSV, ILEVCLFR, ILEVO3MX, &
             &ILEVDIVE, ILEVEPTH, ILEVGEOP, ILEVKHI, ILEVLWAT, &
             &ILEVPDEP, ILEVPOTV, ILEVPRES, ILEVPSI, ILEVRHUM, &
             &ILEVSHDF, ILEVSHUM, ILEVSNOW, ILEVSTDF, ILEVTEMP, &
             &ILEVTETA, ILEVTHPW, ILEVUA01, ILEVUA02, ILEVUA03, &
             &ILEVUA04, ILEVUA05, ILEVUA06, ILEVUA07, ILEVUA08, &
             &ILEVUA09, ILEVUA10, ILEVUA11, ILEVUA12, ILEVUA13, &
             &ILEVUA14, ILEVUA15, ILEVUA16, ILEVUMOM, ILEVVDIV, &
             &ILEVVMOM, ILEVVORT, ILEVVVEL, ILEVWEPV, ILEVWIND, &
             &ILEVWVEL, ILNSP, IMAXLEV, IOFP2F, IORO, IPDEP, &
             &IPOTV, IPRES, IPROMA, IPSI, IPSIB, IQPP, &
             &ISDOFOL, ISDOGM, ISDOLNSP, ISDOMSLP, ISDOORO, &
             &ISDOSP, ISDOSU1, ISDOSU2, ISDOSU3, ISDOSU4, &
             &ISDOSU5, ISDOWWS, ISEAP, ISHDF, ISP, ISPAFP, &
             &ISPBFP, ISPDFP, ISPP, IST, ISTDF, ISU01, &
             &ISU02, ISU03, ISU04, ISU05, ITETA, ITFPH, &
             &ITFPP, ITFPPV, ITFPS, ITFPTH, ITHPW, ITPP, &
             &IUA01, IUA02, IUA03, IUA04, IUA05, IUA06, &
             &IUA07, IUA08, IUA09, IUA10, IUA11, IUA12, &
             &IUA13, IUA14, IUA15, IUA16, IUPP, IVBB, IVDIV, &
             &IVOR, IVORB, IVVEL, IWEPV, IWIND, IWPP, IWVEL, &
             &IWWS, JSCAN, ILEVMG

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABSV, LLCLFR, LLO3, LLDER, LLDIM, LLDIVE, LLEPTH,&
           &LLFIT2, LLFIT3, LLFOL, LLGEOP, LLGM, LLKHI, &
           &LLMG  , &
           &LLLNSP, LLLWAT, LLMSLP, LLNOPPFIL, LLORO, &
           &LLPDEP, LLPOTV, LLPRES, LLPSI, LLRHUM, LLSHDF, &
           &LLSHUM, LLSNOW, LLSP, LLSTDF, LLSU1, LLSU2, &
           &LLSU3, LLSU4, LLSU5, LLTEMP, LLTETA, LLTHPW, &
           &LLUA01, LLUA02, LLUA03, LLUA04, LLUA05, LLUA06, &
           &LLUA07, LLUA08, LLUA09, LLUA10, LLUA11, LLUA12, &
           &LLUA13, LLUA14, LLUA15, LLUA16, LLUMOM, LLUVDZ, &
           &LLVDIV, LLVMOM, LLVORT, LLVVEL, LLWEPV, LLWIND, &
           &LLWVEL, LLWWS


! -------------------------------------------------------------------------

!*       1.  Pre-initialize the list of the fields to post-process

LLLNSP=.FALSE.
LLNOPPFIL=.TRUE.
CALL SUFPDYN(ITFPP,ITFPH,ITFPTH,ITFPPV,ITFPS,IOFP2F,&
             &IOFPP,IOFPH,IOFPTH,IOFPPV,IOFPS,&
             &IAFPP,IAFPH,IAFPT,IAFPV,IAFPS,IOFP2A,&
             &ICPFP,ICHFP,ICTFP,ICVFP,ICSFP,IC2FP,&
             &IPFP,IHFP,ITFP,IVFP,ISFP,&
             &IIPFP,IIHFP,IITFP,IIVFP,IISFP,II2FP,&
             &LLNOPPFIL,CLYFILE)

!*       2.  Find maximum dimensions for the working arrays

KFPGT1 =0
KFPAUXB=0
KFPSPA =0
KFPSPD =0
KFPSPB =0
KFPGT0B=0
KFPDYNB=0
KFPAVEC=0
KFPBVEC=0
KFPASCA=0
KFPBSCA=0
KFPLEI =0
KFPLED =0

IF (NFPCT0 >= 0) THEN
  IST=1
  IEN=5
ELSE
  IST=0
  IEN=0
ENDIF

JSCAN=IEN
DO WHILE (JSCAN >= IST)
  CALL SUFPCONF(JSCAN,CLVFP,CLHFP,CLLFP,CLWFP,CFPFMT)
  IF (CLLFP == '0') THEN
    CL=CLVFP
  ELSE
    CL=CLLFP
  ENDIF
  CALL UPDVPOS(CL,&
   &ITFPP,ITFPH,ITFPTH,ITFPPV,ITFPS,IOFP2F,&
   &IOFPP,IOFPH,IOFPTH,IOFPPV,IOFPS,&
   &IAFPP,IAFPH,IAFPT,IAFPV,IAFPS,IOFP2A,&
   &ICPFP,ICHFP,ICTFP,ICVFP,ICSFP,IC2FP,&
   &IPFP,IHFP,ITFP,IVFP,ISFP,&
   &IIPFP,IIHFP,IITFP,IIVFP,IISFP,II2FP,&
   &LLMSLP,LLORO,LLGM,LLSP,LLFOL,&
   &LLSU1,LLSU2,LLSU3,LLSU4,LLSU5,LLWWS,&
   &ISDOMSLP,ISDOSP,ISDOORO,ISDOGM,ISDOFOL,ISDOSU1,&
   &ISDOSU2,ISDOSU3,ISDOSU4,ISDOSU5,ISDOWWS,&
   &ISDPMSLP,ISDPSP,ISDPORO,ISDPGM,ISDPFOL,ISDPSU1,&
   &ISDPSU2,ISDPSU3,ISDPSU4,ISDPSU5,ISDPWWS,&
   &ILEVUMOM,ILEVTEMP,ILEVGEOP,ILEVWIND,ILEVSHUM,&
   &ILEVRHUM,ILEVSCVA,ILEVLWAT,ILEVSNOW,ILEVCLFR,ILEVO3MX,&
   &ILEVDIVE,ILEVPSI ,ILEVTETA,ILEVTHPW,ILEVVVEL,&
   &ILEVEPTH,ILEVABSV,ILEVSTDF,ILEVSHDF,ILEVPOTV,&
   &ILEVWEPV,ILEVVMOM,ILEVVORT,ILEVKHI ,ILEVPRES,&
   &ILEVUA01,ILEVUA02,ILEVUA03,ILEVUA04,ILEVUA05,&
   &ILEVUA06,ILEVUA07,ILEVUA08,ILEVUA09,ILEVUA10,&
   &ILEVUA11,ILEVUA12,ILEVUA13,ILEVUA14,ILEVUA15,&
   &ILEVUA16,ILEVPDEP,ILEVVDIV,ILEVWVEL,&
   &ILEVMG,&
   &ILVPUMOM,ILVPTEMP,ILVPGEOP,ILVPWIND,ILVPSHUM,&
   &ILVPRHUM,ILVPSCVA,ILVPLWAT,ILVPSNOW,ILVPCLFR,ILVPO3MX,&
   &ILVPDIVE,ILVPPSI ,ILVPTETA,ILVPTHPW,ILVPVVEL,&
   &ILVPEPTH,ILVPABSV,ILVPSTDF,ILVPSHDF,ILVPPOTV,&
   &ILVPWEPV,ILVPVMOM,ILVPVORT,ILVPKHI ,ILVPPRES,&
   &ILVPUA01,ILVPUA02,ILVPUA03,ILVPUA04,ILVPUA05,&
   &ILVPUA06,ILVPUA07,ILVPUA08,ILVPUA09,ILVPUA10,&
   &ILVPUA11,ILVPUA12,ILVPUA13,ILVPUA14,ILVPUA15,&
   &ILVPUA16,ILVPPDEP,ILVPVDIV,ILVPWVEL,&
   &ILVPMG  ,&
   &ISDOUMOM,ISDOTEMP,ISDOGEOP,ISDOWIND,ISDOSHUM,&
   &ISDORHUM,ISDOSCVA,ISDOLWAT,ISDOSNOW,ISDOCLFR,ISDOO3MX,&
   &ISDODIVE,ISDOPSI ,ISDOTETA,ISDOTHPW,ISDOVVEL,&
   &ISDOEPTH,ISDOABSV,ISDOSTDF,ISDOSHDF,ISDOPOTV,&
   &ISDOWEPV,ISDOVMOM,ISDOVORT,ISDOKHI ,ISDOPRES,&
   &ISDOUA01,ISDOUA02,ISDOUA03,ISDOUA04,ISDOUA05,&
   &ISDOUA06,ISDOUA07,ISDOUA08,ISDOUA09,ISDOUA10,  &
   &ISDOUA11,ISDOUA12,ISDOUA13,ISDOUA14,ISDOUA15,&
   &ISDOUA16,ISDOPDEP,ISDOVDIV,ISDOWVEL,&
   &ISDOMG  ,&
   &ISDPUMOM,ISDPTEMP,ISDPGEOP,ISDPWIND,ISDPSHUM,&
   &ISDPRHUM,ISDPSCVA,ISDPLWAT,ISDPSNOW,ISDPCLFR,ISDPO3MX,&
   &ISDPDIVE,ISDPPSI ,ISDPTETA,ISDPTHPW,ISDPVVEL,&
   &ISDPEPTH,ISDPABSV,ISDPSTDF,ISDPSHDF,ISDPPOTV,&
   &ISDPWEPV,ISDPVMOM,ISDPVORT,ISDPKHI ,ISDPPRES,&
   &ISDPUA01,ISDPUA02,ISDPUA03,ISDPUA04,ISDPUA05,&
   &ISDPUA06,ISDPUA07,ISDPUA08,ISDPUA09,ISDPUA10,&
   &ISDPUA11,ISDPUA12,ISDPUA13,ISDPUA14,ISDPUA15,&
   &ISDPUA16,ISDPPDEP,ISDPVDIV,ISDPWVEL,&
   &ISDPMG  ,&
   &ISDOLNSP,ISDPLNSP,LLLNSP,&
   &ZFPLEV,IFPLEV)
  IGPP=1
  IMAXLEV=MAX(JPOS3P,JPOS3H,JPOS3TH,JPOS3PV,JPOS3S)
  IGPAUX=-(JPOS3DF*IMAXLEV+JPOS2DF+1)
  IPROMA=1
  CALL SUFPFIT(CLVFP,LLFIT2,LLFIT3)
  LLDER=(CLVFP == 'V').AND.(CFPFMT /= 'MODEL')
  LLDIM=.TRUE.
  LLUVDZ=LFPUVDZ.AND.LLFIT3
  CALL CPVPOSPR(LLDIM,IGPP,IGPAUX,IPROMA,LLFIT2,LLFIT3,LLUVDZ,&
   &LLMSLP,LLORO ,LLGM ,LLSP ,LLLNSP,LLFOL ,&
   &LLSU1 ,LLSU2 ,LLSU3,LLSU4,LLSU5 ,LLWWS,&
   &ILEVUMOM,ILEVTEMP,ILEVGEOP,ILEVWIND,ILEVSHUM,&
   &ILEVRHUM,ILEVSCVA,ILEVLWAT,ILEVSNOW,ILEVCLFR,ILEVO3MX,&
   &ILEVDIVE,ILEVPSI ,ILEVTETA,ILEVTHPW,ILEVVVEL,&
   &ILEVEPTH,ILEVABSV,ILEVSTDF,ILEVSHDF,ILEVPOTV,&
   &ILEVWEPV,ILEVVMOM,ILEVVORT,ILEVKHI ,ILEVPRES,&
   &ILEVUA01,ILEVUA02,ILEVUA03,ILEVUA04,ILEVUA05,&
   &ILEVUA06,ILEVUA07,ILEVUA08,ILEVUA09,ILEVUA10,&
   &ILEVUA11,ILEVUA12,ILEVUA13,ILEVUA14,ILEVUA15,&
   &ILEVUA16,ILEVPDEP,ILEVVDIV,ILEVWVEL,&
   &ILEVMG,&
   &LLUMOM,LLVMOM,LLTEMP,LLLWAT,LLSNOW,LLCLFR,LLO3,LLGEOP,&
   &LLWIND,LLSHUM,LLRHUM,LLDIVE,LLVORT,LLPSI ,LLKHI ,&
   &LLTETA,LLTHPW,LLVVEL,LLEPTH,LLABSV,LLSTDF,LLSHDF,&
   &LLPOTV,LLWEPV,LLSCVA,LLPRES,LLUA01,LLUA02,LLUA03,&
   &LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,LLUA10,&
   &LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,&
   &LLVDIV,LLWVEL,&
   &LLMG  ,&
   &IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IO3PP ,IGEOP,&
   &IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,&
   &IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,&
   &IABSB,ISTDF,ISHDF,IPOTV,IWEPV,ISEAP,IORO ,IGM  ,&
   &IMG  ,&
   &ISP  ,ILNSP,IFOL ,IPRES,IUA01,IUA02,IUA03,IUA04,IUA05,&
   &IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,IUA13,&
   &IUA14,IUA15,IUA16,IPDEP,IVDIV,&
   &IWVEL,ISU01,ISU02,ISU03,ISU04,ISU05,IWWS ,&
   &IGT1FP,IAUXFPB,ISPAFP,ISPDFP,ISPBFP,IGT0FPB,IDYNFPB,&
   &IAVECFP,IBVECFP,IASCAFP,IBSCAFP,ILEIFP,ILEDFP,&
   &IAUX3FP,IGT03FP,LLDER)

  KFPGT1 =MAX(KFPGT1 ,IGT1FP)
  KFPAUXB=MAX(KFPAUXB,IAUXFPB)
  KFPSPA =MAX(KFPSPA ,ISPAFP)
  KFPSPD =MAX(KFPSPD ,ISPDFP)
  KFPSPB =MAX(KFPSPB ,ISPBFP)
  KFPGT0B=MAX(KFPGT0B,IGT0FPB)
  KFPDYNB=MAX(KFPDYNB,IDYNFPB)
  KFPAVEC=MAX(KFPAVEC,IAVECFP)
  KFPBVEC=MAX(KFPBVEC,IBVECFP)
  KFPASCA=MAX(KFPASCA,IASCAFP)
  KFPBSCA=MAX(KFPBSCA,IBSCAFP)
  KFPLEI =MAX(KFPLEI ,ILEIFP)
  KFPLED =MAX(KFPLED ,ILEDFP)

  IF (IDYNFPB > 0.AND.CLLFP /= '0') THEN
!         There are height or eta levels pp. => add preliminary scan
    IST=0
  ENDIF

  JSCAN=JSCAN-1
ENDDO


RETURN
END SUBROUTINE SUFPDIM
