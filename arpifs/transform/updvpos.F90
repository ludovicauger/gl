SUBROUTINE UPDVPOS(CDCONF,&
             &KTFPP,KTFPH,KTFPTH,KTFPPV,KTFPS,KOFP2F,&
             &KOFPP,KOFPH,KOFPTH,KOFPPV,KOFPS,&
             &KAFPP,KAFPH,KAFPT,KAFPV,KAFPS,KOFP2A,&
             &KCPFP,KCHFP,KCTFP,KCVFP,KCSFP,KC2FP,&
             &KPFP,KHFP,KTFP,KVFP,KSFP,&
             &KIPFP,KIHFP,KITFP,KIVFP,KISFP,KI2FP,&
             &LDMSLP,LDORO,LDGM,LDSP,LDFOL,&
             &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
             &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
             &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
             &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
             &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
             &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
             &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
             &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
             &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
             &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
             &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
             &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,&
             &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
             &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
             &KSDOMG  ,&
             &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
             &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
             &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
             &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
             &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
             &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
             &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
             &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
             &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
             &KSDPMG ,&
             &KSDOLNSP,KSDPLNSP,LDLNSP ,&
             &PLEV,KFPLEV)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LFPART2
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NFPXLEV
USE YOMFPC   , ONLY : CFPFMT   ,RFP3P    ,RFP3H    ,RFP3TH   ,&
            &RFP3PV   ,NRFP3S   ,NFPDOM   ,NFP3DF   ,NFP2DF   ,&
            &NFP3DFS  ,NFP3DFP  ,NFP3DFT  ,NFP3DFH  ,NFP3DFV  ,&
            &NFP3P    ,NFP3H    ,NFP3TH   ,NFP3PV   ,NFP3S    ,&
            &NFPSPLIT ,MFP3DYN  ,NFPTRSPLIT,LFPSPLIT,&
            &LFPNHPD  ,LFPNHVD  ,LFPNHVW  ,LFPHUM   ,LFPWAT   ,&
            &LFPICE   ,LFPCFR   ,LFPO3

#ifdef DOC

!**** *UPDVPOS*  - UPDATE COMMON YOMVPOS

!     PURPOSE.
!     --------
!        Update common YOMVPOS which contains control variables
!        for vertical post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *UPDVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF    : configuration of work                     (input)
!     KTFPP  : total number of fields in P levels
!     KTFPH  : total number of fields in H levels
!     KTFPTH : total number of fields in THETA levels
!     KTFPPV : total number of fields in PV levels
!     KTFPS  : total number of fields in eta levels

!     KOFPP  : total number of P levels for each field
!     KOFPH  : total number of H levels for each field
!     KOFPTH : total number of THETA levels for each field
!     KOFPPV : total number of PV levels for each field
!     KOFPS  : total number of eta levels for each field

!     KAFPP  : total number of subdomains for each P level of each field
!     KAFPH  : total number of subdomains for each H level of each field
!     KAFPT  : total number of subdomains for each THETA level of each field
!     KAFPV  : total number of subdomains for each PV level of each field
!     KAFPS  : total number of subdomains for each eta level of each field

!     KOFP2F : total number of 2D fields
!     KOFP2A : total number of subdomains for each 2D field

!     KCPFP : field pointers in P levels
!     KCHFP : field pointers in H levels
!     KCTFP : field pointers in THETA levels
!     KCVFP : field pointers in PV levels
!     KCSFP : field pointers in eta levels

!     KPFP : P level pointers for each field
!     KHFP : H level pointers for each field
!     KTFP : THETA level pointers for each field
!     KVFP : PV level pointers for each field
!     KSFP : eta level pointers for each field

!     KIPFP : subdomain index for each P level of each field
!     KIHFP : subdomain index for each H level of each field
!     KITFP : subdomain index for each THETA level of each field
!     KIVFP : subdomain index for each PV level of each field
!     KISFP : subdomain index for each eta level of each field

!     KC2FP : 2-D field pointers
!     KI2FP : subdomain index for each 2D field

!     ==== 3D VARIABLES ===

!     PLEV    : values of post-processing levels
!     KFPLEV  : number of post-processing levels

!     KLEVGEOP  : number of pp levels for geopotential
!     KLEVMG    : number of pp levels for Montgomery geopotential
!     KLEVTEMP  : number of pp levels for temperature
!     KLEVUMOM  : number of pp levels for U momentum
!     KLEVVMOM  : number of pp levels for V momentum
!     KLEVSHUM  : number of pp levels for specific humidity
!     KLEVRHUM  : number of pp levels for relative humidity
!     KLEVWIND  : number of pp levels for wind velocity
!     KLEVLWAT  : number of pp levels for liquid water
!     KLEVSNOW  : number of pp levels for snow
!     KLEVCLFR  : number of pp levels for cloud fraction
!     KLEVO3MX  : number of pp levels for ozone mixing ratio
!     KLEVSCVA  : number of pp levels for passive scalar
!     KLEVDIVE  : number of pp levels for Divergence
!     KLEVVORT  : number of pp levels for relative Vorticity
!     KLEVPSI   : number of pp levels for Velocity potential
!     KLEVKHI   : number of pp levels for Stream function
!     KLEVTETA  : number of pp levels for Potential temperature
!     KLEVTHPW  : number of pp levels for theta'w
!     KLEVVVEL  : number of pp levels for Vertical velocity omega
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
!     KLEVPDEP  : number of pp levels for n.-h. pressure departure
!     KLEVVDIV  : number of pp levels for vertical divergence
!     KLEVWVEL  : number of pp levels for true vertical velocity w

!     KLVPUMOM  : level pointers for U momentum
!     KLVPVMOM  : level pointers for V momentum
!     KLVPTEMP  : level pointers for temperature
!     KLVPSHUM  : level pointers for specific humidity
!     KLVPLWAT  : level pointers for liquid water
!     KLVPSNOW  : level pointers for snow
!     KLVPCLFR  : level pointers for cloud fraction
!     KLVPO3MX  : level pointers for ozone mixing ratio
!     KLVPGEOP  : level pointers for geopotential
!     KLVPMG    : level pointers for Montgomery geopotential
!     KLVPWIND  : level pointers for vertical velocity omega
!     KLVPRHUM  : level pointers for relative humidity
!     KLVPSCVA  : level pointers for passive scalar
!     KLVPDIVE  : level pointers for Divergence
!     KLVPVORT  : level pointers for relative vorticity
!     KLVPPSI   : level pointers for velocity potential
!     KLVPKHI   : level pointers for Stream function
!     KLVPTETA  : level pointers for Potential temperature
!     KLVPTHPW  : level pointers for theta'w
!     KLVPVVEL  : level pointers for Wind velocity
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

!     KSDOGEOP  : number of subdomains for each level of geopotential
!     KSDOMG    : number of subdomains for each level of Montgomery geopotential
!     KSDOTEMP  : number of subdomains for each level of temperature
!     KSDOUMOM  : number of subdomains for each level of U momentum
!     KSDOVMOM  : number of subdomains for each level of V momentum
!     KSDOSHUM  : number of subdomains for each level of specific humidity
!     KSDORHUM  : number of subdomains for each level of relative humidity
!     KSDOVVEL  : number of subdomains for each level of vertical velocity omega
!     KSDOLWAT  : number of subdomains for each level of liquid water
!     KSDOSNOW  : number of subdomains for each level of snow
!     KSDOCLFR  : number of subdomains for each level of cloud fraction
!     KSDOO3MX  : number of subdomains for each level of ozone mixing ratio
!     KSDOSCVA  : number of subdomains for each level of passive scalar
!     KSDODIVE  : number of subdomains for each level of Divergence
!     KSDOVORT  : number of subdomains for each level of relative Vorticity
!     KSDOPSI   : number of subdomains for each level of velocity potential
!     KSDOKHI   : number of subdomains for each level of Stream function
!     KSDOTETA  : number of subdomains for each level of Potential temperature
!     KSDOTHPW  : number of subdomains for each level of theta'w
!     KSDOWIND  : number of subdomains for each level of Wind velocity
!     KSDOEPTH  : number of subdomains for each level of Equivalent potential temperature
!     KSDOABSV  : number of subdomains for each level of Absolute Vorticity
!     KSDOSTDF  : number of subdomains for each level of Stretching Deformation
!     KSDOSHDF  : number of subdomains for each level of Shearing Deformation
!     KSDOPOTV  : number of subdomains for each level of Potential Vorticity
!     KSDOWEPV  : number of subdomains for each level of Wet Potential Vorticity
!     KSDOPRES  : number of subdomains for each level of Pressure
!     KSDOUA01  : number of subdomains for each level of Upper air field nr 01
!     KSDOUA02  : number of subdomains for each level of Upper air field nr 02
!     KSDOUA03  : number of subdomains for each level of Upper air field nr 03
!     KSDOUA04  : number of subdomains for each level of Upper air field nr 04
!     KSDOUA05  : number of subdomains for each level of Upper air field nr 05
!     KSDOUA06  : number of subdomains for each level of Upper air field nr 06
!     KSDOUA07  : number of subdomains for each level of Upper air field nr 07
!     KSDOUA08  : number of subdomains for each level of Upper air field nr 08
!     KSDOUA09  : number of subdomains for each level of Upper air field nr 09
!     KSDOUA10  : number of subdomains for each level of Upper air field nr 10
!     KSDOUA11  : number of subdomains for each level of Upper air field nr 11
!     KSDOUA12  : number of subdomains for each level of Upper air field nr 12
!     KSDOUA13  : number of subdomains for each level of Upper air field nr 13
!     KSDOUA14  : number of subdomains for each level of Upper air field nr 14
!     KSDOUA15  : number of subdomains for each level of Upper air field nr 15
!     KSDOUA16  : number of subdomains for each level of Upper air field nr 16
!     KSDOPDEP  : number of subdomains for each level of n.-h. pressure depart
!     KSDOVDIV  : number of subdomains for each level of vertical divergence
!     KSDOWVEL  : number of subdomains for each level of true vertical velocity w

!     KSDPUMOM  : subdomains pointers for U momentum
!     KSDPVMOM  : subdomains pointers for V momentum
!     KSDPTEMP  : subdomains pointers for temperature
!     KSDPSHUM  : subdomains pointers for specific humidity
!     KSDPLWAT  : subdomains pointers for liquid water
!     KSDPSNOW  : subdomains pointers for snow
!     KSDPCLFR  : subdomains pointers for cloud fraction
!     KSDPO3MX  : subdomains pointers for ozone mixing ratio
!     KSDPGEOP  : subdomains pointers for geopotential
!     KSDPMG    : subdomains pointers for Montgomery geopotential
!     KSDPVVEL  : subdomains pointers for vertical velocity omega
!     KSDPRHUM  : subdomains pointers for relative humidity
!     KSDPSCVA  : subdomains pointers for passive scalar
!     KSDPDIVE  : subdomains pointers for Divergence
!     KSDPVORT  : subdomains pointers for relative vorticity
!     KSDPPSI   : subdomains pointers for velocity potential
!     KSDPKHI   : subdomains pointers for Stream function
!     KSDPTETA  : subdomains pointers for Potential temperature
!     KSDPTHPW  : subdomains pointers for theta'w
!     KSDPWIND  : subdomains pointers for Wind velocity
!     KSDPEPTH  : subdomains pointers for Equivalent potential temperature
!     KSDPABSV  : subdomains pointers for Absolute Vorticity
!     KSDPSTDF  : subdomains pointers for Stretching Deformation
!     KSDPSHDF  : subdomains pointers for Shearing Deformation
!     KSDPPOTV  : subdomains pointers for Potential Vorticity
!     KSDPWEPV  : subdomains pointers for Wet Potential Vorticity
!     KSDPPRES  : subdomains pointers for Pressure
!     KSDPUA01  : subdomains pointers for Upper air field nr 01
!     KSDPUA02  : subdomains pointers for Upper air field nr 02
!     KSDPUA03  : subdomains pointers for Upper air field nr 03
!     KSDPUA04  : subdomains pointers for Upper air field nr 04
!     KSDPUA05  : subdomains pointers for Upper air field nr 05
!     KSDPUA06  : subdomains pointers for Upper air field nr 06
!     KSDPUA07  : subdomains pointers for Upper air field nr 07
!     KSDPUA08  : subdomains pointers for Upper air field nr 08
!     KSDPUA09  : subdomains pointers for Upper air field nr 09
!     KSDPUA10  : subdomains pointers for Upper air field nr 10
!     KSDPUA11  : subdomains pointers for Upper air field nr 11
!     KSDPUA12  : subdomains pointers for Upper air field nr 12
!     KSDPUA13  : subdomains pointers for Upper air field nr 13
!     KSDPUA14  : subdomains pointers for Upper air field nr 14
!     KSDPUA15  : subdomains pointers for Upper air field nr 15
!     KSDPUA16  : subdomains pointers for Upper air field nr 16
!     KSDPPDEP  : subdomains pointers for n.h. pressure departure
!     KSDPVDIV  : subdomains pointers for vertical divergence  
!     KSDPWVEL  : subdomains pointers for true vertical velocity w

!     ==== 2D VARIABLES ===

!     LDMSLP   : .TRUE. if pp of mean sea level pressure
!     LDSP     : .TRUE. if pp of surface pressure
!     LDLNSP   : .TRUE. if pp of log. surface pressure
!     LDORO    : .TRUE. if pp of orography in the model
!     LDGM     : .TRUE. if pp of map factor             (GRID POINT ONLY)
!     LDFOL    : .TRUE. if pp of tropopause folding ind.(GRID POINT ONLY)
!     LDSU1    : .TRUE. if pp of surface field nr 1
!     LDSU2    : .TRUE. if pp of surface field nr 2
!     LDSU3    : .TRUE. if pp of surface field nr 3
!     LDSU4    : .TRUE. if pp of surface field nr 4
!     LDSU5    : .TRUE. if pp of surface field nr 5
!     LDWWS    : .TRUE. if pp of surface vertical velocity

!     KSDOMSLP   : number of subdomains for mean sea level pressure
!     KSDOSP     : number of subdomains for surface pressure
!     KSDOLNSP   : number of subdomains for log. surface pressure
!     KSDOORO    : number of subdomains for orography in the model
!     KSDOGM     : number of subdomains for map factor
!     KSDOFOL    : number of subdomains for tropopause folding ind.
!     KSDOSU1    : number of subdomains for surface field nr 1
!     KSDOSU2    : number of subdomains for surface field nr 2
!     KSDOSU3    : number of subdomains for surface field nr 3
!     KSDOSU4    : number of subdomains for surface field nr 4
!     KSDOSU5    : number of subdomains for surface field nr 5
!     KSDOWWS    : number of subdomains for surface vertical velocity

!     KSDPMSLP   : subdomain pointers for mean sea level pressure
!     KSDPSP     : subdomain pointers for surface pressure
!     KSDPLNSP   : subdomain pointers for log. surface pressure
!     KSDPORO    : subdomain pointers for orography in the model
!     KSDPGM     : subdomain pointers for map factor
!     KSDPFOL    : subdomain pointers for tropopause folding ind.
!     KSDPSU1    : subdomain pointers for surface field nr 1
!     KSDPSU2    : subdomain pointers for surface field nr 2
!     KSDPSU3    : subdomain pointers for surface field nr 3
!     KSDPSU4    : subdomain pointers for surface field nr 4
!     KSDPSU5    : subdomain pointers for surface field nr 5
!     KSDPWWS    : subdomain pointers for surface vertical velocity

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
!    R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib 98-08-14 Simplify scan controls
!    R. El Khatib : 98-12-11 Clean up pp of liquid water
!    D.Dent       : 99-05-06 support for log surface pressure 
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps)
!    R. El Khatib : 99-11-16 internal control of Ps vs Ln(Ps) through
!                   LECMWF (should be controlled by NLOSP later)
!    D. Dent      : 00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFPLEV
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
INTEGER_M :: KOFP2F
INTEGER_M :: KSDOFOL
INTEGER_M :: KSDOGM
INTEGER_M :: KSDOLNSP
INTEGER_M :: KSDOMSLP
INTEGER_M :: KSDOORO
INTEGER_M :: KSDOSP
INTEGER_M :: KSDOSU1
INTEGER_M :: KSDOSU2
INTEGER_M :: KSDOSU3
INTEGER_M :: KSDOSU4
INTEGER_M :: KSDOSU5
INTEGER_M :: KSDOWWS
INTEGER_M :: KSDPLNSP
INTEGER_M :: KTFPH
INTEGER_M :: KTFPP
INTEGER_M :: KTFPPV
INTEGER_M :: KTFPS
INTEGER_M :: KTFPTH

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



CHARACTER*1 CDCONF

INTEGER_M :: KOFPP(NFP3DFP), KOFPH(NFP3DFH), KOFPTH(NFP3DFT),&
        &KOFPPV(NFP3DFV), KOFPS(NFP3DFS)
INTEGER_M :: KAFPP(NFP3P,NFP3DFP), KAFPH(NFP3H,NFP3DFH),&
        &KAFPT(NFP3TH,NFP3DFT) ,KAFPV(NFP3PV,NFP3DFV),&
        &KAFPS(NFP3S,NFP3DFS)
INTEGER_M :: KCPFP(NFP3DFP),KCHFP(NFP3DFH),KCTFP(NFP3DFT)
INTEGER_M :: KCVFP(NFP3DFV),KCSFP(NFP3DFS)
INTEGER_M :: KIPFP(NFPDOM,NFP3P,NFP3DFP), KIHFP(NFPDOM,NFP3H,NFP3DFH),&
        &KITFP(NFPDOM,NFP3TH,NFP3DFT),KIVFP(NFPDOM,NFP3PV,NFP3DFV),&
        &KISFP(NFPDOM,NFP3S,NFP3DFS)
INTEGER_M :: KPFP(NFP3P,NFP3DFP),KHFP(NFP3H,NFP3DFH)
INTEGER_M :: KTFP(NFP3TH,NFP3DFT)
INTEGER_M :: KVFP(NFP3PV,NFP3DFV),KSFP(NFP3S,NFP3DFS)

INTEGER_M :: KOFP2A(NFP2DF), KC2FP(NFP2DF), KI2FP(NFPDOM,NFP2DF)

REAL_B :: PLEV(NFPXLEV)

INTEGER_M :: KLEVSCVA(NFPASS)
INTEGER_M :: KLVPUMOM(NFPXLEV), KLVPDIVE(NFPXLEV), KLVPKHI (NFPXLEV)
INTEGER_M :: KLVPVMOM(NFPXLEV), KLVPTEMP(NFPXLEV), KLVPGEOP(NFPXLEV)
INTEGER_M :: KLVPMG  (NFPXLEV)
INTEGER_M :: KLVPWIND(NFPXLEV), KLVPSHUM(NFPXLEV), KLVPRHUM(NFPXLEV)
INTEGER_M :: KLVPLWAT(NFPXLEV), KLVPSNOW(NFPXLEV), KLVPCLFR(NFPXLEV)
INTEGER_M :: KLVPVORT(NFPXLEV), KLVPPSI (NFPXLEV), KLVPTETA(NFPXLEV)
INTEGER_M :: KLVPTHPW(NFPXLEV), KLVPVVEL(NFPXLEV), KLVPEPTH(NFPXLEV)
INTEGER_M :: KLVPABSV(NFPXLEV), KLVPSTDF(NFPXLEV), KLVPSHDF(NFPXLEV)
INTEGER_M :: KLVPPOTV(NFPXLEV), KLVPWEPV(NFPXLEV), KLVPPRES(NFPXLEV)
INTEGER_M :: KLVPPDEP(NFPXLEV), KLVPVDIV(NFPXLEV), KLVPWVEL(NFPXLEV)
INTEGER_M :: KLVPUA01(NFPXLEV), KLVPUA02(NFPXLEV), KLVPUA03(NFPXLEV)
INTEGER_M :: KLVPUA04(NFPXLEV), KLVPUA05(NFPXLEV), KLVPUA06(NFPXLEV)
INTEGER_M :: KLVPUA07(NFPXLEV), KLVPUA08(NFPXLEV), KLVPUA09(NFPXLEV)
INTEGER_M :: KLVPUA10(NFPXLEV), KLVPUA11(NFPXLEV), KLVPUA12(NFPXLEV)
INTEGER_M :: KLVPUA13(NFPXLEV), KLVPUA14(NFPXLEV), KLVPUA15(NFPXLEV)
INTEGER_M :: KLVPUA16(NFPXLEV), KLVPO3MX(NFPXLEV)
INTEGER_M :: KLVPSCVA(NFPXLEV,NFPASS)

INTEGER_M :: KSDOUMOM(NFPXLEV), KSDODIVE(NFPXLEV), KSDOKHI (NFPXLEV)
INTEGER_M :: KSDOVMOM(NFPXLEV), KSDOTEMP(NFPXLEV), KSDOGEOP(NFPXLEV)
INTEGER_M :: KSDOMG  (NFPXLEV)
INTEGER_M :: KSDOVVEL(NFPXLEV), KSDOSHUM(NFPXLEV), KSDORHUM(NFPXLEV)
INTEGER_M :: KSDOLWAT(NFPXLEV), KSDOSNOW(NFPXLEV), KSDOCLFR(NFPXLEV)
INTEGER_M :: KSDOVORT(NFPXLEV), KSDOPSI (NFPXLEV), KSDOTETA(NFPXLEV)
INTEGER_M :: KSDOTHPW(NFPXLEV), KSDOWIND(NFPXLEV), KSDOEPTH(NFPXLEV)
INTEGER_M :: KSDOABSV(NFPXLEV), KSDOSTDF(NFPXLEV), KSDOSHDF(NFPXLEV)
INTEGER_M :: KSDOPOTV(NFPXLEV), KSDOWEPV(NFPXLEV), KSDOPRES(NFPXLEV)
INTEGER_M :: KSDOPDEP(NFPXLEV), KSDOVDIV(NFPXLEV), KSDOWVEL(NFPXLEV)
INTEGER_M :: KSDOO3MX(NFPXLEV), KSDOSCVA(NFPXLEV,NFPASS)
INTEGER_M :: KSDOUA01(NFPXLEV), KSDOUA02(NFPXLEV), KSDOUA03(NFPXLEV)
INTEGER_M :: KSDOUA04(NFPXLEV), KSDOUA05(NFPXLEV), KSDOUA06(NFPXLEV)
INTEGER_M :: KSDOUA07(NFPXLEV), KSDOUA08(NFPXLEV), KSDOUA09(NFPXLEV)
INTEGER_M :: KSDOUA10(NFPXLEV), KSDOUA11(NFPXLEV), KSDOUA12(NFPXLEV)
INTEGER_M :: KSDOUA13(NFPXLEV), KSDOUA14(NFPXLEV), KSDOUA15(NFPXLEV)
INTEGER_M :: KSDOUA16(NFPXLEV)

INTEGER_M :: KSDPUMOM(NFPDOM,NFPXLEV), KSDPDIVE(NFPDOM,NFPXLEV),&
        &KSDPKHI (NFPDOM,NFPXLEV), KSDPGEOP(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPMG  (NFPDOM,NFPXLEV)
INTEGER_M :: KSDPVMOM(NFPDOM,NFPXLEV), KSDPTEMP(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPVVEL(NFPDOM,NFPXLEV), KSDPSHUM(NFPDOM,NFPXLEV),&
        &KSDPRHUM(NFPDOM,NFPXLEV), KSDPCLFR(NFPDOM,NFPXLEV),&
        &KSDPO3MX(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPLWAT(NFPDOM,NFPXLEV), KSDPSNOW(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPVORT(NFPDOM,NFPXLEV), KSDPPSI (NFPDOM,NFPXLEV),&
        &KSDPTETA(NFPDOM,NFPXLEV), KSDPEPTH(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPTHPW(NFPDOM,NFPXLEV), KSDPWIND(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPABSV(NFPDOM,NFPXLEV), KSDPSTDF(NFPDOM,NFPXLEV),&
        &KSDPSHDF(NFPDOM,NFPXLEV), KSDPPRES(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPPOTV(NFPDOM,NFPXLEV), KSDPWEPV(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPWVEL(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPPDEP(NFPDOM,NFPXLEV), KSDPVDIV(NFPDOM,NFPXLEV)
INTEGER_M :: KSDPSCVA(NFPDOM,NFPXLEV,NFPASS)
INTEGER_M :: KSDPUA01(NFPDOM,NFPXLEV), KSDPUA02(NFPDOM,NFPXLEV),&
        &KSDPUA03(NFPDOM,NFPXLEV), KSDPUA04(NFPDOM,NFPXLEV),&
        &KSDPUA05(NFPDOM,NFPXLEV), KSDPUA06(NFPDOM,NFPXLEV),&
        &KSDPUA07(NFPDOM,NFPXLEV), KSDPUA08(NFPDOM,NFPXLEV),&
        &KSDPUA09(NFPDOM,NFPXLEV), KSDPUA10(NFPDOM,NFPXLEV),&
        &KSDPUA11(NFPDOM,NFPXLEV), KSDPUA12(NFPDOM,NFPXLEV),&
        &KSDPUA13(NFPDOM,NFPXLEV), KSDPUA14(NFPDOM,NFPXLEV),&
        &KSDPUA15(NFPDOM,NFPXLEV), KSDPUA16(NFPDOM,NFPXLEV)

INTEGER_M :: KSDPMSLP(NFPDOM), KSDPSP (NFPDOM), KSDPORO(NFPDOM)
INTEGER_M :: KSDPGM  (NFPDOM), KSDPFOL(NFPDOM), KSDPSU1(NFPDOM)
INTEGER_M :: KSDPSU2 (NFPDOM), KSDPSU3(NFPDOM), KSDPSU4(NFPDOM)
INTEGER_M :: KSDPSU5 (NFPDOM), KSDPWWS(NFPDOM)

REAL_B :: ZRFP3S(NFPXLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILOOPTR, IMAXLOOP, IOFP2F, JLEV, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFP2DYN

!     ------------------------------------------------------------------

!*       1.    INITIALIZE YOMVPOS FOR A GIVEN LEVEL TYPE
!              -----------------------------------------

IOFP2F=0
IF     (CDCONF == 'B') THEN
!         Pressure and 2D fields except surf.pressure
  CALL SUVPOS(RFP3P,NFP3P,KC2FP,KOFP2F,KCPFP,KTFPP,KPFP,KOFPP,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
   &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
   &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
   &KSDOLNSP,KSDPLNSP,&
   &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
   &KLVPMG  ,&
   &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
   &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
   &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
   &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
   &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
   &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
   &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,  &
   &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
   &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
   &KSDOMG  ,&
   &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
   &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
   &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
   &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
   &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
   &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
   &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
   &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
   &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
   &KSDPMG  ,&
   &PLEV,KFPLEV,KAFPP,KOFP2A,KIPFP,KI2FP)
!        Suppress obvious fields
  KLEVPRES=0
  KLEVMG  =0
!        Remove surface pressure
  LDSP=.FALSE.
  LDLNSP=.FALSE.
!        Remove uncomputable fields
  KLEVVDIV=0
!        Other 2D fields are treated here only if there are P levels
  IF (CFPFMT == 'MODEL') THEN
    IF (NFP3P == 0) THEN
      LDMSLP=.FALSE.
      LDGM  =.FALSE.
      LDORO =.FALSE.
      LDFOL =.FALSE.
      LDSU1 =.FALSE.
      LDSU2 =.FALSE.
      LDSU3 =.FALSE.
      LDSU4 =.FALSE.
      LDSU5 =.FALSE.
      LDWWS =.FALSE.
    ENDIF
  ENDIF
ELSEIF (CDCONF == 'H'.OR.CDCONF == 'L') THEN
!        Height level and surface pressure, if no eta levels
  CALL SUVPOS(RFP3H,NFP3H,KC2FP,KOFP2F,KCHFP,KTFPH,KHFP,KOFPH,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
   &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
   &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
   &KSDOLNSP,KSDPLNSP,&
   &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
   &KLVPMG  ,&
   &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
   &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
   &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
   &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
   &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
   &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
   &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,&
   &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
   &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
   &KSDOMG  ,&
   &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
   &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
   &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
   &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
   &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
   &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
   &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
   &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
   &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
   &KSDPMG  ,&
   &PLEV,KFPLEV,KAFPH,KOFP2A,KIHFP,KI2FP)
!        Suppress surface pressure if there are eta levels
  LDSP=LDSP.AND.(NFP3S == 0)
  LDLNSP=LDLNSP.AND.(NFP3S == 0)
!        Suppress obvious fields
  KLEVGEOP=0
  KLEVMG  =0
!        Remove 2D fields except surface pressure
  LDMSLP=.FALSE.
  LDGM  =.FALSE.
  LDORO =.FALSE.
  LDFOL =.FALSE.
  LDSU1 =.FALSE.
  LDSU2 =.FALSE.
  LDSU3 =.FALSE.
  LDSU4 =.FALSE.
  LDSU5 =.FALSE.
  LDWWS =.FALSE.
!        Suppress uncomputable fields if horizontal interpolations before
  IF (CFPFMT /= 'MODEL') THEN
    KLEVDIVE  = 0
    KLEVVORT  = 0
    KLEVABSV  = 0
    KLEVVVEL  = 0
    KLEVPSI   = 0
    KLEVKHI   = 0
    KLEVSTDF  = 0
    KLEVSHDF  = 0
    KLEVPOTV  = 0
    KLEVWEPV  = 0
  ENDIF
!        Suppress uncomputable fields because APACHE
  IF (LFPART2) THEN
    KLEVVVEL  = 0
    KLEVSTDF  = 0
    KLEVSHDF  = 0
    KLEVPOTV  = 0
    KLEVWEPV  = 0
  ENDIF
!        Remove uncomputable fields
  KLEVVDIV=0
ELSEIF (CDCONF == 'V') THEN ! Potential vorticity
  CALL SUVPOS(RFP3PV,NFP3PV,KC2FP,IOFP2F,KCVFP,KTFPPV,&
   &KVFP,KOFPPV,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
   &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
   &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
   &KSDOLNSP,KSDPLNSP,&
   &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
   &KLVPMG  ,&
   &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
   &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
   &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
   &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
   &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
   &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
   &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,&
   &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
   &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
   &KSDOMG  ,&
   &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
   &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
   &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
   &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
   &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
   &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
   &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
   &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
   &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
   &KSDPMG  ,&
   &PLEV,KFPLEV,KAFPV,KOFP2A,KIVFP,KI2FP)
!        Suppress obvious fields
  KLEVPOTV=0
  KLEVMG  =0
!        Remove uncomputable fields
  KLEVVDIV=0
ELSEIF (CDCONF == 'T') THEN ! Potential temperature
  CALL SUVPOS(RFP3TH,NFP3TH,KC2FP,IOFP2F,KCTFP,KTFPTH,&
   &KTFP,KOFPTH,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
   &KSDOLNSP,KSDPLNSP,&
   &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
   &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
   &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
   &KLVPMG  ,&
   &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
   &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
   &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
   &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
   &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
   &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
   &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,&
   &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
   &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
   &KSDOMG  ,&
   &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
   &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
   &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
   &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
   &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
   &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
   &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
   &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
   &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
   &KSDPMG  ,&
   &PLEV,KFPLEV,KAFPT,KOFP2A,KITFP,KI2FP)
!        Suppress obvious fields
  KLEVTETA=0
!        Remove uncomputable fields
  KLEVVDIV=0
ELSEIF (CDCONF == 'S'.OR.CDCONF == 'Y') THEN ! eta levels
  DO JLEV=1,NFP3S
    ZRFP3S(JLEV)=REAL(NRFP3S(JLEV),JPRB)
  ENDDO
  CALL SUVPOS(ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   &LDMSLP,LDORO,LDGM,LDSP,LDLNSP,LDFOL,&
   &LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,&
   &KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,&
   &KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,&
   &KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,&
   &KSDOLNSP,KSDPLNSP,&
   &KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,&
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
   &KLVPMG  ,&
   &KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,&
   &KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,KSDOO3MX,&
   &KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,&
   &KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,&
   &KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,&
   &KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,&
   &KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,  &
   &KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,&
   &KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,&
   &KSDOMG  ,&
   &KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,&
   &KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,KSDPO3MX,&
   &KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,&
   &KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,&
   &KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,&
   &KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,&
   &KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,&
   &KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,&
   &KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,&
   &KSDPMG  ,&
   &PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP)
!        Suppress meaningless fields
  KLEVMG  =0
!        Keep surface pressure & orography if there are eta levels
  LDSP=LDSP.AND.(NFP3S > 0)
  LDLNSP=LDLNSP.AND.(NFP3S > 0)
  LDORO=LDORO.AND.(NFP3S > 0)
  IF (CFPFMT == 'MODEL') THEN
!           Other 2D fields are treated here only if there are no P levels
    IF (NFP3P /= 0) THEN
      LDMSLP=.FALSE.
      LDGM  =.FALSE.
      LDFOL =.FALSE.
      LDSU1 =.FALSE.
      LDSU2 =.FALSE.
      LDSU3 =.FALSE.
      LDSU4 =.FALSE.
      LDSU5 =.FALSE.
      LDWWS =.FALSE.
    ENDIF
  ELSE
    LDMSLP=.FALSE.
    LDGM  =.FALSE.
    LDORO =.FALSE.
    LDFOL =.FALSE.
    LDSU1 =.FALSE.
    LDSU2 =.FALSE.
    LDSU3 =.FALSE.
    LDSU4 =.FALSE.
    LDSU5 =.FALSE.
    LDWWS =.FALSE.
  ENDIF
!        Suppress uncomputable fields if horizontal interpolations before
  IF (CFPFMT /= 'MODEL') THEN
    KLEVDIVE  = 0
    KLEVVORT  = 0
    KLEVABSV  = 0
    KLEVVVEL  = 0
    KLEVPSI   = 0
    KLEVKHI   = 0
    KLEVSTDF  = 0
    KLEVSHDF  = 0
    KLEVPOTV  = 0
    KLEVWEPV  = 0
  ENDIF
!        Suppress uncomputable fields because APACHE
  IF (LFPART2) THEN
    KLEVVVEL  = 0
    KLEVSTDF  = 0
    KLEVSHDF  = 0
    KLEVPOTV  = 0
    KLEVWEPV  = 0
  ENDIF
ELSEIF (CDCONF == 'M') THEN
!       prepare for horizontal post-processing first
  KFPLEV=NFLEVG
  DO JLEV=1,KFPLEV
    PLEV(JLEV)=REAL(JLEV,JPRB)
  ENDDO
  IF (.NOT.LFPSPLIT) THEN
    IF (LECMWF) THEN
!     use Ln(Ps) as the control variable
      LDSP=.FALSE.
      LDLNSP=.TRUE.
      KSDOLNSP=1
      KSDPLNSP=1
    ELSE
!     use Ps as the control variable
      LDSP=.TRUE.
      KSDOSP=1
      KSDPSP=1
      LDLNSP=.FALSE.
    ENDIF
    LDORO=.TRUE.
    KSDOORO=1
    KSDPORO=1
    KLEVUMOM=NFLEVG
    KLEVVMOM=NFLEVG
    KLEVTEMP=NFLEVG
    DO JLEV=1,NFLEVG
      KLVPUMOM(JLEV)=JLEV
      KLVPVMOM(JLEV)=JLEV
      KLVPTEMP(JLEV)=JLEV
      KSDOUMOM(JLEV)=1
      KSDOVMOM(JLEV)=1
      KSDOTEMP(JLEV)=1
      KSDPUMOM(1,JLEV)=1
      KSDPVMOM(1,JLEV)=1
      KSDPTEMP(1,JLEV)=1
    ENDDO
    IF (LFPHUM) THEN
      KLEVSHUM=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPSHUM(JLEV)=JLEV
        KSDOSHUM(JLEV)=1
        KSDPSHUM(1,JLEV)=1
      ENDDO
    ELSE
      KLEVSHUM=0
    ENDIF
    IF (LFPWAT) THEN
      KLEVLWAT=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPLWAT(JLEV)=JLEV
        KSDOLWAT(JLEV)=1
        KSDPLWAT(1,JLEV)=1
      ENDDO
    ELSE
      KLEVLWAT=0
    ENDIF
    IF (LFPICE) THEN
      KLEVSNOW=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPSNOW(JLEV)=JLEV
        KSDOSNOW(JLEV)=1
        KSDPSNOW(1,JLEV)=1
      ENDDO
    ELSE
      KLEVSNOW=0
    ENDIF
    IF (LFPCFR) THEN
      KLEVCLFR=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPCLFR(JLEV)=JLEV
        KSDOCLFR(JLEV)=1
        KSDPCLFR(1,JLEV)=1
      ENDDO
    ELSE
      KLEVCLFR=0
    ENDIF
    IF (LFPO3) THEN
      KLEVO3MX=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPO3MX(JLEV)=JLEV
        KSDOO3MX(JLEV)=1
        KSDPO3MX(1,JLEV)=1
      ENDDO
    ELSE
      KLEVO3MX=0
    ENDIF
    IF (LFPNHPD) THEN
      KLEVPDEP=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPPDEP(JLEV)=JLEV
        KSDOPDEP(JLEV)=1
        KSDPPDEP(1,JLEV)=1
      ENDDO
    ELSE
      KLEVPDEP=0
    ENDIF
    IF (LFPNHVD.OR.LFPNHVW) THEN
      LDWWS =.TRUE.
      KSDOWWS=1
      KSDPWWS=1
      KLEVWVEL=NFLEVG
      DO JLEV=1,NFLEVG
        KLVPWVEL(JLEV)=JLEV
        KSDOWVEL(JLEV)=1
        KSDPWVEL(1,JLEV)=1
      ENDDO
    ELSE
      LDWWS =.FALSE.
      KLEVWVEL=0
    ENDIF

    DO JVAR=1,NFPASS
      KLEVSCVA(JVAR)=NFLEVG
    ENDDO
    DO JVAR=1,NFPASS
      DO JLEV=1,NFLEVG
        KLVPSCVA(JLEV,JVAR)=JLEV
        KSDOSCVA(JLEV,JVAR)=1
        KSDPSCVA(1,JLEV,JVAR)=1
      ENDDO
    ENDDO

  ELSE

    LLFP2DYN=.FALSE.
    ILOOPTR=NFPTRSPLIT
    IMAXLOOP=NFPTRSPLIT+NFPSPLIT-1
    IF( IMAXLOOP >= MFP3DYN ) LLFP2DYN=.TRUE.

    KLEVUMOM=0
    KLEVVMOM=0
    KLEVTEMP=0
    KLEVSHUM=0
    KLEVLWAT=0
    KLEVSNOW=0
    KLEVCLFR=0
    KLEVO3MX=0
    LDORO=.FALSE.

    IF( (ILOOPTR == 1).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      KLEVUMOM=NFLEVG
      KLEVVMOM=NFLEVG
      ILOOPTR=ILOOPTR + 2
      DO JLEV=1,NFLEVG
        KLVPUMOM(JLEV)=JLEV
        KSDOUMOM(JLEV)=1
        KSDPUMOM(1,JLEV)=1
        KLVPVMOM(JLEV)=JLEV
        KSDOVMOM(JLEV)=1
        KSDPVMOM(1,JLEV)=1
      ENDDO
    ENDIF
    IF( (ILOOPTR == 3).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      KLEVTEMP=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPTEMP(JLEV)=JLEV
        KSDOTEMP(JLEV)=1
        KSDPTEMP(1,JLEV)=1
      ENDDO
    ENDIF
    IF ( (LFPHUM).AND.((ILOOPTR == 4).AND.(ILOOPTR <= IMAXLOOP)) ) THEN
      KLEVSHUM=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPSHUM(JLEV)=JLEV
        KSDOSHUM(JLEV)=1
        KSDPSHUM(1,JLEV)=1
      ENDDO
    ENDIF
    IF ( (LFPWAT).AND.((ILOOPTR == 5).AND.(ILOOPTR <= IMAXLOOP)) ) THEN
      KLEVLWAT=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPLWAT(JLEV)=JLEV
        KSDOLWAT(JLEV)=1
        KSDPLWAT(1,JLEV)=1
      ENDDO
    ENDIF
    IF ( (LFPICE).AND.((ILOOPTR == 6).AND.(ILOOPTR <= IMAXLOOP)) ) THEN
      KLEVSNOW=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPSNOW(JLEV)=JLEV
        KSDOSNOW(JLEV)=1
        KSDPSNOW(1,JLEV)=1
      ENDDO
    ENDIF
    IF ( (LFPCFR).AND.((ILOOPTR == 7).AND.(ILOOPTR <= IMAXLOOP)) ) THEN
      KLEVCLFR=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPCLFR(JLEV)=JLEV
        KSDOCLFR(JLEV)=1
        KSDPCLFR(1,JLEV)=1
      ENDDO
    ENDIF
    IF ( (LFPO3).AND.((ILOOPTR == 8).AND.(ILOOPTR <= IMAXLOOP)) ) THEN
      KLEVO3MX=NFLEVG
      ILOOPTR=ILOOPTR + 1
      DO JLEV=1,NFLEVG
        KLVPO3MX(JLEV)=JLEV
        KSDOO3MX(JLEV)=1
        KSDPO3MX(1,JLEV)=1
      ENDDO
    ENDIF

    IF( LLFP2DYN ) THEN
      IF (LECMWF) THEN
!       use Ln(Ps) as the control variable
        LDSP=.FALSE.
        LDLNSP=.TRUE.
        KSDOLNSP=1
        KSDPLNSP=1
      ELSE
!       use Ps as the control variable
        LDSP=.TRUE.
        KSDOSP=1
        KSDPSP=1
        LDLNSP=.FALSE.
      ENDIF
      LDORO=.TRUE.
      KSDOORO=1
      KSDPORO=1
    ENDIF

    DO JVAR=1,NFPASS
      KLEVSCVA(JVAR)=NFLEVG
    ENDDO
    DO JVAR=1,NFPASS
      DO JLEV=1,NFLEVG
        KLVPSCVA(JLEV,JVAR)=JLEV
        KSDOSCVA(JLEV,JVAR)=1
        KSDPSCVA(1,JLEV,JVAR)=1
      ENDDO
    ENDDO

    LDWWS=.FALSE.
    KLEVWVEL=0
    KLEVPDEP=0
    KLEVVDIV=0
  ENDIF

  LDMSLP=.FALSE.
  LDGM  =.FALSE.
  LDFOL =.FALSE.
  LDSU1 =.FALSE.
  LDSU2 =.FALSE.
  LDSU3 =.FALSE.
  LDSU4 =.FALSE.
  LDSU5 =.FALSE.
  KLEVRHUM  = 0
  KLEVGEOP  = 0
  KLEVMG    = 0
  KLEVWIND  = 0
  KLEVDIVE  = 0
  KLEVVORT  = 0
  KLEVTETA  = 0
  KLEVTHPW  = 0
  KLEVVVEL  = 0
  KLEVEPTH  = 0
  KLEVABSV  = 0
  KLEVSTDF  = 0
  KLEVSHDF  = 0
  KLEVPOTV  = 0
  KLEVWEPV  = 0
  KLEVPRES  = 0
  KLEVUA01  = 0
  KLEVUA02  = 0
  KLEVUA03  = 0
  KLEVUA04  = 0
  KLEVUA05  = 0
  KLEVUA06  = 0
  KLEVUA07  = 0
  KLEVUA08  = 0
  KLEVUA09  = 0
  KLEVUA10  = 0
  KLEVUA11  = 0
  KLEVUA12  = 0
  KLEVUA13  = 0
  KLEVUA14  = 0
  KLEVUA15  = 0
  KLEVUA16  = 0
  KLEVPSI   = 0
  KLEVKHI   = 0
  KLEVVDIV  = 0
ELSE
  CALL ABOR1('UPDVPOS : UNKNOWN CDCONF')
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE UPDVPOS
