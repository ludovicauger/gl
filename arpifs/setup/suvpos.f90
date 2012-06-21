      SUBROUTINE SUVPOS(PPLEV,KPPLEV,KI2FLD,KN2FLD,KI3FLD,KN3FLD,
     &                  KINDLEV,KLEVS,
     &             LDMSLP,LDORO,LDGM,LDSP,LDFOL,
     &             LDSU1,LDSU2,LDSU3,LDSU4,LDSU5,LDWWS,
     &             KSDOMSLP,KSDOSP,KSDOORO,KSDOGM,KSDOFOL,KSDOSU1,
     &             KSDOSU2,KSDOSU3,KSDOSU4,KSDOSU5,KSDOWWS,
     &             KSDPMSLP,KSDPSP,KSDPORO,KSDPGM,KSDPFOL,KSDPSU1,
     &             KSDPSU2,KSDPSU3,KSDPSU4,KSDPSU5,KSDPWWS,
     &             KLEVUMOM,KLEVTEMP,KLEVGEOP,KLEVWIND,KLEVSHUM,
     &             KLEVRHUM,KLEVSCVA,KLEVLWAT,KLEVSNOW,KLEVCLFR,
     &             KLEVDIVE,KLEVPSI ,KLEVTETA,KLEVTHPW,KLEVVVEL,
     &             KLEVEPTH,KLEVABSV,KLEVSTDF,KLEVSHDF,KLEVPOTV,
     &             KLEVWEPV,KLEVVMOM,KLEVVORT,KLEVKHI ,KLEVPRES,
     &             KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,
     &             KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,
     &             KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,
     &             KLEVUA16,KLEVPDEP,KLEVVDIV,KLEVWVEL,
     &             KLVPUMOM,KLVPTEMP,KLVPGEOP,KLVPWIND,KLVPSHUM,
     &             KLVPRHUM,KLVPSCVA,KLVPLWAT,KLVPSNOW,KLVPCLFR,
     &             KLVPDIVE,KLVPPSI ,KLVPTETA,KLVPTHPW,KLVPVVEL,
     &             KLVPEPTH,KLVPABSV,KLVPSTDF,KLVPSHDF,KLVPPOTV,
     &             KLVPWEPV,KLVPVMOM,KLVPVORT,KLVPKHI ,KLVPPRES,
     &             KLVPUA01,KLVPUA02,KLVPUA03,KLVPUA04,KLVPUA05,
     &             KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,
     &             KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,
     &             KLVPUA16,KLVPPDEP,KLVPVDIV,KLVPWVEL, 
     &             KSDOUMOM,KSDOTEMP,KSDOGEOP,KSDOWIND,KSDOSHUM,
     &             KSDORHUM,KSDOSCVA,KSDOLWAT,KSDOSNOW,KSDOCLFR,
     &             KSDODIVE,KSDOPSI ,KSDOTETA,KSDOTHPW,KSDOVVEL,
     &             KSDOEPTH,KSDOABSV,KSDOSTDF,KSDOSHDF,KSDOPOTV,
     &             KSDOWEPV,KSDOVMOM,KSDOVORT,KSDOKHI ,KSDOPRES,
     &             KSDOUA01,KSDOUA02,KSDOUA03,KSDOUA04,KSDOUA05,
     &             KSDOUA06,KSDOUA07,KSDOUA08,KSDOUA09,KSDOUA10,  
     &             KSDOUA11,KSDOUA12,KSDOUA13,KSDOUA14,KSDOUA15,
     &             KSDOUA16,KSDOPDEP,KSDOVDIV,KSDOWVEL,
     &             KSDPUMOM,KSDPTEMP,KSDPGEOP,KSDPWIND,KSDPSHUM,
     &             KSDPRHUM,KSDPSCVA,KSDPLWAT,KSDPSNOW,KSDPCLFR,
     &             KSDPDIVE,KSDPPSI ,KSDPTETA,KSDPTHPW,KSDPVVEL,
     &             KSDPEPTH,KSDPABSV,KSDPSTDF,KSDPSHDF,KSDPPOTV,
     &             KSDPWEPV,KSDPVMOM,KSDPVORT,KSDPKHI ,KSDPPRES,
     &             KSDPUA01,KSDPUA02,KSDPUA03,KSDPUA04,KSDPUA05,
     &             KSDPUA06,KSDPUA07,KSDPUA08,KSDPUA09,KSDPUA10,
     &             KSDPUA11,KSDPUA12,KSDPUA13,KSDPUA14,KSDPUA15,
     &             KSDPUA16,KSDPPDEP,KSDPVDIV,KSDPWVEL,
     &             PLEV,KFPLEV,KSDO3,KSDO2,KSDP3,KSDP2)


      USE YOMDIM   , ONLY : NFPASS   ,NFPXLEV
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNZ      ,CNT      ,
     &            CNU      ,CNV      ,CNQ      ,CNR      ,CNVV     ,
     &            CNVOR    ,CNDIV    ,CNPSI    ,CNKHI    ,CNW      ,
     &            CNS      ,CNTH     ,CNTPW    ,CNCLF    ,CNWND    ,
     &            CNETH    ,CNABS    ,CNSTD    ,CNPV     ,CNWPV    ,
     &            CNSCVA   ,CNSHD    ,CNP      ,CNUA1    ,CNUA2    ,
     &            CNUA3    ,CNUA4    ,CNUA5    ,CNUA6    ,CNUA7    ,
     &            CNUA8    ,CNUA9    ,CNUA10   ,CNUA11   ,CNUA12   ,
     &            CNUA13   ,CNUA14   ,CNUA15   ,CNUA16   ,CNSP     ,
     &            CNMSL    ,CNFIS    ,CNGM     ,CNFOL    ,CNSU1    ,
     &            CNSU2    ,CNSU3    ,CNSU4    ,CNSU5    ,CNWWS    ,
     &            CNPD     ,CNVD     ,CNVW
      USE YOMFPC   , ONLY : NFPDOM

#ifdef DOC

!**** *SUVPOS*  - INITIALIZE COMMON YOMVPOS

!     PURPOSE.
!     --------
!        Initialize common YOMVPOS which contains control variables
!        for vertical post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           INPUT :
!        PPLEV  : values of post-processing levels
!        KPPLEV : number of post-processing levels
!        KI2FLD : 2D-field pointers
!        KN2FLD : number of 2D-fields
!        KI3FLD : 3D-field pointers
!        KN3FLD : number of 3D-fields
!        KINDLEV: post-processing level pointers for each field
!        KLEVS  : number of post-processing levels for each field
!        KSDO2  : number of subdomains for each 2D field
!        KSDO3  : number of subdomains for each level of each 3D field
!        KSDP2  : subdomain indexes for each 2D field
!        KSDP3  : subdomain indexes for each level of each 3D field

!          OUTPUT
!     ==== 3D VARIABLES ===

!     PLEV    : values of post-processing levels
!     KFPLEV  : number of post-processing levels

!     KLEVGEOP  : number of pp levels for geopotential
!     KLEVTEMP  : number of pp levels for temperature
!     KLEVUMOM  : number of pp levels for U momentum
!     KLEVVMOM  : number of pp levels for V momentum
!     KLEVSHUM  : number of pp levels for specific humidity
!     KLEVRHUM  : number of pp levels for relative humidity
!     KLEVWIND  : number of pp levels for Wind velocity
!     KLEVLWAT  : number of pp levels for liquid water
!     KLEVSNOW  : number of pp levels for snow
!     KLEVCLFR  : number of pp levels for cloud fraction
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
!     KLVPGEOP  : level pointers for geopotential
!     KLVPWIND  : level pointers for Wind velocity
!     KLVPRHUM  : level pointers for relative humidity
!     KLVPSCVA  : level pointers for passive scalar
!     KLVPDIVE  : level pointers for Divergence
!     KLVPVORT  : level pointers for relative vorticity
!     KLVPPSI   : level pointers for Velocity potential
!     KLVPKHI   : level pointers for Stream function
!     KLVPTETA  : level pointers for Potential temperature
!     KLVPTHPW  : level pointers for theta'w
!     KLVPVVEL  : level pointers for Vertical velocity omega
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
!     KSDOTEMP  : number of subdomains for each level of temperature
!     KSDOUMOM  : number of subdomains for each level of U momentum
!     KSDOVMOM  : number of subdomains for each level of V momentum
!     KSDOSHUM  : number of subdomains for each level of specific humidity
!     KSDORHUM  : number of subdomains for each level of relative humidity
!     KSDOVVEL  : number of subdomains for each level of vertical velocity omega
!     KSDOLWAT  : number of subdomains for each level of liquid water
!     KSDOSNOW  : number of subdomains for each level of snow
!     KSDOCLFR  : number of subdomains for each level of cloud fraction
!     KSDOSCVA  : number of subdomains for each level of passive scalar
!     KSDODIVE  : number of subdomains for each level of Divergence
!     KSDOVORT  : number of subdomains for each level of relative Vorticity
!     KSDOPSI   : number of subdomains for each level of Velocity potential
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
!     KSDPGEOP  : subdomains pointers for geopotential
!     KSDPVVEL  : subdomains pointers for vertical velocity omega
!     KSDPRHUM  : subdomains pointers for relative humidity
!     KSDPSCVA  : subdomains pointers for passive scalar
!     KSDPDIVE  : subdomains pointers for Divergence
!     KSDPVORT  : subdomains pointers for relative vorticity
!     KSDPPSI   : subdomains pointers for Velocity potential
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
!     KSDPPDEP  : subdomains pointers for n.-h. pressure depart
!     KSDPVDIV  : subdomains pointers for vertical divergence 
!     KSDPWVEL  : subdomains pointers for true vertical velocity w


!     ==== 2D VARIABLES ===

!     LDMSLP   : .TRUE. if pp of mean sea level pressure
!     LDSP     : .TRUE. if pp of surface pressure       (GRID POINT ONLY)
!     LDORO    : .TRUE. if pp of orography in the model (GRID POINT ONLY)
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
!          YOMAFN (input)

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL PPLEV(KPPLEV)
      INTEGER KI3FLD(KN3FLD),KINDLEV(KPPLEV,KN3FLD),KLEVS(KN3FLD)
      INTEGER KI2FLD(KN2FLD)
      INTEGER KSDO2(KN2FLD), KSDO3(KPPLEV,KN3FLD)
      INTEGER KSDP2(NFPDOM,KN2FLD), KSDP3(NFPDOM,KPPLEV,KN3FLD)

      REAL PLEV(NFPXLEV)
      INTEGER KLEVSCVA(NFPASS)
      INTEGER KLVPUMOM(NFPXLEV), KLVPDIVE(NFPXLEV), KLVPKHI (NFPXLEV)
      INTEGER KLVPVMOM(NFPXLEV), KLVPTEMP(NFPXLEV), KLVPGEOP(NFPXLEV)
      INTEGER KLVPWIND(NFPXLEV), KLVPSHUM(NFPXLEV), KLVPRHUM(NFPXLEV)
      INTEGER KLVPLWAT(NFPXLEV), KLVPSNOW(NFPXLEV), KLVPCLFR(NFPXLEV)
      INTEGER KLVPVORT(NFPXLEV), KLVPPSI (NFPXLEV), KLVPTETA(NFPXLEV)
      INTEGER KLVPTHPW(NFPXLEV), KLVPVVEL(NFPXLEV), KLVPEPTH(NFPXLEV)
      INTEGER KLVPABSV(NFPXLEV), KLVPSTDF(NFPXLEV), KLVPSHDF(NFPXLEV)
      INTEGER KLVPPOTV(NFPXLEV), KLVPWEPV(NFPXLEV), KLVPPRES(NFPXLEV)
      INTEGER KLVPPDEP(NFPXLEV), KLVPVDIV(NFPXLEV), KLVPWVEL(NFPXLEV)
      INTEGER KLVPUA01(NFPXLEV), KLVPUA02(NFPXLEV), KLVPUA03(NFPXLEV)
      INTEGER KLVPUA04(NFPXLEV), KLVPUA05(NFPXLEV), KLVPUA06(NFPXLEV)
      INTEGER KLVPUA07(NFPXLEV), KLVPUA08(NFPXLEV), KLVPUA09(NFPXLEV)
      INTEGER KLVPUA10(NFPXLEV), KLVPUA11(NFPXLEV), KLVPUA12(NFPXLEV)
      INTEGER KLVPUA13(NFPXLEV), KLVPUA14(NFPXLEV), KLVPUA15(NFPXLEV)
      INTEGER KLVPUA16(NFPXLEV)
      INTEGER KLVPSCVA(NFPXLEV,NFPASS)

      INTEGER KSDOUMOM(NFPXLEV), KSDODIVE(NFPXLEV), KSDOKHI (NFPXLEV)
      INTEGER KSDOVMOM(NFPXLEV), KSDOTEMP(NFPXLEV), KSDOGEOP(NFPXLEV)
      INTEGER KSDOVVEL(NFPXLEV), KSDOSHUM(NFPXLEV), KSDORHUM(NFPXLEV)
      INTEGER KSDOLWAT(NFPXLEV), KSDOSNOW(NFPXLEV), KSDOCLFR(NFPXLEV)
      INTEGER KSDOVORT(NFPXLEV), KSDOPSI (NFPXLEV), KSDOTETA(NFPXLEV)
      INTEGER KSDOTHPW(NFPXLEV), KSDOWIND(NFPXLEV), KSDOEPTH(NFPXLEV)
      INTEGER KSDOABSV(NFPXLEV), KSDOSTDF(NFPXLEV), KSDOSHDF(NFPXLEV)
      INTEGER KSDOPOTV(NFPXLEV), KSDOWEPV(NFPXLEV), KSDOPRES(NFPXLEV)
      INTEGER KSDOPDEP(NFPXLEV), KSDOVDIV(NFPXLEV), KSDOWVEL(NFPXLEV)
      INTEGER KSDOSCVA(NFPXLEV,NFPASS)
      INTEGER KSDOUA01(NFPXLEV), KSDOUA02(NFPXLEV), KSDOUA03(NFPXLEV)
      INTEGER KSDOUA04(NFPXLEV), KSDOUA05(NFPXLEV), KSDOUA06(NFPXLEV)
      INTEGER KSDOUA07(NFPXLEV), KSDOUA08(NFPXLEV), KSDOUA09(NFPXLEV)
      INTEGER KSDOUA10(NFPXLEV), KSDOUA11(NFPXLEV), KSDOUA12(NFPXLEV)
      INTEGER KSDOUA13(NFPXLEV), KSDOUA14(NFPXLEV), KSDOUA15(NFPXLEV)
      INTEGER KSDOUA16(NFPXLEV)

      INTEGER KSDPUMOM(NFPDOM,NFPXLEV), KSDPDIVE(NFPDOM,NFPXLEV),
     &        KSDPKHI (NFPDOM,NFPXLEV), KSDPGEOP(NFPDOM,NFPXLEV)
      INTEGER KSDPVMOM(NFPDOM,NFPXLEV), KSDPTEMP(NFPDOM,NFPXLEV)
      INTEGER KSDPVVEL(NFPDOM,NFPXLEV), KSDPSHUM(NFPDOM,NFPXLEV),
     &        KSDPRHUM(NFPDOM,NFPXLEV), KSDPCLFR(NFPDOM,NFPXLEV)
      INTEGER KSDPLWAT(NFPDOM,NFPXLEV), KSDPSNOW(NFPDOM,NFPXLEV)
      INTEGER KSDPVORT(NFPDOM,NFPXLEV), KSDPPSI (NFPDOM,NFPXLEV),
     &        KSDPTETA(NFPDOM,NFPXLEV), KSDPEPTH(NFPDOM,NFPXLEV)
      INTEGER KSDPTHPW(NFPDOM,NFPXLEV), KSDPWIND(NFPDOM,NFPXLEV)
      INTEGER KSDPABSV(NFPDOM,NFPXLEV), KSDPSTDF(NFPDOM,NFPXLEV),
     &        KSDPSHDF(NFPDOM,NFPXLEV), KSDPPRES(NFPDOM,NFPXLEV)
      INTEGER KSDPPOTV(NFPDOM,NFPXLEV), KSDPWEPV(NFPDOM,NFPXLEV)
      INTEGER KSDPPDEP(NFPDOM,NFPXLEV), KSDPVDIV(NFPDOM,NFPXLEV)
      INTEGER KSDPWVEL(NFPDOM,NFPXLEV)
      INTEGER KSDPSCVA(NFPDOM,NFPXLEV,NFPASS)
      INTEGER KSDPUA01(NFPDOM,NFPXLEV), KSDPUA02(NFPDOM,NFPXLEV),
     &        KSDPUA03(NFPDOM,NFPXLEV), KSDPUA04(NFPDOM,NFPXLEV),
     &        KSDPUA05(NFPDOM,NFPXLEV), KSDPUA06(NFPDOM,NFPXLEV),
     &        KSDPUA07(NFPDOM,NFPXLEV), KSDPUA08(NFPDOM,NFPXLEV),
     &        KSDPUA09(NFPDOM,NFPXLEV), KSDPUA10(NFPDOM,NFPXLEV),
     &        KSDPUA11(NFPDOM,NFPXLEV), KSDPUA12(NFPDOM,NFPXLEV),
     &        KSDPUA13(NFPDOM,NFPXLEV), KSDPUA14(NFPDOM,NFPXLEV),
     &        KSDPUA15(NFPDOM,NFPXLEV), KSDPUA16(NFPDOM,NFPXLEV)

      INTEGER KSDPMSLP(NFPDOM), KSDPSP (NFPDOM), KSDPORO(NFPDOM)
      INTEGER KSDPGM  (NFPDOM), KSDPFOL(NFPDOM), KSDPSU1(NFPDOM)
      INTEGER KSDPSU2 (NFPDOM), KSDPSU3(NFPDOM), KSDPSU4(NFPDOM)
      INTEGER KSDPSU5 (NFPDOM), KSDPWWS(NFPDOM)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE POST-PROCESSING LEVELS
!              ---------------------------------

      KFPLEV=KPPLEV
      DO JLEV=1,KPPLEV
        PLEV(JLEV)=PPLEV(JLEV)
      ENDDO

!*       2.    INITIALIZE 2D BOOLEANS
!              ----------------------

      LDMSLP=.FALSE.
      LDORO =.FALSE.
      LDGM  =.FALSE.
      LDSP  =.FALSE.
      LDFOL =.FALSE.
      LDSU1 =.FALSE.
      LDSU2 =.FALSE.
      LDSU3 =.FALSE.
      LDSU4 =.FALSE.
      LDSU5 =.FALSE.
      LDWWS =.FALSE.
      DO JFLD=1,KN2FLD

!     MEDIUM SEA LEVL PRESSURE :
        IF    (CNAM2DS(KI2FLD(JFLD)).EQ.CNMSL) THEN
          LDMSLP=.TRUE.
          KSDOMSLP=KSDO2(JFLD)
          DO JDOM=1,KSDOMSLP
            KSDPMSLP(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     MODEL OROGRAPHY :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNFIS) THEN
          LDORO =.TRUE.
          KSDOORO=KSDO2(JFLD)
          DO JDOM=1,KSDOORO
            KSDPORO(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     MAP FACTOR      :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNGM ) THEN
          LDGM  =.TRUE.
          KSDOGM=KSDO2(JFLD)
          DO JDOM=1,KSDOGM
            KSDPGM(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE PRESSURE:
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSP ) THEN
          LDSP  =.TRUE.
          KSDOSP=KSDO2(JFLD)
          DO JDOM=1,KSDOSP
            KSDPSP(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     TROPOPAUSE FOLDING INDICATOR :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNFOL) THEN
          LDFOL =.TRUE.
          KSDOFOL=KSDO2(JFLD)
          DO JDOM=1,KSDOFOL
            KSDPFOL(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE FIELD NR 1 :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSU1) THEN
          LDSU1 =.TRUE.
          KSDOSU1=KSDO2(JFLD)
          DO JDOM=1,KSDOSU1
            KSDPSU1(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE FIELD NR 2 :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSU2) THEN
          LDSU2 =.TRUE.
          KSDOSU2=KSDO2(JFLD)
          DO JDOM=1,KSDOSU2
            KSDPSU2(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE FIELD NR 3 :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSU3) THEN
          LDSU3 =.TRUE.
          KSDOSU3=KSDO2(JFLD)
          DO JDOM=1,KSDOSU3
            KSDPSU3(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE FIELD NR 4 :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSU4) THEN
          LDSU4 =.TRUE.
          KSDOSU4=KSDO2(JFLD)
          DO JDOM=1,KSDOSU4
            KSDPSU4(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE FIELD NR 5 :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNSU5) THEN
          LDSU5 =.TRUE.
          KSDOSU5=KSDO2(JFLD)
          DO JDOM=1,KSDOSU5
            KSDPSU5(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
!     SURFACE VERTICAL VELOCITY :
        ELSEIF(CNAM2DS(KI2FLD(JFLD)).EQ.CNWWS) THEN
          LDWWS =.TRUE.
          KSDOWWS=KSDO2(JFLD)
          DO JDOM=1,KSDOWWS
            KSDPWWS(JDOM)=KSDP2(JDOM,JFLD)
          ENDDO
        ELSE
          CALL ABOR1('SUVPOS INTERNAL ERROR ON 2D FIELDS')
        ENDIF

      ENDDO


!*       3.    INITIALIZE 3D VARIABLES
!              -----------------------


!*       3.1   PREPARATION

      KLEVGEOP  = 0
      KLEVTEMP  = 0
      KLEVUMOM  = 0
      KLEVVMOM  = 0
      KLEVSHUM  = 0
      KLEVRHUM  = 0
      KLEVWIND  = 0
      KLEVLWAT  = 0
      KLEVSNOW  = 0
      KLEVCLFR  = 0
      KLEVDIVE  = 0
      KLEVVORT  = 0
      KLEVPSI   = 0
      KLEVKHI   = 0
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
      KLEVPDEP  = 0
      KLEVVDIV  = 0
      KLEVWVEL  = 0
      DO JVAR=1,NFPASS
        KLEVSCVA(JVAR)  =0
      ENDDO

!*       3.2   FIELD PER FIELD

      DO JFLD=1,KN3FLD

!     U MOMENTUM :
        IF    (CNAM3DS(KI3FLD(JFLD)).EQ.CNU) THEN
          KLEVUMOM=KLEVS(JFLD)
          DO JLEV=1,KLEVUMOM
            KLVPUMOM(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUMOM(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUMOM
            DO JDOM=1,KSDOUMOM(JLEV)
              KSDPUMOM(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     V MOMENTUM :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNV) THEN
          KLEVVMOM=KLEVS(JFLD)
          DO JLEV=1,KLEVVMOM
            KLVPVMOM(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOVMOM(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVVMOM
            DO JDOM=1,KSDOVMOM(JLEV)
              KSDPVMOM(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     TEMPERATURE :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNT) THEN
          KLEVTEMP=KLEVS(JFLD)
          DO JLEV=1,KLEVTEMP
            KLVPTEMP(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOTEMP(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVTEMP
            DO JDOM=1,KSDOTEMP(JLEV)
              KSDPTEMP(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     GEOPOTENTIAL :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNZ) THEN
          KLEVGEOP=KLEVS(JFLD)
          DO JLEV=1,KLEVGEOP
            KLVPGEOP(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOGEOP(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVGEOP
            DO JDOM=1,KSDOGEOP(JLEV)
              KSDPGEOP(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     SPECIFIC HUMIDITY :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNQ) THEN
          KLEVSHUM=KLEVS(JFLD)
          DO JLEV=1,KLEVSHUM
            KLVPSHUM(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOSHUM(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVSHUM
            DO JDOM=1,KSDOSHUM(JLEV)
              KSDPSHUM(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     VERTICAL VELOCITY :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNVV) THEN
          KLEVVVEL=KLEVS(JFLD)
          DO JLEV=1,KLEVVVEL
            KLVPVVEL(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOVVEL(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVVVEL
            DO JDOM=1,KSDOVVEL(JLEV)
              KSDPVVEL(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     LIQUID WATER      :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNW) THEN
          KLEVLWAT=KLEVS(JFLD)
          DO JLEV=1,KLEVLWAT
            KLVPLWAT(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOLWAT(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVLWAT
            DO JDOM=1,KSDOLWAT(JLEV)
              KSDPLWAT(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     SNOW              :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNS) THEN
          KLEVSNOW=KLEVS(JFLD)
          DO JLEV=1,KLEVSNOW
            KLVPSNOW(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOSNOW(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVSNOW
            DO JDOM=1,KSDOSNOW(JLEV)
              KSDPSNOW(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     CLOUD FRACTION    :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNCLF) THEN
          KLEVCLFR=KLEVS(JFLD)
          DO JLEV=1,KLEVCLFR
            KLVPCLFR(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOCLFR(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVCLFR
            DO JDOM=1,KSDOCLFR(JLEV)
              KSDPCLFR(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     RELATIVE HUMIDITY :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNR) THEN
          KLEVRHUM=KLEVS(JFLD)
          DO JLEV=1,KLEVRHUM
            KLVPRHUM(JLEV)=KINDLEV(JLEV,JFLD)
            KSDORHUM(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVRHUM
            DO JDOM=1,KSDORHUM(JLEV)
              KSDPRHUM(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     RELATIVE VORTICITY:
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNVOR) THEN
          KLEVVORT=KLEVS(JFLD)
          DO JLEV=1,KLEVVORT
            KLVPVORT(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOVORT(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVVORT
            DO JDOM=1,KSDOVORT(JLEV)
              KSDPVORT(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     DIVERGENCE        :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNDIV) THEN
          KLEVDIVE=KLEVS(JFLD)
          DO JLEV=1,KLEVDIVE
            KLVPDIVE(JLEV)=KINDLEV(JLEV,JFLD)
            KSDODIVE(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVDIVE
            DO JDOM=1,KSDODIVE(JLEV)
              KSDPDIVE(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     VELOCITY POTENTIAL :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNPSI) THEN
          KLEVPSI =KLEVS(JFLD)
          DO JLEV=1,KLEVPSI
            KLVPPSI (JLEV)=KINDLEV(JLEV,JFLD)
            KSDOPSI (JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVPSI
            DO JDOM=1,KSDOPSI(JLEV)
              KSDPPSI(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     STREAM FUNCTION   :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNKHI) THEN
          KLEVKHI =KLEVS(JFLD)
          DO JLEV=1,KLEVKHI
            KLVPKHI (JLEV)=KINDLEV(JLEV,JFLD)
            KSDOKHI (JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVKHI
            DO JDOM=1,KSDOKHI(JLEV)
              KSDPKHI(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     POTENTIAL TEMPERATURE :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNTH) THEN
          KLEVTETA=KLEVS(JFLD)
          DO JLEV=1,KLEVTETA
            KLVPTETA(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOTETA(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVTETA
            DO JDOM=1,KSDOTETA(JLEV)
              KSDPTETA(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     THETA'W           :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNTPW) THEN
          KLEVTHPW=KLEVS(JFLD)
          DO JLEV=1,KLEVTHPW
            KLVPTHPW(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOTHPW(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVTHPW
            DO JDOM=1,KSDOTHPW(JLEV)
              KSDPTHPW(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     WIND VELOCITY     :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNWND) THEN
          KLEVWIND=KLEVS(JFLD)
          DO JLEV=1,KLEVWIND
            KLVPWIND(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOWIND(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVWIND
            DO JDOM=1,KSDOWIND(JLEV)
              KSDPWIND(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     THETA'            :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNETH) THEN
          KLEVEPTH=KLEVS(JFLD)
          DO JLEV=1,KLEVEPTH
            KLVPEPTH(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOEPTH(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVEPTH
            DO JDOM=1,KSDOEPTH(JLEV)
              KSDPEPTH(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     ABSOLUTE VORTICITY:
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNABS) THEN
          KLEVABSV=KLEVS(JFLD)
          DO JLEV=1,KLEVABSV
            KLVPABSV(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOABSV(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVABSV
            DO JDOM=1,KSDOABSV(JLEV)
              KSDPABSV(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     STRETCHING DEFORMATION :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNSTD) THEN
          KLEVSTDF=KLEVS(JFLD)
          DO JLEV=1,KLEVSTDF
            KLVPSTDF(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOSTDF(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVSTDF
            DO JDOM=1,KSDOSTDF(JLEV)
              KSDPSTDF(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     SHEARING DEFORMATION :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNSHD) THEN
          KLEVSHDF=KLEVS(JFLD)
          DO JLEV=1,KLEVSHDF
            KLVPSHDF(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOSHDF(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVSHDF
            DO JDOM=1,KSDOSHDF(JLEV)
              KSDPSHDF(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     POTENTIAL VORTICITY :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNPV) THEN
          KLEVPOTV=KLEVS(JFLD)
          DO JLEV=1,KLEVPOTV
            KLVPPOTV(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOPOTV(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVPOTV
            DO JDOM=1,KSDOPOTV(JLEV)
              KSDPPOTV(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     WET POTENTIAL VORTICITY :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNWPV) THEN
          KLEVWEPV=KLEVS(JFLD)
          DO JLEV=1,KLEVWEPV
            KLVPWEPV(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOWEPV(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVWEPV
            DO JDOM=1,KSDOWEPV(JLEV)
              KSDPWEPV(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     PRESSURE :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNP) THEN
          KLEVPRES=KLEVS(JFLD)
          DO JLEV=1,KLEVPRES
            KLVPPRES(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOPRES(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVPRES
            DO JDOM=1,KSDOPRES(JLEV)
              KSDPPRES(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 1 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA1) THEN
          KLEVUA01=KLEVS(JFLD)
          DO JLEV=1,KLEVUA01
            KLVPUA01(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA01(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA01
            DO JDOM=1,KSDOUA01(JLEV)
              KSDPUA01(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 2 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA2) THEN
          KLEVUA02=KLEVS(JFLD)
          DO JLEV=1,KLEVUA02
            KLVPUA02(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA02(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA02
            DO JDOM=1,KSDOUA02(JLEV)
              KSDPUA02(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 3 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA3) THEN
          KLEVUA03=KLEVS(JFLD)
          DO JLEV=1,KLEVUA03
            KLVPUA03(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA03(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA03
            DO JDOM=1,KSDOUA03(JLEV)
              KSDPUA03(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 4 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA4) THEN
          KLEVUA04=KLEVS(JFLD)
          DO JLEV=1,KLEVUA04
            KLVPUA04(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA04(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA04
            DO JDOM=1,KSDOUA04(JLEV)
              KSDPUA04(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 5 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA5) THEN
          KLEVUA05=KLEVS(JFLD)
          DO JLEV=1,KLEVUA05
            KLVPUA05(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA05(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA05
            DO JDOM=1,KSDOUA05(JLEV)
              KSDPUA05(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 5 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA5) THEN
          KLEVUA05=KLEVS(JFLD)
          DO JLEV=1,KLEVUA05
            KLVPUA05(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA05(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA05
            DO JDOM=1,KSDOUA05(JLEV)
              KSDPUA05(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 6 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA6) THEN
          KLEVUA06=KLEVS(JFLD)
          DO JLEV=1,KLEVUA06
            KLVPUA06(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA06(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA06
            DO JDOM=1,KSDOUA06(JLEV)
              KSDPUA06(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 7 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA7) THEN
          KLEVUA07=KLEVS(JFLD)
          DO JLEV=1,KLEVUA07
            KLVPUA07(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA07(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA07
            DO JDOM=1,KSDOUA07(JLEV)
              KSDPUA07(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 8 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA8) THEN
          KLEVUA08=KLEVS(JFLD)
          DO JLEV=1,KLEVUA08
            KLVPUA08(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA08(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA08
            DO JDOM=1,KSDOUA08(JLEV)
              KSDPUA08(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 9 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA9) THEN
          KLEVUA09=KLEVS(JFLD)
          DO JLEV=1,KLEVUA09
            KLVPUA09(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA09(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA09
            DO JDOM=1,KSDOUA09(JLEV)
              KSDPUA09(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 10 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA10) THEN
          KLEVUA10=KLEVS(JFLD)
          DO JLEV=1,KLEVUA10
            KLVPUA10(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA10(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA10
            DO JDOM=1,KSDOUA10(JLEV)
              KSDPUA10(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 11 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA11) THEN
          KLEVUA11=KLEVS(JFLD)
          DO JLEV=1,KLEVUA11
            KLVPUA11(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA11(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA11
            DO JDOM=1,KSDOUA11(JLEV)
              KSDPUA11(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 12 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA12) THEN
          KLEVUA12=KLEVS(JFLD)
          DO JLEV=1,KLEVUA12
            KLVPUA12(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA12(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA12
            DO JDOM=1,KSDOUA12(JLEV)
              KSDPUA12(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 13 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA13) THEN
          KLEVUA13=KLEVS(JFLD)
          DO JLEV=1,KLEVUA13
            KLVPUA13(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA13(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA13
            DO JDOM=1,KSDOUA13(JLEV)
              KSDPUA13(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 14 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA14) THEN
          KLEVUA14=KLEVS(JFLD)
          DO JLEV=1,KLEVUA14
            KLVPUA14(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA14(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA14
            DO JDOM=1,KSDOUA14(JLEV)
              KSDPUA14(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 15 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA15) THEN
          KLEVUA15=KLEVS(JFLD)
          DO JLEV=1,KLEVUA15
            KLVPUA15(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA15(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA15
            DO JDOM=1,KSDOUA15(JLEV)
              KSDPUA15(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     UPPER AIR FIELD NR 16 :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNUA16) THEN
          KLEVUA16=KLEVS(JFLD)
          DO JLEV=1,KLEVUA16
            KLVPUA16(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOUA16(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVUA16
            DO JDOM=1,KSDOUA16(JLEV)
              KSDPUA16(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     non-hydrostatic pressure departure:
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNPD) THEN
          KLEVPDEP=KLEVS(JFLD)
          DO JLEV=1,KLEVPDEP
            KLVPPDEP(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOPDEP(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVPDEP
            DO JDOM=1,KSDOPDEP(JLEV)
              KSDPPDEP(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     vertical divergence :
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNVD) THEN
          KLEVVDIV=KLEVS(JFLD)
          DO JLEV=1,KLEVVDIV
            KLVPVDIV(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOVDIV(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVVDIV
            DO JDOM=1,KSDOVDIV(JLEV)
              KSDPVDIV(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     True vertical velocity w : 
        ELSEIF(CNAM3DS(KI3FLD(JFLD)).EQ.CNVW) THEN
          KLEVWVEL=KLEVS(JFLD)
          DO JLEV=1,KLEVWVEL
            KLVPWVEL(JLEV)=KINDLEV(JLEV,JFLD)
            KSDOWVEL(JLEV)=KSDO3(JLEV,JFLD)
          ENDDO
          DO JLEV=1,KLEVWVEL
            DO JDOM=1,KSDOWVEL(JLEV)
              KSDPWVEL(JDOM,JLEV)=KSDP3(JDOM,JLEV,JFLD)
            ENDDO
          ENDDO
!     PASSIVE SCALARS  :
        ELSE
          DO JVAR=1,NFPASS
            IF(CNAM3DS(KI3FLD(JFLD)).EQ.CNSCVA(JVAR)) THEN
              KLEVSCVA(JVAR)=KLEVS(JFLD)
              DO JLEV=1,KLEVSCVA(JVAR)
                KLVPSCVA(JLEV,JVAR)=KINDLEV(JLEV,JFLD)
                KSDOSCVA(JLEV,JVAR)=KSDO3(JLEV,JFLD)
              ENDDO
              DO JLEV=1,KLEVSCVA(JVAR)
                DO JDOM=1,KSDOSCVA(JLEV,JVAR)
                  KSDPSCVA(JDOM,JLEV,JVAR)=KSDP3(JDOM,JLEV,JFLD)
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDIF

      ENDDO

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUVPOS
