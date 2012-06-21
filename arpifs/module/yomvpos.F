      MODULE YOMVPOS

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Control variables for vertical post-processing


!     ==== 3D VARIABLES ===

!     LFIT3     : .TRUE. if 3D post-processed fields are fitted
!     NADDWIND  : address of wind               in GT1
!     NADDPSI   : address of Potential velocity in GT1
!     NADDDIV   : address of Divergence         in GT1
!     NADDVOR   : address of Relative Vorticity in GT1
!     NADDABS   : address of Absolute Vorticity in GT1

!     XFPLEV    : values of post-processing levels
!     NXFPLEV   : number of post-processing levels

!     NLEVGEOP  : number of pp levels for geopotential
!     NLEVTEMP  : number of pp levels for temperature
!     NLEVUMOM  : number of pp levels for U momentum
!     NLEVVMOM  : number of pp levels for V momentum
!     NLEVSHUM  : number of pp levels for specific humidity
!     NLEVRHUM  : number of pp levels for relative humidity
!     NLEVVVEL  : number of pp levels for vertical velocity
!     NLEVLWAT  : number of pp levels for liquid water
!     NLEVSNOW  : number of pp levels for snow
!     NLEVCLFR  : number of pp levels for cloud fraction
!     NLEVSCVA  : number of pp levels for passive scalar
!     NLEVDIVE  : number of pp levels for Divergence
!     NLEVVORT  : number of pp levels for relative Vorticity
!     NLEVPSI   : number of pp levels for Potential velocity
!     NLEVKHI   : number of pp levels for Stream function
!     NLEVTETA  : number of pp levels for Potential temperature
!     NLEVTHPW  : number of pp levels for theta'w
!     NLEVWIND  : number of pp levels for Wind velocity
!     NLEVEPTH  : number of pp levels for Equivalent potential temperature
!     NLEVABSV  : number of pp levels for Absolute Vorticity
!     NLEVSTDF  : number of pp levels for Stretching Deformation
!     NLEVSHDF  : number of pp levels for Shearing Deformation
!     NLEVPOTV  : number of pp levels for Potential Vorticity
!     NLEVWEPV  : number of pp levels for Wet Potential Vorticity
!     NLEVPRES  : number of pp levels for Pressure
!     NLEVUA01  : number of pp levels for Upper air field nr 01
!     NLEVUA02  : number of pp levels for Upper air field nr 02
!     NLEVUA03  : number of pp levels for Upper air field nr 03
!     NLEVUA04  : number of pp levels for Upper air field nr 04
!     NLEVUA05  : number of pp levels for Upper air field nr 05
!     NLEVUA06  : number of pp levels for Upper air field nr 06
!     NLEVUA07  : number of pp levels for Upper air field nr 07
!     NLEVUA08  : number of pp levels for Upper air field nr 08
!     NLEVUA09  : number of pp levels for Upper air field nr 09
!     NLEVUA10  : number of pp levels for Upper air field nr 10
!     NLEVUA11  : number of pp levels for Upper air field nr 11
!     NLEVUA12  : number of pp levels for Upper air field nr 12
!     NLEVUA13  : number of pp levels for Upper air field nr 13
!     NLEVUA14  : number of pp levels for Upper air field nr 14
!     NLEVUA15  : number of pp levels for Upper air field nr 15
!     NLEVUA16  : number of pp levels for Upper air field nr 16

!     NLVPUMOM  : level pointers for U momentum
!     NLVPVMOM  : level pointers for V momentum
!     NLVPTEMP  : level pointers for temperature
!     NLVPSHUM  : level pointers for specific humidity
!     NLVPLWAT  : level pointers for liquid water
!     NLVPSNOW  : level pointers for snow
!     NLVPCLFR  : level pointers for cloud fraction
!     NLVPGEOP  : level pointers for geopotential
!     NLVPVVEL  : level pointers for vertical velocity
!     NLVPRHUM  : level pointers for relative humidity
!     NLVPSCVA  : level pointers for passive scalar
!     NLVPDIVE  : level pointers for Divergence
!     NLVPVORT  : level pointers for relative vorticity
!     NLVPPSI   : level pointers for Potential velocity
!     NLVPKHI   : level pointers for Stream function
!     NLVPTETA  : level pointers for Potential temperature
!     NLVPTHPW  : level pointers for theta'w
!     NLVPWIND  : level pointers for Wind velocity
!     NLVPEPTH  : level pointers for Equivalent potential temperature
!     NLVPABSV  : level pointers for Absolute Vorticity
!     NLVPSTDF  : level pointers for Stretching Deformation
!     NLVPSHDF  : level pointers for Shearing Deformation
!     NLVPPOTV  : level pointers for Potential Vorticity
!     NLVPWEPV  : level pointers for Wet Potential Vorticity
!     NLVPPRES  : level pointers for Pressure
!     NLVPUA01  : level pointers for Upper air field nr 01
!     NLVPUA02  : level pointers for Upper air field nr 02
!     NLVPUA03  : level pointers for Upper air field nr 03
!     NLVPUA04  : level pointers for Upper air field nr 04
!     NLVPUA05  : level pointers for Upper air field nr 05
!     NLVPUA06  : level pointers for Upper air field nr 06
!     NLVPUA07  : level pointers for Upper air field nr 07
!     NLVPUA08  : level pointers for Upper air field nr 08
!     NLVPUA09  : level pointers for Upper air field nr 09
!     NLVPUA10  : level pointers for Upper air field nr 10
!     NLVPUA11  : level pointers for Upper air field nr 11
!     NLVPUA12  : level pointers for Upper air field nr 12
!     NLVPUA13  : level pointers for Upper air field nr 13
!     NLVPUA14  : level pointers for Upper air field nr 14
!     NLVPUA15  : level pointers for Upper air field nr 15
!     NLVPUA16  : level pointers for Upper air field nr 16

!     NSDOGEOP  : number of subdomains for each level of geopotential
!     NSDOTEMP  : number of subdomains for each level of temperature
!     NSDOUMOM  : number of subdomains for each level of U momentum
!     NSDOVMOM  : number of subdomains for each level of V momentum
!     NSDOSHUM  : number of subdomains for each level of specific humidity
!     NSDORHUM  : number of subdomains for each level of relative humidity
!     NSDOVVEL  : number of subdomains for each level of vertical velocity
!     NSDOLWAT  : number of subdomains for each level of liquid water
!     NSDOSNOW  : number of subdomains for each level of snow
!     NSDOCLFR  : number of subdomains for each level of cloud fraction
!     NSDOSCVA  : number of subdomains for each level of passive scalar
!     NSDODIVE  : number of subdomains for each level of Divergence
!     NSDOVORT  : number of subdomains for each level of relative Vorticity
!     NSDOPSI   : number of subdomains for each level of Potential velocity
!     NSDOKHI   : number of subdomains for each level of Stream function
!     NSDOTETA  : number of subdomains for each level of Potential temperature
!     NSDOTHPW  : number of subdomains for each level of theta'w
!     NSDOWIND  : number of subdomains for each level of Wind velocity
!     NSDOEPTH  : number of subdomains for each level of Equivalent potential temperature
!     NSDOABSV  : number of subdomains for each level of Absolute Vorticity
!     NSDOSTDF  : number of subdomains for each level of Stretching Deformation
!     NSDOSHDF  : number of subdomains for each level of Shearing Deformation
!     NSDOPOTV  : number of subdomains for each level of Potential Vorticity
!     NSDOWEPV  : number of subdomains for each level of Wet Potential Vorticity
!     NSDOPRES  : number of subdomains for each level of Pressure
!     NSDOUA01  : number of subdomains for each level of Upper air field nr 01
!     NSDOUA02  : number of subdomains for each level of Upper air field nr 02
!     NSDOUA03  : number of subdomains for each level of Upper air field nr 03
!     NSDOUA04  : number of subdomains for each level of Upper air field nr 04
!     NSDOUA05  : number of subdomains for each level of Upper air field nr 05
!     NSDOUA06  : number of subdomains for each level of Upper air field nr 06
!     NSDOUA07  : number of subdomains for each level of Upper air field nr 07
!     NSDOUA08  : number of subdomains for each level of Upper air field nr 08
!     NSDOUA09  : number of subdomains for each level of Upper air field nr 09
!     NSDOUA10  : number of subdomains for each level of Upper air field nr 10
!     NSDOUA11  : number of subdomains for each level of Upper air field nr 11
!     NSDOUA12  : number of subdomains for each level of Upper air field nr 12
!     NSDOUA13  : number of subdomains for each level of Upper air field nr 13
!     NSDOUA14  : number of subdomains for each level of Upper air field nr 14
!     NSDOUA15  : number of subdomains for each level of Upper air field nr 15
!     NSDOUA16  : number of subdomains for each level of Upper air field nr 16

!     NSDPUMOM  : subdomains pointers for U momentum
!     NSDPVMOM  : subdomains pointers for V momentum
!     NSDPTEMP  : subdomains pointers for temperature
!     NSDPSHUM  : subdomains pointers for specific humidity
!     NSDPLWAT  : subdomains pointers for liquid water
!     NSDPSNOW  : subdomains pointers for snow
!     NSDPCLFR  : subdomains pointers for cloud fraction
!     NSDPGEOP  : subdomains pointers for geopotential
!     NSDPVVEL  : subdomains pointers for vertical velocity
!     NSDPRHUM  : subdomains pointers for relative humidity
!     NSDPSCVA  : subdomains pointers for passive scalar
!     NSDPDIVE  : subdomains pointers for Divergence
!     NSDPVORT  : subdomains pointers for relative vorticity
!     NSDPPSI   : subdomains pointers for Potential velocity
!     NSDPKHI   : subdomains pointers for Stream function
!     NSDPTETA  : subdomains pointers for Potential temperature
!     NSDPTHPW  : subdomains pointers for theta'w
!     NSDPWIND  : subdomains pointers for Wind velocity
!     NSDPEPTH  : subdomains pointers for Equivalent potential temperature
!     NSDPABSV  : subdomains pointers for Absolute Vorticity
!     NSDPSTDF  : subdomains pointers for Stretching Deformation
!     NSDPSHDF  : subdomains pointers for Shearing Deformation
!     NSDPPOTV  : subdomains pointers for Potential Vorticity
!     NSDPWEPV  : subdomains pointers for Wet Potential Vorticity
!     NSDPPRES  : subdomains pointers for Pressure
!     NSDPUA01  : subdomains pointers for Upper air field nr 01
!     NSDPUA02  : subdomains pointers for Upper air field nr 02
!     NSDPUA03  : subdomains pointers for Upper air field nr 03
!     NSDPUA04  : subdomains pointers for Upper air field nr 04
!     NSDPUA05  : subdomains pointers for Upper air field nr 05
!     NSDPUA06  : subdomains pointers for Upper air field nr 06
!     NSDPUA07  : subdomains pointers for Upper air field nr 07
!     NSDPUA08  : subdomains pointers for Upper air field nr 08
!     NSDPUA09  : subdomains pointers for Upper air field nr 09
!     NSDPUA10  : subdomains pointers for Upper air field nr 10
!     NSDPUA11  : subdomains pointers for Upper air field nr 11
!     NSDPUA12  : subdomains pointers for Upper air field nr 12
!     NSDPUA13  : subdomains pointers for Upper air field nr 13
!     NSDPUA14  : subdomains pointers for Upper air field nr 14
!     NSDPUA15  : subdomains pointers for Upper air field nr 15
!     NSDPUA16  : subdomains pointers for Upper air field nr 16

!     ==== 2D VARIABLES ===

!     LFIT2     : .TRUE. if 2D post-processed fields are fitted

!     LFPMSLP   : .TRUE. if pp of mean sea level pressure
!     LFPSP     : .TRUE. if pp of surface pressure
!     LFPORO    : .TRUE. if pp of orography in the model
!     LFPGM     : .TRUE. if pp of map factor             (GRID POINT ONLY)
!     LFPFOL    : .TRUE. if pp of tropopause folding ind.(GRID POINT ONLY)
!     LFPSU1    : .TRUE. if pp of surface field nr 1
!     LFPSU2    : .TRUE. if pp of surface field nr 2
!     LFPSU3    : .TRUE. if pp of surface field nr 3
!     LFPSU4    : .TRUE. if pp of surface field nr 4
!     LFPSU5    : .TRUE. if pp of surface field nr 5

!     NSDOMSLP   : number of subdomains for mean sea level pressure
!     NSDOSP     : number of subdomains for surface pressure
!     NSDOORO    : number of subdomains for orography in the model
!     NSDOGM     : number of subdomains for map factor
!     NSDOFOL    : number of subdomains for tropopause folding ind.
!     NSDOSU1    : number of subdomains for surface field nr 1
!     NSDOSU2    : number of subdomains for surface field nr 2
!     NSDOSU3    : number of subdomains for surface field nr 3
!     NSDOSU4    : number of subdomains for surface field nr 4
!     NSDOSU5    : number of subdomains for surface field nr 5

!     NSDPMSLP   : subdomain pointers for mean sea level pressure
!     NSDPSP     : subdomain pointers for surface pressure
!     NSDPORO    : subdomain pointers for orography in the model
!     NSDPGM     : subdomain pointers for map factor
!     NSDPFOL    : subdomain pointers for tropopause folding ind.
!     NSDPSU1    : subdomain pointers for surface field nr 1
!     NSDPSU2    : subdomain pointers for surface field nr 2
!     NSDPSU3    : subdomain pointers for surface field nr 3
!     NSDPSU4    : subdomain pointers for surface field nr 4
!     NSDPSU5    : subdomain pointers for surface field nr 5

!     REAL XFPLEV(NFPXLEV)

!     INTEGER NLEVSCVA(NFPASS)
!     INTEGER NLVPUMOM(NFPXLEV), NLVPDIVE(NFPXLEV), NLVPKHI (NFPXLEV)
!     INTEGER NLVPVMOM(NFPXLEV), NLVPTEMP(NFPXLEV), NLVPGEOP(NFPXLEV)
!     INTEGER NLVPVVEL(NFPXLEV), NLVPSHUM(NFPXLEV), NLVPRHUM(NFPXLEV)
!     INTEGER NLVPLWAT(NFPXLEV), NLVPSNOW(NFPXLEV), NLVPCLFR(NFPXLEV)
!     INTEGER NLVPVORT(NFPXLEV), NLVPPSI (NFPXLEV), NLVPTETA(NFPXLEV)
!     INTEGER NLVPTHPW(NFPXLEV), NLVPWIND(NFPXLEV), NLVPEPTH(NFPXLEV)
!     INTEGER NLVPABSV(NFPXLEV), NLVPSTDF(NFPXLEV), NLVPSHDF(NFPXLEV)
!     INTEGER NLVPPOTV(NFPXLEV), NLVPWEPV(NFPXLEV), NLVPPRES(NFPXLEV)
!     INTEGER NLVPSCVA(NFPXLEV,NFPASS)
!     INTEGER NLVPUA01(NFPXLEV), NLVPUA02(NFPXLEV), NLVPUA03(NFPXLEV)
!     INTEGER NLVPUA04(NFPXLEV), NLVPUA05(NFPXLEV), NLVPUA06(NFPXLEV)
!     INTEGER NLVPUA07(NFPXLEV), NLVPUA08(NFPXLEV), NLVPUA09(NFPXLEV)
!     INTEGER NLVPUA10(NFPXLEV), NLVPUA11(NFPXLEV), NLVPUA12(NFPXLEV)
!     INTEGER NLVPUA13(NFPXLEV), NLVPUA14(NFPXLEV), NLVPUA15(NFPXLEV)
!     INTEGER NLVPUA16(NFPXLEV)

!     INTEGER NSDOUMOM(NFPXLEV), NSDODIVE(NFPXLEV), NSDOKHI (NFPXLEV)
!     INTEGER NSDOVMOM(NFPXLEV), NSDOTEMP(NFPXLEV), NSDOGEOP(NFPXLEV)
!     INTEGER NSDOVVEL(NFPXLEV), NSDOSHUM(NFPXLEV), NSDORHUM(NFPXLEV)
!     INTEGER NSDOLWAT(NFPXLEV), NSDOSNOW(NFPXLEV), NSDOCLFR(NFPXLEV)
!     INTEGER NSDOVORT(NFPXLEV), NSDOPSI (NFPXLEV), NSDOTETA(NFPXLEV)
!     INTEGER NSDOTHPW(NFPXLEV), NSDOWIND(NFPXLEV), NSDOEPTH(NFPXLEV)
!     INTEGER NSDOABSV(NFPXLEV), NSDOSTDF(NFPXLEV), NSDOSHDF(NFPXLEV)
!     INTEGER NSDOPOTV(NFPXLEV), NSDOWEPV(NFPXLEV), NSDOPRES(NFPXLEV)
!     INTEGER NSDOSCVA(NFPXLEV,NFPASS)
!     INTEGER NSDOUA01(NFPXLEV), NSDOUA02(NFPXLEV), NSDOUA03(NFPXLEV)
!     INTEGER NSDOUA04(NFPXLEV), NSDOUA05(NFPXLEV), NSDOUA06(NFPXLEV)
!     INTEGER NSDOUA07(NFPXLEV), NSDOUA08(NFPXLEV), NSDOUA09(NFPXLEV)
!     INTEGER NSDOUA10(NFPXLEV), NSDOUA11(NFPXLEV), NSDOUA12(NFPXLEV)
!     INTEGER NSDOUA13(NFPXLEV), NSDOUA14(NFPXLEV), NSDOUA15(NFPXLEV)
!     INTEGER NSDOUA16(NFPXLEV)

!     INTEGER NSDPUMOM(NFPDOM,NFPXLEV), NSDPDIVE(NFPDOM,NFPXLEV)
!     INTEGER NSDPKHI (NFPDOM,NFPXLEV), NSDPGEOP(NFPDOM,NFPXLEV)
!     INTEGER NSDPVMOM(NFPDOM,NFPXLEV), NSDPTEMP(NFPDOM,NFPXLEV)
!     INTEGER NSDPVVEL(NFPDOM,NFPXLEV), NSDPSHUM(NFPDOM,NFPXLEV)
!     INTEGER NSDPRHUM(NFPDOM,NFPXLEV), NSDPCLFR(NFPDOM,NFPXLEV)
!     INTEGER NSDPLWAT(NFPDOM,NFPXLEV), NSDPSNOW(NFPDOM,NFPXLEV)
!     INTEGER NSDPVORT(NFPDOM,NFPXLEV), NSDPPSI (NFPDOM,NFPXLEV)
!     INTEGER NSDPTETA(NFPDOM,NFPXLEV), NSDPEPTH(NFPDOM,NFPXLEV)
!     INTEGER NSDPTHPW(NFPDOM,NFPXLEV), NSDPWIND(NFPDOM,NFPXLEV)
!     INTEGER NSDPABSV(NFPDOM,NFPXLEV), NSDPSTDF(NFPDOM,NFPXLEV)
!     INTEGER NSDPSHDF(NFPDOM,NFPXLEV), NSDPPRES(NFPDOM,NFPXLEV)
!     INTEGER NSDPPOTV(NFPDOM,NFPXLEV), NSDPWEPV(NFPDOM,NFPXLEV)
!     INTEGER NSDPSCVA(NFPDOM,NFPXLEV,NFPASS)
!     INTEGER NSDPUA01(NFPDOM,NFPXLEV), NSDPUA02(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA03(NFPDOM,NFPXLEV), NSDPUA04(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA05(NFPDOM,NFPXLEV), NSDPUA06(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA07(NFPDOM,NFPXLEV), NSDPUA08(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA09(NFPDOM,NFPXLEV), NSDPUA10(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA11(NFPDOM,NFPXLEV), NSDPUA12(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA13(NFPDOM,NFPXLEV), NSDPUA14(NFPDOM,NFPXLEV)
!     INTEGER NSDPUA15(NFPDOM,NFPXLEV), NSDPUA16(NFPDOM,NFPXLEV)

!     INTEGER NSDPMSLP(NFPDOM), NSDPSP (NFPDOM), NSDPORO(NFPDOM)
!     INTEGER NSDPGM  (NFPDOM), NSDPFOL(NFPDOM), NSDPSU1(NFPDOM)
!     INTEGER NSDPSU2 (NFPDOM), NSDPSU3(NFPDOM), NSDPSU4(NFPDOM)
!     INTEGER NSDPSU5 (NFPDOM)


      REAL,ALLOCATABLE:: XFPLEV(:) 

      INTEGER,ALLOCATABLE:: NLEVSCVA(:) 
      INTEGER,ALLOCATABLE:: NLVPUMOM(:) 
      INTEGER,ALLOCATABLE:: NLVPDIVE(:) 
      INTEGER,ALLOCATABLE:: NLVPKHI(:) 
      INTEGER,ALLOCATABLE:: NLVPVMOM(:) 
      INTEGER,ALLOCATABLE:: NLVPTEMP(:) 
      INTEGER,ALLOCATABLE:: NLVPGEOP(:) 
      INTEGER,ALLOCATABLE:: NLVPVVEL(:) 
      INTEGER,ALLOCATABLE:: NLVPSHUM(:) 
      INTEGER,ALLOCATABLE:: NLVPRHUM(:) 
      INTEGER,ALLOCATABLE:: NLVPLWAT(:) 
      INTEGER,ALLOCATABLE:: NLVPSNOW(:) 
      INTEGER,ALLOCATABLE:: NLVPCLFR(:) 
      INTEGER,ALLOCATABLE:: NLVPVORT(:) 
      INTEGER,ALLOCATABLE:: NLVPPSI(:) 
      INTEGER,ALLOCATABLE:: NLVPTETA(:) 
      INTEGER,ALLOCATABLE:: NLVPTHPW(:) 
      INTEGER,ALLOCATABLE:: NLVPWIND(:) 
      INTEGER,ALLOCATABLE:: NLVPEPTH(:) 
      INTEGER,ALLOCATABLE:: NLVPABSV(:) 
      INTEGER,ALLOCATABLE:: NLVPSTDF(:) 
      INTEGER,ALLOCATABLE:: NLVPSHDF(:) 
      INTEGER,ALLOCATABLE:: NLVPPOTV(:) 
      INTEGER,ALLOCATABLE:: NLVPWEPV(:) 
      INTEGER,ALLOCATABLE:: NLVPPRES(:) 
      INTEGER,ALLOCATABLE:: NLVPSCVA(:,:) 
      INTEGER,ALLOCATABLE:: NLVPUA01(:) 
      INTEGER,ALLOCATABLE:: NLVPUA02(:) 
      INTEGER,ALLOCATABLE:: NLVPUA03(:) 
      INTEGER,ALLOCATABLE:: NLVPUA04(:) 
      INTEGER,ALLOCATABLE:: NLVPUA05(:) 
      INTEGER,ALLOCATABLE:: NLVPUA06(:) 
      INTEGER,ALLOCATABLE:: NLVPUA07(:) 
      INTEGER,ALLOCATABLE:: NLVPUA08(:) 
      INTEGER,ALLOCATABLE:: NLVPUA09(:) 
      INTEGER,ALLOCATABLE:: NLVPUA10(:) 
      INTEGER,ALLOCATABLE:: NLVPUA11(:) 
      INTEGER,ALLOCATABLE:: NLVPUA12(:) 
      INTEGER,ALLOCATABLE:: NLVPUA13(:) 
      INTEGER,ALLOCATABLE:: NLVPUA14(:) 
      INTEGER,ALLOCATABLE:: NLVPUA15(:) 
      INTEGER,ALLOCATABLE:: NLVPUA16(:) 

      INTEGER,ALLOCATABLE:: NSDOUMOM(:) 
      INTEGER,ALLOCATABLE:: NSDODIVE(:) 
      INTEGER,ALLOCATABLE:: NSDOKHI(:) 
      INTEGER,ALLOCATABLE:: NSDOVMOM(:) 
      INTEGER,ALLOCATABLE:: NSDOTEMP(:) 
      INTEGER,ALLOCATABLE:: NSDOGEOP(:) 
      INTEGER,ALLOCATABLE:: NSDOVVEL(:) 
      INTEGER,ALLOCATABLE:: NSDOSHUM(:) 
      INTEGER,ALLOCATABLE:: NSDORHUM(:) 
      INTEGER,ALLOCATABLE:: NSDOLWAT(:) 
      INTEGER,ALLOCATABLE:: NSDOSNOW(:) 
      INTEGER,ALLOCATABLE:: NSDOCLFR(:) 
      INTEGER,ALLOCATABLE:: NSDOVORT(:) 
      INTEGER,ALLOCATABLE:: NSDOPSI(:) 
      INTEGER,ALLOCATABLE:: NSDOTETA(:) 
      INTEGER,ALLOCATABLE:: NSDOTHPW(:) 
      INTEGER,ALLOCATABLE:: NSDOWIND(:) 
      INTEGER,ALLOCATABLE:: NSDOEPTH(:) 
      INTEGER,ALLOCATABLE:: NSDOABSV(:) 
      INTEGER,ALLOCATABLE:: NSDOSTDF(:) 
      INTEGER,ALLOCATABLE:: NSDOSHDF(:) 
      INTEGER,ALLOCATABLE:: NSDOPOTV(:) 
      INTEGER,ALLOCATABLE:: NSDOWEPV(:) 
      INTEGER,ALLOCATABLE:: NSDOPRES(:) 
      INTEGER,ALLOCATABLE:: NSDOSCVA(:,:) 
      INTEGER,ALLOCATABLE:: NSDOUA01(:) 
      INTEGER,ALLOCATABLE:: NSDOUA02(:) 
      INTEGER,ALLOCATABLE:: NSDOUA03(:) 
      INTEGER,ALLOCATABLE:: NSDOUA04(:) 
      INTEGER,ALLOCATABLE:: NSDOUA05(:) 
      INTEGER,ALLOCATABLE:: NSDOUA06(:) 
      INTEGER,ALLOCATABLE:: NSDOUA07(:) 
      INTEGER,ALLOCATABLE:: NSDOUA08(:) 
      INTEGER,ALLOCATABLE:: NSDOUA09(:) 
      INTEGER,ALLOCATABLE:: NSDOUA10(:) 
      INTEGER,ALLOCATABLE:: NSDOUA11(:) 
      INTEGER,ALLOCATABLE:: NSDOUA12(:) 
      INTEGER,ALLOCATABLE:: NSDOUA13(:) 
      INTEGER,ALLOCATABLE:: NSDOUA14(:) 
      INTEGER,ALLOCATABLE:: NSDOUA15(:) 
      INTEGER,ALLOCATABLE:: NSDOUA16(:) 

      INTEGER,ALLOCATABLE:: NSDPUMOM(:,:) 
      INTEGER,ALLOCATABLE:: NSDPDIVE(:,:) 
      INTEGER,ALLOCATABLE:: NSDPKHI(:,:) 
      INTEGER,ALLOCATABLE:: NSDPGEOP(:,:) 
      INTEGER,ALLOCATABLE:: NSDPVMOM(:,:) 
      INTEGER,ALLOCATABLE:: NSDPTEMP(:,:) 
      INTEGER,ALLOCATABLE:: NSDPVVEL(:,:) 
      INTEGER,ALLOCATABLE:: NSDPSHUM(:,:) 
      INTEGER,ALLOCATABLE:: NSDPRHUM(:,:) 
      INTEGER,ALLOCATABLE:: NSDPCLFR(:,:) 
      INTEGER,ALLOCATABLE:: NSDPLWAT(:,:) 
      INTEGER,ALLOCATABLE:: NSDPSNOW(:,:) 
      INTEGER,ALLOCATABLE:: NSDPVORT(:,:) 
      INTEGER,ALLOCATABLE:: NSDPPSI(:,:) 
      INTEGER,ALLOCATABLE:: NSDPTETA(:,:) 
      INTEGER,ALLOCATABLE:: NSDPEPTH(:,:) 
      INTEGER,ALLOCATABLE:: NSDPTHPW(:,:) 
      INTEGER,ALLOCATABLE:: NSDPWIND(:,:) 
      INTEGER,ALLOCATABLE:: NSDPABSV(:,:) 
      INTEGER,ALLOCATABLE:: NSDPSTDF(:,:) 
      INTEGER,ALLOCATABLE:: NSDPSHDF(:,:) 
      INTEGER,ALLOCATABLE:: NSDPPRES(:,:) 
      INTEGER,ALLOCATABLE:: NSDPPOTV(:,:) 
      INTEGER,ALLOCATABLE:: NSDPWEPV(:,:) 
      INTEGER,ALLOCATABLE:: NSDPSCVA(:,:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA01(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA02(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA03(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA04(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA05(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA06(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA07(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA08(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA09(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA10(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA11(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA12(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA13(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA14(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA15(:,:) 
      INTEGER,ALLOCATABLE:: NSDPUA16(:,:) 

      INTEGER,ALLOCATABLE:: NSDPMSLP(:) 
      INTEGER,ALLOCATABLE:: NSDPSP(:) 
      INTEGER,ALLOCATABLE:: NSDPORO(:) 
      INTEGER,ALLOCATABLE:: NSDPGM(:) 
      INTEGER,ALLOCATABLE:: NSDPFOL(:) 
      INTEGER,ALLOCATABLE:: NSDPSU1(:) 
      INTEGER,ALLOCATABLE:: NSDPSU2(:) 
      INTEGER,ALLOCATABLE:: NSDPSU3(:) 
      INTEGER,ALLOCATABLE:: NSDPSU4(:) 
      INTEGER,ALLOCATABLE:: NSDPSU5(:) 


      INTEGER NLEVUMOM 
      INTEGER NLEVTEMP 
      INTEGER NLEVGEOP 
      INTEGER NLEVWIND 
      INTEGER NLEVSHUM 
      INTEGER NLEVRHUM 
      INTEGER NLEVLWAT 
      INTEGER NLEVSNOW 
      INTEGER NLEVCLFR 
      INTEGER NLEVVMOM 
      INTEGER NLEVDIVE 
      INTEGER NLEVPSI 
      INTEGER NLEVTETA 
      INTEGER NLEVTHPW 
      INTEGER NLEVVVEL 
      INTEGER NLEVEPTH 
      INTEGER NLEVABSV 
      INTEGER NLEVSTDF 
      INTEGER NLEVSHDF 
      INTEGER NLEVPOTV 
      INTEGER NLEVWEPV 
      INTEGER NLEVVORT 
      INTEGER NLEVKHI 
      INTEGER NLEVPRES 
      INTEGER NLEVUA01 
      INTEGER NLEVUA02 
      INTEGER NLEVUA03 
      INTEGER NLEVUA04 
      INTEGER NLEVUA05 
      INTEGER NLEVUA06 
      INTEGER NLEVUA07 
      INTEGER NLEVUA08 
      INTEGER NLEVUA09 
      INTEGER NLEVUA10 
      INTEGER NLEVUA11 
      INTEGER NLEVUA12 
      INTEGER NLEVUA13 
      INTEGER NLEVUA14 
      INTEGER NLEVUA15 
      INTEGER NLEVUA16 
      INTEGER NXFPLEV 
      INTEGER NADDWIND 
      INTEGER NADDPSI 
      INTEGER NADDDIV 
      INTEGER NADDVOR 
      INTEGER NADDABS 
      INTEGER NSDOMSLP 
      INTEGER NSDOSP 
      INTEGER NSDOORO 
      INTEGER NSDOGM 
      INTEGER NSDOFOL 
      INTEGER NSDOSU1 
      INTEGER NSDOSU2 
      INTEGER NSDOSU3 
      INTEGER NSDOSU4 
      INTEGER NSDOSU5 
      LOGICAL LFPMSLP 
      LOGICAL LFPSP 
      LOGICAL LFPORO 
      LOGICAL LFPGM 
      LOGICAL LFPFOL 
      LOGICAL LFPSU1 
      LOGICAL LFPSU2 
      LOGICAL LFPSU3 
      LOGICAL LFPSU4 
      LOGICAL LFPSU5 
      LOGICAL LFIT2 
      LOGICAL LFIT3 

!      containing pointers

!     ------------------------------------------------------------------
      END MODULE YOMVPOS
