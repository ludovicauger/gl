MODULE YOMVPOS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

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
!     NLEVMG    : number of pp levels for Montgomery geopotential
!     NLEVTEMP  : number of pp levels for temperature
!     NLEVUMOM  : number of pp levels for U momentum
!     NLEVVMOM  : number of pp levels for V momentum
!     NLEVSHUM  : number of pp levels for specific humidity
!     NLEVRHUM  : number of pp levels for relative humidity
!     NLEVVVEL  : number of pp levels for vertical velocity omega
!     NLEVLWAT  : number of pp levels for liquid water
!     NLEVSNOW  : number of pp levels for snow
!     NLEVCLFR  : number of pp levels for cloud fraction
!     NLEVO3MX  : number of pp levels for ozone mixing ratio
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
!     NLEVPDEP  : number of pp levels for non-hydrost pressure departure 
!     NLEVVDIV  : number of pp levels for vertical divergence 
!     NLEVWVEL  : number of pp levels for true vertical velocity w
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
!     NLVPO3MX  : level pointers for ozone mixing ratio
!     NLVPGEOP  : level pointers for geopotential
!     NLVPMG    : level pointers for Montgomery geopotential
!     NLVPVVEL  : level pointers for vertical velocity omega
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
!     NLVPPDEP  : level pointers for non-hydrost pressure departure 
!     NLVPVDIV  : level pointers for vertical divergence  
!     NLVPWVEL  : level pointers for true vertical velocity w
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
!     NSDOMG    : number of subdomains for each level of Montgomery geopotential
!     NSDOTEMP  : number of subdomains for each level of temperature
!     NSDOUMOM  : number of subdomains for each level of U momentum
!     NSDOVMOM  : number of subdomains for each level of V momentum
!     NSDOSHUM  : number of subdomains for each level of specific humidity
!     NSDORHUM  : number of subdomains for each level of relative humidity
!     NSDOVVEL  : number of subdomains for each level of vertical velocity omega
!     NSDOLWAT  : number of subdomains for each level of liquid water
!     NSDOSNOW  : number of subdomains for each level of snow
!     NSDOCLFR  : number of subdomains for each level of cloud fraction
!     NSDOO3MX  : number of subdomains for each level of ozone mixing ratio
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
!     NSDOPDEP  : number of subdomains for each level of NH pressure departure
!     NSDOVDIV  : number of subdomains for each level of vertical divergence
!     NSDOWVEL  : number of subdomains for each level of true vertical velocity w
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
!     NSDPO3MX  : subdomains pointers for ozone mixing ratio
!     NSDPGEOP  : subdomains pointers for geopotential
!     NSDPMG    : subdomains pointers for Montgomery geopotential
!     NSDPVVEL  : subdomains pointers for vertical velocity omega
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
!     NSDPPDEP  : subdomains pointers for n.-h. pressure departure 
!     NSDPVDIV  : subdomains pointers for vertical divergence
!     NSDPWVEL  : subdomains pointers for true vertical velocity w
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
!     LFPLNSP   : .TRUE. if pp of log. surface pressure
!     LFPORO    : .TRUE. if pp of orography in the model
!     LFPGM     : .TRUE. if pp of map factor             (GRID POINT ONLY)
!     LFPFOL    : .TRUE. if pp of tropopause folding ind.(GRID POINT ONLY)
!     LFPSU1    : .TRUE. if pp of surface field nr 1
!     LFPSU2    : .TRUE. if pp of surface field nr 2
!     LFPSU3    : .TRUE. if pp of surface field nr 3
!     LFPSU4    : .TRUE. if pp of surface field nr 4
!     LFPSU5    : .TRUE. if pp of surface field nr 5
!     LFPWWS    : .TRUE. if pp of surface vertical velocity

!     NSDOMSLP   : number of subdomains for mean sea level pressure
!     NSDOSP     : number of subdomains for surface pressure
!     NSDOLNSP   : number of subdomains for log. surface pressure
!     NSDOORO    : number of subdomains for orography in the model
!     NSDOGM     : number of subdomains for map factor
!     NSDOFOL    : number of subdomains for tropopause folding ind.
!     NSDOSU1    : number of subdomains for surface field nr 1
!     NSDOSU2    : number of subdomains for surface field nr 2
!     NSDOSU3    : number of subdomains for surface field nr 3
!     NSDOSU4    : number of subdomains for surface field nr 4
!     NSDOSU5    : number of subdomains for surface field nr 5
!     NSDOWWS    : number of subdomains for surface vertical velocity

!     NSDPMSLP   : subdomain pointers for mean sea level pressure
!     NSDPSP     : subdomain pointers for surface pressure
!     NSDPLNSP   : subdomain pointers for log. surface pressure
!     NSDPORO    : subdomain pointers for orography in the model
!     NSDPGM     : subdomain pointers for map factor
!     NSDPFOL    : subdomain pointers for tropopause folding ind.
!     NSDPSU1    : subdomain pointers for surface field nr 1
!     NSDPSU2    : subdomain pointers for surface field nr 2
!     NSDPSU3    : subdomain pointers for surface field nr 3
!     NSDPSU4    : subdomain pointers for surface field nr 4
!     NSDPSU5    : subdomain pointers for surface field nr 5
!     NSDPWWS    : subdomain pointers for surface vertical velocity



REAL_B,ALLOCATABLE:: XFPLEV(:)

INTEGER_M,ALLOCATABLE:: NLEVSCVA(:)
INTEGER_M,ALLOCATABLE:: NLVPUMOM(:)
INTEGER_M,ALLOCATABLE:: NLVPDIVE(:)
INTEGER_M,ALLOCATABLE:: NLVPKHI(:)
INTEGER_M,ALLOCATABLE:: NLVPVMOM(:)
INTEGER_M,ALLOCATABLE:: NLVPTEMP(:)
INTEGER_M,ALLOCATABLE:: NLVPGEOP(:)
INTEGER_M,ALLOCATABLE:: NLVPMG(:)
INTEGER_M,ALLOCATABLE:: NLVPVVEL(:)
INTEGER_M,ALLOCATABLE:: NLVPSHUM(:)
INTEGER_M,ALLOCATABLE:: NLVPRHUM(:)
INTEGER_M,ALLOCATABLE:: NLVPLWAT(:)
INTEGER_M,ALLOCATABLE:: NLVPSNOW(:)
INTEGER_M,ALLOCATABLE:: NLVPCLFR(:)
INTEGER_M,ALLOCATABLE:: NLVPO3MX(:)
INTEGER_M,ALLOCATABLE:: NLVPVORT(:)
INTEGER_M,ALLOCATABLE:: NLVPPSI(:)
INTEGER_M,ALLOCATABLE:: NLVPTETA(:)
INTEGER_M,ALLOCATABLE:: NLVPTHPW(:)
INTEGER_M,ALLOCATABLE:: NLVPWIND(:)
INTEGER_M,ALLOCATABLE:: NLVPEPTH(:)
INTEGER_M,ALLOCATABLE:: NLVPABSV(:)
INTEGER_M,ALLOCATABLE:: NLVPSTDF(:)
INTEGER_M,ALLOCATABLE:: NLVPSHDF(:)
INTEGER_M,ALLOCATABLE:: NLVPPOTV(:)
INTEGER_M,ALLOCATABLE:: NLVPWEPV(:)
INTEGER_M,ALLOCATABLE:: NLVPPRES(:)
INTEGER_M,ALLOCATABLE:: NLVPPDEP(:)
INTEGER_M,ALLOCATABLE:: NLVPVDIV(:)
INTEGER_M,ALLOCATABLE:: NLVPWVEL(:)
INTEGER_M,ALLOCATABLE:: NLVPSCVA(:,:)
INTEGER_M,ALLOCATABLE:: NLVPUA01(:)
INTEGER_M,ALLOCATABLE:: NLVPUA02(:)
INTEGER_M,ALLOCATABLE:: NLVPUA03(:)
INTEGER_M,ALLOCATABLE:: NLVPUA04(:)
INTEGER_M,ALLOCATABLE:: NLVPUA05(:)
INTEGER_M,ALLOCATABLE:: NLVPUA06(:)
INTEGER_M,ALLOCATABLE:: NLVPUA07(:)
INTEGER_M,ALLOCATABLE:: NLVPUA08(:)
INTEGER_M,ALLOCATABLE:: NLVPUA09(:)
INTEGER_M,ALLOCATABLE:: NLVPUA10(:)
INTEGER_M,ALLOCATABLE:: NLVPUA11(:)
INTEGER_M,ALLOCATABLE:: NLVPUA12(:)
INTEGER_M,ALLOCATABLE:: NLVPUA13(:)
INTEGER_M,ALLOCATABLE:: NLVPUA14(:)
INTEGER_M,ALLOCATABLE:: NLVPUA15(:)
INTEGER_M,ALLOCATABLE:: NLVPUA16(:)

INTEGER_M,ALLOCATABLE:: NSDOUMOM(:)
INTEGER_M,ALLOCATABLE:: NSDODIVE(:)
INTEGER_M,ALLOCATABLE:: NSDOKHI(:)
INTEGER_M,ALLOCATABLE:: NSDOVMOM(:)
INTEGER_M,ALLOCATABLE:: NSDOTEMP(:)
INTEGER_M,ALLOCATABLE:: NSDOGEOP(:)
INTEGER_M,ALLOCATABLE:: NSDOMG(:)
INTEGER_M,ALLOCATABLE:: NSDOVVEL(:)
INTEGER_M,ALLOCATABLE:: NSDOSHUM(:)
INTEGER_M,ALLOCATABLE:: NSDORHUM(:)
INTEGER_M,ALLOCATABLE:: NSDOLWAT(:)
INTEGER_M,ALLOCATABLE:: NSDOSNOW(:)
INTEGER_M,ALLOCATABLE:: NSDOCLFR(:)
INTEGER_M,ALLOCATABLE:: NSDOO3MX(:)
INTEGER_M,ALLOCATABLE:: NSDOVORT(:)
INTEGER_M,ALLOCATABLE:: NSDOPSI(:)
INTEGER_M,ALLOCATABLE:: NSDOTETA(:)
INTEGER_M,ALLOCATABLE:: NSDOTHPW(:)
INTEGER_M,ALLOCATABLE:: NSDOWIND(:)
INTEGER_M,ALLOCATABLE:: NSDOEPTH(:)
INTEGER_M,ALLOCATABLE:: NSDOABSV(:)
INTEGER_M,ALLOCATABLE:: NSDOSTDF(:)
INTEGER_M,ALLOCATABLE:: NSDOSHDF(:)
INTEGER_M,ALLOCATABLE:: NSDOPOTV(:)
INTEGER_M,ALLOCATABLE:: NSDOWEPV(:)
INTEGER_M,ALLOCATABLE:: NSDOPRES(:)
INTEGER_M,ALLOCATABLE:: NSDOPDEP(:)
INTEGER_M,ALLOCATABLE:: NSDOVDIV(:)
INTEGER_M,ALLOCATABLE:: NSDOWVEL(:)
INTEGER_M,ALLOCATABLE:: NSDOSCVA(:,:)
INTEGER_M,ALLOCATABLE:: NSDOUA01(:)
INTEGER_M,ALLOCATABLE:: NSDOUA02(:)
INTEGER_M,ALLOCATABLE:: NSDOUA03(:)
INTEGER_M,ALLOCATABLE:: NSDOUA04(:)
INTEGER_M,ALLOCATABLE:: NSDOUA05(:)
INTEGER_M,ALLOCATABLE:: NSDOUA06(:)
INTEGER_M,ALLOCATABLE:: NSDOUA07(:)
INTEGER_M,ALLOCATABLE:: NSDOUA08(:)
INTEGER_M,ALLOCATABLE:: NSDOUA09(:)
INTEGER_M,ALLOCATABLE:: NSDOUA10(:)
INTEGER_M,ALLOCATABLE:: NSDOUA11(:)
INTEGER_M,ALLOCATABLE:: NSDOUA12(:)
INTEGER_M,ALLOCATABLE:: NSDOUA13(:)
INTEGER_M,ALLOCATABLE:: NSDOUA14(:)
INTEGER_M,ALLOCATABLE:: NSDOUA15(:)
INTEGER_M,ALLOCATABLE:: NSDOUA16(:)

INTEGER_M,ALLOCATABLE:: NSDPUMOM(:,:)
INTEGER_M,ALLOCATABLE:: NSDPDIVE(:,:)
INTEGER_M,ALLOCATABLE:: NSDPKHI(:,:)
INTEGER_M,ALLOCATABLE:: NSDPGEOP(:,:)
INTEGER_M,ALLOCATABLE:: NSDPMG(:,:)
INTEGER_M,ALLOCATABLE:: NSDPVMOM(:,:)
INTEGER_M,ALLOCATABLE:: NSDPTEMP(:,:)
INTEGER_M,ALLOCATABLE:: NSDPVVEL(:,:)
INTEGER_M,ALLOCATABLE:: NSDPSHUM(:,:)
INTEGER_M,ALLOCATABLE:: NSDPRHUM(:,:)
INTEGER_M,ALLOCATABLE:: NSDPCLFR(:,:)
INTEGER_M,ALLOCATABLE:: NSDPO3MX(:,:)
INTEGER_M,ALLOCATABLE:: NSDPLWAT(:,:)
INTEGER_M,ALLOCATABLE:: NSDPSNOW(:,:)
INTEGER_M,ALLOCATABLE:: NSDPVORT(:,:)
INTEGER_M,ALLOCATABLE:: NSDPPSI(:,:)
INTEGER_M,ALLOCATABLE:: NSDPTETA(:,:)
INTEGER_M,ALLOCATABLE:: NSDPEPTH(:,:)
INTEGER_M,ALLOCATABLE:: NSDPTHPW(:,:)
INTEGER_M,ALLOCATABLE:: NSDPWIND(:,:)
INTEGER_M,ALLOCATABLE:: NSDPABSV(:,:)
INTEGER_M,ALLOCATABLE:: NSDPSTDF(:,:)
INTEGER_M,ALLOCATABLE:: NSDPSHDF(:,:)
INTEGER_M,ALLOCATABLE:: NSDPPRES(:,:)
INTEGER_M,ALLOCATABLE:: NSDPPOTV(:,:)
INTEGER_M,ALLOCATABLE:: NSDPWEPV(:,:)
INTEGER_M,ALLOCATABLE:: NSDPWVEL(:,:)
INTEGER_M,ALLOCATABLE:: NSDPPDEP(:,:)
INTEGER_M,ALLOCATABLE:: NSDPVDIV(:,:)
INTEGER_M,ALLOCATABLE:: NSDPSCVA(:,:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA01(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA02(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA03(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA04(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA05(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA06(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA07(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA08(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA09(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA10(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA11(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA12(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA13(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA14(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA15(:,:)
INTEGER_M,ALLOCATABLE:: NSDPUA16(:,:)

INTEGER_M,ALLOCATABLE:: NSDPMSLP(:)
INTEGER_M,ALLOCATABLE:: NSDPSP(:)
INTEGER_M,ALLOCATABLE:: NSDPLNSP(:)
INTEGER_M,ALLOCATABLE:: NSDPORO(:)
INTEGER_M,ALLOCATABLE:: NSDPGM(:)
INTEGER_M,ALLOCATABLE:: NSDPFOL(:)
INTEGER_M,ALLOCATABLE:: NSDPSU1(:)
INTEGER_M,ALLOCATABLE:: NSDPSU2(:)
INTEGER_M,ALLOCATABLE:: NSDPSU3(:)
INTEGER_M,ALLOCATABLE:: NSDPSU4(:)
INTEGER_M,ALLOCATABLE:: NSDPSU5(:)
INTEGER_M,ALLOCATABLE:: NSDPWWS(:)


INTEGER_M :: NLEVUMOM
INTEGER_M :: NLEVTEMP
INTEGER_M :: NLEVGEOP
INTEGER_M :: NLEVMG   
INTEGER_M :: NLEVWIND
INTEGER_M :: NLEVSHUM
INTEGER_M :: NLEVRHUM
INTEGER_M :: NLEVLWAT
INTEGER_M :: NLEVSNOW
INTEGER_M :: NLEVCLFR
INTEGER_M :: NLEVO3MX
INTEGER_M :: NLEVVMOM
INTEGER_M :: NLEVDIVE
INTEGER_M :: NLEVPSI
INTEGER_M :: NLEVTETA
INTEGER_M :: NLEVTHPW
INTEGER_M :: NLEVVVEL
INTEGER_M :: NLEVEPTH
INTEGER_M :: NLEVABSV
INTEGER_M :: NLEVSTDF
INTEGER_M :: NLEVSHDF
INTEGER_M :: NLEVPOTV
INTEGER_M :: NLEVWEPV
INTEGER_M :: NLEVVORT
INTEGER_M :: NLEVKHI
INTEGER_M :: NLEVPRES
INTEGER_M :: NLEVPDEP
INTEGER_M :: NLEVVDIV
INTEGER_M :: NLEVWVEL
INTEGER_M :: NLEVUA01
INTEGER_M :: NLEVUA02
INTEGER_M :: NLEVUA03
INTEGER_M :: NLEVUA04
INTEGER_M :: NLEVUA05
INTEGER_M :: NLEVUA06
INTEGER_M :: NLEVUA07
INTEGER_M :: NLEVUA08
INTEGER_M :: NLEVUA09
INTEGER_M :: NLEVUA10
INTEGER_M :: NLEVUA11
INTEGER_M :: NLEVUA12
INTEGER_M :: NLEVUA13
INTEGER_M :: NLEVUA14
INTEGER_M :: NLEVUA15
INTEGER_M :: NLEVUA16
INTEGER_M :: NXFPLEV
INTEGER_M :: NADDWIND
INTEGER_M :: NADDPSI
INTEGER_M :: NADDDIV
INTEGER_M :: NADDVOR
INTEGER_M :: NADDABS
INTEGER_M :: NSDOMSLP
INTEGER_M :: NSDOSP
INTEGER_M :: NSDOLNSP
INTEGER_M :: NSDOORO
INTEGER_M :: NSDOGM
INTEGER_M :: NSDOFOL
INTEGER_M :: NSDOSU1
INTEGER_M :: NSDOSU2
INTEGER_M :: NSDOSU3
INTEGER_M :: NSDOSU4
INTEGER_M :: NSDOSU5
INTEGER_M :: NSDOWWS
LOGICAL LFPMSLP
LOGICAL LFPSP
LOGICAL LFPLNSP
LOGICAL LFPORO
LOGICAL LFPGM
LOGICAL LFPFOL
LOGICAL LFPSU1
LOGICAL LFPSU2
LOGICAL LFPSU3
LOGICAL LFPSU4
LOGICAL LFPSU5
LOGICAL LFPWWS
LOGICAL LFIT2
LOGICAL LFIT3

!     ------------------------------------------------------------------
END MODULE YOMVPOS
