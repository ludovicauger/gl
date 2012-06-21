SUBROUTINE VPOS(CDCONF,KST,KEND,KPCT,KSTGLO,KFLDSPP,&
                &KFLDAUX,LDFIT2,&
                &LDFIT3,LDUVTVD,LDUVTPK,KFPCLI,PBL,LDQ,LDSNOWI,&
                &LDSNOWO,PVALH,PVBH,KFPLEV,&
                &PUT0 ,PUT0L ,PVIDT0,PVT0 ,PVT0L ,PVORT0,&
                &PTT0 ,PTT0L ,PTT0M ,PQT0 ,PQT0L ,PQT0M ,&
                &PLT0 ,PLT0L ,PLT0M ,PIT0 ,PIT0L ,PIT0M ,&
                &PSPT0,PSPT0L,PSPT0M,PSVT0,PAT0  ,PO3T0 ,PSPD0 ,PSVD0,&
                &PEVT0,POROG,PRCORI,PGM   ,POROGL,POROGM,&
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
                &KLVPMG  ,&
                &PXLEV,KOPLEV,PGPP,KFPVT0,CDFMT)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LFPART2
USE YOMDIM   , ONLY : NDGSAL   ,NFLEVG   ,NFPASS   ,NPROMA   ,&
            &NFPXLEV  ,NFPAUXB
USE YOMDPHY  , ONLY : NGP      ,NVRS     ,NVSF     ,NVEXTR   ,NCEXTR
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGPPB  , ONLY : GPPBUF
USE PTRGP0   , ONLY : MRESVR0  ,MTRENU0
USE PTRGPD   , ONLY : MVARSF   ,MVEXTRA
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMGEM   , ONLY : VBH      ,VAH

#ifdef DOC

!**** *VPOS*  - VERTICAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        Full-POS interface to POS, to store the post-processed fields
!        one after the other in PGPP. Each post-processed field is treated
!        independently.

!**   INTERFACE.
!     ----------
!       *CALL* *VPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        CDCONF    : configuration of work
!        KST,KEND  : first and last column of computations
!        KPCT      : packet number
!        KSTGLO    : end   position in computation vector
!        KFLDSPP   : number of post-processed fields in PGPP
!        KFLDAUX   : number of post-processed in fields
!        LDFIT2    : .TRUE. if fit on 2D spectral field
!        LDFIT3    : .TRUE. if fit on 3D spectral field
!        LDUVTVD   : .TRUE. if Vorticity and divergence are computed from wind
!        LDUVTPK   : .TRUE. if PSI and KHI are computed from wind
!        KFPCLI    : level usage of climatology
!            For APACHE :
!        PBL       : depth of the PBL
!        LDQ       : .TRUE. if Q is interpolated rather than RH
!        LDSNOWI   : .TRUE. if snow in input
!        LDSNOWO   : .TRUE. if snow in output
!        PVALH     : output vertical function *A*
!        PVBH      : output vertical function *B*
!        KFPLEV    : number of output vertical levels
!             -----------
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PVIDT0    : divergence  time t
!        PVORT0    : vorticity  time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!        PLT0      : liquid water time t
!        PIT0      : solid water time t
!        PEVT0     : <eta dot dp/deta> on top of the atmosphere
!   --  Grid point help arrays
!        POROG     : Orography
!        PRCORI    : Coriolis force
!        PGM       : Map factor
!   --  longitudinal derivatives ---
!        PTT0L     : temperature time t
!        PSPT0L    : surface pressure variable time t
!        PUT0L     : longitudl gradient of u compenent
!        PVT0L     : longitudl gradient of v component
!        POROGL    : orography
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PSPT0M    : surface pressure variable time t
!        POROGM    : orography

!        LDMSLP    : .TRUE. if pp of mean sea level pressure
!        LDORO     : .TRUE. if pp of orography in the model
!        LDGM      : .TRUE. if pp of map factor
!        LDSP      : .TRUE. if pp of surface pressure
!        LDLNSP    : .TRUE. if pp of log. surface pressure
!        LDFOL     : .TRUE. if pp of tropopause folding ind.
!        LDSU1     : .TRUE. if pp of surface field nr 1
!        LDSU2     : .TRUE. if pp of surface field nr 2
!        LDSU3     : .TRUE. if pp of surface field nr 3
!        LDSU4     : .TRUE. if pp of surface field nr 4
!        LDSU5     : .TRUE. if pp of surface field nr 5
!        LDWWS     : .TRUE. if pp of surface vertical velocity
!        KLEVUMOM  : number of pp levels for U momentum
!        KLEVVMOM  : number of pp levels for V momentum
!        KLEVTEMP  : number of pp levels for temperature
!        KLEVGEOP  : number of pp levels for geopotential
!        KLEVMG    : number of pp levels for Montgomery geopotential
!        KLEVWIND  : number of pp levels for wind     velocity
!        KLEVSHUM  : number of pp levels for specific humidity
!        KLEVRHUM  : number of pp levels for relative humidity
!        KLEVSCVA  : number of pp levels for passive scalar
!        KLEVLWAT  : number of pp levels for liquid water
!        KLEVSNOW  : number of pp levels for snow
!        KLEVCLFR  : number of pp levels for cloud fraction
!        KLEVO3MX  : number of pp levels for ozone mixing ratio
!        KLEVDIVE  : number of pp levels for Divergence
!        KLEVVORT  : number of pp levels for Vorticity
!        KLEVPSI   : number of pp levels for Potential velocity
!        KLEVKHI   : number of pp levels for Stream function
!        KLEVTETA  : number of pp levels for Potential temperature
!        KLEVTHPW  : number of pp levels for theta'w
!        KLEVVVEL  : number of pp levels for vertical velocity omega
!        KLEVEPTH  : number of pp levels for Equivalent potential temperature
!        KLEVABSV  : number of pp levels for Absolute Vorticity
!        KLEVSTDF  : number of pp levels for Stretching Deformation
!        KLEVSHDF  : number of pp levels for Shearing Deformation
!        KLEVPOTV  : number of pp levels for Potential Vorticity
!        KLEVWEPV  : number of pp levels for Wet Potential Vorticity
!        KLEVPRES  : number of pp levels for Pressure
!        KLEVUA01  : number of pp levels for Upper air field nr 01
!        KLEVUA02  : number of pp levels for Upper air field nr 02
!        KLEVUA03  : number of pp levels for Upper air field nr 03
!        KLEVUA04  : number of pp levels for Upper air field nr 04
!        KLEVUA05  : number of pp levels for Upper air field nr 05
!        KLEVUA06  : number of pp levels for Upper air field nr 06
!        KLEVUA07  : number of pp levels for Upper air field nr 07
!        KLEVUA08  : number of pp levels for Upper air field nr 08
!        KLEVUA09  : number of pp levels for Upper air field nr 09
!        KLEVUA10  : number of pp levels for Upper air field nr 10
!        KLEVUA11  : number of pp levels for Upper air field nr 11
!        KLEVUA12  : number of pp levels for Upper air field nr 12
!        KLEVUA13  : number of pp levels for Upper air field nr 13
!        KLEVUA14  : number of pp levels for Upper air field nr 14
!        KLEVUA15  : number of pp levels for Upper air field nr 15
!        KLEVUA16  : number of pp levels for Upper air field nr 16
!        KLEVPDEP  : number of pp levels for n.-h. pressure departure
!        KLEVVDIV  : number of pp levels for vertical divergence
!        KLEVWVEL  : number of pp levels for true vertical velocity w

!        KLVPUMOM  : level pointers for U momentum
!        KLVPVMOM  : level pointers for V momentum
!        KLVPTEMP  : level pointers for temperature
!        KLVPGEOP  : level pointers for geopotential
!        KLVPMG    : level pointers for Montgomery geopotential
!        KLVPWIND  : level pointers for wind     velocity
!        KLVPSHUM  : level pointers for specific humidity
!        KLVPRHUM  : level pointers for relative humidity
!        KLVPSCVA  : level pointers for passive scalar
!        KLVPLWAT  : level pointers for liquid water
!        KLVPSNOW  : level pointers for snow
!        KLVPCLFR  : level pointers for cloud fraction
!        KLVPO3MX  : level pointers for ozone mixing ratio
!        KLVPDIVE  : level pointers for Divergence
!        KLVPVORT  : level pointers for Vorticity
!        KLVPPSI   : level pointers for Potential velocity
!        KLVPKHI   : level pointers for Stream function
!        KLVPTETA  : level pointers for Potential temperature
!        KLVPTHPW  : level pointers for theta'w
!        KLVPVVEL  : level pointers for vertical velocity omega
!        KLVPEPTH  : level pointers for Equivalent potential temperature
!        KLVPABSV  : level pointers for Absolute Vorticity
!        KLVPSTDF  : level pointers for Stretching Deformation
!        KLVPSHDF  : level pointers for Shearing Deformation
!        KLVPPOTV  : level pointers for Potential Vorticity
!        KLVPWEPV  : level pointers for Wet Potential Vorticity
!        KLVPPRES  : level pointers for Pressure
!        KLVPUA01  : level pointers for Upper air field nr 01
!        KLVPUA02  : level pointers for Upper air field nr 02
!        KLVPUA03  : level pointers for Upper air field nr 03
!        KLVPUA04  : level pointers for Upper air field nr 04
!        KLVPUA05  : level pointers for Upper air field nr 05
!        KLVPUA06  : level pointers for Upper air field nr 06
!        KLVPUA07  : level pointers for Upper air field nr 07
!        KLVPUA08  : level pointers for Upper air field nr 08
!        KLVPUA09  : level pointers for Upper air field nr 09
!        KLVPUA10  : level pointers for Upper air field nr 10
!        KLVPUA11  : level pointers for Upper air field nr 11
!        KLVPUA12  : level pointers for Upper air field nr 12
!        KLVPUA13  : level pointers for Upper air field nr 13
!        KLVPUA14  : level pointers for Upper air field nr 14
!        KLVPUA15  : level pointers for Upper air field nr 15
!        KLVPUA16  : level pointers for Upper air field nr 16
!        KLVPPDEP  : level pointers for n.-h. pressure depart
!        KLVPVDIV  : level pointers for vertical divergence  
!        KLVPWVEL  : level pointers for true vertical velocity w
!        PXLEV     : values of the post-processing levels
!        KOPLEV    : maximum number of post-processing levels
!        KFPVT0    : Number of auxilary fields for vertical post-processing
!        CDFMT    : post-processing format
!               OUTPUT :
!               ------
!        PGPP      : array containing the pp field to be fitted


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
!                   fields in PV levels except wind component and Psi/Khi)
!        Modified : 95-03-01 by M.Hamrud (F90 re-write)
!        Modified : MARCH 1997 by K. YESSAD (parallelisation).
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-08-27  Adiabatic pp.
!    R. El Khatib : 99-04-01 PEVT0
!    D.Dent       : 99-05-06  Support for log surface pressure
!    R. El Khatib : 99-08-25 Bugfix on surface temperatures 
!       D. Dent   : 00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFLDAUX
INTEGER_M :: KFLDSPP
INTEGER_M :: KFPCLI
INTEGER_M :: KFPLEV
INTEGER_M :: KFPVT0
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
INTEGER_M :: KST
INTEGER_M :: KSTGLO

!     DUMMY LOGICAL SCALARS
LOGICAL LDFIT2
LOGICAL LDFIT3
LOGICAL LDFOL
LOGICAL LDGM
LOGICAL LDLNSP
LOGICAL LDMSLP
LOGICAL LDORO
LOGICAL LDQ
LOGICAL LDSNOWI
LOGICAL LDSNOWO
LOGICAL LDSP
LOGICAL LDSU1
LOGICAL LDSU2
LOGICAL LDSU3
LOGICAL LDSU4
LOGICAL LDSU5
LOGICAL LDUVTPK
LOGICAL LDUVTVD
LOGICAL LDWWS

!     DUMMY REAL SCALARS
REAL_B :: PBL




!     ==== CONTROL VARIABLES ===

!     LLUAPP  : .TRUE. if any actual post-processing is requested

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

LOGICAL LLSCVA(NFPASS), LLDUSV(NFPASS)
INTEGER_M :: ISVPP(NFPASS)
CHARACTER*1 CDCONF,CDFMT*5
REAL_B :: PXLEV(KOPLEV)
INTEGER_M :: KLEVSCVA(NFPASS), ILEVDUSV(NFPASS)
INTEGER_M :: KLVPUMOM(KLEVUMOM), KLVPTEMP(KLEVTEMP), KLVPGEOP(KLEVGEOP)
INTEGER_M :: KLVPMG  (KLEVMG  )
INTEGER_M :: KLVPWIND(KLEVWIND), KLVPSHUM(KLEVSHUM), KLVPRHUM(KLEVRHUM)
INTEGER_M :: KLVPLWAT(KLEVLWAT), KLVPSNOW(KLEVSNOW), KLVPCLFR(KLEVCLFR)
INTEGER_M :: KLVPDIVE(KLEVDIVE), KLVPPSI (KLEVPSI ), KLVPTETA(KLEVTETA)
INTEGER_M :: KLVPVORT(KLEVVORT), KLVPKHI (KLEVKHI ), KLVPPRES(KLEVPRES)
INTEGER_M :: KLVPTHPW(KLEVTHPW), KLVPVVEL(KLEVVVEL), KLVPEPTH(KLEVEPTH)
INTEGER_M :: KLVPABSV(KLEVABSV), KLVPSTDF(KLEVSTDF), KLVPSHDF(KLEVSHDF)
INTEGER_M :: KLVPPOTV(KLEVPOTV), KLVPWEPV(KLEVWEPV), KLVPVMOM(KLEVVMOM)
INTEGER_M :: KLVPUA01(KLEVUA01), KLVPUA02(KLEVUA02), KLVPUA03(KLEVUA03)
INTEGER_M :: KLVPUA04(KLEVUA04), KLVPUA05(KLEVUA05), KLVPUA06(KLEVUA06)
INTEGER_M :: KLVPUA07(KLEVUA07), KLVPUA08(KLEVUA08), KLVPUA09(KLEVUA09)
INTEGER_M :: KLVPUA10(KLEVUA10), KLVPUA11(KLEVUA11), KLVPUA12(KLEVUA12)
INTEGER_M :: KLVPUA13(KLEVUA13), KLVPUA14(KLEVUA14), KLVPUA15(KLEVUA15)
INTEGER_M :: KLVPUA16(KLEVUA16), KLVPO3MX(KLEVO3MX)
INTEGER_M :: KLVPSCVA(NFPXLEV,NFPASS), ILVPDUSV(NFPXLEV,NFPASS)
INTEGER_M :: KLVPPDEP(KLEVPDEP), KLVPVDIV(KLEVVDIV), KLVPWVEL(KLEVWVEL)
REAL_B :: PVALH(0:KFPLEV), PVBH(0:KFPLEV)


!     ==== MODEL FIELDS ===

REAL_B :: PUT0  (NPROMA,NFLEVG), PUT0L (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG), PVT0L (NPROMA,NFLEVG)
REAL_B :: PVIDT0(NPROMA,NFLEVG), PVORT0(NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG), PQT0(NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG), PIT0(NPROMA,NFLEVG)
REAL_B :: PTT0L (NPROMA,NFLEVG), PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0L (NPROMA,NFLEVG), PQT0M(NPROMA,NFLEVG)
REAL_B :: PLT0L (NPROMA,NFLEVG), PLT0M(NPROMA,NFLEVG)
REAL_B :: PIT0L (NPROMA,NFLEVG), PIT0M(NPROMA,NFLEVG)
REAL_B :: PSPD0 (NPROMA,NFLEVG), PSVD0(NPROMA,NFLEVG)
REAL_B :: PAT0  (NPROMA,NFLEVG), PO3T0(NPROMA,NFLEVG) 
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS)

REAL_B :: PSPT0(NPROMA), PSPT0L(NPROMA), PSPT0M(NPROMA)
REAL_B :: PEVT0(NPROMA)

REAL_B :: POROG(NPROMA), PRCORI(NPROMA), PGM   (NPROMA)
REAL_B :: POROGL(NPROMA),POROGM(NPROMA)

!     External orography and surface temperature for post-processing :
REAL_B ::    ZXTSURF(NPROMA), ZXTCORR(NPROMA)
REAL_B ::    ZIOROG(NPROMA), ZITSURF(NPROMA)
REAL_B ::    ZGPP(NPROMA,NGP)

!    Warning: if LSPRT is .TRUE., then PTT0L and PTT0M contain the
!             gradients of 'TV' rather than those of T


!     ==== POST-PROCESSED FIELDS ===

REAL_B ::     PGPP(NPROMA,KFLDSPP)
REAL_B ::     ZFP (NPROMA,KFLDSPP+NFPAUXB)

!     ==== WORKING ARRAYS ===

REAL_B ::    ZSURF(NPROMA), ZPP(NPROMA)
REAL_B ::    ZSVPP(NPROMA,NFPXLEV,NFPASS)
INTEGER_M :: ILVPDUMM(NFPXLEV)
REAL_B,ALLOCATABLE :: ZIPH(:,:), ZIPF(:,:), ZTSEA(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABSB, IABSV, IAPP, IO3PP, IASCAFP, IAUX, IAUX3FP,&
             &IAVECFP, IBSCAFP, IBVECFP, IDIV, IDIVB, IEPTH, &
             &IEXTPTR, IFLDGT0, IFLDGT1, IFLDPDG, IFLDYN, &
             &IFOL, IGEOP, IGM, IGT03FP, IHRL, IKHI, IKHIB, &
             &ILED, ILEI, ILEVDUMM, IMSLP, IORO, IP, IPDEP, &
             &IPOTV, IPRES, IPROMA, IPSI, IPSIB, IQPP, &
             &ISHDF, ISP, ISPAFP, ISPBFP, ISPDFP, ISPE, &
             &ISPP, ISTDF, ISU01, ISU02, ISU03, ISU04, &
             &ISU05, ISVPP0, ITETA, ITHPW, ITPP, IUA01, &
             &IUA02, IUA03, IUA04, IUA05, IUA06, IUA07, &
             &IUA08, IUA09, IUA10, IUA11, IUA12, IUA13, &
             &IUA14, IUA15, IUA16, IUPP, IVBB, IVDIV, IVOR, &
             &IVORB, IVVEL, IWEPV, IWIND, IWPP, IWVEL, &
             &IMG  ,&
             &IWWS,  ILNSP, JFLD, JGL, JL, JLEV, JROF, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABSV, LLCLFR, LLO3, LLDER, LLDIM, LLDIVE, &
           &LLDUMM, LLEPTH, LLGEOP,  LLKHI, LLLABS, &
           &LLLDIV, LLLSCVA, LLLVOR, LLLWAT, LLPDEP, &
           &LLPOTV, LLPRES, LLPSI, LLRHUM, LLSHDF, LLSHUM, &
           &LLSNOW, LLSTDF, LLTEMP, LLTETA, LLTHPW, LLUA01, &
           &LLUA02, LLUA03, LLUA04, LLUA05, LLUA06, LLUA07, &
           &LLUA08, LLUA09, LLUA10, LLUA11, LLUA12, LLUA13, &
           &LLUA14, LLUA15, LLUA16, LLUAPP, LLUMOM, LLUVDZ, &
           &LLVDIV, LLVMOM, LLVORT, LLVVEL, LLWEPV, LLWIND, &
           &LLWRIT, LLWVEL, LLMG

!     LOCAL REAL SCALARS
REAL_B :: ZDTDZSG, ZMDTDZSG


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------


!        1.2   INTERFACE TO SURFACE VARIABLES ARRAY

IEXTPTR=1
IF( CDCONF == 'H'.OR.CDCONF == 'S'.OR.( NVEXTR > 0.AND.NCEXTR > 0 ) ) THEN

  ZDTDZSG=RDTDZ1/RG
  ZMDTDZSG=-ZDTDZSG
  CALL SC2RDG(GPPBUF,KPCT,KSTGLO,KST,KEND,ZGPP)

  IF (LFPART2) THEN
    ZIOROG(KST:KEND)=ZGPP(KST:KEND,MVARSF-1+NVSF)
  ELSE
    ZIOROG(KST:KEND)=POROG(KST:KEND)
  ENDIF

! not used for LECMWF:  ZITSURF substituted by T1(NFLEV-1)
!                       ZXTSURF not used (only one T profile )
  IF (LMPHYS.OR.LEPHYS) THEN
    ZXTSURF(KST:KEND)=ZGPP(KST:KEND,MTRENU0)
    IF (LFPART2) THEN
      ZITSURF(KST:KEND)=ZGPP(KST:KEND,MRESVR0-1+NVRS)
    ELSE
      ZITSURF(KST:KEND)=ZGPP(KST:KEND,MTRENU0)
    ENDIF
  ELSE
!         Compute surface temperatures :
    ALLOCATE(ZIPH(NPROMA,0:NFLEVG))
    ALLOCATE(ZIPF(NPROMA,NFLEVG))
    ALLOCATE(ZTSEA(NPROMA))
    ZIPH(KST:KEND,NFLEVG)=PSPT0(KST:KEND)
    CALL GPPRE(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZIPH,ZIPF)
    CALL CTSTAR(NPROMA,KST,KEND,PTT0(1,NFLEVG-1),&
     &ZIPH(1,NFLEVG),ZIPF(1,NFLEVG-1),ZIOROG,ZITSURF,ZTSEA)
    DO JGL=KST,KEND
      ZXTSURF(JGL)=ZTSEA(JGL)+(RDTDZ1/RG)*POROG(JGL)
    ENDDO
    DEALLOCATE(ZIPH)
    DEALLOCATE(ZIPF)
    DEALLOCATE(ZTSEA)
  ENDIF

  DO JROF=KST,KEND
    ZXTCORR(JROF)=ZITSURF(JROF)+ZDTDZSG*(POROG(JROF)-ZIOROG(JROF))
  ENDDO

  IF ( NVEXTR > 0.AND.NCEXTR > 0 ) THEN
    IEXTPTR=MVEXTRA
  ENDIF

ENDIF



!*       2.    FIND 3D FIELDS TO BE POST-PROCESS AND COMPUTE ADRESSES
!              ------------------------------------------------------

LLDIM=.FALSE.
LLUVDZ=LDUVTVD.AND.LDFIT3
IF ((CDCONF == 'V').AND.(CDFMT /= 'MODEL')) THEN
  LLDER=.TRUE.
ELSE
  LLDER=.FALSE.
ENDIF
ISPE=1
IAUX=KFLDSPP+1
IPROMA=1
CALL CPVPOSPR(LLDIM,ISPE,IAUX,IPROMA,LDFIT2,LDFIT3,LLUVDZ,&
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
              &LLMG  ,&
              &IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IO3PP,IGEOP,&
              &IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,&
              &IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,&
              &IABSB,ISTDF,ISHDF,IPOTV,IWEPV,IMSLP,IORO ,IGM  ,&
              &IMG  ,&
              &ISP  ,ILNSP,IFOL ,IPRES,IUA01,IUA02,IUA03,IUA04,&
              &IUA05,IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,&
              &IUA13,IUA14,IUA15,IUA16,IPDEP,IVDIV,IWVEL,&
              &ISU01,ISU02,ISU03,ISU04,ISU05,IWWS ,&
              &IFLDGT1,IFLDPDG,ISPAFP,ISPDFP,ISPBFP,IFLDGT0,IFLDYN,&
              &IAVECFP,IBVECFP,IASCAFP,IBSCAFP,ILEI,ILED,&
              &IAUX3FP,IGT03FP,LLDER)

DO JVAR=NFPASS,1,-1
  IF (LLSCVA(JVAR)) THEN
    ISVPP0=ISVPP(JVAR)
  ENDIF
ENDDO

LLLDIV=LLDIVE.AND.(.NOT.LDUVTVD.OR..NOT.LDFIT3)
LLLVOR=LLVORT.AND.(.NOT.LDUVTVD.OR..NOT.LDFIT3)
LLLABS=LLABSV.AND.(.NOT.LDUVTVD.OR..NOT.LDFIT3)
LLLSCVA=.FALSE.
DO JVAR=1,NFPASS
  IF (LLSCVA(JVAR)) THEN
    LLLSCVA=.TRUE.
  ENDIF
ENDDO

LLUAPP=LLUMOM.OR.LLTEMP.OR.LLLWAT.OR.LLSNOW.OR.LLCLFR.OR.LLO3.OR.LLGEOP &
   &.OR.LLWIND.OR.LLSHUM.OR.LLRHUM.OR.LLLVOR.OR.LLLDIV.OR.LLTETA &
   &.OR.LLTHPW.OR.LLVVEL.OR.LLEPTH.OR.LLLABS.OR.LLSTDF.OR.LLSHDF &
   &.OR.LLPOTV.OR.LLWEPV.OR.LLVMOM.OR.LLPRES.OR.LLUA01.OR.LLUA02 &
   &.OR.LLUA03.OR.LLUA04.OR.LLUA05.OR.LLUA06.OR.LLUA07.OR.LLUA08 &
   &.OR.LLUA09.OR.LLUA10.OR.LLUA11.OR.LLUA12.OR.LLUA13.OR.LLUA14 &
   &.OR.LLUA15.OR.LLUA16.OR.LLPDEP.OR.LLVDIV.OR.LLWVEL.OR.LLLSCVA &
   &.OR.LDSU1.OR.LDSU2.OR.LDSU3.OR.LDSU4.OR.LDSU5.OR.LDSP &
   &.OR.LDMSLP.OR.LDFOL .OR.LDWWS .OR.LDLNSP .OR. LLMG



!*       4.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

LLDUMM=.FALSE.
ILEVDUMM=0
ILVPDUMM=1
DO JVAR=1,NFPASS
  LLDUSV(JVAR)=.FALSE.
  ILEVDUSV(JVAR)=0
ENDDO

!*       4.1   BASIC VARIABLES

IF (LLUAPP) THEN
  CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
   &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
   &LDSP  ,LDLNSP,LDMSLP,LDFOL, LDSU1 ,&
   &LDSU2 ,LDSU3 ,LDSU4 ,LDSU5 ,&
   &LDWWS ,&
   &LLUMOM,LLTEMP,LLGEOP,LLVVEL,LLSHUM,LLRHUM,&
   &LLSCVA,LLLWAT,LLSNOW,LLCLFR,LLO3  ,LLTHPW,LLTETA,&
   &LLEPTH,LLSTDF,LLSHDF,LLPOTV,LLWEPV,LLPRES,&
   &LLUA01,LLUA02,LLUA03,LLUA04,LLUA05,LLUA06,&
   &LLUA07,LLUA08,LLUA09,LLUA10,LLUA11,LLUA12,&
   &LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,LLVDIV,&
   &LLWVEL,LLLDIV,LLLVOR,LLWIND,&
   &LLMG  ,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &KLEVUMOM,KLEVTEMP,KLEVGEOP,KLEVVVEL,KLEVSHUM,KLEVRHUM,&
   &KLEVSCVA,KLEVLWAT,KLEVSNOW,KLEVCLFR,KLEVO3MX,KLEVTHPW,KLEVTETA,&
   &KLEVEPTH,KLEVSTDF,KLEVSHDF,KLEVPOTV,KLEVWEPV,KLEVPRES,&
   &KLEVUA01,KLEVUA02,KLEVUA03,KLEVUA04,KLEVUA05,KLEVUA06,&
   &KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,KLEVUA11,KLEVUA12,&
   &KLEVUA13,KLEVUA14,KLEVUA15,KLEVUA16,KLEVPDEP,KLEVVDIV,&
   &KLEVWVEL,KLEVDIVE,KLEVVORT,KLEVWIND,&
   &KLEVMG  ,&
   &KLVPUMOM,KLVPTEMP,KLVPGEOP,KLVPVVEL,KLVPSHUM,KLVPRHUM,&
   &KLVPSCVA,KLVPLWAT,KLVPSNOW,KLVPCLFR,KLVPO3MX,KLVPTHPW,KLVPTETA,&
   &KLVPEPTH,KLVPSTDF,KLVPSHDF,KLVPPOTV,KLVPWEPV,KLVPPRES,&
   &KLVPUA01,KLVPUA02,KLVPUA03,KLVPUA04,KLVPUA05,KLVPUA06,&
   &KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,KLVPUA11,KLVPUA12,&
   &KLVPUA13,KLVPUA14,KLVPUA15,KLVPUA16,KLVPPDEP,KLVPVDIV,&
   &KLVPWVEL,KLVPDIVE,KLVPVORT,KLVPWIND,&
   &KLVPMG  ,&
   &ZFP(1,ISP  ),ZFP(1,ILNSP),ZFP(1,IMSLP),ZFP(1,IFOL ),&
   &ZFP(1,ISU01),ZFP(1,ISU02),ZFP(1,ISU03),ZFP(1,ISU04),&
   &ZFP(1,ISU05),ZFP(1,IWWS ),&
   &ZFP(1,IUPP ),ZFP(1,IVBB ),ZFP(1,ITPP ),ZFP(1,IGEOP),&
   &ZFP(1,IVVEL),ZFP(1,IQPP ),ZFP(1,IHRL ),ZSVPP       ,&
   &ZFP(1,IWPP ),ZFP(1,ISPP ),ZFP(1,IAPP ),ZFP(1,IO3PP),ZFP(1,ITHPW),&
   &ZFP(1,ITETA),ZFP(1,IEPTH),ZFP(1,ISTDF),ZFP(1,ISHDF),&
   &ZFP(1,IPOTV),ZFP(1,IWEPV),ZFP(1,IPRES),ZFP(1,IUA01),&
   &ZFP(1,IUA02),ZFP(1,IUA03),ZFP(1,IUA04),ZFP(1,IUA05),&
   &ZFP(1,IUA06),ZFP(1,IUA07),ZFP(1,IUA08),ZFP(1,IUA09),&
   &ZFP(1,IUA10),ZFP(1,IUA11),ZFP(1,IUA12),ZFP(1,IUA13),&
   &ZFP(1,IUA14),ZFP(1,IUA15),ZFP(1,IUA16),ZFP(1,IPDEP),&
   &ZFP(1,IVDIV),ZFP(1,IWVEL),ZFP(1,IDIV ),ZFP(1,IVOR ),&
   &ZFP(1,IWIND),&
   &ZFP(1,IMG),&
   &ZGPP(1,IEXTPTR))

  IP=0
  DO JVAR=1,NFPASS
    IF (LLSCVA(JVAR)) THEN
      DO JLEV=1,KLEVSCVA(JVAR)
        IP=IP+1
        DO JL=KST,KEND
          ZFP(JL,ISVPP0-1+IP)=ZSVPP(JL,JLEV,JVAR)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDIF

!*       4.2   DIVERGENCE

IF (LDUVTVD.AND.LLDIVE.AND.LDFIT3) THEN
  CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
   &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,&
   &LLDIVE,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &KLEVDIVE,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,&
   &KLVPDIVE,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,&
   &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
   &ZSURF,&
   &ZFP(1,IDIV ),ZFP(1,IVORB),ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,&
   &ZPP         ,&
   &ZGPP(1,IEXTPTR))
ENDIF

!*       4.3   VORTICITY

IF (LDUVTVD.AND.LLVORT.AND.LDFIT3) THEN
  CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
   &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLVORT,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &KLEVVORT,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,&
   &KLVPVORT,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,&
   &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
   &ZFP(1,IVOR ),ZFP(1,IDIVB),ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,&
   &ZPP         ,&
   &ZGPP(1,IEXTPTR))
ENDIF

!*       4.4   ABSOLUTE VORTICITY

IF (LDUVTVD.AND.LLABSV.AND.LDFIT3) THEN
  CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
   &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLABSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
   &KLEVABSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,&
   &KLVPABSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,&
   &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
   &ZFP(1,IABSV),ZFP(1,IABSB),ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,&
   &ZPP         ,&
   &ZGPP(1,IEXTPTR))
ELSEIF (LLLABS) THEN
!        Compute post-processed vorticity ; coriolis will be added
!        just before the horizontal post-processing
  CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
   &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
   &LLDUMM,LLLABS,LLDUMM,&
   &LLDUMM,&
   &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
   &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
   &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
   &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM, &
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
   &ILEVDUMM,ILEVDUMM,ILEVDUMM,KLEVABSV,ILEVDUMM,&
   &ILEVDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
   &ILVPDUMM,ILVPDUMM,ILVPDUMM,KLVPABSV,ILVPDUMM,&
   &ILVPDUMM,&
   &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
   &ZFP         ,ZFP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
   &ZFP(1,IABSV),ZPP         ,&
   &ZPP         ,&
   &ZGPP(1,IEXTPTR))
ENDIF

!*       4.5   STREAM FUNCTION AND VELOCITY POTENTIAL

IF ((LLPSI.OR.LLKHI).AND.LDFIT3) THEN
  IF (LDUVTPK) THEN
    CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
     &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLPSI ,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,&
     &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
     &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
     &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
     &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
     &KLEVPSI ,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,&
     &KLVPPSI ,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,&
     &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
     &ZFP(1,IKHIB),ZFP(1,IPSI ),ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,&
     &ZPP         ,&
     &ZGPP(1,IEXTPTR))
  ELSE
    CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,NFPXLEV,PBL,LDQ,LDSNOWI,&
     &LDSNOWO,PVALH,PVBH,KFPLEV,ZIOROG,ZITSURF,ZXTSURF,ZXTCORR,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUSV,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,LLDUMM,&
     &LLPSI ,LLKHI ,LLDUMM,&
     &LLDUMM,&
     &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
     &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
     &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
     &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUSV,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,ILEVDUMM,&
     &ILEVDUMM,ILEVDUMM,KLEVPSI ,KLEVKHI ,ILEVDUMM,&
     &ILEVDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUSV,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,ILVPDUMM,&
     &ILVPDUMM,ILVPDUMM,KLVPPSI ,KLVPKHI ,ILVPDUMM,&
     &ILVPDUMM,&
     &ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,ZSURF,&
     &ZFP         ,ZFP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZSVPP       ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZPP         ,&
     &ZPP         ,ZPP         ,ZPP         ,ZFP(1,IPSI) ,&
     &ZFP(1,IKHI) ,ZPP         ,&
     &ZPP         ,&
     &ZGPP(1,IEXTPTR))
  ENDIF
ELSEIF((LLPSI.OR.LLKHI).AND..NOT.LDFIT3) THEN
  CALL ABOR1(' VPOS : NO POSSIBLE COMPUTATION OF (PSI,KHI) WITHOUT FIT')
ENDIF

!*       4.6   IN-CORE 2D FIELDS


IF (LDORO) THEN
  DO JROF=KST,KEND
    ZFP(JROF,IORO)=POROG(JROF)
  ENDDO
ENDIF

IF (LDGM ) THEN
  DO JROF=KST,KEND
    ZFP(JROF,IGM)=PGM(JROF)
  ENDDO
ENDIF

!*       6.    WRITE OUT FIELDS INTO BUFFERS/WORKFILES
!              ---------------------------------------

IF (KFLDAUX > 0) THEN
  DO JFLD=KFLDSPP+KFLDAUX+1,KFLDSPP+NFPAUXB
    DO JL=KST,KEND
      ZFP(JL,JFLD)=_ZERO_
    ENDDO
  ENDDO
  LLWRIT = .TRUE.
  CALL SC2WRG (GAUXBUF,KPCT,KSTGLO,KST,KEND,&
                 & ZFP(:,KFLDSPP+1:KFLDSPP+NFPAUXB))
ENDIF
IF (KFLDSPP > 0) THEN
  DO JFLD=1, KFLDSPP
    DO JL=KST,KEND
      PGPP(JL,JFLD)=ZFP(JL,JFLD)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE VPOS
