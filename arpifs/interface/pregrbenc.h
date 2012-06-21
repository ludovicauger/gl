SUBROUTINE PREGRBENC(KGRIBCD,KLEV,CDREPR,CDLTYPE,&
& KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
& PDATA,LDFPOSRES,KSMAX,KPTS)

!**** *PREGRBENC*  - Modify GRIB headers

!     Purpose.  To modify the GRIB headers before calling GRIBEX.
!     --------


!**   Interface.
!     ----------
!        *CALL* *PREGRBENC(...)

!        Explicit arguments :   KGRIBCD - GRIB code             (input)
!        --------------------   KLEV    - level                 (input)
!                               CDREPR  - representation type   (input)
!                               CDLTYPE - level type            (input)
!                               PDATA   - data (spectral only)  (input)
!                               LDFPOSRES - Full-Pos output res.(input)
!                               KSMAX   - spectral truncation   (input)
!                               KPTS    - number of grid points (input)

!        Implicit arguments :  Common YOMGRB
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   FITSPEC - estimation of P for spectral data
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*


!     Modifications.
!     --------------
!       Original : 93-10-18
!       Modified : 95-01-25 M.Hamrud (packing factors for clouds etc.)
!       Modified : 95-10-03 N. Wedi ( new sections MSEC etc. )
!       Modified : 98-10-31 D.Dent  ( MSTEPLPP changed to NSTEPLPP)
! temporary version valid only for one subdomain 
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of a commented part adding some polar values.
!       Modified : 02-04-03 Y. Tremolet: Added arguments for resolution
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CFCLASS  ,CTYPE    ,NCONF    ,LOBSC1   ,NSTEPINI,LFPOS
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NSPEC2G,NFLEVG,NSMAX,NDGLG
USE YOMDPHY  , ONLY : NCSS
USE YOMPHYDS , ONLY : NSOILBGB
USE YOMDYN   , ONLY : TSTEP
USE YOESOIL  , ONLY : RDAT     ,RDAW
USE YOMFPC   , ONLY : CFPFMT
USE YOMGRB   , ONLY : MSEC0,  MSEC1,    MSEC3,  MSEC4    ,&
            &NSTEPLPP ,MSEC2GG  ,MSEC2SPP, MSEC2SPM,&
            &NSEC0,  NSEC1,    NSEC3,  NSEC4, &
            &NSEC2GG  ,NSEC2SPP, NSEC2SPM, & 
            &NLOCGRB  ,NTOTENS  ,MSMAXNP  ,NBITSSH  ,NGRBZ    ,&
            &NGRBLNSP ,NGRBMX2T ,NGRBMN2T ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRB10FG  ,NSMAXNP
USE YOMVAR   , ONLY : NUPTRA, MUPTRA, NSIM4D, LTWGRA, LTWINC, LTWBGV, LTWCGL
USE YOMSKF   , ONLY : LTWSKFY, LTWSKFZ
USE YOMFPD   , ONLY : NLAT
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,NFPLEV
USE YOMGEM   , ONLY : NLOENG
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

!     DUMMY ARGUMENTS
INTEGER_M,INTENT(IN) :: KGRIBCD
INTEGER_M,INTENT(IN) :: KLEV
CHARACTER,INTENT(IN) ::  CDLTYPE*(*) ,CDREPR*(*)
INTEGER_M,INTENT(OUT) :: KSEC0(:),KSEC1(:),KSEC2(:),KSEC3(:),KSEC4(:)
REAL_B,INTENT(IN),OPTIONAL :: PDATA(:)
LOGICAL,INTENT(IN),OPTIONAL :: LDFPOSRES
INTEGER_M,INTENT(IN),OPTIONAL :: KSMAX, KPTS

END SUBROUTINE PREGRBENC
