SUBROUTINE SUGRIDG(KFILE,KGP,PFIELD,PSPOR,LDINOR,LDSPOR,PBLH)

#include "tsmbkind.h"

USE YOEWCOU  , ONLY : LWCOU    ,LWCOU2W
USE YOMMSC   , ONLY : NINTLEN
USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVG   ,NSPEC2
USE YOMDPHY  , ONLY : NGPP     ,NVOC     ,NVSO     ,NVEG     ,&
            &NVSC     ,NVSG     ,NVRS     ,NVWV     ,NVXP     ,&
            &NVXP2    ,NCOC     ,NCSS     ,NCSV     ,NCSN     ,&
            &NCWV     ,NCXP     ,NVSF     ,NVCLIP
USE YOMCT0   , ONLY : LFPART2  ,NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMLUN   , ONLY : NULOUT   ,NINIGG
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NHTYP    ,&
            &NGPTOTG  ,NGPTOTMX ,NGPTOT
USE YOMPHYDS , ONLY : NOCEANGB ,NSOILBGB ,NVEGETGB ,NSNOWCGB ,&
            &NSNOWGGB ,NRESVRGB ,NWAVESGB ,NEXTRPGB ,NXTRP2GB ,&
            &NVARSFGB ,NVCLIPGB ,NFLDPTP
USE YOMGRB   , ONLY : NGRBZ    ,NGRBSTL1 ,NGRBBLH
USE YOMOP    , ONLY : CFNIGG   ,CFNPL    ,CFNGGG
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTRIN   ,NFLDIN   ,&
            &NINTYPE  ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

#ifdef DOC

!**** *SUGRIDG*  - Initialize the gridpoint fields from GRIB

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDG(....*

!        Explicit arguments : 
!        ------------------
!               KFILE   - indicator for which file is to be read
!                         KFILE = 0 the CFNIGG file is read
!                         KFILE = 1 the CFNGGG file is read
!                         KFILE = 2 the CFNRF  file is read
!                         KFILE = 5 the CFNPL file is read
!               KGP     - dimension for PFIELD
!               PFIELD  - array for fields
!               PSPOR   - spectral orography
!               LDINOR  - switch for initializing the orography
!               LDSPOR  - switch indicating whether spectral orography
!                         field has been read
!               PBLH    - boundary-layer height (optional)
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15  (from SUGRIDP and CPREP1)
!        R. El Khatib : 95-01-31 new option KFILE=5
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of obsolete arguments in 'CALL MODGRIN'.
!    R. El Khatib : 99-12-28 remove poles rows
!        Modified : 99-03-26 J. Teixeira (Surface tiling)
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 00-10-26 M.Fisher : added optional argument PBLH
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISRCHEQ



!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE
INTEGER_M :: KGP

!     DUMMY LOGICAL SCALARS
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PFIELD(:,:)
REAL_B :: PSPOR(:)
REAL_B, INTENT(OUT), OPTIONAL :: PBLH(NGPTOT)

END SUBROUTINE SUGRIDG
