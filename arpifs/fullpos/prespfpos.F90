SUBROUTINE PRESPFPOS

!**** *PRESPFPOS*  - Prepare before dynamic post-processing

!     Purpose.
!     --------
!        To pack the data before post-processing
!         - pack spectral arrays
!         - pack gridpoint upperair fields
!         - pack Ts
!         Remark : saving and recovering the whole surface field buffer
!         just to handle with Ts is a heavy but easy way to do things ... 

!**   Interface.
!     ----------
!        *CALL* *PRESPFPOS

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    
!        SPACONVERT - convert model fields spectral array into file fields
!                     spectral arrays and reverse
!        PKSURFA  - pack gridpoint arrays/workfile - Arpege
!        PKSPECA  - pack spectral arrays/workfile - Arpege

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-01-28 from STEPO
!     R. El Khatib : 01-03-16 Control with NGRSP for aladin
!     R. El Khatib 02-03-19 lagged Fourier diffusion before packing
!     R. El Khatib : 01-08-07 Pruning options
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K.Yessad (Dec 2003): cleaning in horizontal diffusion.
!     R. El Khatib : 04-12-08 remove broken backup of upper-air gp fields
!     R. El Khatib  25-Apr-2005 SPA* not saved if 1st part 927 (Only 1 scan)
!        M.Hamrud      01-Jul-2006  Revised surface fields
!      R. El Khatib 22-Mar-2012 Fix uninitialized variables
!      R. El Khatib 16-Jul-2012 Fullpos move away from STEPO.
!      R. El Khatib 31-Jul-2012 Split into PREDYNFPOS + PRESPFPOS
!      R. El Khatib 03-Jun-2014 Remve gstats
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPA2     ,SPA3
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NS2D     ,NS3D
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP
USE SURFACE_FIELDS_MIX  , ONLY : YSP_RRD  ,SP_RR

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPEC(YRDIM%NSPEC2,YRDIMV%NFLEVL*NS3D+NS2D)

INTEGER(KIND=JPIM) :: IFLD, JF, JLEV, JS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pksurfa.intfb.h"
#include "pkspeca.intfb.h"
#include "spaconvert.intfb.h"

!      -----------------------------------------------------------

ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NBSETSP=>YRMP%NBSETSP)
IF (LHOOK) CALL DR_HOOK('PRESPFPOS',0,ZHOOK_HANDLE)

!      -----------------------------------------------------------

!*       1.    VARIOUS INITIALIZATION
!              ----------------------


!   Convert spectral field before packing
    CALL SPACONVERT(.TRUE.)
!   Packing
    IFLD=0
    DO JF=1,NS3D
      DO JLEV=1,NFLEVL
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          ZSPEC(JS,IFLD)=SPA3(JLEV,JS,JF)
        ENDDO
      ENDDO
    ENDDO
    IF (MYSETV==NBSETSP) THEN
      DO JF=1,NS2D
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          ZSPEC(JS,IFLD)=SPA2(JS,JF)
        ENDDO
      ENDDO
    ENDIF
      CALL PKSPECA(ZSPEC,IFLD)
    IFLD=0
    DO JF=1,NS3D
      DO JLEV=1,NFLEVL
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          SPA3(JLEV,JS,JF)=ZSPEC(JS,IFLD)
        ENDDO
      ENDDO
    ENDDO
!   Here below : orography is packed as the others. This is not safe, 
!   but it is correct since orography is not used in spectral space
!   in the post-processing and SUOROG is not called.
    IF (MYSETV==NBSETSP) THEN
      DO JF=1,NS2D
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          SPA2(JS,JF)=ZSPEC(JS,IFLD)
        ENDDO
      ENDDO
    ENDIF
!   Revert conversion of spectral fields
    CALL SPACONVERT(.FALSE.)
    IF (YSP_RRD%NUMFLDS > 0) THEN
      CALL PKSURFA(KN=YSP_RRD%NUMFLDS,P2=SP_RR)
    ENDIF


IF (LHOOK) CALL DR_HOOK('PRESPFPOS',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE PRESPFPOS
