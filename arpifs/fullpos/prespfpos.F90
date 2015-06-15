SUBROUTINE PRESPFPOS(YDGFL,YDGFL5,YDSPEC)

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
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB) :: ZSPEC(YRDIM%NSPEC2,YRDIMV%NFLEVL*YRDIMF%NS3D+YRDIMF%NS2D)


INTEGER(KIND=JPIM) :: IFLD, JF, JLEV, JS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pkspeca.intfb.h"
#include "spaconvert.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRESPFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YRDIMV%NFLEVL, &
 & NBSETSP=>YRMP%NBSETSP)
!      -----------------------------------------------------------

!*       1.    VARIOUS INITIALIZATION
!              ----------------------

!   Convert spectral field before packing
    CALL SPACONVERT(YDGFL,YDGFL5,.TRUE.,YDSPEC)

!   Packing
    IFLD=0
    DO JF=1,NS3D
      DO JLEV=1,NFLEVL
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          ZSPEC(JS,IFLD)=YDSPEC%SP3D(JLEV,JS,JF)
        ENDDO
      ENDDO
    ENDDO
    IF (MYSETV==NBSETSP) THEN
      DO JF=1,NS2D
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          ZSPEC(JS,IFLD)=YDSPEC%SP2D(JS,JF)
        ENDDO
      ENDDO
    ENDIF

    CALL PKSPECA(ZSPEC,IFLD)

    IFLD=0
    DO JF=1,NS3D
      DO JLEV=1,NFLEVL
        IFLD=IFLD+1
        DO JS=1,NSPEC2
          YDSPEC%SP3D(JLEV,JS,JF)=ZSPEC(JS,IFLD)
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
          YDSPEC%SP2D(JS,JF)=ZSPEC(JS,IFLD)
        ENDDO
      ENDDO
    ENDIF

!   Revert conversion of spectral fields
    CALL SPACONVERT(YDGFL,YDGFL5,.FALSE.,YDSPEC)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PRESPFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE PRESPFPOS
