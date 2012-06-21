SUBROUTINE SUSPECA(KFILE,LDATA,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,PSPOR,PSPSPD,& 
 & PSPSVD,PSPVDAUX,PSPUB,PSPVB,LDINOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2G  ,NSPEC2   ,&
          & NSEFRE   ,NF3D
USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
USE YOMCT0   , ONLY : N3DINI   ,NPROC    ,LNHDYN   ,LELAM    ,NPRTRV   ,&
           &NPRTRW   ,LFPART2
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTRIN   ,NPTRLL   ,NBSETLEV ,&
           &NBSETSP  ,MYSETW
USE YOMMPG   , ONLY : NPOSSP
USE YOMFA    , ONLY : YFAOROG  ,YFAQ     ,YFAL     ,YFAI     ,YFAO3    , &
          & YFACLF   ,YFAPSI   ,YFAKHI   ,YFAT     ,YFAPD    ,YFAVD    , &
          & YFASP    ,YFAUGEO  ,YFAVGEO
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

#ifdef DOC

!**** *SUSPECA*  - Initialize the spectral fields from FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Initialize the spectral fields of the model from ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *SUSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read  (I)
!        LDATA : .TRUE. if data is returned from file                (O)
!        PSPVOR etc. - spectral fields                               (O)
!        LDINOR - switch for initializing the orography              (I)

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        see calls below.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!      Original     : 99-04-23 (replacement of suspecasm/dm)
!      R. El Khatib : 00-02-17 Prints for blending
!      M. SZCZECH   : 00-04-18 spectral thermodynamic ozon.
!      M. SZCZECH   : 00-10-04 additional test for ozon 
!      R. El Khatib : 00-08-18 derived type
!      J. Masek     : 01-06-25 rescaling of new NH variables
!      R. El Khatib : 01-05-10 Harmonization with wrspeca ; remove blending (dead)
!      R. El Khatib : 01-08-07 Pruning options
!      C. Fischer   : 02-03-08 Removed test on n3dini when calling gnhpdvdconv
!      P. Smolikova : 02-09-30 rescaling of d4 if NH
!      K. YESSAD    : 02-11-14 some cleanings
!      R. El Khatib : 03-08-05 gfl
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KFILE
LOGICAL,   INTENT(IN)  :: LDINOR

LOGICAL,INTENT(OUT) :: LDATA
REAL_B, INTENT(OUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B, INTENT(OUT) :: PSPT  (:,:),PSPGFL  (:,:,:)
REAL_B, INTENT(OUT) :: PSPSPD(:,:),PSPSVD(:,:),PSPVDAUX(:,:)
REAL_B, INTENT(OUT) :: PSPSP (:),PSPOR(:)
REAL_B, INTENT(OUT) :: PSPUB (:),PSPVB(:)

END SUBROUTINE SUSPECA
