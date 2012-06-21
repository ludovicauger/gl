SUBROUTINE SUSPECA(KFILE,LDATA,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,PSPO3,PSPUB,PSPVB,&
                  &LDINOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFPASS   ,NFLSUR   ,NSPEC2G  ,&
           &NSPEC2   ,LSPQ     ,LSPL     ,LSPI     ,LSPO3    ,&
           &NSEFRE   ,NS3D
USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
USE YOMCT0   , ONLY : N3DINI   ,NPROC    ,LNHDYN   ,LELAM    ,NPRTRV   ,&
           &NPRTRW   ,LFPART2
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTRIN   ,NPTRLL   ,NBSETLEV ,&
           &NBSETSP  ,MYSETW
USE YOMMPG   , ONLY : NPOSSP
USE YOMAFN   , ONLY : TFP_SP   ,TFP_FIS  ,TFP_T    ,TFP_Q    ,TFP_W    ,&
           &TFP_S    ,TFP_SCVA ,TFP_PSI  ,TFP_KHI  ,TFP_PD   ,TFP_VD   ,&
           &TFP_O3MX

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
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER_M, INTENT(IN)  :: KFILE
LOGICAL,   INTENT(IN)  :: LDINOR

! * OUTPUT:
LOGICAL,   INTENT(OUT) :: LDATA
REAL_B,    INTENT(OUT) :: PSPVOR(NFLSUR,NSPEC2),PSPDIV(NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPT  (NFLSUR,NSPEC2),PSPQ  (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPW  (NFLSUR,NSPEC2),PSPS  (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSPD(NFLSUR,NSPEC2),PSPSVD(NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPVDAUX(NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSV (NFLSUR,NSPEC2,NFPASS)
REAL_B,    INTENT(OUT) :: PSPO3 (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSP (NSPEC2),PSPOR(NSPEC2)
REAL_B,    INTENT(OUT) :: PSPUB (NFLSUR),PSPVB(NFLSUR)

END SUBROUTINE SUSPECA
