SUBROUTINE SPCHORAD(CDCONF,KSTA,KEND,PSPVOR,PSPDIV,PSPT,&
                    &PSPQ,PSPO3,PSPSV,PSPSP,PSPAUX,PSPTALLG)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRLL
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,&
            &NSMAX    ,NUMP     ,LSPQ    ,LSPO3
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,NPRTRV
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,&
            &RDIO3    ,&
            &RDISV    ,RDISP    ,RCORDIT  ,RDHU    ,&
            &TDT      ,LFREIN
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,&
            &RLAPDI   ,RLAPIN
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMNUD   , ONLY : LNUDG

#ifdef DOC
!     ------------------------------------------------------------------

!**** *SPCHORAD* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS - ADJOINT

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHORAD(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  
!                              KSTA    - First column processed
!                              KEND    - Last columns processed
!                              PSPVOR - Vorticity columns
!                              PSPDIV - Divergence columns
!                              PSPT   - Temperature columns
!                              PSPQ   - Humidity columns
!                              PSPO3  - Thermodynamical ozone columns
!                              PSPSV  - Passive Scalar columns
!                              PSPSP  - Surface Pressure
!                              PSPAUX - Auxiliary Fields
!                              PSPTALLG - Temperature for all levels


!     Method.
!     -------
!      SPCHORAD  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETW only,
!                and NFLEVL depends on MYSETV only

!     Externals.
!     ----------
!        MXTURHD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-12-12  Based on spcad.F and spcdm.F plus 
!                               modifications by J.Latour
!        M. Szczech 00-04-18: add horizontal diffusion on thermodynamic ozon

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)     :: KSTA,KEND

! * INPUT/OUTPUT and INPUT (cf. INPUT/OUTPUT in direct code)
REAL_B,INTENT(INOUT)     :: PSPVOR(:,:)
REAL_B,INTENT(INOUT)     :: PSPDIV(:,:)
REAL_B,INTENT(INOUT)     :: PSPT  (:,:)
REAL_B,INTENT(INOUT)     :: PSPQ  (:,:)
REAL_B,INTENT(INOUT)     :: PSPO3 (:,:)
REAL_B,INTENT(INOUT)     :: PSPSV (:,:,:)
REAL_B,INTENT(INOUT)     :: PSPSP (:)
REAL_B,INTENT(INOUT)     :: PSPAUX(:,:,:)
REAL_B,INTENT(IN)        :: PSPTALLG(:,:)

END SUBROUTINE SPCHORAD
