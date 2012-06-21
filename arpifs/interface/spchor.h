SUBROUTINE SPCHOR(CDCONF,KSTA,KEND,PSPVOR,PSPDIV,PSPT,&
                  &PSPQ,PSPO3,PSPSV,PSPSP,PSPAUX)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NPTRLL   ,MYLEVS   ,NPSP
USE YOMDIM   , ONLY : NFLEVG   ,NFLEVL   ,NFTHER   ,NFPASS   ,NSMAX    ,&
            &NUMP    ,LSPQ     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LFULLIMP
USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,&
            &RDIO3    ,&
            &RDISV    ,RDISP    ,RCORDIT  ,RDHU     ,TDT      ,&
            &FLCCRI   ,RFREIN   ,LFREIN
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS     ,NSE0     ,&
            &RLAPDI   ,RLAPIN   ,RLGRIDFAC
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMVX    , ONLY : VMAX
USE YOMPPW   , ONLY : NFPP3E
USE YOMNUD   , ONLY : NFNUDG   ,NTNUDG   ,LNUDG    ,LNUDDI   ,&
            &LNUDLP   ,LNUDSH   ,LNUDSV   ,LNUDTE   ,LNUDVO   ,&
            &XNUDDI   ,XNUDLP   ,XNUDSH   ,XNUDSV   ,XNUDTE   ,&
            &XNUDVO
USE YOMSNU   , ONLY : XPNUDG   ,TNUDTE   ,TNUDSH   ,TNUDDI   ,&
            &TNUDVO   ,TNUDSV   ,TNUDLP

#ifdef DOC

!     ------------------------------------------------------------------

!**** *SPCHOR* - HORIZONTAL SPECTRAL SPACE COMPUTATIONS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCHOR(..)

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


!     Method.
!     -------
!        SPCHOR  works in the "normal" spectral domain where a
!                given processor owns NFLEVL levels and NSPEC2
!                spectral coefficients. NSPEC2 depends on MYSETW only,
!                and NFLEVL depends on MYSETV only

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 87-11-24 (before 1997 spchor.F was part of spc.F)
!        R. EL Khatib 93-05-10: Spectral "brake"
!        D GIARD (Jan 1994): CDCONF='I'.
!        K. Yessad (Jan 1994): semi-implicit computations
!           with not reduced divergence + new formulation of variable
!           mesh horizontal diffusion + multitasking on m instead of n.
!        K. Yessad and R. El Khatib 94-02-18:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        K. Yessad (April 1994): Unified horizontal diffusion scheme.
!        M. Hamrud 94-06-20: upper air grid-point file
!        M. Tolstykh 94-09-08: modified decentering in semi-Lag scheme
!        L. Isaksen 95-06-06: Reordering of spectral arrays
!        K. YESSAD (Nov 1995): removal of HDC horizontal diffusion scheme.
!        M. Hortal 96-04-25: CDCONF='F' for filtering spectral fields
!        L. Isaksen 96-05-05: NFLEV --> NFLEVG  for consistency only
!        M. Deque 96-07-03 : Nudging
!        M. Tolstykh 96-10-14: Fourier space horizontal diffusion
!        L. Isaksen 96-12-12: Merged with message passing version.
!                             Renamed and recoded. Based on J. Latour version
!        R. EL Khatib 00-12-04 spectral enhanced diff. from the jet level to the top
!        M. Szczech 00-04-18: Add horizontal diffusion for thermodynamic ozon
!        M. Tolstykh 02-02-12: No diffusion on the work sphere if
!                              Fourier diffusion is chosen
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN)    :: KSTA,KEND

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)    :: PSPVOR(:,:)
REAL_B,INTENT(INOUT)    :: PSPDIV(:,:)
REAL_B,INTENT(INOUT)    :: PSPT  (:,:)
REAL_B,INTENT(INOUT)    :: PSPQ  (:,:)
REAL_B,INTENT(INOUT)    :: PSPO3 (:,:)
REAL_B,INTENT(INOUT)    :: PSPSV (:,:,:)
REAL_B,INTENT(INOUT)    :: PSPSP (:)
REAL_B,INTENT(INOUT)    :: PSPAUX(:,:,:)

END SUBROUTINE SPCHOR
