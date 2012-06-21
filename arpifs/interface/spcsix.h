SUBROUTINE SPCSIX(CDCONF,KM,KSTA,KEND,LDONEM,KSPEC2V,PSPVORG,&
                 &PSPDIVG,PSPTG,PSPSPG)


#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,MYSETW   ,NPROCM   ,NPTRSV   ,NPTRSVF  ,NPSP
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : ROMEGA
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LTWOTL   ,LSIDG    ,&
            &LSITRIC  ,NSTART, LFULLIMP
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SCGMAP   ,SIRDEL   ,SIMO     ,SIMI     ,&
            &SIVP     ,SIHEG    ,SIHEG2   ,SITRICA  ,SITRICB  ,&
            &SITRICC  ,NLOSP    ,TDT      ,BETADT   ,VESL     ,&
            &XIDT     ,LIMPF
USE YOMLAP   , ONLY : NVALUE   ,NSE0     ,RLAPDI   ,RLAPIN, REPSNM, RN
USE YOMLEG   , ONLY : NPMT
USE YOMGEM   , ONLY : RSTRET
USE YOMNMIA  , ONLY : LNMIRQ
USE YOMVAR   , ONLY : LJC
USE YOMJG    , ONLY : LFGNMI
USE YOMMASS  , ONLY : XMSPT0   ,GMASSI   ,GMASS0   ,GMASS9   ,&
            &LMASCOR  ,LMASPRT
USE YOMFIMP  , ONLY : SPVORX, SPTX, SPSPX, SPDIVO, SPDIVINC, &
            &SPDIVX, SPDIVRH, SPDIVTD, BCOR

#ifdef DOC

!**** *SPCSIX* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS FOR LFULLIMP
                 SIMILAR TO SPCSI

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSIX(..)

!        Explicit arguments :  CDCONF  - configuration (see doc.)
!        --------------------  KM      - Zonal wavenumber 
!                              KSTA    - First column processed
!                              KEND    - Last column processed
!                              LDONEM  - T if only one m if processed
!                              KSPEC2V - Wave space dimensioning 
!                              PSPVORG - Vorticity columns
!                              PSPDIVG - Divergence columns
!                              PSPTG   - Temperature columns
!                              PSPSPG  - Surface Pressure

!     Method.
!     -------

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Cullen and Deborah Salmond

!     Modifications.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEC2V



CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KM,KSTA,KEND
LOGICAL,INTENT(IN) :: LDONEM
REAL_B,INTENT(INOUT) :: PSPVORG(:,:)
REAL_B,INTENT(INOUT) :: PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG  (:,:)
REAL_B,INTENT(INOUT) :: PSPSPG (:)

END SUBROUTINE SPCSIX
