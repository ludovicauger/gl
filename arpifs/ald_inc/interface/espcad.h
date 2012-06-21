SUBROUTINE ESPCAD(CDCONF,KSTA,KEND,LDONEM,KSPEC2V,&
     &PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,&
     &PSPSVG,PSPSPDG,PSPSVDG)

!**** *ESPCAD* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!              AND SHARED MEMORY  FOR ALADIN - ADJOINT

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!       3/ horizontal diffusion
!       2/ spectral brake
!       1/ semi-implicit correction

!**   Interface.
!     ----------
!        *CALL* *ESPCAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              KSPEC2V- wave space dimensioning
!                              PSPVORG- sensitivity to vorticity - columns
!                              PSPDIVG- sens. to divergence - columns
!                              PSPTG  - sens. to temperature - columns
!                              PSPQG  - sens. to specific humidity - columns
!                              PSPSPG - sens. to surface pressure
!                              PSPSVG - sens. to scalar tracer - columns
!                              PSPSPDG- sens. to nhs pressure departure - col.
!                              PSPSVDG- sens. to nhs vertical divergence - col.


!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!                   96-02-15 reordering of spectral arrys, multitasking change
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-04-20 C. Fischer recode a DM/SM transparent routine
!                            and code non-hydrostatic first draft (not tested !)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  ,NSPEC2V
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NSPEC2   ,NUMP     ,LGPQ
USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,&
           &SITR     ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,&
           &LFREIN
USE YOMVX    , ONLY : VMAX
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
           &RDIQE    ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
USE YOMLAP   , ONLY : NVALUE   ,MYMS
USE YEMLAP   , ONLY : NCPLM    ,RLEPDIM  ,NESM0    ,NPME     ,&
           &MVALUE
USE YOMGEM   , ONLY : RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY


IMPLICIT NONE


CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KSTA,KEND,KSPEC2V
LOGICAL,INTENT(IN) :: LDONEM
REAL_B,INTENT(INOUT) :: PSPVORG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPQG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSPG(KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVG(NFLEVG,KSTA:KEND,NFPASS)
REAL_B,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND)
! === END OF INTERFACE BLOCK ===
END SUBROUTINE ESPCAD
