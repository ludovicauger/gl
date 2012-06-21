SUBROUTINE ESPC(CDCONF,KSTA,KEND,LDONEM,KSPEC2V,&
     &PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
     &PSPSVG,PSPSPDG,PSPSVDG,PSPSVDAUXG)

!**** *ESPC* - SPECTRAL SPACE COMPUTATIONS FOR DISTRIBUTED MEMORY
!              AND SHARED MEMORY  FOR ALADIN

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!       1/ semi-implicit correction
!       2/ spectral brake
!       3/ horizontal diffusion

!**   Interface.
!     ----------
!        *CALL* *ESPC(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              KSPEC2V- wave space dimensioning
!                              PSPVORG- vorticity columns
!                              PSPDIVG- divergence columns
!                              PSPTG  - temperature columns
!                              PSPQG  - specific humidity columns
!                              PSPO3G - thermodynamical ozone columns
!                              PSPSPG - surface pressure
!                              PSPSVG - scalar tracer columns
!                              PSPSPDG- nhs pressure departure col.
!                              PSPSVDG- nhs vertical divergence col.
!                              PSPSVDAUXG - nhs auxiliary vert.divergence col.


!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel

!     Modifications.
!     --------------
!        Original : 92-03
!        Modified DEC 1992 by K. YESSAD: decentering factor in semi-lag scheme.
!                   95-02-27: Radmila Bubnova - nonhydrostatic dynamics
!                   96-02-01: Andras Horanyi - reordering of spectral arrays
!                                                  new multitasking
!        Modified : 96-05-?? S. Issara create ESPCDM
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-04-13 C. Fischer merge DM and SM routines
!        Modified : 01-03-29 M.Szczech  ozon introduced
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  ,NSPEC2V
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NSPEC2   ,NUMP     ,&
	   &LGPQ     ,LSPO3
USE YOMCST   , ONLY : RPI      ,RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMDYN   , ONLY : RCORDIT  ,TSTEP    ,TDT      ,BETADT   ,&
           &SITR     ,VESL     ,FLCCRI   ,RFREIN   ,XIDT     ,&
           &LFREIN
USE YOMVX    , ONLY : VMAX
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
           &RDIQE    ,RDIO3E   ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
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
REAL_B,INTENT(INOUT) :: PSPO3G(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSPG(KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVG(NFLEVG,KSTA:KEND,NFPASS)
REAL_B,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND)
REAL_B,INTENT(INOUT) :: PSPSVDAUXG(NFLEVG,KSTA:KEND)
! === END OF INTERFACE BLOCK ===
END SUBROUTINE ESPC
