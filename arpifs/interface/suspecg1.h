SUBROUTINE SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,&
 &PSPSP,PSPOR,LDINOR,LDSPOR)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NSMAX    ,&
           &NSPEC2   ,NUMP     ,LSPQ     ,LSPO3    ,LSPL     ,&
           &LSPI     ,NFLSUR
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YOMCT0   , ONLY : LMESSP
USE YOMSTA   , ONLY : STTEM
USE YOMDYN   , ONLY : NLOSP
USE YOMMP    , ONLY : MYLEVS   ,NPSP

#ifdef DOC

!**** *SUSPECG1*  - Initialize the spectral fields using artificial data

!     Purpose.
!     --------
!           Initialize the spectral fields of the model

!**   Interface.
!     ----------
!        *CALL* *SUSPECG1(.....)*

!        Explicit arguments :
!        --------------------
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-09-18 from SUINIF (CY12R1 MPP version)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREE'.
!        Modified 00-02-23 by M. SZCZECH: added initialization of ozone. 
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


LOGICAL,   INTENT(IN)  :: LDINOR
LOGICAL,   INTENT(OUT) :: LDSPOR
REAL_B,    INTENT(OUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,    INTENT(OUT) :: PSPT  (:,:),PSPQ  (:,:)
REAL_B,    INTENT(OUT) :: PSPO3 (:,:)
REAL_B,    INTENT(OUT) :: PSPW  (:,:),PSPS  (:,:)
REAL_B,    INTENT(OUT) :: PSPSP (:),PSPOR(:)


END SUBROUTINE SUSPECG1
