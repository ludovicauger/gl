SUBROUTINE SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,&
 &PSPSP,PSPOR,LDINOR,LDSPOR)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,LSPQ     ,LSPL     ,LSPI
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
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B :: PSPT  (:,:),PSPQ  (:,:)
REAL_B :: PSPW  (:,:),PSPS  (:,:)
REAL_B :: PSPSP (:),PSPOR(:)


END SUBROUTINE SUSPECG1
