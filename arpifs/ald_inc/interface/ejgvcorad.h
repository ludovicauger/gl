SUBROUTINE EJGVCORAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,&
                   &KSPSTA,KSPEND)

!**** *EJGVCORAD*  - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!             - ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCORAD(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPQG   Humidity columns                       (input/output)
!        PSPSPG  Surface pressure                       (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic
!             *MXVA*   = Matrix times vector

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA  *CNRM/GMAP/EXT*    (based on JGVCORAD)

!     MODIFICATIONS.
!     --------------
!     Original: 97-05-16
!     Modified: 97-11-13 A. Horanyi: phasing with ARPEGE

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,&
           &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
           &FGEDVNQ  ,FGEGVNQ
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMMP    , ONLY : MYSETV   ,NPTRSV


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPSPG(:)

END SUBROUTINE EJGVCORAD
