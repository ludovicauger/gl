SUBROUTINE JGVCOR(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,KSPSTA,KSPEND)

!**** *JGVCOR*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCOR(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPGFL  GFL columns                            (input/output)
!        PSPSPG  Surface pressure                       (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic 

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1 based on CVARU1 by BILL HECKLEY
!     Modified  94-10-10 F. Bouttier : rename to JGVCOR (only vert correls)
!                                      and multitask on M (not N)
!     Modified  95-06-06 L.Isaksen Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud  Removed NOT LNONSEP
!     Modified  96-05-05 L.Isaksen Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-12-16 F.Bouttier implement J.Derber's option
!     Modified  97-08-20 E.Holm    Ozone included

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMJG    , ONLY : FGEDVNS  ,&
            &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
            &FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
USE YOMMP    , ONLY : MYSETV   ,NPTRSV
USE YOMLAP   , ONLY : NVALUE
USE YOM_YGFL , ONLY : YQ,YO3


IMPLICIT NONE



INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPGFLG(:,:,:),PSPSPG(:)
END SUBROUTINE JGVCOR
