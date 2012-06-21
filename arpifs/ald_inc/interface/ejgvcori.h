SUBROUTINE EJGVCORI(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,KSPSTA,KSPEND)

!**** *EJGVCORI*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!               -   INVERSE

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCORI(...)*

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
!             *MXVA*   = Matrix times Vector

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA  *CNRM/GMAP/EXT*

!     MODIFICATIONS.
!     --------------
!     Original: 97-05-20
!     Modified  97-11-13 A. Horanyi: phasing with ARPEGE
!     C. Fischer 99-11-04 Phase with CY21T2_r5 (remove lstabal,lvtpec)
!                         and make it self-adjoint (direct+transpose mxva)
!     C. Fischer 03-04-08 Restructured for cy26 ... in a scalar way (IBM)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
USE YOMJG    , ONLY : FGEDVNS  ,&
           &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
           &FGEDVNQ  ,FGEGVNQ
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMMP    , ONLY : MYSETV   ,NPTRSV
USE YOM_YGFL , ONLY : YQ


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KSPSTA,KSPEND
REAL(KIND=JPRB),INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPTG(:,:),PSPGFLG(:,:,:),PSPSPG(:)
END SUBROUTINE EJGVCORI
