      SUBROUTINE EJGVCOR(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   KSPSTA,KSPEND)

!**** *EJGVCOR*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCOR(....)*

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
!             *MXVA* = Matrix multiplication
!                  should be replaced by SGEMV

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA        *CNRM/GMAP/EXT* (based on jgvcor)

!     MODIFICATIONS.
!     --------------
!        Modified : 98-05-04 : M.Siroka : phasing with CY18T1
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ
      USE YOMMP    , ONLY : MYSETB   ,NPTRSV
      USE YOMLAP   , ONLY : NVALUE
      USE YEMLAP   , ONLY : MVALUE

      IMPLICIT LOGICAL(L)


      INTEGER,INTENT(IN) :: KSPSTA,KSPEND
      REAL,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
      END SUBROUTINE EJGVCOR

