      SUBROUTINE JGVCORAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,
     &                    KSPSTA,KSPEND)

!**** *JGVCORAD*  - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!             - ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCORAD(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPQG   Humidity columns                       (input/output)
!        PSPO3G  Ozone columns                          (input/output)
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

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1AD based on CVARU1AD by BILL HECKLEY
!     Modified  94-10-10 F. Bouttier : rename to JGVCORAD (to do only
!                           vert correls) & multitask on M (not N)
!     Modified  95-06-06 L.Isaksen   Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud removed refs to LNONSEP
!     Modified  96-05-05 L.Isaksen Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-12-16 F.Bouttier implement J.Derber's option
!     Modified  97-08-20 E.Holm    Ozone included

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,LSPO3
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
      USE YOMLAP   , ONLY : NVALUE
      USE YOMMP    , ONLY : MYSETV   ,NPTRSV

      IMPLICIT LOGICAL(L)


      INTEGER,INTENT(IN) :: KSPSTA,KSPEND
      REAL,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)
      END SUBROUTINE JGVCORAD
