      SUBROUTINE JGVCORIAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,
     &                     KSPSTA,KSPEND)

!**** *JGVCORIAD*    - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL ETA LEVELS TO EIGENVECTOR SPACE AND MULTIPLY
!        BY SQUARE ROOT OF THE EIGENVALUES - INVERSE ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCORIAD(...)*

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

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1IAD based on CVARU1IAD by BILL HECKLEY
!     Modified  94-10-10 F. Bouttier : rename to JGVCORIAD (to do only
!                             vert correls) and multitask on M (not N)
!     Modified  95-06-06 L.Isaksen Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud  Removed ref. to LNONSEP
!     Modified  96-05-05 L.Isaksen Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-08-27 J. Derber  Implement Ps correlations
!     Modified  97-09-05 E. Holm    Included ozone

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
      END SUBROUTINE JGVCORIAD
