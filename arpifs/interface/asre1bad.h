      SUBROUTINE ASRE1BAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &                    PAOA,PSOA,PGPB,PBUF)

      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGNH    ,NFLTGT   ,
     &            NLEI3    ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGT0B  , ONLY : NPNTGTB1
      USE YOMGEM   , ONLY : NDGLU
      USE YOMMP    , ONLY : NPROCL

#ifdef DOC

!**** *ASRE1BAD* - Recombine antisymmetric and symmetric parts (adjoint)

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1BAD(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KSTAB  - start adresses in fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local version of KM
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - fourier buffer
!                              PBUF  - IO buffer
!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 96-02-20 L.Isaksen (Support for distributed memory)
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      LOGICAL, INTENT(IN) :: LDIO
      INTEGER, INTENT(IN) :: KFIELD,KLENB,KLENGPB,KM,KMLOC
      INTEGER, INTENT(IN) :: KSTAB(NSTALB:NSTAUB)
      REAL, INTENT(OUT)   :: PSOA(0:NLEI3,2*KFIELD)
      REAL, INTENT(OUT)   :: PAOA(0:NLEI3,2*KFIELD)
      REAL, INTENT(IN)    :: PGPB(:)
      REAL, INTENT(IN)    :: PBUF(KLENB,NDGLG)
      END SUBROUTINE ASRE1BAD
