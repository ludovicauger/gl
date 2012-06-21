      SUBROUTINE GPNORM2(KFIELDS,KSTAF,KGP,KIOGP,PGPBUF,KLENGPB,
     &                   KSTAGPB,LDIOGP,KPCKF,KEXPB)

!**** *GPNORM2*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  DATA STRUCTURES WRITTEN WITH SC2WRG

!     PURPOSE.
!     --------


!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM2(...)*

!        INPUT:

!        KFIELDS   - number of fields to be extracted from wrk file
!        KSTAF     - first field to be extracted
!        KGP       - number of fields in wrk file
!        KIOGP     - MIO file reference number  (SM Only)
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KLENGPB   - lenght of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        LDIOGP    - .TRUE. for real IO
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        L. Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!       Original : 96-07-07  Based on extgpf.F

!     -----------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT

      IMPLICIT LOGICAL (L)


      INTEGER,INTENT(IN)  :: KFIELDS,KGP,KIOGP
      LOGICAL,INTENT(IN)  :: LDIOGP
      INTEGER,INTENT(IN)  :: KLENGPB,KSTAF,KPCKF,KEXPB
      INTEGER,INTENT(IN)  :: KSTAGPB(NDGSA:NSLBR)
      REAL   ,INTENT(IN)  :: PGPBUF(:)
      END SUBROUTINE GPNORM2
