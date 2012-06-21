      SUBROUTINE SC2WRF(LDIO,CDCONF,KGL1,KGL2,KSTAB,KLENB,
     &                  KFIELDS,PGA,PGPB,KLENGPB)

      USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMGT0B  , ONLY : NSTAGT1B ,MSTABF   ,NPNTGTB0
      USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2WRF* - write out Fourier data for scan 2

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SC2WRF(...)*

!        Explicit arguments :  LDIO   - .TRUE. if IO scheme
!        --------------------  CDCONF - configuration of work (see doc.)
!                              KGL1 - first row of latitude
!                              KGL2 - last row of latitude
!                              KSTAB - start addresses in Fourier buffer
!                              KLENB  - dimension of ZDFBUF
!                              KFIELDS- number of fields in PGA
!                              PGA  - gridpoint array
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------   MIOWRITE - write out buffer (MIO routine)


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        Modified : 93-04-01 M.Hamrud - local buffers, new conf.
!        Modified : 93-11-18 M.Hamrud - use only one Fourier buffer
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(IN)  :: PGA(NPROMAG,KFIELDS)
      REAL   ,INTENT(OUT) :: PGPB(:)  
      END SUBROUTINE SC2WRF
