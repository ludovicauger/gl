      SUBROUTINE SC2RDF(LDIO,KGL1,KGL2,KFIELDS,KSTAB,KLENB,
     &                  KIOFOU,PGPB,KLENGPB,PGA,KSTRIDE)

      USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2RDF* - Read in Fourier data before inverse Fourier transform

!     Purpose.  Read in Fourier data before inverse Fourier transform
!     --------

!**   Interface.
!     ----------
!       *CALL* *SC2RDF(...)*

!        Explicit arguments :  LDIO   - .TRUE. if IO scheme
!        --------------------  KGL1 - first latitude
!                              KGL2 - last latitude
!                              KFIELDS - number of fields in PGA
!                              KSTAB - start addresses in Fourier buffer
!                              KLENB  - dimension of ZIFBUF
!                              KIOFOU - MIO ref for fourier file
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!                              PGA - grid point array
!                              KSTRIDE - Buffer stride

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   SC2RDFB - basic copying routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        Modified : 93-05-25 M.Hamrud (reduce unesseccery IO)
!        Modified : 94-04-06 R. El Khatib (KSTRIDE instead of LDDERR)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KIOFOU
      REAL   ,INTENT(IN)  :: PGPB(:)  
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      INTEGER,INTENT(IN)  :: KLENGPB,KSTRIDE
      REAL   ,INTENT(OUT) :: PGA(NPROMAG,KFIELDS)
! === END OF INTERFACE BLOCK ===
      REAL ZIFBUF(KLENB)
      INTEGER LOC

      INTERFACE
#include "sc2rdfb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN FOURIER DATA.
!              ----------------------
      DO JGL=KGL1,KGL2

        IF(LDIO) THEN
          ILEN=KSTRIDE*NMEN(JGL)+2*KFIELDS
          IBLKS=(ILEN-1)/512+1
          ILEN=IBLKS*512
          IREC=JGL
          IZBUF=LOC(ZIFBUF)
          CALL MIOREAD(KIOFOU,IREC,ILEN,IZBUF,'WAIT')
        ENDIF

!     ------------------------------------------------------------------

!*       2.    COPY VARIABLES.
!              ---------------

        ISTADR=NSTABUF(JGL)
        IF (LMESSP) THEN
          ISTGB=0
        ELSE
          ISTGB=KSTAB(JGL)
        ENDIF
        ILAT=JGL
        CALL SC2RDFB(LDIO,KFIELDS,ILAT,ISTADR,ISTGB,KSTRIDE,KLENGPB,
     &   PGA,PGPB,ZIFBUF,KLENB)

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDF


