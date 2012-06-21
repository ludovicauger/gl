      SUBROUTINE SC2RDFAD(LDIO,KGL1,KGL2,KFIELDS,KSTAB,
     &           KLENB,KIOFOU,PGPB,KLENGPB,PGA,LDDERR)

      USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB   ,LADER
      USE YOMIOS   , ONLY : NUBLITB  ,NUBLITD
      USE YOMGEM   , ONLY : NMEN
      USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2RDFAD* - Read in Fourier data before inverse Fourier transform

!     Purpose.  Read in Fourier data before inverse Fourier transform
!     --------

!**   Interface.
!     ----------
!       *CALL* *SC2RDFAD(...)*

!        Explicit arguments :  LDIO   - .TRUE. if IO scheme
!        --------------------  KGL1 - first latitude
!                              KGL2 - last latitude
!                              KFIELDS - number of fields in PGA
!                              KSTAB - start addresses in Fourier buffer
!                              KIOFOU - MIO ref for fourier file
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!                              PGA - grid point array
!                              LDDERR - .TRUE. if derivatives req.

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
!        Original  : 91-10-01
!        MPP Group : 96-02-02 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(IN)  :: PGA(NPROMAG,KFIELDS)
      REAL   ,INTENT(OUT) :: PGPB(:)  
! === END OF INTERFACE BLOCK ===
      REAL ZIFBUF(KLENB)
      INTEGER LOC

      INTERFACE
#include "sc2rdfbad.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       2.    COPY VARIABLES.
!              ---------------

      DO JGL=KGL1,KGL2
        ISTADR=NSTABUF(JGL)
        ISTGB=KSTAB(JGL)
        ILAT=JGL
        IF(LADER.AND.LDDERR) THEN
          ISTRIDE=NUBLITD
        ELSE
          ISTRIDE=NUBLITB
        ENDIF
        CALL SC2RDFBAD(LDIO,KFIELDS,ILAT,ISTADR,ISTGB,ISTRIDE,KLENGPB,
     &   PGA,PGPB,ZIFBUF,KLENB)


!     ------------------------------------------------------------------

!*       1.    READ IN FOURIER DATA.
!              ----------------------
        IF(LDIO) THEN
          IZIFBUF=LOC(ZIFBUF)
          IREC=JGL
          ILEN=(NMEN(JGL)+1)*ISTRIDE
          CALL MIOWRITE(KIOFOU,IREC,ILEN,IZIFBUF,'WAIT')
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDFAD






