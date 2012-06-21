      SUBROUTINE ASRE1(CDCONF,LDIO,KM,KMLOC,KSTAB,PAOA1,PSOA1,
     &                 PGPB,KLENGPB,KLENB,PBUF,LDTRAJ)

      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFTHER   ,NFPASS   ,
     &            NLEI2    ,NLEI3    ,NSTALB   ,NSTAUB   ,LVOR     ,
     &            LGRAQ    ,LADER
      USE YOMCT0   , ONLY : NOPGMR
      USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,
     &            NTABITP  ,NIOFOU1  ,NBLFOU   ,NIOFOU15
      USE YOMFP4   , ONLY : NGT0FPB
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YOMMP    , ONLY : NPSP
      USE YOMFHD   , ONLY : LFGPHD

#ifdef DOC

!**** *ASRE1* - Recombine antisymmetric and symmetric parts

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!       *CALL* *ASRE1(...)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  LDIO - IO scheme or not
!                              KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              KSTAB - start adresses in Fourier buffer
!                              PAOA1 - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (basic
!                              variables and N-S derivatives)
!                              PSOA1 - symmetric part of Fourier
!                              fields for zonal wavenumber KM (basic
!                              variables and N-S derivatives)
!                              PGPB - fourier space buffer
!                              KLENGPB - length of Fourier buffer
!                              KLENB - first dimension of IO buffer
!                              PBUF  -  IO buffer
!                              LDTRAJ  - .TRUE. if trajectory

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   ASRE1B - basic recombination routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-25
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 92-12-20 Mats Hamrud - Remove fourier space compution
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 94-04-06 R. El Khatib Full-POS implementation
!        Modified : 95-10-01 MPP Group *ECMWF* Message Passing version
!        Modified : 14/10/96 M. Tolstykh - Fourier space hor. diffusion

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      REAL PSOA1(0:NLEI3,NLEI2),       PAOA1(0:NLEI3,NLEI2)
      REAL PGPB(:)
      INTEGER KSTAB(NSTALB:NSTAUB)

      REAL PBUF(KLENB,NDGL)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "asre1b.h"
#include "asre1fhd.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------

      LLDERR=LLE(CDCONF,'F')

!*       1.1      VORTICITY INCLUDED


      IF(LVOR.AND.LADER.AND.LLDERR) THEN
        IF(LGRAQ) THEN
          IFTHER = NFTHER
        ELSE
          IFTHER = MIN(1,NFTHER)
        ENDIF
        IVOR = 1
        IFLDS = (4+NFTHER+IFTHER+2*NFPASS)*NFLEVL + 2*NPSP

        IF (NOPGMR.EQ.4.AND.LFGPHD) THEN

!      Recombination and horizontal diffusion in Fourier space

          IFLDS2 = (4+NFTHER+IFTHER+2*NFPASS)*NFLEVL + 2
          CALL ASRE1FHD(LDIO,IFLDS,IFLDS2,KSTAB,KLENB,KLENGPB,KM,
     &     KMLOC,PAOA1(0,IVOR),PSOA1(0,IVOR),PGPB,PBUF)
        ELSE
          CALL ASRE1B(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &     PAOA1(0,IVOR),PSOA1(0,IVOR),PGPB,PBUF)
        ENDIF


!*       1.2      DERIVATIVES INCLUDED

      ELSEIF(LADER.AND.LLDERR) THEN
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IDIV=2*NFLEVL+1
        IFLDS=(4+NFTHER+IFTHER+2*NFPASS)*NFLEVL+2*NPSP
        CALL ASRE1B(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IDIV),PSOA1(0,IDIV),PGPB,PBUF)

!*       1.3      ONLY BASIC FIELDS

      ELSEIF (CDCONF.NE.'P') THEN
        IU=4*NFLEVL+1
        IFLDS=(2+NFTHER+NFPASS)*NFLEVL+NPSP
        CALL ASRE1B(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IU),PSOA1(0,IU),PGPB,PBUF)

!*       1.4      ONLY POST-PROCESSED FIELDS

      ELSE
        IF (LFIT3.AND.NLEVUMOM.GT.0) THEN
          IU=4*NLEVUMOM+1
        ELSE
          IU=1
        ENDIF
        IFLDS=NGT0FPB
        CALL ASRE1B(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IU),PSOA1(0,IU),PGPB,PBUF)
      ENDIF

!     ------------------------------------------------------------------

!*       3.   WRITE OUT BUFFER.
!             -----------------

      IF(LDIO) THEN
        IF(.NOT.LDTRAJ) THEN
          ITBLEN=NBLFOU*NDGL
          IF(LADER.AND.LLDERR) THEN
            CALL MIOCWRIT(NIOFOU1,NTABITD(1,KM),ITBLEN,PBUF)
          ELSEIF (CDCONF.EQ.'P') THEN
            CALL MIOCWRIT(NIOFOU1,NTABITP(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCWRIT(NIOFOU1,NTABITB(1,KM),ITBLEN,PBUF)
          ENDIF
        ELSE
          ITBLEN=NBLFOU*NDGL
          IF(LADER.AND.LLDERR) THEN
            CALL MIOCWRIT(NIOFOU15,NTABITD5(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCWRIT(NIOFOU15,NTABITB5(1,KM),ITBLEN,PBUF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ASRE1
