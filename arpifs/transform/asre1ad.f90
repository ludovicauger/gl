      SUBROUTINE ASRE1AD(LDDERR,LDIO,KM,KMLOC,KSTAB,PAOA1,PSOA1,
     & PGPB,KLENGPB,KLENB,PBUF,LDTRAJ,LDORCTV)

      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFTHER   ,NFPASS   ,
     &            NLEI2    ,NLEI3    ,NSTALB   ,NSTAUB   ,LVOR     ,
     &            LGRAQ    ,LADER
      USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,
     &            NIOFOU1  ,NBLFOU   ,NIOFOU15
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *ASRE1AD* - Recombine antisymmetric and symmetric parts -adjoint

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!       *CALL* *ASRE1(...)

!        Explicit arguments :  LDDERR - derivatives requested or not
!        --------------------  LDIO - IO scheme or not
!                              KM - zonal wavenumber
!                              KMLOC - zonal wavenumber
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
!                              LDORCTV - .TRUE. if orography as control var.
!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   ASRE1BAD - basic recombination routine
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
!        Modified : 93-04-14 Laurent Labbe - Reads orography from GTOBUF
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 96-02-20 L.Isaksen (Message Passing option added)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      REAL PSOA1(0:NLEI3,NLEI2),       PAOA1(0:NLEI3,NLEI2)
      REAL PGPB(:)
      INTEGER KSTAB(NSTALB:NSTAUB)

      REAL PBUF(KLENB,NDGL)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "asre1bad.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       4.   WRITE OUT BUFFER.
!             -----------------
      IF(LDIO) THEN
        IF(.NOT.LDTRAJ) THEN
          ITBLEN=NBLFOU*NDGL
          IF(LADER.AND.LDDERR) THEN
            CALL MIOCREAD(NIOFOU1,NTABITD(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCREAD(NIOFOU1,NTABITB(1,KM),ITBLEN,PBUF)
          ENDIF
        ELSE
          ITBLEN=NBLFOU*NDGL
          IF(LADER.AND.LDDERR) THEN
            CALL MIOCREAD(NIOFOU15,NTABITD5(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCREAD(NIOFOU15,NTABITB5(1,KM),ITBLEN,PBUF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------


!*       1.1      VORTICITY INCLUDED

      IOFF=1

      IF(LVOR.AND.LADER.AND.LDDERR) THEN
        IVOR=1
        IFLDS=(4+NFTHER+NFPASS)*NFLEVL+NPSP
        CALL ASRE1BAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IVOR),PSOA1(0,IVOR),PGPB,PBUF)
        IOFF=IOFF+2*IFLDS


!*       1.2      DIVERGENCE INCLUDED
      ELSEIF(LADER.AND.LDDERR) THEN
        IDIV=2*NFLEVL+1
        IFLDS=(3+NFTHER+NFPASS)*NFLEVL+NPSP
        CALL ASRE1BAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IDIV),PSOA1(0,IDIV),PGPB,PBUF)
        IOFF=IOFF+2*IFLDS

!*       1.3      BASIC FIELDS
      ELSE
        IU=4*NFLEVL+1
        IFLDS=(2+NFTHER+NFPASS)*NFLEVL+NPSP
        CALL ASRE1BAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IU),PSOA1(0,IU),PGPB,PBUF)
        IOFF=IOFF+2*IFLDS
      ENDIF


!*       1.8      OROGRAPHY

      IF(LDORCTV.AND.NPSP.EQ.1)THEN
        IORFF=2*NPSP
        IA=8*NFLEVL+2*NPSP+(NFPASS+NFTHER)*2*NFLEVL+1
        CALL ASRE1BAD(LDIO,1,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IA),PSOA1(0,IA),PGPB(IOFF:),PBUF(IOFF,1))
        IOFF=IOFF+2
      ELSE
        IORFF=0
      ENDIF

!     ------------------------------------------------------------------

!*       2.    NORTH-SOUTH DERIVATIVES.
!              ------------------------

      IF(LADER.AND.LDDERR) THEN

!*       2.1      ALL DERIVATIVES EXCEPT OROGRAPHY
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IA=8*NFLEVL+2*NPSP+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+1
        IA=IA+IORFF
        IFLDS=(IFTHER+NFPASS)*NFLEVL+NPSP
        CALL ASRE1BAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PAOA1(0,IA),PSOA1(0,IA),PGPB(IOFF:),PBUF(IOFF,1))
        IOFF=IOFF+2*IFLDS


!*       2.2      OROGRAPHY
        IF(LDORCTV.AND.NPSP.EQ.1)THEN
          IA=8*NFLEVL+4*NPSP+4*NFLEVL*(NFPASS+NFTHER)+1
          IA=IA+IORFF
          CALL ASRE1BAD(LDIO,1,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &     PAOA1(0,IA),PSOA1(0,IA),PGPB(IOFF:),PBUF(IOFF,1))
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ASRE1AD

