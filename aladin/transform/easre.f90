      SUBROUTINE EASRE(CDCONF,LDIO,KM,KMLOC,KSTAB,PFFT,
     &                 PGPB,KLENGPB,KLENB,PBUF,LDTRAJ)

      USE YOMCT0   , ONLY : LRUBC                                   
      USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NFTHER   ,NFPASS   ,
     &            NLEI2    ,LVOR     ,LGRAQ    ,LADER
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,
     &            NTABITP  ,NIOFOU1  ,NBLFOU   ,NIOFOU15
      USE YOMFP4   , ONLY : NGT0FPB
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3

#ifdef DOC

!**** *EASRE* - interface between working array and Fourier buffers

!     Purpose.
!     --------
!        To do an interface between the temporary working array of
!        the meridional FFT and the Fourier buffers.

!**   Interface.
!     ----------
!       *CALL* *EASRE(...)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  LDIO - IO scheme or not
!                              KM - zonal wavenumber
!                              KSTAB - start adresses in Fourier buffer
!                              PFFT - Fourier field for 
!                              zonal wavenumber KM (basic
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

!     Externals.   EASREB - basic interface routine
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
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      REAL PFFT(NDGLSUR,NLEI2)
      REAL PGPB(:)
      INTEGER KSTAB(:)

      REAL PBUF(KLENB,NDGLG)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "easreb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------

      LLDERR=LLE(CDCONF,'F')
      IF(LRUBC) THEN
        IEVELT=1       
      ELSE
        IEVELT=0       
      ENDIF

!*       1.1      VORTICITY INCLUDED


      IF(LVOR.AND.LADER.AND.LLDERR) THEN
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IVOR=1
        IFLDS=(4+NFTHER+IFTHER+2*NFPASS)*NFLEVL+2 + IEVELT
        CALL EASREB(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PFFT(1,IVOR),PGPB,PBUF)


!*       1.2      DERIVATIVES INCLUDED
      ELSEIF(LADER.AND.LLDERR) THEN
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IDIV=2*NFLEVL+1
        IFLDS=(3+NFTHER+IFTHER+2*NFPASS)*NFLEVL+2 + IEVELT
        CALL EASREB(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PFFT(1,IDIV),PGPB,PBUF)

!*       1.3      ONLY BASIC FIELDS
      ELSEIF (CDCONF.NE.'P') THEN
        IU=4*NFLEVL+1
        IFLDS=(2+NFTHER+NFPASS)*NFLEVL+1 + IEVELT
        CALL EASREB(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PFFT(1,IU),PGPB,PBUF)

!*       1.4      ONLY POST-PROCESSED FIELDS
      ELSE
        IF (LFIT3.AND.NLEVUMOM.GT.0) THEN
          IU=4*NLEVUMOM+1
        ELSE
          IU=1
        ENDIF
        IFLDS=NGT0FPB
        CALL EASREB(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &   PFFT(1,IU),PGPB,PBUF)
      ENDIF

!     ------------------------------------------------------------------

!*       3.   WRITE OUT BUFFER.
!             -----------------
      IF(LDIO) THEN
        IF(.NOT.LDTRAJ) THEN
          ITBLEN=NBLFOU*NDGLG
          IF(LADER.AND.LLDERR) THEN
            CALL MIOCWRIT(NIOFOU1,NTABITD(1,KM),ITBLEN,PBUF)
          ELSEIF (CDCONF.EQ.'P') THEN
            CALL MIOCWRIT(NIOFOU1,NTABITP(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCWRIT(NIOFOU1,NTABITB(1,KM),ITBLEN,PBUF)
          ENDIF
        ELSE
          ITBLEN=NBLFOU*NDGLG
          IF(LADER.AND.LLDERR) THEN
            CALL MIOCWRIT(NIOFOU15,NTABITD5(1,KM),ITBLEN,PBUF)
          ELSE
            CALL MIOCWRIT(NIOFOU15,NTABITB5(1,KM),ITBLEN,PBUF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EASRE
