SUBROUTINE EASREAD(CDCONF,LDIO,KM,KMLOC,KSTAB,PFFT,&
                             &PGPB,KLENGPB,KLENB,PBUF,LDTRAJ)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NFTHER   ,NFPASS   ,&
            &NLEI2    ,LVOR     ,LGRAQ    ,LADER
USE YEMDIM   , ONLY : NDGLSUR
USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,&
            &NTABITP  ,NIOFOU1  ,NBLFOU   ,NIOFOU15
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3

#ifdef DOC

!**** *EASREAD* - Interface between the temporary working arrays and
!                      the Fourier buffers  - adjoint

!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the Fourier buffers

!**   Interface.
!     ----------
!       *CALL* *EASREAD(.....)

!        Explicit arguments :
!        --------------------
!                              CDCONF : configuration of work
!                              LDIO   : IO scheme or not
!                              KM     : global zonal wavenumber
!                              KMLOC  : local zonal wavenumber
!                              KSTAB  : start addresses in Fourier buffer
!                              PFFT   : Fourier field for zonal wavenumber
!                                       KM (basic variables and N-S derivatives)
!                              PGPB   : Fourier space buffer
!                              KLENGPB: length of Fourier buffer
!                              KLENB  : first dimension of IO buffer
!                              PBUF   : IO buffer
!                              LDTRAJ : .TRUE., if trajectory


!        Implicit arguments :  The grid point buffers of the model
!        --------------------

!     Method.
!     -------

!     Externals.   EASREBAD - basic interface routine
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EASRE)
!                   99-05-10 C. Fischer: debug e401 for Message Passing

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO
LOGICAL LDTRAJ




CHARACTER*1 CDCONF
REAL_B :: PFFT(NLEI2,NDGLSUR)
REAL_B :: PGPB(:)
INTEGER_M :: KSTAB(:)

REAL_B :: PBUF(KLENB,NDGLG)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFLDS, IFTHER, ITBLEN, IU, IVOR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDERR


INTERFACE
#include "easrebad.h"
END INTERFACE

!     ------------------------------------------------------------------

LLDERR=LLE(CDCONF,'F')

!*       3.   WRITE OUT BUFFER.
!             -----------------
IF(LDIO) THEN
  IF(.NOT.LDTRAJ) THEN
    ITBLEN=NBLFOU*NDGLG
    IF(LADER.AND.LLDERR) THEN
      CALL MIOCREAD(NIOFOU1,NTABITD(1,KM),ITBLEN,PBUF)
    ELSEIF (CDCONF == 'P') THEN
      CALL MIOCREAD(NIOFOU1,NTABITP(1,KM),ITBLEN,PBUF)
    ELSE
      CALL MIOCREAD(NIOFOU1,NTABITB(1,KM),ITBLEN,PBUF)
    ENDIF
  ELSE
    ITBLEN=NBLFOU*NDGLG
    IF(LADER.AND.LLDERR) THEN
      CALL MIOCREAD(NIOFOU15,NTABITD5(1,KM),ITBLEN,PBUF)
    ELSE
      CALL MIOCREAD(NIOFOU15,NTABITB5(1,KM),ITBLEN,PBUF)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------

LLDERR=LLE(CDCONF,'F')

!*       1.1      VORTICITY INCLUDED


IF(LVOR.AND.LADER.AND.LLDERR) THEN
  IF(LGRAQ) THEN
    IFTHER=NFTHER
  ELSE
    IFTHER=MIN(1,NFTHER)
  ENDIF
  IVOR=1
  IFLDS=(4+NFTHER+IFTHER+2*NFPASS)*NFLEVL+2
  CALL EASREBAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
   &PFFT,IVOR,NLEI2,PGPB,PBUF)


!*       1.2      DERIVATIVES INCLUDED
ELSEIF(LADER.AND.LLDERR) THEN
  IF(LGRAQ) THEN
    IFTHER=NFTHER
  ELSE
    IFTHER=MIN(1,NFTHER)
  ENDIF
  IDIV=2*NFLEVL+1
  IFLDS=(3+NFTHER+IFTHER+2*NFPASS)*NFLEVL+2
  CALL EASREBAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
   &PFFT,IDIV,NLEI2,PGPB,PBUF)

!*       1.3      ONLY BASIC FIELDS
ELSEIF (CDCONF /= 'P') THEN
  IU=4*NFLEVL+1
  IFLDS=(2+NFTHER+NFPASS)*NFLEVL+1
  CALL EASREBAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,PFFT,IU,NLEI2,PGPB,PBUF)

!*       1.4      ONLY POST-PROCESSED FIELDS
ELSE
  IF (LFIT3.AND.NLEVUMOM > 0) THEN
    IU=4*NLEVUMOM+1
  ELSE
    IU=1
  ENDIF
  IFLDS=NGT0FPB
  CALL EASREBAD(LDIO,IFLDS,KSTAB,KLENB,KLENGPB,KM,KMLOC,PFFT,IU,NLEI2,PGPB,PBUF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EASREAD
