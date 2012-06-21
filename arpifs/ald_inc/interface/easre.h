SUBROUTINE EASRE(CDCONF,LDIO,KM,KMLOC,KSTAB,PFFT,&
                &PGPB,KLENGPB,KLENB,PBUF,LDTRAJ)
!ifdef DOC
!
!**** *EASRE* - interface between working array and Fourier buffers
!
!     Purpose.
!     --------
!        To do an interface between the temporary working array of
!        the meridional FFT and the Fourier buffers.
!
!**   Interface.
!     ----------
!       *CALL* *EASRE(...)
!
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
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   EASREB - basic interface routine
!     ----------
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*
!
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
!endif
!
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLL    ,NDGENL   ,NDGSAL   ,NLEI2
USE YEMDIM   , ONLY : NDGLSUR
!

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
REAL_B :: PFFT(NDGLSUR,NLEI2)
REAL_B :: PGPB(:)
!VJ   INTEGER KSTAB(NDGSAL:NDGENL)
INTEGER_M :: KSTAB(:)
!
REAL_B :: PBUF(KLENB,NDGLL)
LOGICAL LDIO
LOGICAL LDTRAJ
END SUBROUTINE EASRE
