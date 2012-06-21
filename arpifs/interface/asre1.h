SUBROUTINE ASRE1(CDCONF,LDIO,KM,KMLOC,KSTAB,PAOA1,PSOA1,&
                 &PGPB,KLENGPB,KLENB,PBUF,LDTRAJ)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFTHER   ,NFPASS   ,&
            &NLEI2    ,NLEI3    ,NSTALB   ,NSTAUB   ,LVOR     ,&
            &LGRAQ    ,LADER
USE YOMCT0   , ONLY : NOPGMR
USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,&
            &NTABITP  ,NIOFOU1  ,NBLFOU   ,NIOFOU15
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
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1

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
REAL_B :: PSOA1(NLEI2,0:NLEI3),       PAOA1(NLEI2,0:NLEI3)
REAL_B :: PGPB(:)
INTEGER_M :: KSTAB(NSTALB:NSTAUB)

REAL_B :: PBUF(KLENB,NDGL)
END SUBROUTINE ASRE1
