SUBROUTINE ASRE1AD(LDDERR,LDIO,KM,KMLOC,KSTAB,PAOA1,PSOA1,&
 &PGPB,KLENGPB,KLENB,PBUF,LDTRAJ,LDORCTV)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFTHER   ,NFPASS   ,&
            &NLEI2    ,NLEI3    ,NSTALB   ,NSTAUB   ,LVOR     ,&
            &LGRAQ    ,LADER
USE YOMIOS   , ONLY : NTABITB  ,NTABITD  ,NTABITB5 ,NTABITD5 ,&
            &NIOFOU1  ,NBLFOU   ,NIOFOU15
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


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR
LOGICAL LDIO
LOGICAL LDORCTV
LOGICAL LDTRAJ




REAL_B :: PSOA1(0:NLEI3,NLEI2),       PAOA1(0:NLEI3,NLEI2)
REAL_B :: PGPB(:)
INTEGER_M :: KSTAB(NSTALB:NSTAUB)

REAL_B :: PBUF(KLENB,NDGL)
END SUBROUTINE ASRE1AD
