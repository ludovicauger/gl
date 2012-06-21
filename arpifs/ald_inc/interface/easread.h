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
!                              KM     : zonal wavenumber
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
REAL_B :: PFFT(NDGLSUR,NLEI2)
REAL_B :: PGPB(:)
INTEGER_M :: KSTAB(:)

REAL_B :: PBUF(KLENB,NDGLG)
END SUBROUTINE EASREAD
