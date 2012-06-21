SUBROUTINE SUGRIDF(LDFIRST,KFILE,PSPOR,LDINOR,LDSPOR,PBLH)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGLG    ,NPROMA
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,&
           &NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVWV     ,&
           &NVXP     ,NVXP2    ,NCOC     ,NCSS     ,NCSV     ,&
           &NCSN     ,NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,&
           &NVCLIV   ,NVCLIX   ,NVCAN    ,NVO3ABC
USE YOMGEM   , ONLY : NGPTOT   ,NSTAGP
USE YOMCT0   , ONLY : N3DINI   ,LARPEGEF ,LCANARI
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHY   , ONLY : LSOLV    ,LO3ABC
USE YOMPHYDS , ONLY : OCEANDF  ,SOILBDF  ,VEGETDF  ,SNOWCDF  ,&
           &SNOWGDF  ,RESVRDF  ,WAVESDF  ,EXTRPDF  ,XTRP2DF  ,&
           &VARSFDF  ,VCLIPDF  ,VCLIVDF  ,VCLIXDF  ,FCANRIDF ,&
           &NFLDPTP  ,VO3ABCDF
USE PTRGPD   , ONLY : MVARSF   ,MVFZ0F   ,MVFALBF  ,&
           &MVFEMISF ,MVFVEG   ,MVCLIV   ,MVVRSMIN ,MVVLAI   ,&
           &MVVHV    ,MVVZ0H   ,MVVALV   ,MVO3ABC

#ifdef DOC

!**** *SUGRIDF*  - Routine to initialize the gridpoint fields

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDF(KFILE)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 5 the CFNPL  file is read
!               KFILE = 6 a climat. file is read
!               KFILE = 8 the CFANS  file is read

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     SUGRIDASM/DM - read from ARPEGE file
!     ----------     SUGRIDG - read from GRIB file
!                    SUGRCLIA- read climatology from ARPEGE file
!                    SUGRCLIG- read climatology from GRIB file
!                    SUGRIDVA- read climatology from climat. file
!                    SC2WRG  - write gridpoint workfile (buffer)
!                    SC2RDG  - read gridpoint workfile (buffer)
!                    MIOBUFR - IO setup routine (MIO package)
!                    MIOSREC - IO setup routine (MIO package)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-15
!                   92-02-29  J.-J. Morcrette (ECMWF physics)
!                   92-03-25   R. El Khatib ( check file with namelist)
!                   92-04-20  R. E.K. and J.-F. G. (reduced grid, etc..)
!                   92-05-05  W. Maurel and P. Le Moigne (vegetation scheme)
!                   93-05-15  M.Hamrud (read from GRIB file)
!                   93-12-10  F.Rabier (write surface fields for trajectory)
!                   94-03-03  R. El Khatib (Full-POS inplementation)
!                   94-10-07  EB and DG (implementation of ISBA)
!                   95-08-10  DG (modify some climatological fields - ISBA)
!                   97-05-02  DG (modify some more fields - ISBA)
!                   97-08-20  DG (call to SUGRIDVA and so on)
!                   97-12-01  R. El Khatib (arg. IFILE to SUGRCLIA)
!                   97-12-01  R. El Khatib (SM/DM to SUCACLIA, SUGRCLIA & SUGRIDVA)
!                   98-08-10  K. YESSAD: removal of LRPOLE option.
!                             - removal of LRPOLE in YOMCT0.
!                             - removal of LLPOLE and code under LRPOLE, LLPOLE.
!                             - one can read ARPEGE files with or without 
!                               poles, but polar values are never copied 
!                               in arrays ZFIELD, ZGPP, GPPBUF from now on.
!      00-02-16 R. El Khatib Unification of SUGRCLIASM-DM with SUCACLIASM-DM 
!                            => new unified subroutine = SUGRCLIA
!                   00-10-26  M.Fisher : added optional argument PBLH
!                   00-10-25  DG (albedo of vegetation)
!                   02-03-29  Y. Bouteloup : Climatological ozone profiles
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     DUMMY LOGICAL SCALARS
LOGICAL LDFIRST
LOGICAL LDINOR
LOGICAL LDSPOR

REAL_B :: PSPOR(:)
REAL_B, INTENT(OUT), OPTIONAL :: PBLH(NGPTOT)

END SUBROUTINE SUGRIDF
