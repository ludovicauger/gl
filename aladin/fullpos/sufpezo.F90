SUBROUTINE SUFPEZO

!**** *SUFPEZO*  - Setup of variables related to postprocessing on EZONE ;
!                  * number of mpi tasks used for computation of E zone
!                  * a threshold to ensure the virtual E-zone to be inside the model C+I area

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPEZO*

!        EXPLICIT ARGUMENTS
!        ------------------

!        IMPLICIT ARGUMENTS
!        --------------------
! See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPBIPERE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 29-Apr-2013 RCO_EZO in namelist
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMFPEZO , ONLY : NSTREFP  ,RCO_EZO

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ISTAT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posname.intfb.h"

#include "nemfpezo.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPEZO',0,ZHOOK_HANDLE)

!     1. READ NAMELIST
!        -------------

!*    Set defaults

NSTREFP=0
RCO_EZO=80.0_JPRB

!*    Read namelist

CALL POSNAME(NULNAM,'NEMFPEZO',ISTAT)

IF (ISTAT == 0) THEN
  READ(NULNAM,NEMFPEZO)
ENDIF

!*    Controls

IF (NSTREFP <= 0) NSTREFP=NPROC
NSTREFP=MAX(1,MIN(NSTREFP,NPROC))

WRITE(NULOUT,'('' MODULE YOMFPEZO : '')')
WRITE(UNIT=NULOUT,FMT='('' NSTREFP = '',I5,'' RCO_EZO = '',E13.6)') NSTREFP, RCO_EZO

IF (LHOOK) CALL DR_HOOK('SUFPEZO',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPEZO
