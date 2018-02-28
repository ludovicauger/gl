SUBROUTINE SUFPEZO(PCO_EZO)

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
!      R. El Khatib 13-Oct-2017 Abandon NSTREFP (NPROC will be used instead)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM

IMPLICIT NONE

REAL(KIND=JPRB),    INTENT(OUT) :: PCO_EZO

! RCO_EZO  : number of rows to shift the virtual extension zone from the limits toward the center of the input domain
REAL(KIND=JPRB) :: RCO_EZO ! Sorry Doctor : namelist variable
INTEGER(KIND=JPIM) :: NSTREFP ! dummy for namelist

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

#include "nemfpezo.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPEZO',0,ZHOOK_HANDLE)

!     1. READ NAMELIST
!        -------------

!*    Set defaults

RCO_EZO=80.0_JPRB

!*    Read namelist

CALL POSNAM(NULNAM,'NEMFPEZO')
READ(NULNAM,NEMFPEZO)

PCO_EZO=RCO_EZO

WRITE(NULOUT,'('' MODULE YOMFPEZO : '')')
WRITE(UNIT=NULOUT,FMT='('' RCO_EZO = '',E13.6)') RCO_EZO

IF (LHOOK) CALL DR_HOOK('SUFPEZO',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPEZO
