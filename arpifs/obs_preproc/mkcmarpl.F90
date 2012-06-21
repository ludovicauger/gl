SUBROUTINE MKCMARPL(KTSLOT, KPOOLNO)

!**** SUBROUTINE MKCMARPL - MKCMA FUNCTIONS PERFORMED IN IFS

!          DRASKO VASILJEVIC ECMWF          01/MAR/2001

!*    METHOD
!     ------

!        THE ODB IS SCANNED FOR ALL OBSERVATIONS AND MAKECMA FUNCTIONS
!     ARE CARRIED OUT.

!*    INTERFACE
!     ---------

!     ***CALL*MKCMARPL(KTSLOT)
!     WHERE KTSLOT = TIME SLOT

!*    EXTERNALS
!     ---------

!        CONVENTIONAL_OB - PROCESS CONV OBS 
!        SATOB_OB        - PROCESS SATOB OBS
!        TOVSRTOVS_OB    - PROCESS TOVS/RTOVS OBS
!        LEVEL1CGEOS_OB  - PROCESS LEVEL 1C/GEOS OBS
!        OZONE_OB        - PROCESS OZONE OBS
!        SCAT_OB         - PROCESS SCAT OBS
!        SSMITRMM_OB     - PROCESS SSMI/TRMM OBS
!        ABOR1           - ABNORMAL TERMINATION

!        MKCMARPL IS CALLED BY SUBROUTINE SUOBA

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDB
USE YOMOBSET , ONLY : MLNSET   ,NSETOT
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,NTEMP    ,&
            &         NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,&
            &         NSTBCD   ,NSTB86   ,NSTB87   ,&
            &         NLDPCD   ,NSHPCD   ,NWPPCD   ,NEWPPCD  ,&
            &         NSSMI    ,NSTRO3   ,NGTHR2   ,NGTHR1   ,NGTHRB   ,&
            &         NSTOVS   ,NSTMCD   ,&
            &         NSCAT1   ,NSCAT2   ,NSCAT4   ,NSCAT5
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMLUN   , ONLY : NULOUT   ,NULERR


IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KTSLOT, KPOOLNO


INTEGER_M :: INFO, IRET

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, IABNOB, IOBTYP, ICDTYPE, ICMOCH, IPREVSL, IOBS
INTEGER_M :: IOBSQNO,ICDSQNO
INTEGER_M :: JSET, JOBS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLMESAGE, LLTAKEN

REAL_B :: ZINFO

!     ------------------------------------------------------------------

!*       0.       INFORMU
!                 -------

WRITE(NULOUT,'('' * MKCMARPL; MKCMA FUNCTIONS'')')
WRITE(NULOUT,'(''   TIME SLOT: '',I10)') KTSLOT
WRITE(NULOUT,'(''   ALL SETS'')')
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       1.       CONVENTIONAL OBS (BUT NOT SATOB)
!                 --------------------------------

WRITE(NULOUT,'(''     GET CONVENTIONAL OBS'')')
CALL FLUSH(NULOUT)
CALL CONVENTIONAL_OB(KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       2.       SATOB OBS
!                 ---------

WRITE(NULOUT,'(''     GET SATOB OBS'')')
CALL FLUSH(NULOUT)
CALL SATOB_OB       (KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       3.       TOVS/RTOVS OBS
!                 --------------

WRITE(NULOUT,'(''     GET TOVS/RTOVS OBS'')')
CALL FLUSH(NULOUT)
CALL TOVSRTOVS_OB   (KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       4.       LEVEL 1C/GEOS OBS
!                 -----------------

WRITE(NULOUT,'(''     GET LEVEL 1C/GEOS OBS'')')
CALL FLUSH(NULOUT)
CALL LEVEL1CGEOS_OB (KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       5.       OZONE OBS
!                 ---------

WRITE(NULOUT,'(''     GET OZONE OBS'')')
CALL FLUSH(NULOUT)
CALL OZONE_OB       (KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       6.       SCAT OBS
!                 --------

WRITE(NULOUT,'(''     GET SCAT OBS'')')
CALL FLUSH(NULOUT)
CALL SCAT_OB        (KTSLOT, KPOOLNO)

!     ------------------------------------------------------------------

!*       7.       SSMI/TRMM OBS
!                 -------------

WRITE(NULOUT,'(''     GET SSMI/TRMM OBS'')')
CALL FLUSH(NULOUT)
CALL SSMITRMM_OB    (KTSLOT, KPOOLNO)

!*
!     ------------------------------------------------------------------

!        8.       RETURN
!                 ------

RETURN
END SUBROUTINE MKCMARPL
