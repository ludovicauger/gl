SUBROUTINE FPSPNORM(PSPEC,KVSET,KMASTER,KRESOL,PMET,PNORM)

!**** *FPSPNORM*  - COMPUTE SPECTRAL NORMS - FULLPOS

!     PURPOSE.
!     --------
!        To compute the spectral norms of the vertically post-processed fields 
!        and send the results to the processor in charge of outputs.

!**   INTERFACE.
!     ----------
!       *CALL* *FPSPNORM*

!        EXPLICIT ARGUMENTS
!        ------------------
!     PSPEC(:,:)  - Spectral array
!     KVSET(:)    - "B-Set" for each field
!     KMASTER     - processor to recieve norms
!     KRESOL      - resolution tag  which is required ,default is the
!                   first defined resulution (input)
!     PMET(:)     - metric
!     PNORM(:)    - Norms (output for processor KMASTER)

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 99-02-03 R. El Khatib from WRSFPDM

!     MODIFICATIONS.
!     --------------
!     R. El Khatib: 02-21-20 Fullpos B-level distribution + remove IO scheme
!        M.Hamrud : 01-Oct-2003 CY28 Cleaning
!     J. Cedelnik : 26-Feb-2008 Bugfix
!     K. Yessad   : Sept 2010 : simplify modularisation, + cleanings.
!    R. El Khatib 09-Aug-2012 Use spectral transforms exclusively
!     --------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     --------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)    ,OPTIONAL, INTENT(IN)  :: PSPEC(:,:)
INTEGER(KIND=JPIM) ,OPTIONAL, INTENT(IN)  :: KVSET(:)
INTEGER(KIND=JPIM) ,OPTIONAL, INTENT(IN)  :: KMASTER
REAL(KIND=JPRB)    ,OPTIONAL, INTENT(IN)  :: PMET(:)
INTEGER(KIND=JPIM) ,OPTIONAL, INTENT(IN)  :: KRESOL
REAL(KIND=JPRB)    ,OPTIONAL, INTENT(OUT) :: PNORM(:)

!     --------------------------------------------------------------------------

LOGICAL :: LLETRANS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     --------------------------------------------------------------------------

INTERFACE
#include "specnorm.h"
#include "especnorm.h"
END INTERFACE

#include "updtrans.intfb.h"

!     --------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPSPNORM',0,ZHOOK_HANDLE)
!     --------------------------------------------------------------------------

CALL UPDTRANS(KRESOL,LLETRANS)

IF (LLETRANS) THEN
  CALL ESPECNORM(KRESOL=KRESOL,PSPEC=PSPEC,KVSET=KVSET,KMASTER=KMASTER,PNORM=PNORM)
ELSE
  CALL SPECNORM(KRESOL=KRESOL,PSPEC=PSPEC,KVSET=KVSET,KMASTER=KMASTER,PNORM=PNORM)
ENDIF

!     --------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPSPNORM',1,ZHOOK_HANDLE)
END SUBROUTINE FPSPNORM
