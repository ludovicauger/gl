SUBROUTINE FPINTDYN(KFIELDS,KFLDOFF,KGPST,KGPEND,PROW,PW,PBUF,KL0,KFPROMA, &
 & KFLDBUF,KFLDSIZB,KBOX,KW)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPINDYN 
USE YOMSC2   , ONLY : NFPWIDE
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN
USE YOMAFN   , ONLY : TFP_DYNDS

#ifdef DOC

!**** *FPINTDYN*  - FULL-POS horizontal interpolations of dynamic fields

!     PURPOSE.
!     --------
!        Performs horizontal interpolations or buffer transfers.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTDYN*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields in row
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PW       : weights for interpolations.
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13,7,9,15) if NFPWIDE=3 ;
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         KFLDSIZB : dimension of a field in the buffer.
!         KBOX     : index of the subdomain each point belongs.
!                    Used for for pp. of stretched filtred derivatives.
!         KW       : Kind of computation :
!                    KW=3 : 12 points interpolations
!                    KW=1 : 4 points or nearest point interpolation
!        OUTPUT:
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with semi-Lagrangian code,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!        Ryad El Khatib : 98-08-02 Interpolations only (no corrections)
!        J. Boutahar: 2000-03-01:
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!    R. El Khatib : 00-08-18 derived types
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     -----------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSIZB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPEND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROW(KFPROMA,KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PW(KFPROMA,4*KW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(KFLDSIZB*KFLDBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KFPROMA,NFPWIDE+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBOX(KFPROMA) 
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the 
!              nearest point
!     LLMASK : logical mask : .TRUE. => no interpolation
!     IDER   : Number of "boxes" for each field
!     IDMP   : subdomain number for each field in input buffer (if relevent)

LOGICAL :: LLMONO(KFIELDS), LLMNMX(KFIELDS), LLMASK(KFIELDS)

INTEGER(KIND=JPIM) :: JFLD, IJ, IPTR, INC, JL, JD, IDOM, IPTRBUF
INTEGER(KIND=JPIM) :: IDER(KFIELDS)
INTEGER(KIND=JPIM) :: IDMP(KFLDBUF)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "fpint12.intfb.h"
#include "fpint4.intfb.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

!     Search for fields with missing points / "derivatives"
IF (LHOOK) CALL DR_HOOK('FPINTDYN',0,ZHOOK_HANDLE)
IDMP(:)=0
IPTR=1
IPTRBUF=1
DO JFLD=1,NFPOSDYN
  IJ=NFPTRDYN(JFLD)
  INC=QFPTYPE%ILEV(IJ)
  DO JL=1,INC
    IDER(IPTR+JL-1)=QFPTYPE%ISPD(JL,IJ)
    LLMNMX(IPTR+JL-1)=(NFPINDYN == 0).OR.(TFP_DYNDS(IJ)%INTER == 0)
  ENDDO
  DO JL=1,INC
    IDOM=QFPTYPE%ISPD(JL,IJ)
    IF (IDOM > 1) THEN
      DO JD=1, IDOM
        IDMP(IPTRBUF+JD-1)=QFPTYPE%IDMP(JD,JL,IJ)
      ENDDO
    ENDIF
    IPTRBUF=IPTRBUF+IDOM
  ENDDO
  IPTR=IPTR+INC
ENDDO
IF (IPTR-1 /= KFIELDS) CALL ABOR1('FPINTDYN : INTERNAL ERROR IPTR')
IF (IPTRBUF-1 /= KFLDBUF) CALL ABOR1('FPINTDYN : INTERNAL ERROR IPTRBUF')

LLMONO(:)=.FALSE.

!*       2. INTERPOLATIONS
!           --------------

!     Interpolate everything :
LLMASK(:)=.FALSE.
IF (KW == 3) THEN
  CALL FPINT12(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,LLMONO,KBOX,KL0,PW,LLMASK,PBUF,PROW)  
ELSEIF(KW == 1) THEN
  CALL FPINT4(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,KBOX,KL0,PW,LLMASK,PBUF,PROW)  
ELSE
  CALL ABOR1('FPINTDYN : INTERNAL ERROR ON KW')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPINTDYN',1,ZHOOK_HANDLE)
END SUBROUTINE FPINTDYN
