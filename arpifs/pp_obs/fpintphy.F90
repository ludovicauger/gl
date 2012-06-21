SUBROUTINE FPINTPHY(KFIELDS,KFLDOFF,KGPST,KGPEND,PROW,PWSTD,PWLSM,PBUF,KL0, &
 & KFPROMA,KFLDBUF,KFLDSIZB,KW,LDCLI,LDNIL,LDONE)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : GFP_PHYDS
USE PTRFP4   , ONLY : YRQGFP
USE YOMSC2   , ONLY : NFPWIDE
USE YOMFPC   , ONLY : NFPINPHY

#ifdef DOC                 

!**** *FPINTPHY*  - FULL-POS horizontal interpolations of physical fields

!     PURPOSE.
!     --------
!        Performs horizontal interpolations or buffer transfers.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!         KFIELDS  : number of fields in row
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PWSTD    : weights for interpolations : standart
!         PWLSM    : weights for interpolations : with land-sea mask
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13,7,9,15) if NFPWIDE=3 ;
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         KFLDSIZB : dimension of a field in the buffer.
!         KW       : Kind of computation :
!                    KW=3 : 12 points interpolations
!                    KW=1 : 4  points or nearest point interpolation
!                    KW=0 : no interpolations : just buffers transfers
!         LDCLI    : .T. if the field is overwritten by the climatology
!         LDNIL    : .T. if the field is not interpolatable

!        OUTPUT:
!         LDONE    : .T. if the field has been interpolated
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPINT12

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
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields
!                                              in FULL-POS)
!        Modified : 97-12-16 by Dominique Giard (frozen deep soil water)
!        Modified : 98-09-03 by R. El Khatib (split to FPINT12/FPCLIPHY/FPCORPHY)
!        Modified : 99-04-19 by J.M. Piriou (Moon radiation)
!        Modified : 00-03-28 by R. El Khatib - Support for convection indexes and PBL diagnostics
!        Modified :  2000-03-01 by J. Boutahar:
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!       R. El Khatib : 00-12-06 Monotonic interpolations for resistance to evapotranspiration
!       R. El Khatib : 00-12-18 Monotonic interpolations for interpolated roughness length
!       R. El Khatib : 01-05-04 Duration of total precipitations,HUn,HUx
!       R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSTD(KFPROMA,4*KW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWLSM(KFPROMA,4*KW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(KFLDSIZB*KFLDBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KFPROMA,NFPWIDE+1) 
LOGICAL           ,INTENT(IN)    :: LDCLI(KFIELDS) 
LOGICAL           ,INTENT(IN)    :: LDNIL(KFIELDS) 
LOGICAL           ,INTENT(OUT)   :: LDONE(KFIELDS) 
!     IDER   : Number of "boxes"  for each field (for "horizontal derivative")
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the
!              nearest point
!     LLLSM  : logical mask to discrimin fields to be interpolated 
!              with land-sea mask-dependant weights from the others
!              .TRUE. to use land-sea mask
!     LLMASK : logical mask for the interpolations : TRUE. => no interpolation 

LOGICAL :: LLLSM(KFIELDS),  LLMASK(KFIELDS)
LOGICAL :: LLMNMX(KFIELDS), LLMONO(KFIELDS)
INTEGER(KIND=JPIM) :: IBOX(KFPROMA), IDER(KFIELDS), IDMP(KFLDBUF)

INTEGER(KIND=JPIM) :: JF, ICOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "fpint12.intfb.h"
#include "fpint4.intfb.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LHOOK) CALL DR_HOOK('FPINTPHY',0,ZHOOK_HANDLE)
DO JF=1,KFIELDS
  ICOD=YRQGFP%ICOD(JF)
  LLMONO(JF)=GFP_PHYDS(ICOD)%LLMON
  LLMNMX(JF)=(GFP_PHYDS(ICOD)%INTER == 0).OR.(NFPINPHY == 0)
  LLLSM (JF)=GFP_PHYDS(ICOD)%LLLSM
  IDER  (JF)=1
  IBOX  (JF)=1
ENDDO

IDMP(:)=0

!*       2. INTERPOLATIONS
!           --------------

!*       2.1 INTERPOLATIONS WITH LAND-SEA MASK 

DO JF=1,KFIELDS
  LLMASK(JF)=(.NOT.LLLSM(JF)) .OR. LDCLI(JF) .OR. LDNIL(JF)
ENDDO
IF (KW == 3) THEN
  CALL FPINT12(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,LLMONO,IBOX,KL0,PWLSM,LLMASK,PBUF,PROW)  
ELSEIF(KW == 1) THEN
  CALL FPINT4(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,IBOX,KL0,PWLSM,LLMASK,PBUF,PROW)  
ELSE
  CALL ABOR1('FPINTPHY : INTERNAL ERROR ON KW')
ENDIF
!     Signal interpolation is done : 
DO JF=1,KFIELDS
  LDONE(JF)=.NOT.LLMASK(JF)
ENDDO

!*       2.2 INTERPOLATIONS WITHOUT LAND-SEA MASK

DO JF=1,KFIELDS
  LLMASK(JF)=LLLSM(JF) .OR. LDCLI(JF) .OR. LDNIL(JF)
ENDDO
IF (KW == 3) THEN
  CALL FPINT12(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,LLMONO,IBOX,KL0,PWSTD,LLMASK,PBUF,PROW)  
ELSEIF(KW == 1) THEN
  CALL FPINT4(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,IDER, &
   & IDMP,LLMNMX,IBOX,KL0,PWSTD,LLMASK,PBUF,PROW)  
ELSE
  CALL ABOR1('FPINTPHY : INTERNAL ERROR ON KW')
ENDIF
!     Signal interpolation is done :
DO JF=1,KFIELDS
  LDONE(JF)=LDONE(JF).OR.(.NOT.LLMASK(JF))
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPINTPHY',1,ZHOOK_HANDLE)
END SUBROUTINE FPINTPHY
