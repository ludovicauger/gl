SUBROUTINE RELNEW(LDITM,LDFIT,KPDG,PZR,PZM)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NFLEVG   ,&
 & NSMAX    ,NSEFRE   ,NSPEC2  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NQUAD    ,LELAM
USE YOMCST   , ONLY : RG
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTAGP   ,NTSTAGP  ,&
 & VALH     ,VBH      ,NSTTYP   ,NHTYP    ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,VP00  
USE YOMLEG   , ONLY : RMU
USE PTRSPOR  , ONLY : XRNM     ,XREV

#ifdef DOC
!**** *RELNEW*

!     PURPOSE.
!     --------

!     Reads a new orography ,checks the *CADRE* , and makes a spectral
!     truncation. May also read a new land-sea mask, according to LDITM.

!**   INTERFACE.
!     ----------

!     CALL RELNEW(LDITM,KPDG,PZR,PZM)
!         LDITM : Option for reading a new land-sea mask
!         LDFIT : Option for making spectral fit of orography
!         KPDG  : Size of the field
!         PZR   : Orography
!         PZM   : Land-sea mask

!     METHOD.
!     -------

!     The fields are read on unit 'Neworog'.
!     The grid point values are returned in PZR and PZM.
!     For ARPEGE, the spectral coefficients for orography are stored in XRNM.

!     EXTERNALS.
!     ----------

!     FAITOU , FACILE , FAIRME
!     CHIEN  , CCHIEN 
!     REESPE , SPEREE
!     LFINFO

!     AUTHORS.
!     --------

!         M. DEQUE  92-02-15

!     MODIFICATIONS.
!     --------------
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified by L.Isaksen    : 95-06-06 Reordering of spectral arrays
!     Modified by M.Hamrud     : 95-12-22 Change of XREV,XPDS layout
!     Modified by D.Giard      : 97-03-13 Options LDITM and LELAM 
!     Modified by P.Le Moigne  : 98-05-26 Read spectral orog. if pdg orog.
!                                         doesn't exist in input file.
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - LRPOLE removed from YOMCT0, 'CALL CHIEN', 'CALL SPEREESM'.
!      - LLPOLE renamed into LLFICP.
!      - for spherical geometry, check that the output arrays PZM and PZR have
!        no polar values and have their non polar values in elements
!        1 to NGPTOTG.
!     Modified by D. Giard     : 99-06-11 Cleaning, land-sea mask conversion
!     Modified by D. Giard     : 00-09-15 message passing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDG 
LOGICAL           ,INTENT(IN)    :: LDITM 
LOGICAL           ,INTENT(OUT)   :: LDFIT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZR(KPDG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZM(KPDG) 
REAL(KIND=JPRB) :: ZRNM(NSPEC2),ZW(NDLON*(NDGLG+2))
INTEGER(KIND=JPIM) :: IADL(NDGLG)
CHARACTER (LEN = 16) ::  CLNOMC

INTEGER(KIND=JPIM) :: IADR, IARI, IARP, IDEB, IINF, ILONG, IMES,&
 & INDEX1, INDEX2, INDIC, INUM, IPOSEX,  &
 & IREP, J, JJ, JX, JY  
INTEGER(KIND=JPIM) :: INGRIB, INBITS, ISTRON, IPUILA

LOGICAL :: LLFICP, LLNOTF
LOGICAL :: LLEXIST, LLCOSP, LLFILE_TO_MODEL

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cchien.intfb.h"
#include "chien.intfb.h"
#include "esperee.intfb.h"
#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "spreord.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RELNEW',0,ZHOOK_HANDLE)
IF (LELAM) THEN
  IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1
ELSE
  IADL(1:NDGLG)=NSTAGP(1:NDGLG)-1
ENDIF  

IREP= 0
INUM= 7
IMES= 1
IARP= 2
IARI= 0
IDEB= 0
CLNOMC='Cadre.orog      '
ZEPS=1.E-6_JPRB
LLFICP=.FALSE.

!     1. OPEN THE FILE AND CHECKS GEOMETRY.
!        ----------------------------------

CALL FAITOU(IREP,INUM,.TRUE.,'Neworog','OLD',.TRUE.,.TRUE.,IMES,&
 & IARP,IARI,CLNOMC)  

IF (LELAM) THEN
! ALADIN
  IINF=-2
  CALL CCHIEN(CLNOMC,INUM,IINF)
ELSE
! ARPEGE
  IINF=-1
  CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,NDLON,&
   & NLOENG,NMENG,RMU,NHTYP,NFLEVG,VP00,VALH,VBH,&
   & NQUAD,IINF,NDGSAG,NDGENG,ZEPS,LLFICP,NULOUT)  
  IF (LLFICP) IDEB= NLOENG(1)
ENDIF

!     2. READS AND TRANSFORMS OROGRAPHY.
!        -------------------------------


IF (LELAM) THEN
! ALADIN

  CALL LFINFO(IREP,INUM,'SURFGEOPOTENTIEL',ILONG,IPOSEX)
  LLNOTF=IREP == 0.AND.ILONG == 0.AND.IPOSEX == 0
  IF (LLNOTF) THEN
!   Gridpoint orography not available : use spectral one if available
    CALL FANION(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',LLEXIST,LLCOSP,INGRIB, &
     & INBITS,ISTRON,IPUILA)
    IF (LLEXIST) THEN
      LDFIT=.FALSE.
      LLFILE_TO_MODEL=.TRUE.
      IF (.NOT.(INGRIB==-1 .OR. INGRIB==3)) THEN
        CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',XRNM,.TRUE.)
        CALL SPREORD(1,XRNM,ZRNM,LLFILE_TO_MODEL)
      ELSE
        CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',ZRNM,.TRUE.)
      ENDIF
      ZRNM(:)=ZRNM(:)/RG
      CALL ESPEREE(1,1,ZRNM,XREV)
      INDIC= 0
      DO JY=NDGUNG,NDGUXG
        DO JX=NDLUNG,NDLUXG
          INDIC= INDIC+1
          IADR= JX+IADL(JY)
          PZR(INDIC)= XREV(IADR)
        ENDDO
      ENDDO
    ELSE
      CALL ABOR1('RELNEW: NO OROGRAPHY AVAILABLE ')
    ENDIF
  ELSE
!   Gridpoint orography available
    CALL FACILE(IREP,INUM,'SURF',1,'GEOPOTENTIEL',ZW,.FALSE.)
    IF (IINF == -3) THEN
      PZR(1:KPDG)= ZW(1:KPDG)/RG
    ELSE
      INDEX1= 0
      INDEX2= (NDGUNG-1)*NDLON+NDLUNG-1
      DO JY=1,NDGUXG-NDGUNG+1
        DO JX=1,NDLUXG-NDLUNG+1
          PZR(JX+INDEX1)= ZW(JX+INDEX2)/RG
        ENDDO
        INDEX1= INDEX1+NDLUXG-NDLUNG+1
        INDEX2= INDEX2+NDLON
      ENDDO
    ENDIF
  ENDIF

ELSE
! ARPEGE

  CALL LFINFO(IREP,INUM,'SURFGEOPOTENTIEL',ILONG,IPOSEX)
  LLNOTF=IREP == 0.AND.ILONG == 0.AND.IPOSEX == 0
  IF (LLNOTF) THEN
!   Gridpoint orography not available : use spectral one if available
    CALL FANION(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',LLEXIST,LLCOSP,INGRIB, &
     & INBITS,ISTRON,IPUILA)
    IF (LLEXIST) THEN
      LLFILE_TO_MODEL=.TRUE.
      IF (.NOT.(INGRIB==-1 .OR. INGRIB==3)) THEN
        CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',XRNM,.TRUE.)
        CALL SPREORD(1,XRNM,ZRNM,LLFILE_TO_MODEL)
      ELSE
        CALL FACILE(IREP,INUM,'SPECSURF',1,'GEOPOTENTIEL',ZRNM,.TRUE.)
      ENDIF
      ZRNM(:)=ZRNM(:)/RG
      CALL SPEREE(1,1,ZRNM,XREV)
      INDIC=0
      DO JJ=1,NDGLG
        DO J=1,NLOENG(JJ)
          INDIC=INDIC+1
          IADR= J+IADL(JJ)
          PZR(INDIC)=XREV(IADR)
        ENDDO
      ENDDO
    ELSE
      CALL ABOR1('RELNEW: NO OROGRAPHY AVAILABLE ')
    ENDIF
  ELSE
!   Gridpoint orography available
    CALL FACILE(IREP,INUM,'SURF',1,'GEOPOTENTIEL',ZW,.FALSE.)
    PZR(1:KPDG)= ZW(1+IDEB:KPDG+IDEB)/RG
    INDIC= 0
    DO JJ=1,NDGLG
      DO J=1,NLOENG(JJ)
        INDIC= INDIC+1
        IADR= J+IADL(JJ)
        XREV(IADR)= PZR(INDIC)
      ENDDO
    ENDDO
    CALL REESPE(1,1,ZRNM,XREV)
    LLFILE_TO_MODEL=.FALSE.
    CALL SPREORD(1,XRNM,ZRNM,LLFILE_TO_MODEL)
    CALL SPEREE(1,1,ZRNM,XREV)
    INDIC=0
    DO JJ=1,NDGLG
      DO J=1,NLOENG(JJ)
        INDIC= INDIC+1
        IADR= J+IADL(JJ)
        PZR(INDIC)= XREV(IADR)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     3. READS AND TRANSFORMS LAND-SEA MASK.
!        --------------------

IF (LDITM) THEN

! ALADIN
  IF (LELAM) THEN
    CALL FACILE(IREP,INUM,'SURF',1,'IND.TERREMER',ZW,.FALSE.)
    IF (IINF == -3) THEN
      PZM(1:KPDG)= 1.0_JPRB-ZW(1:KPDG)
    ELSE
      INDEX1= 0
      INDEX2= (NDGUNG-1)*NDLON+NDLUNG-1
      DO JY=1,NDGUXG-NDGUNG+1
        DO JX=1,NDLUXG-NDLUNG+1
          PZM(JX+INDEX1)= 1.0_JPRB-ZW(JX+INDEX2)
        ENDDO
        INDEX1= INDEX1+NDLUXG-NDLUNG+1
        INDEX2= INDEX2+NDLON
      ENDDO
    ENDIF
! ARPEGE
  ELSE
    CALL FACILE(IREP,INUM,'SURF',1,'IND.TERREMER',ZW,.FALSE.)
    PZM(1:KPDG)= 1.0_JPRB-ZW(1+IDEB:KPDG+IDEB)
  ENDIF

ENDIF

CALL FAIRME(IREP,INUM,'KEEP')

IF (LHOOK) CALL DR_HOOK('RELNEW',1,ZHOOK_HANDLE)
END SUBROUTINE RELNEW
