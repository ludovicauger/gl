SUBROUTINE DIWRSPE(KIOPROC,KNUM,KIND,KLEV,KSPEC2,PSPEC)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC   ,NPTRLL   ,NBSETLEV ,NBSETSP ,NPRCIDS
USE YOMMPG   , ONLY : NPOSSP
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMDIM   , ONLY :    NSPEC2
USE YOMCT0   , ONLY :     NPRTRW   ,NPRINTLEV
USE MPL_MODULE

#ifdef DOC

!**** *DIWRSPE*  - SEND OR RECEIVE SPECTRAL DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRSPE(.....)*

!        Explicit arguments :
!        --------------------
!           - KIOPROC      : number of the IO node
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-01
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-02-13 R. El Khatib Reordering moved out to SPREORD
!        Modified : 98-03-13 VALPARAISO team
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)                  :: PSPEC(KSPEC2) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: IBSET, ILEN, ILEVEL, ILOCLV,&
 & IPARAM, ISENDER, ISND, ITAG, ITAGR, JA  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('DIWRSPE',0,ZHOOK_HANDLE)
IF (KLEV == 0) THEN
  IBSET=NBSETSP
  ILEVEL=1
ELSE
  IBSET=NBSETLEV(KLEV)
  ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
  ILEVEL=KLEV
ENDIF
IPARAM=KNUM

IF (KIND == 0) THEN

!     distribute field to output node

  IF (NSPEC2 > 0) THEN
    ITAG=MTAGDISTSP
    IF(KIOPROC /= MYPROC)THEN
      CALL MPL_SEND(PSPEC(1:NSPEC2),KDEST=NPRCIDS(KIOPROC),KTAG=ITAG, &
       & CDSTRING='DIWRSPE:')  
      IF (NPRINTLEV == 2) THEN
        WRITE(NULOUT,*) 'DIWRSPE : send spectral field',&
         & ' to ',KIOPROC,' with tag ',ITAG  
      ENDIF
    ENDIF
  ENDIF
ENDIF

IF (KIND == 1) THEN

!     receive spectral field

  DO JA=1,NPRTRW
    ILEN = NPOSSP(JA+1)-NPOSSP(JA)
    IF ( ILEN > 0 ) THEN
      CALL SET2PE(ISND,0,0,JA,IBSET)
      ITAG=MTAGDISTSP
      IF (ISND /= MYPROC) THEN
        CALL MPL_RECV(PSPEC(NPOSSP(JA):NPOSSP(JA+1)-1),KSOURCE=NPRCIDS(ISND),KTAG=ITAG, &
         & KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='DIWRSPE:')  
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DIWRSPE : recv spectral field',&
           & ' from ',ISENDER,' with tag ',ITAGR  
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('DIWRSPE',1,ZHOOK_HANDLE)
END SUBROUTINE DIWRSPE
