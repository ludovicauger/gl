SUBROUTINE DISSPEC(KASPIO,KNUM,KIND,KLEV,KSPEC2,PSPEC,LDREADBL)

!**** *DISSPEC*  - SEND OR RECEIVE SPECTRAL DATA          

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DISSPEC(.....)*

!        Explicit arguments :
!        --------------------
!           - KASPIO(INPUT) : IO processor involved
!           - KNUM (INPUT) : ARPEGE file number
!           - KIND (INPUT) : 0 -> SEND
!                            1 -> RECV
!           - KLEV (INPUT) : level
!           - PSPEC [INPUT (krcv=0) / OUTPUT (krcv=1)] : spectral field

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        95-xx-xx : Original
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        16-11-2007 : A.Alias  Modification of ITAG
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NPTRLL   ,&
 & NBSETLEV ,NBSETSP  
USE YOMMPG   , ONLY : NPOSSP
USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,NPRINTLEV
USE YOMTAG   , ONLY : MTAGDISTSP
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEC2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASPIO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)                  :: PSPEC(KSPEC2) ! UNDETERMINED INTENT
LOGICAL           ,INTENT(IN)    :: LDREADBL 
INTEGER(KIND=JPIM) :: IBSET, ILEN, ILEVEL, ILOCLV, IPARAM,&
 & ISENDER, ISND, ITAG, ITAGR, JA, ISEND  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('DISSPEC',0,ZHOOK_HANDLE)
IF (KLEV == 0) THEN
  IBSET=NBSETSP
ELSE
  IBSET=NBSETLEV(KLEV)
  ILOCLV=KLEV-NPTRLL(NBSETLEV(KLEV))+1
ENDIF
IF (LDREADBL) THEN
  IPARAM=KNUM+NS3D*NFLEVG+NS2D
ELSE
  IPARAM=KNUM
ENDIF
ILEVEL=KLEV

IF (KIND == 0) THEN

!     distribute field to nodes

  DO JA=1,NPRTRW
    ILEN = NPOSSP(JA+1)-NPOSSP(JA)
    IF ( ILEN > 0 ) THEN
      CALL SET2PE(ISND,0,0,JA,IBSET)
      ISEND=NPRCIDS(ISND)
      ITAG=MTAGDISTSP+KNUM*NPROC+ISND
      IF((NPROC > 1).AND.(ISEND /= MYPROC))THEN
        CALL MPL_SEND(PSPEC(NPOSSP(JA):NPOSSP(JA+1)-1),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
         & CDSTRING='DISSPEC:')  
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DISSPEC : send spectral field',&
           & ' to ',NPRCIDS(ISND),' with tag ',ITAG
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ELSE

!     Receive field

  IF (IBSET == MYSETV) THEN
    IF (NSPEC2 > 0) THEN
      ITAG=MTAGDISTSP+KNUM*NPROC+MYPROC
      IF((NPROC > 1).AND.(NPRCIDS(KASPIO) /= MYPROC)) THEN
        CALL MPL_RECV(PSPEC(1:NSPEC2),KSOURCE=NPRCIDS(KASPIO),KTAG=ITAG, &
         & KOUNT=ILEN,KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='DISSPEC:')  
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DISSPEC : recv spectral field',&
           & ' from ',ISENDER,' with tag ',ITAGR  
        ENDIF
        IF (ILEN /= NSPEC2) THEN
          CALL ABOR1('DISSPEC: INVALID RECEIVE MESSAGE LENGHT')
        ENDIF
      ENDIF
    ENDIF
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('DISSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE DISSPEC
