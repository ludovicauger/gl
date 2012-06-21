SUBROUTINE DIWRSPE(KIOPROC,KNUM,KIND,KLEV,KSPEC2,PSPEC)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC   ,NPTRLL   ,NBSETLEV ,NBSETSP
USE YOMMPG   , ONLY : NPOSSP
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2
USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,NPRINTLEV
USE YOMMPI   , ONLY : MREALT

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

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIND
INTEGER_M :: KIOPROC
INTEGER_M :: KLEV
INTEGER_M :: KNUM
INTEGER_M :: KSPEC2




REAL_B :: PSPEC(KSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBSET, IERR, ILEN, ILENR, ILEVEL, ILOCLV,&
             &IPARAM, ISENDER, ISND, ITAG, ITAGR, JA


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
    ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
    IF(KIOPROC /= MYPROC)THEN
      CALL MPE_SEND(PSPEC,NSPEC2,MREALT,KIOPROC,ITAG,0,0,0,IERR)
      IF (IERR < 0) CALL ABOR1('DIWRSPE : ERROR IN MPE_SEND')
      IF (NPRINTLEV == 2) THEN
        WRITE(NULOUT,*) 'DIWRSPE : send spectral field',&
         &' to ',KIOPROC,' with tag ',ITAG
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
      ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
      IF (ISND /= MYPROC) THEN
        CALL MPE_RECV(PSPEC(NPOSSP(JA)),ILEN,MREALT,&
         &ISND,ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
        IF (IERR < 0) CALL ABOR1('DIWRSPE : ERROR IN MPE_RECV')
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DIWRSPE : recv spectral field',&
           &' from ',ISENDER,' with tag ',ITAGR
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ENDIF

RETURN
END SUBROUTINE DIWRSPE
